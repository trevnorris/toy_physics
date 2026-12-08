"""Single-shard driver. Python 3.10+, standard library only; one persistent C++ process."""
import argparse
import contextlib
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import time

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
CONTROLS="research/pde_ledger_v3/_measurements/model_m_stage1c_ext_data"
SCHEMA="m1c-ext-shard-2"
FULL_TOL=2.95e-6
BRENT_TOL=1e-4
THETA_TOL=0.0005
DTH=.05

def require(condition,message):
    if not condition:raise RuntimeError(message)

def sha(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as handle:
        for part in iter(lambda:handle.read(1<<20),b""):h.update(part)
    return h.hexdigest()

def fingerprint(obj):
    return hashlib.sha256(json.dumps(obj,sort_keys=True,allow_nan=False,separators=(",",":")).encode()).hexdigest()

def implementation():
    return {n:sha(HERE/n) for n in ("m1c_ext_solve.cpp","m1c_ext_worker.py")}

def read_json(path):
    with Path(path).open() as f:return json.load(f)

def atomic_json(path,obj):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_name(path.name+f".{os.getpid()}.partial")
    try:
        with tmp.open("x") as f:
            json.dump(obj,f,allow_nan=False,separators=(",",":"))
            f.write("\n");f.flush();os.fsync(f.fileno())
        os.replace(tmp,path)
    finally:
        tmp.unlink(missing_ok=True)

def check_row(r):
    name=f"wall-8-8-24-H{r['H']}-b{round(100*r['beta_in'])}-r{r['replica']}-q0"
    require(r["snapshot"]==name and r["links_relpath"]==f"research/pde_ledger_v3/_measurements/model_m_stage1c_data/{name}/links-64.bin","snapshot path")
    require((r["H"],r["beta_in"]) in ((4,1.27),(6,1.27),(8,1.27),(6,1.60)) and r["replica"] in range(4),"geometry")
    require(r["m_in"] in (-.7,-.9,-1.1,-1.3,-1.5) and r["side"] in ("left","right"),"mass or side")
    require(r["run_twist_min"] is (r["m_in"] in (-.9,-1.1,-1.3)) and r["run_dispersion"] is (r["m_in"]==-1.1),"stage flags")
    require(len(r["theta_leaf"])==4 and all(math.isfinite(t) and abs(t)<=math.pi/8 for t in r["theta_leaf"]),"twist")
    require(re.fullmatch("[0-9a-f]{64}",r["links_sha256"]) is not None,"input digest")

def manifest_rows(path):
    rows=read_json(path)
    require(len(rows)==160 and [r["shard_id"] for r in rows]==list(range(160)),"shard IDs")
    for r in rows:check_row(r)
    require(len({(r["snapshot"],r["m_in"],r["side"]) for r in rows})==160,"shard coverage")
    return rows

def check_policy(rec,tol):
    floor=1e-11 if tol==BRENT_TOL else 1e-12
    require(rec["tol"]==tol and rec["normal_floor"]==floor,"wrong solve tolerance")
    return floor

def check_residual(sigma,err,rel,normal,tol,floor):
    require(sigma>0 and 0<=err and math.isclose(rel,err/sigma,rel_tol=1e-10,abs_tol=1e-15),"residual definition")
    require(math.isclose(normal,sigma*err,rel_tol=1e-12,abs_tol=1e-25),"normal residual definition")
    require(err<=tol*max(sigma,1e-4) or normal<=floor,"singular residual")

def check_solve(result,k,h,tol=FULL_TOL):
    floor=check_policy(result,tol)
    modes=result["modes"]
    require(len(modes)==k and result["n_matvecs"]>0 and result["wall_sec"]>=0,"incomplete solve")
    require(0<=result["plaquette_drift"]<1e-13 and 0<=result["adjoint_error"]<1e-12,"operator checks")
    sig=[m["sigma"] for m in modes]
    require(all(math.isfinite(x) and x>0 for x in sig) and sig==sorted(sig),"singular ordering")
    for mode in modes:
        err=mode["left_residual"];rel=mode["rel_residual"];s=mode["sigma"]
        check_residual(s,err,rel,mode["normal_residual"],tol,floor)
        for vec in ("v","u"):
            v=mode[vec];p=v["p"];g=v["g"]
            require(len(p)==len(g)==24 and abs(sum(p)-1)<1e-8 and
                    all(x>=0 and abs(y)<=x+1e-12 for x,y in zip(p,g)),"density")
            weights=[]
            for side,sign in enumerate((-1,1)):
                idx=[(sign*(h//2)+offset)%24 for offset in (-1,0,1)]
                weight=sum(p[i] for i in idx);weights.append(weight)
                require(abs(weight-v["window_weights"][side])<1e-12,"window weight")
                chi=v["chirality"][side]
                require((chi is None) if weight<.05 else (chi is not None and abs(chi-sum(g[i] for i in idx)/weight)<1e-9),"occupancy gate")
            expected="left" if weights[0]>=.05>weights[1] else "right" if weights[1]>=.05>weights[0] else "delocalized"
            require(v["dominant_wall"]==expected and v["center"]==p[0] and v["exterior"]==p[12],"profile summary")

def compact(s):
    return {key:s[key] for key in ("theta","n_matvecs","wall_sec","plaquette_drift","adjoint_error")}|{
        "tol":s.get("tol",FULL_TOL),"normal_floor":s.get("normal_floor",1e-12),
        "sigma":[m["sigma"] for m in s["modes"]],"left_residual":[m["left_residual"] for m in s["modes"]],
        "normal_residual":[m["sigma"]*m["left_residual"] for m in s["modes"]],
        "rel_residual":[m["rel_residual"] for m in s["modes"]]}

def shifted(theta,mu,delta):
    result=list(theta);result[mu]+=delta;return result

@contextlib.contextmanager
def server(binary,links,row,events=None):
    proc=subprocess.Popen([str(Path(binary).resolve()),str(links),str(row["H"]),str(row["m_in"]),".3"],
              stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,bufsize=1)
    try:
        def solve(theta,k,tol=FULL_TOL):
            require(len(theta)==4 and all(math.isfinite(v) for v in theta),"query twist")
            proc.stdin.write(f"{k} "+" ".join(format(v,".17g") for v in theta)+f" --tol {tol:.17g}\n");proc.stdin.flush()
            line=proc.stdout.readline()
            if not line:raise RuntimeError(f"Wilson process ended, status {proc.poll()}")
            rec=json.loads(line);check_solve(rec,k,row["H"],tol);rec["theta"]=list(theta)
            if events is not None:
                with Path(events).open("a") as stream:
                    stream.write(json.dumps(compact(rec),allow_nan=False)+"\n")
            return rec
        yield solve
    finally:
        proc.stdin.close();proc.stdout.close()
        if proc.wait()!=0:raise RuntimeError(f"Wilson process exit {proc.returncode}")

def line_minimum(solve,theta,start,mu):
    """Safeguarded bounded Brent, including both endpoints and the current point."""
    gold=.3819660112501051
    lo,hi=-.08,.08
    history=[]
    cache={0.:start}
    def cost(x):
        if x not in cache:
            cache[x]=compact(solve(shifted(theta,mu,x),2))
        return cache[x]["sigma"][0]**2
    for edge in (lo,hi):cost(edge)
    x=w=v=0.;fx=fw=fv=cost(0.);d=e=0.
    tol=THETA_TOL/4
    while hi-lo>THETA_TOL:
        mid=(lo+hi)/2
        use_parabola=False
        if abs(e)>tol:
            r=(x-w)*(fx-fv);q=(x-v)*(fx-fw)
            p=(x-v)*q-(x-w)*r;q=2*(q-r)
            if q>0:p=-p
            q=abs(q);previous=e;e=d
            if q and abs(p)<abs(.5*q*previous) and q*(lo-x)<p<q*(hi-x):
                d=p/q;use_parabola=True
                if x+d-lo<2*tol or hi-x-d<2*tol:d=math.copysign(tol,mid-x)
        if not use_parabola:
            e=hi-x if x<mid else lo-x;d=gold*e
        step=d if abs(d)>=tol else math.copysign(tol,d if d else mid-x)
        u=x+step
        if not lo<u<hi:u=(x+(hi if mid>=x else lo))/2
        fu=cost(u)
        if fu<=fx:
            if u<x:hi=x
            else:lo=x
            v,fv,w,fw,x,fx=w,fw,x,fx,u,fu
        else:
            if u<x:lo=u
            else:hi=u
            if fu<=fw or w==x:v,fv,w,fw=w,fw,u,fu
            elif fu<=fv or v==x or v==w:v,fv=u,fu
    best=min(cache,key=lambda x:(cache[x]["sigma"][0],abs(x)))
    for key,rec in cache.items():history.append(dict(delta=key,reused_start=key==0,**rec))
    return cache[best],dict(mu=mu,start_theta=theta,bracket=[lo,hi],selected_delta=best,evaluations=history)

def validate(record,row,sources):
    require(record["schema"]==SCHEMA and record["row"]==row and record["source_sha256"]==sources,"stale result")
    require(record["payload_sha256"]==fingerprint({k:v for k,v in record.items() if k!="payload_sha256"}),"result checksum")
    require(record["leaf"]["theta"]==row["theta_leaf"],"wrong initial twist")
    check_solve(record["leaf"],6,row["H"])
    opt=record["minimum"];disp=record["dispersion"]
    require((opt is not None)==row["run_twist_min"] and (disp is not None)==row["run_dispersion"],"missing stage")
    if opt is not None:
        check_solve(opt["solve"],6,row["H"])
        require([t["mu"] for t in opt["steps"]]==list(range(4))*2,"coordinate sweeps")
        theta=row["theta_leaf"]
        for j,step in enumerate(opt["steps"]):
            evals=step["evaluations"];a,b=step["bracket"]
            require(step["sweep"]==j//4 and step["start_theta"]==theta and 0<=b-a<=THETA_TOL,"coordinate bracket")
            require({-.08,.08,0,step["selected_delta"]}<=set(e["delta"] for e in evals),"line coverage")
            for e in evals:
                require(e["theta"]==shifted(theta,step["mu"],e["delta"]) and -.08<=e["delta"]<=.08,"line point")
                require(len(e["sigma"])>=2 and e["plaquette_drift"]<1e-13 and e["adjoint_error"]<1e-12,"line witness")
                require(not e["reused_start"] or e["tol"] in (FULL_TOL,BRENT_TOL),"reused tolerance")
                verify_probe(e,e["tol"] if e["reused_start"] else BRENT_TOL)
            theta=shifted(theta,step["mu"],step["selected_delta"])
        require(opt["solve"]["theta"]==theta,"final twist")
    if disp is not None:
        require([p["mu"] for p in disp]==list(range(4)),"dispersion coverage")
        s0=opt["solve"]["modes"][0]["sigma"]
        for p in disp:
            minus,plus=p["minus"],p["plus"];a=minus["sigma"][0];b=plus["sigma"][0]
            verify_probe(minus);verify_probe(plus)
            require(minus["theta"]==shifted(theta,p["mu"],-DTH) and plus["theta"]==shifted(theta,p["mu"],DTH),"probe position")
            require(math.isclose(p["velocity"],math.sqrt(max(0,.5*(a*a+b*b)-s0*s0))/math.sin(DTH),abs_tol=1e-12),"velocity")
    return True

def verify_probe(rec,tol=FULL_TOL):
    floor=check_policy(rec,tol)
    require(0<=rec["plaquette_drift"]<1e-13 and 0<=rec["adjoint_error"]<1e-12,"probe geometry")
    require(len(rec["sigma"]) in (2,6) and len(rec["sigma"])==len(rec["left_residual"])==len(rec["rel_residual"])==len(rec["normal_residual"]),"probe lengths")
    for s,e,r,n in zip(rec["sigma"],rec["left_residual"],rec["rel_residual"],rec["normal_residual"]):
        check_residual(s,e,r,n,tol,floor)

def valid_file(path,row,sources):
    if not Path(path).is_file():return False
    try:return validate(read_json(path),row,sources)
    except (OSError,ValueError,KeyError,TypeError,RuntimeError,IndexError):return False

def run(row,root,binary,out,events=None):
    import fcntl
    check_row(row);out=Path(out)
    out.parent.mkdir(parents=True,exist_ok=True)
    # Per-shard claims use POSIX advisory locks and survive worker failure without stale ownership.
    lock_dir=out.parent/".locks";lock_dir.mkdir(exist_ok=True)
    with (lock_dir/f"shard_{row['shard_id']:03}.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        sources=implementation();links=(Path(root)/row["links_relpath"]).resolve()
        require(sha(links)==row["links_sha256"],"input hash mismatch")
        if valid_file(out,row,sources):return "reused"
        start=time.monotonic();stage={}
        with server(binary,links,row,events) as solve:
            leaf=solve(row["theta_leaf"],6)
            stage["leaf_sec"]=time.monotonic()-start
            opt=None;disp=None
            if row["run_twist_min"]:
                t0=time.monotonic();cur=compact(leaf);steps=[]
                def brent_solve(theta,k):return solve(theta,k,tol=BRENT_TOL)
                for sweep in range(2):
                    for mu in range(4):
                        cur,step=line_minimum(brent_solve,cur["theta"],cur,mu);step["sweep"]=sweep;steps.append(step)
                final_solve=solve(cur["theta"],6)
                require(abs(final_solve["modes"][0]["sigma"]-cur["sigma"][0])<3e-6,"two/six-mode branch disagreement")
                opt=dict(steps=steps,solve=final_solve)
                stage["minimization_sec"]=time.monotonic()-t0
            if row["run_dispersion"]:
                t0=time.monotonic();disp=[]
                theta=opt["solve"]["theta"];s0=opt["solve"]["modes"][0]["sigma"]
                for mu in range(4):
                    minus=compact(solve(shifted(theta,mu,-DTH),2));plus=compact(solve(shifted(theta,mu,DTH),2))
                    a,b=minus["sigma"][0],plus["sigma"][0];rad=.5*(a*a+b*b)-s0*s0
                    disp.append(dict(mu=mu,dth=DTH,minus=minus,plus=plus,radicand=rad,
                                     velocity=math.sqrt(max(0.,rad))/math.sin(DTH),asymmetry=abs(a-b)))
                stage["dispersion_sec"]=time.monotonic()-t0
        stage["total_sec"]=time.monotonic()-start
        result=dict(schema=SCHEMA,row=row,source_sha256=sources,binary_sha256=sha(binary),leaf=leaf,minimum=opt,
                    dispersion=disp,wall_time=stage)
        result["payload_sha256"]=fingerprint(result)
        validate(result,row,sources);atomic_json(out,result)
    return "computed"

def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root",type=Path,default=ROOT);cli.add_argument("--manifest",type=Path)
    cli.add_argument("--binary",type=Path,required=True);cli.add_argument("--shard-id",type=int,required=True)
    cli.add_argument("--output",type=Path,required=True)
    cli.add_argument("--events",type=Path,help="Optional append-only per-evaluation scratch log")
    args=cli.parse_args();rows=manifest_rows(args.manifest or args.root/CONTROLS/"shards.json")
    require(0<=args.shard_id<len(rows),"shard ID range")
    print(run(rows[args.shard_id],args.root,args.binary,args.output,args.events),args.output,flush=True)
if __name__=="__main__":main()
