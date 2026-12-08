"""Validate collected shards, summarize independent replicas, and render the Phase 2 report."""
import argparse
import csv
from collections import defaultdict
import math
from pathlib import Path
from statistics import mean,stdev
from m1c_ext_worker import CONTROLS,ROOT,implementation,manifest_rows,read_json,require,sha,validate

def csvout(path,rows):
    if not rows:return
    with path.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def band(values):
    return mean(values),stdev(values)/math.sqrt(len(values)) if len(values)>1 else None

def width_fits(summary):
    results=[]
    for side in ("left","right"):
        for mass in (-.7,-.9,-1.1,-1.3,-1.5):
            for stage in ("leaf","minimum"):
                rr=sorted([r for r in summary if r["side"]==side and r["m"]==mass and
                            r["stage"]==stage and r["beta"]==1.27],key=lambda r:r["H"])
                if [r["H"] for r in rr]!=[4,6,8] or any(not r["sigma0_se"] for r in rr):continue
                def fitted(k):
                    x=[math.exp(-k*(r["H"]-4)) for r in rr]
                    wt=[1/r["sigma0_se"]**2 for r in rr]
                    amp=sum(a*b*r["sigma0"] for a,b,r in zip(wt,x,rr))/sum(a*b*b for a,b in zip(wt,x))
                    residual=sum(a*(r["sigma0"]-amp*b)**2 for a,b,r in zip(wt,x,rr))
                    return residual,amp
                lo,hi=0.,10.
                for _ in range(90):
                    a=lo+(hi-lo)/3;b=hi-(hi-lo)/3
                    if fitted(a)[0]<fitted(b)[0]:hi=b
                    else:lo=a
                k=min((0.,(lo+hi)/2,10.),key=lambda t:fitted(t)[0])
                results.append(dict(side=side,m=mass,stage=stage,inverse_length=k,
                    at_upper_limit=k==10.,amplitude_at_H4=fitted(k)[1],chi2_decay=fitted(k)[0],dof_decay=1,
                    chi2_constant=fitted(0)[0],dof_constant=2))
    return results

def figure(path,summary,levels,velocities):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    f,axes=plt.subplots(2,2,figsize=(10,7),layout="constrained")
    a,b,c,d=axes.ravel()
    display_h=max(r["H"] for r in levels if r["beta"]==1.27)
    for side,color in (("left","#24678a"),("right","#a64b2e")):
        for stage,line in (("leaf","--"),("minimum","-")):
            rows=sorted((r for r in summary if r["side"]==side and r["m"]==-1.1 and r["beta"]==1.27 and r["stage"]==stage),key=lambda r:r["H"])
            if not rows:continue
            a.errorbar([r["H"] for r in rows],[r["sigma0"] for r in rows],yerr=[r["sigma0_se"] or 0 for r in rows],
                    fmt="o"+line,color=color,label=side+" "+stage)
        subset=[r for r in levels if r["H"]==display_h and r["beta"]==1.27 and r["m"]==-1.1 and r["side"]==side and r["stage"]=="minimum"]
        for k in range(6):
            sig=[r["sigma"] for r in subset if r["k"]==k]
            if sig:b.errorbar(k+(-.07 if side=="left" else .07),mean(sig),yerr=band(sig)[1] or 0,color=color,fmt="o",label=side if k==0 else None)
        for mu in range(4):
            vals=[r["velocity"] for r in velocities if r["H"]==display_h and r["beta"]==1.27 and r["side"]==side and r["mu"]==mu]
            if vals:c.errorbar(mu+(-.07 if side=="left" else .07),mean(vals),yerr=band(vals)[1] or 0,color=color,fmt="o",label=side if mu==0 else None)
        r=[v for v in levels if v["k"]==0 and v["stage"]=="minimum" and v["H"]==display_h and v["rep"]==0 and v["side"]==side and v["m"]==-1.1]
        if r:
            import json
            p=json.loads(r[0]["p_v"]);d.plot(range(-12,12),[p[j%24] for j in range(-12,12)],color=color,label=side)
    for ax,title,x,y in [(a,"A   Lowest gap at interior mass −1.1","H/a","Lowest singular value"),(b,f"B   Six-mode spectrum, H/a = {display_h}","Mode index","Singular value"),
        (c,f"C   Symmetric twist probes, H/a = {display_h}","Parallel direction","Velocity in lattice units"),(d,"D   Replica 0, optimized twists","Layer w/a","Right-mode probability")]:
        ax.set(title=title,xlabel=x,ylabel=y);ax.spines[["top","right"]].set_visible(False)
        if ax.get_legend_handles_labels()[0]:ax.legend(fontsize=8)
    c.set_xticks(range(4),["t","x","y","z"]);f.savefig(path,dpi=190);plt.close(f)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=ROOT);p.add_argument("--shards",type=Path,required=True)
    p.add_argument("--output",type=Path);p.add_argument("--report",type=Path)
    p.add_argument("--figure",type=Path);p.add_argument("--tables-only",action="store_true")
    p.add_argument("--smoke-preview",action="store_true",help="Single saved smoke JSON; write only to explicit scratch output")
    args=p.parse_args();root=args.root.resolve();controls=root/CONTROLS
    rows=manifest_rows(controls/"shards.json");sources=implementation()
    dest=args.output or controls/"phase2";reports=root/"software/stage1_solver/reports"
    report=args.report or reports/"model_m_stage1c_ext.md";png=args.figure or reports/"figures/model_m_stage1c_ext.png"
    if args.smoke_preview:
        require(args.output and args.output.resolve().is_relative_to(root/"_scratch"),"smoke outputs must be under scratch")
        report=dest/"smoke_preview.md";png=dest/"smoke_preview.png"
        rr=read_json(args.shards);pairs=[(rows[rr["row"]["shard_id"]],rr)]
    else:
        checked={}
        for line in (args.shards/"sha256sums.txt").read_text().splitlines():
            digest,name=line.split(maxsplit=1);require(name not in checked,"duplicate output checksum");checked[name]=digest
        require(set(checked)=={f"shard_{i:03d}.json" for i in range(160)},"incomplete output manifest")
        pairs=[]
        for row in rows:
            path=args.shards/f"shard_{row['shard_id']:03d}.json"
            require(sha(path)==checked[path.name],f"changed output: {path}")
            pairs.append((row,read_json(path)))
    parent=root/"research/pde_ledger_v3/_measurements/model_m_stage1c.json"
    require(sha(parent)=="53076de1efbbb1049286c567bab8c8193c3617e86765eae401a91cdeaa0c7843","parent integrity")
    original=root/"research/pde_ledger_v3/_measurements/model_m_stage1c_data/wall_metrics.csv"
    require(sha(original)==read_json(parent)["sha256"][str(original.relative_to(root))],"baseline integrity")
    with original.open() as f:baseline={(r["name"],float(r["m"])):r for r in csv.DictReader(f)}
    mf={(r["snapshot"],r["m_in"]):r for r in read_json(controls/"meanfield.json")}
    import json
    levels=[];velocities=[];comparisons=[];groups=defaultdict(list);evaluations=[]
    for row,res in pairs:
        validate(res,row,sources)
        tag=dict(id=row["shard_id"],beta=row["beta_in"],H=row["H"],rep=row["replica"],m=row["m_in"],side=row["side"])
        key=row["snapshot"],row["m_in"];old=baseline[key];control=mf[key]
        for stage,sol in (("leaf",res["leaf"]),("minimum",res["minimum"]["solve"] if res["minimum"] else None)):
            if sol is None:continue
            modes=sol["modes"];sig=[x["sigma"] for x in modes]
            comparisons.append(dict(**tag,stage=stage,raw=float(old["raw0"]),core=float(old["comp0"]),mf=control["sigma"][0],
                sigma0=sig[0],sigma1_over_0=sig[1]/sig[0],sigma4_minus_3=sig[4]-sig[3],
                chosen_wall=modes[0]["v"]["dominant_wall"],theta=json.dumps(sol["theta"])))
            groups[(tag["beta"],tag["H"],tag["m"],tag["side"],stage)].append(comparisons[-1])
            for k,mode in enumerate(modes):
                rec=dict(**tag,stage=stage,k=k,sigma=mode["sigma"],left_residual=mode["left_residual"],rel_residual=mode["rel_residual"],normal_residual=mode["normal_residual"],tol=sol["tol"],normal_floor=sol["normal_floor"])
                for vec in ("v","u"):
                    desc=mode[vec]
                    for key2 in ("p","g","window_weights","chirality","dominant_wall","center","exterior"):
                        value=desc[key2];rec[key2+"_"+vec]=json.dumps(value) if isinstance(value,list) else value
                levels.append(rec)
        if res["minimum"]:
            for i,step in enumerate(res["minimum"]["steps"]):
                for e in step["evaluations"]:evaluations.append(dict(**tag,step=i,mu=step["mu"],delta=e["delta"],
                    reused=e["reused_start"],theta=json.dumps(e["theta"]),sigma0=e["sigma"][0],matvecs=e["n_matvecs"],tol=e["tol"],normal_floor=e["normal_floor"]))
        for v in res["dispersion"] or []:
            velocities.append(dict(**tag,mu=v["mu"],velocity=v["velocity"],asymmetry=v["asymmetry"],
                   sigma_plus=v["plus"]["sigma"][0],sigma_minus=v["minus"]["sigma"][0],radicand=v["radicand"],meanfield=control["v_F_MF"]))
    summary=[]
    for key,rs in sorted(groups.items()):
        x=dict(zip(("beta","H","m","side","stage"),key),n=len(rs))
        require(len({r["rep"] for r in rs})==len(rs),"replica duplication")
        for metric in ("sigma0","raw","core","mf","sigma1_over_0","sigma4_minus_3"):
            x[metric],x[metric+"_se"]=band([r[metric] for r in rs])
        x["aligned_replicas"]=sum(r["chosen_wall"]==x["side"] for r in rs)
        summary.append(x)
    vs=[]
    for key in sorted({(r["beta"],r["H"],r["side"],r["mu"]) for r in velocities}):
        rs=[r for r in velocities if (r["beta"],r["H"],r["side"],r["mu"])==key]
        value,se=band([r["velocity"] for r in rs]);vs.append(dict(zip(("beta","H","side","mu"),key),n=len(rs),velocity=value,se=se,
                 mf=mean(r["meanfield"] for r in rs),mean_asymmetry=mean(r["asymmetry"] for r in rs),
                 clipped=sum(r["radicand"]<0 for r in rs)))
    dest.mkdir(parents=True,exist_ok=True);report.parent.mkdir(parents=True,exist_ok=True)
    for name,data in [("modes",levels),("comparisons",comparisons),("replicas",summary),("velocities",velocities),
                      ("velocity_summary",vs),("coordinate_evaluations",evaluations),("width_fits",width_fits(summary))]:csvout(dest/(name+".csv"),data)
    title="Single-shard smoke preview" if args.smoke_preview else "Stage M1c-ext finite-volume results"
    lines=["# "+title,"","[4+1D SUBSTRATE INPUT] Uniform twists and smooth Wilson masses on the archived quenched lattice. Velocities use the symmetric ±0.05 rad/link stencil.",
          "",f"[DERIVED] {len(pairs)} validated shard results. Each side is a paired intervention on the same gauge field. Replica errors are conditional standard errors. Two bounded coordinate sweeps give a numerical minimum in that search, with no global optimality certificate.",
          "","| βᵢₙ | H/a | mass | side | stage | n | raw σ₀ | core σ₀ | fitted σ₀ ± SE | σ₄ − σ₃ | aligned |",
          "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in summary:
        se="—" if r["sigma0_se"] is None else f"{r['sigma0_se']:.2g}"
        lines.append(f"| {r['beta']} | {r['H']} | {r['m']} | {r['side']} | {r['stage']} | {r['n']} | {r['raw']:.4g} | {r['core']:.4g} | {r['sigma0']:.4g} ± {se} | {r['sigma4_minus_3']:.4g} | {r['aligned_replicas']} |")
    lines+=["","[DERIVED] Width fits use the independent replica errors at fixed side and mass. The smooth mean-field reference has no gauge holonomy. Finite-difference velocities refer to the lowest singular branch; branch crossings and directional asymmetry limit a single-cone interpretation.","",
            "| βᵢₙ | H/a | side | direction | v | SE | MF | mean asymmetry | clipped radicands |","|---|---|---|---|---|---|---|---|---|"]
    for r in vs:
        se="—" if r["se"] is None else f"{r['se']:.2g}"
        lines.append(f"| {r['beta']} | {r['H']} | {r['side']} | {'txyz'[r['mu']]} | {r['velocity']:.4g} | {se} | {r['mf']:.4g} | {r['mean_asymmetry']:.3g} | {r['clipped']} |")
    report.write_text("\n".join(lines)+"\n")
    if not args.tables_only:
        png.parent.mkdir(parents=True,exist_ok=True);figure(png,summary,levels,velocities)
if __name__=="__main__":main()
