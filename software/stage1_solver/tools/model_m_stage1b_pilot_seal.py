"""Audit under the M1b guard, then close the byte envelope after the audit service exits."""
import ast
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[3]
KEY="model_m_stage1b_pilot"
POOL="model-m-stage1b-pilot"
LEDGER=ROOT/"research/pde_ledger_v3/_measurements"
DATA=LEDGER/(KEY+"_data")
RUN=ROOT/"_scratch/s11c"/POOL
TOOLS=ROOT/"software/stage1_solver/tools"
REPORTS=ROOT/"software/stage1_solver/reports"
DOCS=[REPORTS/(KEY+".md"),REPORTS/(KEY+"_methods.md")]
MANIFEST=LEDGER/(KEY+".json")
CHECKSUM=MANIFEST.with_suffix(".sha256")
HEADS=["b41113d943c1201bbb0d64b2040c28c22e3c0d88","68e731d5b42d6862df1cf79a8a67b8d3eb152b0b",
       "2460a2c7a7fb263bdca9126234f55fc28b8da162"]
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p): return json.loads(p.read_text())
def dump(p,item): p.write_text(json.dumps(item,indent=2,ensure_ascii=False)+"\n")
def relative(p): return str(p.relative_to(ROOT))
def require(ok,reason):
    if not ok: raise ValueError(reason)
def git(*args): return subprocess.check_output(["git",*args],cwd=ROOT,text=True).strip()
def links():
    return [((f.parent/ref).resolve(),ref) for f in DOCS for ref in re.findall(r'\]\(([^\s)]+)\)',f.read_text())]
def inspect_job(name):
    src=RUN/name
    dst=DATA/"receipts"/name
    shutil.copytree(src,dst)
    for f in src.iterdir(): require(sha(f)==sha(dst/f.name),"receipt copy "+str(f))
    inv=load(dst/"invocation.json");limits=load(dst/"limit-validation.json")
    dur=load(dst/"duration-validation.json");exitrec=load(dst/"outcome.json");child=load(dst/"child-outcome.json")
    samples=[json.loads(s) for s in (dst/"resource-samples.jsonl").read_text().splitlines()]
    actual=limits["actual"]; mb=4 if name=="wolfram" else 2
    require(inv["pool"]==POOL and inv["memoryMax"]==mb*2**30 and limits["verified"] and
            actual["memory.max"]==str(mb*2**30) and actual["memory.swap.max"]=="0" and
            all(int(s["memory.swap.current"])==0 for s in samples),"guard "+name)
    require(exitrec["limitsVerified"] and exitrec["exitCode"]==child["exitCode"]==0 and
            dur["verified"] and dur["actual"]["RuntimeMaxUSec"]=="infinity" and
            dur["wallDeadlineSeconds"] is None and dur["inactivityDeadlineSeconds"] is None,"outcome "+name)
    cmd=["python3","scripts/s11c_guarded_run.py","--pool",POOL,"--memory-gib",str(mb)]
    msg=[]
    if name=="wolfram":
        require(actual["pids.max"]=="64","Wolfram tasks cap")
        msg=re.findall(r'(?m)^[\w$]+::[\w$]+:',(dst/"stdout").read_text()+(dst/"stderr").read_text())
        require(msg==load(DATA/"wolfram.json")["kernel_messages"]==[] and
                '" messages "0' in (dst/"stdout").read_text(),"kernel messages")
        cmd+=["--tasks-max","64"]
    deps={"screen":["bz.cpp"],"checks":["response.cpp"],"matching":[],"figure":[],"figure-layout":[]}
    sources=[ROOT/item for item in inv["command"] if item.startswith("software/")]
    sources += [TOOLS/(KEY+"_"+s) for s in deps.get(name,[])]
    original=None
    if name=="figure":
        preview=RUN/"figure-v1-source"
        preserved=DATA/"first_render_source.py.txt"
        shutil.copyfile(preview/(KEY+"_figure.py"),preserved)
        sources=[preserved]
        original=sha(preview/(KEY+".png"))
    numbers={relative(f):sha(f) for f in sources}
    return dict(guard_command=cmd+["--log-directory",relative(src),"--"]+inv["command"],
                source_sha256=numbers,preview_image_sha256=original,
                invocation=relative(dst/"invocation.json"),outcome=relative(dst/"outcome.json"),
                started_utc=inv["startedUtc"],last_resource_sample=samples[-1]["utc"],
                child_exit_code=child["exitCode"],peak_bytes=max(int(s["memory.peak"]) for s in samples),
                sampled_swap_max_bytes=0,resource_samples=len(samples),kernel_messages=msg)
def current_heads():
    require(git("branch","--show-current")=="ledger-v3-rebuild","branch")
    require([git("rev-parse",ref) for ref in ["HEAD","HEAD^","HEAD^^"]]==HEADS,"commit ancestry")
    require(not git("status","--porcelain=v1","--untracked-files=no"),"tracked changes")
def audit():
    current_heads()
    require(not MANIFEST.exists() and not CHECKSUM.exists(),"existing seal")
    jobs={name:inspect_job(name) for name in ["sympy","wolfram","screen","checks","matching","figure","figure-layout"]}
    sources=sorted(TOOLS.glob(KEY+"_*"))
    py=[p for p in sources if p.suffix==".py"]
    num_assert=sum(isinstance(node,ast.Assert) for p in py for node in ast.walk(ast.parse(p.read_text())))
    wolfram=[p for p in sources if p.suffix==".wl"]
    calls=sum(len(re.findall(r'\b(?:Off|Quiet|Check)\s*\[',p.read_text())) for p in wolfram)
    require(not num_assert and not calls,"source audit")
    sym=load(DATA/"sympy.json"); wl=load(DATA/"wolfram.json")
    require(len(sym["si"])==len(wl["si"])==12 and all(r[-1]==[0]*4 for r in sym["si"]+wl["si"]),
            "SI counts and residuals")
    require(len(sym["corner_masses"])==len(wl["corner_masses"])==32,"Wilson corners")
    report_links=links()
    require(all(p==MANIFEST or p.exists() for p,_ in report_links),"report link")
    files=[*sources,*DOCS,REPORTS/"figures"/(KEY+".png"),ROOT/"scripts/s11c_guarded_run.py",
           *sorted(p for p in DATA.rglob("*") if p.is_file())]
    record=dict(schema="model-m-m1b-stop-v1",M1B_LOCK_HEAD=HEADS[0],M1_STOP_HEAD=HEADS[1],M1_LOCK_HEAD=HEADS[2],
                branch="ledger-v3-rebuild",disposition={"M1b.1":"partial; signed Wilson pressure gate failed",
                "M1b.2":"unrun","M1b.3":"unrun"},guard_receipts=jobs,
                counts=dict(serial_wolfram_runs=len(wolfram),wolfram_messages=0,suppression_calls=calls,
                stage_python_scripts=len(py),python_asserts=num_assert,si_balances_per_engine=12,
                wilson_corners_per_engine=32,report_links=len(report_links),broken_report_links=0,
                mc_ensembles=0),sha256={relative(p):sha(p) for p in sorted(files)})
    dump(RUN/"inventory.json",record)
    print("audited jobs",len(jobs),"pre-envelope files",len(files))
def verify():
    obj=load(MANIFEST)
    require(CHECKSUM.read_text().split()==[sha(MANIFEST),MANIFEST.name],"manifest checksum")
    for name,digest in obj["sha256"].items(): require(sha(ROOT/name)==digest,"payload "+name)
    require(all(p.exists() for p,_ in links()),"sealed link")
    print(json.dumps(dict(manifest_sha256=sha(MANIFEST),counts=obj["counts"]),indent=2))
def seal():
    require(not MANIFEST.exists() and not CHECKSUM.exists(),"existing seal")
    current_heads()
    record=load(RUN/"inventory.json")
    record["guard_receipts"]["audit"]=inspect_job("audit")
    for p in sorted((DATA/"receipts/audit").iterdir()): record["sha256"][relative(p)]=sha(p)
    jobs=list(record["guard_receipts"].values())
    counts=record["counts"]
    counts.update(guarded_jobs=len(jobs),verified_guard_receipts=len(jobs),exit_zero=sum(r["child_exit_code"]==0 for r in jobs),
                  zero_swap_guards=len(jobs),maximum_sampled_swap_bytes=max(r["sampled_swap_max_bytes"] for r in jobs),
                  resource_samples=sum(r["resource_samples"] for r in jobs),hashed_files=len(record["sha256"]))
    record["sealed_utc"]=datetime.now(timezone.utc).isoformat()
    dump(MANIFEST,record);CHECKSUM.write_text(sha(MANIFEST)+"  "+MANIFEST.name+"\n")
    verify()
if __name__=="__main__":
    actions={"--audit":audit,"--seal":seal,"--verify":verify}
    if len(sys.argv)!=2 or sys.argv[1] not in actions: raise SystemExit("choose --audit, --seal or --verify")
    actions[sys.argv[1]]()
