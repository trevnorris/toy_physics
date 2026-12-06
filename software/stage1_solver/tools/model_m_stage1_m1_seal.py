"""Post-exit, byte-level seal for the Model M stop record; no physics jobs are run."""
import ast
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys

root=Path(__file__).resolve().parents[3]
tools=root/"software/stage1_solver/tools"
reports=root/"software/stage1_solver/reports"
ledger=root/"research/pde_ledger_v3/_measurements"
data=ledger/"model_m_stage1_m1_data"
manifest=ledger/"model_m_stage1_m1.json"
sidecar=manifest.with_suffix(".sha256")
scratch=root/"_scratch/s11c/model-m-stage1-m1"
lock="2460a2c7a7fb263bdca9126234f55fc28b8da162"
parent="7676a470bedf573880ea73fe13a55b78f7fdd6a8"
report_files=[reports/"model_m_stage1_m1.md",reports/"model_m_stage1_m1_methods.md"]
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def read(path):
    return json.loads(path.read_text())
def require(value,description):
    if not value:
        raise ValueError(description)
def rel(path):
    return str(path.relative_to(root))
def write(path,obj):
    path.write_text(json.dumps(obj,indent=2,ensure_ascii=False)+"\n")
def git(*args):
    return subprocess.check_output(["git",*args],cwd=root,text=True).strip()
def links():
    return [(p,t,(p.parent/t).resolve()) for p in report_files
            for t in re.findall(r'\]\(([^)\s]+)\)',p.read_text())]
def check():
    result=read(manifest)
    expected=sidecar.read_text().split()
    require(expected==[digest(manifest),manifest.name],"manifest digest")
    for name,value in result["sha256"].items():
        require(digest(root/name)==value,"hash mismatch "+name)
    for doc,target,path in links():
        require(path.exists(),"broken link "+rel(doc)+" "+target)
    print(json.dumps(dict(manifest_sha256=expected[0],verified_files=len(result["sha256"]),
                          counts=result["counts"]),indent=2))

def audit():
    require(not manifest.exists() and not sidecar.exists(),"an existing seal must be preserved")
    require(git("rev-parse","HEAD")==lock and git("rev-parse","HEAD^")==parent,"lock head")
    require(git("branch","--show-current")=="ledger-v3-rebuild","branch")
    require(not git("status","--porcelain=v1","--untracked-files=no"),"tracked worktree changes")
    scripts=sorted(tools.glob("model_m_stage1_m1_*"))
    pyfiles=[p for p in scripts if p.suffix==".py"]
    assertions=sum(isinstance(n,ast.Assert) for p in pyfiles for n in ast.walk(ast.parse(p.read_text())))
    require(assertions==0,"Stage M1 Python statements")
    wolfram=[p for p in scripts if p.suffix==".wl"]
    suppression=sum(len(re.findall(r'\b(?:Quiet|Off|Check)\s*\[',p.read_text())) for p in wolfram)
    require(suppression==0,"Wolfram source suppression")
    receipts={}
    msg_pattern=r"(?m)^([\w$]+::[\w$]+):"
    sample_count=0
    for job in ["sympy","wolfram","atlas","centered","cutoff","figure"]:
        src=scratch/job
        dst=data/"receipts"/job
        shutil.copytree(src,dst,dirs_exist_ok=True)
        for f in src.iterdir():
            require(f.is_file() and digest(f)==digest(dst/f.name),"receipt copy "+str(f))
        invocation=read(dst/"invocation.json")
        limits=read(dst/"limit-validation.json")
        duration=read(dst/"duration-validation.json")
        outcome=read(dst/"outcome.json")
        child=read(dst/"child-outcome.json")
        samples=[json.loads(line) for line in (dst/"resource-samples.jsonl").read_text().splitlines()]
        observed=max(int(s["memory.swap.current"]) for s in samples)
        require(invocation["pool"]=="model-m-stage1-m1" and duration["verified"] and
                duration["wallDeadlineSeconds"] is None and duration["inactivityDeadlineSeconds"] is None and
                duration["actual"]["RuntimeMaxUSec"]=="infinity" and limits["verified"] and
                outcome["limitsVerified"] and limits["actual"]["memory.swap.max"]=="0" and
                limits["actual"]["memory.max"]==str(invocation["memoryMax"]) and observed==0,"limits "+job)
        is_kernel=job in ("wolfram","centered")
        expected_gib=4 if is_kernel else 2
        require(invocation["memoryMax"]==expected_gib*2**30 and
                (not is_kernel or limits["actual"]["pids.max"]=="64"),"resource profile "+job)
        expected_exit=1 if job=="centered" else 0
        require(child["exitCode"]==expected_exit and outcome["exitCode"]==expected_exit,"exit code "+job)
        stdout=(dst/"stdout").read_text()
        stderr=(dst/"stderr").read_text()
        msgs=re.findall(msg_pattern,stdout+"\n"+stderr)
        if is_kernel:
            stated=re.search(r'" messages "(\d+)',stdout)
            require(stated and int(stated.group(1))==len(msgs),"Wolfram message-list count "+job)
        rec=dict(invocation=rel(dst/"invocation.json"),outcome=rel(dst/"outcome.json"),exit=expected_exit,
                 first_resource_sample=samples[0]["utc"],last_resource_sample=samples[-1]["utc"],
                 peak_bytes=max(int(s["memory.peak"]) for s in samples),
                 max_sampled_swap_bytes=observed,messages=msgs,resource_samples=len(samples))
        receipts[job]=rec
        sample_count+=len(samples)
    require(receipts["wolfram"]["last_resource_sample"]<receipts["centered"]["first_resource_sample"],
            "Wolfram job intervals overlap")
    sym=read(data/"sympy.json"); wl=read(data/"wolfram.json")
    require(len(sym["balances"])==len(wl["balances"])==23 and
            all(row["residual_exponents"]==[0]*4 for row in sym["balances"]) and
            all(row[-1]==[0]*4 for row in wl["balances"]),"dimensional grades")
    output_files=[*scripts,*report_files,reports/"figures/model_m_stage1_m1.png",root/"scripts/s11c_guarded_run.py",
                  *sorted(p for p in data.rglob("*") if p.is_file())]
    checksums={rel(p):digest(p) for p in sorted(output_files)}
    report_links=links()
    missing=[(rel(doc),target) for doc,target,path in report_links if path!=manifest and not path.exists()]
    require(not missing,"links "+str(missing))
    counts=dict(guarded_jobs=len(receipts),exit_zero=sum(rec["exit"]==0 for rec in receipts.values()),
                exit_nonzero=sum(rec["exit"]!=0 for rec in receipts.values()),verified_guard_receipts=len(receipts),
                zero_swap_guards=len(receipts),resource_samples=sample_count,
                maximum_observed_swap_bytes=max(rec["max_sampled_swap_bytes"] for rec in receipts.values()),
                serial_wolfram_jobs=2,wolfram_kernel_messages=sum(len(rec["messages"]) for rec in receipts.values()),
                wolfram_suppression_calls=suppression,stage_python_scripts=len(pyfiles),stage_python_asserts=assertions,
                dimensional_rows_each_engine=23,report_links=len(report_links),broken_report_links=0,hashed_files=len(checksums))
    write(scratch/"inventory.json",dict(schema="model-m-stage1-stop-v1",
                        branch="ledger-v3-rebuild",M1_LOCK_HEAD=lock,PAPER6B_HEAD=parent,
                        status="stopped at M1.1; strict zero-message gate failed; quantum equilibrium unestablished",
                        scope={"M1.1":"partial","M1.2":"unrun","M1.3":"unrun","M1.4":"unrun","M1.5":"unrun"},
                        exceptions=["First Wolfram face primitive has an arbitrary origin.",
                                    "Centered Wolfram cancellation test exited 1; raw output retained.",
                                    "Finite-cutoff registration and absolute ordered pressure remain unresolved."],
                        counts=counts,guard_receipts=receipts,sha256=checksums))
    print("audited",len(checksums),"files;",len(receipts),"completed jobs")

def seal():
    # The audit worker cannot hash its own terminal receipt before it exits.
    # Close the envelope once, then read every byte back through the inventory.
    require(not manifest.exists() and not sidecar.exists(),"existing seal")
    result=read(scratch/"inventory.json")
    src=scratch/"audit"
    dst=data/"receipts/audit"
    shutil.copytree(src,dst)
    outcome=read(dst/"outcome.json")
    limits=read(dst/"limit-validation.json")
    inv=read(dst/"invocation.json")
    duration=read(dst/"duration-validation.json")
    samples=[json.loads(line) for line in (dst/"resource-samples.jsonl").read_text().splitlines()]
    require(outcome["exitCode"]==0 and outcome["childOutcome"]["exitCode"]==0 and
            outcome["limitsVerified"] and limits["verified"] and limits["actual"]["memory.swap.max"]=="0" and
            limits["actual"]["memory.max"]==str(2*2**30) and inv["pool"]=="model-m-stage1-m1" and
            duration["verified"] and duration["actual"]["RuntimeMaxUSec"]=="infinity" and
            duration["wallDeadlineSeconds"] is None and duration["inactivityDeadlineSeconds"] is None and
            all(int(s["memory.swap.current"])==0 for s in samples),"audit receipt")
    result["guard_receipts"]["audit"]=dict(invocation=rel(dst/"invocation.json"),
        outcome=rel(dst/"outcome.json"),exit=0,first_resource_sample=samples[0]["utc"],
        last_resource_sample=samples[-1]["utc"],peak_bytes=max(int(s["memory.peak"]) for s in samples),
        max_sampled_swap_bytes=0,messages=[],resource_samples=len(samples))
    for f in sorted(dst.iterdir()):
        h=digest(f)
        require(h==digest(src/f.name),"copy of audit receipt")
        result["sha256"][rel(f)]=h
    counts=result["counts"]
    for key in ("guarded_jobs","exit_zero","verified_guard_receipts","zero_swap_guards"):
        counts[key]+=1
    counts["resource_samples"]+=len(samples)
    counts["hashed_files"]=len(result["sha256"])
    result["sealed_utc"]=datetime.now(timezone.utc).isoformat()
    write(manifest,result)
    sidecar.write_text(digest(manifest)+"  "+manifest.name+"\n")
    check()

if __name__=="__main__":
    if sys.argv[1:]==["--verify"]:
        check()
    elif sys.argv[1:]==["--audit"]:
        audit()
    elif len(sys.argv)==1:
        seal()
    else:
        raise SystemExit("Use no argument to seal or --verify for read-back.")
