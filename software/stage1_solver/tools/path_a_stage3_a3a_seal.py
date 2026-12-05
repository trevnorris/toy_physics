"""Prepare the manifest under the guard, then bind that guard's closed receipt."""
from datetime import datetime,timezone
import ast
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from path_a_stage3_a3a_common import ROOT,DATA,PREFIX,LOCK,SCRATCH,SPECTRUM,SPECTRUM_SHA,sha
from path_a_stage3_a3a_launch import launch
guards=ROOT/"_scratch/s11c";meas=DATA.parent;reports=ROOT/"software/stage1_solver/reports"
tools=ROOT/"software/stage1_solver/tools";selfdir=guards/(PREFIX+"_seal")
out=meas/(PREFIX+".json");check=meas/(PREFIX+".json.sha256");payload=SCRATCH/(PREFIX+"_seal_payload.json")
def rel(p):return str(p.relative_to(ROOT))
def record(p):return dict(path=rel(p),bytes=p.stat().st_size,sha256=sha(p))
def load(p):return json.loads(p.read_text())
def lines(p):return [json.loads(l) for l in p.open()]
def receipt(p):
    inv=load(p/"invocation.json");status=load(p/"outcome.json");limits=load(p/"limit-validation.json");duration=load(p/"duration-validation.json")
    samples=lines(p/"resource-samples.jsonl");fields=limits["actual"]
    row=dict(id=p.name,invocation=inv,outcome=status,limitsVerified=limits["verified"],effectiveLimits=fields,duration=duration,
             sampledMemoryHWMBytes=max(int(s["memory.current"]) for s in samples),kernelCgroupHWMBytes=max(int(s["memory.peak"]) for s in samples),
             sampledSwapHWMBytes=max(int(s["memory.swap.current"]) for s in samples),sampleCount=len(samples),
             sampleWindow=[samples[0]["utc"],samples[-1]["utc"]],cpuDeadlineRequested=None,
             guardArtifacts=[record(f) for f in sorted(p.iterdir()) if f.is_file()])
    if not(row["limitsVerified"] and status["limitsVerified"] and duration["verified"] and fields["memory.swap.max"]=="0"
           and row["sampledSwapHWMBytes"]==0 and inv["pool"]=="path-a-stage3-a3a" and inv["wallDeadlineSeconds"] is None
           and inv["inactivityDeadlineSeconds"] is None and duration["actual"]["RuntimeMaxUSec"]=="infinity"):
        raise ValueError("Guard receipts failed for "+p.name)
    if inv["command"][0]=="wolframscript":
        wlout=ROOT/inv["command"][-1]
        last=lines(wlout)[-1]["value"]
        row.update(wolframMessages=last["count"],kernelMessageMarkerLines=sum("::" in l for key in ("stdout","stderr") for l in (p/key).read_text().splitlines()))
        if inv["tasksMax"]!=64 or fields["pids.max"]!="64":raise ValueError("Wolfram process limit")
    return row
def prepare():
    if Path(os.environ["S11C_POOLED_GUARD_MANIFEST"]).resolve()!=selfdir/"invocation.json":
        raise RuntimeError("Seal requires its guard")
    cfg=load(tools/(PREFIX+"_config.json"))
    if subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip()!=LOCK or sha(SPECTRUM)!=SPECTRUM_SHA:
        raise RuntimeError("Baseline changed")
    for target,digest in cfg["inputs"].items():
        if sha(ROOT/target)!=digest:raise ValueError(target)
    science=sorted(p for p in tools.glob(PREFIX+"_*") if p.is_file())
    for p in science:
        if p.suffix==".py" and any(isinstance(n,ast.Assert) for n in ast.walk(ast.parse(p.read_text()))):
            raise ValueError("Python target assertion: "+rel(p))
    runs=[];refusals=[]
    for p in sorted(guards.glob(PREFIX+"_*")):
        if p==selfdir or not p.is_dir():continue
        if not(p/"invocation.json").exists():
            refusals.append(dict(id=p.name,workerStarted=False,files=[record(f) for f in sorted(p.iterdir()) if f.is_file()]));continue
        runs.append(receipt(p))
    kernels=sorted((r for r in runs if "wolframMessages" in r),key=lambda r:r["invocation"]["startedUtc"])
    if any(a["sampleWindow"][1]>=b["invocation"]["startedUtc"] for a,b in zip(kernels,kernels[1:])):
        raise ValueError("Overlapping kernel windows")
    coverage=lines(DATA/(PREFIX+"_measure.jsonl"))[-1]
    revised=load(SCRATCH/(PREFIX+"_inspection.json"))
    fig=reports/"figures"/(PREFIX+".png")
    if sha(fig)!=revised["sha256"]:raise ValueError("Figure differs from inspection")
    extras=[p for p in SCRATCH.iterdir() if p.is_file() and p!=payload]
    artifacts=sorted(set(science+list(DATA.glob(PREFIX+"_*.jsonl"))+extras+[fig,reports/(PREFIX+".md"),reports/(PREFIX+"_methods.md")]))
    # Include exact distribution identity and native-library digests without packing the dependency twice.
    dependency=SCRATCH/(PREFIX+"_deps")
    depFiles=[p for p in dependency.rglob("*") if p.is_file() and (".so" in p.name or p.name in ("METADATA","RECORD"))]
    messages=sum(k["wolframMessages"] for k in kernels);failures=[r["id"] for r in runs if r["outcome"]["exitCode"]]
    result=dict(stage="Path A Stage A3a / Fork A",branch="ledger-v3-rebuild",LOCK_HEAD=LOCK,prelaunch=cfg,
                spectrum=dict(path=rel(SPECTRUM),sha256=SPECTRUM_SHA,exactZeroMode=True),reviewLaunched=False,
                scientificGridCoverage=coverage,stageComplete=(not coverage["unresolved"] and not messages and not failures),
                status="Scientific coverage and literal execution requirements are accounted separately.",
                strictZeroMessageHistory=(messages==0),wolframMessageCount=messages,wolframRunCount=len(kernels),
                wolframZeroMessageRuns=sum(k["wolframMessages"]==0 and not k["kernelMessageMarkerLines"] for k in kernels),
                wolframSampleWindows=[dict(run=k["id"],window=k["sampleWindow"],messages=k["wolframMessages"]) for k in kernels],
                failedRunIds=failures,prelaunchRefusals=refusals,runCount=len(runs)+1,runs=runs,
                deadlines="No wall, CPU or inactivity deadline requested. The guard verified unlimited systemd runtime; it did not measure per-process RLIMIT_CPU.",
                memoryHWM="Sampled maximum of memory.current and kernel-maintained cgroup memory.peak.",figureInspection=revised,
                scientificArtifacts=[record(p) for p in artifacts],arithmeticRuntime=[record(p) for p in sorted(depFiles)],
                sealProtocol="The guarded digest authenticates the prepared payload; the publisher adds the closed guard receipt and a detached SHA-256.")
    with payload.open("x") as f:json.dump(result,f,indent=2,allow_nan=False);f.write("\n")
    print(sha(payload),flush=True)
def publish():
    if out.exists() or check.exists():raise FileExistsError("A3a destination exists")
    r=receipt(selfdir)
    if r["outcome"]["exitCode"] or (selfdir/"stdout").read_text().strip()!=sha(payload):raise ValueError("Guarded payload mismatch")
    result=load(payload);result["runs"].append(r);result["scientificArtifacts"].append(record(payload));result["sealedUtc"]=datetime.now(timezone.utc).isoformat()
    if result["runCount"]!=len(result["runs"]):raise ValueError("Run count mismatch")
    with out.open("x") as f:json.dump(result,f,indent=2,allow_nan=False);f.write("\n")
    digest=sha(out)
    with check.open("x") as f:f.write(digest+"  "+rel(out)+"\n")
    print(json.dumps(dict(LOCK_HEAD=LOCK,manifestSHA256=digest,runCount=result["runCount"],wolframRuns=result["wolframRunCount"],historicalKernelMessages=result["wolframMessageCount"])))
if __name__=="__main__":
    if sys.argv[1:]==["--prepare"]:prepare()
    elif not sys.argv[1:]:
        launch("seal",[sys.executable,"-B",rel(Path(__file__).resolve()),"--prepare"])
        publish()
    else:raise SystemExit("Invoke without flags for the guarded seal")
