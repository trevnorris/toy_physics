"""Seal the blind evidence and bind the final guard receipt after its cgroup has closed."""
import ast
import importlib.metadata
import json
import os
from pathlib import Path
import re
import resource
import subprocess
import sys
from path_a_stage3_a3b_common import A2,D,G,HEAD,M,P,PINS,REPORTS,ROOT,S,TOOLS,launch,output,read,rel,sha,verify

SEAL=G/(P+"_seal")
PAYLOAD=S/(P+"_prepared.json")
MANIFEST=M/(P+".json")
CHECKSUM=M/(P+".json.sha256")
FIG=REPORTS/"figures"/(P+".png")
def load(p):return json.loads(p.read_bytes())
def item(p):return dict(path=rel(p),bytes=p.stat().st_size,sha256=sha(p))
def write_new(p,obj):
    with p.open("x") as f:json.dump(obj,f,indent=2,allow_nan=False);f.write("\n")
def receipt(p):
    inv=load(p/"invocation.json");result=load(p/"outcome.json");limits=load(p/"limit-validation.json");runtime=load(p/"duration-validation.json")
    with (p/"resource-samples.jsonl").open() as f:samples=[json.loads(i) for i in f]
    actual=limits["actual"]
    max_swap=max(int(s["memory.swap.current"]) for s in samples)
    if (not (result["limitsVerified"] and limits["verified"] and runtime["verified"]) or inv["pool"]!="path-a-stage3-a3b"
            or inv["wallDeadlineSeconds"] is not None or inv["inactivityDeadlineSeconds"] is not None or actual["memory.swap.max"]!="0"
            or inv["swapMax"]!=0 or max_swap or runtime["actual"]["RuntimeMaxUSec"]!="infinity"):raise ValueError(p)
    r=dict(id=p.name,invocation=inv,outcome=result,limitsVerified=True,limits=actual,duration=runtime,
           sampledMemoryHWMBytes=max(int(s["memory.current"]) for s in samples),kernelCgroupHWMBytes=max(int(s["memory.peak"]) for s in samples),
           sampledSwapHWMBytes=max_swap,resourceSampleWindow=[samples[0]["utc"],samples[-1]["utc"]],sampleCount=len(samples),
           cpuDeadlineRequested=None,guardArtifacts=[item(f) for f in sorted(p.iterdir()) if f.is_file()])
    if inv["command"][0]=="wolframscript":
        lines=(ROOT/inv["command"][-1]).read_text().splitlines()
        last=json.loads(lines[-1]);markers=sum("::" in line for name in ("stderr","stdout") for line in (p/name).read_text().splitlines())
        if last["object"]!="kernel_messages" or last["value"]["count"] or markers or actual["pids.max"]!="64" or inv["tasksMax"]!=64 or result["exitCode"]:
            raise ValueError("Kernel hygiene: "+p.name)
        r.update(wolframKernelMessages=last["value"]["count"],transcriptMarkerLines=markers)
    return r
def summary(runs):
    return dict(sampledMemoryHWMBytes=max(r["sampledMemoryHWMBytes"] for r in runs),kernelCgroupHWMBytes=max(r["kernelCgroupHWMBytes"] for r in runs),
                sampledSwapHWMBytes=max(r["sampledSwapHWMBytes"] for r in runs),limitsVerified=all(r["limitsVerified"] for r in runs))
def prepare():
    if Path(os.environ["S11C_POOLED_GUARD_MANIFEST"]).resolve()!=SEAL/"invocation.json":raise ValueError("Incorrect seal guard")
    verify()
    coverage=read("measure")[-1];ver=read("verification")[-1]
    if coverage["object"]!="coverage" or not coverage["all_checks"] or not ver["complete"]:raise ValueError("Incomplete coverage")
    runs=[receipt(p) for p in sorted(G.glob(P+"_*")) if p!=SEAL]
    failed=[r["id"] for r in runs if r["outcome"]["exitCode"]]
    if set(failed)!={P+"_bath_rad",P+"_bath_dust"} or any(output(k).stat().st_size for k in ("bath_rad","bath_dust")):
        raise ValueError("Unexpected execution history")
    wl=sorted((r for r in runs if "wolframKernelMessages" in r),key=lambda r:r["invocation"]["startedUtc"])
    if any(a["resourceSampleWindow"][1]>=b["invocation"]["startedUtc"] for a,b in zip(wl,wl[1:])):raise ValueError("Overlapping Wolfram kernels")
    inspection=load(S/(P+"_inspection.json"))
    if not inspection["visuallyInspected"] or inspection["sha256"]!=sha(FIG):raise ValueError("Figure inspection")
    docs=[REPORTS/(P+".md"),REPORTS/(P+"_methods.md")]
    for doc in docs:
        for target in re.findall(r"\]\(([^)]+)\)",doc.read_text()):
            linked=(doc.parent/target).resolve()
            if linked!=MANIFEST and not linked.is_file():raise ValueError("Broken report link: "+target)
    scripts=sorted(p for p in TOOLS.glob(P+"_*") if p.is_file())
    for f in scripts:
        if f.suffix==".py" and any(isinstance(n,ast.Assert) for n in ast.walk(ast.parse(f.read_text()))):raise ValueError(f)
    for snap in S.glob(P+"_*_pin.json"):
        obj=load(snap)
        if obj["head"]!=HEAD or obj["stageA2"]!=A2 or obj["inputs"]!={rel(p):v for p,v in PINS.items()}:raise ValueError(snap)
        if any(sha(ROOT/n)!=h for n,h in obj["sources"].items()):raise ValueError("Pinned source changed: "+snap.name)
    artifacts=scripts+docs+[FIG]+sorted(D.glob(P+"_*.jsonl"))+[p for p in sorted(S.iterdir()) if p.is_file() and p!=PAYLOAD]
    # The independent sign proof used the archived Arb installation from the A3a checkpoint.
    old_manifest=M/"path_a_stage3_a3a.json"
    deps=load(old_manifest)["arithmeticRuntime"]
    if any(sha(ROOT/r["path"])!=r["sha256"] for r in deps):raise ValueError("Arb runtime digest")
    parent=subprocess.check_output(["git","rev-parse","HEAD^"],text=True).strip()
    branch=subprocess.check_output(["git","branch","--show-current"],text=True).strip()
    if branch!="ledger-v3-rebuild" or parent!="c7ed4d062c31494af4524557bdb432f7d8ecc9ad":raise ValueError("Checkpoint chain")
    manifest=dict(stage="Path A Stage A3b / Fork B",A3A_HEAD=HEAD,LOCK_HEAD=HEAD,A3AParent=parent,stageA2=A2,branch=branch,
        baselineA3aManifest=item(old_manifest),immutableInputs=[item(p) for p in PINS],stageComplete=True,scientificCalculationsComplete=True,
        reviewLaunched=False,stageA3bResultsCommitted=False,coverage=coverage,programVerification=ver,
        conventions=dict(signature="+---",curvature="opposite-standard Lorentzian",c=1,sixA=1,spatialCurvature=0,a_i=1e-7,
                         initialRadiation=1e24,initialDust=1e20,Tobs=1e4,rhoVCalibration=0,epsilon0=1,xi=1,qMin=1,q0="sqrt(3)",mu0="sqrt(3)-1"),
        grid=dict(shifts=[0,-.5,.1,1,10],w=["1/3","0"],fractions=[0,.01,.05,.1,.5,5],rates=[1e-4,1,1e4,1e8],gain=1,
                  c1=[0,1],c2=1,kappaX=[-1,-.1,.1,1],Xi=[0,.01,1],betaOverMu0=[.1,1,10],psi_i=0,psiDot_i=[0,1]),
        scientificArtifacts=[item(p) for p in sorted(set(artifacts))],arithmeticRuntime=deps,
        pythonVersions={p:importlib.metadata.version(p) for p in ("numpy","scipy","sympy","matplotlib")},
        pool="path-a-stage3-a3b",deadlines=dict(wall=None,cpu=None,inactivity=None,sealProcessRlimitCpu=list(resource.getrlimit(resource.RLIMIT_CPU))),
        runs=runs,runCount=len(runs)+1,failedRunIds=failed,
        failedRunDisposition="Two supplemental Python record writers stopped on the same field-name collision before emitting a row. Fresh supplemental guards closed the lifetime budgets.",
        strictZeroMessageHistory=True,wolframRunCount=len(wl),wolframKernelMessages=0,wolframTranscriptMarkerLines=0,
        wolframSerial=True,wolframSampleWindows=[dict(run=r["id"],start=r["invocation"]["startedUtc"],window=r["resourceSampleWindow"]) for r in wl],
        figureInspection=inspection,sealProtocol="The guarded preparation authenticates its payload. The publisher verifies its digest and attaches the closed seal receipt.")
    write_new(PAYLOAD,manifest);print(sha(PAYLOAD),flush=True)
def publish():
    r=receipt(SEAL)
    if r["outcome"]["exitCode"] or (SEAL/"stdout").read_text().strip()!=sha(PAYLOAD):raise ValueError("Seal receipt mismatch")
    m=load(PAYLOAD);m["runs"].append(r);m["guardSummary"]=summary(m["runs"]);m["scientificArtifacts"].append(item(PAYLOAD))
    m["sealedUtc"]=r["resourceSampleWindow"][1]
    if len(m["runs"])!=m["runCount"]:raise ValueError("Closed guard count")
    if MANIFEST.exists():
        if load(MANIFEST)!=m:raise FileExistsError(MANIFEST)
    else:write_new(MANIFEST,m)
    digest=sha(MANIFEST);line=f"{digest}  {rel(MANIFEST)}\n"
    if CHECKSUM.exists():
        if CHECKSUM.read_text()!=line:raise FileExistsError(CHECKSUM)
    else:
        with CHECKSUM.open("x") as f:f.write(line)
    print(json.dumps(dict(A3A_HEAD=HEAD,manifestSHA256=digest,runCount=m["runCount"],wolfram=m["wolframRunCount"])))
if __name__=="__main__":
    if sys.argv[1:]==["--prepare"]:prepare()
    elif sys.argv[1:]==["--publish"]:publish()
    elif not sys.argv[1:]:
        launch("seal",[sys.executable,"-B",rel(Path(__file__).resolve()),"--prepare"])
        publish()
    else:raise SystemExit("Invoke without flags to perform the guarded seal")
