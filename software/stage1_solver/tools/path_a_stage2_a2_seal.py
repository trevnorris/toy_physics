"""Seal only the A2 artifacts and guard receipts. This program runs no physics."""
from datetime import datetime, timezone, timedelta
from pathlib import Path
import hashlib
import json
import subprocess

ROOT=Path(__file__).resolve().parents[3]
TOOLS=ROOT/"software/stage1_solver/tools"
REPORTS=ROOT/"software/stage1_solver/reports"
MEAS=ROOT/"research/pde_ledger_v3/_measurements"
PREFIX="path_a_stage2_a2"
RAW=MEAS/(PREFIX+"_data")
SCRATCH=ROOT/"_scratch"/PREFIX
BASE="276c43ad0232b651320075a1adbc07dbc217f2cd"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def relative(p):
    return str(p.relative_to(ROOT))


def record(p):
    return {"path":relative(p),"bytes":p.stat().st_size,"sha256":digest(p)}


def load(path):
    return json.loads(path.read_text())


def git(*args):
    return subprocess.check_output(["git",*args],cwd=ROOT,text=True).strip()


def main():
    cfg=load(TOOLS/(PREFIX+"_config.json"))
    head=git("rev-parse","HEAD")
    if head!=BASE or git("branch","--show-current")!=cfg["branch"]:
        raise RuntimeError("The pinned branch or HEAD changed.")
    for revision in cfg["commits"].values():
        subprocess.run(["git","merge-base","--is-ancestor",revision,head],cwd=ROOT,check=True)
    for p,want in cfg["sources"].items():
        if digest(ROOT/p)!=want:raise RuntimeError(p)
    for p in SCRATCH.glob("*.prelaunch.sha256"):
        for line in p.read_text().splitlines():
            checksum,target=line.split(maxsplit=1)
            if digest(ROOT/target)!=checksum:raise RuntimeError(target)
    files=sorted([*TOOLS.glob(PREFIX+"_*"),*RAW.glob("*"),*REPORTS.glob(PREFIX+"*.md"),
                 REPORTS/"figures"/(PREFIX+".png"),*SCRATCH.glob("*")])
    files=[p for p in files if p.is_file()]
    runs=[]
    for folder in sorted((ROOT/"_scratch/s11c").glob(PREFIX+"_*")):
        inv=load(folder/"invocation.json");outcome=load(folder/"outcome.json")
        lim=load(folder/"limit-validation.json");duration=load(folder/"duration-validation.json")
        samples=[json.loads(x) for x in (folder/"resource-samples.jsonl").read_text().splitlines()]
        wl=inv["command"][0]=="wolframscript"
        run=dict(id=folder.name,invocation=inv,outcome=outcome,limitsVerified=lim["verified"],
                 effectiveLimits=lim["actual"],duration=duration,
                 cpuDeadlineRequested=None,
                 sampledMemoryHWMBytes=max(int(s["memory.current"]) for s in samples),
                 kernelCgroupHWMBytes=max(int(s["memory.peak"]) for s in samples),
                 sampledSwapHWMBytes=max(int(s["memory.swap.current"]) for s in samples),
                 sampleCount=len(samples),guardArtifacts=[record(p) for p in sorted(folder.iterdir()) if p.is_file()])
        if outcome["exitCode"]:
            run["failure"]=(folder/"stderr").read_text()
        if wl:
            rows=[json.loads(x) for x in (ROOT/inv["command"][-1]).read_text().splitlines()]
            run["wolframMessageCount"]=int(rows[-1]["value"]["count"])
            run["kernelMessageMarkerLines"]=sum("::" in ln for name in ["stdout","stderr"] for ln in (folder/name).read_text().splitlines())
        runs.append(run)
    wolfram=sorted([r for r in runs if "wolframMessageCount" in r],key=lambda r:r["invocation"]["startedUtc"])
    windows=[]
    for r in wolfram:
        p=ROOT/"_scratch/s11c"/r["id"]/"resource-samples.jsonl"
        samples=[json.loads(x)["utc"] for x in p.read_text().splitlines()]
        windows.append([samples[0],samples[-1]])
    if any(a[1]>=b[0] for a,b in zip(windows,windows[1:])):raise RuntimeError("Wolfram lifetimes overlap")
    if any(not r["limitsVerified"] or not r["duration"]["verified"] or r["sampledSwapHWMBytes"]
           or r["effectiveLimits"]["memory.swap.max"]!="0" or r["invocation"]["pool"]!="path-a-stage2-a2"
           for r in runs):raise RuntimeError("Guard evidence incomplete")
    if any(r["wolframMessageCount"] or r["kernelMessageMarkerLines"] or r["invocation"]["tasksMax"]!=64 for r in wolfram):
        raise RuntimeError("Kernel receipt incomplete")
    manifest=dict(stage="P4-Path-A-vacuum / Stage A2",sealedUtc=datetime.now(timezone.utc).isoformat(),
        baseline=head,branch=cfg["branch"],prelaunch=cfg,projection=load(TOOLS/(PREFIX+"_projection_config.json")),
        status="Stopped at repository repair condition; ODE/BVP and Wolfram evidence complete; two supplemental SymPy objects un-emitted.",
        stageComplete=False,reviewLaunched=False,figureVisuallyInspected=True,
        measurements=relative(RAW),rawObjectFormat="incremental JSON Lines",
        failedRunIds=[r["id"] for r in runs if r["outcome"]["exitCode"]],
        missingSupplementalSymPyObjects=["feedback_local_frame","static_initial_tadpoles"],
        evidenceForSameTopics=["projected_sympy.jsonl","parents_sympy.jsonl","covariance_wolfram.jsonl","stationary_sympy.jsonl"],
        runCount=len(runs),wolframRunCount=len(wolfram),wolframSampleWindows=windows,
        hwmDefinition="Sampled maximum of memory.current and kernel-maintained memory.peak for the guarded job cgroup.",
        deadlines="No wall, CPU or inactivity timeout requested or set by A2. The guard verified RuntimeMaxUSec=infinity; it did not sample per-process RLIMIT_CPU.",
        immutableInputHashes={relative(p):digest(p) for p in [ROOT/"research/pde_ledger_v3/_measurements/path_b_stage1_b1_data/neutral_up.json.gz",
           ROOT/"research/papers/microscopic_brane_spin2/manuscript.tex"]},
        runs=runs,artifacts=[record(p) for p in files],
        seal="The companion .json.sha256 authenticates the manifest itself; the manifest authenticates payloads, local guard artifacts and preserved prelaunch records.")
    dest=MEAS/(PREFIX+".json");side=MEAS/(PREFIX+".json.sha256")
    with dest.open("x") as out:json.dump(manifest,out,indent=2,allow_nan=False);out.write("\n")
    with side.open("x") as out:out.write(digest(dest)+"  "+relative(dest)+"\n")
    reread=load(dest)
    for ref in reread["artifacts"]+[item for r in reread["runs"] for item in r["guardArtifacts"]]:
        if digest(ROOT/ref["path"])!=ref["sha256"]:raise RuntimeError(ref["path"])
    print(json.dumps({"runs":len(runs),"failed":manifest["failedRunIds"],"wolfram":len(wolfram),
                      "payloads":len(files),"sha256":digest(dest)}))


if __name__=="__main__":main()
