"""Seal the continuation and verify the original manifest against its three archived publication files."""
import ast
from datetime import datetime,timezone
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[3];KEY="model_m_stage1b_pilot";POOL="model-m-stage1b-pilot"
LEDGER=ROOT/"research/pde_ledger_v3/_measurements";DATA=LEDGER/(KEY+"_data")
CONT=DATA/"continuation";RUN=ROOT/"_scratch/s11c/model-m-stage1b-cont"
REPS=ROOT/"software/stage1_solver/reports";TOOLS=ROOT/"software/stage1_solver/tools"
DOCS=[REPS/(KEY+".md"),REPS/(KEY+"_methods.md")];FIG=REPS/"figures"/(KEY+".png")
ORIGINAL=LEDGER/(KEY+"_m1b1.json");EXPECTED="43c3838cc50e22489739c18233fa8a3bc5ed2cc9a98ffcbdfd850de71425c3ef"
MANIFEST=LEDGER/(KEY+".json");SIDE=MANIFEST.with_suffix(".sha256")
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(lambda:f.read(1<<20),b""):h.update(block)
    return h.hexdigest()
def load(p):return json.loads(p.read_text())
def dump(p,x):p.write_text(json.dumps(x,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
def need(ok,reason):
    if not ok:raise ValueError(reason)
def rel(p):return str(p.relative_to(ROOT))
def git(*args):return subprocess.check_output(["git",*args],cwd=ROOT,text=True).strip()
def old():
    need(sha(ORIGINAL)==EXPECTED,"archived manifest bytes")
    prev=load(ORIGINAL);relocated={}
    for name,digest in prev["sha256"].items():
        p=ROOT/name
        if p in [*DOCS,FIG]:p=DATA/"m1b1_archive"/p.name;relocated[name]=rel(p)
        need(sha(p)==digest,"original payload "+name)
    return prev,relocated
def links():
    # Current report links are interpreted relative to the current reports directory.
    return [(p.parent/ref).resolve() for p in DOCS for ref in re.findall(r'\]\(([^\s)]+)\)',p.read_text())]
def head():
    need(git("rev-parse","HEAD")=="b41113d943c1201bbb0d64b2040c28c22e3c0d88" and
         git("branch","--show-current")=="ledger-v3-rebuild","lock")
    need(not git("status","--porcelain","--untracked-files=no"),"modified tracked files")
DEPENDENCIES={
 "hom":["mc.cpp"],"slab":["mc.cpp"],"transition":[],"coexist":["mc.cpp","umbrella.cpp","transition.py"],
 "refinement":["mc.cpp","umbrella.cpp","refine.cpp","coexist.py","transition.py"],
 "fermion-prepare":["mc.cpp","scanbox.cpp","dirac.cpp"],"fermion-profile":["dirac.cpp"],"fermion-scan":["dirac.cpp"],
 "mass-summary":["spectra_summary.py","transition.py","singular.py"],"mass-refinement":["singular.py","dirac.cpp","transition.py","spectra_summary.py"],"observables":["transition.py"],"spectra-summary":["transition.py"],"multilevel":["mc.cpp","multilevel.cpp","observables.py","transition.py"],
 "multilevel-production":["mc.cpp","multilevel.cpp","observables.py","transition.py"],
 "static-refinement":["mc.cpp","surface.cpp","observables.py","transition.py","campaign.py"],
 "late-modes":["dirac.cpp","singular.py","spectra_summary.py","transition.py"],"final-figure":["transition.py"],"figure-layout":["transition.py"],
 "outcomes":["transition.py"],"figure":["transition.py"],"diagnostics":["transition.py","observables.py","singular.py","dirac.cpp"],"audit":[]}
def receipt(job):
    src=RUN/job;dst=CONT/"receipts"/job;shutil.copytree(src,dst,dirs_exist_ok=True)
    for f in src.iterdir():need(sha(f)==sha(dst/f.name),"receipt copy")
    inv=load(dst/"invocation.json");limit=load(dst/"limit-validation.json");dur=load(dst/"duration-validation.json")
    out=load(dst/"outcome.json");child=load(dst/"child-outcome.json");a=limit["actual"]
    samples=[json.loads(i) for i in (dst/"resource-samples.jsonl").read_text().splitlines()]
    expected=1 if job in ["multilevel","mass-refinement"] else 0
    need(out["exitCode"]==child["exitCode"]==expected and out["limitsVerified"] and limit["verified"],"outcome "+job)
    need(inv["pool"]==POOL and a["memory.swap.max"]=="0" and int(a["memory.max"])==inv["memoryMax"] and
         inv["memoryMax"] in [2*2**30,4*2**30] and max(int(s["memory.swap.current"]) for s in samples)==0,"resource controls "+job)
    need(dur["verified"] and dur["actual"]["RuntimeMaxUSec"]=="infinity" and
         dur["wallDeadlineSeconds"] is None and dur["inactivityDeadlineSeconds"] is None,"runtime controls "+job)
    names=[ROOT/c for c in inv["command"] if c.startswith("software/")]
    if job=="multilevel":names=[CONT/"multilevel_first_source.py.txt"]
    if job=="mass-refinement":names=[CONT/"mass_refine_initial.py.txt"]
    if job=="final-figure":names=[CONT/"cont_figure_long_pre_layout.py.txt"]
    if job=="figure":names=[CONT/"cont_figure_initial.py.txt"]
    names+=[TOOLS/(KEY+"_"+n) for n in DEPENDENCIES[job]]
    cmd=["python3","scripts/s11c_guarded_run.py","--pool",POOL,"--memory-gib",str(inv["memoryMax"]//2**30)]
    if inv.get("exclusiveAllCpus"):cmd+=["--all-cpus-exclusive"]
    binaries={"hom":["mc-hom"],"slab":["mc-slab"],"coexist":["umbrella"],"refinement":["refined","librestrained.so"],
              "fermion-prepare":["scanbox","dirac.so"],"fermion-scan":["dirac.so"],"fermion-profile":["dirac.so"],
              "mass-refinement":["dirac.so"],"multilevel-production":["multilevel-exe"],"diagnostics":["dirac.so"],
              "static-refinement":["dual-surface","mc-slab"],"late-modes":["dirac.so"]}
    return dict(binary_sha256={str(n):sha(RUN/n) for n in binaries.get(job,[])},invocation=rel(dst/"invocation.json"),outcome=rel(dst/"outcome.json"),
        guard_command=cmd+["--log-directory",rel(src),"--"]+inv["command"],
        source_sha256={rel(p):sha(p) for p in names},exit_code=expected,zero_swap=True,
        started_utc=inv["startedUtc"],last_sample_utc=samples[-1]["utc"],
        memory_peak=max(int(s["memory.peak"]) for s in samples),samples=len(samples))
def audit():
    prev,relocated=old();head();need(sha(MANIFEST)==EXPECTED,"active prior seal")
    jobs={j:receipt(j) for j in DEPENDENCIES if j!="audit"}
    sources=sorted(TOOLS.glob(KEY+"_*"));py=[p for p in sources if p.suffix==".py"]
    assertions=sum(isinstance(n,ast.Assert) for p in py for n in ast.walk(ast.parse(p.read_text())))
    need(assertions==0,"Python assertions")
    need(all(p.exists() for p in links()),"report links")
    need(len(prev["guard_receipts"])==8 and prev["counts"]["wolfram_messages"]==0,"old guards")
    gauges=list(CONT.glob("box-*/*.bin"))
    blobs=sorted(p for p in DATA.rglob("*") if p.is_file())
    all_files=set(blobs+sources+DOCS+[FIG,ORIGINAL,ORIGINAL.with_suffix(".sha256"),ROOT/"scripts/s11c_guarded_run.py"])
    record=dict(schema="model-m-m1b-continuation-v1",branch="ledger-v3-rebuild",M1B_LOCK_HEAD=prev["M1B_LOCK_HEAD"],
       M1_STOP_HEAD=prev["M1_STOP_HEAD"],prior_manifest=dict(path=rel(ORIGINAL),sha256=EXPECTED,
       unchanged_original_payloads=len(prev["sha256"])-len(relocated),archived_publication_bytes=relocated,
       prior_payloads_verified=len(prev["sha256"]),prior_runs_replayed=0),
       prior_guard_receipts=prev["guard_receipts"],new_guard_receipts=jobs,
       counts=dict(prior_guards=8,new_wolfram_runs=0,total_wolfram_runs=1,wolfram_messages=0,
         stage_python_scripts=len(py),python_asserts=assertions,report_links=len(links()),broken_links=0),
       sha256={rel(p):sha(p) for p in sorted(all_files)})
    dump(RUN/"continuation_inventory.json",record)
    print("verified prior payloads",len(prev["sha256"]),"new pre-seal jobs",len(jobs),"payload files",len(all_files))
def verify():
    obj=load(MANIFEST)
    need(SIDE.read_text().split()==[sha(MANIFEST),MANIFEST.name],"sidecar")
    for name,digest in obj["sha256"].items():need(sha(ROOT/name)==digest,"payload "+name)
    old();need(all(p.exists() for p in links()),"final report link")
    print(json.dumps(dict(manifest_sha256=sha(MANIFEST),counts=obj["counts"]),indent=2))
def seal():
    prev,_=old();head();need(sha(MANIFEST)==EXPECTED,"unchanged prior active seal")
    rec=load(RUN/"continuation_inventory.json");rec["new_guard_receipts"]["audit"]=receipt("audit")
    for p in sorted((CONT/"receipts/audit").iterdir()):rec["sha256"][rel(p)]=sha(p)
    total=8+len(rec["new_guard_receipts"]);rec["counts"].update(new_guards=total-8,total_guards=total,successful=8+sum(r["exit_code"]==0 for r in rec["new_guard_receipts"].values()),
        premeasurement_build_failures=1,postmeasurement_summary_failures=1,
        zero_swap_verified=total,verified_payload_hashes=len(rec["sha256"]))
    rec["sealed_utc"]=datetime.now(timezone.utc).isoformat()
    tmp=MANIFEST.with_suffix(".pending");dump(tmp,rec)
    check=SIDE.with_suffix(".pending-sha");check.write_text(sha(tmp)+"  "+MANIFEST.name+"\n")
    tmp.replace(MANIFEST);check.replace(SIDE);verify()
if __name__=="__main__":
    {"--audit":audit,"--seal":seal,"--verify":verify}[sys.argv[1]]()
