"""Verify the two frozen inventories, archive identity and zero-replay receipts before publication."""
import ast
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess

from m1c_common import ROOT, RUN, DATA, SCRIPTS, load, save

LOCK="6854983b548be4da9a61a7725cde686ccd43ae23"
R1_SHA="e4a85d5e15d8aee95df7964057f2cd40fed8ff094b87646f77da694fe1a32394"
B_SHA="9ab91ebfaeec7cf8b8fff8f0bcf43848da7db959528965eaa3371273ba30c81c"
REVIEW_SHA="20387c297047e37f1c4b0b949f76502ddf06583b8e8ca4837a32fbb43b06d3aa"
ARCH=DATA/"round1_archive"
REV=DATA/"round1_revision"
REPORTS=ROOT/"software/stage1_solver/reports"
PAPERS=[REPORTS/"model_m_stage1c.md",REPORTS/"model_m_stage1c_methods.md"]
REVIEW=REPORTS/"model_m_stage1c_opus_review_r1.md"
FIG=ROOT/"software/stage1_solver/figures/model_m_stage1c.png"
MAN=DATA.parent/"model_m_stage1c.json"
SIDECAR=MAN.with_suffix(".sha256")
NEW_UNITS={"r1-diagnostics":"diagnostics","r1-reports":"reports","r1-reports-final":"reports",
           "r1-figure":"figure","r1-figure-final":"figure","r1-seal":"seal"}
STATIC=("invocation.json","duration-validation.json","effective-limits.json","limit-validation.json")
TERMINAL=("child-outcome.json","outcome.json","resource-samples.jsonl","stdout","stderr")

def require(condition,hint):
    if not condition:raise RuntimeError(str(hint))

def digest(path):
    path=path.resolve()
    require(path.is_relative_to(ROOT) and "preregistration" not in str(path).lower(),path)
    with path.open("rb") as handle:
        return hashlib.file_digest(handle,"sha256").hexdigest()

def git(*args):
    return subprocess.check_output(["git",*args],cwd=ROOT,text=True).strip()

def rel(path):
    return str(path.relative_to(ROOT))

def verify_sha_lines(path, original, relocated):
    checked=0
    for line in path.read_text().splitlines():
        want,key=line.split(maxsplit=1)
        full=original/key
        require(digest(relocated.get(full,full))==want,key)
        checked+=1
    return checked

def receipt(folder,active=False):
    invocation=load(folder/"invocation.json")
    lim=load(folder/"limit-validation.json"); dur=load(folder/"duration-validation.json")
    actual=load(folder/"effective-limits.json")
    require(invocation["pool"]=="model-m-stage1c" and invocation["swapMax"]==0 and lim["verified"],folder)
    require(actual==lim["actual"] and int(actual["memory.swap.max"])==0 and int(actual["memory.max"])==invocation["memoryMax"],folder)
    require(dur["verified"] and dur["actual"]["RuntimeMaxUSec"]=="infinity" and dur["actual"]["Restart"]=="no",folder)
    require(all(dur[k] is None and invocation[k] is None for k in ("wallDeadlineSeconds","inactivityDeadlineSeconds")),folder)
    samples=[json.loads(line) for line in (folder/"resource-samples.jsonl").read_text().splitlines()]
    require(samples and all(int(s["memory.swap.current"])==0 for s in samples),folder)
    if not active:
        out=load(folder/"outcome.json")
        require(out["limitsVerified"] and out["exitCode"]==out["childOutcome"]["exitCode"]==load(folder/"child-outcome.json")["exitCode"]==0,folder)
    return invocation

def audit_links(docs,relocated):
    n=0
    for contents,origin in docs:
        for target in re.findall(r'\]\(([^\s)]+)\)',contents.read_text()):
            p=(origin.parent/target.split("#")[0]).resolve()
            require("preregistration" not in str(p) and relocated.get(p,p).exists(),(origin,target))
            n+=1
    return n

def main():
    require(git("rev-parse","HEAD")==LOCK and git("branch","--show-current")=="ledger-v3-rebuild","branch and lock")
    require(not git("ls-files","-m") and not git("diff","--cached","--name-only"),"tracked changes")
    require(Path(os.environ["S11C_POOLED_GUARD_MANIFEST"])==RUN/"r1-seal/invocation.json","seal guard")
    require(digest(MAN)==digest(ARCH/MAN.name)==R1_SHA and digest(SIDECAR)==digest(ARCH/SIDECAR.name),"prior manifest and sidecar")
    require(digest(REVIEW)==REVIEW_SHA,"verbatim Round 1 review")
    frozen=load(ARCH/MAN.name);previous=DATA.parent/"model_m_stage1b_pilot.json"
    require(digest(previous)==frozen["prior_manifest_sha256"]==B_SHA,"M1b manifest")
    bfiles=load(previous)["sha256"];old=frozen["sha256"]
    require(len(old)==2611 and len(bfiles)==772,"inventory sizes")
    relocated={p:ARCH/p.name for p in [*PAPERS,FIG,MAN,SIDECAR]}
    inventory={}
    def add(path,expect=None):
        name=rel(path)
        if name not in inventory:inventory[name]=digest(path)
        if expect:require(inventory[name]==expect,name)
    for k,want in old.items():
        original=ROOT/k
        add(relocated.get(original,original),want)
    for k,want in bfiles.items():
        add(ROOT/k,want)
    require(all(rel(p) in old for p in [*PAPERS,FIG]),"archives of all superseded payloads")
    n_side=verify_sha_lines(ARCH/SIDECAR.name,DATA.parent,relocated)
    require(n_side==6,"original terminal receipt")
    require(set(p.name for p in ARCH.iterdir())=={p.name for p in relocated},"archive layout")
    for p in (DATA/"receipts/publish").iterdir():add(p)
    inherited=frozen["guard_receipts"]
    require(len(inherited)==162,"Round 1 guard count")
    for key,item in inherited.items():receipt(ROOT/item["receipt"])
    srcpaths=sorted(SCRIPTS.glob("m1c_*"))
    scripts=[p for p in srcpaths if p.suffix==".py"]
    for p in scripts:
        require(not any(isinstance(node,ast.Assert) for node in ast.walk(ast.parse(p.read_text()))),p)
    units={p.name for p in RUN.glob("r1-*") if p.is_dir() and (p/"invocation.json").exists()}
    require(units==set(NEW_UNITS),sorted(units))
    jobs={}
    for name,child in NEW_UNITS.items():
        active=name=="r1-seal"
        folder=RUN/name; spec=receipt(folder,active)
        require(spec["memoryMax"]==4*(1<<30) and spec["command"]==["/usr/bin/python3","-B",rel(SCRIPTS/f"m1c_r1_{child}.py")],name)
        dest=REV/"receipts"/name
        dest.mkdir(parents=True,exist_ok=True)
        for filename in STATIC+(() if active else TERMINAL):
            shutil.copyfile(folder/filename,dest/filename)
            add(dest/filename,digest(folder/filename))
        jobs[name]=dict(receipt=rel(dest),command=spec["command"],swap_cap_bytes=0,memory_cap_bytes=spec["memoryMax"],
                        terminal_source=SIDECAR.name if active else "manifest")
    # Validate the preserved Wolfram evidence, without starting any kernel.
    kernel=DATA/"receipts/wolfram"
    require(load(kernel/"invocation.json")["tasksMax"]==64 and not load(DATA/"wolfram.json")["kernelMessages"],"kernel evidence")
    require(all("::" not in (kernel/name).read_text() for name in ("stdout","stderr")),"Wolfram streams")
    active_links=audit_links([(p,p) for p in PAPERS+[REVIEW]],{})
    archive_links=audit_links([(ARCH/p.name,p) for p in PAPERS],relocated)
    for p in [*srcpaths,*PAPERS,REVIEW,FIG,previous,*ARCH.iterdir()]:
        add(p)
    for p in DATA.rglob("*"):
        if p.is_file():add(p)
    # Every frozen file also appears under its effective path in this inventory.
    for name,expected in old.items():
        original=ROOT/name
        require(inventory[rel(relocated.get(original,original))]==expected,name)
    report=dict(schema="model-m-stage-m1c-round1-revision-v1",branch="ledger-v3-rebuild",M1C_LOCK_HEAD=LOCK,
       archived_round1_manifest=rel(ARCH/MAN.name),round1_manifest_sha256=R1_SHA,prior_m1b_manifest_sha256=B_SHA,
       round1_review=dict(file=rel(REVIEW),sha256=REVIEW_SHA,verdict="REVISE"),review_status="awaiting Round 2",
       archived_paths={rel(p):rel(dest) for p,dest in relocated.items()},guard_receipts={**inherited,**jobs},
       terminal_checksum_files=[rel(REV/"receipts/r1-seal"/name) for name in TERMINAL],
       counts=dict(round1_preserved=len(old),round1_in_original_locations=len(old)-3,round1_relocated_payloads=3,
          archive_files=5,original_terminal_hashes=n_side-1,m1b_preserved=len(bfiles),prior_guards=len(inherited),
          revision_guards=len(jobs),guards=len(inherited)+len(jobs),zero_swap_guards=len(inherited)+len(jobs),
          new_python_scripts=sum(p.name.startswith("m1c_r1_") for p in scripts),python_scripts=len(scripts),
          python_asserts=0,active_links=active_links,archived_links_original_context=archive_links,broken_links=0,
          new_mc_chains=0,new_dual_runs=0,new_eigensolves=0,new_meanfield_solves=0,new_flavor_lookups=0,new_cas_runs=0,
          total_wolfram_runs=1,wolfram_messages=0,tracked_changes=0,payload_hashes=len(inventory),hash_mismatches=0),
       sha256=inventory,sealed_utc=datetime.now(timezone.utc).isoformat())
    # Independently reread all final payloads, including the copied terminal evidence of earlier jobs.
    for name,expected in inventory.items():require(digest(ROOT/name)==expected,name)
    save(MAN,report)
    finalsha=digest(MAN)
    side_tmp=SIDECAR.with_suffix(".sha256.part")
    side_tmp.write_text(finalsha+"  "+MAN.name+"\n");side_tmp.replace(SIDECAR)
    require(verify_sha_lines(SIDECAR,DATA.parent,{})==1,"published manifest")
    print(json.dumps({"sha256":finalsha,"counts":report["counts"]},indent=2))
if __name__=="__main__":main()
