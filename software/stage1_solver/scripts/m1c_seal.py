"""Guard-seal the science inventory and attach the completed seal unit's receipt."""
import ast
from datetime import datetime,timezone
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import numpy as np
from m1c_common import DATA,ROOT,SCRIPTS,RUN,ensembles,load,save
LOCK="6854983b548be4da9a61a7725cde686ccd43ae23"
PARENT="c9f4b7bd7536bfeb937757f7ed6fc9746194d844"
OLD_HASH="9ab91ebfaeec7cf8b8fff8f0bcf43848da7db959528965eaa3371273ba30c81c"
REPORTS=ROOT/"software/stage1_solver/reports"
DOCS=[REPORTS/"model_m_stage1c.md",REPORTS/"model_m_stage1c_methods.md"]
PNG=ROOT/"software/stage1_solver/figures/model_m_stage1c.png"
LIVE=DATA.parent/"model_m_stage1c.json"
BODY=DATA/"guarded_seal.json"
def need(cond,detail):
    if not cond:raise RuntimeError(str(detail))
def sha(p):
    need("preregistration" not in str(p),"excluded path")
    out=hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(lambda:f.read(1<<20),b""):out.update(block)
    return out.hexdigest()
def rel(p):return str(p.relative_to(ROOT))
def git(*args):return subprocess.check_output(["git",*args],cwd=ROOT,text=True).strip()
def head():
    need(git("rev-parse","HEAD")==LOCK and git("rev-parse","HEAD^")==PARENT and git("branch","--show-current")=="ledger-v3-rebuild","branch ancestry")
    need(not git("ls-files","-m") and not git("diff","--cached","--name-only"),"tracked or staged modification")
def copy_receipt(name):
    src=RUN/name;dst=DATA/"receipts"/name
    shutil.copytree(src,dst,dirs_exist_ok=True)
    for p in src.iterdir():need(sha(p)==sha(dst/p.name),p)
    out=load(dst/"outcome.json");child=load(dst/"child-outcome.json");inv=load(dst/"invocation.json")
    lim=load(dst/"limit-validation.json");dur=load(dst/"duration-validation.json")
    need(inv["pool"]=="model-m-stage1c" and inv["memoryMax"] in (2<<30,4<<30,6<<30,8<<30),name)
    need(out["limitsVerified"] and lim["verified"] and int(lim["actual"]["memory.max"])==inv["memoryMax"],name)
    need(int(lim["actual"]["memory.swap.max"])==inv["swapMax"]==0,name)
    need(dur["verified"] and dur["actual"]["RuntimeMaxUSec"]=="infinity" and
         all(dur[k] is None and inv[k] is None for k in ("wallDeadlineSeconds","inactivityDeadlineSeconds")),name)
    cnt=0;peak=0
    with (dst/"resource-samples.jsonl").open() as f:
        for line in f:
            s=json.loads(line);peak=max(peak,int(s["memory.peak"]));cnt+=1
            need(int(s["memory.swap.current"])==0,name)
    need(cnt>0 and out["exitCode"]==child["exitCode"],name)
    return dict(exit_code=out["exitCode"],pool=inv["pool"],memory_cap=inv["memoryMax"],peak_bytes=peak,
             samples=cnt,swap=0,command=inv["command"],receipt=rel(dst),runtime_limit="infinity")
def validate_links(published):
    links=[(p.parent/s).resolve() for p in DOCS for s in re.findall(r'\]\(([^\s)]+)\)',p.read_text())]
    need(all("preregistration" not in str(p) and (p.exists() or (p==LIVE and not published)) for p in links),"report link")
    return len(links)
def audit():
    head();need(not LIVE.exists(),"existing published seal")
    previous=DATA.parent/"model_m_stage1b_pilot.json";need(sha(previous)==OLD_HASH,previous)
    old=load(previous)["sha256"]
    for name,digest in old.items():need(sha(ROOT/name)==digest,name)
    paths=sorted(SCRIPTS.glob("m1c_*"));py=[p for p in paths if p.suffix==".py"]
    for p in py:need(not any(isinstance(node,ast.Assert) for node in ast.walk(ast.parse(p.read_text()))),p)
    wl=(SCRIPTS/"m1c_wolfram.wl").read_text()
    need(not re.search(r'\b(?:Off|Quiet|Check)\s*\[',wl),"kernel suppression")
    jobs={p.parent.name:copy_receipt(p.parent.name) for p in sorted(RUN.glob("*/outcome.json")) if p.parent.name!="seal"}
    runs=[j for j,r in jobs.items() if Path(r["command"][0]).name in ("math","wolframscript","WolframKernel")]
    need(runs==["wolfram"] and load(RUN/"wolfram/invocation.json")["tasksMax"]==64,"serial Wolfram")
    need(not any("::" in (RUN/"wolfram"/f).read_text() for f in ("stdout","stderr")) and not load(DATA/"wolfram.json")["kernelMessages"],"kernel output")
    cases=ensembles();configs=0;planes=0;twist=0.;phase=0.;primary=[];points=0;wall_solutions=0
    for i,c in enumerate(cases):
        folder=DATA/c["name"]
        for j in (f"gauge-{i:02d}",f"links-{i:02d}"):need(j in jobs and jobs[j]["exit_code"]==0,j)
        sector=load(folder/"sector.json")
        if not c["winding"]:primary.append(sector["zero"])
        for f in sector["checkpoints"]:
            audit=load((folder/f).with_suffix(".audit.json"));configs+=1
            with np.load((folder/f).with_suffix(".flux.npz")) as data:
                need(len(data.files)==10,f);planes+=sum(data[k].size for k in data.files)
            twist=max(twist,audit["max_plaquette_change"]);phase=max(phase,audit["max_phase"])
        if c["kind"]=="cal":
            count=len(list(folder.glob("comp-m*.json")));need(count>=20,c["name"]);points+=count
        if c["kind"]=="wall":
            for kind in ("raw","comp"):
                files=list(folder.glob(kind+"-m*.json"));need(len(files)==7,c["name"])
                for file in files:
                    v=load(file);need(len(v["modes"])==2 and max(a["residual"] for a in v["modes"])<=8e-5,file)
                wall_solutions+=len(files)
    need(twist<1e-13 and phase<1e-12,"holonomy compensation")
    need(all(primary),"a primary field carried coherent winding")
    required=["static-fits","spectra","exterior-summary","meanfield","report","figure","figure-layout","report-publication","overview","cas-comparison","flavor","sympy","wolfram","build","ext-build"]
    need(all(x in jobs and jobs[x]["exit_code"]==0 for x in required),"pipeline receipts")
    need(all(j["exit_code"]==0 for j in jobs.values()),"incomplete guard")
    prior_sources=[ROOT/"scripts/s11c_guarded_run.py",ROOT/"software/stage1_solver/tools/model_m_stage1b_pilot_dirac.cpp"]
    prior_sources += [DATA.parent/"model_m_stage1b_pilot_data"/name for name in ("homogeneous_screen.csv","matched_conditions.csv.gz")]
    refuses=sorted(RUN.glob("*.refusal-*"))
    if refuses:
        (DATA/"admission_records").mkdir(exist_ok=True)
        for f in refuses:shutil.copyfile(f,DATA/"admission_records"/f.name)
    inventory=set(paths+DOCS+[PNG]+prior_sources+[p for p in DATA.rglob("*") if p.is_file() and p!=BODY])
    vals=dict(prior_payloads_verified=len(old),python_scripts=len(py),python_asserts=0,wolfram_runs=1,wolfram_messages=0,
            broken_report_links=0,report_links=validate_links(False),tracked_modifications=0,admission_refusals=len(refuses),
            chains=len(cases),primary_zero_chains=sum(primary),primary_chains=len(primary),flux_snapshots=configs,
            exact_plane_windings=planes,calibration_mass_points=points,wall_mode_pairs=wall_solutions,
            max_plaquette_twist_difference=twist,max_compensated_phase=phase,hash_mismatches=0)
    rec=dict(schema="model-m-stage-m1c-v1",M1C_LOCK_HEAD=LOCK,M1B_HEAD=PARENT,branch="ledger-v3-rebuild",
        prior_manifest_sha256=OLD_HASH,guard_receipts=jobs,counts=vals,
        binaries_sha256={n:sha(RUN/n) for n in ("mc","exterior","dirac.so")},sha256={rel(p):sha(p) for p in sorted(inventory)})
    save(BODY,rec)
    for p,d in rec["sha256"].items():need(sha(ROOT/p)==d,p)
    print("guarded inventory",sha(BODY),len(inventory))
def publish():
    head();rec=load(BODY);rec["guard_receipts"]["seal"]=copy_receipt("seal");need(rec["guard_receipts"]["seal"]["exit_code"]==0,"seal outcome")
    for p in sorted((DATA/"receipts/seal").iterdir()):rec["sha256"][rel(p)]=sha(p)
    # The publisher can hash its own immutable admission evidence. Its guard writes
    # the completed telemetry and exit records after this process has exited.
    pub=RUN/"publish";dst=DATA/"receipts/publish"
    need(Path(os.environ["S11C_POOLED_GUARD_MANIFEST"])==pub/"invocation.json","guarded publication")
    dst.mkdir(parents=True,exist_ok=True)
    for name in ("invocation.json","effective-limits.json","limit-validation.json","duration-validation.json"):
        shutil.copyfile(pub/name,dst/name)
        rec["sha256"][rel(dst/name)]=sha(dst/name)
    inv=load(dst/"invocation.json");limits=load(dst/"limit-validation.json");dur=load(dst/"duration-validation.json")
    need(inv["pool"]=="model-m-stage1c" and limits["verified"] and int(limits["actual"]["memory.swap.max"])==inv["swapMax"]==0,"publisher limits")
    need(dur["verified"] and dur["actual"]["RuntimeMaxUSec"]=="infinity" and dur["inactivityDeadlineSeconds"] is None and dur["wallDeadlineSeconds"] is None,"publisher duration")
    need(int(limits["actual"]["memory.max"])==inv["memoryMax"] and inv["memoryMax"]==(4<<30),"publisher cap")
    tail=["child-outcome.json","outcome.json","resource-samples.jsonl","stderr","stdout"]
    jobs=rec["guard_receipts"]
    jobs["publish"]=dict(pool=inv["pool"],command=inv["command"],memory_cap=inv["memoryMax"],swap=0,
        runtime_limit="infinity",receipt=rel(dst),after_exit=tail,after_exit_checksums=LIVE.with_suffix(".sha256").name)
    rec["sha256"][rel(BODY)]=sha(BODY)
    rec["counts"].update(guards=len(jobs),zero_swap_guards=len(jobs),completed_guards_before_publication=len(jobs)-1,
        payload_hashes=len(rec["sha256"]),terminal_receipt_hashes=len(tail))
    for p,d in rec["sha256"].items():need(sha(ROOT/p)==d,p)
    rec["sealed_utc"]=datetime.now(timezone.utc).isoformat()
    save(LIVE,rec);digest=sha(LIVE);side=LIVE.with_suffix(".sha256");side.write_text(digest+"  "+LIVE.name+"\n")
    need(sha(LIVE)==side.read_text().split()[0],"manifest sha256");validate_links(True)
    print(json.dumps(dict(manifest_sha256=digest,counts=rec["counts"]),indent=2))
if __name__=="__main__":
    {"--seal":audit,"--attach-terminal-receipt":publish}[sys.argv[1]]()
