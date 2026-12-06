"""Audit immutable pilot payloads under the guard, then attach its terminal receipt to the seal."""
import ast
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[3]
KEY = "model_m_stage1b_pilot"
POOL = "model-m-stage1b-pilot"
LOCK = "b41113d943c1201bbb0d64b2040c28c22e3c0d88"
R1_HASH = "36d04669747ceb9cbf3a26726369eacea4374f87c76504218bf5378ef979b324"
M1B1_HASH = "43c3838cc50e22489739c18233fa8a3bc5ed2cc9a98ffcbdfd850de71425c3ef"
REVIEW_HASH = "467d1013fee595fb477d329cfe2c0709400011f5ee7e579ad9b22939b0b6bf35"
LEDGER = ROOT / "research/pde_ledger_v3/_measurements"
DATA = LEDGER / (KEY+"_data")
REV = DATA / "revision_r1"
SCRATCH = ROOT / "_scratch/s11c/model-m-stage1b-revision-r1"
REPORTS = ROOT / "software/stage1_solver/reports"
TOOLS = REPORTS.parent / "tools"
DOCS = [REPORTS/(KEY+".md"), REPORTS/(KEY+"_methods.md")]
FIGURE = REPORTS/"figures"/(KEY+".png")
REVIEW = REPORTS/(KEY+"_opus_review_r1.md")
LIVE = LEDGER/(KEY+".json")
ROUND1 = LEDGER/(KEY+"_r1.json")
FIRST = LEDGER/(KEY+"_m1b1.json")
PENDING = SCRATCH/"inventory.json"


def require(ok, detail):
    if not ok:
        raise ValueError(str(detail))


def rel(path):
    return str(path.relative_to(ROOT))


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    require("preregistration" not in str(path).lower(), "excluded file")
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda:stream.read(1<<20), b""):
            h.update(block)
    return h.hexdigest()


def save(path, obj):
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False)+"\n")


def sidecar(path, expected):
    require(path.with_suffix(".sha256").read_text().split() == [expected, path.name], path)


def check_head():
    def git(*args):
        return subprocess.check_output(["git",*args], cwd=ROOT, text=True).strip()
    require(git("rev-parse","HEAD")==LOCK and git("branch","--show-current")=="ledger-v3-rebuild","lock")
    require(not git("status","--porcelain","--untracked-files=no"),"tracked changes")


def receipt(folder, expected, revision=False):
    inv = read(folder/"invocation.json")
    limits = read(folder/"limit-validation.json")
    duration = read(folder/"duration-validation.json")
    outcome = read(folder/"outcome.json")
    child = read(folder/"child-outcome.json")
    cap = inv["memoryMax"]
    mem = limits["actual"]
    require(limits["verified"] and outcome["limitsVerified"],folder)
    require(child["exitCode"] == outcome["exitCode"] == expected,folder)
    require(inv["pool"]==POOL and int(mem["memory.max"])==cap and cap in (2<<30,4<<30),folder)
    require(inv["swapMax"] == 0 and int(mem["memory.swap.max"])==0,folder)
    require(duration["verified"] and duration["actual"]["RuntimeMaxUSec"]=="infinity",folder)
    require(all(duration[k] is None and inv[k] is None
                for k in ("wallDeadlineSeconds","inactivityDeadlineSeconds")),folder)
    samples = [json.loads(line) for line in (folder/"resource-samples.jsonl").read_text().splitlines()]
    require(samples and all(int(row["memory.swap.current"])==0 for row in samples),folder)
    if revision:
        require(cap == 2<<30 and inv["command"][0]=="/usr/bin/python3" and outcome["stderrBytes"]==0,folder)
    return dict(invocation=rel(folder/"invocation.json"),outcome=rel(folder/"outcome.json"),
                command=inv["command"],memory_cap_bytes=cap,samples=len(samples),exit_code=expected,
                maximum_sampled_swap_bytes=0,wall_deadline=None,inactivity_deadline=None)


def attach(name):
    source = SCRATCH/name
    target = REV/"receipts"/name
    shutil.copytree(source,target,dirs_exist_ok=True)
    require({p.name for p in source.iterdir()}=={p.name for p in target.iterdir()},name)
    for p in source.iterdir():
        require(digest(p)==digest(target/p.name),p)
    result = receipt(target,0,revision=True)
    executable = {"flux":"flux","figure":"figure","seal":"reseal"}[name]
    intended = TOOLS/(KEY+"_"+executable+".py")
    require(result["command"] == ["/usr/bin/python3","-B",rel(intended)]+(["--audit"] if name=="seal" else []),name)
    sources = [intended]
    if name in ("flux","figure"):
        sources.append(TOOLS/(KEY+"_transition.py"))
    result["source_sha256"] = {rel(p):digest(p) for p in sources}
    return result


def audit():
    check_head()
    for path, expected in [(ROUND1,R1_HASH),(FIRST,M1B1_HASH),(LIVE,R1_HASH)]:
        require(digest(path)==expected,path)
        sidecar(path,expected)
    require(digest(REVIEW)==REVIEW_HASH,REVIEW)
    old, first = read(ROUND1),read(FIRST)
    # Only these four paths were replaced. Both originals and the first sidecar are archived.
    replaced = [*DOCS,FIGURE,TOOLS/(KEY+"_figure.py")]
    mapping = {rel(p):rel(DATA/"round1_archive"/p.name) for p in replaced}
    require((DATA/"round1_archive"/LIVE.with_suffix(".sha256").name).read_bytes()
            ==LIVE.with_suffix(".sha256").read_bytes(),"prior sidecar")
    original_map = {**mapping,**old["prior_manifest"]["archived_publication_bytes"]}
    for manifest, aliases, size in [(old,mapping,732),(first,original_map,99)]:
        require(len(manifest["sha256"])==size,"previous inventory size")
        for name, expected in manifest["sha256"].items():
            require(digest(ROOT/aliases.get(name,name))==expected,name)
    previous = [*old["prior_guard_receipts"].items(),*old["new_guard_receipts"].items()]
    require(len(previous)==30,"guard count")
    for name, entry in previous:
        folder = (ROOT/entry["invocation"]).parent
        for p in folder.iterdir():
            require(rel(p) in old["sha256"],p)
        receipt(folder,entry.get("exit_code",entry.get("child_exit_code")))
    wolfram = old["prior_guard_receipts"]["wolfram"]
    wf = (ROOT/wolfram["invocation"]).parent
    require(wolfram["kernel_messages"]==[] and read(wf/"invocation.json")["tasksMax"]==64,"Wolfram")
    require(all("::" not in (wf/f).read_text() for f in ("stdout","stderr")),"kernel message")
    current = {name:attach(name) for name in ("flux","figure")}
    paths = {ROOT/name for name in old["sha256"]}
    paths.update(p for p in DATA.rglob("*") if p.is_file())
    paths.update(TOOLS.glob(KEY+"_*"))
    paths.update([ROUND1,ROUND1.with_suffix(".sha256"),REVIEW])
    sources = sorted(p for p in paths if p.suffix==".py")
    active_sources = [p for p in sources if p.parent==TOOLS]
    for p in sources:
        require(not any(isinstance(node,ast.Assert) for node in ast.walk(ast.parse(p.read_text()))),p)
    links = [p.parent/url for p in DOCS for url in re.findall(r'\]\(([^\s)]+)\)',p.read_text())]
    require(all(p.exists() for p in links),"broken report link")
    inventory = {rel(p):digest(p) for p in sorted(paths)}
    # The guarded inventory captures every previous file plus all completed revision runs.
    record = dict(schema="model-m-m1b-review-revision-v1",branch=old["branch"],M1B_LOCK_HEAD=LOCK,
                  M1_STOP_HEAD=old["M1_STOP_HEAD"],status="awaiting Round 2 review",
                  archived_review=dict(path=rel(REVIEW),sha256=REVIEW_HASH,verdict="REVISE"),
                  round1=dict(path=rel(ROUND1),sha256=R1_HASH,payloads_verified=732,unchanged_in_place=728,
                              byte_identical_archives=mapping),
                  m1b1=dict(path=rel(FIRST),sha256=M1B1_HASH,payloads_verified=99,byte_identical_archives=original_map),
                  prior_guard_receipts=old["prior_guard_receipts"],new_guard_receipts=old["new_guard_receipts"],
                  revision_guard_receipts=current,
                  counts=dict(prior_guards=30,prior_receipts_preserved=30,prior_histories_replayed=0,
                              original_m1b1_guards=8,original_continuation_guards=22,
                              total_wolfram_runs=1,new_wolfram_runs=0,wolfram_messages=0,
                              stage_python_scripts=len(active_sources),python_payloads_checked=len(sources),
                              python_asserts=0,report_links=len(links),broken_links=0,hash_mismatches=0),
                  sha256=inventory)
    save(PENDING,record)


def publish():
    # Terminal evidence only exists after systemd closes the guarded seal operation.
    # Add those files and publish the already audited inventory after checking it against disk.
    check_head()
    require(digest(LIVE)==R1_HASH,"expected Round 1 before publication")
    rec = read(PENDING)
    rec["revision_guard_receipts"]["seal"] = attach("seal")
    for p in (REV/"receipts"/"seal").iterdir():
        rec["sha256"][rel(p)] = digest(p)
    for name, expected in rec["sha256"].items():
        require(digest(ROOT/name)==expected,name)
    counts = rec["counts"]
    receipts = [entry for group in ("prior_guard_receipts","new_guard_receipts","revision_guard_receipts")
                for entry in rec[group].values()]
    successes = sum(entry.get("exit_code",entry.get("child_exit_code"))==0 for entry in receipts)
    require(len(receipts)==33 and successes==31,"unexpected guard outcomes")
    counts.update(revision_guards=len(rec["revision_guard_receipts"]),total_guards=len(receipts),successful=successes,
                  previously_documented_nonzero_exits=len(receipts)-successes,zero_swap_verified=len(receipts),maximum_sampled_swap_bytes=0,
                  verified_payload_hashes=len(rec["sha256"]))
    rec["sealed_utc"] = datetime.now(timezone.utc).isoformat()
    pending = LIVE.with_suffix(".pending")
    save(pending,rec)
    checksum = digest(pending)
    pending_sum = LIVE.with_suffix(".pending-sha")
    pending_sum.write_text(checksum+"  "+LIVE.name+"\n")
    pending.replace(LIVE)
    pending_sum.replace(LIVE.with_suffix(".sha256"))
    require(digest(LIVE)==checksum,"published manifest")
    sidecar(LIVE,checksum)
    print(json.dumps(dict(manifest_sha256=checksum, counts=counts),indent=2))


if __name__=="__main__":
    {"--audit":audit,"--publish":publish}[sys.argv[1]]()
