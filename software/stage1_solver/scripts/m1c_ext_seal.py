"""Seal and verify Model M Stage M1c-ext without running any physics solver."""
import argparse
import ast
import csv
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

from m1c_ext_archive import ARCHIVE, DATA, SCRATCH, pack, unpack_check
from m1c_ext_cloud_runner import PARENT_SHA, verify_inputs
from m1c_ext_phase1 import GUARDS, LOCK, guard
from m1c_ext_worker import HERE, ROOT, implementation, manifest_rows, read_json, require, sha, validate

MEASURE = DATA.parent
REPORTS = HERE.parent / "reports"
MANIFEST = MEASURE / "model_m_stage1c_ext.json"
SUMS = MANIFEST.with_suffix(".sha256")
REVIEW = REPORTS / "model_m_stage1c_ext_opus_review_r1.md"
ROUND1_SHA = "25ca4e1d043c4d8620737cd26d9caa8f6851350cd2103b2b86920a96bfc00db2"
REVIEW_SHA = "fecf078fa5c02b68c5e75e8e3d18ef59f3c2dab087d616f0be1bf07113f3987d"
PARENT = MEASURE / "model_m_stage1c.json"
P1 = DATA / "phase1.json"
FIGURE = REPORTS / "figures/model_m_stage1c_ext.png"
CSVS = dict(modes=1536, comparisons=256, replicas=64, velocities=128, velocity_summary=32,
            coordinate_evaluations=7070, width_fits=16)


def rel(path):
    return str(path.relative_to(ROOT))


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT, text=True).strip()


def checked_path(name, base=ROOT):
    path = base / name
    require(path.is_relative_to(ROOT) and ".." not in Path(name).parts
            and "_preregistration_" not in path.name, "unexpected audited path")
    return path


def check_digests(digests):
    for name, expected in digests.items():
        require(sha(checked_path(name)) == expected, f"hash mismatch {name}")
    return len(digests)


def check_eligible(paths):
    names = sorted(rel(p) for p in paths)
    result = subprocess.run(["git","check-ignore","--no-index","--stdin","-z"],cwd=ROOT,
                            input=("\0".join(names)+"\0").encode(),capture_output=True)
    require(result.returncode==1 and not result.stdout and not result.stderr,
            "ignored payload or git error: "+(result.stdout+result.stderr).decode())


def parent_audit():
    require(sha(PARENT) == PARENT_SHA, "changed M1c manifest")
    count = check_digests(read_json(PARENT)["sha256"])
    rows = manifest_rows(DATA / "shards.json")
    verify_inputs(ROOT, rows)
    # The terminal receipt, review and tracked figure were added after the parent seal.
    for proof in [PARENT.with_suffix(".sha256"), REPORTS / "model_m_stage1c_opus_review_r2.md",
                  REPORTS / "figures/model_m_stage1c.png", PARENT]:
        committed = subprocess.check_output(["git","cat-file","blob","HEAD:"+rel(proof)],cwd=ROOT)
        require(proof.read_bytes() == committed, f"changed committed file {proof}")
    for line in PARENT.with_suffix(".sha256").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        require(sha(checked_path(name, MEASURE))==digest, f"parent terminal checksum {name}")
    return count


def archive_audit():
    require(not (DATA / "shard_results").exists(), "unexpected loose shards")
    rows = manifest_rows(DATA / "shards.json")
    sources = implementation()
    diag = read_json(DATA/"phase2/diagnostics.json")
    require(diag["source_sha256"]==sources, "diagnostic provenance")
    with tempfile.TemporaryDirectory(dir=SCRATCH) as tmp:
        work = Path(tmp)
        digest = unpack_check(ARCHIVE, work)
        for row in rows:
            idx = row["shard_id"]
            rec = read_json(work / "extracted" / f"shard_{idx:03d}.json")
            validate(rec, row, sources)
            group = "000–053" if idx < 54 else "054–159"
            require(rec["binary_sha256"]==diag["binary_sha256"][group], "binary provenance")
        require(sha(pack(work/"extracted",work))==sha(ARCHIVE), "archive is not reproducible")
    return digest


def link_count():
    paths=sorted(REPORTS.glob("model_m_stage1c_ext*.md"))
    require(len(paths)>=2, "missing report")
    total=0
    for doc in paths:
        for href in re.findall(r"\[[^\]]*\]\(([^)]+)\)",doc.read_text()):
            require("://" not in href and "#" not in href, f"unexpected link format {href}")
            dest=(doc.parent/href).resolve()
            require(dest.is_relative_to(ROOT) and "_preregistration_" not in dest.name and dest.is_file(),
                    f"broken link {href}")
            total+=1
    return total


def payloads():
    scripts = sorted(HERE.glob("m1c_ext_*"))
    prior_script = HERE / "m1c_ext_summary.py"
    require(rel(prior_script) in read_json(PARENT)["sha256"], "parent-owned script")
    scripts.remove(prior_script)
    require(all(p.is_file() and p.suffix in (".py",".wl",".cpp") for p in scripts), "script inventory")
    require(not (DATA/"phase2/seal_receipt.json").exists(), "process receipt belongs in scratch")
    data = sorted(p for p in DATA.rglob("*") if p.is_file())
    return sorted([*scripts,*REPORTS.glob("model_m_stage1c_ext*.md"),FIGURE,*data])


def guard_here():
    path=Path(os.environ["S11C_POOLED_GUARD_MANIFEST"]).parent
    require(path.parent==GUARDS, "wrong local guard namespace")
    return path


def audit_local_guards(phase1):
    active = guard_here()
    paths = sorted(GUARDS.glob("*/invocation.json"))
    failed_revisions = 0
    for invocation in paths:
        folder = invocation.parent
        finished = folder != active
        if finished and read_json(invocation)["command"][-2:]==[rel(Path(__file__).resolve()),"revise"]:
            outcome = read_json(folder/"outcome.json")
            if outcome["exitCode"]!=0:
                require(outcome["limitsVerified"], "guard limits on failed editorial seal")
                guard(folder,False)  # Check containment, duration and all swap samples.
                failed_revisions += 1
                continue
        receipt = guard(folder,finished)
        expected = phase1["guard_records"].get(folder.name,{}).get("receipt_sha256")
        if expected is not None:
            require(expected==receipt["receipt_sha256"], f"changed guard {folder.name}")
    return len(paths), failed_revisions


def export(path, obj):
    scratch = SCRATCH / (path.name + ".partial")
    scratch.write_text(json.dumps(obj,indent=2,sort_keys=True,allow_nan=False)+"\n")
    os.replace(scratch,path)


def audited_revision(hashes):
    """Bind the editorial revision to all original bytes, using the old archive hash as witness."""
    saved = SCRATCH / "round1"
    require(sha(saved/MANIFEST.name)==ROUND1_SHA and sha(MANIFEST)==ROUND1_SHA, "original Phase 2 seal")
    require(sha(SUMS)==sha(saved/SUMS.name), "original detached checksum")
    subprocess.run(["sha256sum","-c",SUMS.name], cwd=saved, check=True)
    old = read_json(saved/MANIFEST.name)
    revised = {rel(p) for p in (HERE/"m1c_ext_phase2_report.py", Path(__file__).resolve(),
                                 REPORTS/"model_m_stage1c_ext.md", REPORTS/"model_m_stage1c_ext_methods.md")}
    require(set(hashes)==set(old["sha256"])|{rel(REVIEW)}, "unexpected revision inventory")
    for name,digest in old["sha256"].items():
        if name in revised:
            require(sha(saved/Path(name).name)==digest, f"original revision input {name}")
        else:
            require(hashes[name]==digest, f"changed audited payload {name}")
    for name in ("model_m_stage1c_ext.md","model_m_stage1c_ext_methods.md"):
        original=(saved/name).read_text().splitlines()
        current=(REPORTS/name).read_text().splitlines()
        require([s for s in original if s.startswith("|")]==[s for s in current if s.startswith("|")],
                f"changed scientific table in {name}")
    require(sha(REVIEW)==sha(ROOT/"_scratch/m1c_ext_gcp/m1c_ext_opus_review_r1.md")==REVIEW_SHA,
            "Round 1 audit copy")
    require(old["parent_sha256"]==PARENT_SHA and old["lock"]==LOCK, "original provenance")
    return old


def seal(revision=False):
    require(git("branch","--show-current")=="master" and git("rev-parse","HEAD")==LOCK, "lock/branch")
    if not revision:
        require(not MANIFEST.exists() and not SUMS.exists(), "existing seal")
    phase1 = read_json(P1)
    check_digests(phase1["sha256"])
    prior_count = parent_audit()
    links = link_count()
    py = sorted(HERE.glob("m1c_ext*.py"))
    for p in py:
        require(not any(isinstance(n,ast.Assert) for n in ast.walk(ast.parse(p.read_bytes()))),
                f"Python assert {p}")
    wolfram = GUARDS/"wolfram"
    require(read_json(DATA/"wolfram.json")["kernelMessages"]==[]
            and all("::" not in (wolfram/name).read_text() for name in ("stderr","stdout"))
            and read_json(wolfram/"invocation.json")["tasksMax"]==64, "Wolfram evidence")
    for name,count in CSVS.items():
        with (DATA/"phase2"/(name+".csv")).open(newline="") as f:
            require(sum(1 for r in csv.DictReader(f))==count, f"row count {name}")
    require({p.stem for p in (DATA/"phase2").glob("*.csv")}==set(CSVS), "CSV set")
    files=payloads()
    check_eligible([*files, MANIFEST, SUMS])
    hashes={rel(p):sha(p) for p in files}
    if revision:
        original_seal = audited_revision(hashes)
        archive = original_seal["archive"]
    else:
        archive = dict(path=rel(ARCHIVE),members=161,extracted_shards_verified=160,
                       unified_sha256=archive_audit(),deterministic_repack=True)
    guard_count, failed_revisions = audit_local_guards(phase1)
    diag=read_json(DATA/"phase2/diagnostics.json")
    counts=dict(shards=160, paired_snapshots=16, six_mode_leaflet=160, six_mode_minimum=96,
                directional_pairs=128, prior_sealed_payloads=prior_count, phase2_csv_rows=CSVS,
                phase2_tables=len(CSVS), python_scripts_checked=len(py), python_asserts=0,
                local_report_links=links, broken_links=0, wolfram_kernels=1, wolfram_messages=0,
                local_guards_through_seal=guard_count, local_swap_bytes=0,
                preseal_payloads=len(hashes), ignored_payloads=0, hash_mismatches=0)
    manifest=dict(schema="model-m-stage1c-ext/phase2/v2", branch="master",lock=LOCK,
        parent_manifest=rel(PARENT),parent_sha256=PARENT_SHA,sha256=hashes,
        review_status="Awaiting independent review",archive=archive,
        cloud=dict(machines={"000–053":"c2d-highcpu-32","054–159":"n2-custom-64-81920"},
        compiler_handoff="g++ 12.2.0 -O3 -std=c++17 -march=native -fcx-limited-range",
        source_sha256=diag["source_sha256"],binary_sha256=diag["binary_sha256"],
        swap_telemetry="unavailable for remote shards"),
        numerical_diagnostics=diag["residuals"],counts=counts)
    if revision:
        original_hashes = original_seal["sha256"]
        unchanged = sum(hashes[name]==digest for name,digest in original_hashes.items())
        manifest.update(review_status="Round 1 REVISE; revised text awaits Round 2",
                        round1_review=rel(REVIEW), superseded_manifest_sha256=ROUND1_SHA,
                        revision=dict(preserved_payloads=unchanged, changed_editorial_files=len(original_hashes)-unchanged,
                                      failed_prepublication_attempts=failed_revisions,
                                      added_verbatim_reviews=1, solver_replays=0, shard_replays=0,
                                      archive_verification="Compressed bytes match the audited Round 1 archive."))
    export(MANIFEST,manifest)
    scratch=SCRATCH/(SUMS.name+".partial")
    scratch.write_text(f"{sha(MANIFEST)}  {MANIFEST.name}\n")
    os.replace(scratch,SUMS)
    require(check_digests(read_json(MANIFEST)["sha256"])==len(files), "seal readback")
    print(f"Sealed {len(files)} payloads, {prior_count} prior hashes, {links} report links, "
          f"{guard_count} local guards through seal. {sha(MANIFEST)}")


def verify():
    m=read_json(MANIFEST)
    require(git("branch","--show-current")=="master" and git("rev-parse","HEAD")==m["lock"]==LOCK,"HEAD changed")
    files=payloads()
    require(sorted(m["sha256"])==sorted(rel(p) for p in files),"payload set changed")
    check_eligible([*files,MANIFEST,SUMS])
    require(check_digests(m["sha256"])==m["counts"]["preseal_payloads"],"payload count")
    require(parent_audit()==m["counts"]["prior_sealed_payloads"], "prior payloads")
    require(link_count()==m["counts"]["local_report_links"], "report links")
    require(m["parent_sha256"]==PARENT_SHA and m["archive"]["path"]==rel(ARCHIVE), "data binding")
    if "superseded_manifest_sha256" in m:
        require(m["superseded_manifest_sha256"]==ROUND1_SHA and sha(REVIEW)==REVIEW_SHA, "audit binding")
    require(SUMS.read_text()==f"{sha(MANIFEST)}  {MANIFEST.name}\n", "detached seal")
    checked=subprocess.check_output(["sha256sum","-c",SUMS.name],cwd=MEASURE,text=True)
    require(checked.strip()==MANIFEST.name+": OK", "manifest integrity")
    print(checked,end="")
    print(f"Verified {len(files)}/{len(files)} payloads. Manifest SHA-256 {sha(MANIFEST)}")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=["seal","revise","close-and-verify","verify"])
    mode=parser.parse_args().mode
    if mode in ("seal","revise"):
        seal(revision=mode=="revise")
    else:
        verify()
