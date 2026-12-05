"""Seal the reviewed evidence under the pool and attach the seal job's closed receipt."""
import ast
import json
import os
import sys
from datetime import datetime, timezone
from pathlib import Path
from tempfile import NamedTemporaryFile

from path_a_stage3_a3a_common import DATA, LOCK, PREFIX, ROOT, SCRATCH, sha
from path_a_stage3_a3a_launch import launch
from path_a_stage3_a3a_seal import check, guards, lines, load, out, receipt, record, rel, reports, tools

ORIGINAL = "3488a43c0e5f84e23153752734090864dcc97bc69dbf0dc14d9d03249868aad6"
ARCHIVE = DATA / (PREFIX + "_pre_r1")
SEAL_ID = PREFIX + "_seal_clean"
SEAL_DIR = guards / SEAL_ID
PAYLOAD = SCRATCH / (PREFIX + "_seal_clean_payload.json")
INSPECTION = SCRATCH / (PREFIX + "_inspection_clean.json")
FIGURE = reports / "figures" / (PREFIX + ".png")
REVISED = [reports / (PREFIX + ".md"), reports / (PREFIX + "_methods.md"), FIGURE]
REVIEW = reports / (PREFIX + "_opus_review_r1.md")
NEW_JOBS = ("checks_clean_wolfram", "compare_clean", "figure_clean")
NEW_DATA = ("checks_clean_wolfram", "comparison_clean", "figure_clean")


def archived(path):
    return ARCHIVE / path.relative_to(ROOT)


def validate(item, path):
    if path.stat().st_size != item["bytes"] or sha(path) != item["sha256"]:
        raise ValueError(f"Artifact changed: {path}")


def preserve_old(m):
    old_lookup = {item["path"]: item for item in m["scientificArtifacts"]}
    for key, item in old_lookup.items():
        path = ROOT / key
        validate(item, archived(path) if path in REVISED else path)
    for item in m["arithmeticRuntime"]:
        validate(item, ROOT / item["path"])
    for r in m["runs"]:
        entries = r["guardArtifacts"]
        if {p for p in (guards / r["id"]).iterdir()} != {ROOT / a["path"] for a in entries}:
            raise ValueError("Prior run directory changed: " + r["id"])
        for item in entries:
            validate(item, ROOT / item["path"])
    for admission in m["prelaunchRefusals"]:
        for item in admission["files"]:
            validate(item, ROOT / item["path"])
    prior_raw = {ROOT / k for k in old_lookup if (ROOT/k).parent==DATA and k.endswith(".jsonl")}
    new_raw = {DATA / f"{PREFIX}_{name}.jsonl" for name in NEW_DATA}
    if set(DATA.glob("*.jsonl")) != prior_raw | new_raw or len(prior_raw)!=67 or len(m["runs"])!=68:
        raise ValueError("Unexpected prior or revised data inventory")
    return dict(runDirectories=len(m["runs"]), runDirectoryFiles=sum(len(r["guardArtifacts"]) for r in m["runs"]),
                priorDataJSONL=len(prior_raw), rawJSONL=64, priorMeasureFigureReportJSONL=3,
                previousArtifactsVerified=True, priorRunRecordsRetained=True)


def prepare():
    if Path(os.environ["S11C_POOLED_GUARD_MANIFEST"]).resolve() != SEAL_DIR / "invocation.json":
        raise ValueError("Unexpected guard")
    if sha(out)!=ORIGINAL or sha(archived(out))!=ORIGINAL or check.read_bytes()!=archived(check).read_bytes():
        raise ValueError("Original seal or sidecar mismatch")
    if check.read_text().split()!=[ORIGINAL, rel(out)]:
        raise ValueError("Historical sidecar does not identify the original manifest")
    m = load(archived(out))
    if m["LOCK_HEAD"]!=LOCK or not REVIEW.read_text().rstrip().endswith("VERDICT: REVISE"):
        raise ValueError("Baseline or review identifier mismatch")
    m["preservationAudit"] = preserve_old(m)
    old_ids = {r["id"] for r in m["runs"]}
    additions = [receipt(guards / f"{PREFIX}_{job}") for job in NEW_JOBS]
    expected = old_ids | {r["id"] for r in additions} | {SEAL_ID}
    admitted = {p.name for p in guards.glob(PREFIX+"_*") if (p/"invocation.json").is_file()}
    if expected!=admitted or any(r["outcome"]["exitCode"] for r in additions):
        raise ValueError("New run inventory")
    w = additions[0]
    if w["wolframMessages"] or w["kernelMessageMarkerLines"]:
        raise ValueError("New Wolfram output contains a kernel message")
    m["runs"].extend(additions)
    m["runCount"] = len(m["runs"])+1
    kernels = sorted((r for r in m["runs"] if "wolframMessages" in r), key=lambda r:r["invocation"]["startedUtc"])
    for earlier, later in zip(kernels,kernels[1:]):
        if earlier["sampleWindow"][1]>=later["invocation"]["startedUtc"]:
            raise ValueError("Overlapping Wolfram windows")
    m["wolframSampleWindows"] = [dict(run=r["id"],window=r["sampleWindow"],messages=r["wolframMessages"]) for r in kernels]
    m["wolframRunCount"] = len(kernels)
    m["wolframMessageCount"] = sum(r["wolframMessages"] for r in kernels)
    m["wolframZeroMessageRuns"] = sum(not (r["wolframMessages"] or r["kernelMessageMarkerLines"]) for r in kernels)
    m["strictZeroMessageHistory"] = m["wolframZeroMessageRuns"]==len(kernels)
    comparison = DATA / (PREFIX+"_comparison_clean.jsonl")
    results = lines(comparison)
    if results[-1]["object"]!="verification" or not results[-1]["symbolicAgreement"] or results[-1]["spotCount"]!=2:
        raise ValueError("Clean comparison incomplete")
    if results[0]["wolframSHA256"]!=sha(DATA/results[0]["wolfram"]) or results[0]["sympySHA256"]!=sha(DATA/results[0]["sympy"]):
        raise ValueError("Clean comparison input digest")
    m["scientificCalculationsComplete"] = m["scientificCalculationsComplete"] and not m["scientificGridCoverage"]["unresolved"]
    m["stageComplete"] = m["scientificCalculationsComplete"] and m["strictZeroMessageHistory"]
    m["reviewLaunched"] = True
    m["round1Verdict"] = "REVISE"
    m["clearanceClaimed"] = False
    m["round1Review"] = record(REVIEW)
    m["status"] = "Scientific coverage is complete. All four provenance checks have successful clean evidence. The original exit-2 kernel remains in the history."
    m["activeCleanChecks"] = dict(wolfram=rel(DATA/results[0]["wolfram"]), sympy=rel(DATA/results[0]["sympy"]),
                                  comparison=rel(comparison), run=w["id"], kernelMessages=0, transcriptMarkerLines=0)
    m["previousSeal"] = dict(manifest=record(archived(out)), checksum=record(archived(check)),
                             sealedUtc=m.pop("sealedUtc"), archiveRoot=rel(ARCHIVE),
                             previousReportAndFigurePaths={rel(p):rel(archived(p)) for p in REVISED})
    m["figureInspection"] = load(INSPECTION)
    if not m["figureInspection"]["visuallyInspected"] or m["figureInspection"]["sha256"]!=sha(FIGURE):
        raise ValueError("Figure inspection no longer matches")
    supplemental = [INSPECTION, REVIEW, archived(out), archived(check), *map(archived, REVISED),
                    *(DATA/f"{PREFIX}_{name}.jsonl" for name in NEW_DATA)]
    scripts = [tools/f"{PREFIX}_{name}" for name in ("checks_clean.wl","compare_clean.py","figure_clean.py","seal_clean.py")]
    for p in scripts:
        if p.suffix==".py" and any(isinstance(node,ast.Assert) for node in ast.walk(ast.parse(p.read_text()))):
            raise ValueError("Unexpected assertion: "+rel(p))
    supplemental.extend(scripts)
    supplemental.extend(SCRATCH / f"{PREFIX}_{job}_pin.json" for job in (*NEW_JOBS,"seal_clean"))
    paths = {ROOT/r["path"] for r in m["scientificArtifacts"]} | set(supplemental)
    m["scientificArtifacts"] = [record(p) for p in sorted(paths)]
    with PAYLOAD.open("x") as f:
        json.dump(m,f,indent=2,allow_nan=False)
        f.write("\n")
    print(sha(PAYLOAD),flush=True)


def replace_text(path,text):
    with NamedTemporaryFile("w", dir=path.parent, prefix=PREFIX+"_publish_", delete=False) as f:
        f.write(text)
        f.flush()
        os.fsync(f.fileno())
    os.chmod(f.name, path.stat().st_mode & 0o777)
    os.replace(f.name,path)


def publish():
    own = receipt(SEAL_DIR)
    if own["outcome"]["exitCode"] or (SEAL_DIR/"stdout").read_text().strip()!=sha(PAYLOAD):
        raise ValueError("Incomplete or changed guarded seal payload")
    m = load(PAYLOAD)
    m["runs"].append(own)
    m["scientificArtifacts"].append(record(PAYLOAD))
    stamp = datetime.fromisoformat(own["sampleWindow"][1]).astimezone(timezone.utc)
    m["sealedUtc"] = stamp.isoformat()
    if len(m["runs"])!=m["runCount"]:
        raise ValueError("Seal receipt count")
    buf = json.dumps(m,indent=2,allow_nan=False)+"\n"
    if sha(out)==ORIGINAL:
        if check.read_bytes()!=archived(check).read_bytes():
            raise ValueError("Unexpected active checksum")
        replace_text(out,buf)
    elif out.read_text()!=buf:
        raise ValueError("Unrecognized current manifest")
    digest = sha(out)
    replace_text(check, f"{digest}  {rel(out)}\n")
    print(json.dumps(dict(manifestSHA256=digest,runCount=m["runCount"],wolframRunCount=m["wolframRunCount"])))


if __name__=="__main__":
    if sys.argv[1:]==["--prepare"]:
        prepare()
    elif sys.argv[1:]==["--publish"]:
        publish()
    elif not sys.argv[1:]:
        launch("seal_clean",[sys.executable,"-B",rel(Path(__file__).resolve()),"--prepare"])
        publish()
    else:
        raise SystemExit("Invoke without flags for a fresh guarded seal")
