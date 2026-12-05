"""Verify the A2 supplement under the guard. Close the seal with the guard's final receipt."""
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import NamedTemporaryFile

from path_a_stage2_a2_seal import BASE, MEAS, PREFIX, RAW, REPORTS, ROOT, SCRATCH, TOOLS
from path_a_stage2_a2_seal import digest, git, load, record, relative


MANIFEST = MEAS / (PREFIX + ".json")
SIDECAR = MANIFEST.with_suffix(".json.sha256")
PRIOR_SHA = "5c9b147b909e1ae5bbb98c9a68f256af8d681dadc238e5013986f7a9daa54bcb"
ARCHIVE = SCRATCH / "seal_before_feedback_frame_clean"
PREPARED = SCRATCH / "feedback_frame_clean_seal_payload.json"
GUARDS = ROOT / "_scratch/s11c"
SUPPLEMENT = GUARDS / (PREFIX + "_feedback_frame_clean")
SEAL_RUN = GUARDS / (PREFIX + "_seal_clean")
OUTPUT = RAW / "feedback_frame_clean_sympy.jsonl"
SCHEMA = {
    "feedback_local_frame": {"vacuum_temporal", "vacuum_spatial", "reaction_exponent",
                             "empty_background_localized_mode", "bare_fluid_principal"},
    "static_initial_tadpoles": {"V1a_cons_or_wave", "V1b_written", "chemical", "V2b_initial_zero_shift"},
}


def completed_run(folder):
    inv = load(folder / "invocation.json")
    limits = load(folder / "limit-validation.json")
    outcome = load(folder / "outcome.json")
    duration = load(folder / "duration-validation.json")
    samples = [json.loads(line) for line in (folder / "resource-samples.jsonl").read_text().splitlines()]
    swap = max(int(row["memory.swap.current"]) for row in samples)
    if not (outcome["exitCode"] == 0 and outcome["childOutcome"]["exitCode"] == 0
            and outcome["limitsVerified"] and limits["verified"] and duration["verified"]
            and inv["pool"] == "path-a-stage2-a2" and limits["actual"]["memory.swap.max"] == "0"
            and swap == 0 and duration["actual"]["RuntimeMaxUSec"] == "infinity"
            and inv["wallDeadlineSeconds"] is None and inv["inactivityDeadlineSeconds"] is None):
        raise ValueError(f"Invalid completion or resource receipt in {folder}")
    return dict(id=folder.name, invocation=inv, outcome=outcome, limitsVerified=limits["verified"],
                effectiveLimits=limits["actual"], duration=duration, cpuDeadlineRequested=None,
                sampledMemoryHWMBytes=max(int(row["memory.current"]) for row in samples),
                kernelCgroupHWMBytes=max(int(row["memory.peak"]) for row in samples),
                sampledSwapHWMBytes=swap, sampleCount=len(samples),
                guardArtifacts=[record(p) for p in sorted(folder.iterdir()) if p.is_file()])


def prepare():
    if Path(os.environ["S11C_POOLED_GUARD_MANIFEST"]).resolve() != SEAL_RUN / "invocation.json":
        raise RuntimeError("Guarded preparation must use the clean seal run.")
    if git("rev-parse", "HEAD") != BASE or git("branch", "--show-current") != "ledger-v3-rebuild":
        raise RuntimeError("Baseline changed")
    if digest(MANIFEST) != PRIOR_SHA or digest(ARCHIVE / MANIFEST.name) != PRIOR_SHA:
        raise RuntimeError("Prior seal changed")
    if SIDECAR.read_bytes() != (ARCHIVE / SIDECAR.name).read_bytes() or SIDECAR.read_text().split()[0] != PRIOR_SHA:
        raise RuntimeError("Prior detached checksum changed")
    data = load(MANIFEST)
    folders = {p.name for p in GUARDS.glob(PREFIX + "_*") if p.is_dir()}
    if folders != {row["id"] for row in data["runs"]} | {SUPPLEMENT.name, SEAL_RUN.name}:
        raise ValueError("Unexpected run directory inventory")
    for run in data["runs"]:
        if [record(p) for p in sorted((GUARDS / run["id"]).iterdir()) if p.is_file()] != run["guardArtifacts"]:
            raise ValueError(f"Changed historical run directory {run['id']}")
    edited = {REPORTS / (PREFIX + ".md"), REPORTS / (PREFIX + "_methods.md")}
    artifacts = []
    for item in data["artifacts"]:
        path = ROOT / item["path"]
        old = ARCHIVE / path.name if path in edited else path
        if digest(old) != item["sha256"]:
            raise ValueError(f"Historical artifact changed: {old}")
        artifacts.append(record(path) if path in edited else item)
    for target, expected in {**data["prelaunch"]["sources"], **data["immutableInputHashes"]}.items():
        if digest(ROOT / target) != expected:
            raise ValueError(f"Input changed: {target}")
    new_scripts = [TOOLS / (PREFIX + "_feedback_frame_clean.py"), Path(__file__).resolve()]
    pins = [SCRATCH / "feedback_frame_clean.prelaunch.sha256", SCRATCH / "seal_clean.prelaunch.sha256"]
    for path, pin in zip(new_scripts, pins):
        expected, name = pin.read_text().strip().split(maxsplit=1)
        if name != relative(path) or digest(path) != expected:
            raise ValueError(f"Source differs from prelaunch pin: {path}")
    rows = [json.loads(line) for line in OUTPUT.read_text().splitlines()]
    if [row["object"] for row in rows] != list(SCHEMA):
        raise ValueError("Unexpected supplement object inventory")
    for row in rows:
        if set(row["value"]) != SCHEMA[row["object"]]:
            raise ValueError(f"Incomplete object: {row['object']}")
    supplement = completed_run(SUPPLEMENT)
    if supplement["invocation"]["command"][-2:] != [relative(new_scripts[0]), relative(OUTPUT)]:
        raise ValueError("Supplement invocation does not match its artifact")
    if (SUPPLEMENT / "stdout").read_bytes() != OUTPUT.read_bytes():
        raise ValueError("Supplement raw output differs from its guard transcript")
    data["artifacts"] = artifacts + [record(p) for p in [*new_scripts, *pins, OUTPUT, *sorted(ARCHIVE.iterdir())]]
    data["runs"].append(supplement)
    data.update(stageComplete=True, missingSupplementalSymPyObjects=[],
                status="Stage A2 complete. The clean SymPy supplement emitted both previously missing objects.",
                runCount=len(data["runs"]) + 1,
                previousSeal={"sha256": PRIOR_SHA, "archive": relative(ARCHIVE / MANIFEST.name)},
                supplementalSymPy={"output": relative(OUTPUT), "objects": list(SCHEMA), "run": SUPPLEMENT.name},
                sealProtocol="Guarded preparation verifies the evidence. After guard exit the publisher binds its final receipt, hashes the completed manifest and publishes the pair.")
    data["evidenceForSameTopics"].append(OUTPUT.name)
    with PREPARED.open("x") as out:
        json.dump(data, out, indent=2, allow_nan=False)
        out.write("\n")
    print(digest(PREPARED), flush=True)


def replace_file(path, payload):
    with NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
        tmp.write(payload)
        tmp.flush()
        os.fsync(tmp.fileno())
        os.fchmod(tmp.fileno(), path.stat().st_mode & 0o777)
    os.replace(tmp.name, path)


def publish():
    # The guard writes outcome.json and its final memory sample after prepare exits.
    # Only receipt binding and byte-level publication take place here.
    receipt = completed_run(SEAL_RUN)
    if (SEAL_RUN / "stdout").read_text().strip() != digest(PREPARED):
        raise ValueError("Prepared payload differs from the guarded digest")
    data = load(PREPARED)
    data["runs"].append(receipt)
    data["artifacts"].append(record(PREPARED))
    data["sealedUtc"] = datetime.now(timezone.utc).isoformat()
    if len(data["runs"]) != data["runCount"] or digest(MANIFEST) != PRIOR_SHA:
        raise ValueError("Run inventory or previous seal changed before publication")
    replace_file(MANIFEST, (json.dumps(data, indent=2, allow_nan=False) + "\n").encode())
    checksum = digest(MANIFEST)
    replace_file(SIDECAR, (checksum + "  " + relative(MANIFEST) + "\n").encode())
    print(json.dumps({"runCount": data["runCount"], "manifestSHA256": checksum}))


def main():
    if sys.argv[1:] == ["--prepare"]:
        prepare()
        return
    if sys.argv[1:]:
        raise SystemExit("Invoke without arguments to launch the guarded clean seal")
    subprocess.run([sys.executable, "scripts/s11c_guarded_run.py", "--pool", "path-a-stage2-a2",
                    "--memory-gib", "2", "--log-directory", relative(SEAL_RUN), "--",
                    sys.executable, "-B", relative(Path(__file__).resolve()), "--prepare"],
                   cwd=ROOT, check=True)
    publish()


if __name__ == "__main__":
    main()
