"""Seal the Round 1 revision with its guard receipt and the two historical manifests."""
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import subprocess
import sys

from path_a_stage2_a2_seal import BASE, PREFIX, RAW, REPORTS, ROOT, SCRATCH
from path_a_stage2_a2_seal import digest, git, load, record, relative
from path_a_stage2_a2_seal_clean import GUARDS, MANIFEST, SIDECAR, completed_run, replace_file


PRIOR_SHA = "b0243dc9cdef82cf4b74ebabc2b1f49bf0f3dafd760d6b43a77bd505341570db"
ARCHIVE = SCRATCH / "seal_before_round1_revision"
FIRST_SYMPY = SCRATCH / "round1_sympy_first_output"
SEAL_RUN = GUARDS / (PREFIX + "_round1_seal")
SELF = Path(__file__).resolve()
PREPARED = SCRATCH / "round1_seal_payload.json"
REVIEW = REPORTS / (PREFIX + "_opus_review_r1.md")
SYMPY = RAW / "v2b_geodesic_lock_sympy.jsonl"
WOLFRAM = RAW / "v2b_geodesic_lock_wolfram.jsonl"
FIGURE_DATA = RAW / "round1_figure_endpoints.jsonl"
OUTPUTS = {
    "v2b_geodesic_lock_sympy": FIRST_SYMPY / SYMPY.name,
    "v2b_geodesic_lock_wolfram": WOLFRAM,
    "v2b_fluid_jets": SYMPY,
    "round1_figure": FIGURE_DATA,
}
FIGURE = REPORTS / "figures" / (PREFIX + ".png")
REVISED = {REPORTS / (PREFIX + ".md"), REPORTS / (PREFIX + "_methods.md"), FIGURE}


def read_rows(path):
    return [json.loads(line) for line in path.read_text().splitlines()]


def verify_history(data):
    if (digest(ARCHIVE / MANIFEST.name) != PRIOR_SHA or digest(MANIFEST) != PRIOR_SHA
            or SIDECAR.read_bytes() != (ARCHIVE / SIDECAR.name).read_bytes()
            or SIDECAR.read_text().split() != [PRIOR_SHA, relative(MANIFEST)]):
        raise ValueError("The 25-run seal or its detached checksum changed")
    if data["baseline"] != BASE or git("rev-parse", "HEAD") != BASE or git("branch", "--show-current") != data["branch"]:
        raise ValueError("The pinned branch or baseline changed")
    old_ids = {run["id"] for run in data["runs"]}
    new_ids = {PREFIX + "_" + suffix for suffix in OUTPUTS} | {SEAL_RUN.name}
    actual_ids = {p.name for p in GUARDS.glob(PREFIX + "_*") if p.is_dir()}
    if len(old_ids) != 25 or actual_ids != old_ids | new_ids:
        raise ValueError("Unexpected guard inventory")
    for run in data["runs"]:
        files = sorted((GUARDS / run["id"]).iterdir())
        if [record(p) for p in files if p.is_file()] != run["guardArtifacts"]:
            raise ValueError(f"Changed historical run {run['id']}")
    for item in data["artifacts"]:
        path = ROOT / item["path"]
        historical = ARCHIVE / path.name if path in REVISED else path
        if historical.stat().st_size != item["bytes"] or digest(historical) != item["sha256"]:
            raise ValueError(f"Changed historical artifact {historical}")
    for target, expected in {**data["prelaunch"]["sources"], **data["immutableInputHashes"]}.items():
        if digest(ROOT / target) != expected:
            raise ValueError(f"Changed immutable input {target}")


def pinned_files():
    paths = set()
    for name in ("geodesic_lock", "geodesic_jets", "round1_figure", "round1_seal"):
        pin = SCRATCH / (name + ".prelaunch.sha256")
        paths.add(pin)
        for line in pin.read_text().splitlines():
            checksum, target = line.split(maxsplit=1)
            path = ROOT / target
            if name == "geodesic_lock" and path.suffix == ".py":
                path = FIRST_SYMPY / path.name
            if digest(path) != checksum:
                raise ValueError(f"Changed pinned source or input {path}")
            paths.add(path)
    return paths


def revision_runs():
    runs = []
    for suffix, output in OUTPUTS.items():
        folder = GUARDS / (PREFIX + "_" + suffix)
        run = completed_run(folder)
        if (folder / "stdout").read_bytes() != output.read_bytes():
            raise ValueError(f"Raw output and transcript differ for {suffix}")
        if output == WOLFRAM:
            rows = read_rows(output)
            if rows[-1]["object"] != "kernel_messages":
                raise ValueError("Missing Wolfram message count")
            run["wolframMessageCount"] = int(rows[-1]["value"]["count"])
            run["kernelMessageMarkerLines"] = sum(
                "::" in line for file in ("stdout", "stderr") for line in (folder / file).read_text().splitlines()
            )
        runs.append(run)
    return runs


def kernel_windows(runs):
    windows = []
    for run in sorted(runs, key=lambda r: r["invocation"]["startedUtc"]):
        if run["invocation"]["command"][0] != "wolframscript":
            continue
        if (run["wolframMessageCount"] or run["kernelMessageMarkerLines"]
                or run["invocation"]["tasksMax"] != 64 or run["effectiveLimits"]["pids.max"] != "64"):
            raise ValueError(f"Invalid kernel receipt {run['id']}")
        samples = read_rows(GUARDS / run["id"] / "resource-samples.jsonl")
        window = [samples[0]["utc"], samples[-1]["utc"]]
        if windows and windows[-1][1] >= run["invocation"]["startedUtc"]:
            raise ValueError("Wolfram time windows overlap")
        windows.append(window)
    return windows


def prepare():
    if Path(os.environ["S11C_POOLED_GUARD_MANIFEST"]).resolve() != SEAL_RUN / "invocation.json":
        raise RuntimeError("The preparation requires its dedicated pooled guard")
    data = load(MANIFEST)
    verify_history(data)
    paths = pinned_files() | set(OUTPUTS.values()) | set(ARCHIVE.iterdir()) | {REVIEW}
    inventory = {item["path"]: item for item in data["artifacts"]}
    inventory.update((relative(p), record(p)) for p in REVISED | paths)
    data["artifacts"] = list(inventory.values())
    data["runs"].extend(revision_runs())
    windows = kernel_windows(data["runs"])
    reports = [line.removeprefix("VERDICT: ").strip() for line in REVIEW.read_text().splitlines()
               if line.startswith("VERDICT: ")]
    if len(reports) != 1:
        raise ValueError("Independent review must have one recorded verdict")
    verdict, = reports
    prev = {"sha256": PRIOR_SHA, "archive": relative(ARCHIVE / MANIFEST.name)}
    data.update(
        stageComplete=True, reviewLaunched=True, round1Verdict=verdict, clearanceClaimed=False,
        round1Review={"report": relative(REVIEW), "reviewedManifestSHA256": PRIOR_SHA,
                      "verdict": verdict, "additionalReviewLaunched": False},
        status="Stage A2 complete. Reports and geodesic-lock evidence revised following the existing Round 1 review.",
        round1Evidence={
            "sympy": relative(SYMPY), "wolfram": relative(WOLFRAM),
            "initialSymPyAttempt": relative(FIRST_SYMPY / SYMPY.name),
            "initialSymPySource": relative(FIRST_SYMPY / (PREFIX + "_v2b_geodesic_lock.py")),
            "finiteTimeComparisons": relative(FIGURE_DATA), "figure": relative(FIGURE),
        },
        sealHistory=[data["previousSeal"], prev], previousSeal=prev,
        runCount=len(data["runs"]) + 1, wolframRunCount=len(windows), wolframSampleWindows=windows,
    )
    with PREPARED.open("x") as out:
        json.dump(data, out, indent=2, allow_nan=False)
        out.write("\n")
    print(digest(PREPARED), flush=True)


def publish():
    # The final receipt exists only after the guard has closed the preparation.
    receipt = completed_run(SEAL_RUN)
    if (SEAL_RUN / "stdout").read_text().strip() != digest(PREPARED) or digest(MANIFEST) != PRIOR_SHA:
        raise ValueError("Guarded payload or prior seal changed before publication")
    data = load(PREPARED)
    data["runs"].append(receipt)
    if len(data["runs"]) != data["runCount"]:
        raise ValueError("Incomplete receipt inventory")
    data["artifacts"].append(record(PREPARED))
    data["sealedUtc"] = datetime.now(timezone.utc).isoformat()
    replace_file(MANIFEST, (json.dumps(data, indent=2, allow_nan=False) + "\n").encode())
    checksum = digest(MANIFEST)
    replace_file(SIDECAR, (checksum + "  " + relative(MANIFEST) + "\n").encode())
    print(json.dumps({"manifestSHA256": checksum, "runCount": data["runCount"]}))


if __name__ == "__main__":
    if sys.argv[1:] == ["--prepare"]:
        prepare()
    elif not sys.argv[1:]:
        if SEAL_RUN.exists() or PREPARED.exists():
            raise SystemExit("This seal run already exists")
        subprocess.run([sys.executable, "scripts/s11c_guarded_run.py", "--pool", "path-a-stage2-a2",
                        "--memory-gib", "2", "--log-directory", relative(SEAL_RUN), "--",
                        sys.executable, "-B", relative(SELF), "--prepare"], cwd=ROOT, check=True)
        publish()
    else:
        raise SystemExit("Run without arguments to launch the guarded seal")
