#!/usr/bin/env python3
"""Read-only provenance packaging for the stopped Stage 1A preflight."""
import argparse
import hashlib
import json
import os
from pathlib import Path


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    config = json.loads(args.input.read_text())
    folder = Path(config["completed_guard_directory"])
    guard = {name: json.loads((folder / (name + ".json")).read_text())
             for name in ("invocation", "effective-limits", "limit-validation",
                          "duration-validation", "child-outcome", "outcome")}
    artifacts = {path: digest(path) for path in config["artifacts"]}
    run_invocation = guard["invocation"]
    self_guard = Path(os.environ["S11C_POOLED_GUARD_MANIFEST"]).parent
    result = {
        "base_commit": config["base_commit"],
        "status": "partial_preflight_stopped_for_angle_dimension_clarification",
        "review_status": "not_reviewed",
        "scientific_runs": [{
            "guard_command": config["completed_guard_command"],
            "workload_command": run_invocation["command"],
            "guard": guard,
            "literal_stdout": (folder / "stdout").read_text(),
            "literal_stderr": (folder / "stderr").read_text(),
            "guard_script_sha256": digest("scripts/s11c_guarded_run.py"),
        }],
        "artifact_sha256": artifacts,
        "packaging": {
            "command": config["packaging_guard_command"],
            "source_sha256": digest(__file__),
            "config_sha256": digest(args.input),
            "effective_limits": json.loads((self_guard / "effective-limits.json").read_text()),
            "duration_validation": json.loads((self_guard / "duration-validation.json").read_text()),
        },
        "remaining_scientific_scope": "All requested dynamics and remaining dimensions; no replay performed.",
    }
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"output": str(args.output), "artifact_sha256": artifacts,
                      "scientific_guard_outcome": guard["outcome"],
                      "effective_limits": guard["effective-limits"],
                      "duration": guard["duration-validation"]}, sort_keys=True), flush=True)
    # Administrative/resource checks only, after the raw record is written.
    if (guard["effective-limits"]["memory.max"] != "2147483648"
            or guard["effective-limits"]["memory.swap.max"] != "0"
            or guard["duration-validation"]["actual"]["RuntimeMaxUSec"] != "infinity"
            or guard["outcome"]["exitCode"] != 0):
        raise RuntimeError("Guard provenance does not establish the requested execution limits")


if __name__ == "__main__":
    main()
