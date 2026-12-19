#!/usr/bin/env python3
"""
tier1_runner.py — Parallel Guarded Tier-1 Physics Kill-Screen Orchestrator

Runs N independent Tier-1 physics scripts in parallel through `scripts/s11c_guarded_run.py`
(`--pool tier1`, per-job memory cap, zero swap, no deadlines, single-threaded BLAS per worker),
waits for all to finish, and prints a unified physics scoreboard.

Usage:
  python3 research/substructure_gates/lib/tier1_runner.py \\
    --memory-gib 4 \\
    --tag sprint1 \\
    scriptA.py scriptB.py scriptC.py scriptD.py
"""

from __future__ import annotations

import argparse
import json
import os
import pathlib
import subprocess
import sys
import time
from typing import Any


REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
GUARD_SCRIPT = REPO_ROOT / "scripts" / "s11c_guarded_run.py"


def run_parallel_batch(
    scripts: list[str],
    *,
    tag: str,
    pool: str = "tier1",
    memory_gib: int = 4,
    tasks_max: int = 32,
) -> list[dict[str, Any]]:
    t0 = time.perf_counter()
    procs: list[tuple[str, pathlib.Path, subprocess.Popen[str]]] = []
    env = os.environ.copy()
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["NUMEXPR_NUM_THREADS"] = "1"
    env["PYTHONPATH"] = str(REPO_ROOT) + (":" + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")

    for idx, sc in enumerate(scripts):
        sc_path = pathlib.Path(sc)
        name = sc_path.stem
        log_dir = REPO_ROOT / "_scratch" / "s11c" / f"tier1_{tag}_{idx:02d}_{name}"
        log_dir.parent.mkdir(parents=True, exist_ok=True)
        cmd = [
            sys.executable,
            str(GUARD_SCRIPT),
            "--pool",
            pool,
            "--memory-gib",
            str(memory_gib),
            "--tasks-max",
            str(tasks_max),
            "--log-directory",
            str(log_dir),
            "--",
            sys.executable,
            "-B",
            "-W",
            "error",
            str(sc_path),
        ]
        print(f"[tier1] Launching {name} -> {log_dir.relative_to(REPO_ROOT)}", flush=True)
        p = subprocess.Popen(cmd, cwd=str(REPO_ROOT), env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        procs.append((name, log_dir, p))

    results: list[dict[str, Any]] = []
    for name, log_dir, p in procs:
        out, err = p.communicate()
        outcome_f = log_dir / "outcome.json"
        stdout_f = log_dir / "stdout"
        outcome = json.loads(outcome_f.read_text(encoding="utf-8")) if outcome_f.is_file() else {}
        child_stdout = stdout_f.read_text(encoding="utf-8") if stdout_f.is_file() else ""
        parsed_json = None
        try:
            parsed_json = json.loads(child_stdout)
        except Exception:
            parsed_json = None
        results.append(
            {
                "name": name,
                "returncode": p.returncode,
                "wall_seconds": outcome.get("wallSeconds"),
                "stderr_bytes": outcome.get("stderrBytes"),
                "limits_verified": outcome.get("limitsVerified"),
                "unit": outcome.get("unit"),
                "parsed_json": parsed_json,
                "stdout_tail": child_stdout.strip().splitlines()[-8:] if child_stdout.strip() else [],
                "guard_stderr": err.strip(),
            }
        )

    wall_total = round(time.perf_counter() - t0, 2)
    print(f"\n=== Tier-1 Parallel Batch '{tag}' Complete ({len(results)} jobs in {wall_total}s wall) ===")
    for r in results:
        status = "OK" if (r["returncode"] == 0 and r["stderr_bytes"] == 0) else f"FAIL(rc={r['returncode']})"
        print(f"  {r['name']:40s} | {status:10s} | {str(round(r['wall_seconds'] or 0.0, 2)):>7s}s | unit={r['unit']}")
        if isinstance(r["parsed_json"], dict):
            summary_keys = [k for k in ("verdict", "passed", "all_checks_ok", "D_star", "E_wall") if k in r["parsed_json"]]
            if summary_keys:
                kv = ", ".join(f"{k}={r['parsed_json'][k]}" for k in summary_keys)
                print(f"    -> {kv}")
    return results


def main() -> int:
    ap = argparse.ArgumentParser(description="Run Tier-1 physics kill-screen scripts in parallel via s11c_guarded_run.py.")
    ap.add_argument("--tag", required=True, help="Batch tag for _scratch/s11c/tier1_<tag>_*")
    ap.add_argument("--pool", default="tier1", help="Guarded pool name")
    ap.add_argument("--memory-gib", type=int, default=4, help="Per-job memory cap in GiB")
    ap.add_argument("--tasks-max", type=int, default=32, help="Per-job tasks cap")
    ap.add_argument("scripts", nargs="+", help="Tier-1 physics script paths to execute in parallel")
    args = ap.parse_args()
    res = run_parallel_batch(args.scripts, tag=args.tag, pool=args.pool, memory_gib=args.memory_gib, tasks_max=args.tasks_max)
    return 0 if all(r["returncode"] == 0 and r["stderr_bytes"] == 0 for r in res) else 1


if __name__ == "__main__":
    raise SystemExit(main())
