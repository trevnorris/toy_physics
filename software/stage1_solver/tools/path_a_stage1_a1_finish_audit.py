#!/usr/bin/env python3
"""Completion hook: run the saved-output comparison once Wolfram terminates.

Waits locally without model polling, deadlines, retries, or scientific imports.
It preserves the running Wolfram job and every original source pin.
"""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[3]
PREFIX = 'path_a_stage1_a1'
SCRATCH = ROOT/'_scratch'/PREFIX
DATA = ROOT/'research/pde_ledger_v3/_measurements'/f'{PREFIX}_data'
WL = ROOT/'_scratch/s11c'/f'{PREFIX}_input_wolfram_host'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    # Exclusive receipt prevents duplicate completion hooks.
    with (SCRATCH/'completion_hook_started.json').open('x') as stream:
        json.dump({'started_utc': datetime.now(timezone.utc).isoformat(),
                   'script_sha256': sha(Path(__file__)), 'wait_deadline': None}, stream)
    while not (WL/'outcome.json').exists():
        time.sleep(5)
    outcome = json.loads((WL/'outcome.json').read_text())
    if outcome['exitCode'] != 0 or not outcome['limitsVerified']:
        print(json.dumps({'wolfram_outcome': outcome, 'comparison_started': False}), flush=True)
        return 1
    source = ROOT/'software/stage1_solver/tools'/f'{PREFIX}_compare.py'
    child = [sys.executable, str(source), '--data', str(DATA),
             '--figure', str(ROOT/'software/stage1_solver/reports/figures'/f'{PREFIX}.png'),
             '--wolfram-log', str(WL/'stdout')]
    command = [sys.executable, str(ROOT/'scripts/s11c_guarded_run.py'), '--pool', PREFIX,
               '--memory-gib', '2', '--log-directory', str(ROOT/'_scratch/s11c'/f'{PREFIX}_input_compare_host'), '--', *child]
    inputs = [source, Path(__file__), DATA/'input_audit_sympy.json', DATA/'input_audit_wolfram.json']
    with (SCRATCH/'compare_host_invocation.json').open('x') as stream:
        json.dump({'command': command, 'created_utc': datetime.now(timezone.utc).isoformat(),
                   'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in inputs},
                   'baseline_prelaunch_pins_sha256': sha(SCRATCH/'prelaunch_pins.json')}, stream, indent=2)
    environment = os.environ.copy()
    environment['MPLCONFIGDIR'] = str(SCRATCH/'matplotlib')
    with (SCRATCH/'compare_host_launcher.stdout').open('xb') as out, (SCRATCH/'compare_host_launcher.stderr').open('xb') as err:
        result = subprocess.run(command, cwd=ROOT, stdout=out, stderr=err, env=environment)
    with (SCRATCH/'completion_hook_result.json').open('x') as stream:
        json.dump({'comparison_exit_code': result.returncode, 'ended_utc': datetime.now(timezone.utc).isoformat()}, stream)
    print(json.dumps({'comparison_exit_code': result.returncode, 'stage_complete': False}), flush=True)
    return result.returncode


if __name__ == '__main__':
    sys.exit(main())
