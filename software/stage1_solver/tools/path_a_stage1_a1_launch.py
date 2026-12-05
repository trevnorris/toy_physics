#!/usr/bin/env python3
"""One-shot serialized guarded input audit with immutable prelaunch file pins.

This launcher does bookkeeping only. It does not retry, compute physics, impose
deadlines, change the guard, or import any previous scientific script.
"""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[3]
PREFIX = 'path_a_stage1_a1'
SCRATCH = ROOT / '_scratch' / PREFIX
TOOLS = ROOT / 'software/stage1_solver/tools'
DATA = ROOT / 'research/pde_ledger_v3/_measurements/path_a_stage1_a1_data'
BASELINE = '73289231ef96283fe8917db301374f5c97aece05'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def git(*args):
    return subprocess.check_output(['git', *args], cwd=ROOT, text=True).strip()


def write_new(path, obj):
    with path.open('x') as stream:
        json.dump(obj, stream, indent=2)
        stream.write('\n')


def main():
    SCRATCH.mkdir(parents=True, exist_ok=True)
    DATA.mkdir(parents=True, exist_ok=True)
    refs = ['356445e1', 'ba1431e7', '54b09766', 'b1f8de4b', '4a771f08',
            '185ad1a7', '645cfd86', '9c444d7a', 'bd6919ee']
    inputs = [TOOLS / (PREFIX + '_input_audit.py'), TOOLS / (PREFIX + '_input_audit.wl'),
              Path(__file__), ROOT / 'scripts/s11c_guarded_run.py',
              TOOLS / 'paper4_stage1e_heat_kernel.py', TOOLS / 'paper4_stage1e_induced_metric.py']
    pins = {'created_utc': datetime.now(timezone.utc).isoformat(),
            'baseline_HEAD': git('rev-parse', 'HEAD'), 'branch': git('branch', '--show-current'),
            'locked_commits': {ref: {'commit': git('rev-parse', ref), 'tree': git('rev-parse', ref+'^{tree}')} for ref in refs},
            'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in inputs},
            'forbidden_document_contents_read': False,
            'scope': 'Input audit only; no full Stage A1 completion claim'}
    write_new(SCRATCH / 'prelaunch_pins.json', pins)
    if pins['baseline_HEAD'] != BASELINE or pins['branch'] != 'ledger-v3-rebuild':
        raise RuntimeError('Baseline changed before launch; no computation started')
    jobs = [
        ('sympy', [sys.executable, str(inputs[0]), '--output', str(DATA / 'input_audit_sympy.json')]),
        ('wolfram', ['wolframscript', '-file', str(inputs[1]), str(DATA / 'input_audit_wolfram.json')]),
    ]
    for name, child in jobs:
        logdir = ROOT / '_scratch/s11c' / (PREFIX + '_input_' + name)
        command = [sys.executable, str(ROOT / 'scripts/s11c_guarded_run.py'),
                   '--pool', PREFIX, '--memory-gib', '2', '--log-directory', str(logdir), '--', *child]
        record = {'command': command, 'started_utc': datetime.now(timezone.utc).isoformat(),
                  'log_directory': str(logdir), 'prelaunch_pins_sha256': sha(SCRATCH / 'prelaunch_pins.json'),
                  'requested_wall_deadline': None, 'requested_CPU_deadline': None,
                  'requested_inactivity_deadline': None}
        write_new(SCRATCH / (name+'_invocation.json'), record)
        with (SCRATCH / (name+'_launcher.stdout')).open('xb') as out, (SCRATCH / (name+'_launcher.stderr')).open('xb') as err:
            result = subprocess.run(command, cwd=ROOT, stdout=out, stderr=err)
        record.update(exit_code=result.returncode, ended_utc=datetime.now(timezone.utc).isoformat())
        write_new(SCRATCH / (name+'_completion.json'), record)
        if result.returncode:
            print(json.dumps({'job': name, 'exit_code': result.returncode, 'stopped': True}), flush=True)
            return result.returncode
    write_new(SCRATCH / 'completion.json', {'completed': [name for name, _ in jobs],
              'ended_utc': datetime.now(timezone.utc).isoformat(), 'stage_complete': False})
    print(json.dumps({'completed': [name for name, _ in jobs], 'stage_complete': False}), flush=True)
    return 0


if __name__ == '__main__':
    sys.exit(main())
