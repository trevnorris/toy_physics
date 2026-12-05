#!/usr/bin/env python3
"""User-authorized replacement of the stalled initial Wolfram attempt only.

Preserve the original source and all evidence. Hold the stage's serial-kernel
lock before stopping the named service, so the already queued verifier cannot
overlap this fresh attempt. No timeout, automatic retry, or scientific import.
"""
from datetime import datetime, timezone
import fcntl
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import time

ROOT=Path(__file__).resolve().parents[3]
PREFIX='path_a_stage1_a1'


def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    scratch=ROOT/'_scratch'/PREFIX/'wolfram_tasks64'
    scratch.mkdir(parents=True,exist_ok=False)
    lock=(ROOT/'_scratch'/PREFIX/'wolfram_serial.lock').open('a')
    fcntl.flock(lock,fcntl.LOCK_EX)
    old=ROOT/'_scratch/s11c'/f'{PREFIX}_input_wolfram_host'
    spec=json.loads((old/'invocation.json').read_text())
    source=ROOT/'software/stage1_solver/tools'/f'{PREFIX}_input_audit.wl'
    pins=ROOT/'_scratch'/PREFIX/'prelaunch_pins.json'
    raw=ROOT/'research/pde_ledger_v3/_measurements'/f'{PREFIX}_data'
    newdata=raw/'input_audit_tasks64';newdata.mkdir(exist_ok=False)
    fixed_unit='s11c-guard-562a1498ed39'
    record={'authorization':'User answered Yes to stopping only s11c-guard-562a1498ed39 and making a fresh 64-task guarded attempt, preserving original evidence, 2 GiB, zero swap and no deadlines.',
            'baseline_HEAD':subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
            'old_unit_operand':spec['unit'],'authorized_unit':fixed_unit,
            'old_pins_sha256':digest(pins),'science_source_sha256':digest(source),
            'wrapper_sha256':digest(Path(__file__)),'created_utc':datetime.now(timezone.utc).isoformat()}
    (scratch/'prelaunch.json').write_text(json.dumps(record,indent=2)+'\n')
    if record['baseline_HEAD']!='73289231ef96283fe8917db301374f5c97aece05' or spec['unit']!=fixed_unit:
        raise RuntimeError('Baseline/unit mismatch; no service stopped')
    if digest(source)!=json.loads(pins.read_text())['input_sha256'][str(source.relative_to(ROOT))]:
        raise RuntimeError('Pinned Wolfram source changed; no service stopped')
    shutil.copyfile(raw/'input_audit_wolfram.json',scratch/'preserved_partial_wolfram.json')
    stopped=subprocess.run(['systemctl','--user','stop',fixed_unit],capture_output=True,text=True)
    (scratch/'stop_receipt.json').write_text(json.dumps({'command':stopped.args,'exit_code':stopped.returncode,
        'stdout':stopped.stdout,'stderr':stopped.stderr,'utc':datetime.now(timezone.utc).isoformat()},indent=2)+'\n')
    if stopped.returncode:return stopped.returncode
    while not (old/'outcome.json').exists():time.sleep(1)
    shutil.copyfile(raw/'input_audit_sympy.json',newdata/'input_audit_sympy.json')
    command=[sys.executable,str(ROOT/'scripts/s11c_guarded_run.py'),'--pool',PREFIX,'--memory-gib','2',
        '--tasks-max','64','--log-directory',str(ROOT/'_scratch/s11c'/f'{PREFIX}_input_wolfram_tasks64'),'--',
        'wolframscript','-file',str(source),str(newdata/'input_audit_wolfram.json')]
    (scratch/'guard_command.json').write_text(json.dumps(command,indent=2)+'\n')
    with (scratch/'launcher.stdout').open('xb') as out,(scratch/'launcher.stderr').open('xb') as err:
        result=subprocess.run(command,cwd=ROOT,stdout=out,stderr=err)
    receipt={'exit_code':result.returncode,'completed_utc':datetime.now(timezone.utc).isoformat(),
             'new_output':str(newdata/'input_audit_wolfram.json'),'old_output_unchanged':digest(raw/'input_audit_wolfram.json')==digest(scratch/'preserved_partial_wolfram.json')}
    (scratch/'completion.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt),flush=True)
    return result.returncode


if __name__=='__main__':sys.exit(main())
