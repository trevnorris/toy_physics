#!/usr/bin/env python3
"""Fresh, pinned, no-retry Stage A1 guarded run; bookkeeping only."""
import argparse
from datetime import datetime, timezone
import fcntl
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[3]
BASE = '73289231ef96283fe8917db301374f5c97aece05'
PREFIX = 'path_a_stage1_a1'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--name',required=True)
    p.add_argument('--input',action='append',default=[])
    p.add_argument('--memory-gib',type=int,default=2)
    p.add_argument('--wolfram',action='store_true')
    p.add_argument('--tasks-max',type=int,default=64)
    p.add_argument('command',nargs=argparse.REMAINDER)
    a=p.parse_args()
    if not re.fullmatch('[a-z0-9_]+',a.name):
        raise ValueError('Invalid run name')
    command=a.command[1:] if a.command[:1]==['--'] else a.command
    scratch=ROOT/'_scratch'/PREFIX/'runs'/a.name
    scratch.mkdir(parents=True,exist_ok=False)
    original=ROOT/'_scratch'/PREFIX/'prelaunch_pins.json'
    inputs=[Path(__file__),ROOT/'scripts/s11c_guarded_run.py',original]+[ROOT/x for x in a.input]
    head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip()
    pins={'created_utc':datetime.now(timezone.utc).isoformat(),'baseline_HEAD':head,
          'initial_pins_sha256':digest(original),'input_sha256':{str(x.relative_to(ROOT)):digest(x) for x in inputs},
          'command':command,'deadlines':{'wall':None,'CPU':None,'inactivity':None}}
    (scratch/'prelaunch.json').write_text(json.dumps(pins,indent=2)+'\n')
    if head!=BASE:
        raise RuntimeError('Baseline changed; no scientific child launched')
    kernel_lock=None
    if a.wolfram:
        old=ROOT/'_scratch/s11c'/f'{PREFIX}_input_wolfram_host/outcome.json'
        while not old.exists():
            time.sleep(5)
        kernel_lock=(ROOT/'_scratch'/PREFIX/'wolfram_serial.lock').open('a')
        fcntl.flock(kernel_lock,fcntl.LOCK_EX)
    folder=ROOT/'_scratch/s11c'/f'{PREFIX}_{a.name}'
    guarded=[sys.executable,str(ROOT/'scripts/s11c_guarded_run.py'),'--pool',PREFIX,
             '--memory-gib',str(a.memory_gib),'--tasks-max',str(a.tasks_max),'--log-directory',str(folder),'--',*command]
    (scratch/'guard_command.json').write_text(json.dumps(guarded,indent=2)+'\n')
    with (scratch/'launcher.stdout').open('xb') as stdout,(scratch/'launcher.stderr').open('xb') as stderr:
        result=subprocess.run(guarded,cwd=ROOT,stdout=stdout,stderr=stderr)
    receipt={'exit_code':result.returncode,'ended_utc':datetime.now(timezone.utc).isoformat(),'guard_directory':str(folder)}
    (scratch/'completion.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps({'name':a.name,**receipt}),flush=True)
    return result.returncode


if __name__=='__main__':
    sys.exit(main())
