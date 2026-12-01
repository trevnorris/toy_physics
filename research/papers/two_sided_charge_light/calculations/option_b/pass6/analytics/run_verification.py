#!/usr/bin/env python3
"""Serial paired CAS runner; invoke only inside the shared guard."""
import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--log-dir',type=Path,required=True);a=p.parse_args()
    here=Path(__file__).resolve().parent;cfg=json.loads(a.input.read_text());a.output.mkdir(parents=True,exist_ok=True);a.log_dir.mkdir(parents=True,exist_ok=True)
    paths=[a.output/(engine+'_results.json') for engine in ['sympy','wolfram']]
    if any(path.exists() for path in paths):raise SystemExit('Existing result: no implicit replay or overwrite')
    live=subprocess.run(['pgrep','-x','WolframKernel'],capture_output=True,text=True)
    if live.stdout.splitlines():raise SystemExit('A Wolfram kernel is already active; serial scheduling required')
    commands=[[sys.executable,str(here/'verify_sympy.py'),'--input',str(a.input.resolve()),'--output',str(paths[0].resolve())],['math','-noprompt','-script',str(here/'verify_wolfram.wl'),'--input',str(a.input.resolve()),'--output',str(paths[1].resolve())]]
    runs=[]
    for engine,cmd in zip(['sympy','wolfram'],commands):
        log=a.log_dir/(engine+'.log')
        with log.open('w') as f:r=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT)
        runs.append({'engine':engine,'command':cmd,'exit_code':r.returncode,'log_sha256':sha(log)})
        print(json.dumps(runs[-1]),flush=True)
        if r.returncode:raise SystemExit('CAS child failed; no automatic retry')
    datasets=[json.loads(path.read_text()) for path in paths];maps=[{row['name']:row for row in data['rows']} for data in datasets]
    names=sorted(set(maps[0])|set(maps[1]));checks=[]
    for name in names:
        pair=[mp.get(name) for mp in maps]
        checks.append({'name':name,'present_in_both':all(pair),'sympy_residual':pair[0]['residual'] if pair[0] else None,'wolfram_residual':pair[1]['residual'] if pair[1] else None,'both_symbolic_identities_hold':all(row and row['identity_holds'] for row in pair)})
    result={'authorship':cfg['authorship'],'scope':cfg['coverage'],'input_sha256':sha(a.input),'sources':{path.name:sha(path) for path in [here/'verify_sympy.py',here/'verify_wolfram.wl',Path(__file__)]},'runs':runs,'checks':checks,'unresolved':[row['name'] for row in checks if not row['both_symbolic_identities_hold']],'statement':'Zero algebraic residual does not establish the stipulated physical law, boundary prescription, or observational identification.'}
    (a.output/'verification_summary.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'identities':len(checks),'unresolved':result['unresolved']}),flush=True)
if __name__=='__main__':main()
