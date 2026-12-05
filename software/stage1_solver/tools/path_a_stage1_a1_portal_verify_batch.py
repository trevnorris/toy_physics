#!/usr/bin/env python3
"""One-shot serial independent Wolfram portal verification queue; no retries."""
import json
from pathlib import Path
import subprocess
import sys


def main():
    root=Path(__file__).resolve().parents[3];prefix='path_a_stage1_a1';scratch=root/'_scratch'/prefix/'portal_verification_batch'
    scratch.mkdir(exist_ok=False)
    records=[]
    for portal in ['P2','P1']:
        for token,mass in [('0','0'),('0p1','1/10'),('1','1'),('10','10')]:
            name='portal_verify_'+portal.lower()+'_m'+token
            command=[sys.executable,'software/stage1_solver/tools/'+prefix+'_run_resumed.py','--name',name,'--wolfram','--input','software/stage1_solver/tools/'+prefix+'_portal_verify.wl','--','wolframscript','-file','software/stage1_solver/tools/'+prefix+'_portal_verify.wl',portal,mass,'research/pde_ledger_v3/_measurements/'+prefix+'_data/'+name+'.json']
            with (scratch/(name+'.stdout')).open('xb') as stdout,(scratch/(name+'.stderr')).open('xb') as stderr:result=subprocess.run(command,cwd=root,stdout=stdout,stderr=stderr)
            records.append({'name':name,'command':command,'exit_code':result.returncode});(scratch/'completion_records.json').write_text(json.dumps(records,indent=2)+'\n')
            if result.returncode:
                print(json.dumps({'stopped_after':name,'exit_code':result.returncode}),flush=True);return result.returncode
    print(json.dumps({'completed':records}),flush=True);return 0


if __name__=='__main__':sys.exit(main())
