#!/usr/bin/env python3
"""Fresh serial PT-only verification queue; no PV, P2, or automatic retry."""
import json,subprocess,sys
from pathlib import Path


def main():
    root=Path(__file__).resolve().parents[3];t='software/stage1_solver/tools/path_a_stage1_a1_';d='research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/';scratch=root/'_scratch/path_a_stage1_a1/p1_pt_clean_batch';scratch.mkdir(exist_ok=False);records=[]
    for token,mass in [('0','0'),('0p1','1/10'),('1','1'),('10','10')]:
        name='p1_pt_clean_m'+token;command=[sys.executable,t+'run_resumed.py','--name',name,'--wolfram','--input',t+'p1_pt_clean.wl','--','wolframscript','-file',t+'p1_pt_clean.wl',mass,d+name+'.json']
        with (scratch/(name+'.stdout')).open('xb') as out,(scratch/(name+'.stderr')).open('xb') as err:result=subprocess.run(command,cwd=root,stdout=out,stderr=err)
        records.append({'name':name,'command':command,'exit_code':result.returncode});(scratch/'results.json').write_text(json.dumps(records,indent=2)+'\n')
        if result.returncode:print(json.dumps({'stopped_after':name,'exit_code':result.returncode}),flush=True);return result.returncode
    print(json.dumps({'completed':records}),flush=True);return 0


if __name__=='__main__':sys.exit(main())
