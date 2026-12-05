#!/usr/bin/env python3
"""Locate adjacent-sheet poles from already completed count records."""
import concurrent.futures,json,subprocess,sys,threading
from pathlib import Path


def main():
    root=Path(__file__).resolve().parents[3];t='software/stage1_solver/tools/path_a_stage1_a1_';d='research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/';scratch=root/'_scratch/path_a_stage1_a1/physical_roots_batch';scratch.mkdir(exist_ok=False)
    axis=json.loads((root/(d+'euclidean_analytic.json')).read_text());names=[k[len('R1_'):-len('_axis')] for k in axis if k.startswith('R1_') and k.endswith('_axis')];tasks=[]
    for reg in ['R2a','R2b2','R2b3']:
        for i,pop in enumerate(names):
            if reg=='R2a' and i==0:continue # Already located in roots_r2a_pop00.json.
            if reg=='R2a' and i==1:census='census_bank_r2a_pop01_adjacent'
            else:census=f'census_remaining_{reg.lower()}_pop{i:02d}_adjacent'
            name=f'roots_adjacent_{reg.lower()}_pop{i:02d}';inputs=[t+'r2_roots_deflation.py',t+'metric_kernel.py',t+'r2_boundary.py',d+'r2_outer.json',d+'euclidean_analytic.json',d+census+'.json'];cmd=[sys.executable,t+'run_resumed.py','--name',name,'--memory-gib','4']
            for path in inputs:cmd.extend(['--input',path])
            cmd+=['--','python3',t+'r2_roots_deflation.py','--outer',d+'r2_outer.json','--axis',d+'euclidean_analytic.json','--census',d+census+'.json','--regulator',reg,'--population',pop,'--output',d+name+'.json'];tasks.append({'name':name,'regulator':reg,'population':pop,'command':cmd})
    (scratch/'queue.json').write_text(json.dumps(tasks,indent=2)+'\n');records=[];lock=threading.Lock()
    def work(task):
        import time
        cmd=task['command'];census=cmd[cmd.index('--census')+1];run=Path(census).stem
        receipt=root/'_scratch/path_a_stage1_a1/runs'/run/'completion.json'
        while not receipt.exists():time.sleep(10)
        if json.loads(receipt.read_text())['exit_code']!=0:raise RuntimeError('Census failed: '+run)
        with (scratch/(task['name']+'.stdout')).open('xb') as out,(scratch/(task['name']+'.stderr')).open('xb') as err:result=subprocess.run(task['command'],cwd=root,stdout=out,stderr=err)
        record={k:v for k,v in task.items() if k!='command'};record['exit_code']=result.returncode
        if result.returncode==0:record['coverage']=json.loads((root/(d+task['name']+'.json')).read_text())['coverage']
        with lock:records.append(record);(scratch/'results.json').write_text(json.dumps(records,indent=2)+'\n')
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(work,tasks))
    print(json.dumps({'completed_cases':len(records),'unmatched_or_failed':[v for v in records if v['exit_code'] or v.get('coverage',{}).get('unmatched_catalogs')]}),flush=True)


if __name__=='__main__':main()
