#!/usr/bin/env python3
"""One-shot guarded census queue. No automatic retries or completed-case replay."""
import concurrent.futures,json,subprocess,sys,threading
from pathlib import Path


def main():
    root=Path(__file__).resolve().parents[3];t='software/stage1_solver/tools/path_a_stage1_a1_';d='research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/';scratch=root/'_scratch/path_a_stage1_a1/census_clean_batch';scratch.mkdir(exist_ok=False)
    axis=json.loads((root/(d+'euclidean_analytic.json')).read_text());names=[key[len('R1_'):-len('_axis')] for key in axis if key.startswith('R1_') and key.endswith('_axis')];tasks=[]
    for reg in ['R2a','R2b2','R2b3']:
        for i,pop in enumerate(names):
            for sheets in ['physical','adjacent']:
                if reg=='R2b2' and pop=='Pop-S0_m0' and sheets=='physical':continue
                name=f'census_clean_{reg.lower()}_pop{i:02d}_{sheets}'
                command=[sys.executable,t+'run_resumed.py','--name',name,'--input',t+'r2_interval_census_clean.py','--input',t+'r2_boundary.py','--input',t+'metric_kernel.py','--input',d+'r2_outer.json','--','python3',t+'r2_interval_census_clean.py','--outer',d+'r2_outer.json','--output',d+name+'.json','--regulator',reg,'--population',pop,'--sheets',sheets]
                tasks.append({'name':name,'regulator':reg,'population':pop,'sheets':sheets,'command':command})
    (scratch/'queue.json').write_text(json.dumps(tasks,indent=2)+'\n');stop=threading.Event();lock=threading.Lock();records=[]
    def work(task):
        if stop.is_set():return
        with (scratch/(task['name']+'.stdout')).open('xb') as out,(scratch/(task['name']+'.stderr')).open('xb') as err:result=subprocess.run(task['command'],cwd=root,stdout=out,stderr=err)
        record={k:v for k,v in task.items() if k!='command'};record['exit_code']=result.returncode
        if result.returncode:stop.set()
        else:
            raw=json.loads((root/(d+task['name']+'.json')).read_text());record['assessments']={k:v for k,v in raw.items() if k.endswith('_assessment')};record['unresolved_records']={k:v for k,v in raw.items() if isinstance(v,dict) and ('census' in v or (k.endswith('_assessment') and v.get('unique_integer_enclosed') is None))}
            if record['unresolved_records']:stop.set()
        with lock:
            records.append(record);(scratch/'results.json').write_text(json.dumps(records,indent=2)+'\n')
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:list(pool.map(work,tasks))
    print(json.dumps({'completed_guarded_cases':len(records),'queued_cases':len(tasks),'stopped_on_failure_or_unresolved':stop.is_set()}),flush=True)
    return int(stop.is_set())


if __name__=='__main__':sys.exit(main())
