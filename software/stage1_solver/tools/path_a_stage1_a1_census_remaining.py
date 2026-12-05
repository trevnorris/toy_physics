#!/usr/bin/env python3
"""Continue uncompleted census preparations; preserve every previous attempt."""
import argparse,concurrent.futures,json,subprocess,sys,threading
from pathlib import Path


def main():
    p=argparse.ArgumentParser();p.add_argument('--sheets',choices=['physical','adjacent'],required=True);a=p.parse_args();root=Path(__file__).resolve().parents[3];t='software/stage1_solver/tools/path_a_stage1_a1_';d='research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/';scratch=root/('_scratch/path_a_stage1_a1/census_remaining_'+a.sheets);scratch.mkdir(exist_ok=False)
    old=root/'_scratch/path_a_stage1_a1/census_clean_batch';plan=json.loads((old/'queue.json').read_text());done={v['name'] for v in json.loads((old/'results.json').read_text()) if v['exit_code']==0 and not v.get('unresolved_records')};tasks=[];script=t+('r2_interval_census_clean.py' if a.sheets=='physical' else 'r2_interval_census_bank.py')
    for task in plan:
        if task['sheets']!=a.sheets or task['name'] in done:continue
        if task['name']=='census_clean_r2a_pop01_adjacent':continue # Fresh bank run is already active under a separate pin.
        item=task.copy();item['name']=task['name'].replace('census_clean_','census_remaining_');item['command']=[sys.executable,t+'run_resumed.py','--name',item['name'],'--memory-gib','4','--input',script,'--input',t+'r2_boundary.py','--input',t+'metric_kernel.py','--input',d+'r2_outer.json','--','python3',script,'--outer',d+'r2_outer.json','--output',d+item['name']+'.json','--regulator',item['regulator'],'--population',item['population'],'--sheets',a.sheets];tasks.append(item)
    (scratch/'queue.json').write_text(json.dumps(tasks,indent=2)+'\n');records=[];lock=threading.Lock();stop=threading.Event();error_signatures={}
    def work(task):
        if stop.is_set():return
        with (scratch/(task['name']+'.stdout')).open('xb') as out,(scratch/(task['name']+'.stderr')).open('xb') as err:result=subprocess.run(task['command'],cwd=root,stdout=out,stderr=err)
        record={k:v for k,v in task.items() if k!='command'};record['exit_code']=result.returncode
        if result.returncode==0:
            data=json.loads((root/(d+task['name']+'.json')).read_text());record['assessments']={k:v for k,v in data.items() if k.endswith('_assessment')};record['unresolved']={k:v for k,v in data.items() if isinstance(v,dict) and ('census' in v or (k.endswith('_assessment') and v.get('unique_integer_enclosed') is None))}
        with lock:
            records.append(record);(scratch/'results.json').write_text(json.dumps(records,indent=2)+'\n')
            if result.returncode:
                ep=root/('_scratch/s11c/path_a_stage1_a1_'+task['name']+'/stderr');lines=ep.read_text().splitlines() if ep.exists() else [];sig=lines[-1] if lines else str(result.returncode);error_signatures[sig]=error_signatures.get(sig,0)+1
                if error_signatures[sig]>=2:stop.set()
    with concurrent.futures.ThreadPoolExecutor(max_workers=3 if a.sheets=='physical' else 2) as pool:list(pool.map(work,tasks))
    print(json.dumps({'sheets':a.sheets,'queued':len(tasks),'completed':len(records),'stopped_on_repeated_error':stop.is_set()}),flush=True)


if __name__=='__main__':main()
