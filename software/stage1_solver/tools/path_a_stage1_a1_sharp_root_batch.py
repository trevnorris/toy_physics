"""Guarded isolation queue for uncomputed sharp finite-rectangle catalogs."""
import concurrent.futures,json,subprocess,sys,threading,time
from pathlib import Path

def main():
    root=Path(__file__).resolve().parents[3];t='software/stage1_solver/tools/path_a_stage1_a1_';d='research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/'
    scratch=root/'_scratch/path_a_stage1_a1/sharp_root_batch';scratch.mkdir(exist_ok=False)
    names=[1,*range(3,16),0];queue=[]
    for index in names:
        source='sharp_box_centered_pop00' if index==0 else 'sharp_box_recovered_pop01' if index==1 else f'sharp_box_jet_pop{index:02d}'
        name=f'sharp_root_catalog_all_pop{index:02d}';command=[sys.executable,t+'run_resumed.py','--name',name,'--memory-gib','4']
        inputs=[t+s+'.py' for s in ['sharp_root_batch','sharp_root_catalog_all','sharp_series_jet','sharp_series','metric_kernel','r2_boundary','r2_interval_census_bank']]+[d+source+'.json']
        if index==0:inputs.append(d+'sharp_analytic.json')
        for path in inputs:command+=['--input',path]
        command+=['--',sys.executable,t+'sharp_root_catalog_all.py','--census',d+source+'.json','--output',d+name+'.json']
        if index==0:command+=['--known',d+'sharp_analytic.json']
        queue.append({'name':name,'source_run':source,'command':command})
    (scratch/'queue.json').write_text(json.dumps(queue,indent=2)+'\n');results=[];lock=threading.Lock()
    def work(row):
        receipt=root/'_scratch/path_a_stage1_a1/runs'/row['source_run']/'completion.json'
        while not receipt.exists():time.sleep(10)
        if json.loads(receipt.read_text())['exit_code']!=0:result={'name':row['name'],'launched':False,'reason':'Source contour run did not complete successfully.'}
        else:
            with (scratch/(row['name']+'.stdout')).open('xb') as stdout,(scratch/(row['name']+'.stderr')).open('xb') as stderr:rc=subprocess.call(row['command'],cwd=root,stdout=stdout,stderr=stderr)
            result={'name':row['name'],'launched':True,'exit_code':rc}
        with lock:results.append(result);(scratch/'results.json').write_text(json.dumps(results,indent=2)+'\n')
        if result.get('exit_code',1):print(json.dumps(result),flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(work,queue))
    print(json.dumps({'completed':len(results),'results':results}),flush=True)

if __name__=='__main__':main()
