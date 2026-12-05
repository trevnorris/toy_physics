"""Reconcile remaining finite circular catalogs after existing contours finish."""
import concurrent.futures,json,subprocess,sys,threading,time
from pathlib import Path

def main():
    root=Path(__file__).resolve().parents[3];t='software/stage1_solver/tools/path_a_stage1_a1_';d='research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/';scratch=root/'_scratch/path_a_stage1_a1/sharp_circle_batch';scratch.mkdir(exist_ok=False)
    results_path=root/'_scratch/path_a_stage1_a1/sharp_keyhole_batch/results.json'
    while True:
        try:completed=json.loads(results_path.read_text())
        except (FileNotFoundError,json.JSONDecodeError):completed=[]
        if len(completed)==15:break
        time.sleep(10)
    if any(r['exit_code']!=0 for r in completed):raise RuntimeError('A required keyhole job failed; no dependent batch launched.')
    names=[1,*range(3,16),0];results=[];lock=threading.Lock()
    def work(index):
        source=f'sharp_root_catalog_all_pop{index:02d}';receipt=root/('_scratch/path_a_stage1_a1/runs/'+source+'/completion.json')
        while not receipt.exists():time.sleep(10)
        if json.loads(receipt.read_text())['exit_code']!=0:
            row={'population_index':index,'launched':False,'reason':'Source catalog failed.'}
        else:
            name=f'sharp_circle_catalog_pop{index:02d}';keyhole=f'sharp_keyhole_pop{index:02d}';cmd=[sys.executable,t+'run_resumed.py','--name',name,'--memory-gib','4']
            for file in ['sharp_circle_batch','sharp_circle_catalog','sharp_series','sharp_series_jet','metric_kernel','r2_interval_census_bank']:cmd+=['--input',t+file+'.py']
            for file in [source,keyhole,'euclidean_analytic']:cmd+=['--input',d+file+'.json']
            cmd+=['--',sys.executable,t+'sharp_circle_catalog.py','--keyhole',d+keyhole+'.json','--roots',d+source+'.json','--axis',d+'euclidean_analytic.json','--output',d+name+'.json']
            (scratch/(name+'.command.json')).write_text(json.dumps(cmd,indent=2)+'\n')
            with (scratch/(name+'.stdout')).open('xb') as stdout,(scratch/(name+'.stderr')).open('xb') as stderr:rc=subprocess.call(cmd,cwd=root,stdout=stdout,stderr=stderr)
            row={'population_index':index,'launched':True,'exit_code':rc}
        with lock:results.append(row);(scratch/'results.json').write_text(json.dumps(results,indent=2)+'\n')
        if row.get('exit_code',1):print(json.dumps(row),flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(work,names))
    print(json.dumps({'results':results}),flush=True)

if __name__=='__main__':main()
