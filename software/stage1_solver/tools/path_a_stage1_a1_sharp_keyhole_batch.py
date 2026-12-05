"""Queue uncomputed circular keyholes, with guarded children and local completion."""
import concurrent.futures,json,subprocess,sys,threading
from pathlib import Path

def main():
    root=Path(__file__).resolve().parents[3];t='software/stage1_solver/tools/path_a_stage1_a1_';d='research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/'
    # Population labels are reused verbatim from completed contour metadata.
    scratch=root/'_scratch/path_a_stage1_a1/sharp_keyhole_batch';scratch.mkdir(exist_ok=False);queue=[]
    for index in [0,1,*range(3,16)]:
        source='sharp_box_centered_pop00' if index==0 else 'sharp_box_recovered_pop01' if index==1 else f'sharp_box_jet_pop{index:02d}'
        metadata=json.loads((root/(d+source+'.json')).read_text());pop=metadata['scope']['population'];name=f'sharp_keyhole_pop{index:02d}'
        command=[sys.executable,t+'run_resumed.py','--name',name,'--memory-gib','4']
        for script in ['sharp_keyhole_batch','sharp_keyhole','sharp_series_jet','sharp_series','metric_kernel','r2_boundary','r2_interval_census_bank']:command+=['--input',t+script+'.py']
        command+=['--',sys.executable,t+'sharp_keyhole.py','--population',pop,'--output',d+name+'.json'];queue.append({'name':name,'command':command})
    (scratch/'queue.json').write_text(json.dumps(queue,indent=2)+'\n');results=[];lock=threading.Lock()
    def work(row):
        with (scratch/(row['name']+'.stdout')).open('xb') as stdout,(scratch/(row['name']+'.stderr')).open('xb') as stderr:rc=subprocess.call(row['command'],cwd=root,stdout=stdout,stderr=stderr)
        record={'name':row['name'],'exit_code':rc}
        with lock:results.append(record);(scratch/'results.json').write_text(json.dumps(results,indent=2)+'\n')
        if rc:print(json.dumps(record),flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(work,queue))
    print(json.dumps({'complete':len(results),'results':results}),flush=True)

if __name__=='__main__':main()
