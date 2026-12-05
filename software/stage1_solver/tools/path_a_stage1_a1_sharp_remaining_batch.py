"""Completion-triggered queue for the uncomputed sharp finite-box cases."""
import concurrent.futures,json,subprocess,sys,threading,time
from pathlib import Path


def main():
 root=Path(__file__).resolve().parents[3];t='software/stage1_solver/tools/path_a_stage1_a1_';d='research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/';scratch=root/'_scratch/path_a_stage1_a1/sharp_remaining_batch';scratch.mkdir(exist_ok=False)
 source=root/'_scratch/path_a_stage1_a1/retarded_remaining_batch/results.json'
 while True:
  try:records=json.loads(source.read_text())
  except (FileNotFoundError,json.JSONDecodeError):records=[]
  if len(records)==46:break
  time.sleep(10)
 axis=json.loads((root/(d+'euclidean_analytic.json')).read_text());names=[k[len('R1_'):-len('_axis')] for k in axis if k.startswith('R1_') and k.endswith('_axis')];tasks=[]
 for i,pop in enumerate(names):
  if i in [0,1,2]:continue # Preserve the three active, separately pinned preparations.
  name=f'sharp_box_jet_pop{i:02d}';cmd=[sys.executable,t+'run_resumed.py','--name',name,'--memory-gib','4']
  for p in [t+s+'.py' for s in ['sharp_remaining_batch','sharp_box_census_cases','sharp_series_jet','sharp_series','metric_kernel','r2_boundary','r2_interval_census_bank']]:cmd+=['--input',p]
  cmd+=['--',sys.executable,t+'sharp_box_census_cases.py','--population',pop,'--output',d+name+'.json'];tasks.append({'name':name,'population':pop,'command':cmd})
 (scratch/'queue.json').write_text(json.dumps(tasks,indent=2)+'\n');results=[];lock=threading.Lock()
 def work(task):
  with (scratch/(task['name']+'.stdout')).open('xb') as stdout,(scratch/(task['name']+'.stderr')).open('xb') as stderr:rc=subprocess.call(task['command'],cwd=root,stdout=stdout,stderr=stderr)
  row={'name':task['name'],'population':task['population'],'exit_code':rc}
  with lock:results.append(row);(scratch/'results.json').write_text(json.dumps(results,indent=2)+'\n')
  if rc:print(json.dumps(row),flush=True)
 with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(work,tasks))
 print(json.dumps({'completed':len(results),'failures':[r for r in results if r['exit_code']]}),flush=True)


if __name__=='__main__':main()
