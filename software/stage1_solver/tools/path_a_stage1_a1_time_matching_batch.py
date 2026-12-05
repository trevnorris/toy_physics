"""Completion-triggered bookkeeping queue; waiting never invokes the model."""
import concurrent.futures,json,subprocess,sys,threading,time
from pathlib import Path


def main():
 root=Path(__file__).resolve().parents[3];t='software/stage1_solver/tools/path_a_stage1_a1_';d='research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/';scratch=root/'_scratch/path_a_stage1_a1/time_matching_batch';scratch.mkdir(exist_ok=False)
 # A local completion hook. No timeout, scientific work, or model invocation.
 source=root/'_scratch/path_a_stage1_a1/retarded_remaining_batch/results.json'
 while True:
  try:records=json.loads(source.read_text())
  except (FileNotFoundError,json.JSONDecodeError):records=[]
  if len(records)==46:break
  time.sleep(10)
 failures=[r for r in records if r['exit_code']]
 if failures:
  (scratch/'dependency_failures.json').write_text(json.dumps(failures,indent=2)+'\n');print(json.dumps({'dependency_failures':failures}),flush=True);return 2
 axis=json.loads((root/(d+'euclidean_analytic.json')).read_text());names=[k[len('R1_'):-len('_axis')] for k in axis if k.startswith('R1_') and k.endswith('_axis')];tasks=[]
 for reg in ['R2a','R2b2','R2b3']:
  for i,pop in enumerate(names):
   if reg=='R2a' and i==0:continue # The independent long-time cut calculation is already active.
   name=f'time_matching_{reg.lower()}_pop{i:02d}';old=d+f'retarded_complete_{reg.lower()}_pop{i:02d}.json';cmd=[sys.executable,t+'run_resumed.py','--name',name,'--memory-gib','4'];inputs=[old,d+'r2_outer.json',d+'exterior_extended.json']+[t+s+'.py' for s in ['time_matching','time_matching_batch','r2_time_evaluator','r2_fast_response','r2_response','metric_kernel','r2_boundary']]
   for path in inputs:cmd+=['--input',path]
   cmd+=['--',sys.executable,t+'time_matching.py','--time',old,'--outer',d+'r2_outer.json','--extended',d+'exterior_extended.json','--output',d+name+'.json'];tasks.append({'name':name,'population':pop,'command':cmd})
 (scratch/'queue.json').write_text(json.dumps(tasks,indent=2)+'\n');results=[];lock=threading.Lock()
 def work(task):
  with (scratch/(task['name']+'.stdout')).open('xb') as stdout,(scratch/(task['name']+'.stderr')).open('xb') as stderr:rc=subprocess.call(task['command'],cwd=root,stdout=stdout,stderr=stderr)
  row={'name':task['name'],'population':task['population'],'exit_code':rc}
  with lock:results.append(row);(scratch/'results.json').write_text(json.dumps(results,indent=2)+'\n')
  if rc:print(json.dumps(row),flush=True)
 with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(work,tasks))
 print(json.dumps({'completed':len(results),'failures':[r for r in results if r['exit_code']]}),flush=True)
 return 0


if __name__=='__main__':raise SystemExit(main())
