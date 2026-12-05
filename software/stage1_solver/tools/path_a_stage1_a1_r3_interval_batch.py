"""Queue new continuum enclosures after the time-matching workers finish."""
import concurrent.futures,json,subprocess,sys,threading,time
from pathlib import Path


def main():
 root=Path(__file__).resolve().parents[3];t='software/stage1_solver/tools/path_a_stage1_a1_';d='research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/';scratch=root/'_scratch/path_a_stage1_a1/r3_interval_batch';scratch.mkdir(exist_ok=False)
 source=root/'_scratch/path_a_stage1_a1/time_matching_batch/results.json'
 while True:
  try:records=json.loads(source.read_text())
  except (FileNotFoundError,json.JSONDecodeError):records=[]
  if len(records)==47:break
  time.sleep(10)
 tasks=[]
 for eps,slug in [('0.1','0p1'),('0.01','0p01'),('0.001','0p001')]:
  name='r3_brackets_interval_eps'+slug;cmd=[sys.executable,t+'run_resumed.py','--name',name,'--memory-gib','4','--input',t+'r3_brackets_interval.py','--input',t+'r3_interval_batch.py','--',sys.executable,t+'r3_brackets_interval.py','--epsilon',eps,'--output',d+name+'.json'];tasks.append({'name':name,'command':cmd})
 (scratch/'queue.json').write_text(json.dumps(tasks,indent=2)+'\n');results=[];lock=threading.Lock()
 def work(task):
  with (scratch/(task['name']+'.stdout')).open('xb') as stdout,(scratch/(task['name']+'.stderr')).open('xb') as stderr:rc=subprocess.call(task['command'],cwd=root,stdout=stdout,stderr=stderr)
  row={'name':task['name'],'exit_code':rc}
  with lock:results.append(row);(scratch/'results.json').write_text(json.dumps(results,indent=2)+'\n')
  if rc:print(json.dumps(row),flush=True)
 with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(work,tasks))
 print(json.dumps({'completed':len(results),'failures':[v for v in results if v['exit_code']]}),flush=True)


if __name__=='__main__':main()
