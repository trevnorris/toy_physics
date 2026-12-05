"""Correct continuation for uncomputed/invalid catalogs; preserve all completed valid catalogs."""
import concurrent.futures,json,subprocess,sys,threading,time
from pathlib import Path

def main():
 root=Path(__file__).resolve().parents[3];t='software/stage1_solver/tools/path_a_stage1_a1_';d='research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/';scratch=root/'_scratch/path_a_stage1_a1/adjacent_exact_batch';scratch.mkdir(exist_ok=False)
 # Wait locally for the preserved active scientific attempts. No model polling.
 for run in ['roots_adjacent_r2a_pop05','roots_adjacent_r2a_pop07']:
  while not (root/'_scratch/path_a_stage1_a1/runs'/run/'completion.json').exists():time.sleep(10)
 axis=json.loads((root/(d+'euclidean_analytic.json')).read_text());names=[k[len('R1_'):-len('_axis')] for k in axis if k.startswith('R1_') and k.endswith('_axis')];tasks=[];reused=[]
 for reg in ['R2a','R2b2','R2b3']:
  for i,pop in enumerate(names):
   if reg=='R2a' and i in [0,3,4,6]:reused.append({'regulator':reg,'population':pop,'reason':'Completed massless or exactly binary mass catalog; continuation identity audit has no precision-string defect for this mass.'});continue
   census='census_bank_r2a_pop01_adjacent' if reg=='R2a' and i==1 else f'census_remaining_{reg.lower()}_pop{i:02d}_adjacent';name=f'roots_exact_adjacent_{reg.lower()}_pop{i:02d}';inputs=[t+'r2_roots_exact_sheet.py',t+'r2_sheet_kernel.py',t+'metric_kernel.py',t+'r2_boundary.py',d+'r2_outer.json',d+'euclidean_analytic.json',d+census+'.json'];cmd=[sys.executable,t+'run_resumed.py','--name',name,'--memory-gib','4']
   for path in inputs:cmd.extend(['--input',path])
   cmd+=['--','python3',t+'r2_roots_exact_sheet.py','--outer',d+'r2_outer.json','--axis',d+'euclidean_analytic.json','--census',d+census+'.json','--regulator',reg,'--population',pop,'--output',d+name+'.json'];tasks.append({'name':name,'regulator':reg,'population':pop,'census':census,'command':cmd})
 (scratch/'queue.json').write_text(json.dumps({'tasks':tasks,'reused':reused},indent=2)+'\n');records=[];lock=threading.Lock()
 def work(task):
  receipt=root/'_scratch/path_a_stage1_a1/runs'/task['census']/'completion.json'
  while not receipt.exists():time.sleep(10)
  if json.loads(receipt.read_text())['exit_code']:raise RuntimeError('Failed census input: '+task['census'])
  with (scratch/(task['name']+'.stdout')).open('xb') as out,(scratch/(task['name']+'.stderr')).open('xb') as err:result=subprocess.run(task['command'],cwd=root,stdout=out,stderr=err)
  record={k:v for k,v in task.items() if k!='command'};record['exit_code']=result.returncode
  if result.returncode==0:record['coverage']=json.loads((root/(d+task['name']+'.json')).read_text())['coverage']
  with lock:records.append(record);(scratch/'results.json').write_text(json.dumps(records,indent=2)+'\n')
 with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(work,tasks))
 print(json.dumps({'completed':len(records),'failed_or_unmatched':[v for v in records if v['exit_code'] or v.get('coverage',{}).get('unmatched_catalogs')]}),flush=True)

if __name__=='__main__':main()
