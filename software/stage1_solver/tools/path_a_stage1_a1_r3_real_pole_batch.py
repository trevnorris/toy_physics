"""Serial guarded local Euclidean pole enclosures for the three bilayers."""
import json,subprocess,sys,time
from pathlib import Path

def main():
    root=Path(__file__).resolve().parents[3];t='software/stage1_solver/tools/path_a_stage1_a1_';d='research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/';scratch=root/'_scratch/path_a_stage1_a1/r3_real_pole_batch';scratch.mkdir(exist_ok=False);results=[]
    for tag in ['0p1','0p01','0p001']:
        if tag=='0p001':
            receipt=root/'_scratch/path_a_stage1_a1/runs/r3_closed_input_audit8192_eps0p001/completion.json'
            while not receipt.exists():time.sleep(10)
            if json.loads(receipt.read_text())['exit_code']!=0:raise RuntimeError('Input spectrum audit failed; no dependent pole run launched.')
        name='r3_real_poles8192_eps'+tag;cmd=[sys.executable,t+'run_resumed.py','--name',name,'--memory-gib','4']
        for script in ['r3_real_pole_batch','r3_real_poles','r3_smooth_enclosed_logtail','metric_kernel','r2_boundary','r2_interval_census_bank']:cmd+=['--input',t+script+'.py']
        for source in ['r3_interval_serialized8192_eps'+tag,'r3_closed_input_audit8192_eps'+tag,'r3_smooth_grid_eps'+tag,'r3_uv_log_sympy','r3_uv_log_wolfram','euclidean_uv_assessment']:cmd+=['--input',d+source+'.json']
        cmd+=['--',sys.executable,t+'r3_real_poles.py','--brackets',d+'r3_interval_serialized8192_eps'+tag+'.json','--audit',d+'r3_closed_input_audit8192_eps'+tag+'.json','--grid',d+'r3_smooth_grid_eps'+tag+'.json','--mesh','8192','--output',d+name+'.json']
        (scratch/(name+'.command.json')).write_text(json.dumps(cmd,indent=2)+'\n')
        with (scratch/(name+'.stdout')).open('xb') as stdout,(scratch/(name+'.stderr')).open('xb') as stderr:rc=subprocess.call(cmd,cwd=root,stdout=stdout,stderr=stderr)
        results.append({'name':name,'exit_code':rc});(scratch/'results.json').write_text(json.dumps(results,indent=2)+'\n')
        if rc:print(json.dumps(results[-1]),flush=True);break
    print(json.dumps({'results':results}),flush=True)

if __name__=='__main__':main()
