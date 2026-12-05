"""Queue additional static preparations only after their sign evidence is closed."""
import json,subprocess,sys,time
from pathlib import Path

def main():
    root=Path(__file__).resolve().parents[3];t='software/stage1_solver/tools/path_a_stage1_a1_';d='research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/';scratch=root/'_scratch/path_a_stage1_a1/sharp_static_additional_batch';scratch.mkdir(exist_ok=False)
    for name in ['r3_smooth_uv_wolfram','euclidean_integrand_completion']:
        receipt=root/('_scratch/path_a_stage1_a1/runs/'+name+'/completion.json')
        while not receipt.exists():time.sleep(10)
        if json.loads(receipt.read_text())['exit_code']!=0:raise RuntimeError(name+' did not complete; dependent queue not launched.')
    old=json.loads((root/(d+'euclidean_barriers_sympy_corrected.json')).read_text());new=json.loads((root/(d+'euclidean_integrand_completion.json')).read_text());results=[]
    for name,index in [('Pop-M',12),('Pop-Mix2',15)]:
        checks=[]
        for ch in ['FW','FR']:
            key=name+'_zero_mode_'+ch;prior=old[key+'_sign'];sign=prior.get('candidate_sign') if prior.get('uniform_sign_certificate') else new[key+'_assessment']['uniform_integrand_sign'];checks.append(str(sign) in ['1','-1'])
        (scratch/(name+'_sign_evidence.json')).write_text(json.dumps({'nonzero_channel_signs':checks},indent=2)+'\n')
        if not all(checks):
            results.append({'population':name,'launched':False,'reason':'Uniform Euclidean sign not certified.'});continue
        run='sharp_static_additional_pop'+str(index);cmd=[sys.executable,t+'run_resumed.py','--name',run,'--memory-gib','4']
        for script in ['sharp_static','sharp_static_additional_batch','sharp_euclidean','metric_kernel','r2_boundary']:cmd+=['--input',t+script+'.py']
        for file in ['euclidean_barriers_sympy_corrected','euclidean_integrand_completion']:cmd+=['--input',d+file+'.json']
        cmd+=['--',sys.executable,t+'sharp_static.py','--population',name,'--output',d+run+'.json']
        with (scratch/(run+'.stdout')).open('xb') as stdout,(scratch/(run+'.stderr')).open('xb') as stderr:rc=subprocess.call(cmd,cwd=root,stdout=stdout,stderr=stderr)
        results.append({'population':name,'launched':True,'exit_code':rc});(scratch/'results.json').write_text(json.dumps(results,indent=2)+'\n')
        if rc:raise RuntimeError(run+' failed; original history retained.')
    cmd=[sys.executable,t+'run_resumed.py','--name','sharp_static_uv_additional','--memory-gib','4']
    for script in ['sharp_static_uv_additional','metric_kernel','r2_boundary','r2_interval_census_bank']:cmd+=['--input',t+script+'.py']
    cmd+=['--',sys.executable,t+'sharp_static_uv_additional.py'];subprocess.run(cmd,cwd=root,check=True)
    cmd=[sys.executable,t+'run_resumed.py','--name','sharp_static_uv_additional_wolfram','--memory-gib','4','--wolfram','--input',t+'sharp_static_uv_verify.wl','--input',d+'sharp_static_uv_additional.json','--','wolframscript','-file',t+'sharp_static_uv_verify.wl',d+'sharp_static_uv_additional.json',d+'sharp_static_uv_additional_wolfram.json'];subprocess.run(cmd,cwd=root,check=True)
    print(json.dumps({'results':results}),flush=True)

if __name__=='__main__':main()
