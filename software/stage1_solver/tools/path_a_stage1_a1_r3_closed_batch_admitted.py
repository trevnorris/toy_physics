"""Continue remaining spectral-input audits without polling the model."""
import json,subprocess,sys,time
from pathlib import Path

def main():
    root=Path(__file__).resolve().parents[3];t='software/stage1_solver/tools/path_a_stage1_a1_';d='research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/';scratch=root/'_scratch/path_a_stage1_a1/r3_closed_batch_admitted';scratch.mkdir(exist_ok=False);results=[]
    def launch(name,scripts,inputs,args):
        cmd=[sys.executable,t+'run_resumed.py','--name',name,'--memory-gib','4']
        for x in [*[t+s+'.py' for s in scripts],*inputs]:cmd+=['--input',x]
        cmd+=['--',sys.executable,t+scripts[0]+'.py',*args]
        (scratch/(name+'.command.json')).write_text(json.dumps(cmd,indent=2)+'\n')
        with (scratch/(name+'.stdout')).open('xb') as out,(scratch/(name+'.stderr')).open('xb') as err:rc=subprocess.call(cmd,cwd=root,stdout=out,stderr=err)
        results.append({'name':name,'exit_code':rc});(scratch/'results.json').write_text(json.dumps(results,indent=2)+'\n')
        if rc:raise RuntimeError(name+' failed; history retained.')
    receipt=root/'_scratch/path_a_stage1_a1/runs/r3_pole_refined8192_eps0p1_s0_fr_n5/completion.json'
    while not receipt.exists():time.sleep(10)
    if json.loads(receipt.read_text())['exit_code']!=0:raise RuntimeError('Refined pole job failed; its evidence is retained.')
    name='r3_local_verify8192_eps0p1_s0_fr_n5';source=d+'r3_pole_refined8192_eps0p1_s0_fr_n5.json'
    command=[sys.executable,t+'run_resumed.py','--name',name,'--memory-gib','4','--wolfram','--input',t+'r3_local_verify.wl','--input',source,'--','wolframscript','-file',t+'r3_local_verify.wl',source,d+name+'.json']
    (scratch/(name+'.command.json')).write_text(json.dumps(command,indent=2)+'\n')
    with (scratch/(name+'.stdout')).open('xb') as stdout,(scratch/(name+'.stderr')).open('xb') as stderr:rc=subprocess.call(command,cwd=root,stdout=stdout,stderr=stderr)
    results.append({'name':name,'exit_code':rc});(scratch/'results.json').write_text(json.dumps(results,indent=2)+'\n')
    if rc:print(json.dumps(results[-1]),flush=True)
    for tag in ['0p01','0p001']:
        source=d+'r3_brackets_interval_eps'+tag+'.json';audit=d+'r3_closed_input_audit8192_eps'+tag+'.json';padded=d+'r3_interval_serialized8192_eps'+tag+'.json'
        if tag=='0p001':
            receipt=root/('_scratch/path_a_stage1_a1/runs/r3_brackets_interval_eps'+tag+'/completion.json')
            while not receipt.exists():time.sleep(10)
            if json.loads(receipt.read_text())['exit_code']!=0:raise RuntimeError('Source spectrum job failed; not replayed.')
            launch('r3_closed_input_audit8192_eps'+tag,['r3_closed_input_audit'],[source],['--source',source,'--mesh','8192','--output',audit,'--padded',padded])
        launch('r3_sharp_transfer_eps'+tag+'_admitted',['r3_sharp_transfer','metric_kernel','r2_interval_census_bank'],[padded,audit,d+'sharp_all_domains.json'],['--brackets',padded,'--audit',audit,'--mesh','8192','--old',d+'sharp_all_domains.json','--output',d+'r3_sharp_transfer_eps'+tag+'.json'])
    print(json.dumps({'results':results}),flush=True)

if __name__=='__main__':main()
