#!/usr/bin/env python3
"""Fresh Paper 3 verification only; run this serial driver through the guard."""
import argparse,hashlib,json,subprocess,sys,os
from pathlib import Path

def main():
 p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--output',required=True);a=p.parse_args();config=Path(a.input).resolve();root=config.parent.parent;out=Path(a.output).resolve()
 if out.exists() and any(out.iterdir()):raise RuntimeError('Fresh verification output must be empty; no automatic replay/retry')
 out.mkdir(parents=True,exist_ok=True);runs=[]
 specs=[('verify_sympy.py','sympy_corrected.json',config),('verify_wolfram.wl','wolfram_final.json',config),('verify_supplement_sympy.py','supplement_sympy_final.json',root/'calculations/dimension_spec.json'),('verify_supplement_wolfram.wl','supplement_wolfram_complete.json',root/'calculations/dimension_spec.json'),('verify_display_sympy.py','display_sympy_final.json',config),('verify_display_wolfram.wl','display_wolfram_final.json',config)]
 for script,target,inp in specs:
  if script.endswith('.wl'):
   live=subprocess.run(['pgrep','-x','WolframKernel'],capture_output=True,text=True)
   if len(live.stdout.splitlines())>=2:raise RuntimeError('Two Wolfram kernels already live; refusing a third')
   cmd=['math','-noprompt','-script']
  else:cmd=[sys.executable]
  cmd +=[str(root/'calculations'/script),'--input',str(inp),'--output',str(out/target)]
  with (out/(target+'.stdout')).open('w') as log, (out/(target+'.stderr')).open('w') as err:run=subprocess.run(cmd,cwd=root,stdout=log,stderr=err)
  record={'command':cmd,'exit_code':run.returncode,'source_sha256':hashlib.sha256((root/'calculations'/script).read_bytes()).hexdigest(),'input_sha256':hashlib.sha256(inp.read_bytes()).hexdigest()};runs.append(record);(out/'execution.json').write_text(json.dumps(runs,indent=2)+'\n')
  if run.returncode:raise RuntimeError('Engine failure; retained output: '+str(out/target))
  if json.loads((out/target).read_text()).get('complete') is not True:raise RuntimeError('Incomplete engine result')
 comparator=root/'calculations/compare_engines.py';cmd=[sys.executable,str(comparator),'--input',str(out),'--output',str(out/'verification_summary.json')]
 with (out/'comparator.stdout').open('w') as log,(out/'comparator.stderr').open('w') as err:comp=subprocess.run(cmd,cwd=root,stdout=log,stderr=err)
 record={'command':cmd,'exit_code':comp.returncode,'source_sha256':hashlib.sha256(comparator.read_bytes()).hexdigest(),'input_sha256':{target:hashlib.sha256((out/target).read_bytes()).hexdigest() for _,target,_ in specs},'output_sha256':hashlib.sha256((out/'verification_summary.json').read_bytes()).hexdigest() if (out/'verification_summary.json').exists() else None,'guard_scope':'Runs inside the same outer s11c-guarded serial driver as all six engines.'}
 (out/'comparator_execution.json').write_text(json.dumps(record,indent=2)+'\n')
 if comp.returncode:raise RuntimeError('Comparator failure; output and execution evidence retained')
 print(json.dumps({'completed_engines':len(specs),'serial_wolfram':True}))
if __name__=='__main__':main()
