#!/usr/bin/env python3
"""Sequential children inside one required 2 GiB guard; max one Wolfram kernel."""
import sys,os,subprocess,time,json,argparse,shutil
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common import cli,write,sha,guarded,read

def main():
 p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--output',required=True);p.add_argument('--reuse-success');a=p.parse_args()
 inp,out=Path(a.input).resolve(),Path(a.output).resolve();guarded();root=Path(__file__).resolve().parents[1]
 prior=read(Path(a.reuse_success)/'EXECUTION.json') if a.reuse_success else []
 if out.exists() and any(out.iterdir()):raise RuntimeError('Fresh output required; no automatic retries')
 out.mkdir(parents=True,exist_ok=True);runs=[]
 env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
 for name in ['verify_sympy.py','verify_wolfram.wl','verify_geometry_sympy.py','verify_geometry_wolfram.wl','verify_quadrature_sympy.py','verify_quadrature_wolfram.wl','verify_supplement_sympy.py','verify_supplement_wolfram.wl']:
  script=root/'calculations'/name;target=out/(script.stem+'.json')
  deps={str((root/'calculations'/('pv_density.py' if script.suffix=='.py' else 'pv_density.wl')).relative_to(root)):sha(root/'calculations'/('pv_density.py' if script.suffix=='.py' else 'pv_density.wl'))} if name in ['verify_sympy.py','verify_wolfram.wl','verify_quadrature_sympy.py','verify_quadrature_wolfram.wl'] else {}
  old=next((r for r in prior if r['script']==str(script.relative_to(root)) and r.get('dependencies',{})==deps and r['exit_code']==0 and r['sha256']==sha(script) and r['input_sha256']==sha(inp) and r['output_sha256']),None)
  if old:
   saved=Path(a.reuse_success)/target.name
   if sha(saved)!=old['output_sha256'] or not all(x['ok'] for x in read(saved)['checks']):raise RuntimeError('Invalid selected completed run')
   shutil.copyfile(saved,target);runs.append(dict(old,preserved_from=str(saved)));write(out/'EXECUTION.json',runs);continue
  if script.suffix=='.wl':
   live=subprocess.run(['pgrep','-x','WolframKernel'],capture_output=True,text=True)
   if len(live.stdout.splitlines())>=1:raise RuntimeError('A Wolfram kernel is live; refusing concurrent kernel launch')
  cmd=([sys.executable,str(script)] if script.suffix=='.py' else ['math','-noprompt','-script',str(script)])+['--input',str(inp),'--output',str(target)]
  started=time.time()
  with (out/(name+'.stdout')).open('w') as log,(out/(name+'.stderr')).open('w') as err:process=subprocess.run(cmd,stdout=log,stderr=err,env=env)
  row={'command':cmd,'script':str(script.relative_to(root)),'dependencies':deps,'sha256':sha(script),'input_sha256':sha(inp),'start_epoch':started,'end_epoch':time.time(),'exit_code':process.returncode,'output_sha256':sha(target) if target.exists() else None,'guard_manifest':os.environ['S11C_POOLED_GUARD_MANIFEST'],'stdout':(out/(name+'.stdout')).read_text(),'stderr':(out/(name+'.stderr')).read_text()};runs.append(row);write(out/'EXECUTION.json',runs)
  if process.returncode:raise RuntimeError(name+' failed; see durable output')
  if not target.exists() or not all(x['ok'] for x in read(target)['checks']):raise RuntimeError('Missing or failed engine result: '+name)
 subprocess.run([sys.executable,str(root/'calculations/compare_engines.py'),'--input',str(out),'--output',str(out/'verification_summary.json')],check=True,env=env)
 print('All new Paper 4 scripts completed; no historical runs executed.')
if __name__=='__main__':main()
