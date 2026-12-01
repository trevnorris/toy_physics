#!/usr/bin/env python3
"""Run the author CAS engines serially inside an already guarded parent job."""
import argparse,subprocess,json,hashlib,sys,os
from pathlib import Path
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('--reuse-sympy',action='store_true');p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();root=a.input.resolve().parent.parent;out=a.output.resolve();out.mkdir(parents=True,exist_ok=True);scratch=root/'_scratch/cas-pass2';scratch.mkdir(parents=True,exist_ok=True)
 # A single Wolfram child in this serial runner; never take a third seat.
 found=subprocess.run(['pgrep','-x','WolframKernel'],capture_output=True,text=True)
 live=found.stdout.splitlines()
 if len(live)>=2:raise RuntimeError('Two Wolfram kernels already live; no third kernel launched')
 cmds=[[sys.executable,str(root/'calculations/verify_sympy.py'),'--input',str(a.input.resolve()),'--output',str(out/'sympy_results.json')],['math','-noprompt','-script',str(root/'calculations/verify_wolfram.wl'),'--input',str(a.input.resolve()),'--output',str(out/'wolfram_results.json')]]
 runs=[]
 for engine,cmd in zip(['sympy','wolfram'],cmds):
  if engine=='sympy' and a.reuse_sympy:
   old=json.loads((out/'sympy_results.json').read_text())
   if old['source_sha256']!=sha(root/'calculations/verify_sympy.py') or old['config']!=json.loads(a.input.read_text()):raise RuntimeError('Cannot reuse changed SymPy source/config')
   rows=old.get('rows',[])
   if old.get('engine')!='SymPy' or len(rows)!=116 or len({r.get('name') for r in rows})!=116:raise RuntimeError('Cannot reuse incomplete or unexpected SymPy coverage; expected 116 unique checks')
   if not old.get('all_algebraic_identities_hold') or not all(r.get('identity_holds') and r.get('residual')=='0' for r in rows):raise RuntimeError('Cannot reuse a SymPy result with unresolved algebraic residuals')
   runs.append({'engine':'sympy','reuse':'Completed unchanged source/config result','result_sha256':sha(out/'sympy_results.json')})
   continue
  log=scratch/(engine+'.log')
  with log.open('w') as f:r=subprocess.run(cmd,cwd=root,stdout=f,stderr=subprocess.STDOUT)
  runs.append({'engine':engine,'command':cmd,'exit_code':r.returncode,'log':str(log.relative_to(root)),'log_sha256':sha(log)})
  if r.returncode:raise RuntimeError('CAS process failed; inspect '+str(log))
 datasets=[json.loads((out/(n+'_results.json')).read_text()) for n in ['sympy','wolfram']]
 maps=[{r['name']:r for r in d['rows']} for d in datasets];names=sorted(set(maps[0])|set(maps[1]));checks=[]
 for name in names:
  pair=[m.get(name) for m in maps];checks.append({'name':name,'present_in_both':all(pair),'sympy_residual':pair[0]['residual'] if pair[0] else None,'wolfram_residual':pair[1]['residual'] if pair[1] else None,'both_symbolic_identities_hold':all(r and r['identity_holds'] for r in pair)})
 result={'authorship':'Two author-written engine implementations; not independent scientific review','runs':runs,'input_sha256':sha(a.input),'sources':{str(p.relative_to(root)):sha(p) for p in [root/'calculations/verify_sympy.py',root/'calculations/verify_wolfram.wl',Path(__file__)]},'checks':checks,'unresolved':[r['name'] for r in checks if not r['both_symbolic_identities_hold']],'statement':'Zero residual verifies only the supplied mathematical laws under the coverage contract; it does not establish those laws physically.'}
 (out/'verification_summary.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'identities':len(checks),'unresolved':result['unresolved']}),flush=True)
if __name__=='__main__':main()
