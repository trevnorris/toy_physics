#!/usr/bin/env python3
"""Fresh, serial new-script execution under the inherited required resource guard."""
import sys,subprocess,time,argparse
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common import *
from wolfram_diagnostics import inspect_kernel,detection_controls
ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);ap.add_argument('--groups',default='foundations,geometry,optics,quadrature,saved,gravity');args=ap.parse_args();root=Path(args.input).resolve();out=Path(args.output).resolve();guarded();package=Path(__file__).resolve().parents[1]
if out.exists() and any(out.iterdir()):raise RuntimeError('Fresh output directory required; no automatic replay')
out.mkdir(parents=True,exist_ok=True);runs=[];diagnostics={'policy':'No Wolfram messages allowlisted; inspect both streams after each kernel exits, before any next engine or comparator.','helper_sha256':sha(package/'calculations/wolfram_diagnostics.py'),'controls':detection_controls(),'runs':[]}
write(out/'WOLFRAM_DIAGNOSTICS.json',diagnostics)
if not all(row['rejected'] for row in diagnostics['controls']):raise RuntimeError('Kernel diagnostic controls failed')
env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
groups=args.groups.split(',')
for group in groups:
 for lang,ext in [('sympy','.py'),('wolfram','.wl')]:
  script=package/'calculations'/('verify_'+group+'_'+lang+ext);dest=out/('verify_'+group+'_'+lang+'.json')
  if lang=='wolfram' and subprocess.run(['pgrep','-x','WolframKernel'],capture_output=True,text=True).stdout.strip():raise RuntimeError('Live Wolfram kernel: refusing launch')
  cmd=([sys.executable,str(script)] if lang=='sympy' else ['math','-noprompt','-script',str(script)])+['--input',str(root),'--output',str(dest)]
  start=time.time()
  with (out/(script.name+'.stdout')).open('w') as log,(out/(script.name+'.stderr')).open('w') as err:r=subprocess.run(cmd,env=env,stdout=log,stderr=err)
  runs.append({'script':str(script.relative_to(package)),'script_sha256':sha(script),'common_sha256':sha(package/'common.py'),'command':cmd,'exit_code':r.returncode,'start_epoch':start,'end_epoch':time.time(),'result_sha256':sha(dest) if dest.exists() else None,'guard_manifest':os.environ['S11C_POOLED_GUARD_MANIFEST']});write(out/'EXECUTION.json',runs)
  if lang=='wolfram':
   check=inspect_kernel(script.name,(out/(script.name+'.stdout')).read_text(),(out/(script.name+'.stderr')).read_text(),read(dest).get('objects',{}) if dest.exists() else {})
   check.update(script_sha256=sha(script),result_sha256=sha(dest) if dest.exists() else None)
   diagnostics['runs'].append(check);write(out/'WOLFRAM_DIAGNOSTICS.json',diagnostics)
   if not check['passed']:raise RuntimeError('Unexpected Wolfram message or missing intermediate object: '+script.name)
  if r.returncode or not dest.exists():raise RuntimeError('New engine failed: '+script.name)
if len(groups)==6:subprocess.run([sys.executable,str(package/'calculations/compare_engines.py'),'--input',str(out),'--output',str(out/'verification_summary.json')],check=True,env=env)
