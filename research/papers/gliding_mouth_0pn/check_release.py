"""Verify a fresh archive extraction and build without Git or original source paths.
Launch plans are inspected, not executed. Does not run numerical workloads.
"""
from pathlib import Path
import hashlib,json,subprocess,sys,tempfile,zipfile
P=Path(__file__).resolve().parent

def main():
 scratch=P/'_scratch';scratch.mkdir(exist_ok=True)
 dest=Path(tempfile.mkdtemp(prefix='release-check-',dir=scratch))
 with zipfile.ZipFile(P/'release/gliding_mouth_0pn.zip') as z:
  for name in z.namelist():
   if name.startswith('/') or '..' in Path(name).parts:raise RuntimeError('Unsafe archive member')
  z.extractall(dest)
 root=dest/'gliding_mouth_0pn';manifest=json.loads((root/'RELEASE_MANIFEST.json').read_text())
 for r in manifest['files']:
  if hashlib.sha256((root/r['path']).read_bytes()).hexdigest()!=r['sha256']:raise RuntimeError('Extracted hash mismatch')
 commands=[['bash','build.sh'],[sys.executable,'validate_package.py']]
 plans=[[sys.executable,'reproduce.py','single-mouth-probe','--plan']]
 targets=['single-mouth-summary','static-collapse','static-box-bias','figures','algebra-sympy','algebra-wolfram','m1','m2','reserved','ode','ode-summary','wave-summary','rigid-gliding','gliding-controls','virial','rim','energy-sympy','energy-wolfram','gliding-summary','rim-summary']
 for case in ['primary-0','primary-0.3','primary-0.5','primary-0.7','primary-1','box-0','box-0.7','grid-0','grid-0.7','dt-0.7','dt-0.3','dt-0.5','dt-1']:
  plans.append([sys.executable,'reproduce.py','single-mouth-probe','--case',case,'--plan'])
 for t in targets:plans.append([sys.executable,'reproduce.py',t,'--plan'])
 for p in sorted((root/'evidence/software/stage1_solver/tools/zero_pn_effective_wave_configs').glob('*.json')):
  plans.append([sys.executable,'reproduce.py','wave','--case',p.stem,'--plan'])
 rigid=json.loads((root/'evidence/research/pde_ledger_v3/_measurements/mouth_radius_pivot.json').read_text())
 for r in rigid['cases']:plans.append([sys.executable,'reproduce.py','rigid-throat','--case',r['name'],'--plan'])
 with (dest/'build-validation.log').open('w') as log:
  for cmd in commands:subprocess.run(cmd,cwd=root,stdout=log,stderr=subprocess.STDOUT,check=True)
 for cmd in plans:
  result=json.loads(subprocess.check_output(cmd,cwd=root,text=True))
  if result['runs'] is not False or result['swap']!=0 or result['deadlines'] is not None:raise RuntimeError('Unsafe plan')
  # No project file in the plan may refer to the original checkout.
  original=str(P)
  def check(value):
   if isinstance(value,str) and value.startswith(original) and not value.startswith(str(root)):
    raise RuntimeError('External project dependency: '+value)
   if isinstance(value,dict):
    for v in value.values():check(v)
   if isinstance(value,list):
    for v in value:check(v)
  check(result)
 result={'archive_sha256':hashlib.sha256((P/'release/gliding_mouth_0pn.zip').read_bytes()).hexdigest(),
 'extracted_files_verified':len(manifest['files']),'fresh_extraction_build':True,'git_used':False,
 'source_checkout_used':False,'launch_plans_verified':len(plans),'numerical_workloads_executed':0,
 'validation':json.loads((root/'VALIDATION.json').read_text()),'log_directory':str(dest.relative_to(P))}
 (P/'release/EXTRACTION_CHECK.json').write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps({k:v for k,v in result.items() if k!='validation'}))
if __name__=='__main__':main()
