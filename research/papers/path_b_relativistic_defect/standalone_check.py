#!/usr/bin/env python3
"""Fresh allowlisted extraction, deterministic rebuild and fresh analytic checks."""
from common import *
import argparse,sys,subprocess,tempfile,zipfile,time
def main():
 p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true',required=True);p.add_argument('--report',required=True);p.add_argument('--archive');a=p.parse_args();guarded();root=ROOT;archive=Path(a.archive).resolve() if a.archive else root/'release/paper5-bd6919ee.zip';report=Path(a.report).resolve();release=read(root/'release/RELEASE.json');checks=[];commands=[]
 def ck(id,ok,detail=''):checks.append({'id':id,'ok':bool(ok),'detail':detail})
 ck('archive-hash',sha(archive)==release['sha256']);fresh=Path(tempfile.mkdtemp(prefix='paper5-standalone-',dir='/tmp'));package=fresh/'package';package.mkdir();logs=fresh/'logs';logs.mkdir()
 with zipfile.ZipFile(archive) as z:
  for info in z.infolist():
   path=Path(info.filename)
   if path.is_absolute() or '..' in path.parts or ('/fields/' in info.filename and info.filename.endswith('.json.gz')):raise RuntimeError('Unsafe/forbidden archive path')
  z.extractall(package)
  for info in z.infolist():
   if info.filename.startswith('evidence/') or info.filename in ['SOURCE_MANIFEST.json','SOURCE_SELECTION.json']:(package/info.filename).chmod(0o444)
 payload_manifest=read(package/'PAYLOAD_MANIFEST.json');ck('baseline',payload_manifest['baseline']==BASE)
 for row in payload_manifest['files']:ck('payload:'+row['path'],sha(package/row['path'])==row['sha256'])
 expected={r['path']:r['sha256'] for r in payload_manifest['files']}
 env=os.environ.copy();env.update(PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',SOURCE_DATE_EPOCH=EPOCH,TZ='UTC');env.pop('PYTHONPATH',None)
 tasks=[('rebuild',[sys.executable,str(package/'reproduce.py'),'--input',str(package),'--output',str(logs/'rebuild')]),('fresh-paired',[sys.executable,str(package/'calculations/run_verification.py'),'--input',str(package/'calculations/verification_inputs.json'),'--output',str(logs/'fresh-verification')]),('validate',[sys.executable,str(package/'validate_package.py'),'--input',str(package),'--output',str(package/'validation')])]
 for name,cmd in tasks:
  with (logs/(name+'.stdout')).open('w') as out,(logs/(name+'.stderr')).open('w') as err:proc=subprocess.run(cmd,cwd=package,env=env,stdout=out,stderr=err)
  commands.append({'name':name,'command':cmd,'exit_code':proc.returncode});ck(name,proc.returncode==0)
  if proc.returncode:break
 targets=['manuscript.pdf','numbers.tex','NUMBER_PROVENANCE.json','PARAMETER_LEDGER.json','NOTATION.json','OBSERVATIONAL_INPUTS.json','EQUATIONS.json','CLAIM_EVIDENCE.json','CLAIM_EVIDENCE.md','calculations/verification_inputs.json','figures/FIGURE_MANIFEST.json','build/BUILD_RESULT.json']+[r['path'] for r in payload_manifest['files'] if r['path'].startswith('figures/') and r['path'].endswith('.pdf')]
 for name in targets:ck('byte-identical:'+name,sha(package/name)==expected[name])
 result_path=logs/'fresh-verification/verification_summary.json'
 if result_path.exists():
  fresh_result=read(result_path);ck('fresh-paired-no-disagreement',not fresh_result['unresolved']);ck('fresh-summary-byte-identical',sha(result_path)==sha(package/'calculations/results/verification_summary.json'))
 else:fresh_result={};ck('fresh-paired-result',False)
 diagnostic_path=logs/'fresh-verification/WOLFRAM_DIAGNOSTICS.json';diagnostics=read(diagnostic_path) if diagnostic_path.exists() else {}
 ck('fresh-Wolfram-streams-and-operands',len(diagnostics.get('runs',[]))==6 and all(r['passed'] and not r['missing_objects'] and not any(s['message_lines'] for s in r['streams'].values()) for r in diagnostics.get('runs',[])))
 ck('fresh-Wolfram-message-controls',len(diagnostics.get('controls',[]))==22 and all(r['rejected'] for r in diagnostics.get('controls',[])))
 for row in read(package/'SOURCE_MANIFEST.json')['files']:ck('snapshot-unchanged:'+row['path'],sha(package/'evidence'/row['path'])==row['sha256'])
 result={'baseline':BASE,'archive_sha256':sha(archive),'fresh_directory':str(fresh),'guard_manifest':os.environ['S11C_POOLED_GUARD_MANIFEST'],'commands':commands,'counts':{'checks':len(checks),'passed':sum(r['ok'] for r in checks),'byte_identical_publication_outputs':len(targets),'fresh_paired':fresh_result.get('counts',{})},'no_Git_or_network_requested':True,'no_historical_producer_present_or_executed':True,'scope':'Runs only the allowlisted new publication and analytic scripts in a clean extracted tree. Original working-tree modules are not on PYTHONPATH; all evidence accesses are local. Logs and fresh results remain in the named temporary directory for audit.','checks':checks,'failures':[r for r in checks if not r['ok']],'passed':all(r['ok'] for r in checks)};write(report,result)
 if not result['passed']:raise SystemExit(1)
if __name__=='__main__':main()
