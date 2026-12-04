#!/usr/bin/env python3
"""Capture selected completed new analytic checks and their guard attestations."""
from common import *
from calculations.wolfram_diagnostics import inspect_kernel,detection_controls
import shutil,subprocess,sys
def main():
 cfg,out=cli();guarded();config=read(cfg);out.mkdir(parents=True,exist_ok=True);runs=[];diagnostics=[]
 for directory in config['completed_directories']:
  folder=Path(directory)
  audit=read(folder/'WOLFRAM_DIAGNOSTICS.json')
  if audit['helper_sha256']!=sha(ROOT/'calculations/wolfram_diagnostics.py') or audit['controls']!=detection_controls():raise RuntimeError('Changed message guard')
  for row in audit['runs']:
   raw=read(folder/(Path(row['script']).stem+'.json'));current=inspect_kernel(row['script'],(folder/(row['script']+'.stdout')).read_text(),(folder/(row['script']+'.stderr')).read_text(),raw.get('objects',{}))
   if not current['passed'] or any(row[k]!=v for k,v in current.items()):raise RuntimeError('Failed or changed Wolfram diagnostics')
   diagnostics.append(row)
  for row in read(folder/'EXECUTION.json'):
   script=row['script'];dest=Path(script).stem+'.json';source=folder/dest
   if row['exit_code']!=0 or not source.exists():raise RuntimeError('Incomplete source execution')
   if sha(ROOT/script)!=row['script_sha256'] or sha(source)!=row['result_sha256']:raise RuntimeError('Changed engine/source')
   shutil.copyfile(source,out/dest);gd=Path(row['guard_manifest']).parent;inv=read(gd/'invocation.json');limits=read(gd/'limit-validation.json');duration=read(gd/'duration-validation.json');outcome=read(gd/'outcome.json');samples=[json.loads(line) for line in (gd/'resource-samples.jsonl').read_text().splitlines()]
   actual_input=Path(row['command'][row['command'].index('--input')+1]);runs.append(dict(row,result=dest,input=str(actual_input.relative_to(ROOT)),input_sha256=sha(actual_input),guard={'memory_max_bytes':inv['memoryMax'],'memory_swap_max_bytes':inv['swapMax'],'tasks_max':inv['tasksMax'],'limits_verified':limits['verified'],'duration_validation':duration,'batch_outcome':outcome,'peak_sampled_bytes':max(int(v['memory.current']) for v in samples),'kernel_cgroup_HWM_bytes':max(int(v.get('memory.peak',0)) for v in samples)}))
 write(out/'VERIFICATION_RUNS.json',{'runs':runs,'scope':'Only new Paper 5 checks. Failed development attempts remain in scratch and are disclosed separately; no B1/B2/B3 computation executed.'})
 write(out/'WOLFRAM_DIAGNOSTICS.json',{'policy':'No Wolfram messages allowlisted. The captured stdout/stderr are re-scanned by package validation.','helper_sha256':sha(ROOT/'calculations/wolfram_diagnostics.py'),'controls':detection_controls(),'runs':diagnostics})
 subprocess.run([sys.executable,str(ROOT/'calculations/compare_engines.py'),'--input',str(out),'--output',str(out/'verification_summary.json')],check=True)
if __name__=='__main__':main()
