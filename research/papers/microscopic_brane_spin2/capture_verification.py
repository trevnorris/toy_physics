#!/usr/bin/env python3
"""Promote validated new results; retain actual resource and source attestations."""
from common import *
import shutil

def main():
 inp,out=cli();guarded();out.mkdir(parents=True,exist_ok=True)
 runs=read(inp/'EXECUTION.json');summary=read(inp/'verification_summary.json');assert not summary['unresolved'];records=[]
 for run in runs:
  script=ROOT/run['script'];result=inp/(script.stem+'.json');assert sha(script)==run['sha256'];assert sha(result)==run['output_sha256'];assert run['exit_code']==0
  assert all(sha(ROOT/name)==digest for name,digest in run['dependencies'].items())
  obj=read(result);assert all(r['ok'] for r in obj['checks']);guard=Path(run['guard_manifest']).parent;limits=read(guard/'effective-limits.json');duration=read(guard/'duration-validation.json');assert limits['memory.max']=='2147483648' and limits['memory.swap.max']=='0'
  samples=[json.loads(s) for s in (guard/'resource-samples.jsonl').read_text().splitlines()];peak=max(int(s.get('memory.peak','0')) for s in samples);tasks=max(int(s.get('pids.current','0')) for s in samples)
  shutil.copyfile(result,out/result.name)
  records.append({'script':run['script'],'dependencies':run['dependencies'],'script_sha256':run['sha256'],'input':'calculations/verification_inputs.json','input_sha256':run['input_sha256'],'result':result.name,'result_sha256':sha(result),'engine':obj['engine'],'version':obj['version'],'exit_code':0,'started_epoch':run['start_epoch'],'ended_epoch':run['end_epoch'],'guard':{'memory_max_bytes':int(limits['memory.max']),'memory_swap_max_bytes':0,'tasks_max':int(limits['pids.max']),'sampled_memory_peak_bytes':peak,'sampled_task_peak':tasks,'duration_validation':duration,'guard_sha256':sha(ROOT/'scripts/s11c_guarded_run.py'),'kernel_policy':'Sequential kernel launches; refuse a new kernel if any Wolfram kernel is already live.'},'scope':obj.get('scope','Finite quadrature of saved-parent reductions; historical trajectories are not replayed.')})
 shutil.copyfile(inp/'verification_summary.json',out/'verification_summary.json')
 write(out/'VERIFICATION_RUNS.json',{'baseline':BASE,'independence':'Each pair independently implements one mathematical construction; no multiplication of proof counts by engine.','runs':records})
 print(json.dumps({'paired':summary['total'],'counts':summary['counts'],'negative_controls':summary['negative_controls']}))
if __name__=='__main__':main()
