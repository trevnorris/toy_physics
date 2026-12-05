"""Re-admit only refused pre-child jobs; preserve failed receipts and pin fresh output names."""
import json,subprocess,sys
from pathlib import Path
r=Path(__file__).resolve().parents[3];t='software/stage1_solver/tools/path_a_stage1_a1_';records=[]
for old in ['dispersion_static_r2b2_pop06', 'census_remaining_r2b3_pop12_adjacent', 'census_remaining_r2b3_pop13_adjacent']:
 p=r/'_scratch/path_a_stage1_a1/runs'/old;original=json.loads((p/'prelaunch.json').read_text());guard=r/'_scratch/s11c'/('path_a_stage1_a1_'+old)
 if (guard/'invocation.json').exists():raise RuntimeError('A scientific child may have launched; do not replay '+old)
 new=old+'_admitted';command=original['command'];command=[x.replace('/'+old+'.json','/'+new+'.json') for x in command];cmd=[sys.executable,t+'run_resumed.py','--name',new,'--memory-gib','4']
 for f in original['input_sha256']:
  if f.startswith('software/') or f.startswith('research/'):cmd+=['--input',f]
 cmd+=['--',*command];result=subprocess.run(cmd,cwd=r);records.append({'prior_run':old,'new_run':new,'exit_code':result.returncode});(r/'_scratch/path_a_stage1_a1/admission_recoveries.json').write_text(json.dumps(records,indent=2)+'\n')
 if result.returncode:sys.exit(result.returncode)
