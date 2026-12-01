#!/usr/bin/env python3
"""Capture final engine and comparator commands, outputs and enclosing guard evidence."""
import argparse,hashlib,json
from pathlib import Path

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def guard_records(log):
 return {key:json.loads((log/(key+'.json')).read_text()) for key in ['invocation','outcome','child-outcome','limit-validation','effective-limits','duration-validation']}
def main():
 p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--output',required=True);a=p.parse_args();root=Path(a.input).resolve();work=root/'_scratch/path1-verification-final';guard=root/'_scratch/s11c/path1-verification-final';actual=guard_records(guard)
 if actual['child-outcome']['exitCode']!=0:raise RuntimeError('The enclosing driver did not complete')
 runs=[]
 for record in json.loads((work/'execution.json').read_text()):
  target=root/'calculations/results'/Path(record['command'][-1]).name;result=json.loads(target.read_text())
  if record['exit_code']!=0 or not result['complete']:raise RuntimeError('Incomplete selected engine')
  runs.append({'name':'path1-'+target.stem,'command':record['command'],'source_sha256':result['source_sha256'],'input_sha256':result['input_sha256'],'output':str(target.relative_to(root)),'output_sha256':sha(target),'result_records':len(result['rows']),'engine_exit_code':record['exit_code'],'literal_stdout':(work/(target.name+'.stdout')).read_text(),'literal_stderr':(work/(target.name+'.stderr')).read_text(),'enclosing_guard_scope':'Successful serial driver, including comparator; no historical producer executed.',**actual})
 comparator=json.loads((work/'comparator_execution.json').read_text());comparator.update(name='path1-comparator',output='calculations/results/verification_summary.json',literal_stdout=(work/'comparator.stdout').read_text(),literal_stderr=(work/'comparator.stderr').read_text(),**actual)
 old=json.loads((root/'_scratch/path1_option_b/calculations/results/VERIFICATION_RUNS.json').read_text());history=old['resolved_history']
 history.append({'attempt':'path1 initial SymPy','status':'incomplete; corrected and superseded','cause':'Pre-existing positive-domain kappa symbol excluded the newly solved no-preferred-frame root. Kappa is now real in both engines; carrier speed remains positive.','source_sha256':json.loads((root/'_scratch/path1-verification/execution.json').read_text())[0]['source_sha256'],'retained_local_source':'_scratch/path1-verification/verify_sympy_failed.py','retained_local_output':'_scratch/path1-verification','selected_replacement':'Successful current six-engine serial run; no historical run replay.'})
 previous=old.get('historical_comparator_runs',[])+[dict(old['comparator_run'],scope='Superseded Option B comparator; selected outputs retained in local _scratch/path1_option_b.')]
 Path(a.output).write_text(json.dumps({'scope':'Path 1 physics and clarity revision after Option B. Actual six engine and comparator invocations under one outer memory guard. Awaiting independent Round 3 verification.','runs':runs,'comparator_run':comparator,'historical_comparator_runs':previous,'resolved_history':history},indent=2)+'\n');print(json.dumps({'engines':len(runs),'current_comparators':1,'historical_comparators':len(previous)}))
if __name__=='__main__':main()
