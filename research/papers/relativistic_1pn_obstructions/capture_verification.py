#!/usr/bin/env python3
"""Capture final engine and comparator commands, outputs and enclosing guard evidence."""
import argparse,hashlib,json
from pathlib import Path

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def guard_records(log):
 return {key:json.loads((log/(key+'.json')).read_text()) for key in ['invocation','outcome','child-outcome','limit-validation','effective-limits','duration-validation']}
def main():
 p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--output',required=True);a=p.parse_args();root=Path(a.input).resolve();work=root/'_scratch/round2-polish-verification';guard=root/'_scratch/s11c/round2-polish-verification';actual=guard_records(guard)
 if actual['child-outcome']['exitCode']!=0:raise RuntimeError('The enclosing driver did not complete')
 runs=[]
 for record in json.loads((work/'execution.json').read_text()):
  target=root/'calculations/results'/Path(record['command'][-1]).name;result=json.loads(target.read_text())
  if record['exit_code']!=0 or not result['complete']:raise RuntimeError('Incomplete selected engine')
  runs.append({'name':'round2-polish-'+target.stem,'command':record['command'],'source_sha256':result['source_sha256'],'input_sha256':result['input_sha256'],'output':str(target.relative_to(root)),'output_sha256':sha(target),'result_records':len(result['rows']),'engine_exit_code':record['exit_code'],'literal_stdout':(work/(target.name+'.stdout')).read_text(),'literal_stderr':(work/(target.name+'.stderr')).read_text(),'enclosing_guard_scope':'Successful serial driver, including comparator; no historical producer executed.',**actual})
 comparator=json.loads((work/'comparator_execution.json').read_text());comparator.update(name='round2-polish-comparator',output='calculations/results/verification_summary.json',literal_stdout=(work/'comparator.stdout').read_text(),literal_stderr=(work/'comparator.stderr').read_text(),**actual)
 old=root/'_scratch/round2_audited/calculations/results/VERIFICATION_RUNS.json';history=json.loads(old.read_text())['resolved_history']
 previous_guard=root/'_scratch/s11c/round1-compare';previous={'name':'round1-comparator-omitted-from-prior-manifest','scope':'Historical provenance addition for the exact comparator summary independently audited in Round 2; superseded by current selected outputs.','source_sha256':sha(root/'_scratch/round2_audited/calculations/compare_engines.py'),'output_sha256':sha(root/'_scratch/round2_audited/calculations/results/verification_summary.json'),'literal_stdout':(previous_guard/'stdout').read_text(),'literal_stderr':(previous_guard/'stderr').read_text(),**guard_records(previous_guard)};previous['command']=previous['invocation']['command']
 Path(a.output).write_text(json.dumps({'scope':'Post-Round-2 author polish. Actual six engine and comparator invocations under one outer memory guard. These edits await Round 3 verification.','runs':runs,'comparator_run':comparator,'historical_comparator_runs':[previous],'resolved_history':history},indent=2)+'\n');print(json.dumps({'engines':len(runs),'current_comparators':1,'historical_comparators':1}))
if __name__=='__main__':main()
