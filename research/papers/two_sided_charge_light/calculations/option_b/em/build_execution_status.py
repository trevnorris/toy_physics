#!/usr/bin/env python3
"""Capture EM numerical completion separately from terminal metadata failures.

Archival provenance builder: requires original paper-local guard logs. It never
runs physics and is not an ordinary standalone/archive reproduction command.
Run only under the enclosing shared guard after all four workers are terminal.
"""
import argparse
import hashlib
import json
from pathlib import Path


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    args=p.parse_args();root=Path(__file__).resolve().parents[3];cfg=json.loads(args.input.read_text());records=[];problems=[]
    for name,entry in cfg['runs'].items():
        result_path=root/entry['result'];result=json.loads(result_path.read_text())
        log=root/entry['guard_log_directory'];invocation=json.loads((log/'invocation.json').read_text())
        limit=json.loads((log/'limit-validation.json').read_text());duration=json.loads((log/'duration-validation.json').read_text())
        child=json.loads((log/'child-outcome.json').read_text()) if (log/'child-outcome.json').exists() else None
        outer=json.loads((log/'outcome.json').read_text()) if (log/'outcome.json').exists() else None
        samples=[r for r in result['rows'] if r['test']=='sample'];completed=[r for r in result['rows'] if r['test']=='completed'];summaries=[r for r in result['rows'] if r['test']=='summary']
        numerical_complete=(result['status']=='completed' and [r['t'] for r in samples]==list(range(31)) and len(completed)==1 and len(summaries)==1)
        stderr=(log/'stderr').read_text();stdout=(log/'stdout').read_text()
        pins={str(f.relative_to(root)):sha(f) for f in [result_path,log/'invocation.json',log/'limit-validation.json',log/'duration-validation.json',log/'stderr',log/'stdout']}
        for f in [log/'child-outcome.json',log/'outcome.json']:
            if f.exists():pins[str(f.relative_to(root))]=sha(f)
        quoted=[]
        for line in stdout.splitlines():
            try:row=json.loads(line)
            except json.JSONDecodeError:continue
            if row.get('test') in ['summary','completed']:quoted.append(line)
        source=root/'calculations/option_b/em_maxwell_crosscheck.py'
        own_config=root/f'calculations/option_b/em/{name}_config.json'
        rec={'name':name,'result':entry['result'],'result_sha256':sha(result_path),
             'numerical_completion':{'status':result['status'],'complete_sample_inventory':numerical_complete,'sample_count':len(samples),'sample_times':[r['t'] for r in samples],
                                     'completed_record_count':len(completed),'summary_record_count':len(summaries),
                                     'source_hash_matches':result['source_sha256']==sha(source),'configuration_hash_matches':result['config_sha256']==sha(own_config)},
             'process_status':'nonzero terminal metadata exception after completed numerical output' if child and child['exitCode']!=0 else ('clean exit' if child else 'not terminal'),
             'guard_child_outcome':child,'guard_outer_outcome':outer,'observed_outer_launcher':entry.get('observed_outer_launcher'),
             'containment':{'limits_verified':limit['verified'],'duration_verified':duration['verified'],'memory_max_bytes':invocation['memoryMax'],'swap_max_bytes':invocation['swapMax'],
                            'wall_deadline_seconds':invocation['wallDeadlineSeconds'],'inactivity_deadline_seconds':invocation['inactivityDeadlineSeconds']},
             'command':invocation['command'],'unit':invocation['unit'],'guard_log_directory':entry['guard_log_directory'],
             'guard_log_sha256':pins,'literal_summary_and_completion_stdout':quoted,'literal_terminal_stderr':stderr,
             'interpretation':'Complete numerical result is retained without rerun. The terminal exception is the optional checkpoint-path annotation after the completed JSON was saved; no clean process exit or outer receipt is inferred.'}
        records.append(rec);print(json.dumps(rec),flush=True)
        if child is None:problems.append(name+': worker not terminal')
        if not numerical_complete:problems.append(name+': incomplete numerical sample inventory')
        if not rec['numerical_completion']['source_hash_matches'] or not rec['numerical_completion']['configuration_hash_matches']:problems.append(name+': source/config hash mismatch')
        if not limit['verified'] or not duration['verified']:problems.append(name+': containment not verified')
        if child and child.get('guardReason'):problems.append(name+': guard reported '+str(child['guardReason']))
        if child and child['exitCode']!=0 and not ('args.checkpoint.relative_to(root)' in stderr and 'ValueError:' in stderr):
            problems.append(name+': unclassified nonzero exit')
    out={'schema':'paper2-em-execution-status-v1','status':'author-written archival execution provenance; not independently reviewed',
         'source_sha256':sha(Path(__file__)),'config_sha256':sha(args.input),'records':records,'problems':problems,
         'reproduction_scope':'This builder requires original runtime logs; ordinary standalone reproduction consumes this serialized record and never executes the builder or a physics solver.'}
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(out,indent=2)+'\n')
    if problems:raise RuntimeError('Execution provenance incomplete; raw records emitted and saved')

if __name__=='__main__':main()
