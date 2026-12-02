#!/usr/bin/env python3
"""Append completed B1 run evidence while preserving historical records verbatim."""
import argparse,hashlib,json
from pathlib import Path


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--input',type=Path,required=True);parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();cfg=json.loads(args.input.read_text());history=json.loads(Path(cfg['history']).read_text())
    records=list(history['runs']);checks=[]
    for record in records:
        for path,expected in record['input_sha256'].items():
            actual=sha(path);checks.append({'path':path,'expected':expected,'actual':actual,'unchanged':actual==expected})
        path=record['measurement']
        if record['measurement_exists'] and path.endswith('.json'):
            actual=sha(path);expected=record['measurement_sha256']
            checks.append({'path':path,'expected':expected,'actual':actual,'unchanged':actual==expected})
    for spec in cfg['runs']:
        directory=Path(spec['guard_directory']);read=lambda name:json.loads((directory/name).read_text())
        invocation=read('invocation.json');outcome=read('outcome.json')
        samples=[json.loads(line) for line in (directory/'resource-samples.jsonl').read_text().splitlines() if line]
        record={'id':spec['id'],'disposition':spec['disposition'],'guarded_command':spec['guarded_command'],
          'invocation':invocation,'outcome':outcome,'startedUtc':invocation['startedUtc'],'wallSeconds':outcome['wallSeconds'],
          'exitCode':outcome['exitCode'],'effective_limits':read('effective-limits.json'),'limit_validation':read('limit-validation.json'),
          'duration_validation':read('duration-validation.json'),
          'peak_sampled_bytes':max(int(row['memory.current']) for row in samples),
          'kernel_peak_sampled_bytes':max(int(row['memory.peak']) for row in samples),
          'maximum_sampled_swap_bytes':max(int(row['memory.swap.current']) for row in samples),
          'resource_sample_count':len(samples),'resource_samples_sha256':sha(directory/'resource-samples.jsonl'),
          'stdout':(directory/'stdout').read_text(),'stderr':(directory/'stderr').read_text(),
          'input_sha256':{path:sha(path) for path in spec['inputs']},
          'measurement':spec['measurement'],'measurement_exists':Path(spec['measurement']).exists(),
          'measurement_sha256':sha(spec['measurement'])}
        records.append(record)
    result={'base_commit':cfg['base_commit'],'status':'REQUESTED_B1_REGULATED_CALCULATIONS_COMPLETE_WITH_EXPLICIT_DIVERGENCES',
      'review_status':'Awaiting author audit and independent review; no formal review launched.',
      'remaining_requested_calculations':[],
      'open_physical_obligations':cfg['open_physical_obligations'],
      'preferred_vector_decision':'Both normalized prescriptions computed; exact differences and divergent entries retained.',
      'history':history,'history_sha256':sha(cfg['history']),'historical_scientific_pin_checks':checks,
      'historical_render_note':'Earlier report/figure hashes are historical snapshots. The user-authorized final report/figure updates are pinned below; historical run records are not relabeled with current render hashes.',
      'runs':records,'artifact_sha256':{path:sha(path) for path in cfg['artifacts']},
      'packaging_script_sha256':sha(__file__),'packaging_config_sha256':sha(args.input),'packager_execution':None}
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'status':result['status'],'history_checks':checks,'new_runs':[
        {key:row[key] for key in ['id','exitCode','wallSeconds','peak_sampled_bytes','kernel_peak_sampled_bytes','maximum_sampled_swap_bytes']}
        for row in records[-len(cfg['runs']):]],'artifact_sha256':result['artifact_sha256']},sort_keys=True),flush=True)
    if not all(row['unchanged'] for row in checks):raise RuntimeError('Historical scientific pin mismatch; raw records emitted.')


if __name__=='__main__':main()
