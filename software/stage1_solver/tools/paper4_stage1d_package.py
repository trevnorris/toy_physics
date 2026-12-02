#!/usr/bin/env python3
"""Read-only packaging of the partial D1 foundations stop; no derivation replay."""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    args=p.parse_args();cfg=json.loads(args.input.read_text());runs=[]
    for spec in cfg['runs']:
        d=Path(spec['guard_directory']);read=lambda name:json.loads((d/name).read_text())
        inv=read('invocation.json');end=read('outcome.json');limits=read('effective-limits.json')
        valid=read('limit-validation.json');duration=read('duration-validation.json')
        samples=[json.loads(line) for line in (d/'resource-samples.jsonl').read_text().splitlines() if line]
        stdout=(d/'stdout').read_text();last=json.loads(stdout.splitlines()[-1])
        checks={'exit_zero':end['exitCode']==0,'two_gib':int(limits['memory.max'])==2*1024**3,
                'zero_swap':int(limits['memory.swap.max'])==0,'limits_verified':valid['verified'],
                'duration_verified':duration['verified'],'no_wall_deadline':inv['wallDeadlineSeconds'] is None,
                'no_inactivity_deadline':inv['inactivityDeadlineSeconds'] is None,
                'runtime_infinite':duration['actual']['RuntimeMaxUSec']=='infinity',
                'final_stdout_matches_measurement':last==json.loads(Path(spec['measurement']).read_text())}
        runs.append({'id':spec['id'],'role':spec['role'],'guarded_command':spec['guarded_command'],
            'invocation':inv,'outcome':end,'startedUtc':inv['startedUtc'],'wallSeconds':end['wallSeconds'],
            'exitCode':end['exitCode'],'effective_limits':limits,'limit_validation':valid,
            'duration_validation':duration,'resource_checks':checks,
            'peak_sampled_bytes':max(int(row['memory.current']) for row in samples),
            'kernel_peak_sampled_bytes':max(int(row['memory.peak']) for row in samples),
            'maximum_sampled_swap_bytes':max(int(row['memory.swap.current']) for row in samples),
            'resource_samples':samples,'resource_samples_sha256':sha(d/'resource-samples.jsonl'),
            'input_sha256':{path:sha(path) for path in spec['inputs']},
            'stdout':stdout,'stderr':(d/'stderr').read_text(),'stdout_sha256':sha(d/'stdout'),
            'measurement':spec['measurement'],'measurement_sha256':sha(spec['measurement'])})
    previous=json.loads(Path(cfg['previous_manifest']).read_text());preservation=[]
    for path,expected in previous['artifact_sha256'].items():
        actual=sha(path);preservation.append({'path':path,'expected':expected,'actual':actual,'unchanged':actual==expected})
    inherited=[]
    for old in previous['stage1b_artifact_preservation_checks']:
        actual=sha(old['path']);inherited.append({'path':old['path'],'expected':old['expected'],
            'actual':actual,'unchanged':actual==old['expected']})
    head=subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip()
    tracked=subprocess.check_output(['git','diff','--name-only',cfg['base_commit']],text=True).splitlines()
    committed_manifest=subprocess.check_output(['git','show',cfg['base_commit']+':'+cfg['previous_manifest']])
    old_manifest_matches_commit=hashlib.sha256(committed_manifest).hexdigest()==sha(cfg['previous_manifest'])
    result={'base_commit':cfg['base_commit'],'head_at_packaging':head,
        'status':'PARTIAL_FOUNDATIONS_STOP_PENDING_CONSTRAINT_DECISION_AND_AUDIT',
        'review_status':'Not reviewed; no clearance or classification verdict assigned.',
        'scope':cfg['scope'],'stop_reason':cfg['stop_reason'],'unexecuted':cfg['unexecuted'],
        'runs':runs,'previous_manifest_sha256':sha(cfg['previous_manifest']),
        'stage1c_artifact_preservation_checks':preservation,'stage1b_artifact_preservation_checks':inherited,
        'previous_manifest_matches_checkpoint':old_manifest_matches_commit,
        'tracked_changes_since_checkpoint':tracked,'protected_scope':cfg['protected_scope'],
        'artifact_sha256':{path:sha(path) for path in cfg['artifacts']},
        'figure_inspection':cfg['figure_inspection'],
        'packaging_script_sha256':sha(__file__),'packaging_config_sha256':sha(args.input),
        'packager_execution':None}
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'status':result['status'],'head':head,'tracked_changes':tracked,
        'stage1c_artifact_preservation_checks':preservation,'stage1b_artifact_preservation_checks':inherited,
        'previous_manifest_matches_checkpoint':old_manifest_matches_commit,
        'runs':[{key:row[key] for key in ['id','exitCode','wallSeconds','peak_sampled_bytes','kernel_peak_sampled_bytes','resource_checks']} for row in runs],
        'artifact_sha256':result['artifact_sha256']},sort_keys=True),flush=True)
    if head!=cfg['base_commit'] or tracked or not old_manifest_matches_commit or not all(row['unchanged'] for row in preservation+inherited):
        raise RuntimeError('Preservation check failed; raw metadata emitted.')
    if not all(all(row['resource_checks'].values()) and row['maximum_sampled_swap_bytes']==0 for row in runs):
        raise RuntimeError('Run resource/output validity failed; raw metadata emitted.')


if __name__=='__main__':main()
