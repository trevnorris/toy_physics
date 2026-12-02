#!/usr/bin/env python3
"""Read-only Stage 1C evidence packager. No scientific calculation is replayed."""
import argparse,hashlib,json,platform,subprocess,sys
from pathlib import Path

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args();cfg=json.loads(args.input.read_text());runs=[]
    for spec in cfg['runs']:
        stem=spec['stem'];d=Path(spec['guard_directory']);read=lambda p:json.loads((d/p).read_text())
        inv=read('invocation.json');end=read('outcome.json');samples=[json.loads(line) for line in (d/'resource-samples.jsonl').read_text().splitlines() if line]
        inputs=spec['inputs'];measurement=spec['measurement'];limits=read('effective-limits.json');duration=read('duration-validation.json');validation=read('limit-validation.json')
        checks={'exit_zero':end['exitCode']==0,'two_gib':int(limits['memory.max'])==2*1024**3,'zero_swap':int(limits['memory.swap.max'])==0,
                'limits_verified':validation['verified'],'duration_verified':duration['verified'],
                'no_wall_deadline':inv['wallDeadlineSeconds'] is None,'no_inactivity_deadline':inv['inactivityDeadlineSeconds'] is None,
                'runtime_infinite':duration['actual']['RuntimeMaxUSec']=='infinity'}
        runs.append({'id':stem,'guarded_command':spec['guarded_command'],'invocation':inv,'outcome':end,'startedUtc':inv['startedUtc'],
            'endedUtc_last_sample':samples[-1]['utc'],'wallSeconds':end['wallSeconds'],'exitCode':end['exitCode'],
            'effective_limits':limits,'limit_validation':validation,'duration_validation':duration,'resource_checks':checks,
            'peak_sampled_bytes':max(int(r['memory.current']) for r in samples),'kernel_peak_sampled_bytes':max(int(r['memory.peak']) for r in samples),
            'maximum_sampled_swap_bytes':max(int(r['memory.swap.current']) for r in samples),'resource_samples':samples,
            'resource_samples_sha256':sha(d/'resource-samples.jsonl'),'input_sha256':{p:sha(p) for p in inputs},
            'stdout':(d/'stdout').read_text(),'stderr':(d/'stderr').read_text(),'stdout_sha256':sha(d/'stdout'),
            'measurement':measurement,'measurement_sha256':sha(measurement)})
    runs.sort(key=lambda row:row['startedUtc'])
    previous=json.loads(Path(cfg['previous_manifest']).read_text());previous_checks=[]
    for path,expected in previous['artifact_sha256'].items():
        actual=sha(path);previous_checks.append({'path':path,'expected':expected,'actual':actual,'unchanged':actual==expected})
    tracked=subprocess.check_output(['git','diff','--name-only',cfg['base_commit']],text=True).splitlines()
    actual_head=subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip()
    artifact_paths=cfg['artifacts'];result={'base_commit':cfg['base_commit'],'head_at_packaging':actual_head,
        'status':'FIXED_C1_C2_CALCULATIONS_COMPLETE_PENDING_AUDIT_AND_INDEPENDENT_REVIEW','review_status':'No review launched or clearance assigned.',
        'scope':cfg['scope'],'protected_scope':cfg['protected_scope'],'coverage':cfg['coverage'],'runs':runs,
        'previous_manifest_sha256':sha(cfg['previous_manifest']),'stage1b_artifact_preservation_checks':previous_checks,
        'tracked_changes_since_checkpoint':tracked,'artifact_sha256':{p:sha(p) for p in artifact_paths},
        'figure_inspection':cfg['figure_inspection'],'runtime':{'python':sys.version,'platform':platform.platform()},
        'packaging_script_sha256':sha(__file__),'packaging_config_sha256':sha(args.input),'packager_execution':None}
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'status':result['status'],'base_commit':cfg['base_commit'],'head':actual_head,'prior_artifact_checks':previous_checks,
        'tracked_changes':tracked,'runs':[{key:row[key] for key in ['id','exitCode','wallSeconds','peak_sampled_bytes','kernel_peak_sampled_bytes','maximum_sampled_swap_bytes','resource_checks']} for row in runs],
        'artifact_sha256':result['artifact_sha256']},sort_keys=True),flush=True)
    if tracked or actual_head!=cfg['base_commit'] or not all(r['unchanged'] for r in previous_checks):raise RuntimeError('Checkpoint preservation check failed; raw evidence emitted.')
    if not all(all(row['resource_checks'].values()) and row['maximum_sampled_swap_bytes']==0 for row in runs):raise RuntimeError('Guard validity failed; raw evidence emitted.')

if __name__=='__main__':main()
