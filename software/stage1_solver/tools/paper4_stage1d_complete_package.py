#!/usr/bin/env python3
"""Read-only source/result packaging; preserve the initial D1 stop history verbatim."""
import argparse,copy,hashlib,json,subprocess
from pathlib import Path

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def digest(text):return hashlib.sha256(text.encode()).hexdigest()

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args();cfg=json.loads(args.input.read_text());before_text=Path(cfg['initial_manifest']).read_text();before=json.loads(before_text)
    runs=copy.deepcopy(before['runs']);preservation=[]
    history={'base_commit':cfg['base_commit'],'manifest':before,'literal_manifest':before_text,'manifest_sha256':digest(before_text),
        'initial_reports':{},'archived_figure':cfg['initial_figure'],'archived_figure_sha256':sha(cfg['initial_figure'])}
    for original,archive in cfg['initial_reports'].items():
        literal=Path(archive).read_text();history['initial_reports'][original]={'literal_text':literal,'sha256':digest(literal)}
    for path,expected in before['artifact_sha256'].items():
        if path in cfg['initial_reports']:
            actual=history['initial_reports'][path]['sha256'];source='embedded_initial_report'
        elif path==cfg['figure']:
            actual=sha(cfg['initial_figure']);source=cfg['initial_figure']
        else:actual=sha(path);source=path
        preservation.append({'original_path':path,'expected':expected,'actual':actual,'preserved_at':source,'preserved':actual==expected})
    Path(cfg['initial_history_output']).write_text(json.dumps(history,indent=2)+'\n')
    for spec in cfg['new_runs']:
        folder=Path(spec['guard_directory']);read=lambda name:json.loads((folder/name).read_text())
        inv=read('invocation.json');end=read('outcome.json');limits=read('effective-limits.json');valid=read('limit-validation.json');duration=read('duration-validation.json')
        samples=[json.loads(line) for line in (folder/'resource-samples.jsonl').read_text().splitlines() if line]
        stdout=(folder/'stdout').read_text();measurement=Path(spec['measurement']);exists=measurement.exists()
        checks={'two_gib':int(limits['memory.max'])==2*1024**3,'zero_swap':int(limits['memory.swap.max'])==0,
            'limits_verified':valid['verified'],'duration_verified':duration['verified'],
            'no_wall_deadline':inv['wallDeadlineSeconds'] is None,'no_inactivity_deadline':inv['inactivityDeadlineSeconds'] is None,
            'runtime_infinite':duration['actual']['RuntimeMaxUSec']=='infinity','exit_matches_recorded_outcome':end['exitCode']==spec['expected_exit']}
        if spec['expected_exit']==0:
            checks['final_stdout_matches_measurement']=exists and json.loads(stdout.splitlines()[-1])==json.loads(measurement.read_text())
        runs.append({'id':spec['id'],'role':spec['role'],'status':'completed' if end['exitCode']==0 else 'preserved_failed_attempt',
            'guarded_command':spec['guarded_command'],'invocation':inv,'outcome':end,'startedUtc':inv['startedUtc'],'wallSeconds':end['wallSeconds'],
            'exitCode':end['exitCode'],'effective_limits':limits,'limit_validation':valid,'duration_validation':duration,'resource_checks':checks,
            'peak_sampled_bytes':max(int(r['memory.current']) for r in samples),'kernel_peak_sampled_bytes':max(int(r['memory.peak']) for r in samples),
            'maximum_sampled_swap_bytes':max(int(r['memory.swap.current']) for r in samples),'resource_samples':samples,
            'resource_samples_sha256':sha(folder/'resource-samples.jsonl'),'input_sha256':{p:sha(p) for p in spec['inputs']},
            'stdout':stdout,'stderr':(folder/'stderr').read_text(),'stdout_sha256':sha(folder/'stdout'),
            'measurement':str(measurement),'measurement_exists':exists,'measurement_sha256':sha(measurement) if exists else None})
    stagec=json.loads(Path(cfg['previous_manifest']).read_text());oldchecks=[];bchecks=[]
    for path,expected in stagec['artifact_sha256'].items():
        actual=sha(path);oldchecks.append({'path':path,'expected':expected,'actual':actual,'unchanged':actual==expected})
    for row in stagec['stage1b_artifact_preservation_checks']:
        actual=sha(row['path']);bchecks.append({'path':row['path'],'expected':row['expected'],'actual':actual,'unchanged':actual==row['expected']})
    head=subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip()
    tracked=subprocess.check_output(['git','diff','--name-only',cfg['base_commit']],text=True).splitlines()
    paths=set()
    for pattern in cfg['artifact_globs']:
        paths.update(str(p) for p in Path('.').glob(pattern) if p.is_file() and str(p)!=str(args.output))
    record_checks=[]
    for run in before['runs']:
        checks={path:sha(path)==expected for path,expected in run['input_sha256'].items()}
        record_checks.append({'id':run['id'],'input_checks':checks,'measurement_unchanged':sha(run['measurement'])==run['measurement_sha256'],
            'stdout_unchanged':digest(run['stdout'])==run['stdout_sha256'],'run_record_unchanged':run==next(r for r in runs if r['id']==run['id'])})
    result={'base_commit':cfg['base_commit'],'head_at_packaging':head,'status':'FIXED_D1_CONTINUATION_COMPLETE_PENDING_AUDIT_AND_INDEPENDENT_REVIEW',
        'review_status':'Not reviewed; no new clearance or classification verdict assigned.',
        'scope':cfg['scope'],'authorized_prescription':cfg['authorized_prescription'],'coverage':cfg['coverage'],
        'limitations':cfg['limitations'],'protected_scope':before['protected_scope'],'runs':runs,
        'initial_history':cfg['initial_history_output'],'initial_history_sha256':sha(cfg['initial_history_output']),
        'initial_artifact_preservation_checks':preservation,'initial_run_preservation_checks':record_checks,
        'stage1c_artifact_preservation_checks':oldchecks,'stage1b_artifact_preservation_checks':bchecks,
        'previous_manifest_sha256':sha(cfg['previous_manifest']),'tracked_changes_since_checkpoint':tracked,
        'artifact_sha256':{path:sha(path) for path in sorted(paths)},'figure_inspection':cfg['figure_inspection'],
        'packaging_script_sha256':sha(__file__),'packaging_config_sha256':sha(args.input),'packager_execution':None}
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'base_commit':cfg['base_commit'],'head':head,'tracked_changes':tracked,
        'initial_artifact_preservation_checks':preservation,'initial_run_preservation_checks':record_checks,
        'stage1c_artifact_preservation_checks':oldchecks,'stage1b_artifact_preservation_checks':bchecks,
        'run_resources':[{k:r[k] for k in ['id','exitCode','wallSeconds','peak_sampled_bytes','kernel_peak_sampled_bytes','resource_checks']} for r in runs],
        'artifact_sha256':result['artifact_sha256']},sort_keys=True),flush=True)
    if head!=cfg['base_commit'] or tracked or not all(r['preserved'] for r in preservation) or not all(r['unchanged'] for r in oldchecks+bchecks):
        raise RuntimeError('Preservation validity failed; raw metadata emitted.')
    if not all(all(r['resource_checks'].values()) and r['maximum_sampled_swap_bytes']==0 for r in runs):
        raise RuntimeError('Guard metadata mismatch; raw metadata emitted.')
    if not all(all(r['input_checks'].values()) and r['measurement_unchanged'] and r['stdout_unchanged'] and r['run_record_unchanged'] for r in record_checks):
        raise RuntimeError('Initial run preservation failed; raw metadata emitted.')

if __name__=='__main__':main()
