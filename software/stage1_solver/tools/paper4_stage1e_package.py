#!/usr/bin/env python3
"""Read-only evidence packager; no computational replay or boundary selection."""
import argparse,hashlib,json,subprocess
from pathlib import Path

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();cfg=json.loads(a.input.read_text())
    previous=json.loads(Path(cfg['previous_manifest']).read_text());checks=[]
    groups={'stage1d_current':previous['artifact_sha256'],'stage1d_prior_scientific_package':previous['review_closeout']['prior_artifact_sha256']}
    for key in ['stage1c_artifact_preservation_checks','stage1b_artifact_preservation_checks']:
        groups[key]={x['path']:x['expected'] for x in previous[key]}
    for group,pins in groups.items():
        for p,expected in pins.items():
            actual=sha(p);checks.append({'group':group,'path':p,'expected':expected,'actual':actual,'unchanged':expected==actual})
    runs=[]
    for spec in cfg['runs']:
        folder=Path(spec['guard_directory']);read=lambda n:json.loads((folder/n).read_text());inv=read('invocation.json');outcome=read('outcome.json');limits=read('effective-limits.json');valid=read('limit-validation.json');duration=read('duration-validation.json')
        samples=[json.loads(line) for line in (folder/'resource-samples.jsonl').read_text().splitlines() if line.strip()];stdout=(folder/'stdout').read_text();result=json.loads(Path(spec['measurement']).read_text())
        validchecks={'exit_zero':outcome['exitCode']==0,'two_gib':int(limits['memory.max'])==2*1024**3,'zero_swap_cap':int(limits['memory.swap.max'])==0,'limit_validation':valid['verified'],'duration_validation':duration['verified'],'no_wall_deadline':inv['wallDeadlineSeconds'] is None,'no_inactivity_deadline':inv['inactivityDeadlineSeconds'] is None,'runtime_infinite':duration['actual']['RuntimeMaxUSec']=='infinity','final_stdout_matches_measurement':json.loads(stdout.splitlines()[-1])==result}
        runs.append({'id':spec['id'],'guarded_command':spec['guarded_command'],'invocation':inv,'outcome':outcome,'startedUtc':inv['startedUtc'],'wallSeconds':outcome['wallSeconds'],'exitCode':outcome['exitCode'],'effective_limits':limits,'limit_validation':valid,'duration_validation':duration,'resource_checks':validchecks,'peak_sampled_bytes':max(int(x['memory.current']) for x in samples),'kernel_peak_sampled_bytes':max(int(x['memory.peak']) for x in samples),'maximum_sampled_swap_bytes':max(int(x['memory.swap.current']) for x in samples),'resource_samples':samples,'stdout':stdout,'stderr':(folder/'stderr').read_text(),'stdout_sha256':sha(folder/'stdout'),'input_sha256':{p:sha(p) for p in spec['inputs']},'measurement':spec['measurement'],'measurement_sha256':sha(spec['measurement']),'stdout_format':'Incremental emit-before-guard JSON lines; final line equals saved measurement.'})
    paths=set()
    for pat in cfg['artifact_globs']:paths.update(str(p) for p in Path('.').glob(pat) if p.is_file() and str(p)!=str(a.output))
    head=subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip();tracked=subprocess.check_output(['git','diff','--name-only',cfg['base_commit']],text=True).splitlines()
    summary={'base_commit':cfg['base_commit'],'head_at_packaging':head,'tracked_changes_since_checkpoint':tracked,'status':'PREFLIGHT_STOP_BOUNDARY_DEFINITION_PENDING','review_status':'Stage 1E not reviewed; no clearance verdict assigned. Stage 1D checkpoint retains its literal SCOPED CLEAR and exact scope.',
        'scope':cfg['scope'],'pending_question':cfg['pending_question'],'uncompleted_scope':cfg['uncompleted_scope'],'protected_scope':cfg['protected_scope'],'previous_manifest':cfg['previous_manifest'],'previous_manifest_sha256':sha(cfg['previous_manifest']),
        'preservation_checks':checks,'preservation_counts':{k:len(v) for k,v in groups.items()},'runs':runs,'prelaunch_history':cfg['prelaunch_history'],'artifact_sha256':{p:sha(p) for p in sorted(paths)},'figure_inspection':cfg['figure_inspection'],'packager_execution':None,'packager_source_sha256':sha(__file__),'packager_config_sha256':sha(a.input)}
    a.output.write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps({'status':summary['status'],'base_commit':cfg['base_commit'],'head':head,'tracked_changes':tracked,'preservation_counts':summary['preservation_counts'],'preservation_checks':checks,'run_resources':[{k:r[k] for k in ['id','exitCode','wallSeconds','peak_sampled_bytes','kernel_peak_sampled_bytes','maximum_sampled_swap_bytes','resource_checks']} for r in runs],'artifact_sha256':summary['artifact_sha256']},sort_keys=True),flush=True)
    if head!=cfg['base_commit'] or tracked or not all(x['unchanged'] for x in checks):raise RuntimeError('Preservation failure; raw metadata saved.')
    if not all(all(x['resource_checks'].values()) and x['maximum_sampled_swap_bytes']==0 for x in runs):raise RuntimeError('Resource/evidence validation failure; raw metadata saved.')
if __name__=='__main__':main()
