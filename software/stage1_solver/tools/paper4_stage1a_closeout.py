#!/usr/bin/env python3
"""Read-only evidence packaging at the Stage 1A second-failure stop."""
import argparse,glob,hashlib,json,os
from pathlib import Path


def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--input',type=Path,required=True); ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args(); cfg=json.loads(args.input.read_text())
    previous=json.loads(Path(cfg['previous_manifest']).read_text())
    preserved={name:{'previous':previous['artifact_sha256'][name],'current':sha(name)} for name in cfg['preserve_files']}
    runs=list(previous['scientific_runs']); errors=[]
    for item in cfg['new_runs']:
        folder=Path(item['directory']); guard={name:json.loads((folder/(name+'.json')).read_text()) for name in ['invocation','effective-limits','limit-validation','duration-validation','child-outcome','outcome']}
        inv=guard['invocation']; files={}
        cmd=inv['command']
        for token in cmd:
            p=Path(token)
            if token.startswith(('software/stage1_solver/tools/paper4_stage1a_','research/pde_ledger_v3/_measurements/paper4_stage1a_')) and p.is_file(): files[token]=sha(p)
        record={'name':item['name'],'guard':guard,'workload_command':cmd,'literal_stdout':(folder/'stdout').read_text(),'literal_stderr':(folder/'stderr').read_text(),'artifact_sha256':files,'disposition':item['disposition']}
        if 'failed_source' in item:
            record['source_at_attempt']={'sha256':sha(item['failed_source']),'literal_source':Path(item['failed_source']).read_text()}
            record['artifact_sha256'].pop('software/stage1_solver/tools/paper4_stage1a_summary.py',None)
            record['artifact_sha256'].pop('research/pde_ledger_v3/_measurements/paper4_stage1a_summary.json',None)
        limits=guard['effective-limits']; duration=guard['duration-validation']
        if limits['memory.max']!='2147483648' or limits['memory.swap.max']!='0' or duration['actual']['RuntimeMaxUSec']!='infinity': errors.append(item['name']+': resource verification')
        if guard['outcome']['exitCode']!=item['recorded_exit_code']: errors.append(item['name']+': outcome mismatch')
        runs.append(record)
    artifacts={}
    for pattern in cfg['artifact_globs']:
        for path in sorted(glob.glob(pattern)):
            if Path(path).resolve()!=args.output.resolve(): artifacts[path]=sha(path)
    own=Path(os.environ['S11C_POOLED_GUARD_MANIFEST']).parent
    result={'base_commit':cfg['base_commit'],'status':'STOPPED_AFTER_SECOND_REDUCTION_FAILURE','review_status':'not_reviewed',
      'conventions':cfg['conventions'],'preflight_record_unchanged':previous,'preservation':preserved,
      'scientific_runs':runs,'artifact_sha256':artifacts,
      'unfinished':['final figure: extract linear strain coefficient before numeric conversion','figure inspection','independent orchestrator audit'],
      'guard_verification_errors':errors,
      'packaging':{'source_sha256':sha(__file__),'config_sha256':sha(args.input),
                   'invocation':json.loads((own/'invocation.json').read_text()),
                   'effective_limits':json.loads((own/'effective-limits.json').read_text()),
                   'duration_validation':json.loads((own/'duration-validation.json').read_text())}}
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'manifest':str(args.output),'status':result['status'],'scientific_run_records':len(runs),'artifact_count':len(artifacts),'preservation':preserved,'guard_verification_errors':errors},sort_keys=True),flush=True)
    if errors or any(v['previous']!=v['current'] for v in preserved.values()): raise RuntimeError('Read-only provenance verification failed; raw result emitted')


if __name__=='__main__': main()
