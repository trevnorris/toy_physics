#!/usr/bin/env python3
"""Mechanical provenance assembly only: hash/copy receipts and already emitted data.

This program does not derive or adjudicate any physics, rerun jobs, or open the
preregistration. It runs after all guarded jobs finish so their terminal receipts
and kernel high-water marks can be included without a self-referential run.
"""
import argparse,datetime,gzip,hashlib,json,shlex,shutil,subprocess,sys,importlib.metadata
from pathlib import Path

ROOT=Path(__file__).resolve().parents[3]

def sha(path):
    digest=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(1048576),b''):digest.update(block)
    return digest.hexdigest()

def meta(path):
    path=Path(path)
    return {'path':str(path.relative_to(ROOT)) if path.is_absolute() and path.is_relative_to(ROOT) else str(path),'bytes':path.stat().st_size,'sha256':sha(path)}

def git(*args):return subprocess.check_output(['git',*args],cwd=ROOT,text=True).strip()

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',required=True,type=Path);ap.add_argument('--output',required=True,type=Path);ar=ap.parse_args();cfg=json.loads(ar.input.read_text())
    dest=ROOT/'research/pde_ledger_v3/_measurements/path_b_stage1_b1_data';dest.mkdir(parents=True,exist_ok=True)
    versions=ROOT/'software/stage1_solver/tools/path_b_b1_versions';versions.mkdir(parents=True,exist_ok=True)
    snapshots={
        'seed':('_scratch/s11c/path_b_b1_seed/source.py','bvp_seed_failed.py'),
        'seed_v2':('_scratch/s11c/path_b_b1_seed_v2/source.py','bvp_seed.py'),
        'families':('_scratch/path_b_b1/bvp_branch_source.py','bvp_families.py'),
        'core':('_scratch/path_b_b1/bvp_core_source.py','bvp_continuation.py')}
    for old,new in snapshots.values():shutil.copyfile(ROOT/old,versions/new)
    archive=[]
    names=list(cfg['data_names'])+['spectrum_pde_seed','package_summary']
    for name in names:
        source=ROOT/('_scratch/path_b_b1/'+name+'.json');target=dest/(name+'.json.gz')
        with source.open('rb') as si,target.open('wb') as so,gzip.GzipFile(filename='',fileobj=so,mode='wb',mtime=0) as gz:shutil.copyfileobj(si,gz)
        archive.append({'name':name,'restore_path':str(source.relative_to(ROOT)),'uncompressed':meta(source),'archive':meta(target)})
    records=[]
    families={'neutral_down','neutral_up','secondary_down','secondary_up','charged_up','secondary_charged_up','partial','boxes'}
    core={'charged_core','secondary_charged_core','alpha_turn'}
    modules={'path_b_b1_arc.py':['path_b_b1_bvp.py'],'path_b_b1_checks.py':['path_b_b1_bvp.py'],'path_b_b1_parameter_checks.py':['path_b_b1_bvp.py'],'path_b_b1_coupling_refine.py':['path_b_b1_bvp.py'],'path_b_b1_spectrum.py':['path_b_b1_radial.py'],'path_b_b1_pde.py':['path_b_b1_radial.py']}
    for folder in sorted((ROOT/'_scratch/s11c').glob('path_b_b1_*')):
        if not folder.is_dir():continue
        invocation=folder/'invocation.json'
        if not invocation.exists():
            if folder.name=='path_b_b1_spectrum_secondary_down':
                records.append({'name':folder.name,'status':'admission_refused_before_invocation','reason':'aggregate worker budget exhausted','workload_started':False,'peak_sampled_bytes':None,'kernel_hwm_bytes':None,'process_ru_maxrss_bytes':None,'no_workload_memory_to_record':True,
                    'command':'python3 scripts/s11c_guarded_run.py --pool path-b-b1 --memory-gib 2 --log-directory _scratch/s11c/path_b_b1_spectrum_secondary_down -- python3 software/stage1_solver/tools/path_b_b1_spectrum.py --input software/stage1_solver/tools/path_b_b1_spectrum_secondary_down_config.json --output _scratch/path_b_b1/spectrum_secondary_down.json'})
            continue
        inv=json.loads(invocation.read_text());outcome=json.loads((folder/'outcome.json').read_text())
        key=folder.name.removeprefix('path_b_b1_');command=inv['command'];source=ROOT/command[1];source_used=source
        if key in ['seed','seed_v2']:source_used=versions/snapshots[key][1]
        elif key in families:source_used=versions/snapshots['families'][1]
        elif key in core:source_used=versions/snapshots['core'][1]
        config_path=ROOT/command[command.index('--input')+1];configuration=json.loads(config_path.read_text());output_path=ROOT/command[command.index('--output')+1]
        inputs={str(config_path):meta(config_path)}
        def add_path(value):
            if isinstance(value,str) and (value.startswith('_scratch/') or value.startswith('software/')):
                path=ROOT/value
                if path.is_file():inputs[str(path)]=meta(path)
        for name in ['seed_file','source','spectrum_source','summary_source','charged_representative','methods_template']:add_path(configuration.get(name))
        for value in configuration.get('boundary_sources',[]):add_path(value)
        for request in configuration.get('states',[]):add_path(request.get('source'))
        for request in configuration.get('sources',[]):add_path(request.get('path'))
        for request in configuration.get('turns',[]):add_path(request[1])
        for name in configuration.get('data_names',[]):add_path('_scratch/path_b_b1/'+name+'.json')
        dependencies=[meta(source_used)]+[meta(ROOT/'software/stage1_solver/tools'/m) for m in modules.get(source.name,[])]
        telemetry=[json.loads(line) for line in (folder/'resource-samples.jsonl').read_text().splitlines() if line]
        samples=[int(t['memory.current']) for t in telemetry];kernel=[int(t['memory.peak']) for t in telemetry if 'memory.peak' in t]
        fullcommand=['python3','scripts/s11c_guarded_run.py','--pool',inv['pool'],'--memory-gib',str(inv['memoryMax']//1024**3),'--log-directory',str(folder.relative_to(ROOT)),'--',*command]
        receipt_time=datetime.datetime.fromtimestamp((folder/'outcome.json').stat().st_mtime,datetime.timezone.utc).isoformat()
        native_hwm=None
        if output_path.exists():
            output=json.loads(output_path.read_text());native_hwm=output.get('kernel_hwm_bytes')
        stdout=(folder/'stdout').read_text();stderr=(folder/'stderr').read_text()
        for line in stdout.splitlines():
            if line.startswith('{"package_completion":'):
                native_hwm=json.loads(line)['package_completion']['kernel_hwm_bytes']
        record={'name':folder.name,'command':shlex.join(fullcommand),'argv':fullcommand,'workload_command':command,'workload_started':True,
            'source_path_at_execution':str(source.relative_to(ROOT)),'executed_source_snapshot':meta(source_used),'local_code_dependencies':dependencies,'inputs':list(inputs.values()),
            'started_utc':inv['startedUtc'],'first_sample_utc':telemetry[0]['utc'],'last_sample_utc':telemetry[-1]['utc'],'finished_receipt_mtime_utc':receipt_time,
            'exit_code':outcome['exitCode'],'outcome':outcome,'memory_cap_bytes':inv['memoryMax'],'swap_cap_bytes':inv['swapMax'],
            'peak_sampled_bytes':max(samples),'kernel_hwm_bytes':max(kernel) if kernel else None,'kernel_peak_sampled_bytes':max(kernel) if kernel else None,
            'process_ru_maxrss_bytes':native_hwm,'maximum_sampled_swap_bytes':max(int(t.get('memory.swap.current',0)) for t in telemetry),
            'wall_deadline_seconds':inv['wallDeadlineSeconds'],'inactivity_deadline_seconds':inv['inactivityDeadlineSeconds'],
            'guard_receipts':{p.name:meta(p) for p in folder.iterdir() if p.is_file() and p.name in ['invocation.json','outcome.json','child-outcome.json','duration-validation.json','limit-validation.json','effective-limits.json','resource-samples.jsonl']},
            'stdout':meta(folder/'stdout'),'stderr':meta(folder/'stderr'),'stderr_verbatim':stderr if stderr else None,
            'output':meta(output_path) if output_path.exists() else None,
            'quoted_stdout_lines':stdout.splitlines() if key in ['package','foundations'] else [line for line in stdout.splitlines() if '"completion"' in line or '"coupling_turn_summary"' in line]}
        if key=='seed':record['output']=None;record['note']='failed before output; subsequent seed run uses the configured output path; its later content is not attributed to this failed run';record['process_ru_maxrss_bytes']=None
        records.append(record)
    preservation={'base_commit':cfg['base_commit'],'HEAD':git('rev-parse','HEAD'),'locked_paper4':git('rev-parse','b1f8de4b'),
        'locked_commits':{x:git('rev-parse',x) for x in ['356445e1','ba1431e7','54b09766','b1f8de4b','185ad1a7']},
        'name_status_b1f8de4b_to_HEAD':git('diff','--name-status','b1f8de4b','HEAD'),
        'tracked_worktree_diff_names_against_base':git('diff','--name-only',cfg['base_commit']),
        'staged_names':git('diff','--cached','--name-only'),
        'lock_commit_subject':git('log','-1','--format=%s',cfg['base_commit']),
        'preregistration_contents_read':False,
        'protected_sectors':'Papers 1-4, Stages 1A-1E, paused R4 step 10, held-out 2PN, blind R3: no tracked changes beyond the three authorized preregistration-lock documents'}
    artifact_paths=list((ROOT/'software/stage1_solver/tools').glob('path_b_b1*.*'))+list(versions.glob('*.py'))+[ROOT/cfg[key] for key in ['methods','report','figure']]
    result={'schema':'path_b_stage1_b1_manifest_v1','base_commit':cfg['base_commit'],'status':'packaged_uncommitted_author_calculations_review_pending',
        'review_status':'No independent author-run review; stop for orchestrator audit and fresh independent Claude Opus review',
        'normalization':{'energy':'E=(chi0^2/m_Phi)*Ehat','particle_number':'Q_s=beta*Qhat_s','beta':'chi0^2/(hbar*c*m_Phi^2)','electric_charge':'q_e*beta*(Qhat_plus-Qhat_minus)'},
        'preservation':preservation,'run_history':records,'result_archive':archive,'artifacts':[meta(p) for p in sorted(set(artifact_paths))],
        'guard_source':meta(ROOT/'scripts/s11c_guarded_run.py'),'metadata_assembler':meta(Path(__file__).resolve()),
        'environment':{'python':sys.version,'python_executable':meta(Path(sys.executable).resolve()),'packages':{name:importlib.metadata.version(name) for name in ['numpy','scipy','sympy','matplotlib']}},
        'self_hash_note':'The manifest is not included in its own hash list. This assembler only copies/hashes emitted data and terminal receipts; it performs no physics calculation.',
        'visual_inspection':cfg.get('visual_inspection','pending'),
        'postprocessing':cfg.get('postprocessing'),
        'supplementary_results':cfg.get('supplementary_results',{}),
        'runtime_logs_policy':'Guard telemetry, receipts and checkpoints remain under ignored _scratch; result data and necessary source versions alone are durable.'}
    ar.output.parent.mkdir(parents=True,exist_ok=True);ar.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'manifest':str(ar.output),'guarded_runs':len(records),'archived_result_files':len(archive),'base_commit':cfg['base_commit'],'staged_names':preservation['staged_names']}))
if __name__=='__main__':main()
