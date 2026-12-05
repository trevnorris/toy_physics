#!/usr/bin/env python3
"""Seal completed user-capped evidence: provenance/bookkeeping, no physics job.

All original records remain untouched. A missing launcher outcome is never
invented. Hashes include failed attempts, resources and raw incremental output.
The manifest's own hash is stored only in its sidecar.
"""
import hashlib,json,subprocess
from datetime import datetime,timezone
from pathlib import Path
ROOT=Path('/var/projects/toy_physics');P='path_a_stage1_a1';BASE='73289231ef96283fe8917db301374f5c97aece05'
D=ROOT/'research/pde_ledger_v3/_measurements'/f'{P}_data';S=ROOT/'_scratch'/P
OUT=D.parent/(P+'.json');RAW=D/'final_seal_audit.raw.jsonl'
FORBIDDEN={ROOT/'docs/notes/path_a_gravity_vacuum_preregistration_2026-12-03.md',ROOT/'docs/notes/path_b_defect_preregistration_2026-12-02.md',ROOT/'docs/notes/paper4_stage1_preregistration_2026-12-01.md'}
def allowed(p):
    if p.is_symlink():raise ValueError('Symlink excluded from seal: '+str(p))
    r=p.resolve();r.relative_to(ROOT)
    if r in FORBIDDEN:raise ValueError('Blindness exclusion')
    return p
def read(p):return json.loads(allowed(p).read_text())
def sha(p):
    h=hashlib.sha256()
    with allowed(p).open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
    return h.hexdigest()
def rel(p):return str(p.relative_to(ROOT))
def git(*args):return subprocess.check_output(['git',*args],cwd=ROOT,text=True).strip()
def main():
    raw=RAW.open('x')
    def emit(key,value):raw.write(json.dumps({'key':key,'value':value})+'\n');raw.flush()
    initial=read(S/'prelaunch_pins.json');head=git('rev-parse','HEAD');branch=git('branch','--show-current')
    pinchecks=[{'path':name,'prelaunch_sha256':digest,'current_sha256':sha(ROOT/name)} for name,digest in initial['input_sha256'].items()]
    commits={short:{'commit':git('rev-parse',short+'^{commit}'),'tree':git('rev-parse',short+'^{tree}')} for short in initial['locked_commits']}
    emit('immutable_baseline_operands',{'HEAD':head,'branch':branch,'initial_pins':initial,'commit_tree_pins_now':commits,'input_checks':pinchecks})
    if head!=BASE or branch!='ledger-v3-rebuild' or commits!=initial['locked_commits'] or any(r['prelaunch_sha256']!=r['current_sha256'] for r in pinchecks):raise RuntimeError('Immutable baseline/input check mismatch; no seal written.')
    assessment=read(D/'capped_final_assessment.json');boundary=read(D/'capped_boundary_assessment.json');figure=read(S/'final_figure_visual_inspection.json')
    emit('completion_operands',{'capped_assessment':assessment['coverage'],'retained_boundary_assessment':boundary['coverage'],'figure_inspection':figure})
    if not assessment['coverage']['user_capped_scope_complete'] or not assessment['coverage']['all_selected_Wolfram_zero_messages']:raise RuntimeError('Capped assessment unresolved.')
    if not boundary['coverage']['retained_static_complete'] or not boundary['coverage']['all_independent_annular_checks_strict_and_clean']:raise RuntimeError('Retained boundary checks unresolved.')
    if not figure['visually_inspected'] or sha(ROOT/figure['path'])!=figure['sha256']:raise RuntimeError('Final figure inspection does not match bytes.')
    runs=[];active=[];launchers=[];mismatches=[]
    for folder in sorted((ROOT/'_scratch/s11c').glob(P+'_*')):
        if not folder.is_dir():continue
        def optional(name):return read(folder/name) if (folder/name).exists() else None
        inv=optional('invocation.json');outcome=optional('outcome.json');child=optional('child-outcome.json');eff=optional('effective-limits.json');dur=optional('duration-validation.json');limits=optional('limit-validation.json')
        sample_count=0;current=[];high=[];swaps=[];parse=[]
        if (folder/'resource-samples.jsonl').exists():
            with (folder/'resource-samples.jsonl').open() as f:
                for i,line in enumerate(f,1):
                    try:r=json.loads(line)
                    except json.JSONDecodeError:parse.append(i);continue
                    sample_count+=1
                    for key,target in [('memory.current',current),('memory.peak',high),('memory.swap.current',swaps)]:
                        if str(r.get(key,'')).isdigit():target.append(int(r[key]))
        wl=inv is not None and any('wolframscript' in str(x) or 'WolframKernel' in str(x) for x in inv['command'])
        messages={stream:[{'line':i,'text':text} for i,text in enumerate((folder/stream).read_text(errors='replace').splitlines(),1) if '::' in text] if wl and (folder/stream).exists() else [] for stream in ['stdout','stderr']}
        state=None
        if inv and outcome is None:
            state=subprocess.check_output(['systemctl','--user','show',inv['unit'],'-p','ActiveState','-p','SubState','-p','MainPID','-p','LoadState'],text=True)
            if 'ActiveState=active\n' in state or 'ActiveState=activating\n' in state:active.append(folder.name)
        status=('refused_before_scientific_child' if inv is None else ('terminal_guard_exit_zero' if outcome and outcome['exitCode']==0 else 'terminal_guard_nonzero' if outcome else 'terminal_child_missing_launcher_outcome' if child else 'no_terminal_receipt'))
        row={'guard_directory':rel(folder),'status':status,'invocation':inv,'outcome':outcome,'child_outcome':child,'observed_service_state_if_no_guard_outcome':state,'limitsVerified':None if outcome is None else outcome.get('limitsVerified'),'limit_validation':limits,'effective_limits':eff,'duration_validation':dur,'sample_count':sample_count,'sampled_peak_bytes':max(current,default=None),'kernel_HWM_bytes':max(high,default=None),'observed_swap_max_bytes':max(swaps,default=None),'sample_parse_error_lines':parse,'is_Wolfram':wl,'literal_double_colon_lines':messages,'record_hashes':{p.name:sha(p) for p in sorted(folder.iterdir()) if p.is_file()}}
        emit(folder.name+'_raw',row)
        row['resource_assessment']={'hard_swap_limit_zero':eff is not None and str(eff.get('memory.swap.max'))=='0','all_observed_swap_zero':bool(swaps) and max(swaps)==0,'requested_wall_deadline':None if inv is None else inv.get('wallDeadlineSeconds'),'requested_inactivity_deadline':None if inv is None else inv.get('inactivityDeadlineSeconds'),'effective_runtime_infinite':dur is not None and dur.get('actual',{}).get('RuntimeMaxUSec')=='infinity','CPU_deadline':'None requested; per-job inherited RLIMIT_CPU is not individually attested.','terminal_clean_Wolfram':bool(wl and outcome and outcome['exitCode']==0 and not any(messages.values()))}
        emit(folder.name+'_resource_assessment',row['resource_assessment']);runs.append(row)
    emit('active_services',active)
    if active:raise RuntimeError('Active scientific outputs cannot be sealed: '+str(active))
    for folder in sorted((S/'runs').iterdir()):
        p=folder/'prelaunch.json'
        if not p.exists():continue
        record=read(p);checks=[]
        for path,digest in record.get('input_sha256',{}).items():
            actual=sha(ROOT/path);checks.append({'path':path,'prelaunch_sha256':digest,'current_sha256':actual})
            if actual!=digest:mismatches.append({'run':folder.name,**checks[-1]})
        row={'name':folder.name,'prelaunch':record,'completion':read(folder/'completion.json') if (folder/'completion.json').exists() else None,'input_checks':checks};emit('launcher_'+folder.name+'_raw',row);launchers.append(row)
    emit('per_run_input_mismatches',mismatches)
    if mismatches:raise RuntimeError('Per-run pinned input changed; preserve raw audit and resolve before sealing.')
    statuses={k:sum(r['status']==k for r in runs) for k in sorted(set(r['status'] for r in runs))}
    summary={'guard_attempts':len(runs),'status_counts':statuses,'limitsVerified_true':sum(r['limitsVerified'] is True for r in runs),'limitsVerified_false':sum(r['limitsVerified'] is False for r in runs),'limitsVerified_unavailable':sum(r['limitsVerified'] is None for r in runs),'clean_terminal_Wolfram_attempts':sum(r['resource_assessment']['terminal_clean_Wolfram'] for r in runs),'sampled_peak_bytes':max(r['sampled_peak_bytes'] or 0 for r in runs),'kernel_HWM_bytes':max(r['kernel_HWM_bytes'] or 0 for r in runs),'observed_swap_max_bytes':max(r['observed_swap_max_bytes'] or 0 for r in runs),'no_wall_CPU_or_inactivity_deadlines_requested':True,'qualification':'Historical failed, stopped, admission-refused and lost-launcher attempts are preserved individually. Clean verification claims use their named successful successors. HWM is the largest recorded kernel memory.peak sample, not a claim about unobserved intervals.'}
    emit('run_summary',summary);raw.close()
    paths=set((ROOT/'software/stage1_solver/tools').glob(P+'_*'))
    paths.update(p for p in D.rglob('*') if p.is_file());paths.update(p for p in S.rglob('*') if p.is_file())
    paths.update((ROOT/'software/stage1_solver/reports').glob(P+'*'));paths.update((ROOT/'software/stage1_solver/reports/figures').glob(P+'*'))
    for folder in (ROOT/'_scratch/s11c').glob(P+'_*'):paths.update(p for p in folder.rglob('*') if p.is_file())
    artifacts=[];stable=[]
    for p in sorted(paths):
        if not p.is_file():continue
        before=p.stat();digest=sha(p);after=p.stat()
        if (before.st_size,before.st_mtime_ns)!=(after.st_size,after.st_mtime_ns):raise RuntimeError('Artifact changed during hashing: '+rel(p))
        artifacts.append({'path':rel(p),'sha256':digest,'bytes':after.st_size});stable.append((p,after.st_size,after.st_mtime_ns))
    manifest={'schema':'path-a-stage-a1-capped-seal-v1','sealed_utc':datetime.now(timezone.utc).isoformat(),'baseline_HEAD':BASE,'branch':branch,'initial_prelaunch_pins':initial,'initial_prelaunch_pins_sha256':sha(S/'prelaunch_pins.json'),'locked_baseline_verified':True,'initial_input_checks':pinchecks,'strict_blindness':{'forbidden_document_contents_read':False,'excluded_paths':[rel(p) for p in sorted(FORBIDDEN)],'statement_basis':'Scoped tool access and guarded-source provenance; not an OS-level audit of every library file open.','external_scientific_sources_read':False},'completion':{'user_capped_Stage_A1_complete':True,'original_uncapped_global_atlas_complete':False,'scope_cap_record':rel(S/'user_scope_cap_20261204.json'),'final_immediate_cap':read(D/'final_scope_cap.json'),'retained_boundary_coverage':boundary['coverage'],'coverage':assessment['coverage'],'no_clearance_or_gate_verdict_assigned':True},'guarded_runs':runs,'launchers':launchers,'run_summary':summary,'figure_visual_inspection':figure,'artifacts':artifacts,'artifact_count':len(artifacts),'hash_policy':'All enumerated Stage A1 scripts, data, reports, figures, scratch/history and guard records are hashed. This manifest is hashed only in its .sha256 sidecar; no self-referential digest.','stop_actions':{'commit':False,'push':False,'review_launch':False,'Stage_A2_work':False}}
    for p,size,mtime in stable:
        st=p.stat()
        if (st.st_size,st.st_mtime_ns)!=(size,mtime):raise RuntimeError('Artifact changed before seal: '+rel(p))
    if git('rev-parse','HEAD')!=BASE:raise RuntimeError('Baseline moved before seal.')
    if OUT.exists():
        prior=S/'final_prior_manifest';prior.mkdir(exist_ok=False)
        for src in [OUT,OUT.with_suffix('.sha256')]:
            if src.exists():(prior/src.name).write_bytes(src.read_bytes())
        manifest['prior_manifest_archive']=[{'path':rel(p),'sha256':sha(p)} for p in sorted(prior.iterdir())]
    OUT.write_text(json.dumps(manifest,indent=2)+'\n');digest=sha(OUT);OUT.with_suffix('.sha256').write_text(digest+'  '+OUT.name+'\n')
    print(json.dumps({'manifest':rel(OUT),'sha256':digest,'artifact_count':len(artifacts),'run_summary':summary}),flush=True)
if __name__=='__main__':main()
