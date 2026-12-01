"""Read-only provenance packaging; writes only --output, never edits old records.

Historical report hashes are deliberately not required to match edited reports.
All historical computation pins must match, and remain in the immutable old
manifest. Literal stdout and review text remove interpretive scratch dependence.
"""
import argparse
import copy
import hashlib
import json
import subprocess
from pathlib import Path


def refresh_metadata(cfg, args):
    """Prose fold only: keep all 19 computation records and original pins intact.

    One historical Stage 2 input is the report being revised. Verify its original
    pin against the preserved pre-fold bytes and embed those bytes; do not replace
    the run's historical dependency hash with the new prose hash.
    """
    sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
    old_bytes=Path(cfg['prior_manifest']).read_bytes();old=json.loads(old_bytes)
    old_digest=hashlib.sha256(old_bytes).hexdigest();checks=[];snapshots={};ok=True
    stage1_path=old['stage1']['manifest'];stage1=json.loads(Path(stage1_path).read_text())
    manifest_same=sha(stage1_path)==old['stage1']['sha256'];ok=ok and manifest_same
    for run in stage1['runs']:
        for path,expected in run['sha256'].items():
            actual=sha(path);row={'stage':1,'run':run['name'],'path':path,'expected':expected,'actual':actual,'verification_basis':'current_file','match':actual==expected}
            checks.append(row);print(json.dumps(row),flush=True);ok=ok and row['match']
    for run in old['runs']:
        for path,expected in run['sha256'].items():
            if path in cfg['historical_report_snapshots']:
                content=Path(cfg['historical_report_snapshots'][path]).read_bytes();actual=hashlib.sha256(content).hexdigest();basis='embedded_pre_fold_report_snapshot'
                snapshots[path]={'sha256':actual,'literal_text':content.decode(),'current_artifact_sha256':sha(path),'scope':'Historical input to the frozen dimensional display inventory, not the revised report. The original run dependency pin is unchanged.'}
            else:actual=sha(path);basis='current_file'
            row={'stage':2,'run':run['name'],'path':path,'expected':expected,'actual':actual,'verification_basis':basis,'match':actual==expected}
            checks.append(row);print(json.dumps(row),flush=True);ok=ok and row['match']
    protected={p:sha(p)==h for p,h in old['protected_note_sha256'].items()}
    locked={p:sha(p)==h for p,h in old['locked_tracked_file_sha256'].items()}
    head=subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip()
    locked_diff=subprocess.check_output(['git','diff',cfg['base_commit'],'--name-only','--',*cfg['locked_papers']],text=True).splitlines()
    artifact_map={p:sha(p) for p in old['artifact_sha256']}
    changed_artifacts=[p for p in artifact_map if artifact_map[p]!=old['artifact_sha256'][p]]
    unexpected_artifacts=[p for p in changed_artifacts if p not in cfg['allowed_prose_artifacts']]
    review=Path(cfg['stage2_review_source']).read_text()
    scope=review.split('Literal scope statement: *"',1)[1].split('"*',1)[0]
    counts={str(stage):sum(r['stage']==stage for r in checks) for stage in [1,2]}
    summary={'stage1_pins':counts['1'],'stage1_matching':sum(r['stage']==1 and r['match'] for r in checks),'stage2_pins':counts['2'],'stage2_matching':sum(r['stage']==2 and r['match'] for r in checks),'stage2_current_file_pins':sum(r['stage']==2 and r['verification_basis']=='current_file' for r in checks),'stage2_historical_report_input_pins':sum(r['stage']==2 and r['verification_basis']=='embedded_pre_fold_report_snapshot' for r in checks),'stage1_manifest_unchanged':manifest_same,'protected_note_checks':protected,'locked_tracked_hashes_match':all(locked.values()),'locked_diff':locked_diff,'changed_prose_artifacts':changed_artifacts,'unexpected_artifact_changes':unexpected_artifacts,'base_commit':head}
    print(json.dumps({'test':'metadata_refresh_scope',**summary}),flush=True)
    # Integrity guards only, after raw checks. No scientific target is tested.
    if not ok or not all(protected.values()) or not all(locked.values()) or locked_diff or unexpected_artifacts or not head.startswith(cfg['base_commit']) or len(stage1['runs'])!=15 or len(old['runs'])!=4:
        raise RuntimeError('Read-only refresh integrity/scope mismatch; original manifest not replaced')
    new=copy.deepcopy(old)
    new['status']='Prose-only Stage 2 REVISE fold complete; awaiting orchestrator audit. All 19 computational runs unchanged; no replay or new SCOPED CLEAR.'
    new['review_history']=old.get('review_history',[])+[old['review']]
    new['review']={'literal_verdict':'REVISE','literal_scope_statement':scope,'source_sha256':sha(cfg['stage2_review_source']),'literal_report':review,'scope':'Fresh independent Stage 2 review. Its B1-B2/N1-N9 findings are folded in prose; no subsequent clearance is asserted.'}
    new['artifact_sha256']=artifact_map
    new['review_disagreements']=['Pole adjudication closed by independent generic-k 10-component review: 14 and -16, with negative trace-source residues; the earlier 39.97/-49.98 values were wrong for this action.','Pre-arrival attribution corrected: t<r 21-26 percent is mostly near-side Gaussian causal arrival; t<r-3sigma 3.29/1.81/1.17 percent is the early nonlocal TT precursor.','S1 comparison relabeled as typed-weight identity; scalar_charge does not feed S1pair. Values confirmed independently; no code changed.']
    new['metadata_refresh']={'previous_manifest_sha256':old_digest,'previous_artifact_sha256':old['artifact_sha256'],'source_sha256':sha(__file__),'input_sha256':sha(args.input),'command':cfg['refresh_command'],'pin_verification':checks,'summary':summary,'historical_report_inputs':snapshots,'fold_disposition':cfg['fold_disposition'],'protected_note_scope':'Checklist edited and Paper4 note created before Stage2 packaging, hence different from ba1431e7; both untouched during Stage2 and this fold. No authorship inference.','preserved_sections':['runs','stage1','scope_checks','protected_note_sha256','locked_tracked_file_sha256','package_source_sha256','package_input_sha256','package_command'],'provenance_note':'25/25 original Stage2 pins verified: 24 against current immutable files, one against embedded historical Stage1-methods input. Current prose is separately hashed; historical computation pins and outputs are never rewritten.'}
    for field in new['metadata_refresh']['preserved_sections']:
        if new[field]!=old[field]:raise RuntimeError('Refresh attempted to alter preserved field '+field)
    if Path(cfg['prior_manifest']).read_bytes()!=old_bytes:raise RuntimeError('Concurrent manifest change; refresh stopped before write')
    args.output.write_text(json.dumps(new,indent=2)+'\n')


def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();cfg=json.loads(a.input.read_text())
    if cfg.get('mode')=='review_metadata_refresh':
        refresh_metadata(cfg,a);return
    sha=lambda path:hashlib.sha256(Path(path).read_bytes()).hexdigest()
    read=lambda path:json.loads(Path(path).read_text())
    old=read(cfg['stage1_manifest']);oldhash=sha(cfg['stage1_manifest']);checks=[];ok=True;count=0
    for run in old['runs']:
        pins={path:{'expected':expected,'actual':sha(path)} for path,expected in run['sha256'].items()}
        equal=all(x['expected']==x['actual'] for x in pins.values());count+=len(pins)
        row={'stage1_run':run['name'],'pins':pins,'all_match':equal};checks.append(row);print(json.dumps(row),flush=True);ok=ok and equal
    new=[]
    for folder in cfg['new_guard_logs']:
        log=Path(folder);inv=read(log/'invocation.json');outcome=read(log/'outcome.json');cmd=inv['command'];script=cmd[1];inp=cmd[cmd.index('--input')+1];result=cmd[cmd.index('--output')+1];payload=read(result)
        pins={script:sha(script),inp:sha(inp),result:sha(result),'scripts/s11c_guarded_run.py':sha('scripts/s11c_guarded_run.py')}
        agreement={'source':pins[script]==payload['source_sha256'],'input':pins[inp]==payload['input_sha256']}
        for dep,h in payload.get('dependency_sha256',{}).items():pins[dep]=sha(dep);agreement[dep]=pins[dep]==h
        samples=[json.loads(x) for x in (log/'resource-samples.jsonl').read_text().splitlines() if x.strip()]
        validation={'hash_agreement':agreement,'exit_code':outcome['exitCode'],'limits_verified':outcome['limitsVerified'],'memory_cap_bytes':inv['memoryMax'],'swap_bytes':inv['swapMax'],'wall_deadline':inv.get('wallDeadlineSeconds'),'inactivity_deadline':inv.get('inactivityDeadlineSeconds')}
        print(json.dumps({'stage2_run':log.name,**validation}),flush=True)
        ok=ok and all(agreement.values()) and outcome['exitCode']==0 and outcome['limitsVerified'] and inv['memoryMax']==2*1024**3 and inv['swapMax']==0 and inv.get('wallDeadlineSeconds') is None and inv.get('inactivityDeadlineSeconds') is None
        new.append({'name':log.name,'command':['python3','scripts/s11c_guarded_run.py','--pool',inv['pool'],'--memory-gib','2','--log-directory',folder,'--']+cmd,'sha256':pins,'validation':validation,'outcome':outcome,'effective_limits':read(log/'effective-limits.json'),'duration_validation':read(log/'duration-validation.json'),'started_utc':inv['startedUtc'],'peak_sampled_bytes':max((int(r.get('memory.peak',0)) for r in samples),default=0),'literal_stdout':(log/'stdout').read_text().splitlines(),'stdout_sha256':sha(log/'stdout'),'literal_stderr':(log/'stderr').read_text()})
    head=subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip()
    locked_diff=subprocess.check_output(['git','diff',cfg['base_commit'],'--name-only','--',*cfg['locked_papers']],text=True).splitlines()
    # Audit dependencies pin read-only locked manuscripts, checklist and corrected Stage 1 methods.
    audit=read(cfg['audit']);protection={path:sha(path) for path in cfg['protected_notes']}
    locked_hashes={}
    tracked=subprocess.check_output(['git','ls-files','-z','--',*cfg['locked_papers']]).decode().split('\0')
    for path in tracked:
        if path and Path(path).is_file():locked_hashes[path]=sha(path)
    artifacts={path:sha(path) for path in cfg['artifacts']}
    review=Path(cfg['review_source']).read_text();totals=next(r for r in audit['rows'] if r['test']=='audit_totals')
    status={'base_commit':head,'stage1_run_count':len(old['runs']),'stage1_pin_count_including_repeated_dependencies':count,'stage1_manifest_unchanged_during_package':oldhash==sha(cfg['stage1_manifest']),'locked_tracked_changes':locked_diff,'new_guarded_runs':len(new),'all_execution_provenance_checks_agree':ok,'audit_totals':totals}
    print(json.dumps({'test':'package_scope',**status}),flush=True)
    obj={'base_commit':cfg['base_commit'],'status':'Uncommitted Stage 1 record corrections plus Stage 2 computations; fresh independent review pending. No new SCOPED CLEAR verdict issued.','review':{'literal_verdict':'REVISE','source_sha256':sha(cfg['review_source']),'literal_report':review,'scope':'Historical Stage 1 review; its conditional future scoped-clear statement does not review the new Stage 2 results.'},'stage1':{'manifest':cfg['stage1_manifest'],'sha256':oldhash,'run_hash_validation':checks,'report_hash_note':'Old artifact hashes pin the pre-review reports; intentional revised report hashes are in this Stage 2 artifact map. The old manifest is not rewritten.'},'runs':new,'scope_checks':status,'protected_note_sha256':protection,'locked_tracked_file_sha256':locked_hashes,'artifact_sha256':artifacts,'package_source_sha256':sha(__file__),'package_input_sha256':sha(a.input),'package_command':cfg['package_command'],'literature_sources':cfg['literature_sources'],'review_disagreements':['Full 4D normalized massive scalar poles 14/-16, not reviewer 39.97/-49.98.','Explicit pre-arrival cuts do not reproduce an unqualified 10-14 percent; polar-plus window stability <1e-5 is not true for every direction/polarization.','Inherited dimensional record: 98 compatible equations and 3 deliberately invalid controls, not 101 successful checks.'],'scope_limits':['Three conditional companion calculations, no new live PDE/ODE or production throat evolution.','TT constraints and EH completion imposed, not derived from a supersolid.','Scalar binary coefficients use prescribed Kepler motion and parameterized compact-body sensitivities, not a joint timing likelihood.','Dimensional audit verifies encoded families plus a hashed display inventory, not semantic proof of arbitrary unparsed manuscript expressions.','R4 step10 paused and R3 blind; locked papers and protected notes untouched.','All result interpretation uses committed-relative artifacts and embedded stdout/review text, not scratch availability.']}
    a.output.write_text(json.dumps(obj,indent=2)+'\n')
    if not ok or locked_diff or not head.startswith(cfg['base_commit']) or len(old['runs'])!=15 or oldhash!=sha(cfg['stage1_manifest']):
        raise RuntimeError('Provenance/execution scope mismatch; raw report written before this validity guard')


if __name__=='__main__':main()
