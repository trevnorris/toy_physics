"""Round 1 packaging only: guarded integrity audit, then terminal-receipt seal.

No scientific imports, algebra, integration, root search or calculation replay.
The original guarded_runs array is retained byte for byte. New packaging runs
are recorded separately so the historical 942 records are never rewritten.
"""
import argparse,hashlib,json,subprocess
from datetime import datetime,timezone
from pathlib import Path
ROOT=Path('/var/projects/toy_physics');P='path_a_stage1_a1';BASE='73289231ef96283fe8917db301374f5c97aece05'
S=ROOT/'_scratch'/P/'round1_prose_revision'
OUT=ROOT/'research/pde_ledger_v3/_measurements'/f'{P}.json'
PRIOR=S/'prior'/OUT.relative_to(ROOT)
CHANGED={f'software/stage1_solver/reports/{P}{suffix}.md' for suffix in ['', '_methods','_continuum_pole','_retarded_domain']}|{f'software/stage1_solver/reports/figures/{P}.png'}
EXCLUDED={ROOT/'docs/notes'/name for name in ['path_a_gravity_vacuum_preregistration_2026-12-03.md','path_b_defect_preregistration_2026-12-02.md','paper4_stage1_preregistration_2026-12-01.md']}
NEW_RUNS=['round1_figure_labels','round1_seal_audit']
def allowed(p):
    if p.is_symlink():raise ValueError('Symlink excluded')
    r=p.resolve();r.relative_to(ROOT)
    if r in EXCLUDED:raise ValueError('Blindness exclusion')
    return p
def read(p):return json.loads(allowed(p).read_text())
def rel(p):return str(p.relative_to(ROOT))
def sha(p):
    h=hashlib.sha256()
    with allowed(p).open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def fragment(text,key):
    start=text.index('[',text.index('"'+key+'":'))
    _,end=json.JSONDecoder().raw_decode(text[start:]);return text[start:start+end]
def current_head():return subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip()
def audit():
    prior=read(PRIOR);journal=(S/'seal_audit.raw.jsonl').open('x');bad=[];changes=[]
    def emit(k,v):journal.write(json.dumps({'key':k,'value':v})+'\n');journal.flush()
    emit('prior_seal',{'sha256':sha(PRIOR),'current_HEAD':current_head(),'guarded_run_records':len(prior['guarded_runs']),'guarded_runs_verbatim_sha256':hashlib.sha256(fragment(PRIOR.read_text(),'guarded_runs').encode()).hexdigest()})
    for row in prior['artifacts']+prior.get('prior_manifest_archive',[]):
        path=ROOT/row['path'];actual=sha(path);item={'path':row['path'],'prior_sha256':row['sha256'],'current_sha256':actual,'authorized_prose_or_label_change':row['path'] in CHANGED};emit('artifact_raw',item)
        if actual!=row['sha256']:
            if row['path'] in CHANGED:
                archive=S/'prior'/row['path'];item['archived_original_sha256']=sha(archive);changes.append(item)
                if item['archived_original_sha256']!=row['sha256']:bad.append(item)
            else:bad.append(item)
    inspected=read(S/'figure_visual_inspection.json');unstage=read(S/'index_unstage_host.json')
    emit('figure_and_index_raw',{'figure':inspected,'index':unstage})
    result={'prior_artifacts_checked':len(prior['artifacts']),'original_run_records':len(prior['guarded_runs']),'authorized_changed_artifacts':changes,'unexpected_changes':bad,'scientific_recomputation_or_replay':False,'old_scientific_data_and_guard_files_unchanged':not bad,'baseline_matches':current_head()==BASE,'figure_inspection_matches':inspected['visually_inspected'] and sha(ROOT/inspected['path'])==inspected['sha256'],'index_only_reset_preserved_files':unstage['exit_code']==0 and unstage['working_file_sha256_before']==unstage['working_file_sha256_after'],'literal_round1_verdict':'REVISE','clearance_claimed':False}
    emit('integrity_assessment',result);journal.close();(S/'seal_audit.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result),flush=True)
    if bad or not all(result[k] for k in ['baseline_matches','figure_inspection_matches','index_only_reset_preserved_files']):raise RuntimeError('Packaging integrity check unresolved; original evidence preserved.')
def guard_record(name):
    folder=ROOT/'_scratch/s11c'/f'{P}_{name}';outcome=read(folder/'outcome.json');inv=read(folder/'invocation.json');effective=read(folder/'effective-limits.json');duration=read(folder/'duration-validation.json');values={'memory.current':[],'memory.peak':[],'memory.swap.current':[]}
    with (folder/'resource-samples.jsonl').open() as f:
        for line in f:
            row=json.loads(line)
            for key in values:
                if str(row.get(key,'')).isdigit():values[key].append(int(row[key]))
    record={'name':name,'role':'figure labels from saved arrays' if name=='round1_figure_labels' else 'packaging integrity audit; no science calculation','guard_directory':rel(folder),'invocation':inv,'outcome':outcome,'limitsVerified':outcome['limitsVerified'],'effective_limits':effective,'limit_validation':read(folder/'limit-validation.json'),'duration_validation':duration,'sampled_peak_bytes':max(values['memory.current'],default=None),'kernel_HWM_bytes':max(values['memory.peak'],default=None),'observed_swap_max_bytes':max(values['memory.swap.current'],default=None),'record_hashes':{p.name:sha(p) for p in sorted(folder.iterdir()) if p.is_file()},'deadlines':{'wall':None,'CPU':None,'inactivity':None},'is_Wolfram':False,'scientific_recomputation':False}
    if outcome['exitCode']!=0 or not outcome['limitsVerified'] or str(effective['memory.swap.max'])!='0' or record['observed_swap_max_bytes']!=0 or duration['actual']['RuntimeMaxUSec']!='infinity':raise RuntimeError('New packaging run resource/terminal record unresolved')
    return record
def finalize():
    prior_text=PRIOR.read_text();m=json.loads(prior_text);audit_result=read(S/'seal_audit.json')
    if audit_result['unexpected_changes'] or current_head()!=BASE:raise RuntimeError('Integrity audit/baseline unresolved')
    runs=[guard_record(n) for n in NEW_RUNS];launchers=[]
    for name in NEW_RUNS:
        d=ROOT/'_scratch'/P/'runs'/name;launchers.append({'name':name,'prelaunch':read(d/'prelaunch.json'),'completion':read(d/'completion.json')})
    # No old run or launcher record is altered; current hashes describe the new package.
    records={r['path']:dict(r) for r in m['artifacts']}
    for path in CHANGED:records[path]={'path':path,'sha256':sha(ROOT/path),'bytes':(ROOT/path).stat().st_size}
    additions=set(p for p in S.rglob('*') if p.is_file())
    additions.update([Path(__file__).resolve(),ROOT/'software/stage1_solver/tools'/f'{P}_round1_figure.py'])
    for name in NEW_RUNS:
        for folder in [ROOT/'_scratch/s11c'/f'{P}_{name}',ROOT/'_scratch'/P/'runs'/name]:additions.update(p for p in folder.rglob('*') if p.is_file())
    for p in sorted(additions):records[rel(p)]={'path':rel(p),'sha256':sha(p),'bytes':p.stat().st_size}
    m['artifacts']=sorted(records.values(),key=lambda r:r['path']);m['artifact_count']=len(m['artifacts']);m['sealed_utc']=datetime.now(timezone.utc).isoformat()
    m['revision_guarded_runs']=runs;m['revision_launchers']=launchers
    m['revision_run_summary']={'historical_records_preserved':942,'new_packaging_runs':2,'combined_run_records':944,'new_scientific_runs':0,'new_runs_exit_zero':2,'new_runs_limitsVerified':2,'new_runs_swap_bytes':0,'no_deadlines_requested':True}
    m['round1_revision']={'literal_verdict':'REVISE','verdict_source':'User-provided Round 1 independent review findings','clearance_claimed':False,'new_review_launched':False,'requested_findings_addressed':['B1','B2','N1','N2','N3','N4','N5'],'changes':'Only prose, Panel B/E labels, index unstaging and packaging; scientific data and 942 historical guard records unchanged.','prior_sealed_manifest':{'path':rel(PRIOR),'sha256':sha(PRIOR)},'integrity_audit':rel(S/'seal_audit.json'),'original_guarded_runs_verbatim_sha256':hashlib.sha256(fragment(prior_text,'guarded_runs').encode()).hexdigest(),'B1':'All 30 upper-half-plane reference roots remain unresolved candidate growing modes: full_H_uncertainty=+inf and finite_H_error=+inf for every root.','B2':'P1 converges toward d approximately0.0042; P2 is power-UV-sensitive and does not converge. Its quoted boundary is specific to PV(160,320).','N1':'The 44 physical pole records count conjugate pairs and the massless R2a/R2b3 rescaled duplicates.','N2':'Static minimal-scalar profiles and the epsilon0.01 counts coexist with physical-sheet spin-0 growing modes.','N3':'Saved contour-endpoint and uniform-bound verification completions disclosed; no verifier replay.','N4':'missing_local_coordinate_records is a bookkeeping label; certificates exist under reused_certificates.','N5':rel(S/'index_unstage_host.json')}
    m['prior_figure_visual_inspection']=m['figure_visual_inspection'];m['figure_visual_inspection']=read(S/'figure_visual_inspection.json')
    text=json.dumps(m,indent=2)+'\n'
    if fragment(text,'guarded_runs')!=fragment(prior_text,'guarded_runs'):raise RuntimeError('Original 942-record array changed bytes')
    # Recheck every immutable and revised artifact before replacing the manifest.
    for row in m['artifacts']+m.get('prior_manifest_archive',[]):
        if sha(ROOT/row['path'])!=row['sha256']:raise RuntimeError('Artifact changed during re-seal: '+row['path'])
    if current_head()!=BASE:raise RuntimeError('Baseline changed before write')
    OUT.write_text(text);digest=sha(OUT)
    for side in [OUT.with_suffix('.sha256'),Path(str(OUT)+'.sha256')]:side.write_text(digest+'  '+OUT.name+'\n')
    print(json.dumps({'manifest_sha256':digest,'artifact_count':m['artifact_count'],'original_942_run_records_preserved_verbatim':True,'packaging_runs_added':len(runs),'scientific_runs_added':0,'literal_round1_verdict':'REVISE','clearance_claimed':False}),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['audit','finalize']);a=p.parse_args();audit() if a.mode=='audit' else finalize()
