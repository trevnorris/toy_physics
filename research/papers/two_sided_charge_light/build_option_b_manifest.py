#!/usr/bin/env python3
"""Enumerate/hash the author supplement; never import or execute a solver.

The frozen SOURCE_MANIFEST is not altered. This inventory is an explicit list,
not a recursive directory capture, so temporary/checkpoint artifacts stay out.
"""
import argparse
import hashlib
import json
from pathlib import Path

BASELINE='3b9e18415017f3dcdee0f21771ab17ce8290fef8'
STATUS='author-written post-baseline supplement controls; not yet independently reviewed'
B='calculations/option_b/'
P4=B+'pass4/'
P5=B+'pass5/'


def build(root):
    controls=[]; files={};missing=[];incomplete=[];hash_errors=[];pending=[]
    def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
    def add_file(path,role,control,sources=(),configs=(),inputs=()):
        p=root/path;p.resolve().relative_to(root)
        if not p.is_file():
            if path not in missing:missing.append(path)
            return
        if path not in files:files[path]={'path':path,'sha256':sha(p),'bytes':p.stat().st_size,'role':role,'controls':[],'producing_sources':[],'configurations':[],'input_paths':[]}
        f=files[path]
        for field,items in [('controls',[control]),('producing_sources',sources),('configurations',configs),('input_paths',inputs)]:
            for item in items:
                if item not in f[field]:f[field].append(item)
    def control(cid,kind,sources,configs,results,inputs=(),status_test='rows',documents=()):
        c={'id':cid,'kind':kind,'status':'completed','review_status':STATUS,'sources':sources,'configurations':configs,'results':results,'inputs':list(inputs),'recorded_hash_links':[]}
        for role,paths in [('source',sources),('configuration',configs),('result',results),('documentation',list(documents))]:
            for path in paths:add_file(path,role,cid,sources if role=='result' else [],configs if role=='result' else [],inputs if role=='result' else [])
        known={sha(root/p):p for p in sources+configs+list(inputs) if (root/p).is_file()}
        for path in inputs:
            if not (root/path).is_file():missing.append(path)
        for path in results:
            p=root/path
            if not p.is_file():c['status']='missing';continue
            try:d=json.loads(p.read_text())
            except json.JSONDecodeError:
                c['status']='incomplete';c.setdefault('unreadable_results',[]).append(path);continue
            done=True
            if status_test=='rows':done=bool(d.get('rows')) and d['rows'][-1].get('test')=='completed'
            elif status_test=='em':done=d.get('status')=='completed' and sum(r.get('test')=='completed' for r in d.get('rows',[]))==1
            elif status_test=='optics_summary':done=not d.get('incomplete_runs') and d.get('run_inventory',{}).get('completed_total')==16
            elif status_test=='analytics':done=len(d.get('values',{}))==42
            elif status_test=='execution':done=len(d.get('records',[]))==4 and not d.get('problems')
            elif status_test=='cas':done=(len(d.get('checks',[]))==116 and not d.get('unresolved')) if 'checks' in d else len(d.get('rows',[]))==116
            elif status_test=='cas31':done=(len(d.get('checks',[]))==31 and not d.get('unresolved')) if 'checks' in d else len(d.get('rows',[]))==31
            elif status_test=='pass6_monopole':done=bool(d.get('pass6_diagnostics')) and d['pass6_diagnostics'][-1].get('test')=='completed'
            elif status_test=='cas27':done=(len(d.get('checks',[]))==27 and not d.get('unresolved')) if 'checks' in d else len(d.get('rows',[]))==27
            elif status_test=='pass5_completed':done=d.get('status')=='completed'
            elif status_test=='cas40':done=(len(d.get('checks',[]))==40 and not d.get('unresolved')) if 'checks' in d else len(d.get('rows',[]))==40
            elif status_test=='pass4_analytics':done=d.get('schema')=='paper2-pass4-analytic-result-v1' and len(d.get('values',{}))==30
            elif status_test=='pass4_completed':done=d.get('status')=='completed' and not d.get('missing') and all(v.get('status')=='completed' for v in d.get('cases',{}).values() if isinstance(v,dict) and 'status' in v)
            elif status_test=='completed_marker':done=d.get('status')=='completed' or (bool(d.get('rows')) and d['rows'][-1].get('test')=='completed')
            if not done:c['status']='incomplete'
            candidates={k:v for k,v in d.items() if k in ['source_sha256','config_sha256','input_sha256','inputs_sha256','sources']}
            candidates.update(d.get('post_baseline_provenance',{}))
            candidates.update(d.get('pass4_provenance',{}))
            # The binary wrapper preserves the underlying modal producer's
            # provenance and adds its own source/config/dependency hashes.
            # Keep both layers; neither may silently replace the other.
            for key,value in d.get('binary_provenance',{}).items():
                candidates['binary_provenance/'+key]=value
            if cid.startswith('P4-'):
                candidates.update({k:v for k,v in d.get('provenance',{}).items() if k.endswith('sha256') and k!='original_executed_source_sha256'})
                if cid.startswith('P4-attachment-') and not d.get('config',{}).get('instrumentation',{}).get('recovered_A'):
                    candidates['provenance/original_executed_source_sha256']=d.get('provenance',{}).get('original_executed_source_sha256')
                for key,item in d.get('cases',{}).items():
                    for field in ['source_result_sha256','uniform_sha256']:
                        if field in item:candidates['cases/'+key+'/'+field]=item[field]
                for i,item in enumerate(d.get('provenance',{}).get('inputs',[])):
                    candidates['provenance/inputs/'+str(i)]={item['path']:item['sha256']}
                if isinstance(d.get('inputs'),dict):
                    for key,item in d['inputs'].items():
                        if isinstance(item,dict) and 'sha256' in item:candidates['inputs/'+key]=item['sha256']
            for label,val in candidates.items():
                vals=val.items() if isinstance(val,dict) else [(label,val)]
                for key,h in vals:
                    if not isinstance(h,str) or len(h)!=64 or any(x not in '0123456789abcdefABCDEF' for x in h):continue
                    link={'result':path,'recorded_field':label+'/'+key if isinstance(val,dict) else label,'sha256':h,'matching_input_path':known.get(h)}
                    c['recorded_hash_links'].append(link)
                    # Inputs from a full frozen manifest may exceed this control's direct list.
                    if key.startswith('evidence/') and (root/key).is_file():
                        link['matching_input_path']=key
                        if sha(root/key)!=h:hash_errors.append(link)
                    elif h not in known:hash_errors.append(link)
            if cid.startswith('P4-attachment-') and d.get('config',{}).get('instrumentation',{}).get('recovered_A'):
                checks=json.loads((root/d['config']['instrumentation']['baseline_result']).read_text())
                h=hashlib.sha256(checks['recovered_A_source_snapshot'].encode()).hexdigest()
                link={'result':path,'recorded_field':'provenance/original_executed_source_sha256','sha256':d.get('provenance',{}).get('original_executed_source_sha256'),'matching_input_path':d['config']['instrumentation']['baseline_result'],'embedded_selector':'/recovered_A_source_snapshot'}
                c['recorded_hash_links'].append(link)
                if h!=link['sha256'] or h!=checks['recovered_A_source_sha256']:hash_errors.append(link)
        if c['status']!='completed':incomplete.append(cid)
        controls.append(c)
    execution_path=B+'em/EXECUTION_STATUS.json'
    execution=json.loads((root/execution_path).read_text()) if (root/execution_path).is_file() else {'records':[]}
    execution_rows={r['name']:(i,r) for i,r in enumerate(execution['records'])}
    for stem in ['e1_L64','e2_L64','e1_L96','e1_L128']:
        cfg=B+'em/'+stem+'_config.json';d=json.loads((root/cfg).read_text());inputs=[d['baseline_configuration']]
        if d.get('frozen_comparison'):inputs.append(d['frozen_comparison'])
        control('B1-'+stem,'new standard-Maxwell PDE/body control',[B+'em_maxwell_crosscheck.py'],[cfg],[B+'em/'+stem+'_results.json'],inputs,'em')
        c=controls[-1];c['numerical_status']=c['status'];c['process_status']='execution provenance not yet available'
        if stem in execution_rows:
            i,er=execution_rows[stem];c['process_status']=er['process_status'];c['guard_child_outcome']=er['guard_child_outcome'];c['guard_outer_outcome']=er['guard_outer_outcome'];c['observed_outer_launcher']=er['observed_outer_launcher'];c['process_provenance']={'path':execution_path,'selector':f'/records/{i}'}
    eminputs=[B+'em/'+s+'_results.json' for s in ['e1_L64','e2_L64','e1_L96','e1_L128']]
    control('B1-execution-status','archival runtime disposition, not a solver or standalone rebuild',[B+'em/build_execution_status.py'],[B+'em/execution_status_config.json'],[execution_path],eminputs,'execution')
    eminputs=eminputs+[execution_path]
    control('B1-reduction','stored-trajectory reduction',[B+'em/summarize_em.py'],[B+'em/summary_config.json'],[B+'em/summary_results.json'],eminputs,'data', [B+'em/README.md',B+'em/SELECTORS.md',B+'em/RESULTS.md'])
    for shape in ['uniform','thin']:
        stem='sharp_coarse_'+shape
        control('B2-'+stem,'new third-mesh sharp PDE control',[B+'sharp_coarse_control.py',B+'optics/sharp_solver_archived.py'],[B+'optics/configs/'+stem+'.json'],[B+'optics/results/'+stem+'.json'],[], 'rows')
    for width in [32,16,8,4,0]:
        for shape in ['uniform','thin']:
            stem=f'width_{width}_{shape}'
            control('B2-'+stem,'new fixed-stencil width PDE control',[B+'graded_width_sweep.py'],[B+'optics/configs/'+stem+'.json'],[B+'optics/results/'+stem+'.json'],[],'rows')
    ocfg=B+'optics/summary_config.json';oi=list(json.loads((root/ocfg).read_text())['runs'].values())
    control('B2-reduction','stored-output three-mesh and width reduction',[B+'optics/summarize_optics.py'],[ocfg],[B+'optics/summary_results.json'],oi,'optics_summary',[B+'optics/README.md',B+'optics/RESULTS.md'])
    acfg=B+'analytics/analytic_config.json';ai=list(json.loads((root/acfg).read_text())['frozen_inputs'].values())
    control('analytic-supplement','analytic arithmetic and one scalar dispersion root',[B+'analytics/analytic_reductions.py'],[acfg],[B+'analytics/analytic_results.json'],ai,'analytics',[B+'analytics/README.md',B+'analytics/FORMULAE.md'])
    fcfg=B+'frozen_diagnostics_config.json';fd=json.loads((root/fcfg).read_text());fi=[fd[k] for k in ['summary','turnon','stage1']]
    control('frozen-diagnostics','frozen saved-data reduction',[B+'frozen_diagnostics.py'],[fcfg],[B+'frozen_diagnostics_results.json'],fi,'data')
    control('paired-CAS','author-written symbolic verification',['calculations/verify_sympy.py','calculations/verify_wolfram.wl','calculations/run_verification.py'],['calculations/verification_config.json'],['calculations/sympy_results.json','calculations/wolfram_results.json','calculations/verification_summary.json'],[],'cas')
    # Pass 4 is a new layer; neither the 116 earlier identities nor any earlier
    # evolution is silently replaced. Derive input closure from explicit configs.
    def config_relative(cfg,value):
        return str(((root/cfg).parent/value).resolve().relative_to(root))
    for stem in ['A_open_transfer','B_closed_loop','C_mismatch_01']:
        cfg=P4+'attachment/'+stem+'_config.json';spec=json.loads((root/cfg).read_text())['instrumentation']
        control('P4-attachment-'+stem,'new instrumented attachment evolution; no historical states were available',
                [P4+'attachment/attachment_null_split.py',spec['baseline_source'],spec['projector_source'],'evidence/software/stage1_solver/tools/mouth_torsion_power.py'],
                [cfg,spec['baseline_config']],[P4+'attachment/'+stem+'_results.json'],[spec['baseline_result']],'rows',
                [P4+'attachment/README.md',P4+'attachment/SOURCE_AUDIT.md',P4+'attachment/RESULTS.md'])
    for level in ['coarse','refine']:
        cfg=P4+'optics/configs/sharp_'+level+'_thick.json'
        archived=config_relative(cfg,json.loads((root/cfg).read_text())['archived_source'])
        control('P4-sharp-'+level+'-thick','new sharp-interface thickening PDE control',
                [P4+'optics/run_sharp_thick.py',archived],[cfg],[P4+'optics/results/sharp_'+level+'_thick.json'],[],'rows')
    mcfg=P4+'optics/configs/modal_uniform.json'
    mi=[config_relative(mcfg,c['prior_output']) for c in json.loads((root/mcfg).read_text())['cases']]
    modal=P4+'optics/results/modal_uniform_results.json'
    control('P4-modal-uniform','new modal/eigenproblem and exact uniform linear evolution diagnostic',
            [P4+'optics/modal_uniform.py',P4+'optics/optics_diagnostics.py'],[mcfg],[modal],mi,'pass4_completed')
    pcfg=P4+'optics/configs/packet_spectral_reference.json'
    pi=[config_relative(pcfg,c['uniform_output']) for c in json.loads((root/pcfg).read_text())['cases']]
    spectral=P4+'optics/results/packet_spectral_reference.json'
    control('P4-packet-spectral-reference','new eigenproblem/root/quadrature packet reference; archival result only',
            [P4+'optics/packet_spectral_reference.py',P4+'optics/optics_diagnostics.py'],[pcfg],[spectral],pi,'pass4_completed')
    profile=P4+'optics/results/modal_profile_summary.json'
    control('P4-modal-profile-reduction','stored modal-profile scalar reduction',
            [P4+'optics/reduce_modal_profiles.py'],[],[profile],[modal],'pass4_completed')
    scfg=P4+'optics/configs/summary.json';sd=json.loads((root/scfg).read_text())
    si=[config_relative(scfg,p) for p in list(sd['sharp_runs'].values())+list(sd['uniform_widths'].values())+[sd['modal'],sd['spectral']]]
    optical_summary=P4+'optics/results/summary_results.json'
    control('P4-optics-reduction','stored-output uniform-width and three-mesh optical reduction',
            [P4+'optics/summarize_pass4_optics.py'],[scfg],[optical_summary],si,'pass4_completed',
            [P4+'optics/README.md',P4+'optics/FEASIBILITY.md',P4+'optics/RESULTS.md'])
    ac4=P4+'analytics/analytic_config.json';ad=json.loads((root/ac4).read_text())
    ai4=[ad[k] for k in ['guide_config','turnon_config','frozen_diagnostics','prior_analytic_config']]+ad['uniform_results']
    control('P4-analytic-supplement','new analytic/root benchmark and frozen-output arithmetic; archival result only',
            [P4+'analytics/analytic_reductions.py'],[ac4],[P4+'analytics/analytic_results.json'],ai4,'pass4_analytics',
            [P4+'analytics/'+name for name in ['README.md','FORMULAE.md','RESULTS.md','LITERATURE_NOTES.md','references_additions.bib']])
    control('P4-paired-CAS','40 additional author-written symbolic identities; separate from the preceding 116',
            [P4+'analytics/'+name for name in ['verify_sympy.py','verify_wolfram.wl','run_verification.py']],
            [P4+'analytics/verification_config.json'],[P4+'analytics/'+name for name in ['sympy_results.json','wolfram_results.json','verification_summary.json']],[],'cas40')
    # A required author choice is never inferred from absent/present outputs.
    decision_path=P4+'FACE_CONTROL_DECISION.json'
    if (root/decision_path).is_file():
        decision=json.loads((root/decision_path).read_text())
        add_file(decision_path,'documentation','P4-face-author-disposition')
    else:decision={'id':'P4-face-assignment','status':'awaiting_author_decision','required':True,'reason':'Binary face-assignment control changes directional averaging; the required author choice has not been recorded.'}
    allowed_dispositions={'deferred_by_author','declined_by_author'}
    resolved=(decision.get('status') in allowed_dispositions and bool(decision.get('author_instruction')) and bool(decision.get('reason')))
    face_sources=[];face_reductions=[]
    if decision.get('status') in {'completed','authorized_pending_execution'} and decision.get('author_instruction') and decision.get('reason') and decision.get('controls'):
        resolved=True
        for item in decision['controls']:
            if not item['id'].startswith('P4-face-'):raise ValueError('Face-disposition control IDs must start P4-face-')
            if not all(item.get(key) for key in ['sources','results']) or 'configurations' not in item:raise ValueError('Face control needs explicit source/config/result inventory')
            marker=item.get('status_test','completed_marker')
            if marker not in {'completed_marker','pass4_completed'}:raise ValueError('Unrecognized face-result completion test')
            control(item['id'],item.get('kind','author-authorized binary phase-assignment diagnostic; separate constitutive control'),item['sources'],item['configurations'],item['results'],item.get('inputs',[]),marker,item.get('documents',[]))
            if 'stored_data_reduction' in item:
                face_reductions.append(item['stored_data_reduction'])
            else:face_sources.extend(item['sources'])
            resolved=resolved and controls[-1]['status']=='completed'
        # Execution completion is a measured result disposition, not another
        # inferred author approval or independent scientific-review verdict.
        decision={**decision,'execution_status':'completed' if resolved else 'incomplete',
                  'execution_completion_basis':'All explicitly declared control outputs have their required completion marker; producing/input hashes are checked separately.'}
    elif decision.get('status')=='authorized_pending_execution':
        decision={**decision,'execution_status':'pending_explicit_inventory'}
    if not resolved:pending.append(decision)
    from pass5_provenance import inventory as pass5_inventory
    pass5_never=pass5_inventory(root,control,add_file)
    from pass6_provenance import inventory as pass6_inventory
    pass6_never=pass6_inventory(root,control,add_file)
    for path,role in [(B+'README.md','documentation'),(B+'optics/run_width_campaign.py','source'),(B+'optics/width_campaign_config.json','configuration'),('supplement_selections.py','source'),('supplement_claims.py','source'),('build_option_b_manifest.py','source')]:add_file(path,role,'supplement-authoring')
    reduction_specs=[{'script':B+'em/summarize_em.py','input':B+'em/summary_config.json','output':B+'em/summary_results.json','arguments':[]},{'script':B+'optics/summarize_optics.py','input':ocfg,'output':B+'optics/summary_results.json','arguments':['--require-complete']},{'script':B+'frozen_diagnostics.py','input':fcfg,'output':B+'frozen_diagnostics_results.json','arguments':[]}]
    reduction_specs += [
        {'script':P4+'optics/reduce_modal_profiles.py','input':modal,'output':profile,'arguments':[]},
        {'script':P4+'optics/summarize_pass4_optics.py','input':scfg,'output':optical_summary,'arguments':[]}]
    reduction_specs += face_reductions
    for spec in reduction_specs:spec['deterministic_outputs']=[spec['output']]
    never=[B+'em/build_execution_status.py',B+'em_maxwell_crosscheck.py',B+'graded_width_sweep.py',B+'sharp_coarse_control.py',B+'optics/sharp_solver_archived.py',B+'optics/run_width_campaign.py',B+'analytics/analytic_reductions.py','calculations/run_verification.py','calculations/verify_sympy.py','calculations/verify_wolfram.wl']
    never += [P4+name for name in ['attachment/attachment_null_split.py','optics/run_sharp_thick.py','optics/modal_uniform.py','optics/packet_spectral_reference.py','optics/optics_diagnostics.py','analytics/analytic_reductions.py','analytics/run_verification.py','analytics/verify_sympy.py','analytics/verify_wolfram.wl']]
    never=sorted(set(never+face_sources+pass5_never+pass6_never))
    return {'schema':'paper2-option-b-manifest-v1','baseline_commit':BASELINE,'status':STATUS,'completion_basis':'Status records the stored-result completion marker and declared inventory. It is not an inference about independent review or runtime exit disposition; see REVIEW_STATUS.md for any author-accepted metadata exception.', 'scientific_scope':'Frozen evidence remains in SOURCE_MANIFEST.json. This separately enumerated supplement is not part of that reviewed checkpoint. Hash/coverage checks do not constitute scientific review.','files':sorted(files.values(),key=lambda x:x['path']),'controls':controls,'missing_files':sorted(set(missing)),'incomplete_controls':incomplete,'pending_author_controls':pending,'author_dispositions':[decision] if (root/decision_path).is_file() else [],'symbolic_layers':[{'control':'paired-CAS','declared_checks':116},{'control':'P4-paired-CAS','declared_checks':40},{'control':'P5-paired-CAS','declared_checks':27},{'control':'P6-paired-CAS','declared_checks':31}],'process_status_records':[{'name':r['name'],'process_status':r['process_status'],'guard_child_outcome':r['guard_child_outcome'],'guard_outer_outcome':r['guard_outer_outcome'],'observed_outer_launcher':r['observed_outer_launcher']} for r in execution['records']],'unmatched_recorded_hashes':hash_errors,'reproduction':{'saved_data_only':reduction_specs,'never_execute':never,'analytic_result_policy':'Use serialized analytic results; standalone build does not recompute PDE/ODE evolution, modal spectra, matching roots, continuum quadrature or CAS.'}}


def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();r=build(a.input.resolve());a.output.write_text(json.dumps(r,indent=2)+'\n');print(json.dumps({'files':len(r['files']),'controls':len(r['controls']),'missing':r['missing_files'],'incomplete':r['incomplete_controls'],'pending_author_controls':r['pending_author_controls'],'unmatched_hashes':r['unmatched_recorded_hashes']}),flush=True)
    if r['missing_files'] or r['incomplete_controls'] or r['unmatched_recorded_hashes'] or r['pending_author_controls']:raise RuntimeError('Supplement inventory, producing hash or required author disposition is incomplete; raw manifest was written')
if __name__=='__main__':main()
