"""Explicit Pass 6 inventory and selectors; no physics executed."""
import json
P='calculations/option_b/pass6/'
STATUS='author-written post-baseline Pass 6 supplement; awaiting final inspection'

def inventory(root,control,add_file):
 A=P+'analytics/';O=P+'optics/';M=P+'monopole/'
 control('P6-pole','positive-energy pole grading; full-resolvent and sparse midpoint',[O+'pole_resolvent.py'],[O+'pole_config.json'],[O+'pole_results.json'],[],'pass4_completed',documents=[O+'METHODS.md',O+'RESULTS.md'])
 control('P6-rest-offset','instrumented fixed-operator rest-offset evolutions',[M+'rest_offset_divergence.py','calculations/option_b/pass4/attachment/attachment_null_split.py','evidence/software/stage1_solver/tools/mouth_torsion_power.py'],[M+'rest_offset_config.json'],[M+'rest_offset_results.json'],['evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_monopole.json','evidence/software/stage1_solver/tools/charge_light_stage2_monopole.py'],'pass6_monopole',documents=[M+'METHODS.md',M+'RESULTS.md'])
 control('P6-branch-attribution','Fourier decomposition of preserved closed-loop final velocity; no evolution',[M+'closed_loop_branch_divergence.py','evidence/software/stage1_solver/tools/mouth_torsion_power.py'],[],[M+'closed_loop_branch_results.json'],[M+'closed_loop_velocity.json'],'completed_marker',documents=[M+'METHODS.md',M+'RESULTS.md'])
 add_file(M+'closed_loop_velocity.json','input','P6-branch-attribution')
 add_file(M+'export_closed_loop_velocity.py','archival source','P6-branch-attribution')
 c=json.loads((root/(A+'reduction_config.json')).read_text())
 inputs=[c['prior_analytics'],c['prior_constants'],c['pole_results']]+c['zero_results']
 control('P6-reduction','stored-result linear extrapolation and analytic calibration conversion',[A+'reduce_results.py'],[A+'reduction_config.json'],[A+'reduction_results.json'],inputs,'completed_marker',documents=[A+'FORMULAE.md',A+'RESULTS.md'])
 control('P6-paired-CAS','31 new paired author-written algebra identities',[A+x for x in ['verify_sympy.py','verify_wolfram.wl','run_verification.py']],[A+'verification_config.json'],[A+x for x in ['sympy_results.json','wolfram_results.json','verification_summary.json']],[],'cas31',documents=[A+'FORMULAE.md',A+'DOMAIN_CORRECTION.md'])
 for n in ['verify_sympy.py','verify_wolfram.wl','run_verification.py','verification_config.json','sympy_results.json','wolfram_results.json','verification_summary.json']:
  add_file(A+'domain_assumption_control/'+n,'archived diagnostic','P6-CAS-domain-control')
 for n in ['pass6_provenance.py',P+'README.md']:add_file(n,'source' if n.endswith('.py') else 'documentation','P6-authoring')
 return [O+'pole_resolvent.py',M+'rest_offset_divergence.py',M+'closed_loop_branch_divergence.py',M+'export_closed_loop_velocity.py']+[A+x for x in ['reduce_results.py','verify_sympy.py','verify_wolfram.wl','run_verification.py']]

def numbers(root):
 man=json.loads((root/'OPTION_B_MANIFEST.json').read_text());cs={c['id']:c for c in man['controls']};out=[]
 def add(key,path,sel,unit,stat,kind,cid,limit,fmt='.5g'):
  c=cs[cid];out.append(dict(id='p6-'+key.replace('_','-'),source=path,selector=sel,units=unit,preparation=c['kind'],statistic_window=stat,kind=kind,format=fmt,limitation=limit,evidence_scope='post-baseline author supplement',review_status=STATUS,supplement_manifest='OPTION_B_MANIFEST.json',producing_sources=c['sources'],configurations=c['configurations'],input_paths=c['inputs']))
 path=P+'analytics/reduction_results.json';d=json.loads((root/path).read_text())
 for key,v in d['values'].items():add('an-'+key,path,'/values/'+key+'/full_precision_literal',v['units'],v['statistic_window'],v['kind'],'P6-reduction',v['limitation'],fmt='.4f' if key.endswith('_intercept') else '.5g')
 path=P+'optics/pole_results.json';d=json.loads((root/path).read_text())
 for name,c in d['cases'].items():
  for field in ['ell','n_ramp','gamma_theory','near_carrier_modes_3gamma','recurrence_estimate_from_maximum_gap','minimum_eigenvalue','inverse_relative_antisymmetry']:
   add(name+'-'+field,path,'/cases/'+name+'/'+field,'guide length' if field=='ell' else 'inverse guide time' if field=='gamma_theory' else 'guide time' if field.startswith('recurrence') else 'native diagnostic','declared mesh and full eigenspectrum','numerical preparation/diagnostic','P6-pole','Finite domain and mesh; gap-based recurrence estimate is not an earliest-recurrence bound.')
  for j,f in enumerate(c['fits']):
   for field in ['gamma_measured','gamma_ratio','rms_log_residual']:
    add(name+'-fit'+str(j)+'-'+field,path,'/cases/'+name+'/fits/'+str(j)+'/'+field,'inverse guide time' if field=='gamma_measured' else '1',str(f['window_time'])+'; free-intercept log-survival fit','fitted amplitude rate','P6-pole','Coherent conservative transfer before recurrence, not destruction of Hamiltonian energy.')
  for j,m in enumerate(c['midpoint']):
   for field in ['dt','max_absolute_energy_error','max_survival_difference']:
    add(name+'-mid'+str(j)+'-'+field,path,'/cases/'+name+'/midpoint/'+str(j)+'/'+field,'guide time' if field=='dt' else '1','maximum over '+str(len(m['rows']))+' samples through '+str(m['rows'][-1]['t']),'midpoint diagnostic','P6-pole','Independent sparse midpoint compared with the full-spectrum Cayley phase.')
 path=P+'monopole/rest_offset_results.json';d=json.loads((root/path).read_text())
 for i,r in enumerate(d['pass6_diagnostics']):
  if r['test']=='lattice_gap':
   for field in ['optical_minimum_omega','acoustic_maximum_omega','drive_omega','gap_over_drive','max_acoustic_edge_divergence','max_acoustic_relative_edge_divergence']:
    add('lattice-'+field,path,f'/pass6_diagnostics/{i}/'+field,'1' if 'over' in field or 'relative' in field else 'native lattice units','all 32^3 Fourier wavevectors','eigenproblem diagnostic','P6-rest-offset',r['scope'],fmt='.3f' if field=='optical_minimum_omega' else '.5g')
  if r['test']=='normalized_divergence':
   for field in ['transverse_energy_speed_scale','post_E_transverse','raw_divergence_l2','null_divergence_l2','raw_divergence_normalized','null_divergence_normalized']:
    add(r['protocol']+'-'+field,path,f'/pass6_diagnostics/{i}/'+field,'1' if field.endswith('normalized') else 'native lattice units',str(r['window'])+'; '+str(r['samples'])+' post-drive samples; trapezoidal means','diagnostic normalization','P6-rest-offset',r['definition'])
   for key,sel in [('samples','samples'),('window_start','window/0'),('window_end','window/1')]:
    add(r['protocol']+'-'+key,path,f'/pass6_diagnostics/{i}/'+sel,'count' if key=='samples' else 'lattice time','actual sampled post-drive window','preparation','P6-rest-offset',r['definition'])
  if r['test']=='baseline_comparison':
   add('rest-baseline-rows',path,f'/pass6_diagnostics/{i}/baseline_rows','row count','all baseline rows','inventory','P6-rest-offset','Includes setup, static, sample and summary rows.')
   add('rest-baseline-maxdiff',path,f'/pass6_diagnostics/{i}/maximum_absolute_discrepancy','native units of each baseline field','all numeric fields of '+str(r['baseline_rows'])+' matching rows','implementation comparison','P6-rest-offset','Descriptive comparison, not a target assertion or independent scientific review.')
 path=P+'monopole/closed_loop_branch_results.json';d=json.loads((root/path).read_text())
 for name,r in d['branches'].items():
  for field in ['divergence_l2','ratio_to_full_divergence','kinetic_energy']:
   add('branch-'+name+'-'+field,path,'/branches/'+name+'/'+field,'1' if field.startswith('ratio') else 'native lattice units','final sample t='+str(d['time']),'saved-state Fourier projection','P6-branch-attribution',d['limitation'])
 return out

def extend(root,claims):
 ns=numbers(root);man=json.loads((root/'OPTION_B_MANIFEST.json').read_text());cs={c['id']:c for c in man['controls']}
 groups=[
 ('C39','sec:interface; tab:absorption; app:opticalbudget','Zero-width extrapolations support both zero- and pole-layer amplitude rates within one percent at the finest ramp mesh.',['P6-pole','P6-reduction','P6-paired-CAS'],'Same sharp mode at r=0.30; three widths, full conservative spectrum and independent midpoint; first predeclared window.','Three-width unweighted linear extrapolation is a leading-order diagnostic, not a rigorous error bound; continuum absorption requires an order of limits.'),
 ('C40','sec:interface; sec:targets; tab:interfacewall; tab:targets','Positive-energy pole grading has the same symmetric-profile low-frequency scalings and a larger attenuation coefficient at equal densities; changing the calibration to widen a TeV linear interface drives the geometry below Planck scale.',['P6-reduction','P6-paired-CAS'],'Local isotropic reference law; passive limiting absorption, simple pole, isolated sharp-mode flux; fixed dimensionless geometry and physical-photon identification.','Closure is restricted to the tested live-field class and symmetric profiles. Nonnegative potential permits null directions. Sub-Planck extrapolations are consistency failures, not resolved physical lengths.'),
 ('C41','sec:transport; app:numerics; tab:nullsplit','Rest offsets preserve the frozen diagnostics while their raw and null divergences separate; the sampled optical gap does not alone assign raw lattice divergence to optical modes.',['P6-rest-offset','P6-branch-attribution'],'Frozen 32^3 coefficients and full direct-coordinate evolutions; diagnostic Fourier projectors only; documented closed-loop final velocity.','Raw finite-wavevector acoustic and optical contributions differ from persistent longitudinal bare-null error. Final-state branch norms are not a time-mean decomposition and need not add.')]
 for cid,section,text,ids,assume,limit in groups:
  sources=sorted({p for i in ids for p in cs[i]['sources']});configs=sorted({p for i in ids for p in cs[i]['configurations']})
  ev=[dict(path=n['source'],selector=n['selector']) for n in ns if set(n['producing_sources'])&set(sources)]
  if 'P6-paired-CAS' in ids:ev.append(dict(path=P+'analytics/verification_summary.json',selector='/checks'))
  claims.append(dict(id=cid,manuscript_section=section,claim=text,kind='author-written post-baseline analytic/numerical control',assumptions=assume,reports=[dict(path='PASS6_RESPONSE.md',section='Findings and qualifications'),dict(path=P+'README.md',section='Scope')],evidence=ev,producing_sources=sources,configurations=configs,scientific_limitation=limit,evidence_scope='separate post-baseline author supplement',review_status=STATUS,supplement_controls=ids,supplement_manifest='OPTION_B_MANIFEST.json'))
