"""Explicit Pass 5 inventory, scalar declarations and claim map; no physics."""
import json
P='calculations/option_b/pass5/'
STATUS='author-written post-baseline supplement controls; not yet independently reviewed'

def inventory(root,control,add_file):
 O=P+'optics/';A=P+'analytics/'
 for tag,cfg in [('stiffness','control_config'),('probe','resolvent_probe_config'),('wide','resolvent_wide_config'),('thin','resolvent_thin_config')]:
  script='fixed_k_control.py' if tag=='stiffness' else 'fixed_k_resolvent.py';result='fixed_k_results.json' if tag=='stiffness' else 'resolvent_'+tag+'_results.json'
  control('P5-fixed-k-'+tag,'finite-volume conservative evolution/eigensum; conditioning control' if tag=='stiffness' else 'full-resolvent eigensum and conservative midpoint comparison',[O+script],[O+cfg+'.json'],[O+result],[], 'pass4_completed',documents=[O+'METHODS.md',O+'RESULTS.md'])
 control('P5-cusp','three fixed-grid eigenprofiles',[O+'cusp_profiles.py','calculations/option_b/pass4/optics/optics_diagnostics.py'],[O+'cusp_config.json'],[O+'cusp_results.json'],['calculations/option_b/optics/configs/width_32_uniform.json'],'pass5_completed',documents=[O+'RESULTS.md'])
 ac=json.loads((root/(A+'analytic_config.json')).read_text());ai=[ac[k] for k in ['prior_config','prior_analytics','guide_config','attachment','lattice_constants','sharp_summary']]
 control('P5-analytics','scalar roots/analytic conversions and saved-data reductions',[A+'analytic_reductions.py'],[A+'analytic_config.json'],[A+'analytic_results.json'],ai,'completed_marker',documents=[A+'FORMULAE.md',A+'RESULTS.md'])
 control('P5-paired-CAS','separate author-written paired symbolic layer',[A+'verify_sympy.py',A+'verify_wolfram.wl',A+'run_verification.py'],[A+'verification_config.json'],[A+'sympy_results.json',A+'wolfram_results.json',A+'verification_summary.json'],[],'cas27',documents=[A+'FORMULAE.md'])
 for path in ['pass5_provenance.py',P+'README.md']:add_file(path,'source' if path.endswith('.py') else 'documentation','pass5-authoring')
 return [O+s for s in ['fixed_k_control.py','fixed_k_resolvent.py','cusp_profiles.py']]+[A+s for s in ['analytic_reductions.py','run_verification.py','verify_sympy.py','verify_wolfram.wl']]

def numbers(root):
 man=json.loads((root/'OPTION_B_MANIFEST.json').read_text());controls={c['id']:c for c in man['controls']};out=[]
 def add(key,path,pointer,unit,stat,kind,limit,cid,fmt='.5g',transform=None):
  c=controls[cid];row=dict(id='p5-'+key.replace('_','-'),source=path,selector=pointer,units=unit,preparation=c['kind'],statistic_window=stat,kind=kind,format=fmt,limitation=limit,evidence_scope='post-baseline author supplement',review_status=STATUS,supplement_manifest='OPTION_B_MANIFEST.json',producing_sources=c['sources'],configurations=c['configurations'],input_paths=c['inputs'])
  if transform:row['transform']=transform
  out.append(row)
 path=P+'analytics/analytic_results.json';d=json.loads((root/path).read_text())
 for key,v in d['values'].items():
  pct='relative_residual' in key or key=='large_H_maximum_frequency_relaxation'
  add('an-'+key,path,'/values/'+key+'/full_precision_literal','percent' if pct else v['units'],v['statistic_window'],v['kind'],v['limitation'],'P5-analytics',fmt='.4g',transform='percent' if pct else None)
 for tag in ['wide','thin','probe']:
  path=P+'optics/resolvent_'+tag+'_results.json';d=json.loads((root/path).read_text())
  for name,c in d['cases'].items():
   fields={'ell':'guide length','n_ramp':'interval count','gamma_theory':'inverse guide substrate time','near_carrier_modes_3gamma':'mode count','recurrence_estimate_from_maximum_gap':'guide substrate time','uniform_grid_spacing_required_for_delta_omega_lt_gamma':'guide length','uniform_grid_intervals_across_domain_at_that_spacing':'interval count'}
   for field,unit in fields.items():add(name+'-'+field,path,'/cases/'+name+'/'+field,unit,'declared mesh or local near-carrier spectral diagnostic','numerical preparation/diagnostic','Recurrence estimate uses the largest adjacent gap within three theoretical widths, not a rigorous earliest recurrence bound.','P5-fixed-k-'+tag)
   for j,fit in enumerate(c['fits']):
    for field in ['gamma_measured','gamma_ratio','rms_log_residual']:
     add(name+'-fit'+str(j)+'-'+field,path,'/cases/'+name+'/fits/'+str(j)+'/'+field,'inverse guide substrate time' if field=='gamma_measured' else '1',str(fit['window_time'])+'; fit log |A| with free intercept','fitted amplitude decay','Coherent amplitude transfer before recurrence, not destruction of total conservative energy. Declared windows and mesh sensitivity remain visible.','P5-fixed-k-'+tag)
   for j,m in enumerate(c['midpoint']):
    for field in ['dt','max_absolute_energy_error','max_survival_difference']:add(name+'-mid'+str(j)+'-'+field,path,'/cases/'+name+'/midpoint/'+str(j)+'/'+field,'guide substrate time' if field=='dt' else '1','max over '+str(len(m['rows']))+' samples through '+str(m['rows'][-1]['t']),'conservative midpoint diagnostic','Same finite-volume operator; compared to exact Cayley modal phase, separately from continuous-time eigensum.','P5-fixed-k-'+tag)
 add('stiffness-overlap-error',P+'optics/fixed_k_results.json','/cases/ell_2_n_800/midpoint/1/max_survival_difference','1','maximum at width 2, 800 ramp intervals, midpoint dt=5','conditioning-control diagnostic','Direct stiffness eigensolve loses low-frequency relative accuracy; primary rates use the full shifted inverse.','P5-fixed-k-stiffness',fmt='.4g')
 path=P+'optics/cusp_results.json';d=json.loads((root/path).read_text())
 for i,c in enumerate(d['cases']):
  for field in ['nominal_r','actual_r','discrete_positive_interface_peak_w','interface_peak_over_center']:
   add('cusp'+str(i)+'-'+field,path,f'/cases/{i}/'+field,'guide length' if field.endswith('_w') else '1','selected fixed-grid normal branch at continuum nominal k','new eigenprofile diagnostic','Peak coordinate is a mesh node; actual frequency differs from nominal. No subcell shift is inferred.','P5-cusp')
  for convention in ['nominal','actual_semidiscrete']:
   for field in ['f_star','s_star','one_minus_s_star','w_star','distance_from_bulk_edge_in_cells']:
    add('cusp'+str(i)+'-'+convention+'-'+field,path,f'/cases/{i}/critical_locations/'+convention+'/'+field,'guide length' if field=='w_star' else '1','quintic critical location for stated frequency convention','analytic location on discrete-mode preparation','Local unaveraged critical location; directional interval averages remain distinct.','P5-cusp')
 return out

def extend(root,claims):
 ns=numbers(root);man=json.loads((root/'OPTION_B_MANIFEST.json').read_text());controls={c['id']:c for c in man['controls']}
 groups=[('C35','sec:interface; app:opticalbudget; tab:absorption','A sharp-profile launch into a conservative graded guide transfers coherent amplitude to its resolved local spectrum with a thin-layer rate; the initial stiffness-eigensolve conditioning control is preserved.',['P5-fixed-k-probe','P5-fixed-k-wide','P5-fixed-k-thin','P5-fixed-k-stiffness'],'Even half-domain, fixed real k at r=0.30, linear ramp and full live coordinates; full-spectrum resolvent and independent sparse midpoint.','Finite mesh, boundary, fit-window and recurrence limitations; no irreversible loss of total Hamiltonian or target-rate assertion.'),('C36','sec:interface; fig:widths; app:opticalbudget','The coarse quintic cusp follows the critical location only to node resolution; an exact uniform launch cannot establish absorption.',['P5-cusp'],'Fixed physical Cartesian grid, same branch-selection rule; nominal continuum k and actual modal frequency both reported.','Nodes 56,56,52 do not resolve a shift between the first two frequencies.'),('C37','sec:targets; tab:targets; tab:interfacewall; tab:tradeoff','Critical-layer tail scalings and the coupled geometric/dispersion constraints give conditional interface-width and thickness targets.',['P5-analytics','P5-paired-CAS'],'Low frequency, unperturbed sharp power normalization, simple normal zero and passive causal continuum limit; specified physical-photon calibration and Hubble energy criterion.','Not a universal microscopic bound. The three profiles have stated width conventions. Each thickness row is a distinct c-identification; increasing the resonance scale changes profile-dependent targets. Quantum gravity below Planck length is outside this classical model.'),('C38','sec:sharp; sec:gravity; app:numerics; tab:targets','Saved-data normalizations quantify the closed-loop full/null divergence separation and odd-in-sign delay deficits; complete stress trace supplies a common stationary-body consistency condition for kinetic and binding response.',['P5-analytics','P5-paired-CAS'],'Same post-drive samples and energy-defined transverse velocity scale, refined packet references, stationary complete conserved stress with vanishing surface terms.','Energy-defined scale is not an edge-velocity norm. Similar fractional residuals suggest but do not establish a multiplicative taper error; a half-amplitude test remains unperformed. Trace coupling does not supply light bending or a complete gravitational theory.')]
 for cid,section,text,ids,assume,limit in groups:
  wanted=[c for c in man['controls'] if c['id'] in ids];sources=sorted({s for c in wanted for s in c['sources']});configs=sorted({s for c in wanted for s in c['configurations']});ev=[]
  for n in ns:
   if set(n['producing_sources'])&set(sources):ev.append({'path':n['source'],'selector':n['selector']})
  if 'P5-paired-CAS' in ids:ev.append({'path':P+'analytics/verification_summary.json','selector':'/checks'})
  if 'P5-fixed-k-stiffness' in ids:ev.append({'path':P+'optics/fixed_k_results.json','selector':'/cases'})
  claims.append(dict(id=cid,manuscript_section=section,claim=text,kind='author-written post-baseline analytic/numerical control',assumptions=assume,reports=[{'path':P+'README.md','section':'Scope and scientific interpretation'},{'path':'PASS5_RESPONSE.md','section':'Pass 5 findings and qualifications'}],evidence=ev,producing_sources=sources,configurations=configs,scientific_limitation=limit,evidence_scope='separate post-baseline author supplement',review_status=STATUS,supplement_controls=ids,supplement_manifest='OPTION_B_MANIFEST.json'))
