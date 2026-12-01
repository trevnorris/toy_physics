"""Declarative selections for stored post-baseline data. No solver imports."""
import json
from pathlib import Path
B='calculations/option_b/'
M='evidence/research/pde_ledger_v3/_measurements/'
STATUS='author-written post-baseline supplement controls; not yet independently reviewed'


def build(root):
    root=Path(root);out=[];absent=[]
    manifest=json.loads((root/'OPTION_B_MANIFEST.json').read_text())
    if manifest['missing_files'] or manifest['incomplete_controls'] or manifest.get('unmatched_recorded_hashes'):raise ValueError('Complete supplement manifest required before number selection')
    filemap={r['path']:r for r in manifest['files']}
    def add(key,path,pointer,units,preparation,stat,kind,limit,fmt='.5g',transform=None,extra=None):
        d=json.loads((root/path).read_text());node=d
        for p in pointer.strip('/').split('/'):node=node[int(p)] if isinstance(node,list) else node[p.replace('~1','/').replace('~0','~')]
        row={'id':key,'source':path,'selector':pointer,'units':units,'preparation':preparation,'statistic_window':stat,'kind':kind,'format':fmt,'limitation':limit,'evidence_scope':'post-baseline author supplement','review_status':STATUS,'supplement_manifest':'OPTION_B_MANIFEST.json'}
        meta=filemap.get(path,{})
        for field in ['producing_sources','configurations','input_paths']:row[field]=meta.get(field,[])
        if transform:row['transform']=transform
        if extra:row.update(extra)
        if node is None:row['absence']='Observed or mathematically undefined null; no numeric value or macro generated';absent.append(row)
        else:out.append(row)
    path=B+'analytics/analytic_results.json';d=json.loads((root/path).read_text())
    for key,r in d['values'].items():
        fmt={'guide_v0':'.6f','guide_alpha_H':'.9f','guide_group_quadratic_coefficient':'.6f','guide_bulk_decay_length':'.3g','Love_decay_length_in_wavelengths':'.4g','PPN_GR_thickness_coefficient':'.4g'}.get(key,'.4g')
        if key.endswith('initial_acceleration_ratio'):fmt='.6f'
        add('an-'+key,path,'/values/'+key+'/full_precision_literal',r['units'],r['preparation'],r['statistic'],r['kind'],r['limitation'],fmt,extra={'formula':r['formula'],'primary_sources':d['primary_sources'],'source_keys':r['source_keys'],'precision_note':'60-digit analytic arithmetic literal; external constants retain their own physical uncertainties'})
    path=B+'frozen_diagnostics_results.json';d=json.loads((root/path).read_text())
    for i,r in enumerate(d['rows']):
        if r['test']=='null_split':
            for field,suf in [('post_E_longitudinal_zero','longitudinal'),('post_E_corner_zero','corner'),('post_E_harmonic_zero','harmonic')]:
                add('null-'+r['protocol'].split('_')[0]+'-'+suf,path,f'/rows/{i}/{field}','lattice energy',r['protocol'],'trapezoidal post-drive mean T<=t<=2T from frozen summary','frozen-data selection','Diagnostic mode decomposition only; longitudinal angular velocity would violate Maxwell magnetic Gauss if excited. Corner modes are internal.',fmt='.3g',extra={'upstream_selector':{'path':r['source'],'selector':r['selector']+'/'+field}})
        elif r['test']=='turnon_floor':
            add('causal-floor-'+str(r['tmax']),path,f'/rows/{i}/maximum_absolute_ratio','dimensionless',{'case':'em_e3_turnon','initial_B':0},'maximum absolute partner magnetic/Darwin force ratio over both bodies and integer samples 0<=t<='+str(r['tmax']),'frozen-data reduction','Gaussian tails are noncompact; sampled pre-crossing floor is not an exact compact-support causal zero.',fmt='.3g')
        elif r['test']=='attachment_budget':
            add('attachment-budget',path,f'/rows/{i}/maximum_energy_work_error','Stage 1 lattice energy','all frozen stiffness-change lattice summaries','maximum reported energy-work discrepancy across attachment preparations','frozen-data reduction','Separate from directly projected bare-null energy; total budget cannot resolve the mismatch channel by subtraction.',fmt='.4g')
    # These selections remain frozen-baseline values even when declared here.
    s1=M+'charge_light_stage1_discriminators.json';rows=json.loads((root/s1).read_text())['lattice_summaries']
    idx=next(i for i,r in enumerate(rows) if r['protocol']=='C_mismatch_01_refined')
    add('mismatch-work',s1,f'/lattice_summaries/{idx}/max_energy_work_error','Stage 1 lattice energy','C_mismatch_01_refined','maximum reported energy-work discrepancy','frozen measured diagnostic','Projected mismatch null energy is smaller than this total budget error.',fmt='.4g',extra={'evidence_scope':'frozen reviewed baseline','review_status':'See REVIEW_STATUS.md for literal baseline scope'})
    sharp=M+'charge_light_stage2_sharp_summary.json';rows=json.loads((root/sharp).read_text())['rows'];idx=next(i for i,r in enumerate(rows) if r.get('test')=='sharp_delay' and r.get('name')=='sharp_thick')
    for key,field,kind in [('thickdelay-absolute','half_input_delay','frozen measured delay'),('thicktheory-absolute','continuum_delay','fixed analytic benchmark')]:
        add(key,sharp,f'/rows/{idx}/{field}','guide substrate time','primary sharp thickening','absolute magnitude of signed delay; manuscript explicitly supplies minus sign',kind,'Absolute display transform only; original negative literal retained.',fmt='.1f',transform='absolute',extra={'evidence_scope':'frozen reviewed baseline','review_status':'See REVIEW_STATUS.md for literal baseline scope'})
    # EM summary rows and run diagnostics. Every selection is a stored scalar.
    path=B+'em/summary_results.json';d=json.loads((root/path).read_text())
    emlim='Finite periodic Gaussian supports and 0<=t<=30 observation; direct torus equivalence tests implementation. Point-charge LW and static-image comparators are separately approximate; no residual trend is imposed.'
    units={'X':'EM length','velocity':'EM length / substrate time','acceleration':'EM length / substrate time^2','electric_force_by_source':'EM force','magnetic_force_by_source':'EM force','total_force':'EM force','uniform_E':'EM electric field','total_energy':'EM energy','field_momentum':'EM momentum'}
    for i,r in enumerate(d['rows']):
        base='/rows/'+str(i)
        if r['test']=='frozen_dual_comparison':
            for fld,suf in [('max_absolute_discrepancy','maxabs'),('max_discrepancy_over_reference_peak','relative')]:
                if fld in r:add('ob-em-'+r['name']+'-'+r['quantity']+'-'+suf,path,base+'/'+fld,units[r['quantity']] if suf=='maxabs' else 'dimensionless',{'run':r['name'],'quantity':r['quantity']},'maximum component discrepancy over common integer samples t=0,...,30'+(' divided by maximum absolute reference component' if suf=='relative' else ''),'post-baseline numerical comparison',emlim,fmt='.3g')
        elif r['test']=='window':
            for fld,v in r.items():
                if fld.endswith(('_mean','_min','_max')):
                    add(f"ob-em-{r['name']}-b{r['body']}-{fld}",path,base+'/'+fld,'percent' if 'percent' in fld else 'dimensionless',{'run':r['name'],'body':r['body']},r['statistic']+'; t=24,...,30','post-baseline stored-data comparator',emlim,fmt='.6f' if 'mean' in fld else '.4g')
        elif r['test']=='box_endpoint':
            for fld in ['L','N','dx','t','separation','uniform_E','uniform_E_times_volume','dipole_displacement']:
                val=r[fld];u={'L':'EM length','N':'grid count','dx':'EM length','t':'EM substrate time','separation':'EM length','uniform_E':'EM electric field','uniform_E_times_volume':'EM electric field * length^3','dipole_displacement':'EM charge * length'}[fld]
                if isinstance(val,list):
                    for j in range(len(val)):add(f"ob-em-{r['name']}-{fld}-{j}",path,f'{base}/{fld}/{j}',u,r['name'],'endpoint t=30, Cartesian component '+str(j),'post-baseline diagnostic',emlim)
                else:add(f"ob-em-{r['name']}-{fld}",path,base+'/'+fld,u,r['name'],'endpoint t=30','imposed' if fld in ['L','N','dx','t'] else 'post-baseline diagnostic',emlim)
        elif r['test']=='box_pair':
            for fld in ['uniform_E_magnitude_ratio','inverse_volume_ratio','uniform_effective_power','dipole_displacement_ratio']:
                add(f"ob-em-{r['first']}-{r['second']}-{fld}",path,base+'/'+fld,'dimensionless',{'first':r['first'],'second':r['second']},'two-point endpoint ratio at t=30','descriptive two-point scaling diagnostic',r['identity']+'; not a fitted universal convergence law.')
    em_fields={'max_absolute_energy_error':'EM energy','max_relative_energy_error':'dimensionless','max_momentum_error_norm':'EM momentum','max_gauss_relative':'dimensionless','max_magnetic_gauss_L2':'EM magnetic field / length (discrete L2 norm)','max_uniform_identity_absolute_residual':'EM electric field'}
    for name in ['e1_L64','e2_L64','e1_L96','e1_L128']:
        path=B+'em/'+name+'_results.json';d=json.loads((root/path).read_text());idx=next(i for i,r in enumerate(d['rows']) if r['test']=='summary')
        for fld,u in em_fields.items():add(f'ob-em-{name}-{fld}',path,f'/rows/{idx}/{fld}',u,name,'maximum over recorded integer samples 0<=t<=30','post-baseline numerical diagnostic',emlim,fmt='.4g')
    # Optical summaries retain absent threshold detections as explicit null records.
    path=B+'optics/summary_results.json';d=json.loads((root/path).read_text())
    oplim='Finite packet bandwidth/window and joint space/time refinement; threshold and conditional received-flux mean are distinct. Negative reference flux is not a full directional reflection coefficient.'
    for quantity,r in d['three_mesh'].items():
        u='guide length / substrate time' if quantity=='discrete_group_speed' else 'guide substrate time'
        for j,mesh in enumerate(['coarse','primary','refined']):add(f'ob-sharp-{quantity}-{mesh}',path,f'/three_mesh/{quantity}/values_coarse_primary_refined/{j}',u,{'meshes':[768,1536,3072],'diagnostic':quantity},'matched uniform/thin preparations, common physical finite window','post-baseline and frozen three-mesh selection',oplim,fmt='.7f' if quantity=='discrete_group_speed' else '.1f')
        for fld,suf in [('observed_order','order'),('richardson_estimate','richardson'),('continuum_comparator','continuum')]:add(f'ob-sharp-{quantity}-{suf}',path,f'/three_mesh/{quantity}/{fld}','dimensionless' if suf=='order' else u,{'meshes':[768,1536,3072],'diagnostic':quantity},('three-level spatial eigenvalue-discretization estimator' if quantity=='discrete_group_speed' else 'three-level joint space/time leading-error estimator') if suf!='continuum' else 'fixed continuum comparison','numerical estimator' if suf!='continuum' else 'analytic benchmark',r['scope'],fmt='.3f' if suf=='order' else '.7f' if quantity=='discrete_group_speed' else '.1f')
    opunits={'Nx':'grid count','Nw':'grid count','dt':'guide substrate time','time_end':'guide substrate time','grid_cg':'guide length / substrate time','analytic_cg':'guide length / substrate time','half_input_arrival':'guide substrate time','conditional_flux_mean_arrival':'guide substrate time','geometric_optics_delay':'guide substrate time','layer_width':'guide length','layer_width_over_dw':'dimensionless'}
    for name,r in d['runs'].items():
        for fld,v in r.items():
            if isinstance(v,(int,float)) and not isinstance(v,bool) or v is None:
                add(f'ob-optics-{name}-{fld}',path,f'/runs/{name}/{fld}',opunits.get(fld,'dimensionless'),name,'fixed physical window; final fractions, center-frequency speed or reported sample maxima as named','post-baseline stored diagnostic' if name.startswith(('width_','sharp_coarse')) else 'frozen-data selection',oplim,fmt='.5g')
        for channel,rr in r.get('channels',{}).items():
            for fld in ['partial_edges','nearest_fstar_distance']:add(f'ob-optics-{name}-{channel}-{fld}',path,f'/runs/{name}/channels/{channel}/{fld}','count' if fld=='partial_edges' else 'dimensionless',{'run':name,'channel':channel},'full configured Cartesian geometry','geometry diagnostic','Crossing is geometric; a sampled edge need not hit the continuum zero exactly.')
        fc=r.get('frequency_crossings',{})
        if fc:
            for j,probe in enumerate(fc.get('near_carrier_group_probes',[])):
                for field in ['omega2','omega_ratio','omega_ratio_squared','f_star']:
                    add(f'ob-optics-{name}-probe-{j}-{field}',path,f'/runs/{name}/frequency_crossings/near_carrier_group_probes/{j}/{field}','1 / guide substrate time^2' if field=='omega2' else 'dimensionless',{'run':name,'group_probe':j},'stored semidiscrete frequency at k0(1 +/- 1e-4)','post-baseline saved eigenvalue diagnostic','Group-probe frequencies are not an exact or measured temporal packet carrier; source selectors retained in the summary.',fmt='.8g')
            for j,suffix in enumerate(['min','max']):
                add(f'ob-optics-{name}-packet-fstar-{suffix}',path,f'/runs/{name}/frequency_crossings/packet_mode_fstar_range/{j}','dimensionless',name,'extrema over stored packet eigenmode f_star values','post-baseline saved eigenvalue diagnostic','Finite-bandwidth inventory; no additional dispersion roots or parameter sweep.',fmt='.8g')
    for width,r in d['width_pairs'].items():
        for j,v in enumerate(r.get('actual_probe_fstars',[])):
            add(f'ob-width-{width}-probe-{j}-fstar',path,f'/width_pairs/{width}/actual_probe_fstars/{j}','dimensionless',{'width':width,'group_probe':j},'stored semidiscrete near-carrier group-probe frequency','post-baseline saved eigenvalue diagnostic','Not an exact temporal packet carrier; nominal and frequency-specific crossing flags remain separate.',fmt='.8g')
        for fld,v in r.items():
            if isinstance(v,(int,float)) and not isinstance(v,bool) or v is None:
                units='guide substrate time' if fld.endswith('delay') else 'guide length' if fld=='layer_width' else 'dimensionless'
                add(f'ob-width-{width}-{fld}',path,f'/width_pairs/{width}/{fld}',units,{'width':width,'uniform':r['uniform'],'thin':r['thin']},r['mean_scope'],'post-baseline matched-pair diagnostic',oplim,fmt='.1f' if fld.endswith('delay') else '.4g')
    # Pass 4 is a separate, explicitly inventoried post-baseline layer.
    P4=B+'pass4/'
    path=P4+'analytics/analytic_results.json';d=json.loads((root/path).read_text())
    for key,r in d['values'].items():
        fmt='.6g'
        if key.startswith('width_') and key.endswith(('throughput_log','conditional_alpha_distance')):fmt='.4f'
        if key=='chiral_lambda_bound_m':fmt='.3g'
        add('p4-an-'+key,path,'/values/'+key+'/full_precision_literal',r['units'],d['config'].get('critical_layer',{}) if key.startswith(('sharp_','critical_','width_')) else r['selectors'],'Explicit analytic arithmetic or stored-data transform; selector-specific formula below',r['kind'],r['limitation'],fmt,extra={'formula':r['formula'],'upstream_selectors':r['selectors'],'primary_sources':d['config']['primary_sources'],'precision_note':'60-digit arithmetic literal; this precision does not describe physical uncertainty'})
    key='Gaussian_tail_relative_ratio_difference';r=d['values'][key]
    add('p4-an-'+key+'-percent',path,'/values/'+key+'/full_precision_literal','percent','Frozen E3 maximum-force/comparator floors at t<=5 and t<=10','100*(measured floor ratio/Gaussian envelope ratio-1)','stored-data comparison',r['limitation'],'.4g','percent',extra={'formula':r['formula'],'upstream_selectors':r['selectors']})
    for i,r in enumerate(d['critical_layer_comparison']):
        width=r['case'].split('_')[-1]
        for field in ['ell_over_H','beta_ell','q_ell','alpha_over_k','pointwise_zero_slope_abs','distance']:
            unit='guide length' if field=='distance' else 'guide modulus / guide length' if field=='pointwise_zero_slope_abs' else 'dimensionless'
            add(f'p4-critical-{width}-{field}',path,f'/critical_layer_comparison/{i}/{field}',unit,'Sharp-guide unit-face-amplitude continuum reference at nominal r=0.05','Conditional passive causal limiting-absorption benchmark; no fit','analytic benchmark',r['interpretation'],'.4g')
    attachment_fields={'post_E_zero':'zero','post_E_longitudinal_zero':'longitudinal','post_E_corner_zero':'corner','post_E_harmonic_zero':'harmonic','post_E_longitudinal_zero_direct':'longitudinal-direct','post_fraction_E_longitudinal_zero':'longitudinal-fraction','max_energy_work_error':'budget','post_edge_velocity_divergence_l2':'divergence-full','post_bare_null_edge_velocity_divergence_l2':'divergence-null','max_abs_zero_split_residual':'split-residual','max_abs_zero_split_direct_residual':'split-direct-residual','final_contact_energy':'contact'}
    for name in ['A_open_transfer','B_closed_loop','C_mismatch_01']:
        path=P4+'attachment/'+name+'_results.json';d=json.loads((root/path).read_text());i=next(i for i,r in enumerate(d['rows']) if r.get('test')=='null_split_summary');r=d['rows'][i];letter=name[0]
        limit='Instrumented new evolution. A retains a contact and includes reactive motion; B is roundoff in the bare-null sector. The continuum EM map is not established for every raw finite-wavevector lattice velocity; full and projected divergence are distinct.'
        for field,suffix in attachment_fields.items():
            unit='dimensionless' if 'fraction' in field else 'native edge-velocity divergence L2' if 'divergence' in field else 'native lattice energy'
            add(f'p4-attachment-{letter}-{suffix}',path,f'/rows/{i}/{field}',unit,{'requested_protocol':name,'baseline_protocol':r['protocol']},r['statistic']+'; actual sampled window '+str(r['actual_post_window']) if field.startswith('post_') else 'All-step maximum or final diagnostic as named','post-baseline numerical diagnostic',limit,'.7f' if 'fraction' in field else '.4g')
        for j,tag in enumerate(['start','end']):add(f'p4-attachment-{letter}-window-{tag}',path,f'/rows/{i}/actual_post_window/{j}','lattice substrate time',r['protocol'],'Actual trapezoidal post-drive sample window','diagnostic preparation',limit,'.7g')
        add(f'p4-attachment-{letter}-samplecount',path,f'/rows/{i}/post_samples','sample count',r['protocol'],'Number of samples in actual trapezoidal post-drive window','diagnostic preparation',limit,'.0f')
        for j,tag in enumerate(['start','end']):add(f'p4-attachment-{letter}-nominal-window-{tag}',path,f'/rows/{i}/nominal_post_window/{j}','lattice substrate time',r['protocol'],'Nominal T<=t<=2T selection window; actual first sampled time is distinct','diagnostic preparation',limit,'.7g')
    path=P4+'optics/results/modal_uniform_results.json';d=json.loads((root/path).read_text())
    if d.get('status')!='completed':raise ValueError('Completed Pass 4 modal diagnostics required')
    modal_limit='Conservative uniform-guide normal-mode reconstruction; no cross-branch scattering. Finite-window detector throughput is not attenuation. Strict region boundaries omit nodes at x=+/-W. The bare Maxwell interpretation is separate.'
    band_limit='Pure phases excluded. Positive localization includes selected-edge energy and adjacent U kinetic energy. An empty finite-mesh mask is unresolved sampling, not proof of zero continuum critical-layer energy.'
    for name,r in d['cases'].items():
        width=name.split('_')[1];base='/cases/'+name
        fields={'omega':('carrier_mode/omega','guide substrate time^-1'),'omega-midpoint':('carrier_mode/midpoint_frequency','guide substrate time^-1'),'k':('carrier_mode/k','guide length^-1'),'vg-spatial':('group/semidiscrete','guide length / substrate time'),'vg-midpoint':('group/midpoint','guide length / substrate time'),'T':('archived_completion/transmitted_plane_fraction','dimensionless'),'backflow':('archived_completion/reflected_plane_fraction','dimensionless'),'left':('archived_final_sample/energy_left','dimensionless'),'central':('archived_final_sample/energy_middle','dimensionless'),'right':('archived_final_sample/energy_right','dimensionless'),'centroid':('archived_final_sample/centroid','guide length'),'time':('archived_final_sample/t','guide substrate time'),'detector':('detector_geometry/detector_x','guide length'),'xstart':('detector_geometry/xstart','guide length'),'core-inertia':('carrier_mode/profile/core_U_inertia_fraction','dimensionless')}
        for suffix,(ptr,unit) in fields.items():
            fmt='.7f' if suffix.startswith('vg-') else '.4g' if suffix in ['T','left','central','right','backflow'] else '.6g'
            add(f'p4-uniform-{width}-{suffix}',path,base+'/'+ptr,unit,{'case':name,'width':r['config']['layer_width']},'True carrier selected by declared core-inertia rule, or final original uniform sample/completion as named','post-baseline modal diagnostic or stored-data selection',modal_limit,fmt)
        last=len(r['time_series'])-1;chosen='actual_semidiscrete_carrier__0.0025'
        for field,suffix in [('global_fraction','global'),('selected_edge_fraction','edge'),('adjacent_U_kinetic_fraction','kinetic'),('left','left'),('central','central'),('right','right'),('boundary_nodes','boundary')]:
            add(f'p4-uniform-{width}-critical-{suffix}',path,base+f'/time_series/{last}/critical_band_fractions/{chosen}/{field}','initial energy fraction',{'case':name,'band':chosen,'empty':r['critical_bands'][chosen]['empty']},'Final reconstructed sample; global mask at the actual semidiscrete carrier f_star +/- 0.0025','post-baseline modal diagnostic',band_limit,'.4g')
        for band,br in r['critical_bands'].items():
            convention,halfwidth=band.split('__');alias=convention.replace('actual_semidiscrete_carrier','spatial').replace('actual_midpoint_carrier','midpoint')+'-'+halfwidth.replace('.','p')
            for field in ['f_star','halfwidth']:add(f'p4-band-{width}-{alias}-{field}',path,base+'/critical_bands/'+band+'/'+field,'dimensionless',{'case':name,'band':band},'Declared threshold convention and halfwidth','diagnostic selection parameter',band_limit,'.8g')
            for extreme in ['min','max']:add(f'p4-band-{width}-{alias}-{extreme}',path,base+'/critical_band_global_ranges/'+band+'/'+extreme,'initial energy fraction',{'case':name,'band':band,'empty':br['empty']},'Extremum of reconstructed global positive band energy over original recorded times','post-baseline modal diagnostic',band_limit,'.7g')
        for field in r['max_absolute_archived_differences']:
            unit='guide length' if field=='centroid' else 'dimensionless'
            add(f'p4-uniform-{width}-reconstruction-{field}',path,base+'/max_absolute_archived_differences/'+field,unit,name,'Maximum absolute difference between exact-midpoint modal reconstruction and recorded uniform evolution at common sample times','implementation comparison',modal_limit,'.4g')
    path=P4+'optics/results/binary_modal_results.json';d=json.loads((root/path).read_text())
    if d.get('status')!='completed':raise ValueError('Completed binary modal diagnostic required')
    r=d['cases']['width_0_binary'];base='/cases/width_0_binary'
    binary_limit='Separate binary constitutive-assignment control on the same stencil. Midpoint classification and equality-to-brane convention change directional coefficient measures; this is not a pure face translation of interval averaging. Finite detector throughput is not attenuation.'
    for suffix,(ptr,unit) in fields.items():
        fmt='.7f' if suffix.startswith('vg-') else '.4g' if suffix in ['T','left','central','right','backflow'] else '.6g'
        add('p4-binary-'+suffix,path,base+'/'+ptr,unit,'width_0_binary','True carrier or final binary uniform sample/completion as named','post-baseline binary-control diagnostic',binary_limit,fmt)
    last=len(r['time_series'])-1;chosen='actual_semidiscrete_carrier__0.0025'
    for field,suffix in [('global_fraction','global'),('selected_edge_fraction','edge'),('adjacent_U_kinetic_fraction','kinetic'),('left','left'),('central','central'),('right','right'),('boundary_nodes','boundary')]:
        add('p4-binary-critical-'+suffix,path,base+f'/time_series/{last}/critical_band_fractions/{chosen}/{field}','initial energy fraction',{'case':'width_0_binary','band':chosen,'empty':r['critical_bands'][chosen]['empty']},'Final reconstructed sample, actual semidiscrete carrier threshold','post-baseline modal diagnostic',band_limit+' '+binary_limit,'.4g')
    for extreme in ['min','max']:add('p4-binary-critical-'+extreme,path,base+'/critical_band_global_ranges/'+chosen+'/'+extreme,'initial energy fraction','width_0_binary','Extremum of reconstructed global band energy over original binary run times','post-baseline modal diagnostic',band_limit,'.7g')
    for field in r['max_absolute_archived_differences']:
        add('p4-binary-reconstruction-'+field,path,base+'/max_absolute_archived_differences/'+field,'guide length' if field=='centroid' else 'dimensionless','width_0_binary','Maximum absolute difference from completed two-dimensional binary run at common sample times','implementation comparison',binary_limit,'.4g')
    path=P4+'optics/results/binary_uniform.json';d=json.loads((root/path).read_text());idx=next(i for i,r in enumerate(d['rows']) if r.get('test')=='phase_assignment_geometry')
    for field,suffix in [('nominal_thickness','nominal-thickness'),('fx_brane_normal_measure','fx-brane-measure'),('fw_brane_normal_measure','fw-brane-measure'),('fx_bulk_normal_measure','fx-bulk-measure'),('fw_bulk_normal_measure','fw-bulk-measure'),('prior_interval_average_fx_brane_normal_measure','prior-fx-brane-measure'),('prior_interval_average_fw_brane_normal_measure','prior-fw-brane-measure')]:
        add('p4-binary-'+suffix,path,f'/rows/{idx}/{field}','guide length','Binary midpoint phase assignment; equality belongs to the brane','Declared directional coefficient measure; not a continuum effective thickness','imposed geometry diagnostic',binary_limit,'.6g')
    for i,row in enumerate(d['rows']):
        if row.get('test')=='fraction_geometry':
            for field,suffix in [('partial_edges','mixed-count'),('nearest_fstar_distance','nearest-fstar')]:add('p4-binary-'+row['channel']+'-'+suffix,path,f'/rows/{i}/{field}','count' if field=='partial_edges' else 'dimensionless','width_0_binary','Full assigned directional coefficient array','geometry diagnostic',binary_limit,'.6g')
        if row.get('test')=='completed':
            for field,suffix in [('max_relative_energy_error','energy'),('max_strip_flux_closure','strip-flux'),('max_far_flux_closure','far-flux'),('max_boundary_energy_fraction','boundary')]:add('p4-binary-budget-'+suffix,path,f'/rows/{i}/{field}','dimensionless','width_0_binary','Reported full-run sampled budget maximum','post-baseline numerical diagnostic',binary_limit,'.4g')
    path=P4+'optics/results/modal_profile_summary.json';d=json.loads((root/path).read_text())
    if d.get('status')!='completed':raise ValueError('Completed modal profile reduction required')
    for name,r in d['cases'].items():
        width=name.split('_')[1];base='/cases/'+name
        for field,suffix in [('peak_to_center_ratio','peak-center'),('peak_normal_coordinate','peak-w'),('U_core_inertia_fraction','core-inertia'),('reference_total_inertia_fraction','reference-inertia')]:
            add(f'p4-profile-{width}-{suffix}',path,base+'/'+field,'guide length' if field=='peak_normal_coordinate' else 'dimensionless',name,'Stored true-carrier normal profile; unit center amplitude','stored-profile reduction','Maximum-core-inertia selection does not establish a microscopic mode identity. Symmetric face peaks make the sign of a single maximum arbitrary.','.4g')
        for window,suffix in [('0.8_to_1.2','count-narrow'),('0.5_to_1.5','count-wide')]:add(f'p4-profile-{width}-{suffix}',path,base+'/census_frequency_windows/'+window+'/count','count',name,'Finite carrier spectrum count in relative frequency interval '+window,'stored-spectrum count','A finite-dimensional frequency-window count is not a continuum density or proof of mode crowding.','.0f')
    path=P4+'optics/results/binary_profile_summary.json';d=json.loads((root/path).read_text())
    if d.get('status')!='completed':raise ValueError('Completed binary profile reduction required')
    base='/cases/width_0_binary'
    for field,suffix in [('peak_to_center_ratio','peak-center'),('peak_normal_coordinate','peak-w'),('U_core_inertia_fraction','core-inertia'),('reference_total_inertia_fraction','reference-inertia')]:
        add('p4-binary-profile-'+suffix,path,base+'/'+field,'guide length' if field=='peak_normal_coordinate' else 'dimensionless','width_0_binary','Stored true-carrier binary normal profile','stored-profile reduction',binary_limit,'.4g')
    for window,suffix in [('0.8_to_1.2','count-narrow'),('0.5_to_1.5','count-wide')]:add('p4-binary-profile-'+suffix,path,base+'/census_frequency_windows/'+window+'/count','count','width_0_binary','Finite carrier spectrum count in relative frequency interval '+window,'stored-spectrum count','Finite grid count only; '+binary_limit,'.0f')
    path=P4+'optics/results/packet_spectral_reference.json';d=json.loads((root/path).read_text())
    spectral_limit='Actual packet energy weights, lossless adiabatic reflection-free continuum transit benchmark over a complete observation window. Finite-window flux means and threshold arrivals can differ; no comparator chosen to close the residual.'
    if d.get('status')!='completed':raise ValueError('Completed packet spectral reference required')
    for mesh,r in d['cases'].items():
        base='/cases/'+mesh
        add(f'p4-spectral-{mesh}-energy-reconstruction',path,base+'/initial_energy_reconstruction/relative_difference','dimensionless',mesh,'Parseval modal initial energy relative to original initial energy','implementation diagnostic',spectral_limit,'.4g')
        for shape,ref in r['spectral_references'].items():
            add(f'p4-spectral-{mesh}-{shape}-carrier',path,base+'/spectral_references/'+shape+'/monochromatic_carrier_delay','guide substrate time',{'mesh':mesh,'shape':shape},'Pure-phase continuum carrier group-ray delay','analytic benchmark',spectral_limit,'.4f')
            for convention in ['semidiscrete','midpoint']:
                for field,suffix in [('energy_weighted_mean_delay',''),('weighted_quadrature_error_estimate','-quadrature'),('weighted_group_step_change','-step-change')]:
                    add(f'p4-spectral-{mesh}-{shape}-{convention}{suffix}',path,base+'/spectral_references/'+shape+'/'+convention+'/'+field,'guide substrate time',{'mesh':mesh,'shape':shape,'frequency_convention':convention},'Actual launched packet energy-weighted continuum delay; diagnostic as named','analytic benchmark' if not suffix else 'numerical quadrature/derivative diagnostic',spectral_limit,'.4f' if not suffix else '.4g')
    path=P4+'optics/results/summary_results.json';d=json.loads((root/path).read_text())
    if d.get('status')!='completed' or d.get('missing'):raise ValueError('Completed all-input Pass 4 optics summary required')
    for level in ['coarse','refined']:
        base=f'/sharp_runs/thick_{level}/completed'
        for field,suffix in [('max_relative_energy_error','energy'),('max_local_flux_closure','flux'),('max_boundary_energy_fraction','boundary'),('transmitted_plane_fraction','transmission'),('reflected_plane_fraction','backflow')]:
            add(f'p4-sharp-thick-{level}-{suffix}',path,base+'/'+field,'dimensionless',{'shape':'thick','mesh':level},'Reported all-step budget maximum, or finite-window integrated plane-flux fraction as named','post-baseline numerical diagnostic','Separate new sharp runs; local flux closure uses the same discrete energy law. Finite-window backward plane flux is not a full scattering decomposition.','.4g')
        add(f'p4-sharp-thick-{level}-transmission-defect',path,base+'/transmitted_plane_fraction','dimensionless',{'shape':'thick','mesh':level},'One minus reported finite-window detector transmission; signed defect retained','saved-data transform','This displayed defect does not independently resolve physical loss.','.4g','one_minus')
    for shape in ['thin','thick']:
        for quantity in ['half_input_delay','flux_mean_delay']:
            entry=d['three_mesh'][shape][quantity];base=f'/three_mesh/{shape}/{quantity}'
            for j,level in enumerate(['coarse','primary','refined']):add(f'p4-sharp-{shape}-{quantity}-{level}',path,base+'/values_coarse_primary_refined/'+str(j),'guide substrate time',{'shape':shape,'mesh':level},'Matched shape minus uniform arrival over a common physical window','three-mesh stored-data selection',oplim,'.1f')
            for field,suffix in [('observed_order','order'),('richardson_estimate','richardson')]:add(f'p4-sharp-{shape}-{quantity}-{suffix}',path,base+'/'+field,'dimensionless' if suffix=='order' else 'guide substrate time',{'shape':shape,'meshes':[768,1536,3072]},'Three-level joint space/time leading-error estimator; no assigned target order','numerical estimator',entry.get('scope',oplim),'.3f' if suffix=='order' else '.1f')
        for convention,vals in d['three_mesh'][shape]['flux_mean_minus_spectral_reference'].items():
            for j,level in enumerate(['coarse','primary','refined']):add(f'p4-sharp-{shape}-flux-minus-{convention}-{level}',path,f'/three_mesh/{shape}/flux_mean_minus_spectral_reference/{convention}/{j}','guide substrate time',{'shape':shape,'mesh':level,'frequency_convention':convention},'Measured finite-window conditional flux-mean delay minus corresponding actual-packet continuum reference','stored-data comparison',spectral_limit,'.3f')
    base='/three_mesh/uniform_group_speed'
    for j,level in enumerate(['coarse','primary','refined']):add('p4-sharp-uniform_group_speed-'+level,path,base+'/values_coarse_primary_refined/'+str(j),'guide length / substrate time',level,'Semidiscrete center-frequency group speed','spatial eigenvalue diagnostic',d['three_mesh']['uniform_group_speed']['scope'],'.7f')
    for field,suffix in [('observed_order','order'),('richardson_estimate','richardson')]:add('p4-sharp-uniform_group_speed-'+suffix,path,base+'/'+field,'dimensionless' if suffix=='order' else 'guide length / substrate time','three spatial meshes','Three-level spatial leading-error estimator','numerical estimator',d['three_mesh']['uniform_group_speed']['scope'],'.3f' if suffix=='order' else '.7f')
    # Explicit numerical preparation parameters of new PDE controls.
    config_paths=[x['path'] for x in manifest['files'] if x['role']=='configuration' and (x['path'].startswith(B+'em/e') or x['path'].startswith(B+'optics/configs/') or x['path'].startswith(P4))]
    def walk(v,ptr=''):
        if isinstance(v,dict):
            for k,x in v.items():yield from walk(x,ptr+'/'+k.replace('~','~0').replace('/','~1'))
        elif isinstance(v,list):
            for i,x in enumerate(v):yield from walk(x,ptr+'/'+str(i))
        elif isinstance(v,(int,float)) and not isinstance(v,bool):yield ptr
    for path in config_paths:
        for ptr in walk(json.loads((root/path).read_text())):
            top=ptr.split('/')[1:];top=top[1] if top[0]=='physical' else top[0]
            unit={'N':'grid count','Nx':'grid count','Nw':'grid count','L':'native-box length','positions':'native-box length','sigmas':'EM length','charges':'EM charge','body_masses':'EM mass','velocities':'EM length / substrate time','dt':'native-box substrate time','time_end':'native-box substrate time','H0':'guide length','w_max':'guide length','flux_w':'guide length','layer_width':'guide length','omega_ratio':'dimensionless','thin_fraction':'dimensionless','observe_every':'integration-step count'}.get(top,'declared native-box parameter; dimensional registry and control configuration apply')
            prefix='p4-config-' if path.startswith(P4) else 'ob-config-'
            add(prefix+Path(path).stem+ptr.replace('/','-'),path,ptr,unit,Path(path).stem,'imposed configuration value','imposed','No fitted parameter or physical calibration inferred.',fmt='.17g')
    return out,absent
