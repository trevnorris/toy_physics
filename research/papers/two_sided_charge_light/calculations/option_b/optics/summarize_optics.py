#!/usr/bin/env python3
"""Saved-output-only Option B optics reduction. Run under the shared guard.

No solver import/evolution/fit, and no assumed convergence order. Missing or
unfinished runs are explicit; --require-complete checks completeness only after
raw records have been printed and saved. Threshold absence is a measured null,
not a failed validity assertion or an invented delay.
"""
import argparse,hashlib,json,math
from pathlib import Path

BASELINE='3b9e18415017f3dcdee0f21771ab17ce8290fef8'

def sha(b):return hashlib.sha256(b).hexdigest()


def frequency_crossings(rows, setup, eig):
    """Reduce stored eigenvalues and layer extrema, without rebuilding geometry."""
    geometry={r['channel']:r for r in rows if r['test']=='fraction_geometry'}
    omega0_squared=setup['omega0']**2
    def one(record):
        star=1-record['omega2']/omega0_squared
        channels={}
        for channel,geo in geometry.items():
            crossed=[{'w':layer['w'],'min':layer['min'],'max':layer['max']} for layer in geo['varying_layers'] if layer['min']<star<layer['max']]
            touched=[{'w':layer['w'],'min':layer['min'],'max':layer['max']} for layer in geo['varying_layers'] if star in [layer['min'],layer['max']]]
            channels[channel]={'along_x_crossing':bool(crossed),'crossing_layers':crossed,'endpoint_touches':touched}
        return {'k':record['k'],'omega2':record['omega2'],'omega_ratio_squared':record['omega2']/omega0_squared,'omega_ratio':math.sqrt(record['omega2']/omega0_squared) if record['omega2']>=0 else None,'f_star':star,'smooth_physical_normal_profile_crossing':bool(setup['layer_width']>0 and 0<star<1),'channels':channels}
    eigen_row=next((i for i,r in enumerate(rows) if r['test']=='initial_eigenmode'),-1)
    probes=[dict(one(r),source_omega2_selector=f'/rows/{eigen_row}/group_probe_records/{i}/omega2') for i,r in enumerate(eig.get('group_probe_records',[]))]
    modes=[dict(one(r),source_omega2_selector=f'/rows/{eigen_row}/modal_records/{i}/omega2') for i,r in enumerate(eig.get('modal_records',[]))]
    nominal={'omega':setup['omega'],'omega0':setup['omega0'],'omega_ratio':setup['omega']/setup['omega0'],'f_star':setup['f_star'],'channels':{channel:{'along_x_crossing':any(layer['fstar_straddled_along_x'] for layer in geo['varying_layers']),'crossing_layers':[layer for layer in geo['varying_layers'] if layer['fstar_straddled_along_x']]} for channel,geo in geometry.items()}}
    return {'solver_geometry_diagnostic_frequency':'nominal omega/omega0=0.05; diagnostic only, not used by evolution','geometry_row_selectors':{r['channel']:f'/rows/{i}' for i,r in enumerate(rows) if r['test']=='fraction_geometry'},'nominal':nominal,'near_carrier_group_probes':probes,'packet_modes':modes,'packet_mode_fstar_range':[min(r['f_star'] for r in modes),max(r['f_star'] for r in modes)] if modes else None,'packet_modes_with_along_x_crossing':{channel:sum(r['channels'][channel]['along_x_crossing'] for r in modes) for channel in geometry},'scope':'Actual thresholds use the stored uniform-guide semidiscrete eigenvalues. The two probes bracket nominal carrier k by the prescribed derivative offset; they are not an additional k0 eigen-solve or a measured temporal carrier frequency. All packet modes include low-amplitude envelope tails; counts are not energy fractions. Along-x crossing uses stored averaged-layer extrema; nearest-sample distances for the new thresholds are unavailable. A coefficient crossing alone does not prove excitation of a singular solution.'}

def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--require-complete',action='store_true');a=p.parse_args()
    cfg=json.loads(a.input.read_text());root=a.input.resolve().parents[3]
    result={'schema':'paper2-option-b-optics-summary-v1','scope':'author-written post-baseline supplement controls, not yet independently reviewed','baseline':BASELINE,'source_sha256':sha(Path(__file__).read_bytes()),'input_sha256':sha(a.input.read_bytes()),'inputs':{},'runs':{},'three_mesh':{},'width_pairs':{},'incomplete_runs':[]}
    for name,relative in cfg['runs'].items():
        path=root/relative;path.resolve().relative_to(root)
        if not path.is_file():
            r={'status':'missing','path':relative};result['runs'][name]=r;result['incomplete_runs'].append(name);print(json.dumps({'run':name,**r}),flush=True);continue
        b=path.read_bytes();data=json.loads(b);rows=data['rows'];samples=[r for r in rows if r['test']=='sample'];setup=next((r for r in rows if r['test']=='setup'),{});eig=next((r for r in rows if r['test']=='initial_eigenmode'),{});end=rows[-1];last=samples[-1] if samples else {};cmp=next((r for r in rows if r['test']=='optical_comparator'),{})
        result['inputs'][name]={'path':relative,'sha256':sha(b),'bytes':len(b),'sample_count':len(samples),'terminal_selector':f'/rows/{len(rows)-1}','config':data.get('config'), 'run_source_sha256':data.get('source_sha256',data.get('post_baseline_provenance',{}).get('source_sha256'))}
        completed=end['test']=='completed'
        r={'status':end['test'],'Nx':setup.get('Nx'),'Nw':setup.get('Nw'),'dt':setup.get('dt'),'time_end':last.get('t'),'grid_cg':eig.get('grid_cg'),'analytic_cg':setup.get('analytic_cg'),'half_input_arrival':end.get('half_input_flux_time') if completed else None,'conditional_flux_mean_arrival':end.get('conditional_flux_mean_arrival') if completed else None,'transmission':end.get('transmitted_plane_fraction') if completed else None,'negative_reference_flux':end.get('reflected_plane_fraction') if completed else None,'final_central_energy_fraction':last.get('energy_middle') if completed else None,'final_left_energy_fraction':last.get('energy_left') if completed else None,'final_right_energy_fraction':last.get('energy_right') if completed else None,'max_relative_energy_error':max((abs(s['relative_energy_error']) for s in samples),default=None),'max_strip_flux_closure':max((abs(s['strip_flux_closure']) for s in samples),default=None),'max_far_flux_closure':max((abs(s['far_bulk_flux_closure']) for s in samples),default=None),'max_boundary_energy_fraction':max((s['periodic_boundary_energy_fraction'] for s in samples),default=None),'geometric_optics_delay':cmp.get('geometric_optics_delay'),'max_eigen_residual':eig.get('max_eigen_residual')}
        if 'layer_width' in setup:
            r.update(layer_width=setup['layer_width'],layer_width_over_dw=setup['layer_width_over_dw'],physical_profile_crosses=setup['physical_continuous_profile_crosses_fstar'],nominal_f_star=setup['f_star'],nominal_frequency_ratio=setup['omega']/setup['omega0'])
            r['channels']={g['channel']:{'partial_edges':g['partial_edges'],'nearest_fstar_distance':g['nearest_fstar_distance'],'along_x_crossing_layers':[d for d in g['varying_layers'] if d['fstar_straddled_along_x']],'varying_layers':g['varying_layers']} for g in rows if g['test']=='fraction_geometry'}
            modes=eig.get('modal_records',[])
            r['packet_mode_diagnostics']={'selection':eig.get('selection'),'modes':len(modes),'max_recorded_eigen_residual':max((m['residual'] for m in modes),default=None),'all_mode_records_selector':f"/rows/{next((i for i,x in enumerate(rows) if x['test']=='initial_eigenmode'),-1)}/modal_records"}
            r['frequency_crossings']=frequency_crossings(rows,setup,eig)
        result['runs'][name]=r
        print(json.dumps({'run':name,**r}),flush=True)
        if not completed:result['incomplete_runs'].append(name)
    uniform=[result['runs'][n] for n in cfg['sharp_uniform_sequence']];thin=[result['runs'][n] for n in cfg['sharp_thin_sequence']]
    def difference(t,u,key):
        tv=t.get(key);uv=u.get(key)
        return tv-uv if t['status']=='completed' and u['status']=='completed' and tv is not None and uv is not None else None
    values={'discrete_group_speed':[r.get('grid_cg') if r['status']=='completed' else None for r in uniform],'half_input_delay':[difference(t,u,'half_input_arrival') for t,u in zip(thin,uniform)],'flux_mean_delay':[difference(t,u,'conditional_flux_mean_arrival') for t,u in zip(thin,uniform)]}
    for name,q in values.items():
        r={'values_coarse_primary_refined':q,'nominal_refinement_ratio':2,'actual_dt':[x.get('dt') for x in uniform],'observed_order':None,'richardson_estimate':None,'difference_ratio':None,'scope':'Three-level joint space/time leading-error estimate, not an exact continuum limit. Finite packet/window diagnostics remain; half-input threshold timing need not share the flux-mean error expansion.'}
        if all(x is not None for x in q):
            d01=q[0]-q[1];d12=q[1]-q[2];ratio=d01/d12 if d12 else None;r.update(adjacent_differences=[d01,d12],difference_ratio=ratio)
            if ratio is not None and ratio>0:
                order=math.log(ratio,2);r['observed_order']=order
                if order>0 and ratio!=1:r['richardson_estimate']=q[2]+(q[2]-q[1])/(ratio-1)
            r['ordering']='monotone' if ratio is not None and ratio>0 else 'nonmonotone_or_degenerate'
        else:r['ordering']='incomplete'
        r['continuum_comparator']=uniform[-1].get('analytic_cg') if name=='discrete_group_speed' else thin[-1].get('geometric_optics_delay')
        r['discretization_scope']=('Spatial generalized-eigenfrequency derivative; midpoint temporal dispersion is not part of grid_cg. The associated evolution timesteps also halve.' if name=='discrete_group_speed' else 'Joint spatial and midpoint-time refinement; fixed packet and finite observation window.')
        r['asymptotic_qualification']='A positive observed order is a three-point leading-error diagnostic only. Nonmonotone, zero-difference or nonpositive-order cases do not support the standard Richardson estimate.'
        result['three_mesh'][name]=r;print(json.dumps({'quantity':name,**r}),flush=True)
    for width,pair in cfg['width_pairs'].items():
        u=result['runs'][pair['uniform']];t=result['runs'][pair['thin']];done=u['status']=='completed' and t['status']=='completed'
        r={'uniform':pair['uniform'],'thin':pair['thin'],'status':'completed' if done else 'incomplete','layer_width':t.get('layer_width',u.get('layer_width',float(width))),'layer_width_over_dw':t.get('layer_width_over_dw',u.get('layer_width_over_dw')),'half_input_delay':difference(t,u,'half_input_arrival'),'flux_mean_delay':difference(t,u,'conditional_flux_mean_arrival'),'thin_transmission':t.get('transmission'),'uniform_transmission':u.get('transmission'),'thin_half_arrival_observed':t.get('half_input_arrival') is not None if done else None,'uniform_half_arrival_observed':u.get('half_input_arrival') is not None if done else None,'thin_final_central_energy_fraction':t.get('final_central_energy_fraction'),'uniform_final_central_energy_fraction':u.get('final_central_energy_fraction'),'thin_final_left_energy_fraction':t.get('final_left_energy_fraction'),'uniform_final_left_energy_fraction':u.get('final_left_energy_fraction'),'thin_final_right_energy_fraction':t.get('final_right_energy_fraction'),'uniform_final_right_energy_fraction':u.get('final_right_energy_fraction'),'thin_negative_reference_flux':t.get('negative_reference_flux'),'uniform_negative_reference_flux':u.get('negative_reference_flux'),'fx_along_x_crossing':bool(t['channels']['fx']['along_x_crossing_layers']) if 'channels' in t else None,'fw_along_x_crossing':bool(t['channels']['fw']['along_x_crossing_layers']) if 'channels' in t else None,'mean_scope':'Conditional mean of net flux received inside the common finite window. Compare the stated received fractions before interpreting it as a packet delay. A null half-input delay is not replaced by this mean.'}
        if done and r['half_input_delay'] is None:r['half_input_null_reason']='At least one member did not reach half-input transmission within the common observation window; no matched threshold delay exists.'
        r['region_partition_scope']='Raw strict regions x<-W, |x|<W and x>W; nodes exactly at region boundaries are excluded, so these diagnostic fractions are not assumed exhaustive. Full Hamiltonian/flux budgets use all nodes.'
        r['crossing_flag_scope']='fx/fw_along_x_crossing are nominal-r=0.05 flags only; actual semidiscrete group-probe flags are separate.'
        r['fx_nominal_along_x_crossing']=r['fx_along_x_crossing'];r['fw_nominal_along_x_crossing']=r['fw_along_x_crossing']
        if 'frequency_crossings' in t:
            probes=t['frequency_crossings']['near_carrier_group_probes'];r['actual_probe_fstars']=[p['f_star'] for p in probes];r['fx_near_carrier_probe_crossings']=[p['channels']['fx']['along_x_crossing'] for p in probes];r['fw_near_carrier_probe_crossings']=[p['channels']['fw']['along_x_crossing'] for p in probes]
        result['width_pairs'][width]=r;print(json.dumps({'width_pair':width,**r}),flush=True)
    result['run_inventory']={'declared_total':len(cfg['runs']),'completed_total':sum(r['status']=='completed' for r in result['runs'].values()),'new_evolutions_declared':12,'frozen_evolutions_reused':4,'new_evolutions_completed':sum(r['status']=='completed' for n,r in result['runs'].items() if n.startswith(('width_','sharp_coarse_')))}
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(result,indent=2)+'\n')
    # Completeness and numerical finiteness only; never comparator/order targets.
    if a.require_complete and result['incomplete_runs']:raise RuntimeError('Incomplete controls recorded: '+', '.join(result['incomplete_runs']))
    for n,r in result['runs'].items():
        value=r.get('max_relative_energy_error')
        if value is not None and not math.isfinite(value):raise RuntimeError('Nonfinite numerical diagnostic: '+n)
if __name__=='__main__':main()
