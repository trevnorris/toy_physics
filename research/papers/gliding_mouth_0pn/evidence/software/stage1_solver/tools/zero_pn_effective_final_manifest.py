"""Collect completed M3 evidence and numerical controls. Does not launch solvers."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);args=ap.parse_args();cfg=json.loads(args.input.read_text());runs=[];rows=[]
    def emit(**r):rows.append(r);print(json.dumps(r),flush=True)
    for entry in cfg['runs']:
        folder=Path(entry['log']);iv=json.loads((folder/'invocation.json').read_text());oc=json.loads((folder/'outcome.json').read_text());ef=json.loads((folder/'effective-limits.json').read_text())
        artifact=json.loads(Path(entry['result']).read_text())
        source_path=entry.get('pinned_source',iv['command'][1])
        emit(test='run_provenance',name=entry['name'],exit_code=oc['exitCode'],recorded_source_sha256=artifact.get('source_sha256'),current_source_sha256=sha(source_path),available_pinned_source=source_path,recorded_predeclaration_sha256=artifact.get('predeclaration_sha256'),swap_max_bytes=iv['swapMax'],wall_deadline_seconds=iv['wallDeadlineSeconds'],inactivity_deadline_seconds=iv['inactivityDeadlineSeconds'])
        runs.append(dict(name=entry['name'],result_path=entry['result'],result_sha256=sha(entry['result']),guarded_command=['python3','scripts/s11c_guarded_run.py','--pool',iv['pool'],'--memory-gib',str(iv['memoryMax']//(1024**3)),'--log-directory',str(folder),'--']+iv['command'],literal_stdout=(folder/'stdout').read_text(),literal_stderr=(folder/'stderr').read_text(),exit_code=oc['exitCode'],memory_max_bytes=iv['memoryMax'],swap_max_bytes=iv['swapMax'],effective_memory_max=ef['memory.max'],effective_swap_max=ef['memory.swap.max'],wall_deadline_seconds=iv['wallDeadlineSeconds'],inactivity_deadline_seconds=iv['inactivityDeadlineSeconds']))
    ode=json.loads(Path(cfg['ode']).read_text());trajectories=[r for r in ode['rows'] if r['test']=='ode_trajectory'];fine=[r for r in trajectories if r['steps']==256];pred=json.loads(Path(cfg['predictions']).read_text())
    emit(test='ode_budget_extrema',trajectory_count=len(trajectories),max_energy_error=max(r['maximum_closed_energy_error'] for r in trajectories),max_momentum_norm=max(r['maximum_momentum_norm'] for r in trajectories),max_angular_momentum_error=max(r['maximum_angular_momentum_error'] for r in trajectories))
    for group in pred['groups']:
        z=group['rim_ratio'];M=np.array([r['M'] for r in group['isolated']]);R0=np.array([r['R'] for r in group['isolated']]);G=group['isolated'][0]['G_eff'];a=2*np.pi*ode['config']['rho_3']*ode['config']['delta_phi']**2;B=(1+z)*a*R0**2
        for kind in ('relaxed','held'):
            for protocol in ('radial','swap','curved'):
                selected=sorted([r for r in fine if r['rim_ratio']==z and r['radii_mode']==kind and r['protocol']==protocol],key=lambda r:r['d_initial']);obs=[]
                for r in selected:
                    s=r['trajectory'][-1];x=np.array(s['X']);n=(x[1]-x[0])/s['separation'];ar=np.array(s['acceleration'])@n;ratio=ar*s['separation']**2/(G*M[::-1]*np.array([1.,-1.]));stationarity=[]
                    if kind=='relaxed':
                        for ss in r['trajectory']:
                            R=np.array(ss['R']);q=np.array(ss['D'])/ode['config']['rho_3'];gr=ode['config']['rho_3']*q*q/(8*np.pi*R*R)+z*a-B/(R*R);stationarity.append(float(np.max(np.abs(gr))))
                    obs.append(dict(initial_d=r['d_initial'],current_d=s['separation'],acceleration_ratios=ratio.tolist(),maximum_sampled_radius_stationarity_residual=max(stationarity) if stationarity else None,radiated_energy=r['radiated_energy'],kinetic_transfer=r['energy_transfer']))
                inv=[1/r['current_d'] for r in obs];coefs=[np.polyfit(inv,[r['acceleration_ratios'][i] for r in obs],2).tolist() for i in range(2)]
                emit(test='ode_all_protocol_asymptotics',rim_ratio=z,radii_mode=kind,protocol=protocol,observations=obs,quadratic_coefficients_by_body=coefs)
    wave=json.loads(Path(cfg['wave_summary']).read_text());wr=[r for r in wave['rows'] if r['test']=='wave_run_summary'];controls=[r for r in wave['rows'] if r['test']=='wave_control_comparison']
    emit(test='wave_budget_extrema',case_count=len(wr),maximum_energy_error=max(r['maximum_energy_error'] for r in wr),maximum_relative_energy_error_over_transfer=max(r['maximum_energy_error_over_transfer'] for r in wr),maximum_momentum_error=max(r['maximum_momentum_error'] for r in wr),maximum_mean_drop_error=max(r['maximum_drop_residual'] for r in wr))
    for r in wr:emit(test='wave_interpretation_inputs',name=r['name'],late_means=r['late_means'],maximum_energy_error=r['maximum_energy_error'],maximum_relative_energy_error_over_transfer=r['maximum_energy_error_over_transfer'],static_image_force_ratio=r['preparation']['box_force_ratio_to_open'])
    for r in controls:emit(test='wave_resolution_bound',kind=r['kind'],runs=r['runs'],maximum_abs_fractional_acceleration_difference=r['maximum_abs_fractional_acceleration_difference'])
    for r in wave['rows']:
        if r['test']=='wave_separation_comparison' and r['rim_label']=='z05':
            raw_G=np.array(r['raw_final_G_over_isolated']);reference_G=np.array(r['open_held_static_causal_mass_G_over_isolated'])
            emit(test='raw_open_reference_discrepancies',L=r['L'],raw_G_minus_open_static_causal_G=(raw_G-reference_G).tolist(),fractional_G_difference_from_open_static_causal_reference=(raw_G/reference_G-1).tolist(),fractional_acceleration_ratio_difference_from_open_static_causal_reference=(np.array(r['final_acceleration_ratio'])/r['open_held_static_causal_mass_acceleration_ratio']-1).tolist(),scope='Diagnostic difference from a static algebraic reference at observed separations, not an image correction or exact causal infinite-domain error bound.')
        if r['test'] in ('wave_causal_windows','raw_box_sequence'):
            emit(**r)
        if r['test']=='wave_causal_state' and r['t']==0:
            entry=next(e for e in wave['config']['runs'] if e['name']==r['name']);raw=json.loads(Path(entry['path']).read_text());prep=raw['rows'][0];s=next(v for v in raw['rows'] if v['test']=='state')
            expected=np.array(prep['static_force_box'])*np.array(s['D'])[:,None]/np.array(prep['D_static_box'])[:,None];measured=np.array(r['F_ret_box'])
            emit(test='frozen_initial_gradient_crosscheck',name=r['name'],exact_grid_frozen_force=measured.tolist(),independent_initial_solver_force_rescaled_to_live_D=expected.tolist(),maximum_absolute_difference=float(np.max(np.abs(measured-expected))))
    if cfg.get('prior_wave_summary'):
        prior=json.loads(Path(cfg['prior_wave_summary']).read_text());old={r['name']:r for r in prior['rows'] if r['test']=='wave_run_summary'};new={r['name']:r for r in wave['rows'] if r['test']=='wave_run_summary'}
        emit(test='preserved_instantaneous_records',unchanged_by_run={n:old[n]==new[n] for n in old},unchanged_raw_input_hashes={p:h==wave['input_sha256'][p] for p,h in prior['input_sha256'].items()})
    for spec in wave['config']['runs']:
        raw=json.loads(Path(spec['path']).read_text());states=[r for r in raw['rows'] if r['test']=='state'];largest=max(states,key=lambda s:np.max(np.abs(s['mean_drop_residual'])))
        emit(test='constraint_peak_location',name=spec['name'],time=largest['t'],mean_drop_residual=largest['mean_drop_residual'],integrator_maximum_position_constraint_residual=raw['rows'][-1]['maximum_position_constraint_residual'])
    paths=cfg['sources']+[str(args.input),str(Path(__file__))]+sorted(str(p) for p in Path(cfg['wave_config_directory']).glob('*.json'))
    result=dict(base_commit=cfg['base_commit'],review_status='Uncommitted author calculations; formal two-leg review pending',predecessors=[dict(path=p,sha256=sha(p)) for p in cfg['predecessors']],source_sha256={p:sha(p) for p in paths},runs=runs,derived_rows=rows,figures=[dict(path=p,sha256=sha(p)) for p in cfg['figures']],scope='ODE leading isolated kinetic term plus unexpanded static energy and live equilibrium radii; PDE full constrained carrier dynamics with held widths and periodic return. Frozen-grid forces and open self-mass are postprocessed causal comparators evaluated on observed positions and intakes, not exact self-history solutions or replacement trajectories.')
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
