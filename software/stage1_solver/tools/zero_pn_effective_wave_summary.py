"""PDE convergence and budget reduction. Read only completed, explicitly named runs."""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from zero_pn_effective_causal_comparator import causal_records, window_summary


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def reduce_run(data,late):
    cfg=data['config'];prep=data['rows'][0];states=[r for r in data['rows'] if r['test']=='state'];last=states[-1];first=states[0];M=np.array(prep['M_isolated']);Mb=np.array(prep['M_body']);R=np.array(prep['held_widths']);rho=cfg['rho_3'];cs=cfg['c_s'];records=[]
    for s in states:
        x=np.array(s['X']);n=(x[1]-x[0])/s['d'];ar=np.array(s['radial_acceleration']);fs=np.array(s['static_box_force_at_current_positions'])@n;mb=np.array(s['local_self_dressed_mass'])
        J=np.diag(1/(4*np.pi*R));J[0,1]=J[1,0]=1/(4*np.pi*s['d']);qo=np.linalg.solve(J,np.full(2,cfg['delta_phi']));mo=Mb+rho*qo*qo*np.diag(J)/(3*cs*cs)
        openforce=s['open_held_static_force']*np.array([1.,-1.]);forcecorrect=ar*openforce/fs;localcorrect=forcecorrect*mb/mo;norm=s['isolated_G']*M[::-1]/s['d']**2*np.array([1.,-1.])
        records.append(dict(t=s['t'],raw_G_over_isolated=(ar/norm).tolist(),acceleration_over_static_isolated_mass=(ar/(fs/M)).tolist(),acceleration_over_local_self_dressed_benchmark=(ar/(fs/mb)).tolist(),force_image_corrected_G_over_isolated=(forcecorrect/norm).tolist(),force_and_local_mass_corrected_G_over_isolated=(localcorrect/norm).tolist(),raw_transverse_fraction=float(np.max(np.linalg.norm(np.array(s['transverse_acceleration']),axis=1)/np.abs(ar)))))
    late_rows=[r for r in records if r['t']>=late]
    avg={key:np.mean([r[key] for r in late_rows],axis=0).tolist() for key in records[0] if key!='t'}
    transfer=last['T_body']-first['T_body'];energyerr=max(abs(s['E_total']-first['E_total']) for s in states);pnorm=max(float(np.linalg.norm(np.array(s['P_total'])-first['P_total'])) for s in states)
    momentum_scale=max(float(np.sum(Mb*np.linalg.norm(np.array(s['velocity']),axis=1))) for s in states)
    return dict(preparation=prep,config=cfg,late_start=late,late_means=avg,derived_series=records,kinetic_transfer=transfer,field_energy_change=last['E_field']-first['E_field'],maximum_energy_error=energyerr,maximum_energy_error_over_transfer=energyerr/max(abs(transfer),1e-300),maximum_momentum_error=pnorm,maximum_momentum_error_over_individual_body_momenta=pnorm/max(momentum_scale,1e-300),maximum_drop_residual=max(float(np.max(np.abs(s['mean_drop_residual']))) for s in states),final_state=last)


def main():
    p=argparse.ArgumentParser();p.add_argument('--input',required=True,type=Path);p.add_argument('--output',required=True,type=Path);p.add_argument('--figure-output',required=True,type=Path);p.add_argument('--causal-figure-output',type=Path);args=p.parse_args();cfg=json.loads(args.input.read_text());rows=[];data={};reduced={};causal={}
    def emit(**r):rows.append(r);print(json.dumps(r),flush=True)
    cache=json.loads(Path(cfg['causal_cache']).read_text()) if cfg.get('causal_cache') else None
    for spec in cfg['runs']:
        name=spec['name'];raw=json.loads(Path(spec['path']).read_text());data[name]=raw;r=reduce_run(raw,cfg['late_start']);reduced[name]=r
        emit(test='wave_run_summary',name=name,**{k:v for k,v in r.items() if k not in ('derived_series','final_state')})
        if cfg.get('causal_comparator',False):
            emit(test='causal_grid_preparation',name=name,N=raw['config']['N'],L=raw['config']['L'],held_widths=r['preparation']['held_widths'],initial_field_intake=r['preparation']['D_static_box'],scope='Exact frozen-partner grid gradient; proposed open self-mass comparator, not an exact solution of retarded self-history. Gaussian tails and spectral truncation smear a nominal light cone.')
            cached=[{k:v for k,v in cr.items() if k not in ('test','name')} for cr in cache['rows'] if cr['test']=='wave_causal_state' and cr['name']==name] if cache else []
            if cached:
                actual_input=sha(spec['path']);actual_module=sha(Path(__file__).with_name('zero_pn_effective_causal_comparator.py'))
                emit(test='causal_cache_provenance',name=name,input_sha256=actual_input,module_sha256=actual_module,cache_path=cfg['causal_cache'])
                if cache['input_sha256'][spec['path']]!=actual_input or cache['causal_module_sha256']!=actual_module:raise ValueError('Causal cache provenance differs from current inputs or module')
            causal[name]=cached or causal_records(raw)
            for cr in causal[name]:emit(test='wave_causal_state',name=name,**cr)
            emit(test='wave_causal_windows',name=name,pre_crossing=window_summary(causal[name],18,24,True),post_crossing=window_summary(causal[name],50,60))
    for pair in cfg['comparisons']:
        left,right=pair['runs'];A=[r for r in data[left]['rows'] if r['test']=='state'];B=[r for r in data[right]['rows'] if r['test']=='state'];rec=[]
        for aa,bb in zip(A,B):
            if aa['t']<cfg['late_start']:continue
            av=np.array(aa['radial_acceleration']);bv=np.array(bb['radial_acceleration']);rec.append(dict(t=aa['t'],fractional_acceleration_difference=((av-bv)/bv).tolist(),position_difference=float(np.linalg.norm(np.array(aa['X'])-bb['X']))))
        emit(test='wave_control_comparison',kind=pair['kind'],runs=pair['runs'],late_records=rec,maximum_abs_fractional_acceleration_difference=float(np.max(np.abs([r['fractional_acceleration_difference'] for r in rec]))))
    separation=[]
    for spec in cfg.get('separation_pairs',[dict(rim_label=z,runs=[z+'_d40',z+'_d80']) for z in ('z0','z05')]):
        left,right=spec['runs'];a=reduced[left];b=reduced[right];sa=a['final_state'];sb=b['final_state']
        open_causal=[];open_G=[]
        for run,state in ((a,sa),(b,sb)):
            R=np.array(run['preparation']['held_widths']);J=np.diag(1/(4*np.pi*R));J[0,1]=J[1,0]=1/(4*np.pi*state['d']);q=np.linalg.solve(J,np.full(2,run['config']['delta_phi']))
            mass=np.array(run['preparation']['M_body'])+run['config']['rho_3']*q*q*np.diag(J)/(3*run['config']['c_s']**2)
            aa=state['open_held_static_force']*np.array([1.,-1.])/mass;open_causal.append(aa)
            open_G.append((aa*state['d']**2/(state['isolated_G']*np.array(run['preparation']['M_isolated'])[::-1]*np.array([1.,-1.]))).tolist())
        rec=dict(test='wave_separation_comparison',rim_label=spec['rim_label'],runs=spec['runs'],L=a['config']['L'],final_time=sa['t'],final_acceleration_ratio=(np.array(sa['radial_acceleration'])/sb['radial_acceleration']).tolist(),current_inverse_square_ratio=(sb['d']/sa['d'])**2,open_held_isolated_mass_acceleration_ratio=(np.array(sa['open_held_a_with_isolated_masses'])/sb['open_held_a_with_isolated_masses']).tolist(),raw_final_G_over_isolated=[reduced[n]['derived_series'][-1]['raw_G_over_isolated'] for n in (left,right)],d40_late=a['late_means'],d80_late=b['late_means'],scope='Raw periodic measurements; fixed-separation held-width shielding remains physical. Image-corrected estimates are not replacement trajectories.')
        rec.update(open_held_static_causal_mass_acceleration_ratio=(open_causal[0]/open_causal[1]).tolist(),open_held_static_causal_mass_G_over_isolated=open_G,open_comparator_scope='Open static held-width force and its current-intake self mass at the measured separation; neither algebraic comparator is an independent causal open-domain trajectory.')
        emit(**rec);separation.append(rec)
    seq=sorted([r for r in separation if r['rim_label']=='z05'],key=lambda r:r['L'])
    if len(seq)>1:
        emit(test='raw_box_sequence',L=[r['L'] for r in seq],acceleration_ratios=[r['final_acceleration_ratio'] for r in seq],successive_acceleration_ratio_changes=np.diff([r['final_acceleration_ratio'] for r in seq],axis=0).tolist(),raw_final_G_over_isolated=[r['raw_final_G_over_isolated'] for r in seq],successive_raw_G_changes=np.diff([r['raw_final_G_over_isolated'] for r in seq],axis=0).tolist())
    fig,ax=plt.subplots(2,3,figsize=(14,7.2),constrained_layout=True)
    for name in ('z05_d40','z05_d40_dt','z05_d40_grid','z05_d40_box'):
        r=reduced[name];ss=r['derived_series'];ax[0,0].plot([s['t'] for s in ss],[s['acceleration_over_local_self_dressed_benchmark'][0] for s in ss],label=name.replace('z05_d40','base'))
    ax[0,0].axhline(1,color='gray',lw=.7);ax[0,0].set(xlabel='Substrate time t',ylabel='a₁ / local self-dressed benchmark',title='Field inertia develops dynamically');ax[0,0].legend(fontsize=8)
    for name in ('z05_d40','z05_d40_dt'):
        ss=[r for r in data[name]['rows'] if r['test']=='state'];e0=ss[0]['E_total'];ax[0,1].plot([s['t'] for s in ss],[s['E_total']-e0 for s in ss],label=name)
    ax[0,1].set(xlabel='Substrate time t',ylabel='Total energy change',title='PDE closed-energy error');ax[0,1].legend(fontsize=8)
    ss=[r for r in data['z05_d40']['rows'] if r['test']=='state']
    for field in ('P_body','P_field','P_total'):ax[1,0].plot([s['t'] for s in ss],[s[field][0] for s in ss],label=field)
    ax[1,0].set(xlabel='Substrate time t',ylabel='x momentum',title='Material + field momentum');ax[1,0].legend(fontsize=8)
    for z in ('z0','z05'):
        rr=[reduced[z+'_d40'],reduced[z+'_d80']];ax[1,1].plot([1/r['config']['separation'] for r in rr],[r['late_means']['force_and_local_mass_corrected_G_over_isolated'][0] for r in rr],'o-',label=z+', body 1')
        ax[1,1].plot([1/r['config']['separation'] for r in rr],[r['late_means']['force_and_local_mass_corrected_G_over_isolated'][1] for r in rr],'s--',label=z+', body 2')
        for i,style in ((0,'o-'),(1,'s--')):
            ax[0,2].plot([r['config']['separation'] for r in rr],[r['late_means']['raw_G_over_isolated'][i] for r in rr],style,label=f'{z}, body {i+1}')
    ax[1,1].axhline(1,color='gray',lw=.7);ax[1,1].set(xlabel='Inverse initial separation',ylabel='Corrected G / isolated G',title='Static image + local-mass correction');ax[1,1].legend(fontsize=8)
    ax[0,2].axhline(1,color='gray',lw=.7);ax[0,2].set(xlabel='Initial separation',ylabel='Raw G / isolated G',title='Raw trajectories: static image sensitivity');ax[0,2].legend(fontsize=8)
    ss=reduced['z05_d40_curved']['derived_series'];ax[1,2].plot([s['t'] for s in ss],[s['raw_transverse_fraction'] for s in ss]);ax[1,2].set(xlabel='Substrate time t',ylabel='Transverse / radial acceleration',title='Curved startup: not a steady-drag test')
    fig.suptitle('Held-width periodic PDE controls; corrected values are diagnostic estimates',fontsize=12)
    for aa in ax.flat:aa.grid(alpha=.2)
    args.figure_output.parent.mkdir(parents=True,exist_ok=True);fig.savefig(args.figure_output,dpi=180);plt.close(fig)
    if args.causal_figure_output:
        fig,ax=plt.subplots(2,2,figsize=(11,8),constrained_layout=True)
        for name in ('z05_d40_box','z05_d80_box','z05_d40_box384','z05_d80_box384'):
            if name not in causal:continue
            rr=[s for s in causal[name] if 18<=s['t']<=24]
            for i,style in ((0,'-'),(1,'--')):ax[0,0].plot([r['t'] for r in rr],[r['acceleration_over_causal_retarded_benchmark'][i] for r in rr],style,label=f'{name}, body {i+1}')
        ax[0,0].axhline(1,color='gray',lw=.6);ax[0,0].set(xlabel='Substrate time t',ylabel='a / frozen-partner causal-mass benchmark',title='Pre-crossing comparator, late window');ax[0,0].legend(fontsize=6)
        for i,style in ((0,'o-'),(1,'s--')):ax[0,1].plot([r['L'] for r in seq],[r['final_acceleration_ratio'][i] for r in seq],style,label=f'Raw, body {i+1}')
        ax[0,1].plot([r['L'] for r in seq],[r['open_held_isolated_mass_acceleration_ratio'][0] for r in seq],':',label='Open static / isolated-mass benchmark')
        for i in range(2):ax[0,1].plot([r['L'] for r in seq],[r['open_held_static_causal_mass_acceleration_ratio'][i] for r in seq],':',label=f'Open static / causal mass, body {i+1}')
        ax[0,1].set(xlabel='Box length L',ylabel='a(d=40) / a(d=80), at t=24',title='Raw box convergence, without corrections');ax[0,1].legend(fontsize=7)
        name=cfg.get('crossing_run','z05_d40_causal')
        if name in causal:
            rr=causal[name];tc=data[name]['config']['separation']/data[name]['config']['c_s']
            for i,style in ((0,'-'),(1,'--')):
                ax[1,0].plot([r['t'] for r in rr],[r['acceleration_over_causal_retarded_benchmark'][i] for r in rr],style,label=f'Frozen, body {i+1}')
                ax[1,0].plot([r['t'] for r in rr],[r['acceleration_over_instantaneous_causal_mass_benchmark'][i] for r in rr],style,label=f'Instantaneous, body {i+1}',alpha=.65)
            ax[1,0].axvline(tc,color='gray',ls=':');ax[1,0].axhline(1,color='gray',lw=.6);ax[1,0].set(xlabel='Substrate time t',ylabel='Acceleration / comparator',title='Nominal crossing; algebraic mass diagnostics');ax[1,0].legend(fontsize=7)
            for key in ('P_body','P_field','P_total'):ax[1,1].plot([r['t'] for r in rr],[r[key][0] for r in rr],label=key)
            ax[1,1].axvline(tc,color='gray',ls=':');ax[1,1].set(xlabel='Substrate time t',ylabel='x momentum',title='Momentum carried by the live field');ax[1,1].legend(fontsize=8)
        else:
            ax[1,0].text(.1,.5,'Crossing control not yet evaluated',transform=ax[1,0].transAxes);ax[1,1].axis('off')
        for aa in ax.flat:aa.grid(alpha=.2)
        args.causal_figure_output.parent.mkdir(parents=True,exist_ok=True);fig.savefig(args.causal_figure_output,dpi=180);plt.close(fig)
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(dict(config=cfg,rows=rows,source_sha256=sha(__file__),causal_module_sha256=sha(Path(__file__).with_name('zero_pn_effective_causal_comparator.py')),input_sha256={r['path']:sha(r['path']) for r in cfg['runs']}),indent=2)+'\n')
if __name__=='__main__':main()
