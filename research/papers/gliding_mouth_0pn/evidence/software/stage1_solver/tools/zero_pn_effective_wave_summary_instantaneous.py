"""PDE convergence and budget reduction. Read only completed, explicitly named runs."""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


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
    p=argparse.ArgumentParser();p.add_argument('--input',required=True,type=Path);p.add_argument('--output',required=True,type=Path);p.add_argument('--figure-output',required=True,type=Path);args=p.parse_args();cfg=json.loads(args.input.read_text());rows=[];data={};reduced={}
    def emit(**r):rows.append(r);print(json.dumps(r),flush=True)
    for spec in cfg['runs']:
        name=spec['name'];raw=json.loads(Path(spec['path']).read_text());data[name]=raw;r=reduce_run(raw,cfg['late_start']);reduced[name]=r
        emit(test='wave_run_summary',name=name,**{k:v for k,v in r.items() if k not in ('derived_series','final_state')})
    for pair in cfg['comparisons']:
        left,right=pair['runs'];A=[r for r in data[left]['rows'] if r['test']=='state'];B=[r for r in data[right]['rows'] if r['test']=='state'];rec=[]
        for aa,bb in zip(A,B):
            if aa['t']<cfg['late_start']:continue
            av=np.array(aa['radial_acceleration']);bv=np.array(bb['radial_acceleration']);rec.append(dict(t=aa['t'],fractional_acceleration_difference=((av-bv)/bv).tolist(),position_difference=float(np.linalg.norm(np.array(aa['X'])-bb['X']))))
        emit(test='wave_control_comparison',kind=pair['kind'],runs=pair['runs'],late_records=rec,maximum_abs_fractional_acceleration_difference=float(np.max(np.abs([r['fractional_acceleration_difference'] for r in rec]))))
    for z in ('z0','z05'):
        a=reduced[z+'_d40'];b=reduced[z+'_d80'];sa=a['final_state'];sb=b['final_state'];emit(test='wave_separation_comparison',rim_label=z,final_acceleration_ratio=(np.array(sa['radial_acceleration'])/sb['radial_acceleration']).tolist(),current_inverse_square_ratio=(sb['d']/sa['d'])**2,d40_late=a['late_means'],d80_late=b['late_means'],scope='Raw periodic measurements plus explicitly model-dependent static image/local-self-mass corrections; neither correction is a replacement trajectory.')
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
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(dict(config=cfg,rows=rows,source_sha256=sha(__file__),input_sha256={r['path']:sha(r['path']) for r in cfg['runs']}),indent=2)+'\n')
if __name__=='__main__':main()
