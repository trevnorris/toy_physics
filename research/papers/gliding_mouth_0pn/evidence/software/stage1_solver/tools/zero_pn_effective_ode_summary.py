"""Reduce the completed ODE controls without rerunning trajectories."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--figure-output',type=Path,required=True);a=p.parse_args();data=json.loads(a.input.read_text());runs=[r for r in data['rows'] if r['test']=='ode_trajectory'];rows=[]
    def emit(**row):rows.append(row);print(json.dumps(row),flush=True)
    for fine in [r for r in runs if r['steps']==256]:
        key=('rim_ratio','d_initial','radii_mode','protocol');coarse=next(r for r in runs if r['steps']==128 and all(r[k]==fine[k] for k in key));dx=max(float(np.linalg.norm(np.array(r['X'])-np.array(s['X']))) for r,s in zip(fine['trajectory'],coarse['trajectory']));dv=max(float(np.linalg.norm(np.array(r['velocity'])-np.array(s['velocity']))) for r,s in zip(fine['trajectory'],coarse['trajectory']));emit(test='ode_refinement',**{k:fine[k] for k in key},maximum_position_difference=dx,maximum_velocity_difference=dv,fine_maximum_energy_error=fine['maximum_closed_energy_error'],coarse_maximum_energy_error=coarse['maximum_closed_energy_error'],radiated_energy=fine['radiated_energy'],kinetic_transfer=fine['energy_transfer'],fine_momentum_norm=fine['maximum_momentum_norm'],fine_angular_momentum_error=fine['maximum_angular_momentum_error'])
    fig,ax=plt.subplots(1,2,figsize=(10,4.2),constrained_layout=True)
    for z in (0.,.5):
        for kind in ('relaxed','held'):
            rr=sorted([r for r in runs if r['steps']==256 and r['rim_ratio']==z and r['radii_mode']==kind and r['protocol']=='radial'],key=lambda r:r['d_initial'])
            initial=next(r for r in data['rows'] if r['test']=='initial_pair' and r['rim_ratio']==z);masses=initial['M'];G=initial['predicted_accelerations'][0]*initial['d']**2/masses[1]
            for idx,label in ((0,'initial'),(-1,'final')):
                inv=[];rat=[]
                for r in rr:
                    state=r['trajectory'][idx];inv.append(1/state['separation']);rat.append(state['acceleration'][0][0]*state['separation']**2/(G*masses[1]))
                fit=np.polyfit(inv,rat,2);emit(test='asymptotic_fit',rim_ratio=z,radii_mode=kind,phase=label,inverse_separations=inv,measured_acceleration_ratios=rat,quadratic_coefficients=fit.tolist(),intercept=float(fit[-1]),scope='Three-point free quadratic extrapolation in 1/d; no intercept target imposed.')
                if idx==-1:ax[0].plot(inv,rat,'o-',label=f'S/a={z:g}, {kind}')
    ax[0].axhline(1,color='gray',lw=.7);ax[0].set(xlabel='Inverse current separation',ylabel='Live acceleration / isolated prediction',title='Level 3A: release trajectories');ax[0].legend(fontsize=8)
    for steps in (128,256):
        r=next(r for r in runs if r['steps']==steps and r['rim_ratio']==.5 and r['radii_mode']=='relaxed' and r['protocol']=='curved' and r['d_initial']==40)
        states=r['trajectory'];e0=states[0]['E_closed'];ax[1].plot([s['t'] for s in states],[s['E_closed']-e0 for s in states],label=f'{steps} steps')
    ax[1].set(xlabel='Substrate time t',ylabel=r'$\Delta(T+V+E_{rad})$',title='Curved control: closed energy');ax[1].legend()
    for aa in ax:aa.grid(alpha=.2)
    a.figure_output.parent.mkdir(parents=True,exist_ok=True);fig.savefig(a.figure_output,dpi=180);plt.close(fig)
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps({'input':str(a.input),'rows':rows},indent=2)+'\n')
if __name__=='__main__':main()
