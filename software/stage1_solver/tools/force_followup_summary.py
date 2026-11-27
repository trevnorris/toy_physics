"""Additional group-speed susceptibility and reduction/plots of saved follow-up data."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from force_response_followup import mode,mp,w0
ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True,help='Follow-up manifest containing density, optics and live measurements');ap.add_argument('--output',type=Path,required=True,help='Directory for summary.json and force_response_followup.png');args=ap.parse_args();args.output.mkdir(parents=True,exist_ok=True);rows=[]
def emit(**r):rows.append(r);print(json.dumps(r),flush=True)
manifest=json.loads(args.input.read_text());data={s:manifest['runs'][s]['measurements']['rows'] for s in ('density','optics','live')}
for ratio in ('0.0001','0.1','0.6'):
 w=mp.mpf(ratio)*w0;eps=mp.mpf('.001');H=mp.mpf(80)
 gm=mode(w,H*mp.exp(-eps),1)[2];gp=mode(w,H*mp.exp(eps),1)[2]
 emit(test='ray_group_sensitivity',ratio=float(ratio),group_minus=float(gm),group_plus=float(gp),group_alpha=float(mp.log(gp/gm)/(2*eps)))
for protocol,T in [('pulse',10.),('pulse',40.),('pulse',160.),('harmonic',4*2*np.pi/.02)]:
 z=[r for r in data['live'] if r['test']=='live_partition' and r['protocol']==protocol and r['T']==T]
 post=[r for r in z if r['t']>=T];last=post[-1]
 emit(test='live_summary',protocol=protocol,T=T,final_energy=last['total'],post_zero_min=min(r['bare_zero_kinetic'] for r in post),post_zero_max=max(r['bare_zero_kinetic'] for r in post),final_transverse=last['transverse_acoustic'],final_gapped=last['gapped'],final_roll=last['roll_kinetic'],final_contact=last['contact'],max_full_null_kinetic=max(r['coupled_zero_kinetic'] for r in z),max_energy_error=max(abs(r['energy_work_error']) for r in z))
fig,ax=plt.subplots(2,2,figsize=(11,8),layout='constrained')
for delta in (0.,.01,.1,1.):
 z=[r for r in data['density'] if r['test']=='density_mismatch' and r['delta']==delta];ax[0,0].semilogx([r['L'] for r in z],[r['total_mass'] for r in z],'o-',label=f'delta={delta}')
ax[0,0].set(title='Order-boundary inertia: density mismatch',xlabel='Infrared scale L',ylabel='Added mass');ax[0,0].legend()
for faces in (1,2):
 z=[r for r in data['optics'] if r['test']=='guided' and r['loaded_faces']==faces]
 ax[0,1].semilogx([r['ratio'] for r in z],[r['alpha'] for r in z],'o-',label=f'{faces} loaded faces')
ax[0,1].set(title='Substrate-time phase-speed susceptibility',xlabel='omega / reference resonance',ylabel='d ln(c_phase) / d ln(H)');ax[0,1].legend()
z=[r for r in data['optics'] if r['test']=='guided' and r['loaded_faces']==1]
ax[1,0].loglog([r['ratio'] for r in z],[r['dispersion'] for r in z],'o-');ax[1,0].set(title='One-sided dispersion',xlabel='omega / reference resonance',ylabel='(c_phase - c_group) / c_phase')
z=[r for r in data['live'] if r['test']=='live_partition' and r['protocol']=='pulse' and r['T']==40]
for key in ('bare_zero_kinetic','transverse_acoustic','roll_kinetic','contact','total'):
 ax[1,1].plot([r['t'] for r in z],[r[key] for r in z],label=key)
ax[1,1].axvline(40,color='black',ls=':');ax[1,1].set(title='Live exterior: smooth pulse ends at t=40',xlabel='Substrate t',ylabel='Energy');ax[1,1].legend(fontsize=7)
out=args.output/'force_response_followup.png';fig.savefig(out,dpi=150)
(args.output/'summary.json').write_text(json.dumps(rows,indent=2)+'\n')
