"""Explicit-input reductions, asymptotic symbolic checks and scientific plots."""
import argparse,json
from pathlib import Path
import numpy as np
import sympy as s
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,nargs=3,required=True,metavar=('ACOUSTIC','VIRIAL','CONTROLS'));ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();a.output.mkdir(parents=True,exist_ok=True)
def flatten(x):
    if isinstance(x,dict):return x['float'] if set(x)=={'float','decimal'} else {k:flatten(v) for k,v in x.items()}
    if isinstance(x,list):return [flatten(v) for v in x]
    return x
A,V,K=[flatten(json.loads(p.read_text()))['rows'] for p in a.input];rows=[]
def emit(**r):rows.append(r);print(json.dumps(r),flush=True)
for label in ('rigid','gliding'):
    z=[r for r in A if r['test']==label and r['delta']==.02 and r['cs']==1 and (label=='rigid' or r['law']=='order_front_action')]
    mass='M_energy' if label=='rigid' else 'M_momentum';radii=[r['R'] for r in z]
    emit(test='radius_scaling',preparation=label,D_exponent=float(np.polyfit(np.log(radii),np.log([r['D'] for r in z]),1)[0]),M_exponent=float(np.polyfit(np.log(radii),np.log([r[mass] for r in z]),1)[0]),C_over_M_exponent=float(np.polyfit(np.log(radii),np.log([r['C_over_M'] for r in z]),1)[0]),C_over_M_first=z[0]['C_over_M'],C_over_M_last=z[-1]['C_over_M'])
controls=[r for r in A if r['test']=='spectral_control'];base=controls[1]['zero']
for r in controls:
    b=r['zero'];m=r['moving'][0];u=m['mach']
    emit(test='acoustic_accuracy',n=r['n'],box_over_R=r['box_over_R'],intake_vs_infinite=b['Q']/(4*np.pi)-1,mass_vs_infinite=b['P_over_u']/(4*np.pi/3)-1,mass_energy_vs_momentum=(2*(m['E']-b['E'])/u**2)/b['P_over_u']-1,mass_action_vs_momentum=(2*(m['L']-b['L'])/u**2)/b['P_over_u']-1,harmonic_low_vs_static=r['harmonics'][0]['M_times_cs2_over_rho_delta2_R']/b['P_over_u']-1)
emit(test='grid_refinement',Q_relative_change=base['Q']/controls[0]['zero']['Q']-1,M_relative_change=base['P_over_u']/controls[0]['zero']['P_over_u']-1)
emit(test='momentum_closure',max_absolute_defect=max(abs(r['momentum_defect']) for r in A if r['test']=='gliding'))
for eta in (0.,.1,1.):
    z=[r for r in V if r['test']=='six_decade_family' and r['eta_len']==eta];dm=np.array([r['D_over_M'] for r in z]);emit(test='virial_family',eta_len=eta,mass_ratio=z[-1]['M']/z[0]['M'],B_ratio=z[-1]['B']/z[0]['B'],D_over_M=z[0]['D_over_M'],fractional_spread=float((max(dm)-min(dm))/np.mean(dm)),kappa=z[0]['kappa'],compactness=z[0]['compactness'])
for kind in ('area','linear','conduit','speed_area','speed_linear','wall_speed_area'):
    for r in V:
        if r['test']=='sensitivity' and r['kind']==kind and r['target_mass_ratio']==1836:
            emit(test='selected_sensitivity',kind=kind,eta_first=r['first']['eta_wall'],eta_last=r['last']['eta_wall'],H=r['first']['H'],cs=r['first']['cs'],cw=r['first']['cw'],R_last=r['last']['R'],eotvos=r['eotvos'],signed_fractional_shift=r['signed_fractional_shift'])
# Far-distance capacity from recursively reflected images, independently of the hyperbolic series.
x=s.symbols('x',positive=True);q=s.Integer(1);pos=s.Integer(0);owner=0;cap=s.Integer(1)
for j in range(7):
    center=1/x if owner==0 else s.Integer(0);distance=center-pos if owner==0 else pos
    q=s.series(-q/distance,x,0,8).removeO();pos=s.series(center+(pos-center)/distance**2,x,0,8).removeO();owner=1-owner;cap+=q
cap=s.series(cap,x,0,7).removeO();rr=s.symbols('r',positive=True)
coeff=[];radius=s.Integer(1)
for n in range(1,6):
    cn=s.symbols('b'+str(n));trial=radius+cn*x**n
    force=cap.subs(x,rr*x)+rr*x*s.diff(cap,x).subs(x,rr*x)-1/rr**2
    term=s.series(force.subs(rr,trial),x,0,n+1).removeO().expand().coeff(x,n)
    val=s.solve(term,cn)[0];radius=trial.subs(cn,val);coeff.append(str(val))
intake=s.series(radius*cap.subs(x,radius*x)-1,x,0,6)
binding=s.series((radius*cap.subs(x,radius*x)+1/radius-2)/2,x,0,6)
emit(test='pair_asymptotics',capacity_per_2R=str(cap),relaxed_radius_over_R0=str(radius),relaxed_intake_fraction=str(intake),relaxed_binding_mass_fraction=str(binding),variable='x=R_isolated/d; fixed Delta, B and positive-flow-energy virial functional')
Q,eta,cs,cg,cw=s.symbols('Q eta c_s c_gamma c_w',positive=True)
A0=1/cs**2+1/cg**2;A1=2/cg**2+1/cw**2
emit(test='small_area_bound',leading_signed_shift=str(-eta*(Q-1)*A1/A0),equal_speeds=str(s.simplify((-eta*(Q-1)*A1/A0).subs({cs:1,cg:1,cw:1}))),interpretation='eta is small-state area energy / flow energy; requiring spread below epsilon constrains eta < epsilon*A0/((Q-1)*A1) only in the perturbative regime')
fig,ax=plt.subplots(2,3,figsize=(14,8),layout='constrained')
for label in ('rigid','gliding'):
 z=[r for r in A if r['test']==label and r['delta']==.02 and r['cs']==1 and (label=='rigid' or r['law']=='order_front_action')];mk='M_energy' if label=='rigid' else 'M_momentum'
 ax[0,0].loglog([r['R'] for r in z],[r[mk] for r in z],'o-',label=label)
 ax[0,1].loglog([r['R'] for r in z],[r['C_over_M'] for r in z],'o-',label=label)
ax[0,0].set(xlabel='Radius (R=3 not sampled)',ylabel='Translation inertia',title='Wall inertia versus source-field inertia');ax[0,0].legend()
ax[0,1].set(xlabel='Radius',ylabel='C / M',title='Full-recoil local action only');ax[0,1].legend()
for kind in ('area','linear'):
 for factor in (100,1836):
  z=[r for r in V if r['test']=='sensitivity' and r['kind']==kind and r['target_mass_ratio']==factor and r['first']['eta_wall']>0]
  ax[0,2].loglog([r['first']['eta_wall'] for r in z],[max(r['eotvos'],1e-16) for r in z],'o-',label=f'{kind}, mass ratio {factor}')
ax[0,2].set(xlabel='Wall / flow energy, small state',ylabel='Symmetric fractional D/M spread',title='Area breaks scaling; common linear rim preserves it');ax[0,2].legend(fontsize=7)
for kind in ('speed_linear','speed_area'):
 z=[r for r in V if r['test']=='sensitivity' and r['kind']==kind and r['target_mass_ratio']==1836];ax[1,0].semilogx([r['first']['cs'] for r in z],[r['eotvos'] for r in z],'o-',label=kind)
ax[1,0].set(xlabel='c_s / c_gamma',ylabel='Symmetric fractional D/M spread',title='Speed mismatch needs unequal energy partitions');ax[1,0].legend(fontsize=8)
for prep in ('held','relaxed'):
 z=[r for r in V if r['test']=='pair' and r['preparation']==prep];ax[1,1].loglog([1/r['d'] for r in z],[-r['intake_fraction'] for r in z],'o-',label=f'{prep} source loss');ax[1,1].loglog([1/r['d'] for r in z],[-r['binding_mass_fraction'] for r in z],'x--',label=f'{prep} binding mass loss')
ax[1,1].set(xlabel='Isolated radius / separation',ylabel='Fractional loss',title='Relaxation decouples intake from binding energy');ax[1,1].legend(fontsize=8)
for factor in (100,1836):
 z=[r for r in V if r['test']=='sensitivity' and r['kind']=='conduit' and r['target_mass_ratio']==factor];ax[1,2].semilogx([1/r['first']['H'] for r in z],[r['eotvos'] for r in z],'o-',label=f'mass ratio {factor}')
ax[1,2].set(xlabel='Small-state R / H',ylabel='Symmetric fractional D/M spread',title='Specified access-plus-4D-conduit interpolation');ax[1,2].legend()
fig.savefig(a.output/'gliding_virial_0pn.png',dpi=160)
(a.output/'summary.json').write_text(json.dumps({'rows':rows},indent=2)+'\n')
