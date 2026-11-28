"""Plot saved measurements with explicit input and output paths."""
import argparse,json
from pathlib import Path
import numpy as np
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
print(json.dumps({'input_files':[str(p) for p in a.input],'row_counts':[len(A),len(V),len(K)]}),flush=True)
fig,ax=plt.subplots(2,3,figsize=(14,8),layout='constrained')
for label in ('rigid','gliding'):
 z=[r for r in A if r['test']==label and r['delta']==.02 and r['cs']==1 and (label=='rigid' or r['law']=='order_front_action')];mk='M_energy' if label=='rigid' else 'M_momentum'
 ax[0,0].loglog([r['R'] for r in z],[r[mk] for r in z],'o-',label=label)
 ax[0,1].loglog([r['R'] for r in z],[r['C_over_M'] for r in z],'o-',label=label)
ax[0,0].set(xlabel='Radius (R=3 not sampled)',ylabel='Translation inertia',title='Rigid wall versus source-field inertia');ax[0,0].legend();ax[0,0].set_xticks([1,2,4,8],labels=['1','2','4','8']);ax[0,0].minorticks_off()
ax[0,1].set(xlabel='Radius',ylabel='C / M',title='Full-recoil local action only');ax[0,1].legend();ax[0,1].set_xticks([1,2,4,8],labels=['1','2','4','8']);ax[0,1].minorticks_off()
for kind in ('area','linear'):
 for factor in (100,1836):
  z=[r for r in V if r['test']=='sensitivity' and r['kind']==kind and r['target_mass_ratio']==factor and r['first']['eta_wall']>0]
  ax[0,2].loglog([r['first']['eta_wall'] for r in z],[max(r['eotvos'],1e-16) for r in z],'o-',label=f'{kind}, mass ratio {factor}')
ax[0,2].set(xlabel='Wall / flow energy, small state',ylabel='Symmetric fractional D/M spread',title='Area versus common linear rim');ax[0,2].legend(fontsize=7);ax[0,2].text(.03,.05,'Values below 1e-16 shown at plot floor',transform=ax[0,2].transAxes,fontsize=8)
for kind in ('speed_linear','speed_area'):
 z=[r for r in V if r['test']=='sensitivity' and r['kind']==kind and r['target_mass_ratio']==1836];ax[1,0].semilogx([r['first']['cs'] for r in z],[r['eotvos'] for r in z],'o-',label=kind)
ax[1,0].set(xlabel='c_s / c_gamma',ylabel='Symmetric fractional D/M spread',title='Speed mismatch with unequal partitions');ax[1,0].legend(fontsize=8)
for prep in ('held','relaxed'):
 z=[r for r in V if r['test']=='pair' and r['preparation']==prep];ax[1,1].loglog([1/r['d'] for r in z],[-r['intake_fraction'] for r in z],'o-',label=f'{prep} source loss');ax[1,1].loglog([1/r['d'] for r in z],[-r['binding_mass_fraction'] for r in z],'x--',label=f'{prep} binding mass loss')
ax[1,1].set(xlabel='Isolated radius / separation',ylabel='Fractional loss',title='Intake versus binding-energy loss');ax[1,1].legend(fontsize=8)
for factor in (100,1836):
 z=[r for r in V if r['test']=='sensitivity' and r['kind']=='conduit' and r['target_mass_ratio']==factor];ax[1,2].semilogx([1/r['first']['H'] for r in z],[r['eotvos'] for r in z],'o-',label=f'mass ratio {factor}')
ax[1,2].set(xlabel='Small-state R / H',ylabel='Symmetric fractional D/M spread',title='Access + conduit crossover');ax[1,2].legend()
fig.savefig(a.output/'gliding_virial_0pn.png',dpi=160)
