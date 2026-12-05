"""Independent stable-integral quadrature at the precision audit's saved nodes."""
import json
from pathlib import Path
from fractions import Fraction as F
import numpy as np
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_boundary import beta_weights
from path_a_stage1_a1_r3_stable_euclidean import StableTower,zero_beta_integrals,stable_kernel,ld
mp.mp.dps=100;D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');pilot=json.loads((D/'r3_static_pilot_eps0p1.json').read_text());grid=json.loads((D/'r3_smooth_grid_eps0p1.json').read_text());reference=json.loads((D/'r3_static_precision_audit.json').read_text());out={};species=dict(populations());forms={}
def emit(k,v):out[k]=v;(D/'r3_static_stable_samples.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
def strings(v):return np.asarray(v).astype(str).tolist()
for name in pilot['scope']['populations']:
 levels=[]
 for positive in [False,True]:
  aa=F(0);poly=[[F(0)]*3 for ch in range(2)]
  for spin,xi,m,n in species[name]:
   a,w,r=beta_weights(spin,xi);mult=n*(2 if positive and spin=='Dirac' else 1);aa+=mult*a
   for ch,p in enumerate([w,r]):poly[ch]=[x+mult*y for x,y in zip(poly[ch],p)]
   if positive and spin=='Maxwell':
    a,w,r=beta_weights('scalar','0');aa+=n*a
    for ch,p in enumerate([w,r]):poly[ch]=[x+n*y for x,y in zip(poly[ch],p)]
  levels.append((ld(aa.numerator)/aa.denominator,np.asarray([[ld(x.numerator)/x.denominator for x in p] for p in poly],dtype=ld)))
 forms[name]=levels
emit('scope',{'independent_route':'Positive proper-time I1 moments and exact integration-by-parts identities. Complete quadratic tail via Euler--Maclaurin; independent 100-digit logarithmic comparison and Gauss-order controls.','no_Fourier_replay':True,'rounding':'long double; independent differences reported, not identified with rigorous total error.'})
for mesh in [32768,65536]:
 tower=StableTower(grid[f'Richardson_N{mesh}']['positive_lambda_over_kappa2'],grid['scope']['epsilon'],64);bounds=tower.tail_bounds();emit(f'mesh{mesh}_tail_bounds',bounds)
 if not bounds['Cauchy_domain_condition']:raise ArithmeticError('EM derivative bound has no certified analytic disk.')
 for seg in [20,24,28,32]:
  k=ld(pilot[f'mesh{mesh}_degree24_segment{seg}']['sample_k'][0]);q=k*k;old={}
  for order in [24,48]:
   zero=zero_beta_integrals(q,0,order);pos=tower.beta_integrals(q,0,order);emit(f'mesh{mesh}_segment{seg}_gauss{order}_masters',{'k':str(k),'zero_I1_moments':strings(zero),'positive_I1_moments':strings(pos)})
   for name,v in forms.items():
    kernels=np.array([sum(stable_kernel(q,aa,poly[ch],mom,ch) for (aa,poly),mom in zip(v,[zero,pos])) for ch in [0,1]]);A=ld(reference[f'mesh{mesh}_Einstein']['A'][name]);regular=np.array([-k/kernels[0]+2/(A*k),k/kernels[1]-1/(A*k)]);ref=np.array(reference[f'mesh{mesh}_segment{seg}_{name}']['regular_F_100_digit'],dtype=ld);row={'K_E':strings(kernels),'regular_F':strings(regular),'minus_100_digit_logarithmic_reference':strings(regular-ref)}
    if order==48:row['Gauss48_minus_24']=strings(regular-old[name])
    old[name]=regular;emit(f'mesh{mesh}_segment{seg}_gauss{order}_{name}',row)
emit('coverage',{'nodes_per_mesh':4,'meshes':2,'populations':4,'independent_beta_quadrature_orders':[24,48],'rigorous_total_error':False})
