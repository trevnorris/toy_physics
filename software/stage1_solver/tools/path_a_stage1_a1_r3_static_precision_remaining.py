"""New precision audit at saved static interpolation nodes; no Fourier replay."""
import json,argparse
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import logarithm_moments,curvature_moments,populations
from path_a_stage1_a1_r2_boundary import beta_weights
from path_a_stage1_a1_r3_smooth_response import SmoothTower
p=argparse.ArgumentParser();p.add_argument('--grid',type=Path,required=True);p.add_argument('--prior',type=Path,required=True);p.add_argument('--output',type=Path,required=True);args=p.parse_args();mp.mp.dps=100;grid=json.loads(args.grid.read_text());pilot=json.loads(args.prior.read_text());mass=pilot['scope'].get('base_mass_over_kappa','0');mass2=mp.mpf(mass)**2;out={}
def txt(x):return mp.nstr(mp.re(x),85)
def emit(k,v):out[k]=v;args.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
def rat(x):return mp.mpf(x.numerator)/x.denominator
species=dict(populations());names=pilot['scope']['populations'];forms={}
for name in names:
 levels=[]
 for positive in [False,True]:
  aa=F(0);poly=[[F(0)]*3 for _ in range(2)]
  for spin,xi,m,n in species[name]:
   az,w,r=beta_weights(spin,xi);mult=n*(2 if positive and spin=='Dirac' else 1);aa+=az*mult
   for ch,p in enumerate([w,r]):poly[ch]=[x+mult*y for x,y in zip(poly[ch],p)]
   if positive and spin=='Maxwell':
    az,w,r=beta_weights('scalar','0');aa+=n*az
    for ch,p in enumerate([w,r]):poly[ch]=[x+n*y for x,y in zip(poly[ch],p)]
  levels.append((rat(aa),[list(map(rat,p)) for p in poly]))
 forms[name]=levels
emit('scope',{'source':str(args.prior),'precision_dps':100,'method':'High-precision exact logarithmic moments for all 2048 saved finite eigenvalues, and high-precision complete quadratic log-Gamma tail. Only selected existing interpolation nodes are independently evaluated.','Fourier_replay':False,'finite_eigenvalue_status':'Saved comparison estimates; this audits arithmetic, not continuum eigenvalue error.'})
for mesh in [32768,65536]:
 lam=list(map(mp.mpf,grid[f'Richardson_N{mesh}']['positive_lambda_over_kappa2']));tower=SmoothTower(grid[f'Richardson_N{mesh}']['positive_lambda_over_kappa2'],grid['scope']['epsilon']);ap=sum((x+2)*mp.log(x+2)-2*(x+1)*mp.log(x+1)+x*mp.log(x) for x in [v+mass2 for v in lam])+mp.re(tower.tail_I1(mass2));izero=2*mp.log(2) if mass2==0 else (mass2+2)*mp.log(mass2+2)-2*(mass2+1)*mp.log(mass2+1)+mass2*mp.log(mass2);As={name:v[0][0]*izero+v[1][0]*ap for name,v in forms.items()};emit(f'mesh{mesh}_Einstein',{'positive_I1':txt(ap),'A':{name:txt(v) for name,v in As.items()},'A_minus_saved':{name:txt(v-mp.mpf(pilot[f'mesh{mesh}_Einstein']['A'][name])) for name,v in As.items()}})
 for seg in [20,24,28,32]:
  saved=pilot[f'mesh{mesh}_degree24_segment{seg}'];k=mp.mpf(saved['sample_k'][0]);q=k*k;finite=[mp.mpf(0)]*3
  for x in lam:
   parts=[logarithm_moments(x+mass2+j,q) for j in [0,1,2]]
   for ell in range(3):finite[ell]+=-parts[0][ell]+2*parts[1][ell]-parts[2][ell]
  tail=[mp.quad(lambda b:b**(2*ell)*tower.tail_I0(mass2+(1-b*b)*q/4),[0,mp.mpf('.5'),mp.mpf('.9'),1]) for ell in range(3)];positive=[x+y for x,y in zip(finite,tail)];zero=curvature_moments('R2b2',mass,q);emit(f'mesh{mesh}_segment{seg}_masters',{'k':txt(k),'positive_finite_moments':list(map(txt,finite)),'positive_tail_moments':list(map(txt,tail)),'zero_mode_moments':list(map(txt,zero))})
  for i,name in enumerate(names):
   v=forms[name];C,B=[sum(v[0][1][ch][l]*zero[l]+v[1][1][ch][l]*positive[l] for l in range(3)) for ch in [0,1]];A=As[name];Fv=[-2*k*C/(A*(A/2-q*C)),-6*k*B/(A*(A+6*q*B))];old=list(map(mp.mpf,saved['regular_F_samples'][0][i]));emit(f'mesh{mesh}_segment{seg}_{name}',{'regular_F_100_digit':list(map(txt,Fv)),'saved_long_double_F':list(map(txt,old)),'differences':list(map(txt,[x-y for x,y in zip(Fv,old)]))})
emit('coverage',{'nodes_per_mesh':4,'meshes':2,'population_channels_per_node':8,'whole_Fourier_error_bound':False})
