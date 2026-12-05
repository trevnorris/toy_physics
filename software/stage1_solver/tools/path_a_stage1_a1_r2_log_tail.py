#!/usr/bin/env python3
"""Refine only the unresolved logarithmically slow dispersion integrals."""
import json
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_r2_response import Response,rat
from path_a_stage1_a1_metric_kernel import populations
mp.mp.dps=70;d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');outer=json.loads((d/'r2_outer.json').read_text());out={}
def enc(z):return {'real':mp.nstr(mp.re(z),65),'imag':mp.nstr(mp.im(z),65)}
def val(o):return mp.mpc(o['real'],o['imag'])
def emit(k,v):out[k]=v;(d/'r2_log_tail.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
for i,(name,species) in enumerate(populations()):
 model=Response('R2b2',species,outer,name);p=d/f'dispersion_static_r2b2_pop{i:02d}.json'
 if not p.exists():p=d/f'dispersion_static_r2b2_pop{i:02d}_admitted.json'
 saved=json.loads(p.read_text())
 if model.A==0:continue
 nodes=sorted({mp.mpf(0),mp.mpf('.0001'),mp.mpf('.001'),mp.mpf('.01'),mp.mpf('.1'),mp.mpf('.5'),mp.mpf(1),mp.mpf(2),mp.mpf(4),mp.mpf(8),mp.mpf(16),mp.mpf(32),mp.mpf(128),mp.mpf(512),*[2*mp.sqrt(rat(m)) for m in model.entries if m>0]})
 for ch,channel in enumerate(['FW','FR']):
  first=next(v for v in model.series[ch] if v[1]!=0 or v[2]!=0)
  if first[0]!=0 or first[2]==0:continue
  emit(name+'_'+channel+'_asymptotic',{'K_leading_constant':enc(first[1]),'K_leading_log':enc(first[2]),'tail_variable':'u=log(mu), s=exp(2u); integrand=-2 rho(s)/(1-z/s).','domain':'Only derivative-zero dispersion integrals with a logarithmically decaying inverse are refined. Completed derivative sum rules, poles and static potentials are reused.'})
  for qs in ['0.1','1','10']:
   z=-mp.mpf(qs);old=saved['dispersion_'+channel+'_q'+qs+'_derivative0']
   finite,ef=mp.quad(lambda mu:0 if mu==0 else 2*mu*model.rho(mu*mu,ch)/(z-mu*mu),nodes,error=True,maxdegree=8)
   def tail(u):
    if mp.isinf(u):return mp.mpf(0)
    s=mp.exp(2*u);return -2*model.rho(s,ch)/(1-z/s)
   value,et=mp.quad(tail,[mp.log(512),mp.log(model.asymptotic_switch)/2,mp.mpf(100),mp.inf],error=True,maxdegree=8);total=finite+value;direct=val(old['direct_G_or_derivative']);poles=val(old['pole_terms']);contact=val(old['fixed_contact']);emit(name+'_'+channel+'_q'+qs,{'finite_integral':enc(finite),'log_variable_tail_integral':enc(value),'total_continuum':enc(total),'finite_error_estimate':mp.nstr(ef,20),'tail_error_estimate':mp.nstr(et,20),'saved_poles':old['pole_terms'],'saved_direct':old['direct_G_or_derivative'],'closure_difference':enc(total+poles+contact-direct),'old_closure_difference':old['closure_difference']})
