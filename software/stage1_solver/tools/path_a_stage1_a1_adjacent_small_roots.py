"""Locate only six unresolved small-mass roots, reusing all completed catalogs."""
import json
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_sheet_kernel import SheetKernel
mp.mp.dps=90;d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
def enc(z):return {'real':mp.nstr(mp.re(z),80),'imag':mp.nstr(mp.im(z),80)}
def val(o):return mp.mpc(o['real'],o['imag'])
def emit(k,v):out[k]=v;(d/'adjacent_small_roots.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
for reg in ['R2a','R2b2','R2b3']:
 prior=d/f'roots_exact_adjacent_{reg.lower()}_pop01.json';old=json.loads(prior.read_text());model=SheetKernel(reg,dict(populations())['Pop-S0_m0.01'])
 for key in old['coverage']['unmatched_catalogs']:
  row=old[key];ch=0 if '_FW_' in key else 1;crossed=F(key.split('_across_through_m2_')[1].split('_catalog')[0]);roots=[val(v['z_over_Lambda2']) for v in row['root_records']];scale=abs(roots[0]);new=[]
  def kernel(z):return model.K(z,crossed)[ch]
  def deflated(z):return kernel(z)/(z*mp.fprod(z-r for r in roots))
  emit(key+'_operands',{'prior':str(prior),'previous_count':len(roots),'target':row['target_count'],'seed_scale':mp.nstr(scale,80),'difference_from_prior_instrument':'The secant step scales with the seed radius; it no longer jumps from a 1e-6 seed to a 1e-4 step.'})
  for multiplier in ['.25','.5','1','2','4','10']:
   for angle in [2,4,-2,-4,1,-1,3,-3,5,-5]:
    seed=scale*mp.mpf(multiplier)*mp.exp(1j*mp.pi*angle/6)
    try:
     z=mp.findroot(deflated,(seed,seed+scale*mp.mpc('.01','.02')),tol=mp.mpf('1e-70'),maxsteps=150)
     if abs(z)<mp.mpf('1e-40') or any(abs(z-r)<mp.mpf('1e-35') for r in roots):continue
     value=kernel(z);derivative=mp.diff(kernel,z);r={'z_over_Lambda2':enc(z),'residue_times_hLambda2':enc(1/derivative),'kernel_residual':enc(value),'Newton_displacement':enc(value/derivative),'omega_over_cLambda':{k:{'plus':enc(mp.sqrt(mp.mpf(k)**2+z)),'minus':enc(-mp.sqrt(mp.mpf(k)**2+z)),'plus_Im_sign':int(mp.sign(mp.im(mp.sqrt(mp.mpf(k)**2+z))))} for k in ['0.01','0.1','0.5','1','2','5']},'sheet':'Oriented +1 threshold-prefix monodromy through mass squared '+str(crossed),'opposite_orientation':{'z':enc(mp.conj(z)),'residue':enc(mp.conj(1/derivative))}};emit(key+'_candidate'+str(len(new)),r)
     if abs(value/derivative)<mp.mpf('1e-60')*(1+abs(z)):roots.append(z);new.append(r)
     if len(roots)==row['target_count']:break
    except (ValueError,ZeroDivisionError,OverflowError):pass
   if len(roots)==row['target_count']:break
  emit(key+'_refinement',{'prior_count':row['located_count'],'additional_roots':new,'total':len(roots),'target':row['target_count'],'count_matches':len(roots)==row['target_count']})
