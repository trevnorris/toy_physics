"""Compare already completed independent engines; no integrals or spectra replayed."""
import json,re
from pathlib import Path
import mpmath as mp
mp.mp.dps=90
d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
def read(n):return json.loads((d/(n+'.json')).read_text())
def number(s):return mp.mpf(re.sub(r'`[0-9.]*','',str(s)).replace('*^','e'))
def emit(k,v):out[k]=v;(d/'completed_verifications.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
errors=[];rel=[]
for slug,mass in [('m0','0'),('m0p1','1/10'),('m1','1'),('m10','10')]:
 py=read('portal_p1_'+slug);pt=read('p1_pt_clean_'+slug);pv=read('p1_pv_massless_recombine') if mass=='0' else read('p1_pv_remaining_wolfram')
 for key,row in py.items():
  if not key.endswith('_dps60'):continue
  short=key[:-6];wl=pt[short] if short.startswith('PT') else pv[short if mass=='0' else 'mass_'+mass+'_'+short];v=number(row['speed_coefficient']);w=number(wl['speed_coefficient']);err=abs(v-w);r=err/max(abs(v),abs(w));errors.append(err);rel.append(r)
  emit('P1_'+slug+'_'+short,{'Python':row,'Wolfram':wl,'speed_difference':mp.nstr(v-w,80),'relative_difference':mp.nstr(r,80),'bound_difference':mp.nstr(number(row['g_bound_one_loop'])-number(wl['g_bound_one_loop']),80)})
emit('P1_comparison',{'cases':len(errors),'max_absolute_difference':mp.nstr(max(errors),80),'max_relative_difference':mp.nstr(max(rel),80)})
a=read('r3_spectrum');b=read('r3_wolfram_sturm')
for eps,frac in [('0.1','1/10'),('0.01','1/100'),('0.001','1/1000')]:
 py=a['eps_'+eps+'_FEM_256']['lambda_over_kappa2'];wl=b['spectrum_eps'+frac+'_N256']['retained_eigenvalues'];pairs=[{'n':i,'Python':x,'Wolfram':y,'difference':mp.nstr(number(x)-number(y),50)} for i,(x,y) in enumerate(zip(py,wl))];emit('R3_eps'+eps,{'operator':'Same 256-element weighted-f Galerkin operator independently assembled; this is an engine comparison, not a continuum error estimate.','modes':pairs,'max_absolute_difference':mp.nstr(max(abs(number(p['difference'])) for p in pairs),50),'max_relative_nonzero_difference':mp.nstr(max(abs(number(p['difference'])/number(p['Wolfram'])) for p in pairs[1:]),50)})
emit('zero_message_operands',{n:read(n)['kernel_messages'] for n in ['p1_pt_clean_m0','p1_pt_clean_m0p1','p1_pt_clean_m1','p1_pt_clean_m10','p1_pv_remaining_wolfram','p1_pv_massless_recombine','r3_wolfram_sturm']})
emit('sharp_Rouche_independent_Wolfram',b['sharp_scalar_Rouche_constants'])
