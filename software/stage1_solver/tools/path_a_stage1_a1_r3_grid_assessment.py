"""Compare new R3-smooth estimates to preserved mesh and variational envelopes."""
import argparse,json
from pathlib import Path
import mpmath as mp
p=argparse.ArgumentParser();p.add_argument('--slug',required=True);a=p.parse_args();mp.mp.dps=70;d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');new=json.loads((d/('r3_smooth_grid_eps'+a.slug+'.json')).read_text());bounds=json.loads((d/('r3_kernel_bounds_eps'+a.slug+'.json')).read_text());spectral=json.loads((d/('r3_brackets_eps'+a.slug+'.json')).read_text());out={}
def emit(k,v):out[k]=v;(d/('r3_grid_assessment_eps'+a.slug+'.json')).write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
lam=new['Richardson_N65536']['positive_lambda_over_kappa2'];lo=spectral['lower_eigen_brackets_N1024']['brackets'][1:81];hi=spectral['upper_eigen_brackets_N1024']['brackets'][1:81];emit('first80_spectral_operands',[{'mode':i+1,'estimate':x,'lower':l['lower'],'upper':h['upper'],'inside':mp.mpf(l['lower'])<=mp.mpf(x)<=mp.mpf(h['upper'])} for i,(x,l,h) in enumerate(zip(lam,lo,hi))])
for key,row in new.items():
 if not key.startswith('population_') or not key.endswith('_N65536'):continue
 pop=key[len('population_'):-len('_N65536')];prior=new['population_'+pop+'_N32768'];envelope=bounds['smooth_'+pop+'_N1024'];records=[]
 for r,pv,b in zip(row['rows'],prior['rows'],envelope['rows']):
  item={'q':r['Q2_or_s_over_kappa2']}
  for name,oldkey in [('K2_E','K2_E_over_hkappa4_enclosure'),('K0s_E','K0s_E_over_hkappa4_enclosure')]:
   x=mp.mpf(r[name]['real']);y=mp.mpf(pv[name]['real']);low,high=map(lambda z:mp.mpf(str(z)),b[oldkey]);item[name]={'value':str(x),'mesh_pair_difference':mp.nstr(x-y,50),'prior_envelope':b[oldkey],'inside_prior_envelope':low<=x<=high}
  for name in ['rho2','rho0s']:
   x=mp.mpf(r[name]);y=mp.mpf(pv[name]);item[name]={'value':r[name],'mesh_pair_difference':mp.nstr(x-y,50),'scaled_difference':mp.nstr(abs(x-y)/(1+abs(x)),50)}
  records.append(item)
 emit(pop,{'A_over_hkappa2':row['A_over_hkappa2'],'A_pair_difference':mp.nstr(mp.mpf(row['A_over_hkappa2'])-mp.mpf(prior['A_over_hkappa2']),50),'rows':records,'outside_prior_kernel_envelopes':[(i,ch) for i,r in enumerate(records) for ch in ['K2_E','K0s_E'] if not r[ch]['inside_prior_envelope']]})
if 'r3_resolvent_eps'+a.slug:
 old=json.loads((d/('r3_resolvent_eps'+a.slug+'.json')).read_text());zero=2*mp.log(2);moment=mp.mpf(new['EH_mass0_N65536']['positive_KK_moment'])+zero;row=old['moment_N8192_q64'];emit('resolvent_comparison',{'new_total_I1':mp.nstr(moment,60),'preserved_full_discrete_resolvent':row,'difference':mp.nstr(moment-mp.mpf(row['smooth_I1_sum_over_kappa2']),60),'new_tail_I1_enclosure':new['EH_mass0_N65536']['tail_I1_comparison_enclosure']})
