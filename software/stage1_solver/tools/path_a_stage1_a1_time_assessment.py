"""Assess saved matching-time and refinement operands without replaying inversions."""
import json
from pathlib import Path
import mpmath as mp
mp.mp.dps=90;d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
def emit(k,v):out[k]=v;(d/'time_assessment.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
def val(x):return mp.mpc(x['real'],x['imag'])
def enc(x):return mp.nstr(x,75)
totals=[]
for path in sorted(d.glob('time_matching_*.json')):
 data=json.loads(path.read_text());name=path.stem[len('time_matching_'):];old=json.loads((d/('retarded_complete_'+name+'.json')).read_text());rows=[]
 for key,row in data.items():
  if not key.startswith('comparison_'):continue
  for ch in range(2):
   difference=abs(val(row['CQ_minus_Bromwich'][ch]));grid=abs(val(row['CQ_grid_difference'][ch]));radius=abs(val(row['CQ_radius_difference'][ch]));full=abs(val(row['saved_Bromwich'][ch]['full']));cont=abs(val(row['saved_Bromwich'][ch]['continuum']));record={'sample':key,'channel':ch,'t_cLambda':row['t_cLambda'],'absolute_difference':enc(difference),'difference_over_1_plus_abs_full_response':enc(difference/(1+full)),'difference_over_1_plus_abs_continuum':enc(difference/(1+cont)),'CQ_grid_difference':enc(grid),'CQ_radius_difference':enc(radius),'saved_Bromwich_last_order_difference':row['saved_Bromwich'][ch]['order_difference']};rows.append(record);totals.append(record)
 emit(name+'_matching_operands',rows)
 emit(name+'_comparison',{'matched_channel_samples':len(rows),'max_absolute_difference':enc(max(mp.mpf(r['absolute_difference']) for r in rows)),'max_difference_over_1_plus_abs_full_response':enc(max(mp.mpf(r['difference_over_1_plus_abs_full_response']) for r in rows)),'max_difference_over_1_plus_abs_continuum':enc(max(mp.mpf(r['difference_over_1_plus_abs_continuum']) for r in rows)),'accuracy_scope':'These are independent discretization differences. They are not rigorous error bounds, and a finite difference is not zero.'})
 origin=old['scope']['origin_Laurent_terms'];order=max([0,*[int(t['order']) for row in origin for t in row]])
 late=[]
 for ks in ['0.01','0.1','0.5','1','2','5']:
  raw=old['time_window_k'+ks];candidates=[]
  for channel in ['FW','FR']:
   for pole in old['physical_catalog_'+channel]['root_records']:
    z=val(pole['z_over_Lambda2']);kind=pole['classification']
    # The saved real-axis isolations establish reality; a tiny imaginary
    # Newton roundoff is not interpreted as a physical growth rate.
    if kind.startswith('real '):z=mp.mpf(z.real)
    candidates.append(abs(mp.im(mp.sqrt(mp.mpf(ks)**2+z))))
  gamma=max([mp.mpf(0),*candidates]);late.append({'k_over_Lambda':ks,'physical_time_window':raw,'growth_rate_using_catalog_reality_classification':enc(gamma),'largest_origin_pole_order':order,'pole_contribution_behavior':'exponential growth from at least one counted physical pole' if gamma>0 else 'polynomial secular growth from a repeated origin pole' if order>1 else 'undamped simple massless waves plus the computed continuum and any real-frequency poles','CQ_last_grid_observed_differences':[old['CQ_comparison_k'+ks+'_t'+str(i)] for i in range(7)]})
 emit(name+'_late_time_operands',late)
emit('coverage',{'new_preparations':len(list(d.glob('time_matching_*.json'))),'matched_channel_samples':len(totals),'max_difference_over_1_plus_abs_full_response':enc(max(mp.mpf(r['difference_over_1_plus_abs_full_response']) for r in totals)),'max_difference_over_1_plus_abs_continuum':enc(max(mp.mpf(r['difference_over_1_plus_abs_continuum']) for r in totals)),'remaining_pilot':'R2a Pop-S0_m0 has the separately running direct spectral-cut inversion and its preserved long-time CQ refinements. It is not silently included in this 47-preparation aggregate.'})
