"""Assess saved response refinements; no source integrals or inversions replayed."""
import json
from pathlib import Path
import mpmath as mp
mp.mp.dps=70;d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
def val(x):return mp.mpc(x['real'],x['imag'])
def emit(k,x):out[k]=x;(d/'response_assessment.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':x}),flush=True)
for file in sorted(d.glob('dispersion_static_*.json')):
 a=json.loads(file.read_text());rows=[]
 for key,row in a.items():
  if not key.startswith('dispersion_'):continue
  e=abs(val(row['closure_difference']));scale=abs(val(row['direct_G_or_derivative']));rows.append({'key':key,'absolute':mp.nstr(e,50),'relative':mp.nstr(e/scale if scale else e,50)})
 emit(file.stem,{'closure_rows':rows,'max_relative':mp.nstr(max([mp.mpf(0),*[mp.mpf(r['relative']) for r in rows]]),50),'domain':a.get('static_potential_domain',a.get('ordinary_dispersion_and_static_domain')),'static_points':sum(k.startswith('potential_r') for k in a)})
a=json.loads((d/'retarded_r2a_pop00.json').read_text());rows=[]
for key,row in a.items():
 if key.startswith('comparison_'):
  scale=mp.mpf(row['continuum_scale']);rows.append({'key':key,'Bromwich_degree_abs_difference':mp.nstr(abs(val(row['Bromwich_degree_difference'])),50),'BDF2_abs_difference':mp.nstr(abs(val(row['BDF2_minus_Bromwich'])),50),'BDF2_relative_difference':mp.nstr(abs(val(row['BDF2_minus_Bromwich']))/scale if scale else 0,50),'BDF2_self_refinement':row['BDF2_refinement_difference']})
emit('retarded_r2a_pop00',{'rows':rows,'max_degree_difference':mp.nstr(max(mp.mpf(r['Bromwich_degree_abs_difference']) for r in rows),50),'max_BDF2_relative_difference':mp.nstr(max(mp.mpf(r['BDF2_relative_difference']) for r in rows),50)})
