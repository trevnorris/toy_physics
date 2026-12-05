"""Compare saved independent verifications; no loop integrals are replayed."""
import json,re
from pathlib import Path
import mpmath as mp
import sympy as sy
mp.mp.dps=100
d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
def emit(k,v):
 out[k]=v;(d/'response_crosschecks.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
def number(x):
 expr=sy.sympify(re.sub(r'`[0-9.]*','',x).replace('*^','e'),locals={'I':sy.I})
 return mp.mpc(str(sy.N(sy.re(expr),100)),str(sy.N(sy.im(expr),100)))
def enc(z):return {'real':mp.nstr(mp.re(z),85),'imag':mp.nstr(mp.im(z),85)}
def val(z):return mp.mpc(z['real'],z['imag'])
wl=json.loads((d/'r2_response_verify_wolfram.json').read_text());absolute=[];relative=[];shifts=[]
for key,row in wl.items():
 if 'Wolfram_residue' not in row:continue
 diff=number(row['residue_difference']);ref=number(row['Wolfram_residue']);displacement=number(row['Newton_displacement']);absolute.append(abs(diff));relative.append(abs(diff)/abs(ref));shifts.append(abs(displacement))
 emit(key,{'Wolfram_operands':row,'absolute_residue_difference':mp.nstr(abs(diff),85),'relative_residue_difference':mp.nstr(abs(diff)/abs(ref),85),'absolute_Newton_displacement':mp.nstr(abs(displacement),85)})
emit('independent_Wolfram_comparison',{'root_evaluations':len(absolute),'max_absolute_residue_difference':mp.nstr(max(absolute),85),'max_relative_residue_difference':mp.nstr(max(relative),85),'max_absolute_Newton_displacement':mp.nstr(max(shifts),85),'kernel_messages':wl['kernel_messages'],'inverse_transform_checks':{k:v for k,v in wl.items() if k.startswith('origin_inverse') or k=='simple_pole_inverse'}})
totals={'physical':0,'adjacent':0};classifications={}
for path in sorted((d/'r2_complete_catalogs').glob('*_pop[0-9][0-9].json')):
 data=json.loads(path.read_text());counts=[]
 for key,row in data.items():
  if not key.endswith('_catalog') or 'root_records' not in row:continue
  sheet='physical' if '_physical_catalog' in key else 'adjacent';totals[sheet]+=len(row['root_records']);classes={}
  for r in row['root_records']:
   z=val(r['z_over_Lambda2']);kind='real_spacelike' if abs(z.imag)<mp.mpf('1e-50') and z.real<0 else 'real_timelike' if abs(z.imag)<mp.mpf('1e-50') and z.real>0 else 'nonreal'
   classes[kind]=classes.get(kind,0)+1
  counts.append({'catalog':key,'root_records':len(row['root_records']),'count_matches':row['count_matches'],'coordinate_classes':classes})
 emit('counts_'+path.stem,counts)
emit('catalog_totals',{'records_by_sheet':totals,'scope':'Distinct stored catalog entries; opposite monodromy orientation is obtained by conjugation. Aliased sheets and the universal/degenerate origin are not additional root entries.'})
for slug in ['0p1','0p01','0p001']:
 data=json.loads((d/('r3_grid_assessment_eps'+slug+'.json')).read_text());outside=[];spectral=[]
 for key,row in data.items():
  if key.startswith('Pop-'):
   outside += [(key,*v) for v in row['outside_prior_kernel_envelopes']]
   for v in row['rows']:
    spectral += [abs(mp.mpf(v[ch]['scaled_difference'])) for ch in ['rho2','rho0s']]
 emit('R3_grid_'+slug,{'outside_prior_kernel_envelopes':outside,'max_spectral_mesh_pair_scaled_difference':mp.nstr(max(spectral),65),'resolvent_comparison':data['resolvent_comparison']})
time=json.loads((d/'retarded_complete_r2b2_pop10.json').read_text());grid=[];radius=[];degrees=[]
for key,row in time.items():
 if key.startswith('CQ_comparison'):
  grid += [abs(val(v)) for v in row['grid_difference']];radius += [abs(val(v)) for v in row['radius_difference']]
 if key.startswith('Bromwich_') and row['order_difference'] is not None:degrees.append(abs(mp.mpf(row['order_difference'])))
emit('first_refined_time_case',{'preparation':'R2b2 Pop-D_m0','max_CQ_grid_difference':mp.nstr(max(grid),65),'max_CQ_radius_difference':mp.nstr(max(radius),65),'max_observed_Bromwich_order_difference_including_intermediate_orders':mp.nstr(max(degrees),65),'matching_time_comparison':'Still separate; the original CQ and Bromwich sampling grids differ.'})
