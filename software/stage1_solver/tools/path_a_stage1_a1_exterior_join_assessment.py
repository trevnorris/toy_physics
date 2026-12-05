"""Assess new complete-tower exterior and finite/family joining outputs."""
import json,re
from pathlib import Path
import mpmath as mp
import sympy as sy
mp.mp.dps=120;D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={};journal=(D/'exterior_join_assessment.raw.jsonl').open('x')
def num(x):return mp.mpf(str(sy.N(sy.sympify(re.sub(r'`+[0-9.]*','',str(x)).replace('*^','e'),rational=True),120)))
def txt(x):return mp.nstr(x,100)
def load(n):return json.loads((D/(n+'.json')).read_text())
def emit(k,v):
 out[k]=v;journal.write(json.dumps({'key':k,'value':v})+'\n');journal.flush();print(json.dumps({'key':k,'value':v}),flush=True)
def clean(n,wl):
 lines=[]
 for s in ['stdout','stderr']:lines += [{'stream':s,'line':i,'text':x} for i,x in enumerate((Path('_scratch/s11c/path_a_stage1_a1_'+n)/s).read_text().splitlines(),1) if '::' in x]
 emit(n+'_messages_raw',{'saved':wl['kernel_messages'],'literal_lines':lines});return not lines and int(wl['kernel_messages']['count'])==0
n='r3_sharp_real_sectors_wolfram';wl=load(n);py=load('r3_sharp_real_sectors');zero=clean(n,wl);rows=[v for k,v in wl.items() if k.endswith('_raw')];left=[num(v['left_zero_exclusion_margin']) for v in rows];right=[num(v['right_zero_exclusion_margin']) for v in rows];excess=[num(v[f'{s}_excess_over_padded_saved_upper']) for v in rows for s in ['left','right']];mono=[num(v['mass_split_monotonicity_margin']) for v in rows];radii=[v['radius'] for k,v in py.items() if k.endswith('_physical_exterior')]
emit('r3_sharp_raw',{'independent_left_margins':list(map(txt,left)),'independent_right_margins':list(map(txt,right)),'monotonicity_margins':list(map(txt,mono)),'independent_excesses':list(map(txt,excess)),'endpoint_algebra':wl['endpoint_algebra'],'Gaussian_identity':wl['Gaussian_identity'],'exterior_radii':radii})
emit('r3_sharp_assessment',{'zero_messages':zero,'physical_channel_preparations':len(rows),'minimum_left_margin':txt(min(left)),'minimum_right_margin':txt(min(right)),'minimum_monotonicity_margin':txt(min(mono)),'maximum_padded_comparison_excess':txt(max(excess)),'minimum_exterior_radius':min(radii),'maximum_exterior_radius':max(radii),'strict_independent_exclusions':zero and min(left)>0 and min(right)>0 and min(mono)>0 and max(excess)==0,'finite_R3_census_complete':False,'adjacent_R3_atlas_complete':False})
n='sharp_global_match_numeric_wolfram_pop01';wl=load(n);py=load('sharp_global_match_membership_pop01');zero=clean(n,wl);dist=[];margin=[];tails=[];reuse=[];count=0
for key,row in wl.items():
 if key.endswith('_tail_raw'):tails += [num(row['independent_margin']),num(row['lower_margin']),num(row['upper_margin'])]
 elif key.endswith('_raw'):
  count+=1;dist += list(map(num,row['distance_outside_saved_leading_box']));margin += [num(v['independent_containment_margin']) for v in row['matches']]
  if 'reused_from' in row:reuse.append({'key':key,'source':row['reused_from']})
emit('sharp_join_raw',{'Python_coverage':py['coverage'],'independent_distances':list(map(txt,dist)),'independent_containment_margins':list(map(txt,margin)),'tail_margins':list(map(txt,tails)),'reused_independent_rows':reuse})
emit('sharp_join_assessment',{'zero_messages':zero,'independent_leading_points':count,'maximum_distance_outside_saved_box':txt(max(dist)),'minimum_containment_margin':txt(min(margin)),'minimum_tail_margin':txt(min(tails)),'saved_finite_and_infinite_cover_joined':py['coverage']['all_finite_and_infinite_cover_joins_resolved'],'independent_geometric_checks_resolved':zero and max(dist)==0 and min(margin)>0 and min(tails)>0,'reused_independent_point_records':reuse,'qualification':'The reused first fixed-point calculation had no point-evaluation message; the preserved earlier run failed in a separate exact tail-endpoint subtraction. The fresh run recalculates all tail differences numerically at240 digits, without suppression.'})
emit('coverage',{'Stage_A1_complete':False,'global_R3_census_complete':False,'full_kernel_root_searches_replayed':0});(D/'exterior_join_assessment.json').write_text(json.dumps(out,indent=2)+'\n');journal.close()
