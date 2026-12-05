"""Assess the first new sharp bilayer outer contour and exact cut signs."""
import json,re
from pathlib import Path
import mpmath as mp
import sympy as sy
mp.mp.dps=120;D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={};journal=(D/'r3_sharp_outer_assessment.raw.jsonl').open('x')
def num(x):return mp.mpf(str(sy.N(sy.sympify(re.sub(r'`+[0-9.]*','',str(x)).replace('*^','e'),rational=True),120)))
def emit(k,v):
 out[k]=v;journal.write(json.dumps({'key':k,'value':v})+'\n');journal.flush();print(json.dumps({'key':k,'value':v}),flush=True)
clean=[]
for name in ['r3_sharp_cut_sign_wolfram','r3_sharp_outer_wolfram_eps0p1_pop00']:
 d=json.loads((D/(name+'.json')).read_text());lines=[]
 for stream in ['stdout','stderr']:lines += [t for t in (Path('_scratch/s11c/path_a_stage1_a1_'+name)/stream).read_text().splitlines() if '::' in t]
 emit(name+'_message_raw',{'saved':d['kernel_messages'],'literal_lines':lines});clean.append(not lines and int(d['kernel_messages']['count'])==0)
sign=json.loads((D/'r3_sharp_cut_sign_wolfram.json').read_text());res=list(sign['identities'].values());res += [v['derivative_residual'] for v in sign.values() if isinstance(v,dict) and 'derivative_residual' in v];emit('cut_algebra_raw',{'residuals':res,'FW_Proca':sign['Proca_FW'],'FR_Proca':sign['Proca_FR']})
wl=json.loads((D/'r3_sharp_outer_wolfram_eps0p1_pop00.json').read_text());py=json.loads((D/'r3_sharp_outer_eps0p1_pop00.json').read_text());dist=[num(v['distance_outside_padded_interval']) for v in wl.values() if isinstance(v,dict) and 'distance_outside_padded_interval' in v];rows=[dict(key=k,**v) for k,v in wl.items() if k.endswith('_raw') and 'matches_saved_conditional_count' in v];emit('contour_comparison_raw',{'independent_rows':rows,'phase_interval_distances':[mp.nstr(x,100) for x in dist],'Python_coverage':py['coverage']})
good=all(clean) and all(v=='0' for v in res) and max(dist)==0 and all(v['matches_saved_conditional_count']=='True' for v in rows)
emit('assessment',{'zero_messages':all(clean),'independent_local_phases':len(dist),'maximum_phase_interval_distance':mp.nstr(max(dist),100),'independent_nested_counts':len(rows),'pilot_comparisons_resolved':good,'counts':[{k:v[k] for k in ['key','independent_integer','threshold_sign_proved']} for v in rows],'finite_root_coordinates_complete':False,'adjacent_atlas_complete':False,'Stage_A1_complete':False});(D/'r3_sharp_outer_assessment.json').write_text(json.dumps(out,indent=2)+'\n');journal.close()
