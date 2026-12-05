"""Compare completed independent axis and time-kernel checks without replay."""
import json,re
from pathlib import Path
import mpmath as mp
import sympy as sy
mp.mp.dps=120
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={};journal=(D/'milestone_assessment_1745.raw.jsonl').open('x')
def num(x):return mp.mpf(str(sy.N(sy.sympify(re.sub(r'`+[0-9.]*','',str(x)).replace('*^','e'),rational=True),120)))
def txt(x):return mp.nstr(x,100)
def load(n):return json.loads((D/(n+'.json')).read_text())
def emit(k,v):
 out[k]=v;journal.write(json.dumps({'key':k,'value':v})+'\n');journal.flush();print(json.dumps({'key':k,'value':v}),flush=True)
def clean(n,obj):
 folder=Path('_scratch/s11c/path_a_stage1_a1_'+n);lines=[]
 for s in ['stdout','stderr']:lines += [{'stream':s,'line':i,'text':t} for i,t in enumerate((folder/s).read_text().splitlines(),1) if '::' in t]
 emit(n+'_message_raw',{'saved':obj['kernel_messages'],'literal_lines':lines});return not lines and int(obj['kernel_messages']['count'])==0
axis=[]
for e in ['0p1','0p01','0p001']:
 n='r3_dirac_axis_numeric_wolfram_eps'+e;wl=load(n);py=load('r3_dirac_axis_eps'+e);zero=clean(n,wl);margins=[];coeffdiff=[];domains=[]
 for key,row in wl.items():
  if key.endswith('_interval0_raw') or '_interval' in key:
   if not key.endswith('_raw'):continue
   margins.extend([num(row['lower_margin']),num(row['upper_margin'])])
  if key.endswith('_coefficient_raw'):
   v=num(row['tail_I1_independent']);bounds=list(map(mp.mpf,row['Python_tail_I1']));coeffdiff.append(max(bounds[0]-v,v-bounds[1],mp.mpf(0)))
   for v,b in zip(row['tail_C_coefficients_independent'],row['Python_tail_C_coefficients']):
    x=num(v);a,b=map(mp.mpf,b);coeffdiff.append(max(a-x,x-b,mp.mpf(0)))
 for key,value in py.items():
  if key.endswith('_coverage'):domains.append({'key':key,**value})
 emit(n+'_comparison_raw',{'reference_interval_margins':list(map(txt,margins)),'tail_coefficient_distances':list(map(txt,coeffdiff)),'axis_domains':domains})
 result={'zero_messages':zero,'comparison_centers':len(margins)//2,'minimum_margin':txt(min(margins)),'maximum_tail_coefficient_distance':txt(max(coeffdiff)),'full_axis_domains':domains,'independent_comparisons_enclosed':min(margins)>0 and max(coeffdiff)==0}
 emit(n+'_assessment',result);axis.append(result)
n='r3_scalar_time_kernel_wolfram_mesh32768';wl=load(n);zero=clean(n,wl);rows=[v for k,v in wl.items() if k.startswith('case') and k.endswith('_raw')]
emit('scalar_time_kernel_raw',{'A_difference':wl['parameters']['A_difference'],'absolute_differences':[r['absolute_difference'] for r in rows],'relative_differences':[r['relative_difference'] for r in rows],'tail_domains':[r['saved_tail_envelope'] for r in rows]})
emit('scalar_time_kernel_assessment',{'zero_messages':zero,'kernel_points':len(rows),'maximum_absolute_difference':txt(max(num(r['absolute_difference']) for r in rows)),'maximum_relative_difference':txt(max(num(r['relative_difference']) for r in rows)),'scope':'Reference kernel only. This is not an independent time inversion or an exact continuum spectral error estimate.'})
emit('coverage',{'Dirac_mass_thickness_domains':sum(len(r['full_axis_domains']) for r in axis),'axis_reference_checks_enclosed':all(r['independent_comparisons_enclosed'] and r['zero_messages'] for r in axis),'Stage_A1_complete':False,'completed_physics_jobs_replayed':0})
(D/'milestone_assessment_1745.json').write_text(json.dumps(out,indent=2)+'\n');journal.close()
