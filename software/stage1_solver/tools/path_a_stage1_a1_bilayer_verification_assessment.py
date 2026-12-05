"""New completed bilayer checks, preserving all underlying runs and failures."""
import json,re
from pathlib import Path
import mpmath as mp
import sympy as sy
mp.mp.dps=110;D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
def load(n):return json.loads((D/(n+'.json')).read_text())
def txt(x):return mp.nstr(x,90)
def num(x):
 e=sy.sympify(re.sub(r'`+[0-9.]*','',str(x)).replace('*^','e'),locals={'I':sy.I});return mp.mpc(str(sy.N(sy.re(e),110)),str(sy.N(sy.im(e),110)))
def emit(k,v):out[k]=v;(D/'bilayer_verification_assessment.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
def scan(name):
 folder=Path('_scratch/s11c/path_a_stage1_a1_'+name);return [{'stream':s,'line':i,'text':line} for s in ['stdout','stderr'] for i,line in enumerate((folder/s).read_text().splitlines(),1) if '::' in line]
manifest=load('r3_real_verification_inputs')['manifest'];hd=[];pd=[];qd=[];messages=[]
for row in manifest:
 base='r3_real_wolfram_eps'+row['epsilon']+'_case'+str(row['index']);name=base if (D/(base+'.json')).exists() and load(base).get('kernel_messages',{}).get('count')=='0' else base+'_guarddigits';data=load(name);hh=[];pp=[];qq=[]
 for k,v in data.items():
  if k.startswith('sample_'):hh.append(abs(num(v['H_difference'])));pp.append(abs(num(v['Hprime_difference'])))
  elif k.startswith('quadrature_'):qq.extend(abs(num(x)) for x in v['differences'])
 lines=scan(name);messages+=lines;hd+=hh;pd+=pp;qd+=qq;emit(name,{'scope':row,'H_absolute_differences':list(map(txt,hh)),'Hprime_absolute_differences':list(map(txt,pp)),'direct_moment_absolute_differences':list(map(txt,qq)),'kernel_messages':data['kernel_messages'],'literal_messages':lines})
emit('local_comparison_summary',{'comparison_functions':len(manifest),'H_Hprime_points':len(hd),'direct_quadrature_moments':len(qd),'max_H_difference':txt(max(hd)),'max_Hprime_difference':txt(max(pd)),'max_direct_moment_difference':txt(max(qd)),'physical_root_scope':'Only the 18 saved local Euclidean certificates. This verifies their comparison functions independently, not a global zero count.'})
specname='r3_sharp_spectral_wolfram_regular_eps0p1_m0';spec=load(specname);sr=[];si=[]
for k,v in spec.items():
 if k.endswith('_comparison'):
  reals=[abs(num(x)) for x in v['real_differences']];imags=[abs(num(x)) for x in v['imaginary_differences']];sr+=reals;si+=imags;emit(k,{'real_absolute_differences':list(map(txt,reals)),'imaginary_absolute_differences':list(map(txt,imags))})
lines=scan(specname);messages+=lines;emit('spectral_comparison_summary',{'scope':spec['scope'],'real_master_values':len(sr),'imaginary_master_values':len(si),'max_real_difference':txt(max(sr)),'max_imaginary_difference':txt(max(si)),'kernel_messages':spec['kernel_messages'],'literal_messages':lines})
pilot=load('r3_static_pilot_eps0p1');ir=load('r3_static_ir_eps0p1');wl=load('r3_static_ir_wolfram_eps0p1');errors={};origin=[];oc=[];ob=[]
for k,v in pilot.items():
 if k.endswith('_comparisons'):
  emit(k,v)
  for label,rows in v.items():errors.setdefault(label,[]).extend(abs(mp.mpf(x)) for row in rows for x in row)
for k,v in ir.items():
 if 'Phi_Psi_corrected' in v:origin.extend(map(mp.mpf,v['origin_component_error_upper']))
for k,v in wl.items():
 if k.endswith('_comparison'):oc.extend(abs(num(x)) for x in v['correction_difference']);ob.extend(abs(num(x)) for x in v['bound_difference'])
lines=scan('r3_static_ir_wolfram_eps0p1');messages+=lines
emit('static_comparison_summary',{'population_count':4,'radii':17,'meshes':[32768,65536],'maximum_control_differences':{k:txt(max(v)) for k,v in errors.items()},'maximum_missing_origin_component_bound':txt(max(origin)),'max_origin_Wolfram_correction_difference':txt(max(oc)),'max_origin_Wolfram_bound_difference':txt(max(ob)),'kernel_messages':wl['kernel_messages'],'literal_messages':lines,'qualification':'Differences measure numerical convergence; the origin bound is only one component. No rigorous total Fourier-error claim.'})
emit('literal_messages_all',messages)
emit('coverage',{'completed_local_checks':18,'global_R3_pole_census':False,'static_scope':'Four massless preparations at epsilon=0.1 only.','spectral_scope':'Five selected positive-cut points, both saved meshes, all three real and imaginary KK moments at epsilon=0.1, base mass zero.','stage_complete':False})
