"""New independent checks and aggregate static controls, from saved outputs."""
import json,re
from pathlib import Path
import mpmath as mp
import sympy as sy
mp.mp.dps=110
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={};journal=(D/'milestone_assessment_1715.raw.jsonl').open('x')
def load(n):return json.loads((D/(n+'.json')).read_text())
def txt(x):return mp.nstr(x,95)
def num(x):return mp.mpf(str(sy.N(sy.sympify(re.sub(r'`+[0-9.]*','',str(x)).replace('*^','e'),rational=True),110)))
def emit(k,v):
    out[k]=v;journal.write(json.dumps({'key':k,'value':v})+'\n');journal.flush();print(json.dumps({'key':k,'value':v}),flush=True)
def checkpoint():(D/'milestone_assessment_1715.json').write_text(json.dumps(out,indent=2)+'\n')
names=['sharp_annular_wolfram','sharp_annular_catalog_wolfram_pop01','r3_complex_mass_wolfram','r3_scalar_response_identity_wolfram','r3_dirac_mass_derivative_precision_wolfram'];clean=[]
for name in names:
    obj=load(name);folder=Path('_scratch/s11c/path_a_stage1_a1_'+name);lines=[]
    for stream in ['stdout','stderr']:
        lines += [{'stream':stream,'line':j,'text':v} for j,v in enumerate((folder/stream).read_text().splitlines(),1) if '::' in v]
    emit(name+'_message_raw',{'saved':obj['kernel_messages'],'literal_lines':lines});ok=not lines and int(obj['kernel_messages']['count'])==0;clean.append(ok);emit(name+'_message_assessment',{'zero_messages':ok})
cat=load('sharp_annular_catalog_pop01');wl=load('sharp_annular_catalog_wolfram_pop01');rows=[v for k,v in wl.items() if k.endswith('_raw')];margins=[num(v['Rouche_margin']) for v in rows];simple=[num(v['simple_pole_margin']) for v in rows];sector=[num(v['unit_disk_sector_margin']) for v in rows];assessments=[v['one_full_kernel_pole_in_disk'] for k,v in wl.items() if k.endswith('_assessment')]
emit('annular_pop01_raw',{'Python_coverage':cat['coverage'],'independent_case_assessments':assessments,'Rouche_margins':list(map(txt,margins)),'simple_pole_margins':list(map(txt,simple)),'sector_margins':list(map(txt,sector))})
emit('annular_pop01_assessment',{'independent_cases':len(rows),'minimum_Rouche_margin':txt(min(margins)),'minimum_simple_pole_margin':txt(min(simple)),'minimum_sector_margin':txt(min(sector)),'all_independent_one_pole_certificates':all(v=='True' for v in assessments),'all_first_exterior_counts_reconciled':cat['coverage']['all_first_exterior_counts_reconciled'],'global_all_population_catalog_complete':False})
mass=load('r3_complex_mass_wolfram');mm=[num(v['margin']) for k,v in mass.items() if k.endswith('_raw')];emit('mass_derivative_raw',{'identity':mass['derivative_identity'],'independent_margins':list(map(txt,mm))})
emit('mass_derivative_assessment',{'exact_derivative_residual_zero':mass['derivative_identity']['residual']=='0','independent_integrals':len(mm),'minimum_point_comparison_margin':txt(min(mm)),'new_global_counts':0})
response=load('r3_scalar_response_identity_wolfram');py=load('r3_scalar_response_identity_sympy');res=[v['residual'] for v in response.values() if isinstance(v,dict) and 'residual' in v];res.append(response['divided_difference']['conformal_residual']);emit('scalar_response_raw',{'Wolfram_residuals':res,'Bromwich_Wolfram':response['Bromwich_coefficient'],'Bromwich_SymPy':py['Bromwich_lower_bound_raw']})
emit('scalar_response_assessment',{'exact_Wolfram_residuals_zero':all(v=='0' for v in res),'Bromwich_coefficient_difference':str(sy.simplify(sy.sympify(response['Bromwich_coefficient']['exact'])-sy.sympify(py['Bromwich_lower_bound_raw']['coefficient_after_square_area']))),'new_time_grid_samples':0,'scope':'Scalar spin2 physical-sheet representation only.'})
checkpoint()
maxima={};locations={};coverages=[]
for eps in ['0p1','0p01','0p001']:
    for m in ['0','0p01','0p1','0p5']:
        name='static_stable_assessment' if eps=='0p1' and m=='0' else 'static_stable_assessment_eps'+eps+'_m'+m;data=load(name);emit(name+'_raw',{'coverage':data['coverage'],'controls':data['controls'],'kernel_crosscheck':data.get('stable_kernel_crosscheck')});coverages.append(data['coverage'])
        for key,value in data['controls']['maxima'].items():
            val=mp.mpf(value)
            if key not in maxima or val>maxima[key]:maxima[key]=val;locations[key]=name
emit('static_aggregate',{'completed_mass_thickness_cases':len(coverages),'maxima':{k:txt(v) for k,v in maxima.items()},'locations':locations,'qualification':'Observed order/mesh differences across these twelve preparations. They are not rigorous total Fourier-error bounds and do not cover populations whose static domain remains unresolved.'})
emit('coverage',{'all_listed_Wolfram_runs_zero_messages':all(clean),'Stage_A1_complete':False,'global_R3_census_complete':False,'kernel_or_root_jobs_replayed':0});checkpoint();journal.close()
