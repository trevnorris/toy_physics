"""Assess only the user's final capped coverage, reusing saved computations.

Run through s11c_guarded_run. Raw operands precede each numerical assessment.
No new root search, spectrum, portal calculation, or static grid is launched.
"""
import json,re
from pathlib import Path
import mpmath as mp
import sympy as sy
mp.mp.dps=110
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data')
OUT=D/'capped_final_assessment.json'
out={};raw=OUT.with_suffix('.raw.jsonl').open('x')
def load(name):return json.loads((D/name).read_text())
def emit(k,v):
    out[k]=v;raw.write(json.dumps({'key':k,'value':v})+'\n');raw.flush();print(json.dumps({'key':k,'value':v}),flush=True)
    OUT.write_text(json.dumps(out,indent=2)+'\n')
def num(x):
    s=re.sub(r'`+[0-9.]*','',str(x)).replace('*^','e')
    v=sy.sympify(s,locals={'I':sy.I},rational=True)
    return mp.mpc(str(sy.N(sy.re(v),110)),str(sy.N(sy.im(v),110)))
def txt(x):return mp.nstr(x,85)
def message_record(name,data):
    folder=Path('_scratch/s11c')/('path_a_stage1_a1_'+name)
    lines=[{'stream':s,'line':i,'text':t} for s in ['stdout','stderr'] for i,t in enumerate((folder/s).read_text().splitlines(),1) if '::' in t]
    emit(name+'_message_raw',{'kernel_messages':data['kernel_messages'],'literal_double_colon_lines':lines})
    return not lines and int(data['kernel_messages']['count'])==0
cases=[];clean=[]
for slug,pop in [('d_m0','Pop-D_m0'),('d_m0p1','Pop-D_m0.1'),('pathb','Pop-PathB'),('mix1','Pop-Mix1'),('mix2','Pop-Mix2')]:
    for ch in [0,1]:
        name=f'capped_complex_{slug}_ch{ch}';source=load(name+'.json');wn=f'capped_complex_wolfram_{slug}_ch{ch}';wl=load(wn+'.json');clean.append(message_record(wn,wl))
        diffs=[abs(num(v[field])) for k,v in wl.items() if k.startswith('sample_') for field in ['H_difference','Hprime_difference']]
        qdiff=[abs(num(x)) for k,v in wl.items() if k.startswith('quadrature_') for x in v['differences']]
        emit(name+'_comparison_raw',{'differences_H_Hprime':list(map(txt,diffs)),'direct_moment_differences':list(map(txt,qdiff)),'search_summary':source['reference_search_summary'],'coverage':source['coverage']})
        row={'population':pop,'channel':['FW','FR'][ch],'epsilon':'0.1','source':name+'.json','independent_source':wn+'.json','maximum_H_Hprime_difference':txt(max(diffs)),'maximum_moment_difference':txt(max(qdiff)),'zero_Wolfram_messages':clean[-1],**source['coverage']}
        row['independent_Wolfram_check_pending']=False;emit(name+'_assessment',row);cases.append(row)
grid=load('r3_smooth_grid_eps0p1.json');circles=load('r3_real_circles8192_eps0p1.json');certs=dict(circles['reused_certificates']);certs.update({k:v for k,v in circles.items() if k.endswith('_certified')});axes=[]
for pop in ['Pop-D_m0','Pop-D_m0.1','Pop-PathB','Pop-Mix1','Pop-Mix2']:
    fine=grid['population_'+pop+'_N65536'];coarse=grid['population_'+pop+'_N32768'];row={'population':pop,'epsilon':'0.1','A_over_hkappa2':fine['A_over_hkappa2'],'sampled_domain_Q2_over_kappa2':['1e-6','1e6'],'points':len(fine['rows']),'channels':{}}
    for field in ['K2_E','K0s_E']:
        values=[mp.mpf(v[field]['real']) for v in fine['rows']];cross=[[fine['rows'][j]['Q2_or_s_over_kappa2'],fine['rows'][j+1]['Q2_or_s_over_kappa2']] for j in range(len(values)-1) if values[j]*values[j+1]<0];diff=[abs(x-mp.mpf(v[field]['real']))/(1+abs(x)) for x,v in zip(values,coarse['rows'])]
        emit(pop+'_'+field+'_axis_raw',{'fine_rows':fine['rows'],'coarse_rows':coarse['rows']})
        row['channels'][field]={'sampled_sign_changes':cross,'sample_minimum':txt(min(values)),'sample_maximum':txt(max(values)),'maximum_normalized_mesh_difference':txt(max(diff)),'global_absence_from_sampling':False}
    row['certified_Euclidean_poles']=[v for v in certs.values() if v['population']==pop]
    row['static_summary']='Euclidean pole: oscillatory/boundary-prescription-dependent transform; no decaying Yukawa prescription.' if row['certified_Euclidean_poles'] else 'Saved Euclidean kernels summarized here. No new mixed/Dirac potential grid launched under the user cap; no absence claim inferred from the sign grid.'
    if pop.startswith('Pop-D'):row['axis_certificate']='r3_dirac_axis_eps0p1.json plus milestone_assessment_1745.json (six mass/thickness Euclidean axes only).'
    emit(pop+'_axis_static_summary',row);axes.append(row)
time=load('r3_scalar_time_pilot.json');times=[]
for ks in ['.01','.1','.5','1','2','5']:
    for ts in ['1','3','10']:
        records={str(mesh):{str(degree):time[f'mesh{mesh}_k{ks}_t{ts}_degree{degree}'] for degree in [48,72,96,144]} for mesh in [32768,65536]}
        emit('time_k'+ks+'_t'+ts+'_raw',records)
        f=mp.mpf(records['65536']['144']['full_G']['real']);c=mp.mpf(records['32768']['144']['full_G']['real']);row={'k':ks,'t':ts,'full_G_refined':txt(f),'regular_continuum_refined':records['65536']['144']['regular_continuum']['real'],'mesh_difference':txt(abs(f-c)),'order96_144_difference':records['65536']['144']['order_difference'],'unit':'c/(h*kappa^3)','rigorous_total_error':False};emit('time_k'+ks+'_t'+ts+'_assessment',row);times.append(row)
for mesh in [32768,65536]:
    name=f'r3_scalar_time_kernel_wolfram_mesh{mesh}';wl=load(name+'.json');clean.append(message_record(name,wl));emit(name+'_saved_verification',wl)
emit('coverage',{'user_capped_scope_complete':True,'original_unbounded_all_population_scope_complete':False,'capped_complex_cases':len(cases),'finite_rectangle_exhaustive':False,'adjacent_R3_atlas_complete':False,'all_selected_Wolfram_zero_messages':all(clean),'scalar_time_samples_per_mesh':len(times),'scalar_time_meshes':2,'capped_complex':cases,'axis_static':axes,'scalar_time':times,'qualifications':['Local continuum certificates, reference roots, and seed failures remain distinct.','Static/refined time grids are numerical estimates with separate mesh/order controls.','No new extensive static grids or pop07--pop15 large annuli were launched.']})
raw.close()
if not all(clean):raise ArithmeticError('Selected Wolfram message hygiene failed; raw results preserved.')
