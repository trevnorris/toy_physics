"""Compare completed independent sharp-window operands without replaying jobs."""
import json,re
from pathlib import Path
import mpmath as mp
import sympy as s

mp.mp.dps=110;d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
def load(n):return json.loads((d/(n+'.json')).read_text())
def text(x):return mp.nstr(x,90)
def number(x):
    expr=s.sympify(re.sub(r'`[0-9.]*','',str(x)).replace('*^','e'),locals={'I':s.I})
    return mp.mpc(str(s.N(s.re(expr),110)),str(s.N(s.im(expr),110)))
def emit(k,v):
    out[k]=v;(d/'sharp_verification_assessment.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
py=load('sharp_static_uv_bound');wl=load('sharp_static_uv_wolfram');errors=[]
for key,row in py.items():
    if not key.endswith('_normalized_potential_UV_bounds'):continue
    other=wl[key];records={}
    for field in ['Phi_over_minus_GM_by_r_absolute_error_upper','Psi_over_minus_GM_by_r_absolute_error_upper']:
        left=mp.mpf(row[field]);right=number(other[field]);diff=abs(left-right);relative=diff/abs(right);errors.append(relative)
        records[field]={'outward_Python_bound_display':row[field],'independent_Wolfram_value':other[field],
                        'absolute_difference':text(diff),'relative_difference':text(relative)}
    emit(key,records)
emit('UV_comparison',{'normalized_bounds_compared':len(errors),'maximum_relative_difference':text(max(errors)),
                     'Wolfram_kernel_messages':wl['kernel_messages'],'scope':'The rigorous inequality is provided by the outward Python calculation; Wolfram independently verifies the numerical formula. Decimal displays are rounded.'})
roots=load('sharp_roots_verify_pop02');absolute=[];relative=[];displacement=[]
for key,row in roots.items():
    if not key.endswith('_comparison'):continue
    operands=roots[key[:-len('_comparison')]+'_operands'];error=abs(number(row['residue_difference']));rel=error/abs(number(operands['residue_times_hLambda2']));shift=abs(number(row['Newton_displacement']))
    emit(key,{'absolute_residue_difference':text(error),'relative_residue_difference':text(rel),'absolute_Newton_displacement':text(shift)})
    absolute.append(error);relative.append(rel);displacement.append(shift)
emit('root_comparison',{'nonzero_roots':len(absolute),'maximum_absolute_residue_difference':text(max(absolute)),
                       'maximum_relative_residue_difference':text(max(relative)),'maximum_absolute_Newton_displacement':text(max(displacement)),
                       'Wolfram_kernel_messages':roots['kernel_messages'],'scope':'Independent exact-logarithm plus entire-remainder quadrature on the physical and labeled adjacent charts. The saved finite contour counts and local disks are reused.'})
messages={}
for name in ['sharp_static_uv_wolfram','sharp_roots_verify_pop02','r3_tail_identities_wolfram']:
    folder=Path('_scratch/s11c/path_a_stage1_a1_'+name);lines=[]
    for stream in ['stdout','stderr']:
        for i,line in enumerate((folder/stream).read_text().splitlines(),1):
            if '::' in line:lines.append({'stream':stream,'line':i,'text':line})
    messages[name]=lines
emit('literal_kernel_message_lines',messages)
serial=load('r3_serialization_audit');phases=[v['all_cells_below_pi'] for k,v in serial.items() if k.endswith('_phase_assessment')]
emit('serialization_assessment',{'phase_preparations':len(phases),'all_phase_bounds_derived_from_operands':all(phases),
                                'local_pole_retained_after_serialization_padding':serial['coverage']['serialized_continuum_pole_certificate_retained'],
                                'strict_Rouche_margin':serial['fixed_comparison_contour_operands']['strict_Rouche_margin']})
