"""Compare independent Euclidean ODE and full-tower UV operands without replay."""
import json,re
from pathlib import Path
import sympy as s
from sympy.parsing.mathematica import parse_mathematica
import mpmath as mp

mp.mp.dps=110;d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
def load(n):return json.loads((d/(n+'.json')).read_text())
def emit(k,v):out[k]=v;(d/'euclidean_uv_assessment.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
def number(x):return mp.mpf(re.sub(r'`+[0-9.]*','',x).replace('*^','e'))
py=load('euclidean_rolle_sympy');wl=load('euclidean_rolle_wolfram_roots');counts=[];values=[]
for key,row in py.items():
    if key.endswith('_assessment'):
        other=wl[key];cnt=int(other['global_integrand_zero_count']);sign=None if other['uniform_integrand_sign']=='Null' else int(other['uniform_integrand_sign']);emit(key,{'Python':row,'Wolfram':other,'count_difference':None if row['global_integrand_zero_count'] is None else row['global_integrand_zero_count']-cnt,'uniform_signs_equal':row['uniform_integrand_sign']==sign});counts.append(row['global_integrand_zero_count']==cnt and row['uniform_integrand_sign']==sign)
    if '_event_' in key and row['kind']=='critical':
        other=wl[key];value=number(other['delta']);low,high=map(mp.mpf,row['delta_interval']);pad=mp.mpf('1e-80')*(1+max(abs(low),abs(high)));inside=low-pad<=value<=high+pad;values.append(inside);emit(key+'_comparison',{'independent_Wolfram_delta':other['delta'],'outward_Python_delta':row['delta_interval'],'serialization_allowance':mp.nstr(pad,90),'Wolfram_inside_padded_interval':inside})
emit('ODE_comparison',{'distinct_integrands':len(counts),'all_counts_and_signs_agree':all(counts),'critical_values_compared':len(values),'all_independent_critical_values_enclosed':all(values),'Wolfram_kernel_messages':wl['kernel_messages']})

def wolfram_key(key):
    for middle in ['_zero_mode_','_positive_KK_','_full_tower_']:
        if middle in key:
            name,ch=key.split(middle)
            if name.startswith('Pop-S0'):base='Sxi0'
            elif name.startswith('Pop-Sxi'):base='Sxi'+name[len('Pop-Sxi_xi'):].split('_m')[0].replace('over','/')
            elif name.startswith('Pop-D_'):base='D'
            else:base=name[len('Pop-'):]
            return base+middle+ch
    return key
residuals=[]
for source,other,fields in [('r3_smooth_uv_sympy','r3_smooth_uv_wolfram',['g','linear_u_coefficient','constant_reconstruction_residual','ODE_integration_by_parts_residual','Mellin_integral','sqrt_q_coefficient_over_transverse_length']),('r3_uv_log_sympy','r3_uv_log_wolfram',['gtilde_infinity','sqrt_q_coefficient_over_length','log_q_coefficient'])]:
    left,right=load(source),load(other)
    for key,row in left.items():
        if not isinstance(row,dict):continue
        target=wolfram_key(key)
        if target not in right:continue
        differences={}
        for field in fields:
            if field in row and field in right[target]:
                diff=s.simplify(s.sympify(row[field])-parse_mathematica(right[target][field]));differences[field]=str(diff);residuals.append(diff==0)
        if differences:emit(source+'_'+key,{'independent_Wolfram_key':target,'symbolic_differences':differences})
emit('UV_coefficient_comparison',{'symbolic_differences':len(residuals),'all_zero':all(residuals)})
phase=load('r3_uv_log_sympy');phasewl=load('r3_uv_log_wolfram');emit('phase_identity_residuals',{'Python_theta_prime':phase['Pruefer_operands']['theta_prime_residual'],'Python_integral':phase['Pruefer_operands']['integral_bound_residual'],'Python_Gaussian':phase['Gaussian_transform']['residual'],'Wolfram':phasewl['phase_identities'],'Wolfram_Gaussian':phasewl['Gaussian_transform']['residual']})
messages={}
for name in ['euclidean_rolle_wolfram_roots','r3_smooth_uv_wolfram','r3_uv_log_wolfram']:
    lines=[];folder=Path('_scratch/s11c/path_a_stage1_a1_'+name)
    for stream in ['stdout','stderr']:
        for i,line in enumerate((folder/stream).read_text().splitlines(),1):
            if '::' in line:lines.append({'stream':stream,'line':i,'text':line})
    messages[name]=lines
emit('literal_kernel_message_lines',messages)
