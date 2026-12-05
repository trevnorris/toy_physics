"""Parse saved numerical Wolfram literals with scientific exponents intact.

The earlier metadata assessment used a Mathematica expression parser on a
rewritten unparenthesized scientific exponent. Its pop00 relative comparison
field is invalid. This recomputes that derived comparison, not any kernel.
"""
import json,re
from pathlib import Path
import sympy as sy
import mpmath as mp
mp.mp.dps=110
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
def emit(k,v):
    out[k]=v;(D/'pop00_residue_assessment.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
def clean(t):return re.sub(r'`+[0-9.]*','',t).replace('*^','e')
def number(t):
    v=sy.sympify(clean(t),locals={'I':sy.I},rational=True)
    return mp.mpc(str(sy.N(sy.re(v),110)),str(sy.N(sy.im(v),110)))
def txt(x):return mp.nstr(x,95)
emit('supersession',{'source':'milestone_assessment_1630.json','invalid_field':'sharp_finite_coverage.pop00_maximum_relative_residue_difference and its 49 derived pop00 comparison scalars','reason':'Unparenthesized scientific-exponent rewrite was misinterpreted by parse_mathematica. Original numerical Wolfram and Python outputs are unchanged. Other fields are separately scoped.','new_parser':'Strip display precision; retain numeric scientific notation as e exponent; parse rational decimal literals using SymPy sympify, not Mathematica expression precedence.'})
controls=[('2.5`40.*^-7 + 1.25`40.*^-9*I','1/4000000+I/800000000'),('0``100. - 3`60.*^-80*I','-3*I/10**80')]
for j,(raw,target) in enumerate(controls):
    actual=sy.sympify(clean(raw),locals={'I':sy.I},rational=True);expected=sy.sympify(target);emit('decoder_control'+str(j)+'_raw',{'input':raw,'cleaned':clean(raw),'exact_decoded':str(actual),'explicit_rational':str(expected)})
    emit('decoder_control'+str(j)+'_difference',{'residual':str(sy.simplify(actual-expected))})
data=json.loads((D/'sharp_roots_wolfram_remaining_pop00.json').read_text());values=[];roundtrip=[]
for key,row in data.items():
    if not key.endswith('_comparison'):continue
    operands=data[key[:-len('_comparison')]+'_operands'];emit(key+'_raw',{'Wolfram':row,'residue':operands['residue_times_hLambda2'],'saved_Python_residue':operands['saved_Python_residue']})
    delta=number(row['residue_difference']);res=number(operands['residue_times_hLambda2']);saved=operands['saved_Python_residue'];py=mp.mpc(saved['real'],saved['imag']);rel=abs(delta)/abs(res);closure=abs((res-py)-delta);values.append(rel);roundtrip.append(closure)
    emit(key+'_assessment',{'relative_residue_difference':txt(rel),'subtraction_consistency_absolute_difference':txt(closure),'Newton_displacement_absolute':txt(abs(number(row['Newton_displacement'])))})
emit('coverage',{'records':len(values),'maximum_relative_residue_difference':txt(max(values)),'maximum_subtraction_consistency_absolute_difference':txt(max(roundtrip)),'scientific_kernels_recomputed':0,'global_census_complete':False})
