#!/usr/bin/env python3
"""Exact comparison of independent preserved CAS outputs; no construction rerun."""
import argparse,json
from pathlib import Path
import sympy as s
from sympy.parsing.mathematica import parse_mathematica


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--data',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();out={}
    def read(n):return json.loads((a.data/(n+'.json')).read_text())
    def emit(k,v):
        out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    def wl(v):return parse_mathematica(v).subs(s.Symbol('ff'),s.Symbol('f'))
    left=read('bv_sympy')['signed_spin_form_factors'];right=read('bv_wolfram_clean')['signed_spin_form_factors']
    for spin in left:
        emit('BV_'+spin,{key:{'SymPy':left[spin][key],'Wolfram':right[spin][key],'difference':str(s.factor(s.sympify(left[spin][key])-wl(right[spin][key])))} for key in ['A1','FW','FR']})
    left=read('flat_polarization_sympy')['raw_complete_polarization_heat_tensors'];right=read('flat_polarization_wolfram')['full_tensors']
    for spin in left:
        difference=[[str(s.factor(s.sympify(left[spin][i][j])-wl(right[spin][i][j]))) for j in range(10)] for i in range(10)]
        emit('direct_tensor_'+spin,{'SymPy':left[spin],'Wolfram':right[spin],'difference':difference})
    pya=read('parent_audit_sympy');wla=read('parent_audit_wolfram')
    emit('updated_parent_dimensions',{'SymPy_residuals':pya['dimensional_residuals'],'Wolfram_operands_and_residuals':wla['dimensions'],'Wolfram_localized_operator':wla['localized_operator']})
    emit('Wolfram_message_records',{name:read(name)['kernel_messages'] for name in ['input_audit_wolfram_clean','bv_wolfram_clean','parent_audit_wolfram','flat_polarization_wolfram']})


if __name__=='__main__':main()
