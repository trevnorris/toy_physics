#!/usr/bin/env python3
"""Compare saved tensors after lexical normalization of a CAS symbol name.

The preserved first comparator failed because SymPy reserves the name ff for
FallingFactorial. Replace that standalone Wolfram symbol before parsing. This
does not change either operand's expression. Completed BV comparisons are read.
"""
import argparse,json,re
from pathlib import Path
import sympy as s
from sympy.parsing.mathematica import parse_mathematica


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--data',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();out={}
    def read(n):return json.loads((a.data/(n+'.json')).read_text())
    def emit(k,v):
        out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    emit('lexical_mapping',{'Wolfram_symbol':'ff','SymPy_symbol':'f','reason':'ff is a SymPy built-in alias for FallingFactorial; replacement occurs on the serialized identifier before parsing.','preserved_completed_BV_comparisons':read('engine_compare')})
    left=read('flat_polarization_sympy')['raw_complete_polarization_heat_tensors'];right=read('flat_polarization_wolfram')['full_tensors']
    for spin in left:
        difference=[]
        for i in range(10):
            row=[]
            for j in range(10):
                rhs=parse_mathematica(re.sub(r'\bff\b','f',right[spin][i][j]));row.append(str(s.factor(s.sympify(left[spin][i][j])-rhs)))
            difference.append(row)
        emit('direct_tensor_'+spin,{'SymPy':left[spin],'Wolfram':right[spin],'difference':difference})
    pya=read('parent_audit_sympy');wla=read('parent_audit_wolfram')
    emit('updated_parent_dimensions',{'SymPy_residuals':pya['dimensional_residuals'],'Wolfram_operands_and_residuals':wla['dimensions'],'Wolfram_localized_operator':wla['localized_operator']})
    emit('Wolfram_message_records',{name:read(name)['kernel_messages'] for name in ['input_audit_wolfram_clean','bv_wolfram_clean','parent_audit_wolfram','flat_polarization_wolfram']})


if __name__=='__main__':main()
