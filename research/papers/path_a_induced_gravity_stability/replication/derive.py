"""Independent transverse metric kernel for an optional reader-generated tensor pair."""
import argparse
from itertools import combinations_with_replacement
from pathlib import Path
import re
import sympy as S
from sympy.parsing.mathematica import parse_mathematica
from support import PAPER, guard, read, require, write

def tensor_test(covariant,left,right):
    """In the frame Q=(sqrt(u),0,0,0), only the 3x3 transverse blocks survive."""
    u,xi,f=S.symbols("u xi f")
    matrices=[]
    for i,j in combinations_with_replacement(range(4),2):
        h=S.zeros(4);h[i,j]=h[j,i]=1
        matrices.append(h[1:,1:])
    result={}
    for spin in ("scalar","Dirac","Maxwell"):
        a,fw,fr=[S.sympify(covariant[spin][key],locals={"xi":xi}) for key in ("A1","FW","FR")]
        require(all(len(mat[spin])==10 and all(len(row)==10 for row in mat[spin]) for mat in (left,right)),spin+" shape")
        count=0
        for i,h in enumerate(matrices):
            for j,k in enumerate(matrices):
                pair=S.trace(h*k);trace=h.trace()*k.trace()
                # The Einstein Hessian contracts the trace-reversed perturbation.
                eh=-u*(pair-trace)/2
                weyl=u**2*(pair-trace/3)
                scalar=2*u**2*trace
                predicted=a*eh+fw*weyl+fr*scalar
                py=S.sympify(left[spin][i][j],locals={"xi":xi})
                wl=parse_mathematica(re.sub(r"\bff\b","f",right[spin][i][j]))
                require(S.cancel(predicted-py)==0 and S.cancel(predicted-wl)==0,f"{spin}[{i},{j}]")
                count+=1
        result[spin]=count
    return result

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outputs",type=Path,help="fresh tensor workspace from reader.py run-tensors")
    parser.add_argument("--json",type=Path,required=True)
    args=parser.parse_args();guard()
    if args.outputs:
        root=args.outputs
        cov=read(root/"research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/bv_sympy.json")["signed_spin_form_factors"]
        left=read(root/"results/tensor.json")["raw_complete_polarization_heat_tensors"]
        right=read(root/"results/flat-tensor-wl.json")["full_tensors"]
    else:
        base=PAPER/"evidence/A1"
        rec=read(base/"tensor_compare.json")
        left={k:rec["direct_tensor_"+k]["SymPy"] for k in ("scalar","Dirac","Maxwell")}
        right={k:rec["direct_tensor_"+k]["Wolfram"] for k in left}
        cov=read(base/"bv_sympy.json")["signed_spin_form_factors"]
    result=tensor_test(cov,left,right)
    write(args.json,dict(operands="fresh" if args.outputs else "deposited",tensor_entries=result,
        direct_engine_comparisons=2*sum(result.values())))
if __name__=="__main__":
    main()
