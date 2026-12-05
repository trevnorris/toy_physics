"""Independent transverse metric kernel and continuum/fluid identities for the reader."""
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

def identities():
    n,t,H,R,M,V,p,z,k,eta=S.symbols("n t H R M V p z k eta",positive=True)
    x=S.Function("x")(t);y=x**(n/2)
    # Eliminate the bath with H²=R x^-4+M x^-3+V+p.
    hdot=-(4*R/x**4+3*M/x**3+n*(H**2-R/x**4-M/x**3-V))/2
    acceleration=S.diff(y,t,2).subs(S.diff(x,t,2),x*(hdot+H**2)).subs(S.diff(x,t),x*H)
    rhs=n*y*((n-4)*R/x**4+(n-3)*M/x**3+n*V)/4
    fluid=S.Function("fluid")(t);inj=V*eta*S.exp(-eta*t)
    conservation=S.diff(fluid*x**n,t).subs(S.diff(fluid,t),inj-n*fluid*S.diff(x,t)/x)
    # The relative transverse state density carries one subtracted state per bound level.
    j,q,s=S.symbols("j q s",positive=True)
    measure=-2*j/(S.pi*(q**2+j**2))
    heat=S.integrate(measure*S.exp(-s*q**2),(q,0,S.oo))
    cutoff=S.integrate(2*(S.exp(-s)-S.exp(-2*s))/S.sqrt(s),(s,0,S.oo))*2
    omega=S.symbols("omega",positive=True)
    # At positive spectral mass v=omega²-k², dv/omega=2 d(omega).
    weight=S.diff(omega**2-k**2,omega)/omega
    objects={"eq:threshold":acceleration-rhs,"eq:bath":conservation-inj*x**n,
             "eq:well":heat+S.exp(j**2*s)*S.erfc(j*S.sqrt(s)),
             "eq:wellA":cutoff-2*(2-S.sqrt(2))*S.sqrt(S.pi),"eq:retarded":weight-2}
    residuals={k:str(S.simplify(v)) for k,v in objects.items()}
    require(set(residuals.values())=={"0"},residuals)
    return residuals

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
        direct_engine_comparisons=2*sum(result.values()),analytic_residuals=identities()))
if __name__=="__main__":
    main()
