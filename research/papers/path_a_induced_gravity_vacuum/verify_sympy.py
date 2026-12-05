"""Exact fixed-metric and constitutive constructions in SymPy."""
import json
from material import symbols_from_stress, dimensions, pressure
from decimal import Decimal
import sympy as S
from common import ROOT, guard, write, rows

def construct():
    x,n,v,u,f,z,d,a,b,y,j,w,k,s,eta,q,mu,X,c,g,xi,D,phi,beta,qz = S.symbols(
        "x n v u f z d a b y j w k s eta q mu X c g xi delta phi beta qz")
    r=S.Rational
    out={}
    # Integrate by parts to reduce angular moments to the heat-kernel master.
    from material import angular_weights, angular
    polys=angular_weights(x,v)
    for i,p in enumerate(polys):
        out["bv"+str(i)]=angular(p,v,u,f)
    moment=sum(polys[1].expand().coeff(v,2*l)*m for l,m in enumerate([1,1/(2*n+3),3/((2*n+3)*(2*n+5))]))
    xm=S.solve(S.diff(moment,x),x)[0]
    out.update(moment_min=moment.subs(x,xm),moment_location=xm)
    # Residue projector normalization and signed two-scale decomposition.
    R2,R0=[S.limit(z/kernel,z,0) for kernel in (z*(a/2+z*f),z*(-a+6*z*f))]
    wg,wc,pop,gs,gx=S.symbols("wg wc pop gs gx")
    out.update(phi_origin=a*(2*R2+R0)/3,psi_origin=a*(R2-R0)/3,
               window=wc*(pop*gs+gx)+(wg-wc)*pop*gs)
    out["levinson"]=S.integrate(-2/(S.pi*(1+v**2)),(v,0,S.oo))
    t=S.symbols("t",positive=True)
    out["heat_lead"]=S.diff(S.exp(-(n*n-j*j)*t*t)*S.erf(j*t),t).subs(t,0)*S.sqrt(S.pi)
    out["well_log_derivative"]=S.diff(S.log(y*y-j*j)-2*S.log(j+y),y)
    # Fix flux and solve the four-form variation before varying X.
    L=c*X+X**2+g*X*q-xi*(q-qz)**2/2-D
    P=pressure(g*X)
    px=S.diff(P,X)
    out.update(shift_P=P,shift_K=px+2*X*S.diff(px,X),shift_slope=S.diff(2*X*px-P,D),
               phase_force=S.diff(pressure(beta*phi),phi).subs(phi,0))
    for degree in (2,3):
        out["window_small"+str(degree)]=S.limit((1-S.exp(-z))**degree/z**degree,z,0)
    coeff=S.symbols("p0:4")
    coeffs=S.solve([coeff[0]-1,*[sum(coeff[i]*(2*i)**j for i in range(4)) for j in range(3)]],coeff)
    out["pv_equivalence"]=sum(coeffs[p]*v**j for j,p in enumerate(coeff))-(1-v)**3
    # Project the spatial divergence at a local rest event using the mixed tensor.
    pr,rv,prx,rvx,acc=S.symbols("pr rv prx rvx acc")
    metric=S.diag(1,-1)
    U=S.Matrix([1,v])
    T=b*U*(U.T*metric)+(rv-pr)*S.eye(2)
    divergence=S.diff(T[0,1],v).subs(v,0)*acc+S.diff(T[1,1],rv)*rvx+S.diff(T[1,1],pr)*prx
    out["euler_lower"]=S.solve(divergence,acc)[0]*(-b)
    time_symbol,longitudinal=symbols_from_stress()
    out["acoustic"]=longitudinal.det()
    out["time_det"]=time_symbol.det()
    out["hydrostatic_power"]=S.integrate((1+w)/w,S.Symbol("logN")).diff(S.Symbol("logN"))
    out["unimod_fixed"]=S.diff(a/3+D,D)
    out["unimod_Hi"]=S.diff((a-3*D)/3+D,D)
    out["global_trace"]=S.diff(D-(4*D)/4,D)
    # Dimensional residuals, with bases M,L,T,electric charge and x0=ct.
    for i,vec in enumerate(dimensions()):
        out["dim"+str(i)]=sum(S.Symbol("unit"+str(h))*v for h,v in enumerate(vec))
    spectrum=json.loads((ROOT/"evidence/A1/r3_spectrum.json").read_text(),parse_float=Decimal)
    cases={r["case"]["group"]:r["case"] for r in rows("A3a","checks_sympy") if r["object"]=="independent_spot"}
    h=cases["heavy"]; m=cases["bilayer"]
    levels=spectrum["eps_"+m["eps"]+"_FEM_1024"]["lambda_over_kappa2"][1:m["N"]]
    out={key:str(S.factor(obj)) for key,obj in out.items()}
    return dict(expressions=out,masses={"heavy":[str(S.Rational(h["m"])**2)],
                "bilayer":["0"]+[str(S.Rational(str(val))) for val in levels]})
if __name__=="__main__":
    guard()
    write(ROOT/"calculations/sympy.json",construct())

