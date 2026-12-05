"""Compare exact witnesses, including the effect of changing the parent equations."""
import subprocess
import sympy as S
from common import ROOT, guard, read, require, write
from material import angular, angular_weights, dimensions, pressure, symbols_from_stress
from paired import diagnostics, parse_expression

def main():
    guard()
    b,w,eta,s,k,t,h,c=S.symbols("b w eta s k t h c")
    g,X,beta,phi,mu,xi,qz,rvx=S.symbols("g X beta phi mu xi qz rvx")
    u,f,v,x=S.symbols("u f v x")
    units=S.Matrix(S.symbols("unit0:4"))
    jt,nom=symbols_from_stress()
    _,flipped=symbols_from_stress(-1)
    coeff=iter(S.symbols("a0:10"));sk=S.zeros(5)
    for i in range(5):
        for j in range(i+1,5):
            sk[i,j]=next(coeff);sk[j,i]=-sk[i,j]
    normal=S.Matrix([S.Rational(5,4),S.Rational(3,4),0,0])
    metric=S.diag(1,-1,-1,-1)
    projected=S.eye(4)-metric*normal*normal.T
    jet=S.eye(4)[:,0]
    grad=S.Symbol("grad")
    wp=angular_weights(x,v)[4]
    vals=dict(vacuum_sign_determinant=flipped.det()-nom.det(),
        vacuum_sign_force=(nom-flipped)[2,0]*rvx/(-S.I*k),dust_polynomial=nom.det().subs(w,0),
        empty_time_rank=jt.subs(b,0).rank(),odd_skew_determinant=sk.det(),
        transfer_time_symbol=jt.det().diff(eta),resonant_integral=S.integrate(S.exp((h-eta)*x).subs(eta,h),(x,0,t)),
        unstable_log_rate=S.diff(S.exp(-eta*t),t).subs(eta,-1)/S.exp(t),zero_rate_fraction=S.exp(-eta*t).subs(eta,0),
        conformal_einstein=S.integrate((S.Rational(1,6)-x)*v*v,(v,0,1)).subs(x,S.Rational(1,6)),
        quadratic_volume_shift=S.diff(c**2/2,c).subs(c,c-1)-S.diff(c**2/2,c),
        dust_required_gradient=S.solve(b*grad,grad)[0],projector_baseline=(normal.T*projected*jet)[0],
        ablate_projector=(normal.T*(S.eye(4)-projected)*jet)[0],
        ablate_legendre=S.diff(pressure(g*X,0)-pressure(g*X),X).subs(X,0),
        ablate_phase_vertex=S.diff(pressure(0)-pressure(beta*phi),phi).subs(phi,0),
        ablate_maxwell_contact=angular(wp-S.Rational(1,4),v,u,f)-angular(wp,v,u,f))
    expected=[0,2*rvx,s*s*(eta+s),2,0,0,t,1,1,0,-1,0,0,S.Rational(5,4),-g*mu/xi,-beta*qz,-f/4]
    for i,(name,power) in enumerate([("length",-1),("length",-3),("psi",1),("q",1),("X",0),("psi",0)]):
        vals["ablate_dim"+str(i)]=dimensions((i,name,power))[i].dot(units)
    expected+= [units[1],units[1],-units[0]/2-units[1]/2+units[2],-units[0]+3*units[1],
               -units[0]+units[1]+2*units[2],-units[0]/2-units[1]/2+units[2]]
    canonical={key:str(S.factor(value)) for key,value in vals.items()}
    write(ROOT/"calculations/boundary_python.json",{"expressions":canonical})
    proc=subprocess.run(["wolframscript","-file",str(ROOT/"boundary.wl")],cwd=ROOT,capture_output=True,text=True)
    for stream,data in (("stdout",proc.stdout),("stderr",proc.stderr)):
        (ROOT/f"calculations/boundary.{stream}").write_text(data)
    require(proc.returncode==0,"boundary kernel")
    other=read(ROOT/"calculations/boundary_wolfram.json")
    diagnostics(proc.stdout,proc.stderr,other)
    require(set(other["expressions"])==set(vals),"boundary coverage")
    tests={};ablations={}
    for (key,value),target in zip(vals.items(),expected,strict=True):
        wl=parse_expression(other["expressions"][key])
        require(S.cancel(wl-value)==0 and S.cancel(value-target)==0,key)
        tests[key]=True
        if key.startswith("ablate_") or key=="vacuum_sign_force":
            require(S.cancel(value)!=0,key+" indistinguishable")
            ablations[key]=canonical[key]
    write(ROOT/"calculations/boundary.json",dict(tests=tests,expressions=canonical,rejected_form_changes=ablations,kernel_messages=0,diagnostic_lines=0))
if __name__=="__main__":
    main()
