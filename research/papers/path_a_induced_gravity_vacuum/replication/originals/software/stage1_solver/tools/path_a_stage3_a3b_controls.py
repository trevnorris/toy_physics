"""Variational and boundary controls, including the transverse Euler and Helmholtz symbols."""
import sympy as s
import json
from path_a_stage3_a3b_common import Ledger,SOURCE
out=Ledger("controls_sympy")
X,q,xi,q0,qm,mu,D,kap,beta,c1,c2,psi,u,v,h,eta,n,vol,rhop,H,T,A,L,scale=s.symbols("X q xi q0 qm mu D kappa beta c1 c2 psi u v h eta n Vol rp H T A Lambda scale")
k=s.symbols("k",positive=True);t=s.symbols("t");a=s.Function("a")(t)
dpsi,dv,dx,ph,ps=s.symbols("dpsi dv dx Phi Psi")
for label,src in (("shift",kap*X),("phase",beta*psi)):
    L0=c1*X+c2*X**2+q*src-xi*(q-qm)**2/2-D-xi*(q0*q0-qm*qm)/2
    m0=xi*(q0-qm);qs=q0+src/xi;P=s.factor((L0+m0*q).subs(q,qs));px=s.diff(P,X);K=px+2*X*s.diff(px,X)
    Tdirect=(L0-q*s.diff(L0,q)).subs(q,qs)
    grad=s.diff(L0,X).subs(q,qs)
    force=s.diff(P,psi)
    # lambda scales the fixed-background field perturbation: X = Xbar + lambda*v*dv + lambda² (dv²-dx²)/2.
    ell=s.symbols("ell")
    second=s.diff(P.subs({X:X+ell*v*dv+ell**2*(dv**2-dx**2)/2,psi:psi+ell*dpsi},simultaneous=True),ell,2).subs(ell,0)
    quad=K*dv**2-px*dx**2+s.diff(force,psi)*dpsi**2
    current=s.Function("J")(t);field=s.Function("psi")(t);lf=a**3*P.subs({X:field.diff(t)**2/2,psi:field})
    eq=s.diff(s.diff(lf,field.diff(t)),t)-s.diff(lf,field)
    target=s.diff(a**3*px.subs(X,field.diff(t)**2/2)*field.diff(t),t)-a**3*force.subs(psi,field)
    out.emit("variation",model=label,q=q0+src/xi,stress_pressure_residual=s.factor(Tdirect-P),stress_gradient_residual=s.factor(grad-px),
             flux_residual=s.factor((s.diff(L0,q)+m0).subs(q,qs)),field_EL=s.factor(eq-target),
             quadratic=s.factor((second-quad).subs(X,v**2/2)),freq2=s.factor((px*k**2-s.diff(force,psi))/K),
             shift_current_rate=s.factor(force),static_tadpole=s.factor(-force.subs(psi,0)))
F=s.Function("F");arf=s.symbols("area",positive=True);V=s.Function("V")(t);pp=s.Function("p")(t);N=a.diff(t)/a
cost=s.Integral(eta*s.exp(-eta*t)*a**n,t)
out.emit("budget_primitive",residual=s.factor(cost.diff(t)-eta*s.exp(-eta*t)*a**n),
         conservative_bound="remaining loss <= |rho_v| a^n/(1-n H/eta) on expanding positive-bath branch, in initial comoving units")
# Odd field count: P_v, P_p and three independent normalized velocities in their rest frame.
D0=s.diag(1,1,h,h,h);Da=s.zeros(5);Da[1,2]=h;Da[2,0]=-1;Da[2,1]=s.symbols("w")
S=s.zeros(5);params=iter(s.symbols("b:10"))
for i in range(5):
    for j in range(i+1,5):S[i,j]=next(params);S[j,i]=-S[i,j]
out.emit("PDE_helmholtz",time_symbol=str(D0),spatial_x=str(Da),time_defect=str(D0+D0.T),
         spatial_defect=str(Da+Da.T),time_symbol_det=D0.det(),skew_odd_det=S.det(method="domain-ge"),
         derivative_free_velocity_hessian=s.diff(F(q,rhop,u),v,2))
# Unimodular Bianchi and the single global variable. Explicit nonlinear sigma counterexample at fixed volume.
sigma=s.Function("sigma");action=-vol*L+sigma(L/scale)
global_eq=s.diff(action,L);comp=s.diff(global_eq,L)
out.emit("global_counterexample",sigma_quadratic_constraint=s.diff(-vol*L+(L/scale)**2/2,L),
         global_shift_residual=s.factor((-(vol)+(L-D)/scale**2)-(-vol+L/scale**2)),
         linear_sigma_degeneracy=s.diff(-vol*L+L/scale,L,2),trace_constraint_variation=s.diff(global_eq,T),
         fixed_total_integration_constant_slope=s.diff((L-D/(2*A))/3+D/(6*A),D))
b,d=s.symbols("b d",nonzero=True);xstar=-b/(2*d)
K=b+6*d*X;deltaX=v*dv-v*v*ph
out.emit("local_scalar",empty=s.factor((K*deltaX).subs({X:0,v:0})),star_K=s.factor(K.subs(X,xstar)),
         static_aligned=s.factor((K*deltaX).subs(dv,0).subs(v**2,2*X).subs(X,xstar)),
         unexcited=s.factor((K*deltaX).subs(dv,v*ph)),density_grav_slope=s.factor(s.diff(D+b*X+3*d*X**2,D)))
for row in [json.loads(l) for l in SOURCE.open()]:
    c=row["value"]
    if c.get("grid")==513:
        p0,pe=map(lambda v:s.Rational(str(v)),[c["Phi"][0],c["Phi"][-1]])
        out.emit("hydro_spot",source=row["object"],radiation_center_relative=s.N(((1+2*pe)/(1+2*p0))**2-1,30),exterior=c["exterior_gamma_minus_one"])
