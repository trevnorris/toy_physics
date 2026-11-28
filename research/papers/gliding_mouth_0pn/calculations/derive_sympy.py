"""Algebraic reproduction of stated effective-model equations; not a review leg.
Inputs are the manuscript's action kernels and support laws. No PDE/ODE evolution.
Every computed operand and residual is emitted before its equality check.
"""
import json,sys
import sympy as s
print(json.dumps({'engine':'SymPy','version':s.__version__,'python':sys.version.split()[0]}),flush=True)
nchecks=0
def emit(name,lhs,rhs):
 global nchecks
 res=s.factor(s.simplify(lhs-rhs));print(json.dumps({'name':name,'computed':str(lhs),'comparison':str(rhs),'residual':str(res)}),flush=True)
 if res!=0:raise ArithmeticError(name)
 nchecks+=1
u,mu,R,B,a,z,cs,cw,cg,c,Ef,Er,Ei=s.symbols('u mu R B a z cs cw cg c Ef Er Ei',positive=True)
# Fixed-shape expansion of the two angular integrals, before differentiating.
j=s.integrate(1+u**2*mu**2/cs**2,(mu,0,1));Lf=s.series(-Ef/j,u,0,3).removeO()
Lr=-Er*s.integrate(1-u**2*(1-mu**2)/(2*cw**2),(mu,0,1))
# Isotropic Feynman-Hellmann slope is independently an angular average.
slope=s.integrate(mu**2,(mu,-1,1))/2
emit('isotropic_gradient_fraction',slope,s.Rational(1,3))
b=1-u**2/cg**2;Li=-Ei*s.sqrt((1-u**2/cg**2)*(1+slope*(b-1)))
masses=[s.diff(L,u,2).subs(u,0) for L in (Lf,Lr,Li)]
for name,m,expected in zip(('carrier_mass','rim_mass','internal_mass'),masses,(2*Ef/(3*cs**2),2*Er/(3*cw**2),4*Ei/(3*cg**2))):emit(name,m,expected)
E=(1+z)*a*R+B/R;Beq=s.solve(s.diff(E,R),B)[0]
emit('radial_equilibrium',Beq,a*(1+z)*R**2)
emit('radial_hessian',s.diff(E,R,2).subs(B,Beq),2*a*(1+z)/R)
M=sum(masses);iso={Ef:a*R,Er:a*z*R,Ei:a*(1+z)*R,cs:c,cw:c,cg:c}
Mis=s.simplify(M.subs(iso));emit('equal_speed_closure',Mis,E.subs(B,Beq)/c**2)
rho,drop=s.symbols('rho drop',positive=True);D=4*s.pi*rho*drop*R
Ge=s.simplify((D/Mis)**2/(4*s.pi*rho));emit('compactness',(Ge*Mis/(R*c**2)).subs(a,2*s.pi*rho*drop**2),1/(1+z))
# Invert the live two-source capacity matrix. x=1/d; p,q isolated radii.
r1,r2,p,q,x=s.symbols('r1 r2 p q x',positive=True)
J=s.Matrix([[1/(4*s.pi*r1),x/(4*s.pi)],[x/(4*s.pi),1/(4*s.pi*r2)]])
intake=J.inv()*s.ones(2,1)*drop
V=s.factor((rho*drop*sum(intake)/2).subs(rho,a/(2*s.pi*drop**2))+a*z*(r1+r2)+a*(1+z)*(p**2/r1+q**2/r2))
h1,h2=s.symbols('h1 h2',real=True);trial={r1:p+h1*x,r2:q+h2*x}
grad=[s.series(s.diff(V,r).subs(trial),x,0,2).removeO().coeff(x,1) for r in (r1,r2)]
sol=s.solve(grad,(h1,h2));print(json.dumps({'name':'live_radius_stationarity','gradient_coefficients':list(map(str,grad)),'solution':{str(k):str(v) for k,v in sol.items()}}),flush=True)
emit('radius1_first_order',sol[h1],p*q/(1+z));emit('radius2_first_order',sol[h2],p*q/(1+z))
live={r1:p+sol[h1]*x,r2:q+sol[h2]*x}
Q=sum(intake);Qinf=Q.subs({r1:p,r2:q,x:0})
qfrac=s.series(Q.subs(live)/Qinf-1,x,0,2).removeO()
ub=s.series(V.subs(live)-V.subs({r1:p,r2:q,x:0}),x,0,2).removeO()
masssum=2*a*(1+z)*(p+q)/c**2
emit('binding_energy',ub,-2*a*p*q*x)
emit('binding_source_ratio',s.cancel(qfrac/(ub/(masssum*c**2))),2*z)
force=-x*x*s.diff(V,x);F0=2*a*p*q*x*x
emit('force_shielding',s.series(force.subs(live)/F0,x,0,2).removeO(),1-z*(p+q)*x/(1+z))
Qprime=-x*x*s.diff(qfrac*Qinf,x);gamma=rho*Qprime**2/(4*s.pi*c)
m1=2*a*(1+z)*p/c**2;m2=2*a*(1+z)*q/c**2;reduced=m1*m2/(m1+m2)
v=s.symbols('v',positive=True);ratio=(gamma/(reduced*v*x)).subs({a:2*s.pi*rho*drop**2})
emit('monopole_kepler',s.simplify(ratio.subs(x,(1+z)*v**2/(c**2*(p+q)))),4*z*z*p*q/(p+q)**2*(v/c)**5)
# Exact no-rim monopole-mutual solution.
zero={z:0,r1:p/(1-q*x),r2:q/(1-p*x)}
emit('no_rim_intake1',intake[0].subs(zero),4*s.pi*drop*p)
emit('no_rim_intake2',intake[1].subs(zero),4*s.pi*drop*q)
# Collinear point source with constant strength and locally constant acceleration.
# R_ret=c*tau, beta=v(now)/c, eps=a*R_ret/c^2;
# r_now=R_ret*(1-beta+eps/2), kappa=1-beta+eps.
beta,eps=s.symbols('beta eps',real=True)
LW=(1-beta+eps/2)**2*(1-beta+2*eps)/(1-beta+eps)**3
emit('collinear_uniform_velocity',LW.subs(eps,0),s.Integer(1))
emit('collinear_linear_acceleration',s.diff(LW,eps).subs(eps,0),s.Integer(0))
print(json.dumps({'name':'collinear_acceleration_series','computed':str(s.factor(s.diff(LW,eps,2).subs(eps,0)/2)),'order':'coefficient of eps^2; constant source and locally constant acceleration only'}),flush=True)
# Outgoing self-inertia integral at zero frequency.
k,sigma,qq=s.symbols('k sigma qq',positive=True)
mzero=rho*qq**2/(6*s.pi**2*cs**2)*s.integrate(s.exp(-sigma*sigma*k*k),(k,0,s.oo))
Efq=rho*qq**2/(8*s.pi*R)
emit('outgoing_zero_frequency_mass',mzero.subs(sigma,R/s.sqrt(s.pi)),2*Efq/(3*cs**2))
# Residuals from saved Ritz values: arithmetic display, not an eigenproblem rerun.
for val in ('9.86960441298482','9.869604401089433'):
 print(json.dumps({'name':'ritz_error','saved':val,'absolute_residual':str(s.N(abs(s.Float(val,30)-s.pi**2),12))}),flush=True)
print(json.dumps({'equalities_checked':nchecks,'new_trajectories':0,'scope':'Author algebra reproduction; not independent review or microscopic derivation'}))
