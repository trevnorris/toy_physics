"""Stage M1.1. Algebra from the flat five-dimensional density and the first integral."""
import json
from pathlib import Path

import sympy as S

out = Path("research/pde_ledger_v3/_measurements/model_m_stage1_m1_data/sympy.json")
results = {}
def record(name, expr):
    results[name] = S.sstr(expr)

# Grade actual monomials before comparing each with its physical quantity.
M, L, T, Q = S.symbols("M L T Q", positive=True)
hbar, c = M*L**2/T, L/T
action, area, density = hbar, L**3, M/(L**2*T**2)
V, K, d, z, spin, aux, conn = density, density*L**2, 1/L, L**(-S.Rational(3,2)), L**-2, L**-2, 1/L
rows = [
    ("material action",K*d**2*T*L**4,action), ("wall length",S.sqrt(K/V),L),
    ("wall tension",S.sqrt(K*V),M/(L*T**2)), ("face pressure",S.sqrt(K*V)/L,M/(L**2*T**2)),
    ("width curvature",S.sqrt(K*V)/L**2,M/(L**3*T**2)), ("quantum coupling",hbar*c/(K*L**3),1),
    ("density amplitude shift",K*d**2/V,1), ("radial gap frequency squared",c**2*V/K,T**-2),
    ("phase momentum density",K*d/c,hbar/L**4), ("bulk flux density",c*V,M/(L*T**3)),
    ("CP kinetic action",hbar*c*(d*z)**2*T*L**4,action), ("constraint term",hbar*c*aux*z**2,density),
    ("CP cutoff stiffness",z**2/d**3,1), ("Dirac kinetic density",hbar*c*spin**2*d,density),
    ("Yukawa gap energy",hbar*c/S.sqrt(K/V),M*L**2/T**2),
    ("charge on a time slice",Q*spin**2*L**4,Q), ("normal electric current",Q*c*spin**2,Q/(L**3*T)),
    ("SI vector potential",hbar*conn/Q,M*L/(T*Q)), ("magnetic induction",hbar*conn*d/Q,M/(T*Q)),
    ("electric field",hbar*c*conn*d/Q,M*L/(T**2*Q)), ("inverse permeability",c*Q**2/hbar,Q**2/(M*L)),
    ("bulk photon stiffness",density/(hbar*c*(d*conn)**2),1/L),
    ("width kinetic coefficient",K*d**2*L,M/(L*T**2))]
results["balances"] = [{"name":n, "from_monomial":str(a), "required":str(b), "residual_exponents":
    [S.expand_power_base(a/b).as_powers_dict().get(j,0) for j in (M,L,T,Q)]} for n,a,b in rows]
e,t,u,y = S.symbols("epsilon theta u y",positive=True)
U = 1-S.cos(t)+e*(1-S.cos(t/2))
# y=-cot(theta/4); replace trig via theta=2pi+4 atan(y).
V_y = S.factor(S.trigsimp(S.expand_trig(U.subs(t,2*S.pi+4*S.atan(y)))))
speed2 = S.factor(2*V_y*(1+y*y)**2/16)
kap2, a2 = speed2.coeff(y,2), speed2.subs(y,0)
kap2 = S.expand(speed2).coeff(y,2)
record("y_prime_squared",speed2)
record("profile_scale_squared",a2/kap2)
record("face_x",S.asinh(S.cot(t/4)*S.sqrt(kap2/a2))/S.sqrt(kap2))
record("tension",S.integrate(8*S.sqrt(4*u*u+e),(u,-1,1)))
record("control_pressure_mismatch",S.simplify(U.subs(t,2*S.pi)-U.subs(t,0)))
record("static_first_integral", S.Symbol("vtheta")**2/2-U)
# Differentiate the fixed-endpoint constrained first integral in the interior.
p = S.symbols("p")
record("width_integrand_pressure_derivative",S.diff((2*(U+p))**(-S.Rational(1,2)),p))
r,kp,vp,v,n,gd,w,rt,rx,pt,px = S.symbols("r Kp Vp v nu g W rt rx pt px",positive=True)
fluid = kp*(rt**2-rx**2+r**2*((n+pt)**2-px**2))/2-vp*(r*r-v*v)**2/4+gd*kp*w*((n+pt)**2-px**2-n*n)/2
base = {pt:0,px:0,rt:0,rx:0}
r02=S.solve(S.diff(fluid,r).subs(base)/r,r**2)[0]
record("rho_nu_squared",r02)
record("static_portal_force",S.diff(fluid,w).subs(base))
m2=S.factor((-S.diff(fluid,r,2)/kp).subs(base).subs(r**2,r02))
mix=S.diff(fluid,r,pt).subs(base)/(kp*r)
q,h = S.symbols("k_squared frequency_squared")
poly=S.expand((h-q-m2)*(h-q)-mix**2*h)
record("radial_curvature",m2)
record("dispersion_determinant",poly)
record("radial_pole_squared",S.solve(poly.subs(q,0)/h,h)[0])
sound=S.factor(-S.diff(poly,q).subs({q:0,h:0})/S.diff(poly,h).subs({q:0,h:0}))
record("sound_speed_squared_over_c_squared",sound)
record("bending_cone_kw_squared_over_kpar_squared",S.factor(1/sound-1))
# Outward conormal sign chosen by decaying positive exterior mass solution.
I=S.I
g0=S.Matrix.vstack(S.Matrix.hstack(S.zeros(2),S.eye(2)),S.Matrix.hstack(S.eye(2),S.zeros(2)))
g5=S.diag(-1,-1,1,1)
G4=-I*g5
for sign,side in [(-1,"left"),(1,"right")]:
    allowed=(S.eye(4)-I*sign*G4)/2
    record(side+"_allowed",allowed.diagonal())
    record(side+"_normal_current_form",allowed.H*g0*G4*allowed)
    record(side+"_projector_defect",allowed**2-allowed)
# Thickness H is full face separation. For the constrained family theta(x;p)
# define I(t)=int_(2pi)^t (2U)^(-3/2) dt. Interior d_H theta at fixed x:
vel, integ, ie, theta_b = S.symbols("theta_prime I_partial I_edge theta_b",positive=True)
xp=-integ
Hp=-2*ie
record("interior_fixed_x_dtheta_dH",-vel*xp/Hp)
record("classical_width_stiffness_dimensionless",1/(2*ie))
record("outer_dtheta_dH_squared",(-vel/2)**2)
results["engine"]=S.__version__
out.write_text(json.dumps(results,indent=2,default=str)+"\n")
print(out, "balances",len(rows),"quantities",len(results)-2)
if any(S.simplify(a/b-1)!=0 for _,a,b in rows):
    raise ValueError("nonzero dimensional residual")
