"""Exact critical-budget, FRW clock, metric current and volume-average controls."""
import sympy as s
from path_a_stage3_a3b_common import Ledger
out=Ledger("boundary_sympy")
a,ai,R,M,n,H,e,t,f,p0,D=s.symbols("a ai R M n H eta t f rhoRef D",positive=True)
Y,V=s.symbols("Y V",positive=True)
clock=2*(M*a-2*R)*s.sqrt(R+M*a)/(3*M**2)
out.emit("clock",derivative_residual=s.simplify(clock.diff(a)-a/s.sqrt(R+M*a)))
F=e*(1-s.exp(-(e-n*H)*t))/(e-n*H)
out.emit("exposure",fixed_H_residual=s.factor(F.diff(t)-e*s.exp((n*H-e)*t)),resonance=s.limit(F,e,n*H),initial=f*p0,
         velocity_to_bath_residual=s.factor(4*(n*s.sqrt(R+M+V+f*p0)/2)**2/n**2-R-M-V-f*p0))
phi,Psi,vo,dp,S,px,pxx,dvo,x=s.symbols("Phi Psi v dpsi Ppsi PX PXX dv X");l=s.symbols("l")
# To first order, sqrt(-g) = a^3(1+l(Phi-3Psi)); g^00 = 1-2l Phi.
dx=vo*dvo-vo**2*phi
current=(1+l*(phi-3*Psi))*(1-2*l*phi)*(px+l*pxx*dx)*(vo+l*dvo)
out.emit("metric_scalar_current",residual=s.factor(current.diff(l).subs(l,0)-((px+vo**2*pxx)*(dvo-vo*phi)-3*px*vo*Psi)))
avg,trace,lam=s.symbols("avgT T L")
out.emit("trace_subtraction_control",matter_tensor_shift_difference=s.expand((trace+4*D)-(avg+4*D)-(trace-avg)),
         local_curvature_shift_at_fixed_full_constant=s.diff((trace+4*D)/2+4*lam,D),
         explanation="Subtracting an averaged trace would cancel a constant. The stated action has no variation giving that subtraction.")
for w,frac in [(s.Rational(1,3),s.Rational(1,10)),(0,s.Rational(1,10)),(0,0)]:
    ai0=s.Rational(1,10**7);r=10**24*ai0**4*(1+frac if w else 1);m=10**20*ai0**3*(1 if w else 1+frac)
    expr=clock.subs({R:r,M:m});root=s.nsolve(expr-expr.subs(a,ai0)-10**4,a,300,prec=54)
    out.emit("FLRW_exact_clock_spot",w=str(w),f=str(frac),a=str(root),H2=str(s.N(r/root**4+m/root**3,48)))
