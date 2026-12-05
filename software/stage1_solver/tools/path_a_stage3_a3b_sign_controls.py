"""Symbolic boundaries used by the fixed-grid positivity certificates."""
import sympy as s
from path_a_stage3_a3b_common import Ledger
out=Ledger("sign_controls_sympy")
t,u,v,M,R,n,p,B,e,d=s.symbols("t u v M R n p B eta d",positive=True)
r=(1+2*s.sqrt(R)*t)**s.Rational(1,2);m=(3*s.sqrt(M)*t/2)**s.Rational(2,3)
beta_integral=s.integrate((u*u+d)**(-p-1),(u,-s.oo,s.oo))
out.emit("barrier",rad=s.simplify(r*r.diff(t)-s.sqrt(R)),dust=s.simplify(s.sqrt(m)*m.diff(t)-s.sqrt(M)),
         H_integral=s.simplify(beta_integral-s.sqrt(s.pi)*s.gamma(p+s.Rational(1,2))/(s.gamma(p+1)*d**(p+s.Rational(1,2)))),
         dust_lower=s.simplify((M/d*s.sin(3*s.sqrt(d)*t/2)**2).diff(t)**2-9*(M/d*s.sin(3*s.sqrt(d)*t/2)**2)*(M-d*(M/d*s.sin(3*s.sqrt(d)*t/2)**2))),
         H_lower_enthalpy=s.expand((4*R+3*M+n*B)-3*(R+M+B)),H_upper_enthalpy=s.expand(4*(R+M+B)-(4*R+3*M+n*B)))
for pwr in (2,3):
    out.emit("comparison_moment",power=pwr,value=s.integrate((1+t**pwr)*s.exp(-t),(t,0,s.oo)))
