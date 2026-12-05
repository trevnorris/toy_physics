"""One signed bound for every Taylor coefficient of the massless conformal trace gap."""
from fractions import Fraction as F
from path_a_stage3_a3a_common import Ledger,input_modes,beta_weights
import sympy as s
out=Ledger("trace_bound")
p=beta_weights("scalar",F(1,6))[2]
out.emit("origin",B0=s.factor(sum(2*a*sum(s.Rational(1,2*j+1) for j in range(l+1))/(2*l+1) for l,a in enumerate(p))),massless_log_weight=sum(p[l]/(2*l+1) for l in range(3)))
for N in (2,5,10,20):
    c=dict(group="bilayer",xi="1/6",n=2,N=N,eps="0.1")
    masses=[x[2] for x in input_modes(c) if x[2]]
    # At every n>=1 each positive-mode second difference is <= 1/lambda^n.
    # The massless regulator terms are -2+1/2^n <= -3/2.
    maximum=-F(3,2)+sum(1/m for m in masses)
    out.emit("all_positive_orders",case=c,least_mass_squared=str(min(masses)),upper_bound=str(maximum),decimal=float(maximum),B0_negative=True,coefficient_sign=s.sign(s.Rational(maximum.numerator,maximum.denominator)))
