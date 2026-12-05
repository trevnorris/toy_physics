"""Heat-kernel and UV prefactors; independently derived above-cut finite-well values."""
import sympy as s
from path_a_stage3_a3a_common import Ledger
from path_a_stage3_a3a_kernel import Model,acb,compact
out=Ledger("asymptotics")
a,j,h,k,nu,w,L=s.symbols("a j h k nu w Lambda",positive=True)
bound=s.exp(-a*(nu**2-j**2)*k**2)
cont=-2*j*k/s.pi*s.exp(-a*nu**2*k**2)*s.integrate(s.exp(-a*w*w)/(w*w+j*j*k*k),(w,0,s.oo))
out.emit("heat_trace",continuum=cont,residual=s.simplify((bound+cont-bound*s.erf(j*k*s.sqrt(a))).rewrite(s.erfc)))
moment=4*s.integrate((s.exp(-a)-s.exp(-2*a))/s.sqrt(a),(a,0,s.oo))
out.emit("UV",regulated_A_over_h_a1_leading=s.factor(nu*(nu+1)*k*L*moment/s.sqrt(s.pi)),integral=moment,curvature_integrand_small_s="a1D F(0)/sqrt(s); locally integrable",I1_integrand_small_s="a1D/s^(3/2)",cutoff_substitution="x=s Lambda^2")
for nu,L in ((1,1),(2,2),(3,5)):
    m=Model(dict(group="PT",nu=nu,L=L,n=2,excess=True));z=acb(40,8);hs=m.H(z)
    out.emit("above_continuum",nu=nu,L=L,z=["40","8"],C_B=[compact((hs[0]-m.A/2)/z),compact((hs[1]+m.A)/(6*z))])
