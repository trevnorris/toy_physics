"""Exact scalaron positivity, smooth windows, integrated moments, and independent spots."""
import math
from fractions import Fraction as F
import sympy as s
from path_a_stage3_a3a_common import Ledger, input_modes, beta_weights
out=Ledger("checks_sympy")
n,x=s.symbols("n xi",nonnegative=True);a=s.Rational(1,4)
b0=(x-a)**2/2;b1=(x-a)/4;b2=s.Rational(5,288)
moment=b0+b1/(2*n+3)+3*b2/((2*n+3)*(2*n+5))
xm=s.solve(s.diff(moment,x),x)[0]
out.emit("scalaron",normalized_FR_moment=s.factor(moment),minimizer=xm,minimum=s.factor(moment.subs(x,xm)),square_completion=s.factor(moment-(x-xm)**2/2-moment.subs(x,xm)),gap_residue="1/(z*H0prime), H0prime=6(B+z*dB/dz)")
p,nu,t,j,v=s.symbols("p nu t j v",positive=True);k=s.symbols("kappa",positive=True)
norm=s.integrate(2*j/(s.pi*(p*p+j*j)),(p,0,s.oo))
y=s.symbols("y",positive=True)
# d/dy of the Cauchy-distributed continuum log at fixed positive y
diff=s.apart(4*j*y/(s.pi*(p*p+j*j)*(p*p+y*y)),p)
val=s.factor(s.integrate(diff,(p,0,s.oo),conds="none"))
out.emit("continuum_log",normalization=norm,derivative=val,residual=s.simplify(val-2/(j+y)),primitive="2 log(j+y); constant fixed at large y")
u,f=s.symbols("u f");i=2*(1-f)/u;ii=2*(1-3*i)/u
listed=[(6*f+u-6)/(12*u*u),(144*f*u*u*x*x-72*f*u*u*x+9*f*u*u-144*f*u*x+36*f*u+60*f+144*u*x-26*u-60)/(288*u*u),-(3*f*u+12*f-u-12)/(6*u*u),-(3*f*u+30*f+2*u-30)/(36*u*u),(3*f*u*u+12*f*u+12*f-10*u-12)/(12*u*u),-(3*f*u*u+12*f*u-60*f-22*u+60)/(144*u*u)]
derived=[]
for spin in ("scalar","Dirac","Maxwell"):
    _,w,r=beta_weights(spin,0)
    for coeff in (w,[b0,b1,b2] if spin=="scalar" else r):
        derived.append(sum(c*m for c,m in zip(coeff,[f,i,ii])))
out.emit("BV_residuals",six=list(map(s.factor,[a-b for a,b in zip(derived,listed)])))
def q(x):
    x=F(x);return s.Rational(x.numerator,x.denominator)
def exactmom(m,z):
    if m==0:return [(s.log(-z)-2*sum(s.Rational(1,2*k+1) for k in range(l+1)))/(2*l+1) for l in range(3)]
    b=s.sqrt(1-4*m/z)
    lr=s.log(-z/m)+2*s.log((1+b)/2)
    return [(s.log(m)+b**(2*l+1)*lr-2*sum(b**(2*k)/s.Integer(2*(l-k)+1) for k in range(l+1)))/(2*l+1) for l in range(3)]
def ei(v):return v*s.log(v) if v else 0
for case in [dict(group="heavy",n=2,m="2",xi="1/12"),dict(group="bilayer",n=2,eps="0.1",N=5,xi="0"),*[dict(group="composite",n=3,pop=p,r=".05") for p in ("PathB","Mix1","Mix2")]]:
    z=2+3*s.I;A=0;C=[0,0]
    for spin,xi,m,L,count in input_modes(case):
        a,p,r=beta_weights(spin,xi)
        for j in range(case["n"]+1):
            d=q(m+j*L);weight=(-1)**j*math.comb(case["n"],j)*count;mom=exactmom(d,z)
            A+=weight*q(a)*ei(d)
            for ch,co in enumerate((p,r)):
                C[ch]-=weight*sum(q(w)*v for w,v in zip(co,mom))
    out.emit("independent_spot",case=case,z=["2","3"],A=s.N(A,52),H=[str(s.N(h,52)) for h in (A/2+z*C[0],-A+6*z*C[1])])
