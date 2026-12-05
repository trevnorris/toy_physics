"""Enclose the negative-shift lifetime sign for each fixed-grid preparation."""
from fractions import Fraction as F
from pathlib import Path
import sys
from path_a_stage3_a3b_common import Ledger,ROOT

sys.path.insert(0,str(ROOT/"_scratch/path_a_stage3_a3a/path_a_stage3_a3a_deps"))
from flint import arb,ctx
ctx.prec=100
out=Ledger("signs")
def a(x):
    q=F(x);return arb(q.numerator)/q.denominator
def ipow(x,y):return (x.log()*a(y)).exp()
def full_integral(power,d):
    p=a(power)
    return arb.pi().sqrt()*(p+a("1/2")).gamma()/((p+1).gamma()*ipow(d,power+F(1,2)))
R=a(10**24);M=a(10**20);D=a("1/2")
def dust_witness(f):
    # Independent variable N=log(a/a_i). Enclose elapsed time and the dimensionless loss I.
    # The tube is needed only until I>f or the first hypothetical violation of I<=f.
    lower_t=upper_t=lower_i=upper_i=arb(0);index=0
    denom=2**15
    while index<17*denom:
        # Exact rational step. Early on ordinary radiation controls the lower H bound.
        stride=16 if index<13*denom else 1
        step=a(F(stride,denom));N=a(F(index,denom));right=N+step
        r0=R*(-4*N).exp();r1=R*(-4*right).exp()
        m0=M*(-3*N).exp();m1=M*(-3*right).exp()
        v0=D*(-lower_t).exp()
        def before_edge(loss_hi):
            return r1+m1*(1+f-loss_hi)-v0
        # Bootstrap a bound for elapsed time and hence loss on this single N cell.
        hlo=before_edge(upper_i).lower()
        if not hlo>0:raise ArithmeticError("H lower bound before loss witness")
        time_cap=2*step/hlo.sqrt()
        maxrate=v0/m1
        loss_cap=(upper_i+time_cap*maxrate).upper()
        if loss_cap>f:loss_cap=f
        hwhole=before_edge(loss_cap).lower()
        if not hwhole>0:raise ArithmeticError("Positive H enclosure lost")
        dt_hi=(step/hwhole.sqrt()).upper()
        if not dt_hi<time_cap:raise ArithmeticError("Step tube fails bootstrap")
        v1=D*(-upper_t-dt_hi).exp()
        hmax=(r0+m0*(1+f-lower_i)-v1).upper()
        dt_lo=(step/hmax.sqrt()).lower()
        lower_i=(lower_i+dt_lo*v1/m0).lower();upper_i=(upper_i+dt_hi*maxrate).upper()
        lower_t=(lower_t+dt_lo).lower();upper_t=(upper_t+dt_hi).upper()
        index+=stride
        if lower_i>f:
            return dict(witness_N=str(F(index,denom)),time=[str(lower_t),str(upper_t)],loss_lower=str(lower_i),step_denominator=denom)
    raise ArithmeticError("Loss witness not reached")
for n,base in [(3,M),(4,R)]:
    for eta in (F(1,10000),F(1),F(10000),F(10**8)):
        for frac in map(F,("0",".01",".05",".1",".5","5")):
            f=a(frac);rate=a(eta);rf=R*(1+f) if n==4 else R;mf=M*(1+f) if n==3 else M
            if frac==0:
                sign=False;proof="negative initial derivative";data=dict(derivative=str(-D*rate))
            elif eta>=10000:
                bound=D/base*2**(n-1)*(3*ipow(1+2*rf.sqrt()/rate,F(n,2))+7*ipow(3*mf.sqrt()/(2*rate),F(2*n,3)))
                sign=bool(bound<f);proof="upper expanding-scale supersolution";data=dict(loss_upper=str(bound))
                if not sign:raise ValueError(data)
            elif eta<1:
                dmin=D*(-4*rate).exp();split=a("0.05")
                if not 2*arb.pi()/(3*dmin.sqrt())<4:raise ValueError("lifetime bound")
                U=D*rate*2/(3*base)*(ipow(rf/split,F(n,4))*full_integral(F(n,4),dmin)+ipow(mf/(1-split),F(n,3))*full_integral(F(n,3),dmin))
                j=F(n,3);lower_integral=full_integral(j,D)-2/(a(1+2*j)*ipow(a(10),1+2*j))
                L=D*rate*(-4*rate).exp()/(2*base)*ipow(M,j)*lower_integral
                if U<f:sign=True
                elif L>f:sign=False
                else:raise ArithmeticError("Unseparated slow transfer budget")
                proof="lifetime Raychaudhuri comparison";data=dict(loss_upper=str(U),lower_if_positive=str(L))
            elif n==4:
                t0=a(".65");earliest=(a(10**12)/D.sqrt()).atan()/(2*D.sqrt())
                x3=M/D*(3*D.sqrt()*t0/2).sin()**2
                lower=D*(1-t0)*(-arb(1)).exp()*ipow(x3,F(4,3))/R
                if not earliest>1 or not lower>f:raise ValueError("Radiation comparison")
                sign=False;proof="ordinary-dust lower expansion bound";data=dict(loss_lower_if_positive=str(lower))
            else:
                sign=False;proof="interval loss witness in log scale";data=dust_witness(f)
            out.emit("sign_certificate",n=n,eta=float(eta),f=float(frac),nonnegative=sign,proof=proof,**data)
