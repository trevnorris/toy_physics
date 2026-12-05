"""Outward-rounded physical-sheet BV kernels in kappa or Lambda_grav units."""
import math
import sys
from functools import lru_cache
from fractions import Fraction as F
from path_a_stage3_a3a_common import SCRATCH, input_modes, terms, beta_weights

sys.path.insert(0,str(SCRATCH/"path_a_stage3_a3a_deps"))
from flint import arb, acb, ctx

ctx.prec=230
I=acb(0,1)
PI=arb.pi()
def num(x):
    v=F(x)
    return arb(v.numerator)/v.denominator
def odd(l):
    return sum(arb(1)/(2*i+1) for i in range(l+1))
ODD=[odd(l) for l in range(3)]
def zlog(z):
    return z.log()-I*PI if z.real.mid()>0 else (-z).log()
def sqrt_branch(x,side):
    if x.real.mid()<0:
        return side*I*(-x).sqrt()
    return x.sqrt()
def symball(r):
    return acb(arb(0,r.abs_upper()),arb(0,r.abs_upper()))
def moment(l,n):
    return F(2**n*math.factorial(n),math.prod(2*l+1+2*i for i in range(n+1)))
ORDER=24
MOM=[[num(moment(l,n))/n for n in range(1,ORDER+1)] for l in range(3)]
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def finite_j(d,ld,z,mlog):
    if d.is_zero():
        return [(mlog-2*ODD[l])/(2*l+1) for l in range(3)]
    b2=1-4*d/z
    b=sqrt_branch(b2,1)
    lr=mlog-ld+2*((1+b)/2).log()
    pp=b*lr
    return [ld+pp-2,(ld+b2*pp-2*(b2+arb(1)/3))/3,
            (ld+b2*b2*pp-2*(b2*b2+b2/3+arb(1)/5))/5]

def atanhc(x):
    if x.abs_upper()<arb(1)/16:
        p=acb(1)/49
        for l in range(23,-1,-1):
            p=arb(1)/(2*l+1)+x*p
        return p+symball(x.abs_upper()**25/(51*(1-x.abs_upper())))
    b=sqrt_branch(x,1)
    return ((1+b).log()-(1-b).log())/(2*b)

def continuum_j(nu,j,d,z):
    """Moments of 2 log(j+sqrt(nu^2+d-z(1-v^2)/4))."""
    V=z/4
    X=arb(nu*nu+d)
    U=X-V
    root=sqrt_branch(U,-1)
    end=X.sqrt()
    denom=end+root
    x=(j-root)*V/((j+root)*denom**2)
    fld=2*atanhc(x)/(denom*(j+root))
    # S0=2 atanh(sqrt(V)/(end+sqrt(U)))/sqrt(V).
    S=2*atanhc(V/denom**2)/denom
    out=[]
    for l in range(3):
        vn=(j*j-U)*fld+arb(1)/(2*l+1)-j*S
        out.append((2*(j+end).log()-2*vn)/(2*l+1))
        fld=vn/V
        S=(end-(2*l+1)*U*S)/((2*l+2)*V)
    return out

class Model:
    def __init__(self,case):
        self.case=case
        self.terms=[]
        self.A=arb(0)
        entries=terms(case)
        self.masses=sorted(entries)
        for m in self.masses:
            a,*co=entries[m]
            d=num(m);ld=arb(0) if not m else d.log()
            self.A+=num(a)*d*ld
            self.terms.append((d,ld,[num(v) for v in co[:3]],[num(v) for v in co[3:]]))
        self.extra=case.get("excess",False)
        self.ct=[]
        if self.extra:
            nu=case["nu"]
            for l in range(case["n"]+1):
                d=l*case["L"]**2;w=(-1)**l*math.comb(case["n"],l)
                y=arb(nu*nu+d).sqrt()
                for j in range(1,nu+1):
                    b=d+nu**2-j*j
                    self.A+=arb(w)/6*(-2*b*(y+j).log()-2*j*y)
                    self.ct.append((nu,j,d,w))
        self._series={}

    def tail(self,start):
        if start in self._series:
            return self._series[start]
        result=[]
        for ch in range(2):
            zero=arb(0);co=[arb(0) for i in range(ORDER)];bound=arb(0)
            for d,ld,p,r in self.terms[start:]:
                v=(p,r)[ch]
                zero-=ld*sum(v[l]/(2*l+1) for l in range(3))
                step=1/(4*d);power=step
                for n in range(ORDER):
                    co[n]+=power*sum(v[l]*MOM[l][n] for l in range(3))
                    power*=step
                bound+=power*sum(abs(v[l])/(2*l+1) for l in range(3))
            result.append((zero,co,bound))
        self._series[start]=result
        return result

    def H(self,z):
        z=acb(z);radius=z.abs_upper()
        mlog=zlog(z)
        cr=[acb(0),acb(0)]
        for i,(d,ld,p,r) in enumerate(self.terms):
            if d>2*radius:
                for ch,(zero,co,bound) in enumerate(self.tail(i)):
                    y=co[-1]
                    for a in reversed(co[:-1]):
                        y=y*z+a
                    cr[ch]+=zero+z*y+symball(bound*radius**(ORDER+1)/((ORDER+1)*(1-radius/(4*d))))
                break
            js=finite_j(d,ld,z,mlog)
            cr[0]-=dot(p,js)
            cr[1]-=dot(r,js)
        if self.extra:
            row=[acb(0) for l in range(3)]
            for nu,j,d,w in self.ct:
                for l,v in enumerate(continuum_j(nu,j,d,z)):
                    row[l]+=w*v
            _,p,r=beta_weights("scalar",0)
            cr[0]+=dot(list(map(num,p)),row)
            cr[1]+=dot(list(map(num,r)),row)
        return (self.A/2+z*cr[0],-self.A+6*z*cr[1])

def compact(v,digits=45):
    return [v.real.str(digits),v.imag.str(digits)]
