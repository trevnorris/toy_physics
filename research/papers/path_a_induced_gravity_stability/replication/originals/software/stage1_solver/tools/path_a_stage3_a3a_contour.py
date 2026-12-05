"""Arb interpolation enclosures of analytic kernel images, including both cut banks."""
import math
from fractions import Fraction as F
from functools import lru_cache
import sympy as sy
from path_a_stage3_a3a_kernel import Model,arb,acb,PI,num,compact,symball

DEG=8
BM=sy.Matrix([[sy.binomial(DEG,k)*sy.Rational(i,DEG)**k*(1-sy.Rational(i,DEG))**(DEG-k) for k in range(DEG+1)] for i in range(DEG+1)]).inv()
BERN=[[num(F(int(x.p),int(x.q))) for x in BM.row(i)] for i in range(DEG+1)]

def ball(z):
    return acb(num(z[0]),num(z[1]))
def lerp(a,b,t):
    return tuple(x+t*(y-x) for x,y in zip(a,b))
def hull(x):
    lo=min(t.lower() for t in x);hi=max(t.upper() for t in x)
    return lo.union(hi)

class BoxModel:
    def __init__(self,case):
        self.model=Model(case)
        self.thresholds=sorted({F(0),*(4*m for m in self.model.masses)})
        if self.model.extra:
            self.thresholds=sorted(set(self.thresholds)|{4*(nu*nu+d) for nu,j,d,w in self.model.ct})
        self.maxd=max(self.thresholds)/4
        self.norm=sum(sum(x.abs_upper() for x in (*p,*r)) for d,ld,p,r in self.model.terms)
        self.A=self.model.A
        self.pieces=0
        self.at=lru_cache(maxsize=262144)(lambda xy:self.model.H(ball(xy)))
        self.arc=lru_cache(maxsize=131072)(self._arc)

    def bound(self,mid,half):
        # Lift through a bank only when the expanded disk crosses no branch endpoint.
        wide=8*half
        if abs(mid[1])<=wide and any(abs(t-mid[0])<=wide for t in self.thresholds):
            return None
        c=abs(ball(mid));rad=num(wide)
        if not c>2*rad:
            return None
        low=(c-rad).lower();hi=(c+rad).upper();dmax=num(self.maxd)
        # d-z(1-v^2)/4=(z/4)(v-beta)(v+beta), int log^-|v-b| dv <= 2.
        # A continued cut contributes at most 2pi |beta|^(2l+1)/(2l+1).
        bank=(1+hi/low).sqrt()**5
        jbound=abs((low/4).log())+abs((hi/4).log())+4+2*(1+(1+4*dmax/low).sqrt()).log()+PI+2*PI*bank
        M=abs(self.A)+6*hi*self.norm*jbound
        if self.model.extra:
            for nu,j,d,w in self.model.ct:
                # The continuum cut uses k=u sqrt(z/4-nu^2-d). The crossing
                # rule above keeps Re(k_end^2)>=0 on each active lifted disk.
                g=arb(nu*nu+d);K=(hi/4+g).sqrt()
                physical=2*((j+K).log()+PI)
                continued=4*K/j*(1+4*(g+K*K)/low).sqrt()**5
                M+=6*hi*abs(w)*(physical+continued)
        return M.upper()

    def _arc(self,a,b):
        mid=lerp(a,b,F(1,2)); half=(abs(b[0]-a[0])+abs(b[1]-a[1]))/2
        # Try the direct range first. The physical formula is evaluated on
        # the actual upper segment, not over an unqualified crossed branch.
        za,zb=ball(a),ball(b)
        direct=self.model.H(za.union(zb))
        good=[v.is_finite() and not v.contains(0) for v in direct]
        if not all(good):
            M=self.bound(mid,half)
            if M is not None:
                vals=[self.at(lerp(a,b,F(k,DEG))) for k in range(DEG+1)]
                # Cauchy on disks of radius 7 half-lengths around interpolation
                # nodes and points; Hermite-Genocchi divided-difference bound.
                # On [-1,1] two endpoint factors multiply to at most one and the
                # other factors have absolute value <=2.
                err=M*2**(DEG-1)/7**(DEG+1)
                for ch in range(2):
                    if good[ch]:
                        continue
                    v=[x[ch] for x in vals]
                    control=[sum(w*y for w,y in zip(row,v)) for row in BERN]
                    rot=v[DEG//2].conjugate()
                    good[ch]=all((x*rot).real>err*abs(rot) for x in control)
        if all(good):
            self.pieces+=1
            h1=self.at(a);h2=self.at(b)
            angles=tuple((y/x).arg() for x,y in zip(h1,h2))
            moments=tuple(complex(float(mid[0]),float(mid[1]))*complex((y/x).log().mid()) for x,y in zip(h1,h2))
            return angles,moments
        if half<F(1,10**42):
            raise ArithmeticError(f"Boundary intersection or unresolved range at {mid}")
        left=self.arc(a,mid);right=self.arc(mid,b)
        return tuple(tuple(x+y for x,y in zip(l,r)) for l,r in zip(left,right))

    def box(self,bounds):
        a,b,c,d=bounds
        corners=[(a,c),(b,c),(b,d),(a,d)]
        vals=[self.arc(x,y) for x,y in zip(corners,corners[1:]+corners[:1])]
        winding=[sum(v[0][i] for v in vals)/(2*PI) for i in range(2)]
        integer=[w.unique_fmpz() for w in winding]
        if any(x is None for x in integer):
            raise ArithmeticError("No unique integer in enclosed winding")
        means=[sum(v[1][i] for v in vals)/(2j*math.pi) for i in range(2)]
        return [int(v) for v in integer],means,winding

    def root(self,seed,ch):
        z=acb(seed.real,seed.imag)
        for _ in range(45):
            h=self.model.H(z)[ch]
            t=num(F(1,10**14))*max(abs(z).mid(),num(F(1,10**4)))
            derivative=(self.model.H(z+t)[ch]-self.model.H(z-t)[ch])/(2*t)
            if not derivative.is_finite() or derivative.contains(0):
                return None
            step=(h/derivative).mid()
            if not step.is_finite():
                return None
            z=(z-step).mid()
            if z.imag<=0:
                return None
            if abs(step)<num(F(1,10**16))*max(arb(1),abs(z)):
                return z
        return None

    def isolate(self,bounds,counts,means,ch):
        if counts[ch]==0:
            return []
        if counts[ch]==1:
            z=self.root(means[ch],ch)
            if z is not None:
                x,y=F(str(float(z.real.mid()))),F(str(float(z.imag.mid())))
                dx=max(F(1),abs(x),abs(y))*F(1,10**11)
                a,b,c,d=bounds
                if a<x-dx<x+dx<b and c<y-dx<y+dx<d:
                    small=(x-dx,x+dx,y-dx,y+dx)
                    n,_,w=self.box(small)
                    if n[ch]==1:
                        return [dict(z=compact(z),box=list(map(str,small)),winding=str(w[ch]))]
        a,b,c,d=bounds
        if b-a>d-c:
            m=(a+b)/2;parts=((a,m,c,d),(m,b,c,d))
        else:
            m=(c+d)/2;parts=((a,b,c,m),(a,b,m,d))
        roots=[]
        for box in parts:
            n,cm,_=self.box(box)
            roots+=self.isolate(box,n,cm,ch)
        return roots
