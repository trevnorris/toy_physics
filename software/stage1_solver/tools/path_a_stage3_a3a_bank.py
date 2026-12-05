"""Physical upper-bank count closed by a certified log-power exterior semicircle."""
from fractions import Fraction as F
from functools import lru_cache
from math import floor,log2
from path_a_stage3_a3a_axis import Axis,extremum_bisect,exterior_coeffs,sign
from path_a_stage3_a3a_contour import BERN,DEG,lerp,ball
from path_a_stage3_a3a_kernel import arb,acb,num,PI,I,compact

def bern_error(M,r):
    # For the nine equispaced interpolation nodes on [-1,1], pair the
    # nearest endpoint and its neighbor, then bound the remaining factors.
    # Also valid with the coarser uniform product bound used here.
    return M*2**(DEG-1)*r**(DEG+1)
def pair_halfradius(x,y):
    return (abs(x[0]-y[0])+abs(x[1]-y[1]))/2
def distance(z,w):
    return max(abs(z[0]-w[0]),abs(z[1]-w[1]))

class Adaptive(Axis):
    def _arc(self,a,b):
        mid=lerp(a,b,F(1,2));half=pair_halfradius(a,b)
        za,zb=ball(a),ball(b)
        direct=self.model.H(za.union(zb))
        good=[v.is_finite() and not v.contains(0) for v in direct]
        if not all(good):
            rad=min(distance(mid,(t,F(0))) for t in self.thresholds)/4
            if rad>2*half:
                M=self.bound(mid,rad/8)
                if M is not None:
                    values=[self.at(lerp(a,b,F(k,DEG))) for k in range(DEG+1)]
                    err=bern_error(M,num(half/(rad-half)))
                    for ch in range(2):
                        if good[ch]:continue
                        v=[p[ch] for p in values];rot=v[4].conjugate()
                        control=[sum(w*z for w,z in zip(row,v)) for row in BERN]
                        good[ch]=all((u*rot).real>err*abs(rot) for u in control)
        if all(good):
            self.pieces+=1
            h1=self.at(a);h2=self.at(b)
            changes=tuple((y/x).arg() for x,y in zip(h1,h2))
            moment=tuple(complex(float(mid[0]),float(mid[1]))*complex((y/x).log().mid()) for x,y in zip(h1,h2))
            return changes,moment
        if half<F(1,10**45):raise ArithmeticError("Kernel touches contour or range is unresolved at "+str(mid))
        left=self.arc(a,mid);right=self.arc(mid,b)
        return tuple(tuple(x+y for x,y in zip(l,r)) for l,r in zip(left,right))

    def exterior(self,ch):
        # Same convergent expansion as Axis.uv, now uniform for |arg(-z)|<=pi.
        tab=exterior_coeffs();scale=(1,6)[ch];coeff=[]
        for k in range(1,6):
            c=F(0);b=F(0);logs={}
            for d,row in self.rows.items():
                for l,w in enumerate(row[1+3*ch:4+3*ch]):
                    ca,cl,cq=tab[l][k];v=scale*w*d**k
                    c+=v*ca;b+=v*cq;logs[d]=logs.get(d,F(0))+v*cl
                if k==1:logs[d]+=row[0]*d*(F(1,2) if ch==0 else -1)
            coeff.append((num(c)+sum(num(v)*num(d).log() for d,v in logs.items() if d and v),num(b)))
        n=next(i for i,(a,b) in enumerate(coeff) if not(a.is_zero() and b.is_zero()))
        dmax=max(self.rows);S=max(dmax,F(1))*256
        e0=e1=arb(0)
        for d,row in self.rows.items():
            if d==0:continue
            v=sum(abs(num(x)) for x in row[1+3*ch:4+3*ch])*scale*(8*num(d))**6
            e0+=v*(40+12*abs(num(d).log()));e1+=12*v
        for _ in range(256):
            Q=num(S);lg=Q.log();a,b=coeff[n];lead=a+b*lg
            rem=sum((abs(c)+abs(e)*(lg+PI))/Q**(k-n) for k,(c,e) in enumerate(coeff) if k>n)
            rem+=(e0+e1*(lg+PI))/(Q**(5-n)*(1-8*num(dmax)/Q))
            if (b.is_zero() or sign(b)==sign(lead)) and abs(lead)>rem:
                return S,n,a,b,rem/abs(lead)
            S*=2
        raise ArithmeticError("Complex exterior not separated")

    def global_counts(self,axis_counts):
        small=min(self.ir(ch)[0] for ch in range(2))/8
        while small>=min(t for t in self.thresholds if t>0)/8:small/=2
        initial=[self.A/2,-self.A]
        hs=self.at((small,F(0)))
        # Factor of eight below the certified real IR end allows the extra pi
        # in the massless logarithm and log(1-s/4d) for the first massive terms.
        current=[(h/a).arg() for h,a in zip(hs,initial)]
        ext=[self.exterior(ch) for ch in range(2)]
        stops=sorted(set([small,*[t for t in self.thresholds if t>small],*[e[0] for e in ext]]))
        out=[None,None]
        for left,right in zip(stops,stops[1:]):
            angles,_=self.arc((left,F(0)),(right,F(0)))
            current=[x+y for x,y in zip(current,angles)]
            for ch,(S,n,a,b,error) in enumerate(ext):
                if right!=S:continue
                lg=num(S).log();lead=(a+b*(lg-I*PI))*(-1/num(S))**n
                hpos=self.at((S,F(0)))[ch]
                arc=-n*PI+(acb(a+b*lg)/(a+b*(lg-I*PI))).arg()-(hpos/lead).arg()
                winding=(current[ch]+arc-axis_counts[ch]*PI)/(2*PI)
                k=winding.unique_fmpz()
                if k is None or int(k)<0:raise ArithmeticError("Global count unresolved: "+str(winding))
                out[ch]=dict(upper=int(k),winding=str(winding),radius=str(S),exterior_order=n,rouche_fraction=str(error),euclidean=axis_counts[ch])
        return out
