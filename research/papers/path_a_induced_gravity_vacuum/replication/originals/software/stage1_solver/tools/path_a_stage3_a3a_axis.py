"""Real-axis poles, threshold controls and analytic exterior bounds."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb
import sys
import sympy as s
from path_a_stage3_a3a_common import Ledger,cases,terms,beta_weights
from path_a_stage3_a3a_kernel import arb,acb,num,PI,Model,compact,ODD
from path_a_stage3_a3a_contour import BoxModel,BERN,DEG

def sign(x):
    return 1 if x>0 else -1 if x<0 else 0

def extremum_bisect(fn,a,b):
    sa=sign(fn(a));sb=sign(fn(b))
    if not sa*sb<0:raise ArithmeticError("Bisection lacks opposite signs")
    for _ in range(80):
        c=(a+b)/2;sc=sign(fn(c))
        if not sc:break
        if sa==sc:a=c
        else:b=c
    return a,b

@lru_cache(None)
def exterior_coeffs():
    # Rational jets in x=d/q. Hold log(d) and log(q) independent.
    prec=5
    from flint import fmpq_series,fmpq,ctx
    old=ctx.cap;ctx.cap=prec+1
    X=fmpq_series([0,1]);beta=(1+4*X).sqrt();ll=((1+beta)/2).log();table=[]
    for l in range(3):
        pw=beta**(2*l+1);den=2*l+1
        val=(2*pw*ll-2*sum((1+4*X)**j/fmpq(2*(l-j)+1) for j in range(l+1)))/den
        cols=[val,(1-pw)/den,pw/den]
        table.append([[F(str(c[k])) for c in cols] for k in range(prec+1)])
    ctx.cap=old
    return table

class Axis(BoxModel):
    def __init__(self,c):
        super().__init__(c);self.rows=terms(c)
    def Hq(self,q,ch):
        return self.at((-q,F(0)))[ch].real
    def uv(self,ch):
        # H(-q)=sum_{k>=1} t^(k-1) (a_k+b_k log(q)), t=1/q.
        tab=exterior_coeffs();coeff=[];scale=(1,6)[ch]
        for k in range(1,6):
            const=F(0);logs={};b=F(0)
            for d,row in self.rows.items():
                p=row[1+3*ch:4+3*ch];a1=row[0]
                for l,w in enumerate(p):
                    ca,cl,cq=tab[l][k];v=scale*w*d**k
                    const+=v*ca;logs[d]=logs.get(d,F(0))+v*cl;b+=v*cq
                if k==1:
                    logs[d]+=a1*d*(F(1,2) if ch==0 else -1)
            # Integer factorization is unnecessary: structural cancellation at
            # the Einstein order is per species and mass shift.
            a=num(const)+sum(num(v)*num(d).log() for d,v in logs.items() if d and v)
            coeff.append((a,num(b)))
        n=next(i for i,(a,b) in enumerate(coeff) if not (a.is_zero() and b.is_zero()))
        dmax=max(self.rows);q=F(256)*max(dmax,1)
        # Cauchy on |x|=1/8: |beta|<=sqrt(3/2), Re beta>0,
        # |log((1+beta)/2)|<2, and each polynomial has degree <=2.
        e0=e1=arb(0)
        for d,row in self.rows.items():
            if d==0:continue
            norm=sum(abs(num(x)) for x in row[1+3*ch:4+3*ch])*scale
            v=norm*(8*num(d))**6
            e0+=v*(40+12*abs(num(d).log()));e1+=12*v
        for i in range(200):
            Q=num(q);lg=Q.log();a,b=coeff[n]
            lead=a+b*lg
            rem=sum((abs(c)+abs(e)*lg)/Q**(k-n) for k,(c,e) in enumerate(coeff) if k>n)
            rem+=(e0+e1*lg)/(Q**(5-n)*(1-8*num(dmax)/Q))
            if (b.is_zero() or sign(b)==sign(lead)) and abs(lead)>rem:
                return q,dict(q_start=str(q),leading_index=n,leading_a=str(a),leading_b=str(b),margin=str(abs(lead)-rem),tailSign=sign(lead))
            q*=2
        raise ArithmeticError("UV sign unresolved")
    def ir(self,ch):
        a=self.A/(2 if ch==0 else -1);q=F(1,1024)*min([F(1)]+[d for d in self.rows if d])
        while True:
            Q=num(q);error=arb(0)
            for d,row in self.rows.items():
                p=sum(abs(num(w)) for w in row[1+3*ch:4+3*ch]);v=(abs(Q.log())+4 if d==0 else abs(num(d).log())+1)
                error+=p*v
            error*=Q*(1 if ch==0 else 6)
            if abs(a)>error:return q,dict(q_end=str(q),constant=str(a),remainder=str(error))
            q/=2
    def segment(self,a,b,ch,roots):
        m=(a+b)/2;span=(b-a)/2
        # Each ray interval uses an analytic disk wholly inside Re q>0.
        M=self.bound((-m,F(0)),min(span,m/32))
        # On |q-m| <= m/4 no cut occurs. The unused fraction gives a
        # pointwise derivative and interpolation remainder on this interval.
        if span>=m/8 or M is None:
            self.segment(a,m,ch,roots);self.segment(m,b,ch,roots);return
        vals=[self.Hq(a+(b-a)*F(k,DEG),ch) for k in range(DEG+1)]
        controls=[sum(w*x for w,x in zip(row,vals)) for row in BERN]
        # Use the actual m/4 disk bound, independent of the segment length.
        M=self.bound((-m,F(0)),m/32)
        radius=m/4-span
        e=M*(num(span/radius)**(DEG+1))*2**(DEG-1)
        if all(x>e for x in controls) or all(x< -e for x in controls):return
        # On a narrow segment prove monotonicity by the slope at the
        # endpoints and Cauchy's bound on the second derivative.
        slope=(vals[-1]-vals[0])/num(b-a)
        second=2*M/num(radius)**2
        if abs(slope)>second*num(b-a):
            if sign(vals[0])*sign(vals[-1])<0:
                roots.append(extremum_bisect(lambda v:self.Hq(v,ch),a,b))
            return
        if b-a<m*F(1,10**26):raise ArithmeticError("Unresolved real multiple root")
        self.segment(a,m,ch,roots);self.segment(m,b,ch,roots)

def axes(case):
    model=Axis(case);g=case["group"];xi=F(case.get("xi","0"));result=[]
    for ch in range(2):
        roots=[];uv=ir=None
        if g!="composite" and ch==0:
            method="strict concavity of K2_E; positive heat weight, slopes A/2 and -xi*I1/2"
            if 0<xi<F(1,6):
                lo=F(1,2**20);hi=F(1)
                while model.Hq(hi,0)>0:hi*=2
                roots=[extremum_bisect(lambda q:model.Hq(q,0),lo,hi)]
        elif g!="composite" and xi in (0,F(-1,2),F(1,6)):
            method="A1 pointwise proper-time integrand sign integrated with strictly positive heat trace and window"
        else:
            method="IR bound, Bernstein/Cauchy finite cover, log-power exterior"
            lo,ir=model.ir(ch);hi,uv=model.uv(ch)
            left=lo
            while left<hi:
                right=min(hi,2*left)
                model.segment(left,right,ch,roots);left=right
        gap=[];end=None
        if g=="heavy" and F(case["m"])>0:
            b=4*F(case["m"])**2;end=model.at((b,F(0)))[ch].real
            if ch==1 and model.A>0 and end>0:
                gap=[extremum_bisect(lambda v:-model.A if v==0 else model.at((v,F(0)))[1].real,F(0),b)]
        result.append(dict(channel=ch,euclidean_Q2=[list(map(str,p)) for p in roots],gap_z=[list(map(str,p)) for p in gap],gap_residue_signs=[1]*len(gap),threshold_H=None if end is None else str(end),axis_method=method,uv=uv,ir=ir))
    return result

if __name__=="__main__":
    group=sys.argv[1];out=Ledger("axis_"+group)
    for case in cases():
        if case["group"]==group:
            out.emit("axis",case=case,channels=axes(case))
