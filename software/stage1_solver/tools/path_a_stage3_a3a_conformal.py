"""Resolve the removable massless trace cut for conformal scalar models."""
from fractions import Fraction as F
from path_a_stage3_a3a_common import Ledger,cases,terms
from path_a_stage3_a3a_kernel import num,arb,acb,finite_j,ODD,dot,PI,I,compact
from path_a_stage3_a3a_axis import extremum_bisect,sign

def conformal(case):
    rows=terms(case);masses=sorted(rows);p=list(map(num,rows[F(0)][4:]))
    anchor=sum(2*p[l]*ODD[l]/(2*l+1) for l in range(3))
    threshold=min(4*d for d in masses if d and any(rows[d][4:]))
    # Below the first active cut:
    # B(z)=anchor+sum b_n z^n sum_d c_d/d^n /n (n>=1).
    # The constant from every massive log is zero at conformal coupling.
    weights={d:rows[d][4]/rows[F(0)][4] for d in masses if d}
    def value(v):
        if v==0:return anchor
        z=acb(num(v));result=acb(anchor)
        for d,w in weights.items():
            js=finite_j(num(d),num(d).log(),z,z.log()-I*PI)
            result-=num(w)*dot(p,js)
        return result.real
    def cover(a,b,roots):
        # Disk-free interval calculation. Higher powers are uniformly bounded
        # at z=0 by the series; the endpoint z=4d uses the exact square root.
        if a==0:
            m=b;ratio=num(m/threshold)
            if ratio<1:
                norm=sum(abs(c)/(2*l+1) for l,c in enumerate(p))
                err=norm*sum(abs(num(w))*num(m/(4*d))/(1-num(m/(4*d))) for d,w in weights.items())
                if abs(anchor)>err:return
        else:
            z=acb(num(a).union(num(b)));ran=acb(anchor)
            for d,w in weights.items():
                js=finite_j(num(d),num(d).log(),z,z.log()-I*PI)
                ran-=num(w)*dot(p,js)
            if sign(ran.real):return
        # Analytic local derivative bounds from the sign-definite angular moments:
        # enclose B' through a power series on intervals away from the cut.
        if b<threshold:
            derivative=arb(0);rem=arb(0);v=num(a).union(num(b))
            for d,w in weights.items():
                q=v/(4*num(d));qmax=num(b/(4*d));pw=arb(1)
                norm=sum(abs(c)/(2*l+1) for l,c in enumerate(p))
                for i in range(1,25):
                    from path_a_stage3_a3a_kernel import MOM
                    coeff=sum(p[l]*MOM[l][i-1] for l in range(3))*i
                    derivative+=num(w)*pw*coeff/(4*num(d));pw*=q
                rem+=abs(num(w))*norm*qmax**24/(4*num(d)*(1-qmax))
            if abs(derivative)>rem:
                if sign(value(a))*sign(value(b))<0:
                    bracket=extremum_bisect(value,a,b)
                    roots.append(dict(z=list(map(str,bracket)),residue_sign=sign(derivative)))
                return
        if b-a<threshold*F(1,10**28):
            raise ArithmeticError("Conformal active-gap endpoint not separated")
        m=(a+b)/2;cover(a,m,roots);cover(m,b,roots)
    roots=[];cover(F(0),threshold,roots)
    return dict(endpoint=str(threshold),B0=str(anchor),B_at_threshold=str(value(threshold)),poles=roots)
if __name__=="__main__":
    out=Ledger("conformal_gap")
    for c in cases():
        if c.get("xi")=="1/6" and (c["group"]=="bilayer" or c.get("m")=="0"):
            out.emit("active_trace_gap",case=c,**conformal(c))
