#!/usr/bin/env python3
"""Analytic exterior bounds for rational-window/PV metric kernels.

Each fixed adjacent sheet gets its own threshold monodromy vector. Convergent
binomial/logarithm series at infinity supply a uniform no-zero exterior bound.
The interior contour census is a separate calculation, never inferred from a
finite momentum sample.
"""
import argparse,json,math
from pathlib import Path
import sympy as s
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--algebra',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();out={};mp.mp.dps=75;order=12
    forms=json.loads(a.algebra.read_text())['weights'];xi=s.Symbol('xi')
    def emit(k,v):
        out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    def conv(a,b):return [s.expand(sum(a[j]*b[n-j] for j in range(n+1))) for n in range(order)]
    def mpval(expr):
        val=s.N(expr,80);return mp.mpc(str(s.re(val)),str(s.im(val)))
    cache={}
    def pieces(m2,l):
        key=(m2,l)
        if key in cache:return cache[key]
        beta=[s.binomial(s.Rational(2*l+1,2),n)*(-4*m2)**n for n in range(order)]
        logarithm=[s.Integer(0)]+[-s.binomial(2*n,n)*m2**n/(2*n) for n in range(1,order)]
        product=conv(beta,logarithm)
        polynomial=[sum(s.binomial(j,n)*(-4*m2)**n/s.Rational(2*(l-j)+1) for j in range(n,l+1)) if n<=l else s.Integer(0) for n in range(order)]
        aa=[s.expand(((s.Integer(n==0)-beta[n])*s.log(m2) if m2 else 0)+2*product[n]-2*polynomial[n])/(2*l+1) for n in range(order)]
        bb=[x/(2*l+1) for x in beta];cache[key]=(aa,bb);return aa,bb
    def remainder(m2,l,R):
        if not m2:return mp.mpf(0),mp.mpf(0)
        lam=mp.mpf(str(s.N(m2,80)));r=4*lam/R;power=mp.mpf(l)+mp.mpf('.5')
        bc=[abs(mp.binomial(power,n)) for n in range(order+1)]
        lc=[mp.mpf(0)]+[mp.binomial(2*n,n)/(2*n*4**n) for n in range(1,order+1)]
        rb=bc[order]*r**order/(1-r);rl=lc[order]*r**order/(1-r)
        bsum=sum(bc[n]*r**n for n in range(order));lsum=sum(lc[n]*r**n for n in range(order))
        lost=sum(bc[i]*lc[j]*r**(i+j) for i in range(order) for j in range(order) if i+j>=order)
        product=lost+rb*(lsum+rl)+bsum*rl
        return ((abs(mp.log(lam))+mp.log(R)+mp.pi)*rb+2*product)/(2*l+1),rb/(2*l+1)
    emit('derivation',{'order':order,'beta':'sqrt(1-4*m^2/z), tending to 1 at infinity',
        'log_moment':'J_l=[(1-beta^(2*l+1))*log(m^2)+beta^(2*l+1)*Log(-z)+2*beta^(2*l+1)*Log((1+beta)/2)-2*sum_(j=0)^l beta^(2*j)/(2*(l-j)+1)]/(2*l+1)',
        'massless_limit':'J_l=[Log(-z)-2*sum_(j=0)^l 1/(2*j+1)]/(2*l+1)',
        'analytic_series':'beta^(2*l+1)=(1-x)^(l+1/2); Log((1+sqrt(1-x))/2)=-sum_n>=1 binomial(2n,n)*x^n/(2*n*4^n)',
        'remainder':'For r=4*m^2/R<1, each binomial/log coefficient tail is bounded by its first omitted absolute term times 1/(1-r); the product bound also retains every omitted cross term of the two finite polynomials.',
        'exterior_scope':'Bounds are uniform on the slit physical plane for |z|>=R, using |Log(-z)|<=log|z|+pi. Adjacent-sheet monodromies are bounded separately. Exterior exclusion does not count interior zeros.'})
    for reg in ['R2a','R2b2','R2b3']:
        for name,species in populations():
            parents=[];A=s.Integer(0)
            for spin,xitext,mtext,multiplicity in species:
                xival=s.Rational(xitext);mass2=s.Rational(mtext)**2
                if reg=='R2a':masses=[mass2,s.Integer(2),s.Integer(4),s.Integer(6)];co=[s.Integer(1),-(mass2-4)*(mass2-6)/8,(mass2-2)*(mass2-6)/4,-(mass2-2)*(mass2-4)/8]
                else:
                    n=int(reg[-1]);masses=[mass2+j for j in range(n+1)];co=[s.Integer((-1)**j*math.comb(n,j)) for j in range(n+1)]
                a1=s.sympify(forms[spin]['A1']).subs(xi,xival);I1=sum(c*m*s.log(m) for c,m in zip(co,masses) if m);A+=multiplicity*a1*I1
                for channel in ['FW','FR']:
                    poly=[s.sympify(v).subs(xi,xival) for v in forms[spin][channel]['alpha_weight_coefficients']]
                    beta=[poly[0]+poly[1]/4+poly[2]/16,-poly[1]/4-poly[2]/8,poly[2]/16]
                    for mass,c in zip(masses,co):parents.append({'channel':channel,'mass2':mass,'coef':[s.expand(multiplicity*c*v) for v in beta]})
            A=s.expand(A);thresholds=sorted(set(row['mass2'] for row in parents));maximum=max(thresholds)
            for channel,scale,eh in [('FW',1,A/2),('FR',6,-A)]:
                rows=[row for row in parents if row['channel']==channel];base_a=[s.Integer(0)]*order;base_b=[s.Integer(0)]*order
                for row in rows:
                    for l,w in enumerate(row['coef']):
                        ja,jb=pieces(row['mass2'],l)
                        for n in range(order):base_a[n]-=scale*w*ja[n];base_b[n]-=scale*w*jb[n]
                base_a[1]+=eh;base_a=list(map(s.expand,base_a));base_b=list(map(s.expand,base_b));seen={}
                for crossed in [None,*thresholds]:
                    coeff_a=base_a.copy();coeff_b=base_b.copy()
                    active=[]
                    if crossed is not None:
                        for row in rows:
                            if row['mass2']<=crossed:
                                active.append(row)
                                for l,w in enumerate(row['coef']):
                                    _,jb=pieces(row['mass2'],l)
                                    for n in range(order):coeff_a[n]+=2*s.pi*s.I*scale*w*jb[n]
                    coeff_a=list(map(s.expand,coeff_a));monodromy={}
                    for row in active:
                        m2=row['mass2'];entry=monodromy.setdefault(m2,[s.Integer(0)]*3)
                        for l,w in enumerate(row['coef']):entry[l]+=scale*w/(2*l+1)
                    signature=[]
                    for m2,entry in sorted(monodromy.items()):
                        values=[s.expand(sum(entry))] if m2==0 else list(map(s.expand,entry))
                        if any(v!=0 for v in values):signature.append((m2,tuple(values)))
                    fingerprint=tuple(signature)
                    sheet='physical' if crossed is None else 'across_through_m2_'+str(crossed)
                    key=reg+'_'+name+'_'+channel+'_'+sheet
                    if fingerprint in seen:
                        emit(key,{'identical_to':seen[fingerprint],'sheet_threshold_endpoint':None if crossed is None else str(4*crossed),'reason':'The added monodromy vanishes identically for these channels.'});continue
                    seen[fingerprint]=key
                    first=next(n for n,(v,w) in enumerate(zip(coeff_a,coeff_b)) if v!=0 or w!=0);power=2-first
                    ca=[mpval(v) for v in coeff_a];cb=[mpval(v) for v in coeff_b];attempts=[];cert=None
                    for exponent in range(2,25):
                        R=mp.mpf(4)**exponent
                        if R<=8*mpval(maximum).real:continue
                        lead=abs(ca[first]) if cb[first]==0 else abs(cb[first])*mp.log(R)-abs(ca[first])
                        lower_terms=sum((abs(ca[n])+abs(cb[n])*(mp.log(R)+mp.pi))/R**(n-first) for n in range(first+1,order))
                        rem=mp.mpf(0)
                        for row in rows:
                            for l,w in enumerate(row['coef']):
                                jr,br=remainder(row['mass2'],l,R);rem+=scale*abs(mpval(w))*jr
                        for row in active:
                            for l,w in enumerate(row['coef']):
                                _,br=remainder(row['mass2'],l,R);rem+=scale*2*mp.pi*abs(mpval(w))*br
                        rem*=R**(2-power);margin=lead-lower_terms-rem
                        trial={'R':mp.nstr(R,30),'leading_lower_after_dividing_R_power':mp.nstr(lead,60),'lower_order_upper':mp.nstr(lower_terms,60),'analytic_remainder_upper':mp.nstr(rem,60),'margin':mp.nstr(margin,60)}
                        attempts.append(trial)
                        if margin>0:cert=trial;break
                    emit(key,{'regulator':reg,'population':name,'channel':channel,'species':species,'sheet':sheet,'thresholds_z':[str(4*v) for v in thresholds],
                        'crossed_mass2_through':None if crossed is None else str(crossed),'A_over_hLambda2':str(A),'kernel_leading_power':power,
                        'series_coefficients':[{'power':2-n,'constant':str(coeff_a[n]),'log_minus_z':str(coeff_b[n])} for n in range(order)],
                        'bound_attempts':attempts,'exterior_certificate':cert,'interior_census':'not computed by this script'})
    emit('coverage',{'interior_argument_principle':'separate computation','regulators':['R2a','R2b2','R2b3'],'population_preparations':16})


if __name__=='__main__':main()
