"""Global derivative-integrand zero counts from the exact first-order ODE and Rolle's theorem.

This evaluates u*gprime, a different object from the completed integrand run.
Its uniform signs determine monotonicity under positive proper-time windows.
"""
import argparse,json,math
from fractions import Fraction as F
from pathlib import Path
import sympy as s
import mpmath as mp
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi

def main():
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv;u,f=s.symbols('u f',positive=True);data=json.loads(a.source.read_text());out={};cache={}
    def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    def enc(x):return [mp.nstr(lo(x),85),mp.nstr(hi(x),85)]
    def poly(expr,x):
        value=iv.mpf(0)
        for c in s.Poly(expr,u).all_coeffs():value=value*x+iq(F(str(c)))
        return value
    def rational(expr,x):
        top,bottom=s.fraction(s.cancel(expr));return poly(top,x)/poly(bottom,x)
    def fbound(x):
        count=int(mp.ceil(hi(x)/4))+250;term=iv.mpf(1);value=iv.mpf(1)
        for j in range(1,count+1):term*=x/(4*j);value+=term/(2*j+1)
        tail=term*x/(4*(count+1)*(2*count+3))/(1-x/(4*(count+2)));return iv.exp(-x/4)*(value+iv.mpf([0,hi(tail)]))
    def roots(expr):
        result=[]
        for (left,right),multi in s.Poly(expr,u).intervals(eps=s.Rational(1,10**70)):
            if right<=0:continue
            if left<=0:raise ArithmeticError('Positive root isolation still touches zero.')
            result.append((F(str(left)),F(str(right)),multi))
        return result
    emit('scope',{'source':str(a.source),'identity':'For g=a*f+b and R=-b/a, h=sqrt(u)*exp(u/4)*(f-R) has hprime=-sqrt(u)*exp(u/4)*L_R/(4u).','critical_points':'Positive real algebraic roots of the numerator of L_R; rational poles are separated. On every remaining open interval h is strictly monotone.','f_bounds':'Positive Feynman-parameter Taylor series with an explicit geometric tail, evaluated only on exact isolating intervals.','asymptotic_input':'Ten endpoint-Laplace terms with c1=2 and cn=(4n-6)c_(n-1); the leading nonzero sign is retained after cancellations.','distinction':'The object is u*gprime(u), with the same positive-axis zeros/sign as gprime. Uniform signs transfer to the derivative of the regulated kernel. Nonuniform derivative-integrand signs do not give integrated stationary-point counts.'})
    selected=[k[:-len('_derivative_sign')] for k,v in data.items() if k.endswith('_derivative_sign') and v.get('uniform_sign_certificate') is False]
    for base in selected:
        key=base+'_derivative';g=s.factor(u*s.sympify(data[base+'_operands']['gprime_reduced'],locals={'u':u,'f':f}));signature=str(g)
        if signature in cache:emit(key+'_alias',{'identical_to':cache[signature]});continue
        cache[signature]=key;aa=s.factor(s.diff(g,f));bb=s.factor(g.subs(f,0));common=s.gcd(aa,bb);common_roots=roots(common);R=s.cancel(-bb/aa);LR=s.factor(4*u*s.diff(R,u)+(u+2)*R-2);num,den=s.fraction(LR);critical=roots(num);poles=roots(s.denom(R));records=[]
        small=s.expand(g.subs(f,1-u/6+u*u/60-u**3/840));initial_g=int(s.sign(s.limit(small/u,u,0,dir='+')));initial_a=int(s.sign(aa.subs(u,0)));initial_h=initial_g*initial_a
        asympt=s.cancel(g.subs(f,sum(2*s.prod(4*j-6 for j in range(2,n+1))/u**n for n in range(1,11))));g_inf=s.Poly(s.together(asympt).as_numer_denom()[0],u).LC()/s.Poly(s.together(asympt).as_numer_denom()[1],u).LC();a_inf=s.Poly(aa,u).LC();final_h=int(s.sign(g_inf/a_inf));final_g=int(s.sign(g_inf))
        emit(key+'_algebraic_operands',{'g':str(g),'a':str(aa),'b':str(bb),'R':str(R),'L_R':str(LR),'common_factor':str(common),'common_positive_roots':[[str(l),str(r),m] for l,r,m in common_roots],'critical_brackets':[[str(l),str(r),m] for l,r,m in critical],'pole_brackets':[[str(l),str(r),m] for l,r,m in poles],'initial_g_sign':initial_g,'initial_h_sign':initial_h,'final_g_sign':final_g,'final_h_sign':final_h})
        if common_roots:emit(key+'_unresolved',{'reason':'A common positive polynomial zero needs a separate multiplicity audit.'});continue
        events=sorted([(l,r,'critical',m) for l,r,m in critical]+[(l,r,'pole',m) for l,r,m in poles]);endpoint_sign=initial_h;count=0;complete=True
        for left,right,kind,mult in events:
            x=iv.mpf([iq(left).a,iq(right).b])
            if kind=='critical':
                delta=fbound(x)-rational(R,x);sign=1 if lo(delta)>0 else -1 if hi(delta)<0 else None;event={'kind':kind,'bracket':[str(left),str(right)],'delta_interval':enc(delta),'sign':sign,'multiplicity':mult};records.append(event);emit(key+'_event_'+str(len(records)),event)
                if sign is None:complete=False;break
                count+=int(sign!=endpoint_sign);endpoint_sign=sign
            else:
                # At a rational pole, f remains finite; -R fixes each one-sided
                # divergent sign. Isolating interval endpoints determine those
                # signs because no numerator zero or other pole is within it.
                rnum,rden=s.fraction(R);near_num=rational(rnum,x);den_der=rational(s.diff(rden,u,mult),x)/math.factorial(mult);coef=-near_num/den_der;sign=1 if lo(coef)>0 else -1 if hi(coef)<0 else None;before=None if sign is None else sign*(-1)**mult;after=sign;event={'kind':kind,'bracket':[str(left),str(right)],'principal_coefficient_interval':enc(coef),'left_h_sign':before,'right_h_sign':after,'multiplicity':mult};records.append(event);emit(key+'_event_'+str(len(records)),event)
                if sign is None:complete=False;break
                count+=int(before!=endpoint_sign);endpoint_sign=after
        if complete:count+=int(final_h!=endpoint_sign)
        emit(key+'_assessment',{'global_integrand_zero_count':count if complete else None,'uniform_integrand_sign':initial_g if complete and count==0 else None,'critical_point_signs_all_enclosed':complete,'integrated_stationary_point_count':'Not inferred from a nonuniform derivative-integrand sign.'})
    emit('coverage',{'distinct_integrands':len(cache),'population_aliases':len(selected)-len(cache),'scope':'Derivative-integrand Rolle count, with outward critical-value signs. Earlier g(u) calculations are not replayed.'})

if __name__=='__main__':main()
