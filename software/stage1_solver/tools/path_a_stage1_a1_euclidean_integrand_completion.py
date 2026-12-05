"""Complete sign domains of the unresolved Euclidean proper-time integrands.

The exact f-integral is enclosed by a positive Taylor series on finite intervals
and by ODE comparison barriers at infinity. Roots of an integrand are not roots
of the integrated metric kernel and are explicitly kept separate.
"""
import argparse,json,math
from fractions import Fraction as F
from pathlib import Path
import sympy as s
import mpmath as mp
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi

def main():
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv;data=json.loads(a.source.read_text());out={};u,f=s.symbols('u f',positive=True);U=512;N=7
    def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    def enc(x):return [mp.nstr(lo(x),85),mp.nstr(hi(x),85)]
    def cv(x):return iq(F(str(x)))
    def poly(expr,x):
        coefficients=s.Poly(expr,u).all_coeffs();v=iv.mpf(0)
        for c in coefficients:v=v*x+cv(c)
        return v
    def rational(expr,x):
        top,bottom=s.fraction(s.cancel(expr));return poly(top,x)/poly(bottom,x)
    def fe(x):
        count=int(mp.ceil(hi(x)/4))+200;v=iv.mpf(1);term=iv.mpf(1)
        for j in range(1,count+1):term*=x/(4*j);v+=term/(2*j+1)
        tail=term*x/(4*(count+1)*(2*count+3))/(1-x/(4*(count+2)))
        return iv.exp(-x/4)*(v+iv.mpf([0,hi(tail)]))
    coeff=[s.Integer(2)]
    for j in range(2,N+1):coeff.append((4*j-6)*coeff[-1])
    lower=sum(c/u**(j+1) for j,c in enumerate(coeff));upper=lower+coeff[-1]/u**N
    op=lambda x:s.factor(4*u*s.diff(x,u)+(u+2)*x-2)
    FU=fe(iq(U));initial_lower=FU-cv(lower.subs(u,U));initial_upper=cv(upper.subs(u,U))-FU
    emit('barrier_operands',{'f_definition':'integral_0^1 exp(-u*(1-beta^2)/4) dbeta','U':U,'lower':str(lower),'upper':str(upper),'ODE_lower':str(op(lower)),'ODE_upper':str(op(upper)),'f_at_U':enc(FU),'initial_lower_margin':enc(initial_lower),'initial_upper_margin':enc(initial_upper),'finite_series':'exp(-u/4) sum_(j>=0) (u/4)^j/(j!*(2j+1)), with positive geometric tail.','small_series':'sum (-u)^j*j!/(2*j+1)!, alternating Taylor remainder.'})
    emit('barrier_assessment',{'initial_comparisons_strict':lo(initial_lower)>0 and lo(initial_upper)>0})
    if lo(initial_lower)<=0 or lo(initial_upper)<=0:raise ArithmeticError('Initial barrier inequality is unresolved.')
    def sign_rational(expr,start):
        top,bottom=s.fraction(s.cancel(expr));records=[]
        for name,v in [('numerator',top),('denominator',bottom)]:
            P=s.Poly(v,u);roots=0 if P.degree()==0 else int(P.count_roots(start,s.oo));records.append({'part':name,'polynomial':str(v),'roots_above_U':roots,'value_at_U':str(v.subs(u,start))})
        sign=int(s.sign(expr.subs(u,start))) if all(r['roots_above_U']==0 for r in records) else None
        return sign,records
    selections=[k[:-5] for k,v in data.items() if k.endswith('_sign') and not k.endswith('_derivative_sign') and v.get('uniform_sign_certificate') is False]
    allrecords=[]
    for key in selections:
        expr=s.sympify(data[key+'_operands']['g'],locals={'u':u,'f':f});aa=s.diff(expr,f);bb=expr.subs(f,0);da=s.factor(s.diff(aa,u)-aa*(u+2)/(4*u));db=s.factor(s.diff(bb,u)+aa/(2*u));signa,aspec=sign_rational(aa,U)
        lowerg=s.factor(aa*(lower if signa==1 else upper)+bb);upperg=s.factor(aa*(upper if signa==1 else lower)+bb)
        sl,lspec=sign_rational(lowerg,U);su,uspec=sign_rational(upperg,U);uvsign=(1 if sl==1 else -1 if su==-1 else None) if signa in [-1,1] else None
        ft=sum((-u)**j*s.factorial(j)/s.factorial(2*j+1) for j in range(21));small=s.Poly(s.expand(expr.subs(f,ft)),u);order=min(mon[0] for mon,c in small.terms() if c);reduced=s.cancel(small.as_expr()/u**order);smallx=iv.mpf([0,iq(F(1,16)).b]);smallbound=poly(reduced,smallx);error=abs(poly(aa,smallx))*smallx**(21-order)*cv(s.factorial(21)/s.factorial(43));smallbound+=iv.mpf([-hi(error),hi(error)]);smallsign=1 if lo(smallbound)>0 else -1 if hi(smallbound)<0 else None
        emit(key+'_analytic_operands',{'g':str(expr),'f_coefficient':str(aa),'f_coefficient_sign_audit':aspec,'large_u_lower':str(lowerg),'large_u_lower_audit':lspec,'large_u_upper':str(upperg),'large_u_upper_audit':uspec,'small_u_factored_order':order,'small_u_reduced_enclosure':enc(smallbound)})
        segments=[];rootboxes=[];stack=[(F(1,16),F(U),0)]
        while stack:
            left,right,depth=stack.pop();x=iv.mpf([iq(left).a,iq(right).b]);ff=fe(x);value=poly(aa,x)*ff+poly(bb,x)
            if lo(value)>0 or hi(value)<0:
                segments.append({'left':str(left),'right':str(right),'sign':1 if lo(value)>0 else -1,'range':enc(value)});continue
            if right-left<F(1,10**10):
                derivative=rational(da,x)*ff+rational(db,x);rootboxes.append({'left':str(left),'right':str(right),'g_range':enc(value),'gprime_range':enc(derivative)});continue
            mid=(left+right)/2;stack.extend([(mid,right,depth+1),(left,mid,depth+1)])
        # Adjacent uncertain cells around one simple root are grouped; the
        # endpoint and derivative evidence is emitted before root counts.
        grouped=[]
        for row in sorted(rootboxes,key=lambda r:F(r['left'])):
            if grouped and grouped[-1][1]==F(row['left']):grouped[-1][1]=F(row['right'])
            else:grouped.append([F(row['left']),F(row['right'])])
        roots=[]
        for left,right in grouped:
            x=iv.mpf([iq(left).a,iq(right).b]);derivative=rational(da,x)*fe(x)+rational(db,x);vl=poly(aa,iq(left))*fe(iq(left))+poly(bb,iq(left));vr=poly(aa,iq(right))*fe(iq(right))+poly(bb,iq(right));simple=(hi(vl)<0 and lo(vr)>0 and lo(derivative)>0) or (lo(vl)>0 and hi(vr)<0 and hi(derivative)<0)
            roots.append({'left':str(left),'right':str(right),'left_value':enc(vl),'right_value':enc(vr),'derivative_range':enc(derivative),'exactly_one_simple_integrand_zero':simple})
        emit(key+'_finite_operands',{'zero_excluding_segments':segments,'uncertain_cells':rootboxes,'grouped_root_checks':roots})
        signs=set(v['sign'] for v in segments)|{smallsign,uvsign};uniform=next(iter(signs)) if len(signs)==1 and None not in signs and not roots else None
        record={'uniform_integrand_sign':uniform,'small_u_sign':smallsign,'large_u_sign':uvsign,'all_finite_uncertain_components_simple_roots':all(r['exactly_one_simple_integrand_zero'] for r in roots),'integrand_root_components':len(roots),'integrated_kernel_zeros':'Not inferred from integrand roots. Nonnegative proper-time/KK weights preserve a uniform sign only.'};emit(key+'_assessment',record);allrecords.append(record)
    emit('coverage',{'previously_unresolved_integrands':len(allrecords),'uniform_signs_completed':sum(r['uniform_integrand_sign'] is not None for r in allrecords),'scope':'Pointwise Euclidean kernel integrands, not a substitute for regulator-specific stationary points or zero coordinates.'})

if __name__=='__main__':main()
