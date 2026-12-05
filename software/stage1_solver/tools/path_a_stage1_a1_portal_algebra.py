#!/usr/bin/env python3
"""Portal vertices, Ward contractions and low-momentum loop integrands.

No coupling threshold is imposed on the computed expressions. Infrared
limits and the explicitly supplied P2 determinant sign are kept visible.
"""
import argparse
import json
from pathlib import Path
import sympy as s


def enc(x):
    if isinstance(x,s.MatrixBase):return enc(x.tolist())
    if isinstance(x,s.Basic):return str(x)
    if isinstance(x,dict):return {str(k):enc(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [enc(v) for v in x]
    return x


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--output',type=Path,required=True)
    a=ap.parse_args();a.output.parent.mkdir(parents=True,exist_ok=True);out={}
    def emit(k,v):
        out[k]=enc(v);a.output.write_text(json.dumps(out,indent=2)+'\n')
        print(json.dumps({'key':k,'value':out[k]},sort_keys=True),flush=True)
    k=s.symbols('k0:4',real=True);p=s.symbols('p0:4',real=True)
    b,M=s.symbols('b M',nonnegative=True)
    def kinetic(v):
        rs=sum(x*x for x in v[1:]);return v[0]**2+rs+b*rs**2+M**2
    def vertex(v,p):
        rs=sum(x*x for x in v[1:]);rp=sum((v[i]+p[i])**2 for i in range(1,4))
        return s.Matrix([2*v[0]+p[0]]+[(2*v[i]+p[i])*(1+b*(rs+rp)) for i in range(1,4)])
    V=vertex(k,p);r2=sum(x*x for x in k[1:]);W=s.zeros(4)
    W[0,0]=2
    for i in range(1,4):
        for j in range(1,4):
            W[i,j]=2*int(i==j)*(1+2*b*r2)+b*((2*k[i]+p[i])*(2*k[j]+p[j])+(2*k[i]-p[i])*(2*k[j]-p[j]))
    km=[k[i]-p[i] for i in range(4)];kp=[k[i]+p[i] for i in range(4)]
    emit('P2_Ward_vertices',{'operator':kinetic(k),'single_vertex':V,'seagull':W,
         'single_contraction':s.expand(s.Matrix(p).dot(V)),
         'operator_difference':s.expand(kinetic(kp)-kinetic(k)),
         'single_difference':s.expand(s.Matrix(p).dot(V)-kinetic(kp)+kinetic(k)),
         'seagull_contraction':W*s.Matrix(p),
         'vertex_difference':V-vertex(km,p),
         'seagull_Ward_difference':(W*s.Matrix(p)-V+vertex(km,p)).applyfunc(s.expand),
         'integration_requirement':'Shift-invariant PV sum or the full gauge-covariant heat trace; no cutoff on individual photon diagrams.'})
    tau=s.symbols('tau',positive=True);P=kinetic(k)
    heat_mass=[]
    for i in range(4):
        hess=s.diff(s.exp(-tau*P),k[i],2)
        vertices=s.exp(-tau*P)*(tau**2*s.diff(P,k[i])**2-tau*s.diff(P,k[i],2))
        heat_mass.append({'axis':i,'heat_second_derivative':hess,'contact_plus_bubble':vertices,
                          'difference':s.simplify(hess-vertices)})
    emit('P2_zero_momentum_total_derivatives',heat_mass)
    r,E,X=s.symbols('r E X',positive=True)
    aa,bb,cc=s.symbols('aa bb cc')
    original=(X-r**2/3)/((X+r**2)**2*(X+E**2))
    ansatz=aa/(X+r**2)+bb/(X+r**2)**2+cc/(X+E**2)
    numerator=s.together(original-ansatz).as_numer_denom()[0]
    sol=s.solve(s.Poly(numerator,X).all_coeffs(),[aa,bb,cc],dict=True)[0]
    freq=s.factor((aa/(2*r)+bb/(4*r**3)+cc/(2*E)).subs(sol))
    emit('P1_frequency_integral',{'original_frequency_integrand':original,'partial_fraction_solution':sol,
         'integral_domega_over_2pi':freq,'radial_speed_integrand':s.factor(2*freq*r**2/(2*s.pi**2)),
         'energy_relation':'E=sqrt(r^2+b*r^4+M^2); units Lambda=1; coefficient multiplies g_bulk^2',
         'self_energy_convention':'Loop numerator (p-k)_mu / (p-k)^2; Zs-Z0 follows the supplied definition; independent continuation check still required'})
    q,D,k1,k2,k0,H=s.symbols('q D k1 k2 k0 H',real=True)
    spatial_den=D+2*H*k2*q+(H+4*b*k2**2)*q**2+4*b*k2*q**3+b*q**4
    spatial_v=2*k1*(H+2*b*k2*q+b*q**2)
    sb=s.expand(s.diff(spatial_v**2/(D*spatial_den),q,2).subs(q,0)/2)
    tb=s.expand(s.diff(4*k1**2*H**2/(D*(D+2*k0*q+q*q)),q,2).subs(q,0)/2)
    def angular(expr):
        result=0
        for (i,j),co in s.Poly(expr,k1,k2).terms():
            moments={(0,0):1,(2,0):r**2/3,(0,2):r**2/3,(2,2):r**4/15}
            result+=co*moments[(i,j)]
        return s.expand(result)
    sb=angular(sb);tb=angular(tb)
    fints={2:1/(4*E**3),3:3/(16*E**5),4:5/(32*E**7)}
    magnetic=s.factor(-sum(sb.coeff(D,-j)*fints[j] for j in [2,3,4]))
    electric=s.factor(-sum(tb.coeff(D,-j).coeff(k0,0)*fints[j] for j in [2,3,4])
                      -tb.coeff(D,-4).coeff(k0,2)/(32*E**5))
    diff=s.factor((magnetic-electric)*r*r/(4*s.pi**2))
    emit('P2_low_momentum',{'spatial_bubble_p2_after_angles':sb,'temporal_bubble_p2_after_angles':tb,
         'magnetic_coefficient_after_frequency':magnetic,'electric_coefficient_after_frequency':electric,
         'radial_speed_integrand_for_plus_Tr_log':diff,'H':'1+2*b*r^2',
         'speed_definition':'sqrt((1+delta_Z_B)/(1+delta_Z_E))-1 = (delta_Z_B-delta_Z_E)/2 + O(g^4)',
         'proper_time_sign_supplied':'User supplied +integral ds/s Tr exp(-sP), which reverses the +Tr log sign; retain it explicitly.'})
    x=s.symbols('x',positive=True)
    p1_cov=s.integrate((x-x**3)/2,(x,0,1))/(6*s.pi**2)
    p2_cov=s.integrate(x**s.Rational(3,2)/2,(x,0,1))/(24*s.pi**2)
    m,m1,m2=s.symbols('m m1 m2',positive=True)
    coeff=[1,-(m2*m2-m*m)/(m2*m2-m1*m1),(m1*m1-m*m)/(m2*m2-m1*m1)]
    emit('covariant_PV_control',{'P1_single_species_frequency_first_boundary_term':p1_cov,
         'P2_single_species_frequency_first_boundary_term':p2_cov,'weights':coeff,
         'weight_sum':s.factor(sum(coeff)),'mass_squared_moment':s.factor(sum(c*v*v for c,v in zip(coeff,[m,m1,m2]))),
         'P1_PV_covariant_speed':s.factor(sum(coeff)*p1_cov),'P2_PV_covariant_speed':s.factor(sum(coeff)*p2_cov),
         'massless_IR_definition':'Common Lorentz-covariant IR limit M->0+; subtract the alpha=0 integrand before radial integration to make the speed difference IR-integrable. This adds a symmetry-proven zero to the regulated speed difference, not a UV counterterm.'})
    u=s.symbols('u',positive=True)
    radial2=s.gamma(s.Rational(3,2))/(2*u**s.Rational(3,2))
    radial4=s.gamma(s.Rational(5,2))/(2*u**s.Rational(5,2))
    radial6=s.gamma(s.Rational(7,2))/(2*u**s.Rational(7,2))
    emit('proper_time_covariant_controls',{
        'P1_radial_operands':[radial2,-2*u*radial4/3],
        'P1_radial_sum':s.simplify(radial2-2*u*radial4/3),
        'P2_radial_operands':[-4*u**2*radial4/9,8*u**3*radial6/45],
        'P2_radial_sum':s.simplify(-4*u**2*radial4/9+8*u**3*radial6/45),
        'scope':'Identities hold at every proper time before the lower cutoff and mass factor are integrated.'})
    emit('P1_proper_time_fraction_integral',{'integral':s.integrate((1-x)*s.exp(-u*x),(x,0,1)),
         'small_u':s.series(s.integrate((1-x)*s.exp(-u*x),(x,0,1)),u,0,5)})


if __name__=='__main__':main()
