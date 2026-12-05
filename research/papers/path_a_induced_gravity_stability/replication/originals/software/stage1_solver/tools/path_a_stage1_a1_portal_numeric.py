#!/usr/bin/env python3
"""High-precision portal speed coefficients for one fixed portal and bulk mass.

The alpha=0 integrand is subtracted only as a symmetry-proven zero of the
specified regulator, making the common massless IR limit integrable. This
is not a fitted or independently chosen kinetic counterterm. Raw coefficients
and quadrature estimates precede any output-validity checks.
"""
import argparse
import json
from pathlib import Path

import mpmath as mp


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,required=True)
    ap.add_argument('--algebra',type=Path,required=True)
    ap.add_argument('--portal',choices=['P1','P2'],required=True)
    ap.add_argument('--mass',required=True)
    ap.add_argument('--output',type=Path,required=True)
    a=ap.parse_args();cfg=json.loads(a.input.read_text())['portals'];algebra=json.loads(a.algebra.read_text())
    a.output.parent.mkdir(parents=True,exist_ok=True);out={}
    def emit(k,v):
        out[k]=v;a.output.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
        print(json.dumps({'key':k,'value':v},sort_keys=True,allow_nan=False),flush=True)
    emit('scope',{'portal':a.portal,'M_bulk_over_Lambda':a.mass,'alpha_bulk':1,
        'coefficient_definition':'Delta c/c = coefficient*g_bulk^2 + O(g_bulk^4)',
        'P1_sign_convention':'Supplied Zs-Z0 convention with the Euclidean loop numerator recorded by portal_algebra',
        'P2_PV_sign':'+Tr log of the complex scalar operator',
        'P2_proper_time_sign':'Literal user-supplied +integral ds/s Tr exp(-sP), opposite +Tr log',
        'IR_prescription':algebra['covariant_PV_control']['massless_IR_definition'],
        'alpha0_PV_control_operands':algebra['covariant_PV_control'],
        'alpha0_PT_control_operands':algebra['proper_time_covariant_controls'],
        'bound_scope':'Leading one-loop bound only; finite-precision estimates are not exact decimal certificates.'})
    completed=[]
    for dps in [40,60]:
        mp.mp.dps=dps
        mass=mp.mpf(a.mass);mass2=mass**2
        pi=mp.pi
        def power_remainder(x,nu):
            if x<mp.mpf('0.125'):
                term=nu*(nu+1)*x*x/2;total=term;j=2
                if term==0:return term
                while True:
                    term*=-(nu+j)*x/(j+1);total+=term;j+=1
                    if abs(term)<mp.eps*abs(total):return total
            return mp.expm1(-nu*mp.log1p(x))+nu*x
        def p1_piece(r,b,m2):
            E=mp.sqrt(r*r+b*r**4+m2)
            return r*(b*r**4+m2)/(E*(E+r)**3)/(6*pi*pi)
        def p1_time_integral(A,B,delta):
            ex=mp.exp(-delta*A)
            if B==0:return -delta**mp.mpf('1.5')*ex/3
            def T(nu,C):return mp.gammainc(nu,delta*C,mp.inf)/C**nu
            if B/A<mp.mpf('0.1'):
                total=-delta**mp.mpf('1.5')*ex/3
                power=mp.mpf(1);factorial=mp.mpf(1);n=0
                while True:
                    n+=1;power*=-B;factorial*=n
                    nu=n+mp.mpf('1.5')
                    bracket=-(2*mp.mpf(n)/3)*T(nu,A)-mp.mpf(2)/3*delta**nu*ex
                    term=power*bracket/(factorial*(n+1)*(n+2));total+=term
                    if abs(term)<mp.eps*abs(total):return total
            C=A+B
            return ((T(mp.mpf('.5'),A)-2*A/3*T(mp.mpf('1.5'),A))/B
                    -(T(mp.mpf('-.5'),A)-T(mp.mpf('-.5'),C)
                      -2*A/3*(T(mp.mpf('.5'),A)-T(mp.mpf('.5'),C)))/B**2)
        def p2_pt_piece(r,b,delta):
            E2=r*r+b*r**4+mass2;H=1+2*b*r*r
            def T(nu):return mp.gammainc(nu,delta*E2,mp.inf)/E2**nu
            S=(8*b*H*r*r/3+16*b*b*r**4/15)*T(mp.mpf('1.5'))
            S-=(2*H**3*r*r/3+8*b*H**2*r**4/5)*T(mp.mpf('2.5'))
            S+=8*H**4*r**4/45*T(mp.mpf('3.5'))
            temporal=-2*r*r*H**2/9*T(mp.mpf('2.5'))
            return r*r*(S-temporal)/(8*pi**mp.mpf('2.5'))
        for m1num,m2num in cfg['PV']['mass_pairs_over_Lambda']:
            m1,m2=mp.mpf(m1num),mp.mpf(m2num)
            masses2=[mass2,m1*m1,m2*m2]
            coeff=[mp.mpf(1),-(m2*m2-mass2)/(m2*m2-m1*m1),(m1*m1-mass2)/(m2*m2-m1*m1)]
            def pv_power(base,nu):
                if base>16*m2*m2:
                    return sum(c*power_remainder(v/base,nu) for c,v in zip(coeff,masses2))/base**nu
                return sum(c/(base+v)**nu for c,v in zip(coeff,masses2))
            def p2_pv_piece(r,b):
                base=r*r+b*r**4;H=1+2*b*r*r
                p3=pv_power(base,mp.mpf('1.5'));p5=pv_power(base,mp.mpf('2.5'));p7=pv_power(base,mp.mpf('3.5'))
                return -r**4*((40*H*b+16*b*b*r*r)*p3
                    +(-15*H**3-36*H**2*b*r*r+5*H**2)*p5+10*H**4*r*r*p7)/(240*pi*pi)
            def integrand(r):
                if r==0 or mp.isinf(r):return mp.mpf(0)
                if a.portal=='P1':
                    return sum(c*(p1_piece(r,1,v)-p1_piece(r,0,v)) for c,v in zip(coeff,masses2))
                return p2_pv_piece(r,1)-p2_pv_piece(r,0)
            value,error=mp.quad(integrand,[0,1,4,16,64,256,1024,mp.inf],error=True)
            row={'regulator':'PV','mass_pair_over_Lambda':[m1num,m2num],'working_dps':dps,
                 'weights':[mp.nstr(c,dps) for c in coeff],
                 'speed_coefficient':mp.nstr(value,dps),'quadrature_error_estimate':mp.nstr(error,12),
                 'g_bound_one_loop':None if value==0 else mp.nstr(mp.sqrt(mp.mpf('1e-15')/abs(value)),dps)}
            emit('PV_'+str(m1num)+'_'+str(m2num)+'_dps'+str(dps),row);completed.append(row)
            if not mp.isfinite(value):raise RuntimeError('Nonfinite raw PV output')
        for cutoff in cfg['proper_time']['Lambda_pt_over_Lambda']:
            delta=1/mp.mpf(cutoff)**2
            def integrand(r):
                if r==0 or mp.isinf(r):return mp.mpf(0)
                if a.portal=='P1':
                    A=r*r
                    return r*r*(p1_time_integral(A,r**4+mass2,delta)-p1_time_integral(A,mass2,delta))/(4*pi**mp.mpf('2.5'))
                return p2_pt_piece(r,1,delta)-p2_pt_piece(r,0,delta)
            value,error=mp.quad(integrand,[0,1,4,16,mp.inf],error=True)
            row={'regulator':'proper_time','Lambda_pt_over_Lambda':cutoff,'working_dps':dps,
                 'speed_coefficient':mp.nstr(value,dps),'quadrature_error_estimate':mp.nstr(error,12),
                 'g_bound_one_loop':None if value==0 else mp.nstr(mp.sqrt(mp.mpf('1e-15')/abs(value)),dps)}
            emit('PT_'+str(cutoff)+'_dps'+str(dps),row);completed.append(row)
            if not mp.isfinite(value):raise RuntimeError('Nonfinite raw proper-time output')
    comparisons=[]
    for first,second in zip(completed[:8],completed[8:]):
        comparisons.append({'regulator':first['regulator'],'first':first,'second':second,
             'coefficient_difference':mp.nstr(mp.mpf(second['speed_coefficient'])-mp.mpf(first['speed_coefficient']),20)})
    emit('precision_comparisons',comparisons)
    emit('coverage',{'independent_Wolfram_numeric_check':'outstanding',
        'P2_full_momentum_Pi':'Ward vertices derived; full finite-momentum polarization not sampled by this script',
        'all_stage_A1_complete':False})


if __name__=='__main__':main()
