#!/usr/bin/env python3
"""Photon PV-mass scan: parent vertices, exact frequency integral, radial quadrature.

Only polynomial helper operations are imported from the preserved source. Its main
is never invoked. No preserved scientific run is replayed.
"""
import argparse,hashlib,json,math
from pathlib import Path
import numpy as np
import sympy as s
from paper4_stage1b_sqed_v3 import add,scale,mul,deriv


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args();cfg=json.loads(args.input.read_text())
    q,nu,m,alpha=s.symbols('q nu m alpha_Phi',positive=True)
    w,k,z,az=s.symbols('omega_E k z phi_q',real=True);charge=s.symbols('charge',real=True)
    af,bf,ag,bg=s.symbols('phi phi_bar Aplus Aminus',real=True)
    external=s.Matrix([w,0,0,k]);loop=s.Matrix([nu,q*s.sqrt(1-z*z)*s.cos(az),q*s.sqrt(1-z*z)*s.sin(az),q*z])
    zero=(0,0,0,0);polar=s.Matrix([0,1,0,0])
    def parent(phi,bar,A):
        D=lambda field,i,sgn:add(deriv(field,i),scale(mul(A[i],field),sgn*s.I*charge))
        d2=lambda field,sgn:add(*(D(D(field,i,sgn),i,sgn) for i in range(1,4)))
        lag=add(*(mul(D(bar,i,-1),D(phi,i,1)) for i in range(4)),scale(mul(bar,phi),m*m),scale(mul(d2(bar,-1),d2(phi,1)),alpha))
        return s.expand(lag.get(zero,0))
    phi={tuple(loop):af};bar={tuple(-loop-external):bf};A=[{tuple(external):ag*polar[i]} for i in range(4)]
    cubic=s.factor(s.diff(parent(phi,bar,A),af,bf,ag,charge).subs({af:0,bf:0,ag:0,charge:0}))
    bar={tuple(-loop):bf};A=[{tuple(external):ag*polar[i],tuple(-external):bg*polar[i]} for i in range(4)]
    quartic=s.factor(s.diff(parent(phi,bar,A),af,bf,ag,bg,charge,charge).subs({af:0,bf:0,ag:0,bg:0,charge:0})/2)
    v2=s.factor(s.integrate(s.expand(cubic**2),(az,0,2*s.pi))/(2*s.pi))
    tad=s.factor(s.integrate(s.expand(quartic),(az,0,2*s.pi))/(2*s.pi))
    K0=nu**2+q**2+m**2+alpha*q**4
    Kp=(nu+w)**2+q*q+2*q*z*k+k*k+m*m+alpha*(q*q+2*q*z*k+k*k)**2
    polarization=tad/K0-v2/(K0*Kp)
    kernels={};radial={};denominator_residuals={}
    for label,variable,other in [('omega2',w,k),('k2',k,w)]:
        coeff=s.cancel(s.diff(polarization.subs(other,0),variable,2).subs(variable,0)/2)
        kernel=s.factor(s.integrate(s.expand(coeff),(z,-1,1)));kernels[label]=kernel
        numerator,denominator=s.fraction(s.cancel(kernel));dp=s.Poly(denominator,nu)
        n=dp.degree()//2;leading=dp.LC();denominator_residuals[label]=s.factor(denominator-leading*K0**n)
        integrated=0
        for (power,),coefficient in s.Poly(numerator/leading,nu).terms():
            if power%2:continue
            j=power//2
            integrated+=coefficient*(q*q+m*m+alpha*q**4)**s.Rational(2*j-2*n+1,2)*s.gamma(j+s.Rational(1,2))*s.gamma(n-j-s.Rational(1,2))/(2*s.pi*s.gamma(n))
        radial[label]=s.factor(q*q*integrated)
    radial['shift']=s.factor(radial['k2']-radial['omega2'])
    # Raw symbolic objects precede validity guards and numerical integrations.
    uv={label:str(s.limit(expr,q,s.oo)) for label,expr in radial.items()}
    c1,c2,M1,M2=s.symbols('c1 c2 M1 M2',real=True)
    weight_solution=s.solve([1+c1+c2,m*m+c1*M1*M1+c2*M2*M2],(c1,c2))
    out={'base_commit':cfg['base_commit'],'parent':'B1-sqed, unchanged, Euclidean continuation; hbar=c=Lambda=1',
      'cubic':str(cubic),'quartic':str(quartic),'azimuth_averaged_cubic_square':str(v2),'azimuth_averaged_quartic':str(tad),
      'frequency_kernels':{key:str(value) for key,value in kernels.items()},
      'radial_integrands_in_alpha_QED_over_pi_units':{key:str(value) for key,value in radial.items()},
      'frequency_denominator_residuals':{key:str(value) for key,value in denominator_residuals.items()},
      'single_loop_large_q_radial_limits_alpha_positive':uv,
      'PV_weight_solution':{str(key):str(value) for key,value in weight_solution.items()},
      'regulator_scope':'PV masses are charged-scalar regulator masses in the photon loop. alpha_A is a case label and does not enter this one-loop photon polarization.',
      'measure':'The polar-angle integral is included. Exact frequency integral is dnu/(2pi); radial expressions include q^2, so integrate the recorded radial functions over dq.',
      'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
      'helper_source_sha256':hashlib.sha256(Path(__file__).with_name('paper4_stage1b_sqed_v3.py').read_bytes()).hexdigest(),
      'rows':[]}
    args.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,sort_keys=True),flush=True)
    if any(value!=0 for value in denominator_residuals.values()):raise RuntimeError('Frequency denominator factorization unresolved; raw expressions emitted.')
    functions={label:s.lambdify((q,m,alpha),expr,'numpy',cse=True) for label,expr in radial.items()}
    for case in cfg['cases']:
        for pair in case['pairs']:
            ms=[s.Rational(str(case['mu']))]+list(map(s.Integer,pair))
            ws=[s.Integer(1)]+[s.factor(weight_solution[c].subs({m:ms[0],M1:ms[1],M2:ms[2]})) for c in [c1,c2]]
            masses=[np.longdouble(str(s.N(v,32))) for v in ms];weights=[np.longdouble(str(s.N(v,32))) for v in ws]
            cut_records=[]
            for multiplier in cfg['cutoff_multipliers']:
                cutoff=multiplier*pair[1];levels=[]
                for order in cfg['quadrature_orders']:
                    nodes,node_weights=np.polynomial.legendre.leggauss(order)
                    stretch=np.log1p(np.longdouble(cutoff)/np.longdouble(case['mu']))
                    t=(nodes.astype(np.longdouble)+1)/2
                    qq=np.longdouble(case['mu'])*np.expm1(stretch*t)
                    qw=node_weights.astype(np.longdouble)*stretch*(qq+np.longdouble(case['mu']))/2
                    values={}
                    for label,function in functions.items():
                        integrand=sum(weight*function(qq,mass,np.longdouble(case['alpha_Phi'])) for mass,weight in zip(masses,weights))
                        values[label]=float(np.sum(qw*integrand,dtype=np.longdouble))
                    values['shift_from_separate_coefficients']=values['k2']-values['omega2']
                    levels.append(values)
                cut_records.append({'Q':cutoff,'Q_over_M2':multiplier,'coarse':levels[0],'refined':levels[1],
                    'quadrature_change':{key:levels[1][key]-levels[0][key] for key in levels[1]}})
            row={'case':case['label'],'alpha_Phi':case['alpha_Phi'],'alpha_A':case['alpha_A'],'mu':case['mu'],
                'PV_masses':pair,'PV_weights_exact':list(map(str,ws)),'cutoffs':cut_records,
                'cutoff_shift_change':cut_records[-1]['refined']['shift']-cut_records[-2]['refined']['shift']}
            out['rows'].append(row);args.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'row':row},sort_keys=True),flush=True)
    ratios=[]
    for row in out['rows']:
        previous=next((r for r in out['rows'] if r['case']==row['case'] and 4*r['PV_masses'][0]==row['PV_masses'][0]),None)
        if previous is not None:
            a=previous['cutoffs'][-1]['refined']['shift'];b=row['cutoffs'][-1]['refined']['shift']
            ratios.append({'case':row['case'],'from':previous['PV_masses'],'to':row['PV_masses'],
                'shift_4M_over_shift_M':b/a if a else None,'local_log_exponent':math.log(b/a)/math.log(4) if a*b>0 else None,
                'qualification':'For the alpha=0 control both shifts are tiny finite-cutoff residuals; their ratio is not a physical mass-scaling exponent.' if row['alpha_Phi']==0 else ''})
    out['fourfold_mass_ratios']=ratios
    # High-mass scaling is obtained by rescaling q=sqrt(M)*x in the derived
    # radial density, rather than inserting an assumed sqrt(M) fit.
    x,t=s.symbols('x t',positive=True);density=0
    for coefficient,mass_scale in [(1,0),(-s.Rational(4,3),1),(s.Rational(1,3),2)]:
        # These are the exact large-M limits of the emitted PV weights for M2=2M1.
        shifted=radial['shift'].subs({q:x/t,m:mass_scale/t**2})
        density+=coefficient*s.limit(shifted,t,0,dir='+')
    out['large_PV_mass_rescaled_density']=str(s.factor(density))
    out['rescaling']='M1=M, M2=2M; q=sqrt(M)*x, dq=sqrt(M)*dx. Fixed physical mu drops out of the leading density. Nonzero convergent rescaled density supplies the sqrt(M) leading term.'
    out['precision']={'radial_orders':cfg['quadrature_orders'],'frequency':'exact rational/Beta integration','accumulation':'numpy.longdouble','longdouble_mantissa_bits':np.finfo(np.longdouble).nmant}
    args.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,sort_keys=True),flush=True)
    if not all(math.isfinite(r['cutoffs'][-1]['refined']['shift']) for r in out['rows']):raise RuntimeError('Nonfinite quadrature; raw rows emitted.')


if __name__=='__main__':main()
