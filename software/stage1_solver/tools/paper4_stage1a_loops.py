#!/usr/bin/env python3
"""Zero-temperature one-loop kernels from derivatives of the exact A2 parent.

Euclidean frequency is used solely for the vacuum Feynman integral. It is not
operational clock time. The full three-component W propagator is retained.
"""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import sympy as s


def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--input',type=Path,required=True); ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args(); cfg=json.loads(args.input.read_text())
    q,nu,cp,cg,mass,O=s.symbols('q nu c_psi c_gamma omega_psi Omega_a',positive=True)
    h,k,z=s.symbols('external_nu external_k cos_angle',real=True)
    p1,p2=s.symbols('p1 p2',real=True); e=s.symbols('expansion_parameter',real=True)
    apu,amu=s.symbols('u_plus u_minus',real=True); a,b=s.symbols('field_a field_b',real=True)
    ez=s.Matrix([0,0,1]); n=s.Matrix([s.sqrt(1-z**2),0,z]); epols=[s.Matrix([z,0,-s.sqrt(1-z**2)]),s.Matrix([0,1,0])]
    upols=[s.Matrix([1,0,0]),s.Matrix([0,1,0]),ez]
    def geometry(pol, paired):
        odd=apu-amu if paired else 1; even=apu+amu if paired else 1
        G=s.I*q*pol*ez.T*odd; Ut=s.I*nu*pol*odd
        Gz=-q*q*pol*ez.T*even; Utz=-nu*q*pol*even
        F=s.eye(3)-e*G; J=F.det(); Fi=F.inv(); C=Fi*Fi.T
        EA=(s.eye(3)-F.T*F)/2
        magnetic=F.T*F/J+p1*s.trace(EA)*s.eye(3)+p2*EA
        v=Fi*e*Ut
        vg=(Fi*e*Utz+Fi*e*Gz*Fi*e*Ut)*ez.T
        return J,C,magnetic,v,vg
    def parent_bilinear(kind,geo,ex,inside,freq2,vec2):
        J,C,B,v,vg=geo
        if kind=='psi':
            field=a+b; ft=s.I*(h*a+freq2*b); grad=s.I*(k*n*a+vec2*b)
            lag=J*((ft+v.dot(grad))**2+cp**2*(grad.T*C*grad)[0]+mass**2*field**2)/2
        else:
            field=ex*a+inside*b; ft=s.I*(h*ex*a+freq2*inside*b)
            grad=s.I*(ex*(k*n).T*a+inside*vec2.T*b)
            curl=s.I*((k*n).cross(ex)*a+vec2.cross(inside)*b)
            lie=ft+grad*v+vg.T*field
            lag=J*(lie.T*C*lie)[0]/2+cg**2*(curl.T*B*curl)[0]/2
        return s.diff(lag,a,b).subs({a:0,b:0})
    def cubic(kind,geo,ex,inside):
        return s.factor(s.diff(parent_bilinear(kind,geo,ex,inside,-h-nu,-k*n-q*ez),e).subs(e,0))
    def quartic(kind,geo,ex):
        value=s.diff(parent_bilinear(kind,geo,ex,ex,-h,-k*n),e,2).subs(e,0)/2
        return s.factor(s.diff(value,apu,amu).subs({apu:0,amu:0}))
    def low_coefficient(expr,parameter):
        other=k if parameter==h else h
        reduced=s.cancel(expr.subs(other,0))
        coefficient=s.cancel(s.diff(reduced,parameter,2).subs(parameter,0)/2)
        # Exact angular integral after differentiation, retaining full frequency dependence.
        return s.factor(s.integrate(s.expand(coefficient),(z,-1,1)))
    kernels=[]; vertex_records=[]
    for pi,pol in enumerate(upols):
        geo=geometry(pol,False); geopair=geometry(pol,True)
        vp=cubic('psi',geo,None,None); tp=quartic('psi',geopair,None)
        ep=vp**2/((nu+h)**2+cp**2*(q*ez+k*n).dot(q*ez+k*n)+mass**2)
        record={'polarization':pi,'branch':'L' if pi==2 else 'T','scalar_cubic':str(vp),'scalar_quartic':str(tp)}
        kernel={'polarization':pi,'branch':record['branch'],'psi':{}}
        for par,label in [(h,'omega2'),(k,'k2')]:
            kernel['psi'][label]=low_coefficient(tp/2+ep,par)/(nu**2+O**2)
        ew=0; tw=0; record['W']=[]
        for ex in epols:
            vv=s.Matrix([cubic('W',geo,ex,s.eye(3)[:,j]) for j in range(3)])
            tt=quartic('W',geopair,ex)
            lv=-k*n-q*ez; freq=nu+h; denom=freq**2+cg**2*lv.dot(lv)
            # Longitudinal 1/freq^2 is kept until algebra cancels it (if it cancels).
            exchange=(vv.dot(vv)+cg**2*vv.dot(lv)**2/freq**2)/denom
            ew+=exchange/2; tw+=tt/2
            record['W'].append({'external_polarization':str(ex),'cubic_vector':str(vv),'quartic':str(tt),
                                'internal_longitudinal_numerator':str(s.factor(vv.dot(lv)))})
        kernel['W']={}
        for par,label in [(h,'omega2'),(k,'k2')]:
            kernel['W'][label]=low_coefficient(tw/2+ew,par)/(nu**2+O**2)
        # Frequency convergence is computed for the SUM of tadpole and exchange.
        kernel['large_nu_limits']={kind:{key:str(s.limit(val,nu,s.oo)) for key,val in kernel[kind].items()} for kind in ['psi','W']}
        vertex_records.append(record); kernels.append(kernel)
        partial={'completed_polarizations':pi+1,'vertices':vertex_records,
                 'kernels':[{**r, 'psi':{k:str(v) for k,v in r['psi'].items()},'W':{k:str(v) for k,v in r['W'].items()}} for r in kernels]}
        args.output.write_text(json.dumps(partial,indent=2)+'\n')
        print(json.dumps({'polarization':pi,'raw_kernels':partial['kernels'][-1]},sort_keys=True),flush=True)
    raw_kernels=[{**r,'psi':{k:str(v) for k,v in r['psi'].items()},'W':{k:str(v) for k,v in r['W'].items()}} for r in kernels]
    nondecaying=[{'polarization':r['polarization'],'field':kind,'coefficient':key,'limit':value}
                for r in kernels for kind in ['psi','W']
                for key,value in r['large_nu_limits'][kind].items() if value!='0']
    if nondecaying:
        output={'base_commit':cfg['base_commit'],'vertices':vertex_records,'kernels':raw_kernels,
                'nondecaying_frequency_integrands':nondecaying,'numerical':[],
                'frequency_integral_status':'Not assigned a finite value; inspect the emitted total kernels before any further calculation.',
                'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
        args.output.write_text(json.dumps(output,indent=2)+'\n'); print(json.dumps(output,sort_keys=True),flush=True)
        return
    funcs=[{kind:{key:s.lambdify((q,nu,O,cp,cg,mass,p1,p2),value,'numpy',cse=True) for key,value in r[kind].items()} for kind in ['psi','W']} for r in kernels]
    def integrate(case,nq,nn):
        xq,wq=np.polynomial.legendre.leggauss(nq); xx,ww=np.polynomial.legendre.leggauss(nn)
        qq=(xq+1)/2; wq=wq/2
        scale=qq+case['omega_psi']; tt=np.tan(np.pi*xx/2)
        vv=scale[:,None]*tt[None,:]; weight=(wq*qq**2)[:,None]*ww[None,:]*scale[:,None]*(np.pi/2)*(1+tt**2)[None,:]/(8*np.pi**3)
        totals={kind:{key:0.0 for key in ['omega2','k2']} for kind in ['psi','W']}
        for idx,fun in enumerate(funcs):
            speed=case['c_L'] if idx==2 else 1.0
            oa=qq*np.sqrt(speed**2+case['ell_Lambda']**2*qq**2)
            for kind in totals:
                for key in totals[kind]:
                    values=fun[kind][key](qq[:,None],vv,oa[:,None],case['c_psi'],case['c_gamma'],case['omega_psi'],case['p1'],case['p2'])
                    totals[kind][key]+=float(np.sum(weight*values))
        totals['delta_cpsi2_over_cpsi2']=totals['psi']['k2']/case['c_psi']**2-totals['psi']['omega2']
        totals['delta_cgamma2_over_cgamma2']=totals['W']['k2']/case['c_gamma']**2-totals['W']['omega2']
        totals['difference']=totals['delta_cpsi2_over_cpsi2']-totals['delta_cgamma2_over_cgamma2']
        return totals
    numerical=[]
    for case in cfg['cases']:
        coarse=integrate(case,*cfg['quadrature']); fine=integrate(case,*cfg['refinement'])
        numerical.append({'parameters':case,'coarse':coarse,'refined':fine,
           'refinement_abs_change':{key:abs(fine[key]-coarse[key]) for key in ['delta_cpsi2_over_cpsi2','delta_cgamma2_over_cgamma2','difference']}})
    output={'base_commit':cfg['base_commit'],'vertices':vertex_records,'kernels':raw_kernels,'numerical':numerical,
      'normalization':'Angular integral included; integrate hbar/rho_el * q^2 dq dnu/(8 pi^3). Numerics c_T=Lambda=rho_el=hbar=1; multiply fractional shifts by hbar Lambda^4/(rho_el c_T).',
      'field_normalizations':'rho_psi and mu_EM cancel in normalized two-point functions and are set to one in parent evaluation; 1/eps_EM=c_gamma^2.',
      'Euclidean_convention':'t=-i t_E, L_E=-L_M after continuation of every time derivative, including u_t and Lie transport. No operational time is used.',
      'diagrams':'Sigma = 1/2 quartic * phonon propagator minus cubic vertex product * phonon * internal matter propagator. Odd-derivative cubic vertices are imaginary; V(-p,-q)=-V(p,q).',
      'W_internal_propagator':'delta_ij/(nu^2+c_gamma^2 q^2)+c_gamma^2 q_i q_j/[nu^2(nu^2+c_gamma^2 q^2)]',
      'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'sympy':s.__version__,'numpy':np.__version__}
    args.output.write_text(json.dumps(output,indent=2)+'\n'); print(json.dumps(output,sort_keys=True),flush=True)
    if not all(np.isfinite(r['refined'][key]) for r in numerical for key in ['delta_cpsi2_over_cpsi2','delta_cgamma2_over_cgamma2','difference']):
        raise RuntimeError('Non-finite numerical quadrature; raw data saved')


if __name__=='__main__': main()
