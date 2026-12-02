#!/usr/bin/env python3
"""Scalar-QED vacuum diagrams from the exact covariant-derivative parent."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import sympy as s


def add(*fields):
    out={}
    for field in fields:
        for p,v in field.items():out[p]=out.get(p,0)+v
    return out
def scale(field,a):return {p:a*v for p,v in field.items()}
def mul(a,b):
    out={}
    for p,v in a.items():
        for q,w in b.items():
            key=tuple(s.expand(x+y) for x,y in zip(p,q));out[key]=out.get(key,0)+v*w
    return out
def deriv(field,i):return {p:s.I*p[i]*v for p,v in field.items()}


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args();cfg=json.loads(args.input.read_text())
    q,nu,m,alpha,beta=s.symbols('q nu m alpha_Phi alpha_A',positive=True); w,k,z=s.symbols('w k z',real=True); charge=s.symbols('charge',real=True)
    af,bf,ag,bg=s.symbols('field field_bar photon_plus photon_minus',real=True)
    external=s.Matrix([w,0,0,k]); loop=s.Matrix([nu,q*s.sqrt(1-z*z),0,q*z]); zero=(0,0,0,0)
    def parent(phi,bar,A):
        D=lambda f,i,sgn:add(deriv(f,i),scale(mul(A[i],f),sgn*s.I*charge))
        d2=lambda f,sgn:add(*(D(D(f,i,sgn),i,sgn) for i in range(1,4)))
        result=add(*(mul(D(bar,i,-1),D(phi,i,1)) for i in range(4)),scale(mul(bar,phi),m*m),scale(mul(d2(bar,-1),d2(phi,1)),alpha))
        return s.expand(result.get(zero,0))
    def vertex(pin,pa,pol):
        phi={tuple(pin):af};bar={tuple(-pin-pa):bf};A=[{tuple(pa):ag*pol[i]} for i in range(4)]
        lag=parent(phi,bar,A)
        return s.factor(s.diff(lag,af,bf,ag,charge).subs({af:0,bf:0,ag:0,charge:0}))
    def seagull(pin,pa,pol):
        phi={tuple(pin):af};bar={tuple(-pin):bf};A=[{tuple(pa):ag*pol[i],tuple(-pa):bg*pol[i]} for i in range(4)]
        lag=parent(phi,bar,A)
        return s.factor(s.diff(lag,af,bf,ag,bg,charge,charge).subs({af:0,bf:0,ag:0,bg:0,charge:0})/2)
    tpol=s.Matrix([1,0,0,0]); pols=[s.Matrix([0,z,0,-s.sqrt(1-z*z)]),s.Matrix([0,0,1,0])]; transverse=s.Matrix([0,1,0,0])
    K=lambda p:p[0]**2+sum(p[i]**2 for i in range(1,4))+m*m+alpha*sum(p[i]**2 for i in range(1,4))**2
    EA2=q*q+beta*q**4
    V0=vertex(external,loop,tpol);T0=seagull(external,loop,tpol)
    scalar=(T0/2-V0**2/K(external+loop))/q**2
    scalar_vertices=[{'polarization':str(tpol),'cubic':str(V0),'quartic':str(T0)}]
    for pol in pols:
        v=vertex(external,loop,pol);t=seagull(external,loop,pol)
        scalar+=(t/2-v*v/K(external+loop))/(nu*nu+EA2)
        scalar_vertices.append({'polarization':str(pol),'cubic':str(v),'quartic':str(t)})
    VA=vertex(loop,external,transverse);TA=seagull(loop,external,transverse)
    photon=TA/K(loop)-VA**2/(K(loop)*K(loop+external))
    def low(expr,par):
        if par is None:return s.factor(s.integrate(s.cancel(expr.subs({w:0,k:0})),(z,-1,1)))
        other=k if par==w else w
        value=s.cancel(s.diff(s.cancel(expr.subs(other,0)),par,2).subs(par,0)/2)
        return s.factor(s.integrate(s.expand(value),(z,-1,1)))
    kernels={'Phi':{},'A':{}}
    for label,expr in [('Phi',scalar),('A',photon)]:
        for key,par in [('mass',None),('omega2',w),('k2',k)]:kernels[label][key]=low(expr,par)
    limits={field:{key:str(s.limit(value,nu,s.oo)) for key,value in entries.items()} for field,entries in kernels.items()}
    # Ward surface term derived by differentiating the actual zero-A scalar kernel.
    Q=s.symbols('Q',positive=True);v0=s.symbols('v0',real=True);E=s.sqrt(Q*Q+m*m+alpha*Q**4)
    zero_kernel=v0*v0+Q*Q+m*m+alpha*Q**4
    radial_current=s.diff(zero_kernel,Q)/(2*E)
    ward_surface=s.factor(s.Rational(2,3)*Q**2*radial_current) # normalized by alpha_QED/pi
    fun={field:{key:s.lambdify((q,nu,m,alpha,beta),value,'numpy',cse=True) for key,value in entries.items()} for field,entries in kernels.items()}
    raw={'base_commit':cfg['base_commit'],'scalar_vertices':scalar_vertices,'photon_vertex':str(VA),'photon_seagull':str(TA),
         'kernels':{field:{key:str(value) for key,value in entries.items()} for field,entries in kernels.items()},
         'large_frequency_limits':limits,'photon_zero_momentum_surface_normalized':str(ward_surface),
         'measure':'Already angle-integrated kernels; normalized by alpha_QED/pi, integrate q^2 dq dnu/(2 pi). c=Lambda=hbar=1.',
         'routing':'Photon loop uses charged-scalar q; charged-scalar loop uses photon q. Fixed coordinate |q| cutoff; no shifts of integration domain.',
         'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    args.output.write_text(json.dumps(raw,indent=2)+'\n');print(json.dumps(raw,sort_keys=True),flush=True)
    def integrate(case,cut,nq,nn):
        xq,wq=np.polynomial.legendre.leggauss(nq);xx,ww=np.polynomial.legendre.leggauss(nn);qq=cut*(xq+1)/2;wq=wq*cut/2
        frequency_scale=np.sqrt(qq*qq+case['m']**2+case['alpha_Phi']*qq**4)+np.sqrt(qq*qq+case['alpha_A']*qq**4)
        tt=np.tan(np.pi*xx/2);vv=frequency_scale[:,None]*tt[None,:]
        weights=(wq*qq**2)[:,None]*ww[None,:]*frequency_scale[:,None]*(np.pi/2)*(1+tt**2)[None,:]/(2*np.pi)
        values={field:{key:float(np.sum(weights*f(qq[:,None],vv,case['m'],case['alpha_Phi'],case['alpha_A']))) for key,f in entries.items()} for field,entries in fun.items()}
        values['delta_cPhi2']=values['Phi']['k2']-values['Phi']['omega2'];values['delta_cA2']=values['A']['k2']-values['A']['omega2'];values['difference']=values['delta_cPhi2']-values['delta_cA2']
        values['photon_mass_surface']=float(ward_surface.subs({Q:cut,m:case['m'],alpha:case['alpha_Phi']}))
        return values
    numerical=[]
    for case in cfg['cases']:
        for cut in cfg['cutoffs']:
            coarse=integrate(case,cut,*cfg['quadrature']);fine=integrate(case,cut,*cfg['refinement'])
            numerical.append({'parameters':case,'Lambda_cut_over_Lambda':cut,'coarse':coarse,'refined':fine,
              'shift_refinement_abs_change':{key:abs(fine[key]-coarse[key]) for key in ['delta_cPhi2','delta_cA2','difference']},
              'photon_mass_surface_residual':fine['A']['mass']-fine['photon_mass_surface']})
    # Direct pointwise parent on a periodic grid, separate from Fourier-convolution differentiation.
    pin=s.Matrix([1,1,0,1]);pout=s.Matrix([2,1,1,1]);qa=pout-pin;pv=s.Matrix([s.Rational(1,3),1,0,s.Rational(1,2)])
    ph={tuple(pin):s.Integer(1),tuple(pout):s.Rational(2,5)};pb={tuple(-pin):s.Integer(1),tuple(-pout):s.Rational(2,5)}
    Avec=[{tuple(qa):pv[i]/5,tuple(-qa):pv[i]/5} for i in range(4)];Ltest=parent(ph,pb,Avec).subs({m:s.Rational(1,5),alpha:1})
    symbolic=[float(s.diff(Ltest,charge,j).subs(charge,0)/s.factorial(j)) for j in [0,1,2]]
    grid=np.indices((8,8,8,8)).reshape(4,-1)*(2*np.pi/8);p=np.array(pin,dtype=float).ravel();pp=np.array(pout,dtype=float).ravel();aq=pp-p;polar=np.array(pv,dtype=float).ravel()
    f1=np.exp(1j*p@grid);f2=.4*np.exp(1j*pp@grid);field=f1+f2;grad=1j*(p[:,None]*f1+pp[:,None]*f2)
    lap=-np.dot(p[1:],p[1:])*f1-np.dot(pp[1:],pp[1:])*f2;potential=.4*polar[:,None]*np.cos(aq@grid);divA=-.4*np.dot(polar[1:],aq[1:])*np.sin(aq@grid)
    def action(g):
        D=grad+1j*g*potential*field;D2=lap+1j*g*(divA*field+2*np.sum(potential[1:]*grad[1:],axis=0))-g*g*np.sum(potential[1:]**2,axis=0)*field
        return float(np.mean(np.sum(np.abs(D)**2,axis=0)+.04*np.abs(field)**2+np.abs(D2)**2))
    controls=[]
    for step in [.001,.0005]:
        f0=action(0);fp=action(step);fm=action(-step);first=(fp-fm)/(2*step);second=(fp+fm-2*f0)/(2*step*step)
        controls.append({'step':step,'direct_parent':[f0,first,second],'symbolic_parent_coefficients':symbolic,'absolute_residuals':[abs(f0-symbolic[0]),abs(first-symbolic[1]),abs(second-symbolic[2])]})
    raw.update(numerical=numerical,direct_parent_vertex_checks=controls)
    args.output.write_text(json.dumps(raw,indent=2)+'\n');print(json.dumps(raw,sort_keys=True),flush=True)
    if not all(np.isfinite(row['refined'][key]) for row in numerical for key in ['delta_cPhi2','delta_cA2','difference']):raise RuntimeError('Nonfinite quadrature; raw data emitted')


if __name__=='__main__':main()
