#!/usr/bin/env python3
"""Pass 4 author-written algebra only; execute under the shared guard."""
import argparse
import hashlib
import json
from pathlib import Path
import sympy as s


def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--input',type=Path,required=True); ap.add_argument('--output',type=Path,required=True); a=ap.parse_args()
    cfg=json.loads(a.input.read_text()); rows=[]
    def ck(name,lhs,rhs=0):
        ll=s.simplify(lhs); rr=s.sympify(rhs); dd=s.factor(s.simplify(ll-rr))
        row=dict(name=name,computed=str(ll),comparison=str(rr),residual=str(dd))
        print(json.dumps(row),flush=True)
        row['identity_holds']=dd==0; rows.append(row)
    y,k,w,C,rho,ib,eta,aa,ell,rr=s.symbols('y k omega C rho I eta a ell r',positive=True)
    f,z=s.symbols('f z',real=True); u=s.Function('u')(y); mod=s.Function('M')(y)
    ck('critical_normal_equation',s.diff(mod*s.diff(u,y),y)+(rho*w*w-k*k*mod)*u,mod*s.diff(u,y,2)+s.diff(mod,y)*s.diff(u,y)+(rho*w*w-k*k*mod)*u)
    mix=C*(1-f-rr**2)/(1-rr**2)
    ck('critical_modulus_slope',s.diff(mix,f),-C/(1-rr**2))
    F=6*z**5-15*z**4+10*z**3
    ck('quintic_profile_derivative',s.diff(F,z),30*z**2*(1-z)**2)
    ck('quintic_bulk_endpoint',1-F.subs(z,1-y),10*y**3-15*y**4+6*y**5)
    ck('zero_causal_primitive',s.diff(s.log(aa*y-s.I*eta)/aa,y),1/(aa*y-s.I*eta))
    primitive=s.atan(aa*y/eta)/aa
    ck('zero_causal_imaginary_integrand',s.diff(primitive,y),eta/(aa**2*y**2+eta**2))
    ck('zero_causal_integrated_jump',s.limit(primitive,y,s.oo)-s.limit(primitive,y,-s.oo),s.pi/aa)
    ur,ui,jr,ji=s.symbols('ur ui jr ji',real=True); U=ur+s.I*ui; J=jr+s.I*ji
    flux=lambda uu:s.im(s.conjugate(uu)*J)*w/2
    ck('zero_jump_power_loss',flux(U+s.I*s.pi*J/aa)-flux(U),-s.pi*w*(jr**2+ji**2)/(2*aa))
    P,alpha,x,energy=s.symbols('P alpha x energy',positive=True); pp=P*s.exp(-2*alpha*x)
    ck('spatial_amplitude_attenuation',-s.diff(pp,x),2*alpha*pp)
    loss=s.pi*w*(jr**2+ji**2)/aa
    ck('two_face_power_to_alpha',loss/(2*P),s.pi*w*(jr**2+ji**2)/(2*aa*P))
    load,den,vzero=s.symbols('load den v0',positive=True)
    ck('lowfreq_critical_alpha',(loss/(2*P)).subs({jr:load*w**2,ji:0,P:vzero*den*w**2/2}),s.pi*load**2*w**3/(aa*den*vzero))
    ck('lowfreq_critical_energy_rate',(loss/energy).subs({jr:load*w**2,ji:0,energy:den*w**2/2}),2*s.pi*load**2*w**3/(aa*den))
    q,h,beta=s.symbols('q h beta',positive=True)
    us=s.cosh(q*y)/s.cosh(q*h)
    As=h/s.cosh(q*h)**2+s.tanh(q*h)/q
    Bs=q*s.tanh(q*h)-q*q*h/s.cosh(q*h)**2
    ck('sharp_slab_field_norm',s.integrate(us**2,(y,-h,h)),As)
    ck('sharp_slab_gradient_norm',s.integrate(s.diff(us,y)**2,(y,-h,h)),Bs)
    ck('sharp_bulk_field_norm',2*s.integrate(s.exp(-2*beta*y),(y,0,s.oo)),1/beta)
    ck('sharp_bulk_gradient_norm',2*s.integrate(beta**2*s.exp(-2*beta*y),(y,0,s.oo)),beta)
    response=C/(C-ib*w*w); mb=C*(1-response)
    ck('bulk_reference_energy_coefficient',ib*w*w*response**2+C*(1-response)**2,C*ib*w*w*(C+ib*w*w)/(C-ib*w*w)**2)
    ck('sharp_slab_norm_boundary_relation',Bs+q*q*As,2*q*s.tanh(q*h))
    ck('pole_reduced_equation',(s.diff((aa/y)*s.diff(u,y),y)+(rho*w*w-k*k*aa/y)*u)/(aa/y),s.diff(u,y,2)-s.diff(u,y)/y-k*k*u+rho*w*w*y*u/aa)
    pole=1+k*k*y*y*s.log(y)/2-rho*w*w*y**3/(3*aa)
    residual=s.diff(pole,y,2)-s.diff(pole,y)/y-k*k*pole+rho*w*w*y*pole/aa
    ck('pole_constant_balance',s.limit(residual,y,0),0)
    ck('pole_linear_balance',s.limit(residual/y,y,0),0)
    ck('pole_log_traction',s.limit(aa*s.diff(pole,y)/y/s.log(y),y,0),aa*k*k)
    ck('pole_tangential_weight',s.limit(k*k*pole**2,y,0),k*k)
    v,c,m,kap,dki=s.symbols('v c m kappa DeltaK',positive=True)
    weight=s.sqrt(1-v*v/c**2)
    ck('scalar_low_velocity_coefficient',s.diff(weight,v,2).subs(v,0)/2,-1/(2*c*c))
    ck('scalar_kinetic_kappa',s.limit((weight-1)/(m*v*v/2/(m*c*c)),v,0),-1)
    ck('internal_kinetic_anomaly',((kap-1)*dki/(m*c*c)).subs(kap,-1),-2*dki/(m*c*c))
    delta,f1,f2=s.symbols('delta f1 f2');ck('static_binding_composition_deficit',(1+delta*f1)-(1+delta*f2),delta*(f1-f2))
    R,charge1,charge2,ep,d=s.symbols('R q1 q2 ep d',positive=True)
    ck('interbody_binding_radius_derivative',s.diff(charge1*charge2/(4*s.pi*ep*d),R))
    EE=s.Function('E')(R);stress=-R*s.diff(EE,R); inert=EE+stress/3; scalar=EE-stress
    ck('inertia_scaling_combination',inert,EE-R*s.diff(EE,R)/3)
    ck('trace_scalar_scaling_combination',scalar,EE+R*s.diff(EE,R))
    ck('inertia_trace_off_equilibrium_difference',scalar-inert,4*R*s.diff(EE,R)/3)
    ck('stationary_inertia_closure',inert.subs(s.diff(EE,R),0),EE)
    ck('stationary_scalar_closure',scalar.subs(s.diff(EE,R),0),EE)
    omconf,p0,p1,p2,p3=s.symbols('Omega p0 p1 p2 p3',positive=True)
    ck('conformal_null_characteristic',(-p0*p0+p1*p1+p2*p2+p3*p3)/omconf**2,(-p0*p0+p1*p1+p2*p2+p3*p3)*omconf**-2)
    sigma1,sigma2,t1,t2=s.symbols('sigma1 sigma2 t1 t2',positive=True)
    env=lambda tt:s.exp(-(d-c*tt)**2/(2*(sigma1**2+sigma2**2)))
    ck('Gaussian_envelope_ratio',env(t2)/env(t1),s.exp(((d-c*t1)**2-(d-c*t2)**2)/(2*(sigma1**2+sigma2**2))))
    lam,xi,hbar,G=s.symbols('lambda xi hbar G',positive=True)
    ck('chiral_each_plus_shift',s.diff(v*k*s.sqrt(1+lam*k),lam).subs(lam,0)*lam,v*lam*k*k/2)
    ck('chiral_each_minus_shift',s.diff(v*k*s.sqrt(1-lam*k),lam).subs(lam,0)*lam,-v*lam*k*k/2)
    ck('chiral_full_splitting',s.diff(v*k*(s.sqrt(1+lam*k)-s.sqrt(1-lam*k)),lam).subs(lam,0)*lam,v*lam*k*k)
    mpl=s.sqrt(hbar*c/G);lpl=s.sqrt(hbar*G/c**3)
    ck('nonreduced_Planck_length',hbar/(mpl*c),lpl)
    ck('chiral_Toma_coefficient_map',2*xi*hbar/(mpl*c),2*xi*lpl)
    result={'engine':'SymPy','version':s.__version__,'authorship':cfg['authorship'],'config':cfg,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'rows':rows,'all_algebraic_identities_hold':all(r['identity_holds'] for r in rows)}
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'identities':len(rows),'unresolved':[r['name'] for r in rows if not r['identity_holds']]}),flush=True)

if __name__=='__main__':main()
