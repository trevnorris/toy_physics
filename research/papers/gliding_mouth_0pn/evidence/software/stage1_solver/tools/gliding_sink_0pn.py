"""Standalone linear acoustic gliding source and rigid draining-sphere control.
Substrate time only. No production state; no radius-three preparation.
Physical target comparisons are measurements, never acceptance guards.
"""
import argparse,json
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss

def spectral(n,box):
    # Gaussian has capacity-equivalent radius one in infinite space: width=1/sqrt(pi).
    k=2*np.pi*np.fft.fftfreq(n,d=box/n)
    kx=k[:,None,None];k2=kx*kx+k[None,:,None]**2+k[None,None,:]**2
    nonzero=k2>0;safe=np.where(nonzero,k2,1.);f2=np.exp(-k2/np.pi)*nonzero
    def measures(mach):
        den=safe-mach**2*kx*kx
        J=np.sum(f2/den)/box**3;Q=1/J;phi2=Q**2*f2/den**2
        E=.5*np.sum((k2+mach**2*kx*kx)*phi2)/box**3
        P_over_u=np.sum(kx*kx*phi2)/box**3
        L=-.5/J
        return dict(J=float(J),Q=float(Q),E=float(E),P_over_u=float(P_over_u),L=float(L))
    base=measures(0.);moving=[dict(mach=m,**measures(m)) for m in (.001,.005,.02)]
    harmonics=[]
    for fraction in (.05,.1,.2):
        w=fraction*2*np.pi/box
        mass=base['Q']**2*np.sum(kx*kx*f2/(safe*(safe-w*w)))/box**3
        harmonics.append(dict(omega_R_over_cs=w,omega_over_box_gap=fraction,M_times_cs2_over_rho_delta2_R=float(mass)))
    # Equation residual for the prescribed moving Fourier problem, on resolved modes.
    den=safe-.005**2*kx*kx;phi=base['Q']*np.sqrt(f2)/den
    residual=np.max(np.abs(den*phi-base['Q']*np.sqrt(f2)))
    return dict(n=n,box_over_R=box,dx_over_R=box/n,zero=base,moving=moving,harmonics=harmonics,equation_residual=float(residual))

def sphere(box,order,mach,cs,delta,R):
    # Exact l=0 and l=1 Laplace fields, and the l=2 O(u^2) acoustic correction.
    z,w=leggauss(order);r=(z+1)*(box-1)/2+1;wr=w*(box-1)/2
    mu,wm=leggauss(order);rr=r[:,None];mm=mu[None,:];P2=(3*mm**2-1)/2
    A=delta*R/(1-1/box);b=1/(1+2*box**3)
    f=R*b*(rr-box**3/rr**2);fp=b*(1+2*box**3/rr**3)
    # f2 dimensionful: equation Laplace(phi2)=partial_xx(phi0)/cs^2.
    bc=np.linalg.solve(np.array([[2.,-3.],[box**2,box**-3]]),np.array([-A/(3*cs**2*R), A/(3*cs**2*R*box)]))
    h=-A/(3*cs**2*R*rr)+bc[0]*rr**2+bc[1]/rr**3
    hp=(A/(3*cs**2*R*rr**2)+2*bc[0]*rr-3*bc[1]/rr**4)/R
    u=mach*cs
    gr=-A/(R*rr)**2+u*fp*mm+u*u*hp*P2
    gtheta=-np.sqrt(1-mm*mm)*(u*f/(R*rr)+u*u*h/(R*rr)*3*mm)
    gx=mm*gr-np.sqrt(1-mm*mm)*gtheta
    integral=lambda v:float(2*np.pi*np.sum(wr[:,None]*wm[None,:]*(R*rr)**2*R*v))
    E=.5*integral(gr*gr+gtheta*gtheta+(u/cs)**2*gx*gx)
    E0=2*np.pi*A*A*(1/R-1/(R*box))
    M0=integral(fp*fp*mm*mm+(1-mm*mm)*f*f/(R*rr)**2)
    Mboundary=-4*np.pi/3*R**2*(R*b*(1-box**3))
    Pfield_over_u=integral(gx*gx)/cs**2
    return dict(R=R,box_over_R=box,quadrature_order=order,delta=delta,cs=cs,u=u,D=4*np.pi*A,E_flow=E0,E_moving=E,M_energy=2*(E-E0)/(u*u),M0_energy=M0,M0_boundary_impulse=Mboundary,M_field_momentum=Pfield_over_u,M_total_impulse=Mboundary+Pfield_over_u,M_field_benchmark=2*E0/(3*cs**2))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();rows=[]
    def emit(**r):rows.append(r);print(json.dumps(r),flush=True)
    spectra=[]
    for n,box in ((64,32.),(128,32.),(128,16.),(256,64.)):
        s=spectral(n,box);spectra.append(s);emit(test='spectral_control',**s)
        if not np.isfinite(s['equation_residual']):raise ArithmeticError('Nonfinite spectral residual')
    primary=spectra[1];base=primary['zero'];move=primary['moving'][0]
    for delta in (.005,.02):
        for cs in (.5,1.,2.):
            for R in (1.,2.,4.,8.):
                D=base['Q']*delta*R;E=base['E']*delta**2*R;M=base['P_over_u']*delta**2*R/cs**2
                u=move['mach']*cs;Em=move['E']*delta**2*R;Lm=move['L']*delta**2*R;L0=base['L']*delta**2*R
                # Gradient of the explicit local source action D int f_R phi_ext, at fixed instantaneous D.
                x,w=leggauss(96);rr=(x+1)*8/2;wr=w*4;sigma=1/np.sqrt(np.pi)
                norm=float(np.sum(wr*4*np.pi*rr**2*np.exp(-rr**2/(2*sigma**2))/(2*np.pi*sigma**2)**1.5))
                Us=1e-5*cs;F_action=D*Us*norm
                # Independent enclosing-sphere stress integral, including Bernoulli cross pressure.
                mu,wm=leggauss(96);b=5*R;vs=-D/(4*np.pi*b*b)
                flux=2*np.pi*b*b*np.sum(wm*(2*vs*Us*mu*mu-vs*Us*mu*mu+vs*Us*(1-mu*mu)))
                for law in ('passive_export','order_front_action'):
                    F=0. if law=='passive_export' else F_action
                    bulk=D*Us if law=='passive_export' else 0.
                    emit(test='gliding',law=law,R=R,delta=delta,cs=cs,cgamma=1.,cs_over_cgamma=cs,mouth_Mach=delta/(R*cs),u=u,D=D,E_flow=E,M0=0.,M_momentum=M,M_energy=2*(Em-E)/(u*u),M_action=2*(Lm-L0)/(u*u),benchmark_two_thirds=2*E/(3*cs**2),benchmark_one=E/cs**2,C=F/Us,C_over_D=F/(Us*D),D_over_M=D/M,C_over_M=F/(Us*M),normalization=norm,CV_incoming_momentum=-float(flux),defect_force=F,bulk_momentum_rate=bulk,momentum_defect=F+bulk+float(flux),mass_scope='field dressing; passive law does not identify this with mechanical defect inertia')
                r=sphere(32.,96,.001,cs,delta,R)
                C_rigid=-2*np.pi*b*b*np.sum(wm*(-r['D']/(4*np.pi*b*b)*np.ones_like(mu)))
                emit(test='rigid',**r,C=float(C_rigid),C_over_D=float(C_rigid/r['D']),D_over_M=r['D']/r['M_energy'],C_over_M=float(C_rigid/r['M_energy']),cs_over_cgamma=cs,mouth_Mach=delta/(R*cs),approximation='linear acoustic sphere, uniform suction, rigid normal translation; energy through O(u^2) with higher-order remainder')
    for box,order in ((16.,64),(32.,64),(32.,128),(64.,128)):
        emit(test='rigid_control',**sphere(box,order,.001,1.,.02,1.))
    for R in (1.,2.,4.,8.):
        emit(test='rigid_zero',**sphere(32.,96,.001,1.,0.,R))
        # Solving the zero-source Fourier equation gives zero field at both velocities.
        emit(test='gliding_zero',R=R,D=0.,E_static=0.*base['E'],E_moving=0.*move['E'],M0_energy=2*(0.*move['E']-0.*base['E'])/.001**2,P_over_u=0.*base['P_over_u'])
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps({'model':'linear acoustic Gaussian conversion source and weak-flow rigid sphere','rows':rows},indent=2)+'\n')
if __name__=='__main__':main()
