"""Standalone exploratory response tests; no production throat state is loaded.

Optics: extend the recorded lossless sliding-reference angular slab to variable width.
Rolls: add positive site inertia/damping to the recorded held-edge contact energy.
Thickness: minimize a specified reversible kinetic energy for a translated imposed
Gaussian-sourced width profile, comparing sealed, local and half-space exchange.
All constants and ensembles are declared below; no gravity/EM target is fitted.
"""
import argparse
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve
from mouth_torsion_contact import cut_graph


def emit(kind, **values):
    row = dict(kind=kind, **values)
    print(json.dumps(row, sort_keys=True), flush=True)
    return row


def optical():
    C, rho, inertia = 2., 4., 8192.
    omega0 = sqrt(C/inertia)
    def mode(width, omega, rho_bulk=4.):
        modulus = -C*inertia*omega**2/(C-inertia*omega**2)
        ks = omega*sqrt(rho/C)
        def match(k):
            p = np.sqrt(complex(ks*ks-k*k))
            beta = np.sqrt(complex(k*k-rho_bulk*omega**2/modulus))
            return (-C*p*np.sin(p*width/2)+modulus*beta*np.cos(p*width/2)).real
        if modulus > 0:
            kb = omega*sqrt(rho_bulk/modulus)
            if kb >= ks:
                return None
            lo, hi = max(kb, sqrt(max(0., ks*ks-(pi/width)**2))), ks
        else:
            if abs(modulus) >= C:
                return None
            lo, hi = ks, max(2*ks, .05)
            while match(hi) < 0:
                hi *= 2
                if hi*width > 600:
                    raise RuntimeError('non-bracketed branch before overflow')
        k = brentq(match, lo, hi, xtol=1e-14)
        p = np.sqrt(complex(ks*ks-k*k))
        beta = sqrt(k*k-rho_bulk*omega**2/modulus)
        core = 2*quad(lambda z: abs(np.cos(p*z))**2, 0, width/2)[0]
        grad = 2*quad(lambda z: abs(p*np.sin(p*z))**2, 0, width/2)[0]
        tails = abs(np.cos(p*width/2))**2/beta
        slip = C/(C-inertia*omega**2)
        eb = (rho_bulk*omega**2*tails +
              (inertia*omega**2*slip**2+C*(1-slip)**2)*(k*k+beta*beta)*tails)/4
        ec = ((rho*omega**2+C*k*k)*core+C*grad)/4
        power = omega*k*(C*core+modulus*tails)/2
        return k, power/(ec+eb), eb/(ec+eb), match(k)
    rows=[]
    for width in (40., 80., 160.):
        for ratio in (.02, .12, .4, .6, 1.6, 2.5):
            omega=ratio*omega0
            k, energy_speed, bulk_fraction, residual=mode(width,omega)
            sensitivities=[]
            for h in (.01,.005):
                km=mode(width*np.exp(-h),omega)[0]
                kp=mode(width*np.exp(h),omega)[0]
                sensitivities.append(np.log(km/kp)/(2*h))
            dw=omega*1e-5
            group=2*dw/(mode(width,omega+dw)[0]-mode(width,omega-dw)[0])
            rows.append(emit('optical',width=width,frequency_ratio=ratio,
                phase_speed=omega/k,group_speed=group,energy_speed=energy_speed,
                dlog_phase_speed_dlog_width=sensitivities[1],sensitivity_step_error=abs(sensitivities[0]-sensitivities[1]),
                bulk_energy_fraction=bulk_fraction,traction_residual=residual,
                group_energy_difference=group-energy_speed))
            assert abs(group-energy_speed)<2e-6
            assert abs(residual)<1e-10 and 0<bulk_fraction<1
    for rb in (4.,8.):
        sol=mode(80.,2.5*omega0,rb)
        rows.append(emit('bulk_density_control',width=80.,frequency_ratio=2.5,
                         bulk_density=rb,nodeless_bound_mode_exists=sol is not None))
    # Form control: a depth-uniform, traction-free core with no bulk contacts.
    rows.append(emit('disconnected_core_control',phase_speed=sqrt(C/rho),
                     dlog_phase_speed_dlog_width=0.0,
                     premise='both core stiffness and inertia integrate uniformly over width'))
    return rows


def angular():
    rows=[]
    for radius in (5,8):
        sites,ends,B,patch=cut_graph(radius)
        normals=sites/np.linalg.norm(sites,axis=1)[:,None]
        tilt=np.zeros_like(normals);tilt[patch,1]=1
        i,j=ends.T
        dot=np.sum(normals[i]*normals[j],axis=1)
        beta=-np.sum((tilt[i]+tilt[j])*np.cross(normals[i],normals[j]),axis=1)/(2*(1+dot))
        weight=4*np.sqrt((1+dot)/2)
        L=(B.T@diags(weight)@B).toarray()
        lam,V=eigh(L)
        rhs=-np.asarray(B.T@(weight*beta))
        modes=V.T@rhs
        Br=B[:,1:];Lap=(Br.T@Br).tocsc()
        def project(tau):return Br@spsolve(Lap,Br.T@tau)
        pinned=weight*beta
        rows.append(emit('pinned_rolls',radius=radius,
            gradient_torque_fraction=float(np.linalg.norm(project(pinned))**2/np.linalg.norm(pinned)**2),
            torque_norm=float(np.linalg.norm(pinned)),lowest_positive_stiffness=float(lam[1]),uniform_forcing=float(modes[0])))
        for mass in (.01,1.):
            drag=.2
            for omega in (0.,.01,.03,.1,.3,1.,3.):
                if omega==0:
                    amplitudes=np.zeros_like(modes);amplitudes[1:]=modes[1:]/lam[1:]
                else:
                    amplitudes=modes/(lam-mass*omega**2-1j*drag*omega)
                    amplitudes[0]=0 # uniform forcing vanishes; select zero common-roll motion
                rolls=V@amplitudes
                tau=weight*(beta+B@rolls)
                grad_tau=project(tau)
                drive=float(np.real(np.vdot(beta,tau)*1j*omega)/2)
                heat=float(drag*omega**2*np.vdot(rolls,rolls).real/2)
                residual=np.linalg.norm(B.T@tau-(mass*omega**2+1j*drag*omega)*rolls)
                rows.append(emit('dynamic_rolls',radius=radius,site_inertia=mass,site_drag=drag,
                    omega=omega,gradient_torque_fraction=float(np.vdot(grad_tau,grad_tau).real/np.vdot(tau,tau).real),
                    torque_norm=float(np.linalg.norm(tau)),divergence_norm=float(np.linalg.norm(B.T@tau)),
                    actuator_power=drive,heat=heat,power_difference=drive-heat,equation_residual=float(residual)))
                assert residual<1e-9 and abs(drive-heat)<1e-10 and drive>=-1e-12
        # Geometry/mirror controls: beta is linear in the tilt and reverses with both normals and tilt.
        mirrored=-np.sum((-tilt[i]-tilt[j])*np.cross(-normals[i],-normals[j]),axis=1)/(2*(1+dot))
        rows.append(emit('mirror_control',radius=radius,beta_sum_norm=float(np.linalg.norm(beta+mirrored))))
        assert np.linalg.norm(beta+mirrored)<1e-14
    return rows


def thickness():
    # E = int [K eta^2 + T |grad eta|^2]/2; eta_k = -q exp(-a^2 k^2/2)/(K+T k^2).
    # Kinetic energy = int [rho*H*|u|^2 + I(k)|s|^2]/2,
    # constrained by H div u + s = -dot eta. One exchange face, no dissipation.
    # I_local=4 matches I_halfspace=rho_bulk/k at reference k=1, rho_bulk=4.
    rho,depth,tension,core,q=1.,1.,1.,1.,1.
    rows=[]
    for stiff in (0.,.01):
        for outer in (30.,100.,300.,1000.,3000.,10000.):
            kmin=2*pi/outer
            for law in ('sealed','local','halfspace'):
                def mobility(k):
                    return depth*k*k/rho + (0 if law=='sealed' else .25 if law=='local' else k/4)
                def eta(k):return q*np.exp(-core*core*k*k/2)/(stiff+tension*k*k)
                # Transform to log k to resolve the infrared uniformly.
                def mi(x):
                    k=np.exp(x);return k**5*eta(k)**2/mobility(k)/(6*pi*pi)
                def ei(x):
                    k=np.exp(x);return k**3*(stiff+tension*k*k)*eta(k)**2/(4*pi*pi)
                m,err=quad(mi,np.log(kmin),np.log(10.),epsabs=1e-11,epsrel=1e-10)
                e,eerr=quad(ei,np.log(kmin),np.log(10.),epsabs=1e-11,epsrel=1e-10)
                rows.append(emit('thickness_translation',stiffness=stiff,outer_length=outer,
                    infrared_k=kmin,exchange_law=law,added_mass=m,gradient_and_restoring_energy=e,
                    mass_quadrature_error=err,energy_quadrature_error=eerr))
                assert m>0 and e>0 and err<1e-7*max(1,m)
    # Independent constrained two-coordinate solve at matched and separated scales.
    for k in (.01,.1,1.,10.):
        for law in ('local','halfspace'):
            inertance=4. if law=='local' else 4./k
            A=np.diag([rho*depth,inertance]);b=np.array([depth*k,1.])
            mat=np.block([[A,b[:,None]],[b[None,:],np.zeros((1,1))]])
            sol=np.linalg.solve(mat,np.array([0.,0.,1.]))[:2]
            direct=float(sol@A@sol)
            reduced=1/(depth*k*k/rho+1/inertance)
            rows.append(emit('kinetic_constraint_control',k=k,law=law,
                direct_inertance=direct,reduced_inertance=reduced,
                continuity_residual=float(b@sol-1),inertance_difference=direct-reduced))
            assert abs(direct-reduced)<1e-10 and abs(b@sol-1)<1e-12
    return rows


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('sector',choices=('optical','angular','thickness'))
    ap.add_argument('--output',required=True,type=Path);args=ap.parse_args()
    result=globals()[args.sector]()
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps({'sector':args.sector,'rows':result},indent=2)+'\n')
