"""Independent local checks for the exploratory force-response experiments.

No parent experiment implementation is imported. Thickness uses real-k
quadrature and an analytic sealed integral; the half-space inertance is
recovered by integrating a decaying velocity potential. Angular forcing is
obtained from finite rotations of spinors, then a direct sparse solve.
"""
import json
from math import pi, sqrt, exp, erfc, log
from pathlib import Path
import argparse
import numpy as np
from scipy.integrate import quad
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve
from mouth_torsion_contact import cut_graph

rows=[]
def emit(**row):
    rows.append(row); print(json.dumps(row,sort_keys=True),flush=True)


def thickness():
    pref=1/(6*pi*pi)
    for length in (30.,300.,3000.,10000.):
        low=2*pi/length
        numerical=quad(lambda k: exp(-k*k)/k**2,low,10.,epsabs=1e-10,epsrel=1e-11)[0]*pref
        analytic=(exp(-low*low)/low-sqrt(pi)*erfc(low))*pref
        emit(test='sealed_integral',outer_length=length,numerical_mass=numerical,analytic_mass=analytic,residual=numerical-analytic)
        assert abs(numerical-analytic)<1e-10
    local_limit=pi*exp(.25)*erfc(.5)*pref
    for length in (1000.,10000.,100000.,1000000.):
        low=2*pi/length
        local=quad(lambda k: exp(-k*k)/(k*k+.25),low,10.,epsabs=1e-11,epsrel=1e-11)[0]*pref
        half=quad(lambda k: exp(-k*k)/(k*k+k/4),low,10.,epsabs=1e-10,epsrel=1e-11)[0]*pref
        emit(test='exchange_integral',outer_length=length,local_mass=local,local_infinite_limit=local_limit,halfspace_mass=half)
    half_mass=[]
    for length in (1e5,1e6):
        low=2*pi/length
        half_mass.append(quad(lambda k: exp(-k*k)/(k*k+k/4),low,10.,epsabs=1e-10,epsrel=1e-11)[0]*pref)
    slope=(half_mass[1]-half_mass[0])/log(10)
    coefficient=4*pref
    emit(test='halfspace_log_slope',measured=slope,infrared_coefficient=coefficient,relative_difference=slope/coefficient-1)
    assert abs(slope/coefficient-1)<2e-4
    # Both tangential and normal velocities have magnitude exp(-k z) for unit
    # normal velocity at z=0. Twice the kinetic energy is the inertance.
    for k in (.01,.1,1.,10.):
        energy_twice=quad(lambda y:4*(exp(-y)**2+exp(-y)**2)/k,0,35,epsabs=1e-11)[0]
        analytic=4/k
        emit(test='potential_halfspace',k=k,integrated_inertance=energy_twice,analytic_inertance=analytic,residual=energy_twice-analytic)
        assert abs(energy_twice-analytic)<1e-10
    for law in ('sealed','local','halfspace'):
        masses=[]
        for length in (1e4,1e6):
            low=2*pi/length
            def integrand(k):
                extra=0 if law=='sealed' else .25 if law=='local' else k/4
                return k**4*exp(-k*k)/((.01+k*k)**2*(k*k+extra))*pref
            masses.append(quad(integrand,low,10.,epsabs=1e-11,epsrel=1e-11)[0])
        emit(test='positive_width_stiffness',law=law,stiffness=.01,mass_1e4=masses[0],mass_1e6=masses[1],fractional_change=masses[1]/masses[0]-1)
        assert abs(masses[1]/masses[0]-1)<1e-5


def angular():
    sites,edges,B,patch=cut_graph(5)
    n=sites/np.linalg.norm(sites,axis=1)[:,None]
    i,j=edges.T
    x,y,z=n.T
    spin=np.stack([np.sqrt((1+z)/2),np.exp(1j*np.arctan2(y,x))*np.sqrt((1-z)/2)],axis=1)
    axis=np.cross(n[patch],[0,1,0]);ax,ay,az=axis
    pauli=np.array([[az,ax-1j*ay],[ax+1j*ay,-az]])
    step=2e-5;links=[]
    for theta in (-step,step):
        pert=spin.copy();pert[patch]=(np.cos(theta/2)*np.eye(2)-1j*np.sin(theta/2)*pauli)@spin[patch]
        links.append(np.sum(pert[i].conj()*pert[j],axis=1))
    beta=np.angle(links[0].conj()*links[1])/(2*step)
    weight=4*abs(np.sum(spin[i].conj()*spin[j],axis=1))
    elastic=B.T@diags(weight)@B
    right=-B.T@(weight*beta)
    Br=B[:,1:];gradient_lap=(Br.T@Br).tocsc()
    for mass in (.01,1.):
        for drag in (.2,0.):
            for omega in (.03,.3,1.):
                operator=(elastic-diags(np.full(len(sites),mass*omega**2+1j*drag*omega))).tocsc()
                roll=spsolve(operator,right)
                tau=weight*(beta+B@roll)
                gradient=Br@spsolve(gradient_lap,Br.T@tau)
                fraction=float(np.vdot(gradient,gradient).real/np.vdot(tau,tau).real)
                power=float(-omega*np.vdot(beta,tau).imag/2)
                heat=float(drag*omega**2*np.vdot(roll,roll).real/2)
                residual=float(np.linalg.norm(B.T@tau-(mass*omega**2+1j*drag*omega)*roll))
                emit(test='direct_spinor_angular',radius=5,inertia=mass,drag=drag,omega=omega,gradient_fraction=fraction,torque_norm=float(np.linalg.norm(tau)),power=power,heat=heat,power_residual=power-heat,equation_residual=residual)
                assert residual<1e-10 and abs(power-heat)<1e-10

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,required=True);args=ap.parse_args()
    thickness();angular()
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps({'scope':'independent local review B, not formal named-provider review','rows':rows},indent=2)+'\n')
