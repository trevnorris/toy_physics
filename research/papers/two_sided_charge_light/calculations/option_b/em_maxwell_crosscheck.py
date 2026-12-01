#!/usr/bin/env python3
"""Author-written post-baseline standard-Maxwell spectral-torus control.

E and B, split by source for diagnostics only, are the only field variables.
No dual potential, history sheet, longitudinal projection, prescribed EM mass,
or frozen trajectory is used in the evolution. Invoke under s11c_guarded_run.
"""
import argparse
import hashlib
import json
import math
import os
import time
from pathlib import Path

import numpy as np


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--checkpoint', type=Path)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[2]
    config = json.loads(args.input.read_text())
    p = config['physical']
    N, L = int(p['N']), float(p['L'])
    V = L**3
    eps, mu = float(p['epsilon']), float(p['mu'])
    c2 = 1/(eps*mu)
    q, m, sigma = (np.asarray(p[key], dtype=float) for key in ['charges', 'body_masses', 'sigmas'])
    X0, v0 = (np.asarray(p[key], dtype=float) for key in ['positions', 'velocities'])
    t_end = float(p['time_end'])
    steps = math.ceil(t_end/float(p['dt']))
    dt = t_end/steps
    stride = int(p['observe_every'])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    if args.output.exists():
        raise FileExistsError('Output exists; completed controls are not automatically replayed')
    inputs = {config['baseline_configuration']: sha(root/config['baseline_configuration'])}
    baseline = None
    if config.get('frozen_comparison'):
        path = root/config['frozen_comparison']
        inputs[config['frozen_comparison']] = sha(path)
        baseline = json.loads(path.read_text())
    rows = []
    started = time.time()
    provenance = dict(status='running', review='author-written post-baseline supplement control; not yet independently reviewed',
                      solver='standard Maxwell (E,B), spectral torus, freely evolving Gaussian supports, classical RK4',
                      config=config, config_sha256=sha(args.input), source_sha256=sha(__file__), input_sha256=inputs,
                      runtime=dict(numpy=np.__version__), rows=rows)

    def save():
        tmp = args.output.with_suffix(args.output.suffix+'.new')
        tmp.write_text(json.dumps(provenance, indent=2, allow_nan=True)+'\n')
        os.replace(tmp, args.output)

    def emit(**row):
        rows.append(row)
        print(json.dumps(row, allow_nan=True), flush=True)
        save()

    freq = 2*np.pi*np.fft.fftfreq(N, d=L/N)
    freq_z = 2*np.pi*np.fft.rfftfreq(N, d=L/N)
    k = (freq[:,None,None], freq[None,:,None], freq_z[None,None,:])
    ksq = sum(a*a for a in k)
    inv_ksq = np.divide(1., ksq, out=np.zeros_like(ksq), where=ksq!=0)
    weight_z = np.full(len(freq_z), 2.)
    weight_z[0] = 1.
    # Odd grids avoid an unpaired Nyquist plane. No spatial FFT is needed:
    # Gaussian coefficients, curls, deposition and gathering are analytic.
    gaussian = np.exp(-.5*sigma[:,None,None,None]**2*ksq)

    def form_factors(X):
        result = np.empty((len(q),)+ksq.shape, dtype=complex)
        for source in range(len(q)):
            phase = np.exp(-1j*(k[0]*X[source,0]+k[1]*X[source,1]+k[2]*X[source,2]))
            result[source] = gaussian[source]*phase
        return result

    def curl(F):
        result = np.empty_like(F)
        result[:,0] = 1j*(k[1]*F[:,2]-k[2]*F[:,1])
        result[:,1] = 1j*(k[2]*F[:,0]-k[0]*F[:,2])
        result[:,2] = 1j*(k[0]*F[:,1]-k[1]*F[:,0])
        return result

    def divergence(F):
        return 1j*sum(k[axis]*F[axis] for axis in range(3))

    def gather(F, form):
        return np.einsum('xyz,cxyz,z->c', np.conj(form), F, weight_z, optimize=False).real

    def force_terms(E, B, X, vel, form=None):
        if form is None:
            form = form_factors(X)
        electric = np.empty((len(q),len(q),3))
        magnetic = np.empty_like(electric)
        for target in range(len(q)):
            for source in range(len(q)):
                electric[target,source] = q[target]*gather(E[source],form[target])
                magnetic[target,source] = q[target]*np.cross(vel[target],gather(B[source],form[target]))
        return electric, magnetic, form

    def electrostatic(X):
        form = form_factors(X)
        rho = q[:,None,None,None]/V*form
        E = np.empty((len(q),3)+ksq.shape, dtype=complex)
        for axis in range(3):
            E[:,axis] = -1j*k[axis]*rho*inv_ksq/eps
        return E

    def rhs(state):
        E, B, X, vel = state
        Fe, Fm, form = force_terms(E,B,X,vel)
        dE = c2*curl(B)
        # The k=0 coefficient participates in the same deposited current.
        for source in range(len(q)):
            for axis in range(3):
                dE[source,axis] -= q[source]/(eps*V)*vel[source,axis]*form[source]
        dB = -curl(E)
        return dE, dB, vel.copy(), (Fe+Fm).sum(axis=1)/m[:,None]

    def advance(state):
        # Classical four-stage RK4 with a running slope sum, reducing peak RAM.
        first = rhs(state)
        accum = tuple(x.copy() for x in first)
        interim = tuple(x+.5*dt*y for x,y in zip(state,first))
        del first
        for stage in [2,3,4]:
            slope = rhs(interim)
            del interim
            coefficient = 1. if stage==4 else 2.
            for acc, value in zip(accum,slope):
                acc += coefficient*value
            if stage<4:
                fraction = .5 if stage==2 else 1.
                interim = tuple(x+fraction*dt*y for x,y in zip(state,slope))
            del slope
        updated = tuple(x+dt/6*y for x,y in zip(state,accum))
        return updated

    def weighted_norm_squared(F):
        return float(V*np.einsum('cxyz,cxyz,z->',F,np.conj(F),weight_z,optimize=False).real)

    E = electrostatic(X0)
    B = np.zeros_like(E)
    state = (E,B,X0.copy(),v0.copy())
    initial_static = E.copy()
    open_energy = q*q/(8*np.pi**1.5*eps*sigma)
    open_em_mass = 4*open_energy/(3*c2)
    dressed = m+open_em_mass
    emit(test='setup', name=config['name'], N=N,L=L,dx=L/N,dt=dt,steps=steps,
         c_gamma=math.sqrt(c2),non_EM_support_mass=m.tolist(),electric_energy_open=open_energy.tolist(),
         EM_mass_open_benchmark=open_em_mass.tolist(),uniform_charge_background=float(-q.sum()/V),
         max_omega_dt=float(math.sqrt(c2*ksq.max())*dt),field_state_bytes=E.nbytes+B.nbytes,
         integrator='classical RK4; low-storage accumulation',k_zero_current='retained in E evolution',
         spatial_projection=False,gauss_initialization='periodic Poisson field plus explicit neutralizing background',
         field_parameters=['E','B'],interpretation='Classical fixed-width Gaussian body model; no Lorentz contraction or material support dynamics.')
    # Configuration checks follow raw setup emission. No physics target is tested.
    if N%2!=1 or eps<=0 or mu<=0 or np.any(m<=0) or np.any(sigma<=0):
        raise ValueError('Invalid finite-grid or positive-energy configuration')
    Efirst = None
    Pfirst = None
    samples = []
    for step in range(steps+1):
        t = step*dt
        E,B,X,vel = state
        if step%stride==0 or step==steps:
            Fe,Fm,form=force_terms(E,B,X,vel)
            force=(Fe+Fm).sum(axis=1)
            acceleration=force/m[:,None]
            Etot=E.sum(axis=0);Btot=B.sum(axis=0)
            field_energy=.5*eps*weighted_norm_squared(Etot)+.5/mu*weighted_norm_squared(Btot)
            kinetic=float(.5*np.sum(m[:,None]*vel**2))
            energy=field_energy+kinetic
            momentum_field=eps*V*np.array([
                np.einsum('xyz,xyz,z->',Etot[1],np.conj(Btot[2]),weight_z).real-np.einsum('xyz,xyz,z->',Etot[2],np.conj(Btot[1]),weight_z).real,
                np.einsum('xyz,xyz,z->',Etot[2],np.conj(Btot[0]),weight_z).real-np.einsum('xyz,xyz,z->',Etot[0],np.conj(Btot[2]),weight_z).real,
                np.einsum('xyz,xyz,z->',Etot[0],np.conj(Btot[1]),weight_z).real-np.einsum('xyz,xyz,z->',Etot[1],np.conj(Btot[0]),weight_z).real])
            momentum_body=np.sum(m[:,None]*vel,axis=0)
            momentum=momentum_body+momentum_field
            rho=np.sum(q[:,None,None,None]/V*form,axis=0);rho[0,0,0]=0
            ge=eps*divergence(Etot)-rho;gb=divergence(Btot)
            scalar_norm=lambda z:float(np.sqrt(V*np.einsum('xyz,xyz,z->',z,np.conj(z),weight_z,optimize=False).real))
            if Efirst is None:Efirst=energy;Pfirst=momentum.copy()
            current_static=electrostatic(X)
            static_force=np.array([q[i]*gather(current_static[1-i],form[i]) for i in range(2)])
            frozen_force=np.array([q[i]*gather(initial_static[1-i],form[i]) for i in range(2)])
            n=(X[1]-X[0])/np.linalg.norm(X[1]-X[0])
            uniform=Etot[:,0,0,0].real
            expected_uniform=-np.sum(q[:,None]*(X-X0),axis=0)/(eps*V)
            record=dict(test='sample',t=t,X=X.tolist(),velocity=vel.tolist(),separation=float(np.linalg.norm(X[1]-X[0])),
                        acceleration=acceleration.tolist(),total_force=force.tolist(),electric_force_by_source=Fe.tolist(),
                        magnetic_force_by_source=Fm.tolist(),uniform_E=uniform.tolist(),
                        integrated_current_uniform_E=expected_uniform.tolist(),uniform_identity_residual=(uniform-expected_uniform).tolist(),
                        body_kinetic=kinetic,field_energy=field_energy,total_energy=energy,energy_error=energy-Efirst,
                        body_momentum=momentum_body.tolist(),field_momentum=momentum_field.tolist(),total_momentum=momentum.tolist(),
                        momentum_error=(momentum-Pfirst).tolist(),gauss_L2=scalar_norm(ge),gauss_relative=scalar_norm(ge)/max(scalar_norm(rho),1e-300),
                        magnetic_gauss_L2=scalar_norm(gb),instantaneous_partner_static_force=static_force.tolist(),
                        frozen_partner_static_force=frozen_force.tolist(),
                        uniform_opposition_percent_static=[float(-100*q[i]*(uniform@n)/(static_force[i]@n)) for i in range(2)],
                        radial_over_instantaneous=[float((acceleration[i]@n)/(static_force[i]@n/dressed[i])) for i in range(2)])
            emit(**record);samples.append(record)
            # Raw quantities are already durable before checking finite state.
            if not all(np.isfinite(np.asarray(record[key])).all() for key in ['X','velocity','acceleration','total_energy','gauss_L2','magnetic_gauss_L2']):
                provenance['status']='nonfinite_state';save();raise FloatingPointError('Nonfinite raw diagnostic emitted before stop')
            del Etot,Btot,current_static,form,Fe,Fm,rho,ge,gb
        if step==steps:break
        state=advance(state)
        if args.checkpoint and (step+1)%100==0:
            args.checkpoint.parent.mkdir(parents=True,exist_ok=True)
            tmp=args.checkpoint.with_suffix('.new.npz')
            np.savez(tmp,E=state[0],B=state[1],X=state[2],velocity=state[3],step=step+1,dt=dt,config_sha256=sha(args.input),source_sha256=sha(__file__))
            os.replace(tmp,args.checkpoint)
    if baseline is not None:
        old={float(x['t']):x for x in baseline['rows'] if x['test']=='sample'}
        for name in ['X','velocity','acceleration','electric_force_by_source','magnetic_force_by_source','uniform_E','total_energy','field_momentum']:
            differences=[];scales=[]
            for row in samples:
                ref=np.asarray(old[row['t']][name]);differences.append(float(np.max(np.abs(np.asarray(row[name])-ref))));scales.append(float(np.max(np.abs(ref))))
            emit(test='frozen_dual_comparison',quantity=name,window=[0,t_end],sample_count=len(samples),sample_times=[s['t'] for s in samples],
                 max_absolute_discrepancy=max(differences),reference_peak_absolute=max(scales),
                 max_discrepancy_over_reference_peak=max(differences)/max(max(scales),1e-300),
                 per_sample_max_absolute_discrepancy=differences,
                 scope='Same periodic Fourier modes, Gaussian deposition/gathering, support masses and RK4 stages; different field variables and implementation.')
        force_diff=[float(np.max(np.abs(np.asarray(row['total_force'])-(np.asarray(old[row['t']]['electric_force_by_source'])+np.asarray(old[row['t']]['magnetic_force_by_source'])).sum(axis=1)))) for row in samples]
        emit(test='frozen_dual_comparison',quantity='total_force',window=[0,t_end],sample_count=len(samples),max_absolute_discrepancy=max(force_diff),per_sample_max_absolute_discrepancy=force_diff)
    emit(test='summary',window=[0,t_end],sample_count=len(samples),max_absolute_energy_error=max(abs(s['energy_error']) for s in samples),
         max_relative_energy_error=max(abs(s['energy_error']) for s in samples)/abs(Efirst),
         max_momentum_error_norm=max(float(np.linalg.norm(s['momentum_error'])) for s in samples),
         max_gauss_relative=max(s['gauss_relative'] for s in samples),max_magnetic_gauss_L2=max(s['magnetic_gauss_L2'] for s in samples),
         max_uniform_identity_absolute_residual=max(float(np.max(np.abs(s['uniform_identity_residual']))) for s in samples))
    provenance['status']='completed'
    emit(test='completed',steps=steps,actual_dt=dt,wall_seconds=time.time()-started)
    if args.checkpoint and args.checkpoint.exists():
        # Keep the final resumable state as a runtime artifact, never a figure input.
        provenance['checkpoint_path']=str(args.checkpoint.relative_to(root))
        provenance['checkpoint_scope']='Runtime final/near-final field state; excluded from standalone reproduction and release.'
        save()

if __name__=='__main__':
    main()
