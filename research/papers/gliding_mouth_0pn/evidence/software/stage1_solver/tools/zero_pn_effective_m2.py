"""Outgoing Gaussian acoustic response and the live-intake radial control.
All time/frequency variables refer to substrate time t. No production states.
"""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.special import dawsn,erf,erfc,spherical_jn,jv
from scipy.optimize import brentq,root
from numpy.polynomial.legendre import leggauss


def pair_state(radii0,d,rim_ratio,rho,drop):
    a=2*np.pi*rho*drop**2;S=rim_ratio*a;B=(a+S)*radii0**2
    def properties(R):
        J=np.diag(1/(4*np.pi*R));J[0,1]=J[1,0]=1/(4*np.pi*d)
        Ji=np.linalg.inv(J);q=Ji@np.full(2,drop)
        qR=Ji@np.diag(q/(4*np.pi*R**2))
        Jd=np.array([[0.,-1/(4*np.pi*d*d)],[-1/(4*np.pi*d*d),0.]])
        qd=-Ji@Jd@q
        grad=rho*q*q/(8*np.pi*R**2)+S-B/R**2
        Hess=rho*q[:,None]*qR/(4*np.pi*R[:,None]**2)+np.diag(-rho*q*q/(4*np.pi*R**3)+2*B/R**3)
        gd=rho*q*qd/(4*np.pi*R**2)
        return q,grad,Hess,qd,qR,gd
    sol=root(lambda z:properties(np.exp(z))[1],np.log(radii0),tol=1e-11)
    R=np.exp(sol.x);q,g,H,qd,qR,gd=properties(R);Rd=-np.linalg.solve(H,gd)
    return dict(R=R,q=q,gradient=g,Hessian=H,R_derivative=Rd,Q_derivative=float(np.sum(qd+qR@Rd)),held_Q_derivative=float(qd.sum()),root_success=bool(sol.success))


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',required=True,type=Path);ap.add_argument('--output',required=True,type=Path);args=ap.parse_args();cfg=json.loads(args.input.read_text());rows=[]
    def emit(**row):
        def conv(x):
            if isinstance(x,np.ndarray):return x.tolist()
            if isinstance(x,np.generic):return x.item()
            raise TypeError(type(x).__name__)
        row=json.loads(json.dumps(row,default=conv));rows.append(row);print(json.dumps(row),flush=True)
    rho=cfg['rho_3'];drop=cfg['delta_phi'];cs=cfg['m2']['c_s'];R=cfg['m1_radius'];sig=R/np.sqrt(np.pi);q=4*np.pi*drop*R;Ef=.5*rho*q*drop
    emit(test='conventions',time='substrate t',fourier='exp(-i omega t)',retarded='1/(k^2-(omega+i0)^2/c_s^2)',impedance='F_external/V=-i omega (M_body+M_flow_complex); gamma=omega Im(M_flow_complex)',source='PDE source +q f, as obtained from the specified action',fixed_drop='Translation does not perturb the self-drop at linear order; radial or separation motion can change q.')
    frequencies=np.geomspace(1e-4,.5,41)*cs/R
    for rim in cfg['rim_ratios']:
        Er=rim*Ef;Ei=Ef+Er;body=2*Er/(3*cfg['c_w']**2)+4*Ei/(3*cfg['c_gamma']**2);mf0=2*Ef/(3*cs*cs);total=body+mf0
        for om in frequencies:
            k=om/cs;z=sig*k;pv=np.sqrt(np.pi)/(2*sig)-np.sqrt(np.pi)*k*dawsn(z);im=np.pi*k/2*np.exp(-z*z)
            pref=rho*q*q/(6*np.pi**2*cs**2);mf=pref*pv;gamma=om*pref*im
            emit(test='single_impedance',rim_ratio=rim,omega=om,omega_R_over_cs=om*R/cs,M_flow_reactive=mf,M_flow_zero=mf0,M_body=body,M_effective=body+mf,gamma_rad=gamma,gamma_over_Momega=gamma/(total*om))
    for mach in cfg['m2']['steady_machs']:
        emit(test='steady_translation',u_over_cs=mach,minimum_denominator_over_k2=1-mach*mach,on_shell_nonzero_k_directions=0,gamma_steady=0.,method='For omega=k dot u, k^2-omega^2/cs^2=k^2(1-Mach^2 cos^2 theta)>0; zero on-shell spectral measure.')
    # Cubic periodic controls of the zero-frequency inertia only. The k=0 constant phase is excluded.
    for L,N in cfg['m2']['finite_box_controls']:
        k=2*np.pi*np.fft.fftfreq(N,d=L/N);ky=k[:,None];kz=k[None,:];integral=0.
        for kx in k:
            kk=kx*kx+ky*ky+kz*kz;mask=kk>0;term=np.zeros_like(kk);term[mask]=kx*kx*np.exp(-sig*sig*kk[mask])/kk[mask]**2;integral+=term.sum()
        mass=rho*q*q*integral/(cs*cs*L**3)
        emit(test='box_reactive_control',L=L,N=N,dx=L/N,M_flow=mass,M_infinite=2*Ef/(3*cs*cs),relative_error=mass/(2*Ef/(3*cs*cs))-1,scope='Static periodic large-box control, not an outgoing-wave drag estimator.')
    # Prescribed circular orbit radiation: real sources have Fourier coefficients c_n, not cosine amplitudes.
    R0=np.array(cfg['calibration_radii_m3']);a=2*np.pi*rho*drop**2;d=cfg['m2']['circular_separation'];mu,w=leggauss(160);sinth=np.sqrt(1-mu*mu)
    for rim in cfg['rim_ratios']:
        energies=2*a*(1+rim)*R0;M=2*a*R0/(3*cs**2)+2*rim*a*R0/(3*cfg['c_w']**2)+4*(1+rim)*a*R0/(3*cfg['c_gamma']**2)
        radii=d*M[::-1]/M.sum();reduced=M.prod()/M.sum();q0=4*np.pi*drop*R0
        for mismatch in (1.,1.1):
            charges=q0*np.array([1.,mismatch]);dipole=float(charges[0]*radii[0]-charges[1]*radii[1])
            for z in cfg['m2']['orbital_retardations']:
                om=z*cs/d;powers=[]
                for n in range(1,7):
                    k=n*om/cs;ff=np.exp(-.5*(R0/np.sqrt(np.pi)*k)**2)
                    amp=charges[0]*ff[0]*jv(n,k*radii[0]*sinth)+(-1)**n*charges[1]*ff[1]*jv(n,k*radii[1]*sinth)
                    power=rho*(n*om)**2/(4*np.pi*cs)*float(w@(amp*amp));powers.append(power)
                kinetic=.5*reduced*(om*d)**2
                emit(test='circular_pair_radiation',rim_ratio=rim,mismatch=mismatch,d=d,omega=om,omega_d_over_cs=z,dipole_moment_coefficient=dipole,harmonic_powers=powers,total_power=sum(powers),power_over_orbital_energy_frequency=sum(powers)/(om*kinetic),assumption='Prescribed circular trajectories and constant isolated q; mode strength and trajectory are not evolved here.')
    # Exact screened Gaussian potential derivative; this is an imposed static return closure.
    def screen_ratio(r,ell):
        kap=0. if np.isinf(ell) else 1/ell;A=(kap*sig*sig-r)/(np.sqrt(2)*sig);B=(kap*sig*sig+r)/(np.sqrt(2)*sig)
        ea=np.exp(-kap*r);eb=np.exp(kap*r);F=ea*erfc(A)-eb*erfc(B)
        Fp=-kap*(ea*erfc(A)+eb*erfc(B))+np.sqrt(2/np.pi)/sig*(ea*np.exp(-A*A)+eb*np.exp(-B*B))
        return .5*np.exp(.5*(kap*sig)**2)*(F-r*Fp)
    for dr in cfg['m2']['return_separations']:
        for y in cfg['m2']['return_ratios']:
            r=dr*R;ell=np.inf if y==0 else r/y;rat=screen_ratio(r,ell)
            emit(test='return_window',d_over_R=dr,d_over_ell=y,ell_over_R=None if y==0 else ell/R,velocity_ratio=rat,fractional_departure=rat-1,point_yukawa_ratio=(1+y)*np.exp(-y))
    for tol in (.01,.001):
        y=brentq(lambda v:1-(1+v)*np.exp(-v)-tol,1e-8,1.)
        z=brentq(lambda v:abs((1-1j*v)*np.exp(1j*v)-1)-tol,1e-8,1.)
        inner=brentq(lambda dr:1-screen_ratio(dr*R,np.inf)-tol,.01,8.)
        emit(test='window_threshold',fractional_tolerance=tol,max_d_over_ell_point_source=y,max_omega_d_over_cs_complex_gradient=z,min_d_over_R_unscreened_gaussian=inner,scope='Individual error budgets; simultaneous errors must be combined, not each spent in full.')
    # Required live-intake control before relying on zero steady drag for changing pairs.
    # The exact Gaussian off-diagonal kernel differs from 1/(4*pi*d) by the displayed erfc bound.
    for rim in cfg['rim_ratios']:
        for d in cfg['m2']['radial_separations']:
            st=pair_state(R0,d,rim,rho,drop);h=1e-3*d
            qp=pair_state(R0,d+h,rim,rho,drop)['q'].sum();qm=pair_state(R0,d-h,rim,rho,drop)['q'].sum();fd=(qp-qm)/(2*h)
            # phi_rad=Q(t-r/cs)/(4*pi*r); P_rad=rho/(4*pi*cs)*Qdot^2.
            gamma=rho*st['Q_derivative']**2/(4*np.pi*cs);held_gamma=rho*st['held_Q_derivative']**2/(4*np.pi*cs)
            M=2*a*R0/(3*cs**2)+2*rim*a*R0/(3*cfg['c_w']**2)+4*(1+rim)*a*R0/(3*cfg['c_gamma']**2);mured=M.prod()/M.sum()
            emit(test='live_radial_intake',rim_ratio=rim,d=d,**st,Q_derivative_finite_difference=fd,Hessian_eigenvalues=np.linalg.eigvalsh(st['Hessian']),gaussian_mutual_relative_tail_bound=erfc(d/np.sqrt(2*np.sum((st['R']/np.sqrt(np.pi))**2))),gamma_monopole_zero_frequency=gamma,held_gamma_monopole_zero_frequency=held_gamma,isolated_reduced_mass=mured,scope='Quasistatic relaxed radii, neutral confined B/R mode; both R vary. This is an additional low-frequency control, not a live trajectory.')
            for om in cfg['m2']['radial_frequencies']:
                emit(test='radial_drag_limit',rim_ratio=rim,d=d,omega=om,omega_d_over_cs=om*d/cs,gamma_rad=gamma,gamma_over_reduced_mass_omega=gamma/(mured*om),power_per_displacement_amplitude_squared=.5*gamma*om*om)
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps({'config':cfg,'rows':rows},indent=2)+'\n')
    # Only numerical validity is checked, after raw emission. No desired physics assertion.
    if any(not np.all(np.isfinite([r['Q_derivative'],r['gamma_monopole_zero_frequency']])) for r in rows if r['test']=='live_radial_intake'):raise RuntimeError('Nonfinite radial response')
if __name__=='__main__':main()
