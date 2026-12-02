#!/usr/bin/env python3
"""Nonlinear spherical Hamiltonian splitting with Gauss solved every step."""
import argparse,json,resource
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
from path_b_b1_radial import stationary,electrostatic

def enc(x):
    if isinstance(x,np.ndarray):return x.tolist()
    if isinstance(x,np.generic):return x.item()
    raise TypeError(type(x).__name__)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',required=True,type=Path);ap.add_argument('--output',required=True,type=Path);ar=ap.parse_args();cfg=json.loads(ar.input.read_text())
    row=json.loads(Path(cfg['source']).read_text())['rows'][cfg['index']]
    spectra=json.loads(Path(cfg['spectrum_source']).read_text())['states']
    sx=next(x for x in spectra if x['kind']==row['kind'] and x['w']==row['wp'] and x['N']==cfg['spectrum_N'] and x['R']==cfg['spectrum_R'])
    channel='symmetric' if row['kind']=='neutral' else 'breathing';ch=sx['channels'][channel]
    st=stationary(row,cfg['N'],cfg['R']);r,h=st['r'],st['h'];u=st['u'].copy();f=st['f'];a=st['a'];eta,w,alpha=row['eta'],row['wp'],row['alpha']
    er=np.asarray(sx['background']['r']);ev=np.asarray(ch['selected_even_eigenvector']).reshape(3,-1)
    perturb=np.array([np.interp(r,er,z/er,right=0.) for z in ev]);perturb*=cfg['amplitude']/np.max(np.abs(perturb))
    hpert,Rpert,Ypert=perturb;u+=hpert;vel=np.zeros_like(u)
    if row['kind']=='neutral':
        psi=np.array([f+Rpert,f+Rpert],dtype=complex)/np.sqrt(2)
        p=1j*np.array([-w*f+Ypert,-w*f+Ypert])/np.sqrt(2)
    else:
        psi=np.array([f+Rpert,np.zeros_like(f)],dtype=complex)
        p=1j*np.array([-(w-a)*f+Ypert,np.zeros_like(f)])
    charges=np.array([1.,-1.])[:,None]
    def lap(z,vac=0):
        transformed=r*(z-vac)
        padded=np.pad(transformed,((0,0),(1,1)) if transformed.ndim==2 else (1,1))
        return (padded[...,2:]-2*padded[...,1:-1]+padded[...,:-2])/(r*h*h)
    def force():
        return lap(u,1)-u*(u*u-1)/(2*eta*eta)-2*u*np.sum(np.abs(psi)**2,axis=0),lap(psi)-u*u*psi
    def measure(t):
        rho_species=-2*np.imag(np.conj(psi)*p);rho=np.sum(charges*rho_species,axis=0)
        aa=electrostatic(r,h,rho,alpha)
        kinetic=4*np.pi*h*np.sum(r*r*(vel*vel/2+np.sum(np.abs(p)**2,axis=0)))
        grad=4*np.pi/h*(np.sum(np.diff(np.r_[0,r*(u-1),0])**2)/2+np.sum(np.abs(np.diff(np.pad(r*psi,((0,0),(1,1))),axis=1))**2))
        potential=4*np.pi*h*np.sum(r*r*((u*u-1)**2/(8*eta*eta)+u*u*np.sum(np.abs(psi)**2,axis=0)))
        emf=2*np.pi*h*np.sum(r*r*aa*rho);qs=4*np.pi*h*np.sum(r*r*rho_species,axis=1)
        tail=alpha*(qs[0]-qs[1])**2/(8*np.pi*r[-1])
        return [t,(4*u[0]-u[1])/3,abs((4*psi[0,0]-psi[0,1])/3),kinetic+grad+potential+emf,qs[0],qs[1],emf-tail,tail]
    samples=[measure(0.)];dt=cfg['dt'];steps=int(round(cfg['T']/dt));every=max(1,int(round(cfg['sample_dt']/dt)))
    out={'base_commit':cfg['base_commit'],'configuration':cfg,'linear_Omega2':ch['selected_Omega2'],
        'preparation':{'FD_residual':st['newton_residual'],'perturbation_max':float(np.max(np.abs(perturb))),'Gauss':'exact discrete spherical Coulomb Green function at every step','Hamiltonian':'Strang V(dt/2) K(dt) C(dt) V(dt/2); K and C commute; no damping'},
        'columns':['tau','u0','abs_Phi_plus0','E_hat','Qp_hat','Qm_hat','I_E_box','I_E_tail']}
    ar.output.parent.mkdir(parents=True,exist_ok=True)
    def checkpoint():
        out['samples']=samples;out['kernel_hwm_bytes']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024
        ar.output.write_text(json.dumps(out,default=enc,indent=2)+'\n')
    checkpoint()
    for k in range(steps):
        fu,fp=force();vel+=dt*fu/2;p+=dt*fp/2
        u+=dt*vel;psi+=dt*p
        rho=-2*np.sum(charges*np.imag(np.conj(psi)*p),axis=0)
        a=electrostatic(r,h,rho,alpha)
        phase=np.exp(-1j*charges*a*dt);psi*=phase;p*=phase
        fu,fp=force();vel+=dt*fu/2;p+=dt*fp/2
        if (k+1)%every==0:samples.append(measure((k+1)*dt))
        if (k+1)%5000==0:
            checkpoint()
            if not np.isfinite(samples[-1][3]):raise RuntimeError('nonfinite PDE state; emitted before guard')
    data=np.asarray(samples);t=data[:,0];signal=data[:,1]
    energy_drift=np.abs(data[:,3]-data[0,3])/abs(data[0,3]);charge_drift=np.abs(data[:,4]-data[0,4])/abs(data[0,4])
    omega2=ch['selected_Omega2'];unstable=omega2<0
    if unstable:
        keep=t<=cfg.get('growth_fit_T',cfg['T']);tt=t[keep];ss=signal[keep]
        def fit(freq,details=False):
            X=np.column_stack([np.ones_like(tt),np.cosh(freq*tt),np.sinh(freq*tt)])
            coef=np.linalg.lstsq(X,ss,rcond=None)[0];err=float(np.mean((X@coef-ss)**2))
            return (err,coef) if details else err
        grid=np.linspace(.0001,.12,600)
    else:
        tt=t;ss=signal
        def fit(freq,details=False):
            X=np.column_stack([np.ones_like(tt),tt,np.cos(freq*tt),np.sin(freq*tt)])
            coef=np.linalg.lstsq(X,ss,rcond=None)[0];err=float(np.mean((X@coef-ss)**2))
            return (err,coef) if details else err
        grid=np.linspace(.001,.4,1000)
    losses=np.array([fit(freq) for freq in grid]);idx=int(np.argmin(losses));bracket=(grid[max(0,idx-1)],grid[min(len(grid)-1,idx+1)])
    fitted=minimize_scalar(fit,bounds=bracket,method='bounded',options={'xatol':1e-11})
    freq=float(fitted.x);reference=float(np.sqrt(abs(omega2)))
    out['measurement']={'type':'growth_rate' if unstable else 'angular_frequency','value':freq,'linear_reference':reference,
        'relative_difference':(freq-reference)/reference,'fit_rms':float(np.sqrt(fit(freq))),
        'fit_interval':[float(tt[0]),float(tt[-1])],'search_interval':[float(grid[0]),float(grid[-1])],
        'max_relative_energy_drift':float(np.max(energy_drift)),'max_relative_Qplus_drift':float(np.max(charge_drift)),
        'final_relative_energy_drift':float(energy_drift[-1]),'final_relative_Qplus_drift':float(charge_drift[-1])}
    checkpoint();print(json.dumps({'raw_measurement':out['measurement'],'kernel_hwm_bytes':out['kernel_hwm_bytes']}),flush=True)
    if not np.all(np.isfinite(data)):raise RuntimeError('nonfinite PDE output; raw emitted first')
if __name__=='__main__':main()
