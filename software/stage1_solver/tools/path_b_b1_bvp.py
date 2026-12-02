#!/usr/bin/env python3
"""Path B stationary spherical collocation. Literal action; no target-value guards."""
import argparse, json, resource, hashlib
from pathlib import Path
import numpy as np
from scipy.integrate import solve_bvp, simpson
from scipy.optimize import brentq

def encode(x):
    if isinstance(x, np.ndarray): return x.tolist()
    if isinstance(x, np.generic): return x.item()
    raise TypeError(type(x).__name__)

def ode(r,y,p,eta,alpha,wp,wm):
    u,du,fp,dp,fm,dm,a,da=y
    if len(p): wm=p[0]
    vp,vm=wp-a,wm+a
    return np.array([du,u*(u*u-1)/(2*eta*eta)+2*u*(fp*fp+fm*fm),
        dp,(u*u-vp*vp)*fp,dm,(u*u-vm*vm)*fm,
        da,-2*alpha*(vp*fp*fp-vm*fm*fm)])

def solve(eta,alpha,wp,wm=None,R=70.,tol=2e-9,previous=None,ratio=None,kind='neutral',fixed_f0=None,free=None):
    wm=wp if wm is None else wm
    def pars(p):
        return (p[0] if free=='alpha' else alpha,p[0] if free=='wp' else wp,p[0] if ratio is not None else wm)
    def fun(r,y,p=()):
        al,wpl,wml=pars(p)
        return ode(r,y,[],eta,al,wpl,wml)
    def bc(left,right,p=()):
        al,wplus,wminus=pars(p)
        u,du,fp,dp,fm,dm,a,da=right
        kp,km=np.sqrt(1-wplus**2),np.sqrt(1-wminus**2)
        C=R*a
        result=[left[1],left[3],left[5],left[7],
            du+(1/eta+1/R)*(u-1),dp+(kp+(1+wplus*C/kp)/R)*fp,
            dm+(km+(1-wminus*C/km)/R)*fm,R*da+a]
        if ratio is not None: result.append(left[4]-ratio*left[2])
        if fixed_f0 is not None: result.append(left[2]-fixed_f0)
        return np.array(result)
    r=np.linspace(0,R,1001)
    if previous is not None:
        oldr=np.asarray(previous['r']); oldy=np.asarray(previous['y'])
        y=np.array([np.interp(r,oldr,v) for v in oldy])
        if kind=='charged' and np.max(np.abs(y[4]))>1e-10:
            scale=np.sqrt(1+(y[4,0]/y[2,0])**2)
            y[2:4]*=scale; y[4:6]=0
        if ratio is not None and np.max(np.abs(y[4]))<1e-10:
            y[4]=ratio*y[2]; y[5]=ratio*y[3]
            y[2:4]/=np.sqrt(1+ratio**2); y[4:6]/=np.sqrt(1+ratio**2)
    else:
        radius=3.5/wp; width=eta
        u=(1+np.tanh((r-radius)/width))/2
        f=(1.4/wp)*np.exp(-(r/(.7*radius))**2)
        y=np.array([u,np.gradient(u,r),f,np.gradient(f,r),r*0,r*0,r*0,r*0])
        if kind=='neutral': y[2:4]/=np.sqrt(2); y[4:6]=y[2:4]
    S=np.diag([0,-2,0,-2,0,-2,0,-2])
    p0=[wm] if ratio is not None else ([previous[free] if previous is not None else (alpha if free=='alpha' else wp)] if free else None)
    sol=solve_bvp(fun,bc,r,y,p=p0,S=S,tol=tol,max_nodes=50000)
    if ratio is not None: wm=float(sol.p[0])
    if free=='alpha': alpha=float(sol.p[0])
    if free=='wp': wp=float(sol.p[0])
    return measure(sol,eta,alpha,wp,wm,R,tol,kind)

def measure(sol,eta,alpha,wp,wm,R,tol,kind):
    rr=np.linspace(0,R,max(10001,int(R*250)+1)); yy=sol.sol(rr)
    u,du,fp,dp,fm,dm,a,da=yy; vp,vm=wp-a,wm+a
    integ=lambda v:float(4*np.pi*simpson(rr*rr*v,x=rr))
    qp,qm=integ(2*vp*fp**2),integ(2*vm*fm**2); q=qp+qm; net=qp-qm
    G=integ(.5*du**2+dp**2+dm**2)
    V=integ((u*u-1)**2/(8*eta**2)+u*u*(fp*fp+fm*fm))
    K=integ(vp*vp*fp*fp+vm*vm*fm*fm)
    Eb=integ(da*da/(2*alpha)) if alpha else 0.
    Et=alpha*net*net/(8*np.pi*R)
    E=G+V+K+Eb+Et
    trace=-.5*du*du-dp*dp-dm*dm-3*((u*u-1)**2/(8*eta**2)+u*u*(fp*fp+fm*fm))+3*(vp*vp*fp*fp+vm*vm*fm*fm)
    trr=.5*du*du+dp*dp+dm*dm-(u*u-1)**2/(8*eta**2)-u*u*(fp*fp+fm*fm)+vp*vp*fp*fp+vm*vm*fm*fm
    if alpha: trace+=da*da/(2*alpha); trr-=da*da/(2*alpha)
    # Independent local stress differentiation, excluding the coordinate origin.
    ss=ode(rr,yy,[],eta,alpha,wp,wm)
    for j in [1,3,5,7]: ss[j,1:]-=2*yy[j,1:]/rr[1:]
    upr,fpr,fmr,apr=ss[1],ss[3],ss[5],ss[7]
    trrp=du*upr+2*dp*fpr+2*dm*fmr-u*(u*u-1)*du/(2*eta**2)-2*u*du*(fp*fp+fm*fm)-2*u*u*(fp*dp+fm*dm)+2*vp*vp*fp*dp+2*vm*vm*fm*dm-2*vp*da*fp*fp+2*vm*da*fm*fm
    if alpha: trrp-=da*apr/alpha
    pperp=trr-du*du-2*dp*dp-2*dm*dm+(da*da/alpha if alpha else 0)
    local=trrp[1:]+2*(trr[1:]-pperp[1:])/rr[1:]
    crossings=np.where((u[:-1]-.5)*(u[1:]-.5)<0)[0]
    wall=float(brentq(lambda x:sol.sol(x)[0]-.5,rr[crossings[0]],rr[crossings[0]+1])) if len(crossings) else None
    rms=float(np.sqrt(integ(rr**2*(2*vp*fp*fp+2*vm*fm*fm))/q)) if q>0 else None
    # The matter BC is asymptotic, not an exact nonlinear exterior solution.
    # Report boundary amplitudes and explicit stress surface without telescoping.
    row={'eta':eta,'alpha':alpha,'wp':wp,'wm':wm,'R':R,'kind':kind,'status':int(sol.status),
        'message':sol.message,'nodes':len(sol.x),'max_collocation_residual':float(np.max(sol.rms_residuals)),
        'u0':u[0],'fp0':fp[0],'fm0':fm[0],'a0':a[0],'Qp_hat':qp,'Qm_hat':qm,'Q_hat':q,
        'E_hat':E,'E_over_Q_hat':E/q if q else None,'R_rms':rms,'R_wall':wall,
        'I_grad':G,'I_pot':V,'I_kin':K,'I_E_box':Eb,'I_E_tail':Et,'I_E_full':Eb+Et,
        'f_EM':(Eb+Et)/E,'virial_without_tail':-G+Eb-3*V+3*K,'virial_full':-G+Eb+Et-3*V+3*K,
        'virial_relative':(-G+Eb+Et-3*V+3*K)/E,
        'gauss_flux_ratio':-4*np.pi*R*R*da[-1]/(alpha*net) if alpha and net else None,
        'gauss_volume_integral':alpha*net,'gauss_boundary_flux':-4*np.pi*R*R*da[-1],
        'a_robin_residual':R*da[-1]+a[-1],
        'trace_box_direct':integ(trace),'surface_stress':float(4*np.pi*R**3*trr[-1]),
        'local_stress_divergence_max':float(np.max(np.abs(local))),
        'legendre_residual':E-wp*qp-wm*qm+(K-G-V+Eb+Et),
        'boundary':yy[:,-1], 'r':sol.x,'y':sol.y,'tol':tol}
    return row

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--input',required=True,type=Path); ap.add_argument('--output',required=True,type=Path); ar=ap.parse_args()
    cfg=json.loads(ar.input.read_text()); out={'base_commit':cfg['base_commit'],'rows':[]}
    previous=None
    if cfg.get('seed_file'):
        saved=json.loads(Path(cfg['seed_file']).read_text()); previous=saved['rows'][cfg.get('seed_index',-1)]
    for request in cfg['states']:
        if request.pop('reset_seed',False): previous=None
        row=solve(previous=previous,**request)
        out['rows'].append(row); out['kernel_hwm_bytes']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024
        ar.output.parent.mkdir(parents=True,exist_ok=True); ar.output.write_text(json.dumps(out,default=encode,indent=2)+'\n')
        print(json.dumps({k:v for k,v in row.items() if k not in ('r','y')},default=encode),flush=True)
        # Numerical validity only, after complete raw emission; no physical target assertions.
        if row['status']!=0: raise RuntimeError('collocation did not converge; raw state preserved')
        if not np.isfinite(row['E_hat']): raise RuntimeError('nonfinite integral')
        previous=row
        if cfg.get('stop_after_return_to_wp') and row['wp']>cfg['stop_after_return_to_wp']:
            out['continuation_stop']='returned to specified upper frequency after continuation'; break
    print(json.dumps({'completion':True,'kernel_hwm_bytes':out['kernel_hwm_bytes']}),flush=True)
if __name__=='__main__': main()
