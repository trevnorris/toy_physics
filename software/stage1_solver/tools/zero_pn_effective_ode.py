"""Live equilibrium-radius collective-coordinate dynamics, no retarded-tail local mass.
Constant isolated translational masses are the leading kinetic approximation.
Unexpanded static fixed-drop energy retains finite-separation source shielding.
"""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
from zero_pn_effective_m2 import pair_state


def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--initial-only',action='store_true');args=p.parse_args();cfg=json.loads(args.input.read_text());pin=Path(cfg['prediction_manifest']);declarations=json.loads(pin.read_text());rows=[]
    def emit(**r):
        rr=json.loads(json.dumps(r,default=lambda v:v.tolist() if isinstance(v,np.ndarray) else v.item()));rows.append(rr);print(json.dumps(rr),flush=True)
    rho=cfg['rho_3'];drop=cfg['delta_phi'];cs=cfg['c_s'];a=2*np.pi*rho*drop**2
    for group in declarations['groups']:
        z=group['rim_ratio'];R0=np.array([v['R'] for v in group['isolated']]);M=np.array([v['M'] for v in group['isolated']]);G=group['isolated'][0]['G_eff'];S=z*a;B=(a+S)*R0**2
        def stat(d,kind):
            if kind=='relaxed':
                st=pair_state(R0,d,z,rho,drop);R=st['R'];q=st['q'];Qprime=st['Q_derivative']
            else:
                R=R0.copy();J=np.diag(1/(4*np.pi*R));J[0,1]=J[1,0]=1/(4*np.pi*d);Ji=np.linalg.inv(J);q=Ji@np.full(2,drop);Jd=np.array([[0.,-1/(4*np.pi*d*d)],[-1/(4*np.pi*d*d),0.]]);Qprime=float((-Ji@Jd@q).sum())
            V=.5*rho*drop*q.sum()+S*R.sum()+np.sum(B/R);F=rho*q.prod()/(4*np.pi*d*d);gamma=rho*Qprime**2/(4*np.pi*cs)
            return R,q,V,F,gamma
        for d0 in cfg['pair_separations']:
            omega=np.sqrt(G*M.sum()/d0**3);duration=cfg['ode_duration_in_inverse_kepler']/omega
            for kind in ('relaxed','held'):
                R,q,V,F,gamma=stat(d0,kind);emit(test='initial_pair',rim_ratio=z,d=d0,radii_mode=kind,R=R,D=rho*q,M=M,force=F,accelerations=[F/M[0],-F/M[1]],predicted_accelerations=[G*M[1]/d0**2,-G*M[0]/d0**2],force_over_predeclared_newtonian=F/(G*M.prod()/d0**2),gamma=gamma,scope='Leading isolated kinetic term, unexpanded static energy; source shielding is physical, not integration error.')
                if args.initial_only:continue
                for protocol in ('radial','swap','curved'):
                    sign=-1 if protocol=='swap' else 1;X=np.array([[-sign*d0*M[1]/M.sum(),0],[sign*d0*M[0]/M.sum(),0]])
                    relspeed=cfg['tangential_fraction_of_circular']*omega*d0 if protocol=='curved' else 0.;vel=np.array([[0.,-relspeed*M[1]/M.sum()],[0.,relspeed*M[0]/M.sum()]])
                    y0=np.concatenate([X.ravel(),vel.ravel(),[0.]])
                    for steps in cfg['ode_steps']:
                        dt=duration/steps;y=y0.copy();trajectory=[]
                        def rhs(y):
                            x=y[:4].reshape(2,2);v=y[4:8].reshape(2,2);r=x[1]-x[0];d=np.linalg.norm(r);n=r/d;vr=float((v[1]-v[0])@n);R,q,V,F,gamma=stat(d,kind);f=(F+gamma*vr)*n
                            return np.concatenate([v.ravel(),np.array([f/M[0],-f/M[1]]).ravel(),[gamma*vr*vr]])
                        def observe(t,y):
                            x=y[:4].reshape(2,2);v=y[4:8].reshape(2,2);d=np.linalg.norm(x[1]-x[0]);R,q,V,F,gamma=stat(d,kind);T=.5*np.sum(M[:,None]*v*v);P=np.sum(M[:,None]*v,axis=0);L=np.sum(M*(x[:,0]*v[:,1]-x[:,1]*v[:,0]));acc=rhs(y)[4:8].reshape(2,2);n=(x[1]-x[0])/d
                            return dict(t=t,X=x.tolist(),velocity=v.tolist(),R=R.tolist(),D=(rho*q).tolist(),separation=d,T=T,V=V,E_rad=float(y[-1]),E_closed=T+V+y[-1],P=P.tolist(),L=float(L),acceleration=acc.tolist(),transverse_acceleration=(acc-(acc@n)[:,None]*n).tolist(),gamma=gamma)
                        trajectory.append(observe(0.,y))
                        for it in range(steps):
                            k1=rhs(y);k2=rhs(y+.5*dt*k1);k3=rhs(y+.5*dt*k2);k4=rhs(y+dt*k3);y+=dt*(k1+2*k2+2*k3+k4)/6
                            if (it+1)%max(1,steps//32)==0:trajectory.append(observe((it+1)*dt,y))
                        first=trajectory[0];last=trajectory[-1];emit(test='ode_trajectory',rim_ratio=z,d_initial=d0,radii_mode=kind,protocol=protocol,steps=steps,dt=dt,trajectory=trajectory,maximum_closed_energy_error=max(abs(r['E_closed']-first['E_closed']) for r in trajectory),energy_transfer=last['T']-first['T'],potential_change=last['V']-first['V'],radiated_energy=last['E_rad'],maximum_momentum_norm=max(float(np.linalg.norm(r['P'])) for r in trajectory),maximum_angular_momentum_error=max(abs(r['L']-first['L']) for r in trajectory))
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(dict(config=cfg,predeclaration_sha256=hashlib.sha256(pin.read_bytes()).hexdigest(),source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),rows=rows),indent=2)+'\n')
if __name__=='__main__':main()
