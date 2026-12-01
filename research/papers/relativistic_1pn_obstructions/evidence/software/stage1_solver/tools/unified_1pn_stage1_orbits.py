"""Live Hamiltonian 1PN two-body controls and finite elastic ringing toy."""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from unified_1pn_models import coefficients,canonical_functions

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);ar=ap.parse_args();cfg=json.loads(ar.input.read_text());rows=[]
 def emit(test,**kw):
  row={'test':test,**kw};rows.append(row);print(json.dumps(row),flush=True)
 H,rhs,acc=canonical_functions();m1,m2=cfg['masses'];M=m1+m2;mu=m1*m2/M;G=cfg['G'];cr=cfg['c'];aa=cfg['semimajor'];ecc=cfg['ecc'];rp=aa*(1-ecc);vt=np.sqrt(G*M*(1+ecc)/(aa*(1-ecc)));period=2*np.pi*np.sqrt(aa**3/(G*M));r0=np.array([rp,0.,0.])
 def params(kind,kappa,f,cs,boost,rvec,vel):
  co=coefficients(kind,kappa,f,cs);av,bv,cv,dv=co;w=np.asarray(boost);v1=w+m2/M*vel;v2=w-m1/M*vel;rn=np.linalg.norm(rvec);n=rvec/rn;pot=G*m1*m2/rn
  p1=m1*v1*(1+v1@v1/(2*cr**2))+pot/cr**2*(2*av*v1+bv*v2+cv*n*(n@v2))
  p2=m2*v2*(1+v2@v2/(2*cr**2))+pot/cr**2*(2*av*v2+bv*v1+cv*n*(n@v1))
  return np.r_[p1+p2,m1,m2,G,cr,co],p1
 for case in cfg['cases']:
  par,p1=params(case['kind'],case.get('kappa',-1),case.get('f',0),case.get('cs_over_c',1),case['boost'],r0,np.array([0,vt,0]))
  P=par[:3];y0=np.r_[r0,p1,-m1/M*r0];J0=np.cross(y0[:3],y0[3:6])+np.cross(y0[6:],P);E0=float(H(y0[:6],par));Jscale=np.linalg.norm(J0)
  def fun(t,y):return np.asarray(rhs(y[:6],par),float).ravel()
  def pericenter(t,y):return float(y[:3]@fun(t,y)[:3])
  pericenter.direction=1
  for refine in [1,2]:
   end=cfg['orbits']*period;maxstep=period/(cfg['steps_per_orbit']*refine)
   sol=solve_ivp(fun,[0,end],y0,method='DOP853',rtol=cfg['rtol']/refine**2,atol=cfg['atol']/refine**2,max_step=maxstep,events=pericenter,dense_output=True)
   ts=np.linspace(0,end,cfg['samples']);ys=sol.sol(ts).T
   energy=np.array([H(y[:6],par) for y in ys]);ang=np.array([np.cross(y[:3],y[3:6])+np.cross(y[6:],P) for y in ys]);ee=float(np.max(np.abs(energy-E0))/abs(E0));je=float(np.max(np.linalg.norm(ang-J0,axis=1))/Jscale)
   ev=sol.y_events[0];et=sol.t_events[0];mask=et>period*.1;ev=ev[mask];et=et[mask]
   angles=np.unwrap(np.arctan2(ev[:,1],ev[:,0]));drifts=np.diff(angles)
   en=[]
   for y in ev:
    rv=y[:3];v=fun(0,y)[:3];evec=np.cross(v,np.cross(rv,v))/(G*M)-rv/np.linalg.norm(rv);en.append(evec)
   en=np.asarray(en);slope=(en[-1]-en[0])/(et[-1]-et[0]) if len(en)>1 else np.full(3,np.nan)
   ein=np.linalg.norm(en,axis=1)
   gr=6*np.pi*G*M/(aa*(1-ecc**2)*cr**2)
   emit('orbit',name=case['name'],refinement=refine,kind=case['kind'],kappa=case.get('kappa'),f=case.get('f'),boost=case['boost'],canonical_P=P.tolist(),energy_initial=E0,
        pericenter_times=et.tolist(),pericenter_angles=angles.tolist(),apsidal_steps=drifts.tolist(),mean_perihelion=float(np.mean(drifts)),GR_reference=gr,ratio=float(np.mean(drifts)/gr),
        eccentricity_pericenter=ein.tolist(),eccentricity_vector_drift_per_time=slope.tolist(),energy_relative_error=ee,angular_relative_error=je,solver_success=bool(sol.success),message=sol.message,nfev=sol.nfev,
        samples={'t':ts[::4].tolist(),'r':ys[::4,:3].tolist()},scope='Exact Hamiltonian flow of the declared 1PN-truncated canonical model; omitted 2PN terms can shift finite-strength apsidal comparisons. Boosts are substrate-frame coordinate initial data, not a full Lorentz-transformed observation.')
   ar.output.write_text(json.dumps({'config':cfg,'rows':rows},indent=2)+'\n')
   if not sol.success or ee>cfg['conservation_limit'] or je>cfg['conservation_limit']:raise RuntimeError('ODE numerical validity stop after raw emission')
 # Fixed-coordinate initial-force probes; no inference of a full metric PPN theory.
 for kap in cfg['kappa_scan']:
  for cs in [1.,cfg['cs_control']]:
   rvec=np.array([aa,0.,0.]);basepar,basep=params('S2',kap,0,cs,[0,0,0],rvec,np.zeros(3));baseacc=np.asarray(acc(np.r_[rvec,basep],basepar),float).ravel()
   for ori,w in [('parallel',[cfg['w'],0,0]),('perpendicular',[0,cfg['w'],0])]:
    par,pp=params('S2',kap,0,cs,w,rvec,np.zeros(3));avec=np.asarray(acc(np.r_[rvec,pp],par),float).ravel();delta=(avec[0]/baseacc[0]-1)
    emit('boost_force_probe',kappa=kap,cs_over_c=cs,orientation=ori,acceleration=avec.tolist(),rest_acceleration=baseacc.tolist(),delta_G_over_G_coordinate=float(delta),delta_div_w2=float(delta/(cfg['w']/cr)**2),scope='Direct initial relative acceleration at common coordinate separation/velocity; no claim these are alpha1 or alpha2. Relativistic coordinate effects require S1/control subtraction.')
 # Two equal masses, impulse fixed, omega=c_w/L_th. External force on one end.
 L=cfg['throat_length'];cw=cfg['c_w'];omega=cw/L;red=.25;imp=cfg['push_delta_v']
 for ratio in cfg['push_durations']:
  T=ratio/omega;a0=2*imp/T;end=T+10*2*np.pi/omega
  def fr(t,y):
   X,V,q,vq,work=y;force=a0*np.sin(np.pi*t/T)**2 if t<T else 0.
   return [V,force,vq,-omega**2*q-2*force,force*(V-vq/2)]
  so=solve_ivp(fr,[0,end],[0]*5,method='DOP853',rtol=1e-12,atol=1e-15,max_step=min(T,2*np.pi/omega)/128,dense_output=True)
  tt=np.linspace(0,end,2000);yy=so.sol(tt);Er=.5*red*(yy[3]**2+omega**2*yy[2]**2);Et=.5*yy[1]**2+Er;res=np.max(np.abs(Et-yy[4]));scale=max(np.max(Et),1e-30)
  emit('ringing',T_over_crossing=ratio,c_w=cw,throat_length=L,peak_compression=float(-np.min(yy[2])),ring_energy=float(Er[-1]),COM_velocity=float(yy[1,-1]),energy_work_relative_error=float(res/scale),delta_mass_if_relativistic_closed_completion=float(Er[-1]/cr**2),scope='Newtonian elastic toy measures stored energy, not relativistic inertial mass. DeltaM=DeltaE/c^2 requires the declared closed relativistic stress completion; no independent mass measurement claimed.')
  if not so.success or res/scale>cfg['conservation_limit']:raise RuntimeError('Ringing conservation stop after raw emission')
 out={'base_commit':cfg['base_commit'],'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'dependency_sha256':{'unified_1pn_models.py':hashlib.sha256(Path(__file__).with_name('unified_1pn_models.py').read_bytes()).hexdigest()},'input_sha256':hashlib.sha256(ar.input.read_bytes()).hexdigest(),'config':cfg,'rows':rows};ar.output.write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
