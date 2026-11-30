"""Live dual-history EM and freely moving Gaussian bodies on an odd rFFT grid.
All W components evolve (no longitudinal projection). RK4 integrates the same
smoothed charge/current in the field and Lorentz work. No assigned EM mass.
Zero Fourier current is retained; static uniform charge backgrounds are explicit.
"""
import argparse,json,hashlib
from pathlib import Path
import numpy as np

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();cfg=json.loads(a.input.read_text());N=cfg['N'];L=cfg['L'];V=L**3;eps=cfg['epsilon'];mu=cfg['mu'];cg=1/np.sqrt(eps*mu);qs=np.array(cfg['charges']);mass=np.array(cfg['body_masses']);sig=np.array(cfg['sigmas']);rows=[]
 def emit(**r):rows.append(r);print(json.dumps(r),flush=True)
 def save():a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps({'config':cfg,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'rows':rows},indent=2)+'\n')
 k1=2*np.pi*np.fft.fftfreq(N,d=L/N);kz=2*np.pi*np.fft.rfftfreq(N,d=L/N);kx=k1[:,None,None];ky=k1[None,:,None];kz=kz[None,None,:];k2=kx*kx+ky*ky+kz*kz;inv=np.zeros_like(k2);np.divide(1,k2,out=inv,where=k2>0);wt=np.ones((1,1,len(kz.ravel())))*2;wt[...,0]=1
 shape=k2.shape;ks=[kx,ky,kz];smear=np.exp(-.5*sig[:,None,None,None]**2*k2);norm=lambda A:float(V*np.sum(wt*np.sum(abs(A)**2,axis=0)).real)
 def kc(A):return np.stack((ky*A[2]-kz*A[1],kz*A[0]-kx*A[2],kx*A[1]-ky*A[0]))
 def dotk(A):return kx*A[0]+ky*A[1]+kz*A[2]
 def factors(X):
  phase=np.exp(-1j*(X[:,0,None,None,None]*kx+X[:,1,None,None,None]*ky+X[:,2,None,None,None]*kz));return smear*phase
 def static_fields(X,vel,boost):
  fac=factors(X);D=np.zeros((2,3)+shape,complex);H=D.copy()
  for i in range(2):
   rh=qs[i]/V*fac[i];om=sum(ks[j]*vel[i,j] for j in range(3));den=k2-om*om/cg**2;den[0,0,0]=1.;di=1/den;di[0,0,0]=0
   if boost:
    D[i]=np.stack([-1j*rh*(ks[j]-om*vel[i,j]/cg**2)*di for j in range(3)])
    vv=vel[i,:,None,None,None];H[i]=1j*rh*kc(np.broadcast_to(vv,(3,)+shape))*di
   else:D[i]=np.stack([-1j*kk*rh*inv for kk in ks])
  return D,H
 X0=np.array(cfg['positions'],float);vel0=np.array(cfg['velocities'],float);Dinit,Hinit=static_fields(X0,vel0,cfg['start']=='boosted');W=np.zeros_like(Dinit);H=Hinit.copy();sheet=Dinit.copy();X=X0.copy();vel=vel0.copy();steps=int(np.ceil(cfg['time_end']/cfg['dt']));dt=cfg['time_end']/steps
 einf=qs*qs/(8*np.pi**1.5*eps*sig);mfield=4*einf/(3*cg*cg);mdressed=mass+mfield
 emit(test='setup',name=cfg['name'],grid_N=N,L=L,dx=L/N,actual_dt=dt,max_omega_dt=float(cg*np.sqrt(k2.max())*dt),body_mass=mass.tolist(),electric_energy_open=einf.tolist(),EM_mass_open_benchmark=mfield.tolist(),c_s=cfg['c_s'],c_gamma=cg,c_w=cfg['c_w'],c=cfg['c'],uniform_charge_background=float(-qs.sum()/V),time='substrate t',longitudinal_projection=False,k_zero_current='retained, including uniform electric response to net torus current',boost_scope='steady nonzero-k translating Gaussian fields; a nonzero mean current cannot be a strictly steady periodic Maxwell solution')
 def physical(w,h,ds):return np.stack([1j*kc(w[i])+ds[i] for i in range(2)]),mu*h
 def force_parts(w,h,ds,xx,vv):
  d,b=physical(w,h,ds);fac=factors(xx);Fe=np.zeros((2,2,3));Fb=Fe.copy()
  for i in range(2):
   for j in range(2):
    eavg=np.array([np.sum(wt*np.conj(fac[i])*d[j,c]/eps).real for c in range(3)]);bavg=np.array([np.sum(wt*np.conj(fac[i])*b[j,c]).real for c in range(3)])
    Fe[i,j]=qs[i]*eavg;Fb[i,j]=qs[i]*np.cross(vv[i],bavg)
  return Fe,Fb,fac,d,b
 def rhs(w,h,ds,xx,vv):
  Fe,Fb,fac,d,b=force_parts(w,h,ds,xx,vv);hd=np.stack([-1j*kc(d[i])/(eps*mu) for i in range(2)]);jd=qs[:,None,None,None,None]/V*fac[:,None]*vv[:,:,None,None,None]
  return h,hd,-jd,vv,(Fe+Fb).sum(axis=1)/mass[:,None]
 Efirst=None;Pfirst=None;initial_sep=float(np.linalg.norm(X[1]-X[0]));diag_stride=cfg['observe_every']
 for it in range(steps+1):
  tt=it*dt
  if it%diag_stride==0 or it==steps:
   Fe,Fb,fac,d,b=force_parts(W,H,sheet,X,vel);dtot=d.sum(axis=0);btot=b.sum(axis=0);htot=H.sum(axis=0);Efield=.5*(norm(dtot)/eps+norm(btot)/mu);Tbody=float(.5*np.sum(mass[:,None]*vel**2));Etot=Efield+Tbody
   # Vector Poynting momentum, computed from the real-field Parseval identity.
   cross=np.stack((dtot[1]*np.conj(btot[2])-dtot[2]*np.conj(btot[1]),dtot[2]*np.conj(btot[0])-dtot[0]*np.conj(btot[2]),dtot[0]*np.conj(btot[1])-dtot[1]*np.conj(btot[0])))
   Pf=V*np.array([np.sum(wt*z).real for z in cross]);Pb=np.sum(mass[:,None]*vel,axis=0);Pt=Pf+Pb
   rh=(qs[:,None,None,None]/V*fac).sum(axis=0);rh[0,0,0]=0;gauss=1j*dotk(dtot)-rh;mag=1j*dotk(btot);gaussL2=float(np.sqrt(V*np.sum(wt*abs(gauss)**2)));rhoL2=float(np.sqrt(V*np.sum(wt*abs(rh)**2)));magL2=float(np.sqrt(V*np.sum(wt*abs(mag)**2)))
   longenergy=float(.5*mu*V*np.sum(wt*abs(dotk(htot))**2*inv).real)
   if Efirst is None:Efirst=Etot;Pfirst=Pt.copy()
   energyerr=Etot-Efirst;momerr=Pt-Pfirst;momentumscale=float(np.sum(mass)*cg+abs(Efirst)/cg)
   forces=(Fe+Fb).sum(axis=1);acc=forces/mass[:,None];sep=X[1]-X[0];dist=float(np.linalg.norm(sep));nh=sep/dist
   frozen=[];inst=[]
   static_now,_=static_fields(X,np.zeros_like(vel),False)
   static_initial,_=static_fields(X0,np.zeros_like(vel),False)
   for i in range(2):
    j=1-i;frozen.append(qs[i]*np.array([np.sum(wt*np.conj(fac[i])*static_initial[j,c]/eps).real for c in range(3)]));inst.append(qs[i]*np.array([np.sum(wt*np.conj(fac[i])*static_now[j,c]/eps).real for c in range(3)]))
   fca=np.array(frozen)/mdressed[:,None];ica=np.array(inst)/mdressed[:,None]
   radial=acc@nh;fr=fca@nh;ir=ica@nh
   # Finite-box Darwin magnetic field, no fitted transverse charge.
   darwin=np.zeros((2,3));steady=np.zeros_like(darwin)
   _,hsteady=static_fields(X,vel,True)
   for i in range(2):
    j=1-i;bj=1j*mu*qs[j]/V*fac[j]*kc(np.broadcast_to(vel[j,:,None,None,None],(3,)+shape))*inv
    av=np.array([np.sum(wt*np.conj(fac[i])*bj[c]).real for c in range(3)]);darwin[i]=qs[i]*np.cross(vel[i],av)
    avs=np.array([np.sum(wt*np.conj(fac[i])*mu*hsteady[j,c]).real for c in range(3)]);steady[i]=qs[i]*np.cross(vel[i],avs)
   emit(test='sample',t=tt,X=X.tolist(),velocity=vel.tolist(),separation=dist,acceleration=acc.tolist(),electric_force_by_source=Fe.tolist(),magnetic_force_by_source=Fb.tolist(),finite_box_Darwin_magnetic=darwin.tolist(),finite_box_steady_magnetic=steady.tolist(),frozen_partner_open_dressed_acceleration=fca.tolist(),instantaneous_open_dressed_acceleration=ica.tolist(),radial_over_frozen=[float(radial[i]/fr[i]) if fr[i]!=0 else None for i in range(2)],radial_over_instantaneous=[float(radial[i]/ir[i]) if ir[i]!=0 else None for i in range(2)],body_kinetic=Tbody,field_energy=Efield,total_energy=Etot,energy_error=energyerr,body_momentum=Pb.tolist(),field_momentum=Pf.tolist(),total_momentum=Pt.tolist(),momentum_error=momerr.tolist(),gauss_L2=gaussL2,gauss_relative=gaussL2/max(rhoL2,1e-300),magnetic_gauss_L2=magL2,longitudinal_W_kinetic=longenergy,uniform_E=(dtot[:,0,0,0].real/eps).tolist(),causal_partner_crossing_time=initial_sep/cg,cross_image_time=(L-initial_sep)/cg)
   failed=(not np.isfinite(Etot) or abs(energyerr)>cfg['energy_relative_stop']*max(abs(Efirst),1e-12) or np.linalg.norm(momerr)>cfg['momentum_relative_stop']*momentumscale or gaussL2>cfg['gauss_relative_stop']*max(rhoL2,1e-12))
   if failed:emit(test='stop',reason='numerical energy/momentum/Gauss/finite-state criterion',t=tt);save();raise RuntimeError('STOP: EM numerical conservation')
  if it==steps:break
  base=(W,H,sheet,X,vel);k1s=rhs(*base);k2s=rhs(*(z+.5*dt*k for z,k in zip(base,k1s)));k3s=rhs(*(z+.5*dt*k for z,k in zip(base,k2s)));k4s=rhs(*(z+dt*k for z,k in zip(base,k3s)))
  W,H,sheet,X,vel=tuple(z+dt/6*(f1+2*f2+2*f3+f4) for z,f1,f2,f3,f4 in zip(base,k1s,k2s,k3s,k4s))
  del k1s,k2s,k3s,k4s,base
 emit(test='completed',steps=steps,actual_dt=dt);save()
if __name__=='__main__':main()
