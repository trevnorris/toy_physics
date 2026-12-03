#!/usr/bin/env python3
"""Axisymmetric temporal-gauge Hamiltonian lattice of the literal parent.

Cell-centered matter; noncompact U(1) link coordinates; dual-face electric
momenta; plaquette magnetic curls. No damping or Gauss projection after t=0.
The parity-invariant A_phi=0 sector includes dynamical E_rho,E_z,B_phi.
"""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import cg
from path_b_b2_common import BASE,state,profile,emit,selection_summary,encode

class Lattice:
 def __init__(self,row,h=.2,R=24.,Z=30.,g=0.,spatial_gradient=True,boost=0.,gauss_bc='flat'):
  self.row=row;self.h=h;self.nr=int(round(R/h));self.nz=int(round(2*Z/h))
  self.R=self.nr*h;self.Z=self.nz*h/2;self.g=g;self.spatial_gradient=spatial_gradient;self.v=boost
  self.alpha=row['alpha'];self.eta=row['eta'];nr,nz=self.nr,self.nz
  if gauss_bc not in ('flat','curved_exact'):raise ValueError('unknown initial Gauss boundary option')
  self.gauss_bc=gauss_bc
  self.re=(np.arange(nr+1)+.5)*h;self.ze=(np.arange(nz+2)-nz/2-.5)*h
  self.rr=self.re[:-1,None];self.zz=self.ze[None,1:-1]
  self.zface=(self.ze[:-1]+self.ze[1:])/2
  self.rface=np.arange(1,nr+1)*h
  self.vol=2*np.pi*self.rr*h*h+np.zeros_like(self.zz)
  def metric(z):return np.exp(g*z),np.exp(-g*z) if spatial_gradient else np.ones_like(z)
  A,B=metric(self.zz);self.A=A;self.B=B
  self.kmatter=A/B**3/self.vol;self.vcoef=A*B**3*self.vol
  Ar,Br=metric(self.ze[None,:]);Az,Bz=metric(self.zface[None,:])
  facer=2*np.pi*self.rface[:,None]*h+np.zeros((1,nz+2))
  facez=2*np.pi*self.re[:,None]*h+np.zeros((1,nz+1))
  self.kr=self.alpha*Ar/Br*h/facer;self.kz=self.alpha*Az/Bz*h/facez
  self.wr=(Ar*Br*facer/h)[:,1:-1]
  self.wz=(Az*Bz*facez/h)[:-1]
  self.wmag=Az/Bz/self.alpha*2*np.pi*self.rface[:,None]/h**2
  self.tr=np.zeros((nr,nz+2));self.tz=np.zeros((nr+1,nz+1))
  self.er=np.zeros_like(self.tr);self.ez=np.zeros_like(self.tz)
  gamma=1/np.sqrt(1-boost*boost)
  r=np.sqrt(self.rr**2+gamma*gamma*self.zz**2)
  u,du,fp,dp,fm,dm,a,da=profile(row,r)
  self.u=u;self.pu=self.vol*(-gamma*boost*(gamma*self.zz/r)*du)
  self.psi=[];self.p=[]
  for f,df,w,s in [(fp,dp,row['wp'],1),(fm,dm,row['wm'],-1)]:
   phase=np.exp(1j*w*gamma*boost*self.zz)
   self.psi.append(f*phase)
   self.p.append(self.vol*phase*(-gamma*boost*(gamma*self.zz/r)*df-1j*gamma*(w-s*a)*f))
  self.psi=np.array(self.psi);self.p=np.array(self.p)
  # Boosted Lorenz-gauge slice transformed to temporal gauge by Lambda(t=0)=0.
  # The transformed D0 fields above specify the temporal-gauge initial momenta.
  rz=np.sqrt(self.re[:,None]**2+gamma**2*self.zface[None,:]**2)
  az=profile(row,rz)[6];self.tz=-h*gamma*boost*az
  rrad=np.sqrt(self.rface[:,None]**2+gamma**2*self.ze[None,:]**2)
  arprime=profile(row,rrad)[7]
  E_r=-gamma*arprime*self.rface[:,None]/rrad
  zprime=profile(row,rz)[7];E_z=-zprime*gamma*self.zface[None,:]/rz
  if boost:
   self.er=h*E_r/self.kr;self.ez=h*E_z/self.kz
  # Exactly one initial elliptic constraint solve, then purely hyperbolic dynamics.
  self.initial_gauss=self.initialize_gauss(boost)
  self.core_masks=[self.rr**2+self.zz**2<144.,
   self.rface[:,None]**2+self.zz**2<144.,self.rr**2+self.zface[None,:]**2<144.,
   self.rface[:,None]**2+self.ze[None,:]**2<144.,self.re[:,None]**2+self.zface[None,:]**2<144.,
   self.rface[:,None]**2+self.zface[None,:]**2<144.]
 def extended(self,x,vac=0.):
  y=np.full((self.nr+1,self.nz+2),vac,dtype=x.dtype);y[:-1,1:-1]=x;return y
 def div(self,er=None,ez=None):
  er=self.er if er is None else er;ez=self.ez if ez is None else ez
  out=er[:,1:-1].copy();out[1:]-=er[:-1,1:-1]
  out+=ez[:-1,1:]-ez[:-1,:-1];return out
 def charges(self):return -2*np.imag(self.psi.conj()*self.p)
 def curl(self):return self.tr[:,:-1]+self.tz[1:,:]-self.tr[:,1:]-self.tz[:-1,:]
 def initialize_gauss(self,boost):
  q=self.charges();source=q[0]-q[1];nr,nz=self.nr,self.nz
  wr=1/self.kr[:,1:-1];wz=1/self.kz[:-1,:]
  diag=wr+wz[:,:-1]+wz[:,1:];diag[1:]+=wr[:-1]
  flat=diag.ravel();rad=-wr[:-1].ravel();ax=-wz[:,1:-1]
  off=np.zeros(nr*nz-1);mask=(np.arange(nr*nz-1)+1)%nz!=0;off[mask]=ax.ravel()
  mat=diags([rad,off,flat,off,rad],[-nz,-1,0,1,nz],format='csr')
  ext=np.zeros((nr+1,nz+2))
  if not boost:
   radgrid=np.sqrt(self.re[:,None]**2+self.ze[None,:]**2)
   if self.gauss_bc=='flat':
    # Historical option retained exactly for reproducibility; old runs are not replayed.
    ext=profile(self.row,radgrid)[6]
   else:
    C=self.alpha*(self.row['Qp_hat']-self.row['Qm_hat'])/(4*np.pi)
    k=2 if self.spatial_gradient else 1
    ext=C/radgrid*np.exp(k*self.g*(self.ze[None,:]-radgrid)/2)
   ext[:-1,1:-1]=0.
   rhs=source.copy();rhs[-1]+=wr[-1]*ext[-1,1:-1]
   rhs[:,0]+=wz[:,0]*ext[:-1,0];rhs[:,-1]+=wz[:,-1]*ext[:-1,-1]
  else:rhs=source-self.div()
  calls=[0]
  def callback(x):calls[0]+=1
  sol,info=cg(mat,rhs.ravel(),rtol=2e-13,atol=2e-15,M=diags(1/flat),maxiter=12000,callback=callback)
  ext[:-1,1:-1]=sol.reshape(nr,nz)
  correction_r=-(ext[1:,:]-ext[:-1,:])/self.kr
  correction_z=-(ext[:,1:]-ext[:,:-1])/self.kz
  if boost:self.er+=correction_r;self.ez+=correction_z
  else:self.er=correction_r;self.ez=correction_z
  residual=self.div()-source
  return {'cg_info':int(info),'iterations':calls[0],'gauss_bc':self.gauss_bc,
   'exterior_C_from_B1':self.alpha*(self.row['Qp_hat']-self.row['Qm_hat'])/(4*np.pi),
   'weight_exponent_k':2 if self.spatial_gradient else 1,
   'elliptic_algebraic_residual':float(np.max(np.abs(mat@sol-rhs.ravel()))),
   'constraint_integrated_max':float(np.max(np.abs(residual))),
   'correction_electric_energy':float(.5*np.sum(self.kr*correction_r**2)+.5*np.sum(self.kz*correction_z**2)),
   'initial_electric_energy':float(.5*np.sum(self.kr*self.er**2)+.5*np.sum(self.kz*self.ez**2))}
 def kick(self,dt):
  # Potential flow: matter/gauge coordinates are frozen during the kick.
  u=self.u;ps=self.psi;abs2=np.sum(np.abs(ps)**2,axis=0)
  pu_force=-self.vcoef*(u*(u*u-1)/(2*self.eta**2)+2*u*abs2)
  p_force=-self.vcoef[None,:,:]*u[None,:,:]**2*ps
  ue=self.extended(u,1.);dr=ue[1:,1:-1]-ue[:-1,1:-1];dz=ue[:-1,1:]-ue[:-1,:-1]
  fr=self.wr*dr;fz=self.wz*dz
  pu_force+=fr;pu_force[1:]-=fr[:-1];pu_force+=fz[:,1:]-fz[:,:-1]
  for si,s in enumerate([1,-1]):
   pe=self.extended(ps[si]);Ur=np.exp(1j*s*self.tr[:,1:-1]);Uz=np.exp(1j*s*self.tz[:-1,:])
   lr=pe[:-1,1:-1];rr=pe[1:,1:-1];lz=pe[:-1,:-1];rz=pe[:-1,1:]
   fr=self.wr*(Ur*rr-lr);fr_right=self.wr*(Ur.conj()*lr-rr)
   fz_left=self.wz*(Uz*rz-lz);fz_right=self.wz*(Uz.conj()*lz-rz)
   p_force[si]+=fr;p_force[si,1:]+=fr_right[:-1]
   p_force[si]+=fz_left[:,1:]+fz_right[:,:-1]
   self.er[:,1:-1]-=dt*2*s*self.wr*np.imag(lr.conj()*Ur*rr)
   self.ez[:-1,:]-=dt*2*s*self.wz*np.imag(lz.conj()*Uz*rz)
  mag=self.wmag*self.curl()
  self.er[:,:-1]-=dt*mag;self.er[:,1:]+=dt*mag
  self.ez[1:,:]-=dt*mag;self.ez[:-1,:]+=dt*mag
  self.pu+=dt*pu_force;self.p+=dt*p_force
 def drift(self,dt):
  self.u+=dt*self.kmatter*self.pu;self.psi+=dt*self.kmatter[None,:,:]*self.p
  self.tr+=dt*self.kr*self.er;self.tz+=dt*self.kz*self.ez
 def measure(self,t):
  u=self.u;ue=self.extended(u,1.);h=self.h
  kinetic_chi=.5*self.kmatter*self.pu**2;kinetic_phi=self.kmatter*np.sum(np.abs(self.p)**2,axis=0)
  potential_chi=self.vcoef*(u*u-1)**2/(8*self.eta**2)
  potential_phi=self.vcoef*u*u*np.sum(np.abs(self.psi)**2,axis=0)
  node=kinetic_chi+kinetic_phi+potential_chi+potential_phi
  er_chi=.5*self.wr*(ue[1:,1:-1]-ue[:-1,1:-1])**2
  ez_chi=.5*self.wz*(ue[:-1,1:]-ue[:-1,:-1])**2
  er_phi=np.zeros_like(er_chi);ez_phi=np.zeros_like(ez_chi)
  Pchi=-np.sum(self.pu*(ue[:-1,2:]-ue[:-1,:-2])/(2*h));Pphi=0.;Praw=Pchi
  for j,s in enumerate([1,-1]):
   pe=self.extended(self.psi[j]);Ur=np.exp(1j*s*self.tr[:,1:-1]);Uz=np.exp(1j*s*self.tz[:-1,:])
   er_phi+=self.wr*np.abs(Ur*pe[1:,1:-1]-pe[:-1,1:-1])**2
   ez_phi+=self.wz*np.abs(Uz*pe[:-1,1:]-pe[:-1,:-1])**2
   Dz=(Uz[:,1:]*pe[:-1,2:]-Uz[:,:-1].conj()*pe[:-1,:-2])/(2*h)
   Pphi-=2*np.real(np.sum(self.p[j].conj()*Dz))
   Praw-=2*np.real(np.sum(self.p[j].conj()*(pe[:-1,2:]-pe[:-1,:-2])/(2*h)))
  er_e=.5*self.kr*self.er**2;ez_e=.5*self.kz*self.ez**2
  curl=self.curl();em_b=.5*self.wmag*curl**2
  Hchi=float(np.sum(kinetic_chi+potential_chi)+np.sum(er_chi)+np.sum(ez_chi))
  Hphi=float(np.sum(kinetic_phi+potential_phi)+np.sum(er_phi)+np.sum(ez_phi))
  Hem=float(np.sum(er_e)+np.sum(ez_e)+np.sum(em_b));H=Hchi+Hphi+Hem
  Hz=(np.sum(node*self.zz)+np.sum((er_chi+er_phi)*self.zz)+np.sum((ez_chi+ez_phi)*self.zface[None,:])
   +np.sum(er_e*self.ze[None,:])+np.sum(ez_e*self.zface[None,:])+np.sum(em_b*self.zface[None,:]))
  Pem=float(np.sum(.5*(self.er[:,:-1]+self.er[:,1:])*curl/h))
  Praw-=np.sum(self.er*np.gradient(self.tr,h,axis=1))+np.sum(self.ez*np.gradient(self.tz,h,axis=1))
  q=self.charges();gauss=self.div()-(q[0]-q[1])
  Hmatter=Hchi+Hphi
  Zmatter=np.sum(node*self.zz)+np.sum((er_chi+er_phi)*self.zz)+np.sum((ez_chi+ez_phi)*self.zface[None,:])
  Zchi=np.sum((kinetic_chi+potential_chi)*self.zz)+np.sum(er_chi*self.zz)+np.sum(ez_chi*self.zface[None,:])
  energies=[node,er_chi+er_phi,ez_chi+ez_phi,er_e,ez_e,em_b]
  positions=[self.zz,self.zz,self.zface[None,:],self.ze[None,:],self.zface[None,:],self.zface[None,:]]
  Hcore=sum(np.sum(e*m) for e,m in zip(energies,self.core_masks))
  Zcore=sum(np.sum(e*m*z) for e,m,z in zip(energies,self.core_masks,positions))
  Ezlinks=self.kz*self.ez/h;Eznode=(Ezlinks[:-1,:-1]+Ezlinks[:-1,1:])/2
  qsum=q[0]+q[1];Qsum=np.sum(qsum)
  centroid=lambda charge:float(np.sum(charge*self.zz)/np.sum(charge)) if np.sum(charge)!=0 else None
  # Local continuity is checked independently at runtime by finite kick change.
  return {'t':t,'H':H,'H_chi':Hchi,'H_Phi':Hphi,'H_EM':Hem,'z_CoE':float(Hz/H),
   'z_matter_CoE':float(Zmatter/Hmatter),'z_chi_CoE':float(Zchi/Hchi),
   'z_Phi_CoE':float((Zmatter-Zchi)/Hphi),'z_EM_CoE':float((Hz-Zmatter)/Hem) if Hem else None,
   'H_r_lt_12':float(Hcore),'z_r_lt_12_CoE':float(Zcore/Hcore),
   'z_charge_number':centroid(qsum),'z_Qp':centroid(q[0]),'z_Qm':centroid(q[1]),
   'E_z_charge_weighted':float(np.sum(qsum*Eznode)/Qsum),
   'E_z_center_pair':float(np.mean(Eznode[0,self.nz//2-1:self.nz//2+1])),
   'Pz_chi':float(Pchi),'Pz_Phi':float(Pphi),'Pz_EM':Pem,'Pz_improved':float(Pchi+Pphi+Pem),
   'Pz_canonical_raw':float(Praw),'canonical_surface_and_discretization':float(Praw-Pchi-Pphi-Pem),
   'Qp':float(np.sum(q[0])),'Qm':float(np.sum(q[1])),
   'Gauss_integrated_max':float(np.max(np.abs(gauss))),
   'Gauss_density_max':float(np.max(np.abs(gauss/self.vol))),
   'Gauss_L1':float(np.sum(np.abs(gauss))),
   'u_center':float(self.u[0,self.nz//2]),'abs_Phi_plus_center':float(abs(self.psi[0,0,self.nz//2]))}
 def save_fields(self,path):
  np.savez_compressed(path,u=self.u,pu=self.pu,psi=self.psi,p=self.p,tr=self.tr,tz=self.tz,er=self.er,ez=self.ez)

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args()
 cfg=json.loads(Path(args.input).read_text());row=state(cfg['state']);lat=Lattice(row,**cfg['lattice'])
 out={'base_commit':BASE,'config':cfg,'source_state':selection_summary(row),'initial_gauss':lat.initial_gauss,
  'rows':[],'physics_target_assertions':0,'Gauss_solves':1,
  'boundary':'Hamiltonian reflecting outer gauge boundary; matter vacuum ghosts; no damping; causal window stated separately',
  'gauge_sector':'axisymmetric poloidal electric and toroidal magnetic fields; A_phi=0 invariant parity sector'}
 out['rows'].append(lat.measure(0.));emit(args.output,out)
 if lat.initial_gauss['cg_info']!=0:raise RuntimeError('initial elliptic numerical solve did not converge; raw saved')
 initial=Path(args.output).with_suffix('.initial.npz');lat.save_fields(initial);out['initial_fields']=str(initial)
 dt=cfg['dt'];steps=int(round(cfg['T']/dt));sample=max(1,int(round(cfg.get('sample_dt',.2)/dt)))
 # Check the local discrete Gauss identity on the first potential subflow.
 before=lat.div()-(lat.charges()[0]-lat.charges()[1]);lat.kick(dt/2)
 after=lat.div()-(lat.charges()[0]-lat.charges()[1]);out['first_kick_local_Gauss_change_max']=float(np.max(np.abs(after-before)))
 for n in range(steps):
  lat.drift(dt);lat.kick(dt/2 if n==steps-1 else dt)
  # At sampled full times, undo the half kick only for measurement, then restore.
  if (n+1)%sample==0 or n==steps-1:
   if n!=steps-1:lat.kick(-dt/2)
   out['rows'].append(lat.measure((n+1)*dt));emit(args.output,out)
   raw=out['rows'][-1]
   if not np.isfinite(raw['H']):raise RuntimeError('nonfinite evolution; raw sample preserved')
   if n!=steps-1:lat.kick(dt/2)
 final=Path(args.output).with_suffix('.final.npz');lat.save_fields(final);out['final_fields']=str(final)
 rows=out['rows'];tt=np.array([x['t'] for x in rows]);zz=np.array([x['z_CoE'] for x in rows]);coeff=np.polynomial.polynomial.polyfit(tt,zz,2)
 H0=rows[0]['H'];q0=rows[0]['Qp'];qm0=rows[0]['Qm']
 out['summary']={'quadratic_CoE_coefficients':coeff,'fitted_acceleration':2*coeff[2],
  'fitted_velocity':float(np.polyfit(tt,zz,1)[0]),
  'max_H_relative_drift':max(abs(x['H']/H0-1) for x in rows),
  'max_Qp_relative_drift':max(abs(x['Qp']/q0-1) for x in rows),
  'max_Qm_relative_drift':max(abs(x['Qm']/qm0-1) for x in rows) if qm0 else None,
  'max_Qm_absolute_drift':max(abs(x['Qm']-qm0) for x in rows),
  'max_Gauss_density':max(x['Gauss_density_max'] for x in rows),
  'max_Gauss_integrated':max(x['Gauss_integrated_max'] for x in rows)}
 # Report ratios as observations, never as constraints on the trajectory.
 if lat.g:out['summary']['a_over_minus_g']=2*coeff[2]/(-lat.g)
 vel=out['summary']['fitted_velocity']
 if lat.v:
  out['summary']['vCoE_over_v_init']=vel/lat.v
  out['summary']['P_over_gamma_vCoE_Erest']=float(np.mean([x['Pz_improved'] for x in rows]))/(vel/np.sqrt(1-vel*vel)*row['E_hat'])
  out['summary']['Praw_over_gamma_vCoE_Erest']=float(np.mean([x['Pz_canonical_raw'] for x in rows]))/(vel/np.sqrt(1-vel*vel)*row['E_hat'])
 emit(args.output,out);print(json.dumps(out['summary'],default=encode),flush=True)
if __name__=='__main__':main()
