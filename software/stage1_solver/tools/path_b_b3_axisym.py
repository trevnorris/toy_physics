#!/usr/bin/env python3
"""New two-body/external-source preparations of the immutable B2 Hamiltonian.
Poloidal E, toroidal B; one initial Gauss solve, then full Maxwell evolution.
The source/test runs freeze the supplied BVP source as an external background;
they are not a live two-body Einstein evolution.
"""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import cg
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator
from path_b_b2_axisym import Lattice
from path_b_b3_common import BASE,state,profile,saved_gravity,RadialSeed,emit,clean
class PairLattice(Lattice):
 def __init__(self,cfg):
  self.cfg=cfg;h=cfg['h'];self.h=h;self.nr=int(round(cfg['R']/h));self.nz=int(round(2*cfg['Z']/h));self.R=self.nr*h;self.Z=self.nz*h/2;self.g=0.;self.v=0.;self.spatial_gradient=False;self.alpha=.01;self.row=state(cfg['bodies'][0]['state']);self.eta=self.row['eta'];nr,nz=self.nr,self.nz
  self.re=(np.arange(nr+1)+.5)*h;self.ze=(np.arange(nz+2)-nz/2-.5)*h;self.rr=self.re[:-1,None];self.zz=self.ze[None,1:-1];self.zface=(self.ze[:-1]+self.ze[1:])/2;self.rface=np.arange(1,nr+1)*h;self.vol=2*np.pi*self.rr*h*h+np.zeros_like(self.zz);self.source=None;self.qext=np.zeros_like(self.vol)
  if 'source' in cfg:
   sc=cfg['source'];row=next(x for x in saved_gravity() if x['state_id']==sc['state'] and x['kappa']==sc['kappa'] and x['R']==sc.get('R',50.));self.source=row;seed=RadialSeed(row);m=row['kappa']*row['M_ADM']/(8*np.pi);q2=row['kappa']*row['alpha']*(row['Qp_hat']-row['Qm_hat'])**2/(32*np.pi**2);R=row['R'];rhoR=(R-m+np.sqrt(R*R-2*m*R+q2))/2
   def F(r):return 1-row['kappa']*row['integral_scales']['energy']*seed.sol(np.asarray(r))[8]/(4*np.pi*np.maximum(r,1e-100))
   rr=np.geomspace(1e-5,R,3001);sol=solve_ivp(lambda r,y:[(1/np.sqrt(F(r))-1)/r],(R,rr[0]),[np.log(rhoR/R)],t_eval=rr[::-1],rtol=2e-11,atol=1e-12);rho=rr*np.exp(sol.y[0,::-1]);rin=PchipInterpolator(np.r_[0,rho],np.r_[0,rr]);B0=rr[0]/rho[0]
   def radial(rho0):
    inside=rho0<=rhoR;rad=np.where(inside,rin(np.minimum(rho0,rhoR)),rho0+m+(m*m-q2)/(4*np.maximum(rho0,1e-100)));vals=seed.sol(rad);B=np.divide(rad,rho0,out=np.full_like(rad,B0),where=rho0!=0);return rad,vals,np.exp(vals[9]),B
   self.source_radial=radial
  def metric(r,z):
   radius=np.sqrt(r*r+z*z)
   if self.source is None or not cfg['source'].get('gravity',True):return np.ones_like(radius),np.ones_like(radius)
   _,_,A,B=self.source_radial(radius);return A,B
  A,B=metric(self.rr,self.zz);self.A=A;self.B=B;self.kmatter=A/B**3/self.vol;self.vcoef=A*B**3*self.vol
  Ar,Br=metric(self.rface[:,None],self.ze[None,:]);Az,Bz=metric(self.re[:,None],self.zface[None,:]);Ap,Bp=metric(self.rface[:,None],self.zface[None,:]);fr=2*np.pi*self.rface[:,None]*h+np.zeros((1,nz+2));fz=2*np.pi*self.re[:,None]*h+np.zeros((1,nz+1));self.kr=self.alpha*Ar/Br*h/fr;self.kz=self.alpha*Az/Bz*h/fz;self.wr=(Ar*Br*fr/h)[:,1:-1];self.wz=(Az*Bz*fz/h)[:-1];self.wmag=Ap/Bp/self.alpha*2*np.pi*self.rface[:,None]/h**2
  self.u=np.ones_like(self.vol);self.pu=np.zeros_like(self.vol);self.psi=np.zeros((2,nr,nz),complex);self.p=np.zeros_like(self.psi);self.tr=np.zeros((nr,nz+2));self.tz=np.zeros((nr+1,nz+1));self.er=np.zeros_like(self.tr);self.ez=np.zeros_like(self.tz)
  for b in cfg['bodies']:
   row=state(b['state']);s=b.get('charge_sign',1);r=np.sqrt(self.rr**2+(self.zz-b['z'])**2);u,du,fp,dp,fm,dm,a,da=profile(row,r);wp,wm=row['wp'],row['wm']
   if s<0:fp,fm=fm,fp;wp,wm=wm,wp;a=-a
   self.u+=u-1
   phase=np.exp(1j*b.get('phase',0.));self.psi[0]+=phase*fp;self.psi[1]+=phase*fm
   self.p[0]+=-1j*self.vol*B**3*(wp-a)*fp*phase;self.p[1]+=-1j*self.vol*B**3*(wm+a)*fm*phase
  if self.source is not None and cfg['source'].get('electric',True):
   rad,values,As,Bs=self.source_radial(np.sqrt(self.rr**2+self.zz**2));u,du,fp,dp,fm,dm,a,da=values[:8];wp,wm=self.source['wp'],self.source['wm'];self.qext=self.vol*Bs**3*2*((wp-a)*fp*fp-(wm+a)*fm*fm)/As
  self.initial_gauss=self.initialize_pair_gauss()
  self.core_masks=[self.rr**2+self.zz**2<144.,self.rface[:,None]**2+self.zz**2<144.,self.rr**2+self.zface[None,:]**2<144.,self.rface[:,None]**2+self.ze[None,:]**2<144.,self.re[:,None]**2+self.zface[None,:]**2<144.,self.rface[:,None]**2+self.zface[None,:]**2<144.]
 def initialize_pair_gauss(self):
  q=self.charges();src=q[0]-q[1]+self.qext;wr=1/self.kr[:,1:-1];wz=1/self.kz[:-1];diag=wr+wz[:,:-1]+wz[:,1:];diag[1:]+=wr[:-1];nr,nz=self.nr,self.nz;off=np.zeros(nr*nz-1);mask=(np.arange(nr*nz-1)+1)%nz!=0;off[mask]=(-wz[:,1:-1]).ravel();mat=diags([-wr[:-1].ravel(),off,diag.ravel(),off,-wr[:-1].ravel()],[-nz,-1,0,1,nz],format='csr');ext=np.zeros((nr+1,nz+2))
  for b in self.cfg['bodies']:
   row=state(b['state']);rad=np.sqrt(self.re[:,None]**2+(self.ze[None,:]-b['z'])**2);ext+=b.get('charge_sign',1)*profile(row,rad)[6]
  if self.source is not None and self.cfg['source'].get('electric',True):
   _,vals,_,_=self.source_radial(np.sqrt(self.re[:,None]**2+self.ze[None,:]**2));ext+=vals[6]
  ext[:-1,1:-1]=0;rhs=src.copy();rhs[-1]+=wr[-1]*ext[-1,1:-1];rhs[:,0]+=wz[:,0]*ext[:-1,0];rhs[:,-1]+=wz[:,-1]*ext[:-1,-1];calls=[0]
  def cb(x):calls[0]+=1
  sol,info=cg(mat,rhs.ravel(),rtol=1e-13,atol=1e-15,M=diags(1/diag.ravel()),maxiter=18000,callback=cb);ext[:-1,1:-1]=sol.reshape(nr,nz);self.er=-(ext[1:]-ext[:-1])/self.kr;self.ez=-(ext[:,1:]-ext[:,:-1])/self.kz;res=self.div()-src
  return {'cg_info':int(info),'iterations':calls[0],'constraint_integrated_max':float(np.max(abs(res))),'constraint_density_max':float(np.max(abs(res/self.vol))),'external_Q_discrete':float(self.qext.sum()),'boundary':'sum of isolated B1 Coulomb potentials plus exact isolated BVP source potential if present; finite-domain and curved-response corrections assessed by box convergence; not an exact two-body exterior'}
 def measure(self,t):
  # Preserve the validated B2 global diagnostics, correcting the monitored Gauss
  # source only when a fixed external source is explicitly present.
  raw=super().measure(t);q=self.charges();res=self.div()-q[0]+q[1]-self.qext;raw['Gauss_integrated_max']=float(np.max(abs(res)));raw['Gauss_density_max']=float(np.max(abs(res/self.vol)));raw['Gauss_L1']=float(np.sum(abs(res)));u=self.u;ue=self.extended(u,1.);node=self.kmatter*(self.pu**2/2+np.sum(abs(self.p)**2,axis=0))+self.vcoef*((u*u-1)**2/(8*self.eta**2)+u*u*np.sum(abs(self.psi)**2,axis=0));gr=.5*self.wr*(ue[1:,1:-1]-ue[:-1,1:-1])**2;gz=.5*self.wz*(ue[:-1,1:]-ue[:-1,:-1])**2
  for si,s in enumerate([1,-1]):
   pe=self.extended(self.psi[si]);gr+=self.wr*abs(np.exp(1j*s*self.tr[:,1:-1])*pe[1:,1:-1]-pe[:-1,1:-1])**2;gz+=self.wz*abs(np.exp(1j*s*self.tz[:-1])*pe[:-1,1:]-pe[:-1,:-1])**2
  energies=[node,gr,gz,.5*self.kr*self.er**2,.5*self.kz*self.ez**2,.5*self.wmag*self.curl()**2];zpos=[self.zz,self.zz,self.zface[None,:],self.ze[None,:],self.zface[None,:],self.zface[None,:]];rpos=[self.rr,self.rface[:,None],self.rr,self.rface[:,None],self.re[:,None],self.rface[:,None]];raw['partitions']=[]
  for body in self.cfg['bodies']:
   sign=1 if body['z']>=0 else -1;mask=sign*self.zz>0;qs=q.sum(axis=0)*mask;Q=qs.sum();Z=float(np.sum(qs*self.zz)/Q);entry={'initial_z':body['z'],'charge_number':float(Q),'charge_center':Z}
   for label,terms in [('total',energies),('matter',energies[:3])]:
    E=sum(np.sum(en*(sign*z>0)) for en,z in zip(terms,zpos));Zs=sum(np.sum(en*z*(sign*z>0)) for en,z in zip(terms,zpos));entry[label+'_partition_E']=float(E);entry[label+'_partition_CoE']=float(Zs/E)
   for rad in [6.,8.,10.]:
    masks=[rr*rr+(zz-Z)**2<rad*rad for rr,zz in zip(rpos,zpos)];Ec=sum(np.sum(en*ma) for en,ma in zip(energies,masks));Zc=sum(np.sum(en*ma*zz) for en,ma,zz in zip(energies,masks,zpos));entry['core_'+str(rad)+'_E']=float(Ec);entry['core_'+str(rad)+'_CoE']=float(Zc/Ec)
   raw['partitions'].append(entry)
  return raw

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args();cfg=json.loads(Path(args.input).read_text());lat=PairLattice(cfg['lattice']);out={'base_commit':BASE,'config':cfg,'rows':[lat.measure(0.)],'initial_gauss':lat.initial_gauss,'physics_target_assertions':0,'Gauss_solves':1,'source_B2':lat.source['immutable_source'] if lat.source else None};emit(args.output,out)
 if lat.initial_gauss['cg_info']!=0:raise RuntimeError('initial Gauss numerical failure; raw retained')
 initial=Path(args.output).with_suffix('.initial.npz');lat.save_fields(initial);out['initial_fields']=str(initial);dt=cfg['dt'];steps=round(cfg['T']/dt);sample=max(1,round(cfg['sample_dt']/dt));before=lat.div()-(lat.charges()[0]-lat.charges()[1]+lat.qext);lat.kick(dt/2);after=lat.div()-(lat.charges()[0]-lat.charges()[1]+lat.qext);out['first_kick_Gauss_change']=float(np.max(abs(after-before)));emit(args.output,out)
 for j in range(steps):
  lat.drift(dt);lat.kick(dt/2 if j==steps-1 else dt)
  if (j+1)%sample==0 or j==steps-1:
   if j!=steps-1:lat.kick(-dt/2)
   row=lat.measure((j+1)*dt);out['rows'].append(row);emit(args.output,out)
   if not np.isfinite(row['H']):raise RuntimeError('nonfinite PDE state; raw retained')
   if j!=steps-1:lat.kick(dt/2)
 final=Path(args.output).with_suffix('.final.npz');lat.save_fields(final);out['final_fields']=str(final);r0=out['rows'][0];out['summary']={'max_H_relative_drift':max(abs(r['H']/r0['H']-1) for r in out['rows']),'max_Gauss_density':max(r['Gauss_density_max'] for r in out['rows']),'max_Qp_absolute_drift':max(abs(r['Qp']-r0['Qp']) for r in out['rows']),'max_Qm_absolute_drift':max(abs(r['Qm']-r0['Qm']) for r in out['rows'])};emit(args.output,out);print(json.dumps(clean(out['summary'])),flush=True)
if __name__=='__main__':main()
