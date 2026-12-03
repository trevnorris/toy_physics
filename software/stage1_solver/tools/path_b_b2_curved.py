#!/usr/bin/env python3
"""Literal covariant constant-metric and self-gravitating radial BVPs.

Charge integrals are unknown fields; occupied frequencies are eigenparameters.
No flat B1 solve is executed. All seeds are immutable saved B1 profiles.
"""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_bvp,simpson,cumulative_trapezoid,solve_ivp
from scipy.optimize import brentq
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from path_b_b2_common import BASE,state,profile,emit,selection_summary,encode

class Problem:
 def __init__(self,row,mode='gravity',A=1.,B=1.,kappa=0.,R=50.,charge_scale=1.,fixed_frequency=False):
  self.row=row;self.mode=mode;self.A=A;self.B=B;self.k=kappa;self.R=R
  self.eta=row['eta'];self.alpha=row['alpha'];self.es=row['E_hat'];self.qs=row['Q_hat']
  self.targets=np.array([row['Qp_hat'],row['Qm_hat']])*charge_scale
  self.occupied=[0] if row['kind']=='charged' else [0,1]
  self.fixed_frequency=fixed_frequency;self.npar=0 if fixed_frequency else len(self.occupied)
  self.n=13 if mode=='gravity' else 10
  self.qinds=[10,11] if mode=='gravity' else [8,9]
  self.S=np.zeros((self.n,self.n));self.S[[1,3,5,7],[1,3,5,7]]=-2
 def freqs(self,p):
  if self.fixed_frequency:return self.row['wp'],self.row['wm']
  return p[0],p[1] if len(self.occupied)==2 else self.row['wm']
 def densities(self,r,y,p):
  u,du,fp,dp,fm,dm,a,da=y[:8];wp,wm=self.freqs(p);vp=wp-a;vm=wm+a
  if self.mode=='gravity':
   ri=np.zeros_like(r);np.divide(1.,r,out=ri,where=r!=0)
   F=1-self.k*self.es*y[8]*ri/(4*np.pi);nu=y[9];N=np.exp(nu)
  else:F=0*r+1/self.B**2;N=0*r+self.A
  grad=.5*du*du+dp*dp+dm*dm;pot=(u*u-1)**2/(8*self.eta**2)+u*u*(fp*fp+fm*fm)
  kin=(vp*vp*fp*fp+vm*vm*fm*fm)/N**2;em=F*da*da/(2*self.alpha*N**2)
  rho=F*grad+pot+kin+em;pr=F*grad-pot+kin-em;pt=-F*grad-pot+kin+em
  return F,N,vp,vm,grad,pot,kin,em,rho,pr,pt
 def rhs(self,r,y,p,singular=False):
  u,du,fp,dp,fm,dm,a,da=y[:8]
  F,N,vp,vm,G,V,K,EM,rho,pr,pt=self.densities(r,y,p)
  qsrc=np.array([8*np.pi*r*r*vp*fp*fp,8*np.pi*r*r*vm*fm*fm])
  if self.mode=='gravity':
   ri=np.zeros_like(r);np.divide(1.,r,out=ri,where=r!=0)
   mp=4*np.pi*r*r*rho;mass=self.es*y[8]
   nup=self.k*(mass+4*np.pi*r**3*pr)*ri**2/(8*np.pi*F)
   lamp=self.k*(r*mp-mass)*ri**2/(8*np.pi*F)
   qsrc=qsrc/(N*np.sqrt(F))/self.qs
  else:
   nup=lamp=0*r;qsrc=qsrc*self.B**3/self.A/self.qs
  srcu=(u*(u*u-1)/(2*self.eta**2)+2*u*(fp*fp+fm*fm))/F
  srcp=(u*u-(vp/N)**2)*fp/F;srcm=(u*u-(vm/N)**2)*fm/F
  srca=-2*self.alpha*(vp*fp*fp-vm*fm*fm)/F
  out=[du,srcu-(nup-lamp)*du,dp,srcp-(nup-lamp)*dp,dm,srcm-(nup-lamp)*dm,da,srca+(nup+lamp)*da]
  if self.mode=='gravity':out.extend([mp/self.es,nup,*qsrc,4*np.pi*r*r*N/np.sqrt(F)*(rho+pr+2*pt)/self.es])
  else:out.extend(qsrc)
  out=np.asarray(out)
  if singular:
   pos=r!=0
   for j in [1,3,5,7]:
    out[j,pos]-=2*y[j,pos]/r[pos];out[j,~pos]/=3
  return out
 def bc(self,left,right,p):
  wp,wm=self.freqs(p);R=self.R;u,du,fp,dp,fm,dm,a,da=right[:8]
  if self.mode=='gravity':
   F=1-self.k*self.es*right[8]/(4*np.pi*R);Ainf=1.;Binf=1.
  else:F=1/self.B**2;Ainf=self.A;Binf=self.B
  kp=Binf*np.sqrt(1-(wp/Ainf)**2);km=Binf*np.sqrt(1-(wm/Ainf)**2)
  # Leading Coulomb-corrected asymptotic conditions. Residual boundary fields
  # and independent boxes, not these approximations, certify truncation error.
  C=R*a;cp=Binf**2*wp*C/Ainf**2/kp;cm=-Binf**2*wm*C/Ainf**2/km
  residual=[left[j] for j in [1,3,5,7]]+[left[j] for j in self.qinds]
  if self.mode=='gravity':residual.extend([left[8],left[12]])
  residual.extend([du+(Binf/self.eta+1/R)*(u-1),dp+(kp+(1+cp)/R)*fp,
   dm+(km+(1+cm)/R)*fm,R*da+a])
  if self.mode=='gravity':residual.append(right[9]-.5*np.log(F))
  if not self.fixed_frequency:
   residual.extend([right[self.qinds[j]]-self.targets[j]/self.qs for j in self.occupied])
  return np.asarray(residual)
 def guess(self,r):
  yy=profile(self.row,r);u,du,fp,dp,fm,dm,a,da=yy;wp=self.row['wp'];wm=self.row['wm']
  integ=lambda x:cumulative_trapezoid(4*np.pi*r*r*x,r,initial=0)
  qp=integ(2*(wp-a)*fp*fp)/self.qs;qm=integ(2*(wm+a)*fm*fm)/self.qs
  if self.mode=='gravity':
   G=.5*du*du+dp*dp+dm*dm;V=(u*u-1)**2/(8*self.eta**2)+u*u*(fp*fp+fm*fm)
   K=(wp-a)**2*fp*fp+(wm+a)**2*fm*fm;EM=da*da/(2*self.alpha)
   mass=integ(G+V+K+EM);kom=integ(4*K-2*V+2*EM)
   ri=np.zeros_like(r);np.divide(1.,r,out=ri,where=r!=0)
   nu=-self.k*mass*ri/(8*np.pi)
   return np.vstack([yy,mass/self.es,nu,qp,qm,kom/self.es])
  return np.vstack([yy,qp,qm])
 def solve(self,tol=2e-9,seed=None):
  r=np.linspace(0,self.R,1001);y=self.guess(r) if seed is None else seed.sol(r)
  p=np.array([self.row['wp'],self.row['wm']])[self.occupied] if self.npar else None
  sol=solve_bvp(lambda r,y,p=():self.rhs(r,y,p),lambda l,z,p=():self.bc(l,z,p),r,y,p=p,S=self.S,tol=tol,max_nodes=25000)
  return sol
 def measure(self,sol):
  r=np.linspace(0,self.R,16001);y=sol.sol(r);p=sol.p if sol.p is not None else []
  u,du,fp,dp,fm,dm,a,da=y[:8];F,N,vp,vm,G,V,K,EM,rho,pr,pt=self.densities(r,y,p)
  integ=lambda x:float(4*np.pi*simpson(r*r*x,x=r))
  if self.mode=='gravity':measure=N/np.sqrt(F);qmetric=1/(N*np.sqrt(F))
  else:measure=0*r+self.A*self.B**3;qmetric=0*r+self.B**3/self.A
  qp=integ(qmetric*2*vp*fp*fp);qm=integ(qmetric*2*vm*fm*fm);net=qp-qm
  D=self.alpha*net*net/(8*np.pi);tail=D/self.R
  energy=[integ(measure*F*G),integ(measure*V),integ(measure*K),integ(measure*EM)]
  if self.mode=='uniform':tail*=self.A/self.B
  wall=None;cross=np.flatnonzero((u[:-1]-.5)*(u[1:]-.5)<0)
  if len(cross):wall=float(brentq(lambda z:sol.sol(z)[0]-.5,r[cross[0]],r[cross[0]+1]))
  rms=float(np.sqrt(integ(qmetric*r*r*2*(vp*fp*fp+vm*fm*fm))/(qp+qm)))
  out={'mode':self.mode,'state_id':self.row['state_id'],'eta':self.eta,'alpha':self.alpha,
   'A':self.A,'B':self.B,'kappa':self.k,'R':self.R,'fixed_frequency_ablation':self.fixed_frequency,
   'Q_targets':self.targets,'Qp_hat':qp,'Qm_hat':qm,'wp':float(self.freqs(p)[0]),'wm':float(self.freqs(p)[1]),
   'status':int(sol.status),'nodes':len(sol.x),'max_collocation_residual':float(np.max(sol.rms_residuals)),
   'max_boundary_residual':float(np.max(np.abs(self.bc(y[:,0],y[:,-1],p)))),
   'u0':float(u[0]),'fp0':float(fp[0]),'fm0':float(fm[0]),'a0':float(a[0]),
   'I_grad':energy[0],'I_pot':energy[1],'I_kin':energy[2],'I_E_box':energy[3],
   'coordinate_EM_tail':tail,'E_coordinate_matter':sum(energy)+tail,
   'f_EM_coordinate':(energy[3]+tail)/(sum(energy)+tail),'R_rms':rms,'R_wall':wall,
   'boundary_fields':y[:8,-1],'boundary_radial_pressure':float(pr[-1]),
   'tail_stress_surface':float(4*np.pi*self.R**3*pr[-1]),
   'r':sol.x,'y_scaled':sol.y,'integral_scales':{'energy':self.es,'charge':self.qs},'p':p}
  out['gauss_flux']=-4*np.pi*self.R**2*da[-1]*(np.sqrt(F[-1])/N[-1] if self.mode=='gravity' else self.B/self.A)/self.alpha
  out['gauss_volume']=net
  if self.mode=='gravity':
   mR=float(y[8,-1]*self.es);kR=float(y[12,-1]*self.es);M=mR+D/self.R
   ks=float(N[-1]/np.sqrt(F[-1])*(mR+4*np.pi*self.R**3*pr[-1]))
   out.update({'m_R':mR,'Komar_R_volume':kR,'Komar_R_surface':ks,'ADM_tail':D/self.R,
    'Komar_tail':2*D/self.R,'M_ADM':M,'M_Komar':kR+2*D/self.R,
    'Komar_over_ADM':(kR+2*D/self.R)/M,'ADM_over_Eflat':M/self.es,
    'binding_slope':(M/self.es-1)/self.k,'minimum_F':float(np.min(F)),
    'center_lapse':float(N[0]),'exterior':self.exterior(mR,y[9,-1],a[-1],da[-1],net,M)})
  else:
   out.update({'E_over_A_Eflat':(sum(energy)+tail)/(self.A*self.es),
    'R_over_Rflat_div_B':rms/(self.row['R_rms']/self.B),
    'f_EM_minus_flat':out['f_EM_coordinate']-self.row['f_EM'],
    'wp_over_A_wpflat':out['wp']/(self.A*self.row['wp'])})
  return out
 def exterior(self,mR,nuR,aR,daR,net,M):
  k=self.k;al=self.alpha
  def rhs(r,y):
   m,nu,a,da=y;F=1-k*m/(4*np.pi*r);EM=F*np.exp(-2*nu)*da*da/(2*al)
   mp=4*np.pi*r*r*EM;nup=k*(m-4*np.pi*r**3*EM)/(8*np.pi*r*r*F)
   lp=k*(r*mp-m)/(8*np.pi*r*r*F)
   return [mp,nup,da,(-2/r+nup+lp)*da]
  rr=np.linspace(self.R,6*self.R,61)
  sol=solve_ivp(rhs,(self.R,6*self.R),[mR,nuR,aR,daR],t_eval=rr,rtol=3e-12,atol=2e-13)
  F=1-k*sol.y[0]/(4*np.pi*rr)
  fit=np.linalg.lstsq(np.column_stack([1/rr,1/rr**2]),F-1,rcond=None)[0]
  return {'r':rr,'m':sol.y[0],'nu':sol.y[1],'a':sol.y[2],'F':F,
   'fitted_M':-fit[0]*4*np.pi/k,'fitted_Qnet_squared':fit[1]*32*np.pi**2/(al*k),
   'M_input':M,'Qnet_input':net,'lapse_squared_minus_F_max':float(np.max(np.abs(np.exp(2*sol.y[1])-F))),
   'a_minus_C_over_r_max':float(np.max(np.abs(sol.y[2]-al*net/(4*np.pi*rr))))}

def independent_trapezoid(prob,sol,N):
 """Independent two-point finite-difference Newton; complex-step sparse Jacobian."""
 r=np.linspace(0,prob.R,N+1);h=prob.R/N;d=prob.n+prob.npar
 x=np.vstack([sol.sol(r),np.tile(sol.p[:,None],(1,N+1))]).T
 def rhs(xx):
  yy=xx[:,:prob.n].T;pp=xx[:,prob.n:].T
  return np.vstack([prob.rhs(r,yy,pp,singular=True),np.zeros((prob.npar,N+1),dtype=xx.dtype)]).T
 def bc(xx):return prob.bc(xx[0,:prob.n],xx[-1,:prob.n],xx[-1,prob.n:])
 def res(xx):
  f=rhs(xx);return np.r_[(xx[1:]-xx[:-1]-h*(f[1:]+f[:-1])/2).ravel(),bc(xx)]
 hist=[]
 for it in range(18):
  raw=res(x);norm=float(np.max(np.abs(raw)));hist.append(norm)
  if norm<3e-10:break
  # Local derivative at every node, separated from the endpoint constraint Jacobian.
  blocks=np.empty((N+1,d,d));eps=1e-28
  for j in range(d):
   z=x.astype(complex);z[:,j]+=1j*eps;blocks[:,:,j]=np.imag(rhs(z))/eps
  jl=-np.eye(d)[None,:,:]-h*blocks[:-1]/2;jr=np.eye(d)[None,:,:]-h*blocks[1:]/2
  rows=np.broadcast_to(np.arange(N)[:,None,None]*d+np.arange(d)[None,:,None],(N,d,d)).ravel()
  cl=np.broadcast_to(np.arange(N)[:,None,None]*d+np.arange(d)[None,None,:],(N,d,d)).ravel();cr=cl+d
  br=[];bcidx=[];bv=[]
  for node in [0,N]:
   for j in range(d):
    z=x.astype(complex);z[node,j]+=1j*eps;v=np.imag(bc(z))/eps
    br.extend((N*d+np.arange(d)).tolist());bcidx.extend([node*d+j]*d);bv.extend(v.tolist())
  mat=coo_matrix((np.r_[jl.ravel(),jr.ravel(),bv],(np.r_[rows,rows,br],np.r_[cl,cr,bcidx])),shape=((N+1)*d,(N+1)*d)).tocsc()
  step=spsolve(mat,-raw).reshape(x.shape);factor=1.
  while factor>2**-16 and np.max(np.abs(res(x+factor*step)))>=norm:factor/=2
  x+=factor*step
 # Save the raw Newton result before any caller's validity guard.
 yref=sol.sol(r).T;es=prob.es;qs=prob.qs;net=(x[-1,10]-x[-1,11])*qs
 D=prob.alpha*net*net/(8*np.pi)
 return {'N':N,'R':prob.R,'newton_history':hist,'newton_residual':float(np.max(np.abs(res(x)))),
  'max_field_discrepancy':float(np.max(np.abs(x[:,:8]-yref[:,:8]))),
  'max_scaled_integral_discrepancy':float(np.max(np.abs(x[:,8:prob.n]-yref[:,8:]))),
  'M_ADM':x[-1,8]*es+D/prob.R,'M_Komar':x[-1,12]*es+2*D/prob.R,
  'frequency_discrepancy':x[-1,prob.n:]-sol.p,'r':r,'y_augmented_scaled':x.T}

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args()
 cfg=json.loads(Path(args.input).read_text());out={'base_commit':BASE,'rows':[],'physics_target_assertions':0,'source_states':{}}
 for request in cfg['requests']:
  req=dict(request);name=req.pop('state');row=state(name);out['source_states'][name]=selection_summary(row)
  independent=req.pop('independent_N',[]);tol=req.pop('tol',2e-9)
  prob=Problem(row,**req);sol=prob.solve(tol=tol);result=prob.measure(sol);result['request']=request
  out['rows'].append(result);emit(args.output,out)
  print(json.dumps({k:v for k,v in result.items() if k not in ('r','y_scaled','exterior')},default=encode),flush=True)
  if sol.status or not np.isfinite(result['E_coordinate_matter']):raise RuntimeError('numerical BVP validity failure; raw result preserved')
  for N in independent:
   fd=independent_trapezoid(prob,sol,N);result.setdefault('independent',[]).append(fd);emit(args.output,out)
   print(json.dumps({k:v for k,v in fd.items() if k not in ('r','y_augmented_scaled')},default=encode),flush=True)
   if not np.isfinite(fd['newton_residual']) or fd['newton_residual']>1e-7:raise RuntimeError('independent Newton failure; raw result preserved')
if __name__=='__main__':main()
