"""Open-box 3D gauge-covariant scalar/Maxwell Hamiltonian lattice.

Temporal gauge; cell-centered matter, link gauge coordinates/electric momenta,
plaquette magnetic curls. Exact local Hamiltonian subflows preserve species
charge and the Gauss moment map; there is one initial elliptic solve only.
"""
import numpy as np
from scipy.fft import dstn,idstn
from scipy.sparse.linalg import LinearOperator,cg
from scipy.ndimage import map_coordinates,label
from path_b_b3_common import state,profile

def sl(axis,start=None,stop=None,step=None):
 x=[slice(None)]*3;x[axis]=slice(start,stop,step);return tuple(x)
def pointgrid(vectors):return [np.asarray(v).reshape(tuple(len(v) if j==i else 1 for j in range(3))) for i,v in enumerate(vectors)]
def inner(axis):return tuple(slice(None) if i==axis else slice(1,-1) for i in range(3))
PAIRS=[(0,1),(0,2),(1,2)]

class Cartesian:
 def __init__(self,cfg):
  self.cfg=cfg;self.h=cfg['h'];self.n=int(round(2*cfg['L']/self.h));self.L=self.n*self.h/2;self.metric_cfg=cfg.get('metric',{'kind':'flat'});self.metric_kind=self.metric_cfg['kind']
  self.alpha=.010;self.eta=state(cfg['bodies'][0]['state'])['eta'];n=self.n;h=self.h
  full=(np.arange(n+2)-n/2-.5)*h;mid=(np.arange(n+1)-n/2)*h
  self.xyz=pointgrid([full[1:-1]]*3);self.xyz_full=pointgrid([full]*3)
  self.edge_xyz=[pointgrid([mid if j==i else full for j in range(3)]) for i in range(3)]
  self.plaq_xyz={ij:pointgrid([mid if j in ij else full for j in range(3)]) for ij in PAIRS}
  self.u=np.ones((n,)*3);self.pu=np.zeros_like(self.u);self.psi=np.zeros((2,n,n,n),complex);self.p=np.zeros_like(self.psi)
  self.theta=[np.zeros(tuple(n+1 if j==i else n+2 for j in range(3))) for i in range(3)];self.e=[np.zeros_like(x) for x in self.theta]
  self.set_weights(0.);_,_,vol,_,_,_=self.metric(self.xyz,0.)
  self.body_rows=[]
  for body in cfg['bodies']:
   row=state(body['state']);self.body_rows.append(row);sign=body.get('charge_sign',1);vel=np.array(body.get('velocity',[0.,0.,0.]));center=np.array(body.get('center',[0.,0.,0.]));v2=float(vel@vel);gamma=1/np.sqrt(1-v2)
   x=[self.xyz[i]-center[i] for i in range(3)];vd=sum(vel[i]*x[i] for i in range(3));xp=[x[i]+((gamma-1)/v2*vel[i]*vd if v2 else 0.) for i in range(3)];rad=np.sqrt(sum(z*z for z in xp));u,du,fp,dp,fm,dm,a,da=profile(row,rad)
   if sign<0:fp,fm=fm,fp;dp,dm=dm,dp;a=-a
   wp,wm=(row['wp'],row['wm']) if sign>0 else (row['wm'],row['wp'])
   if row['kind']=='charged':
    if sign>0:wp=row['wp']
    else:wm=row['wp']
   amp=body.get('perturbation',0.);ell=body.get('ell',0);Rc=row['R_rms'];r2=sum(z*z for z in x)
   deformation=amp*((x[2]/Rc) if ell==1 else ((2*x[2]**2-x[0]**2-x[1]**2)/Rc**2) if ell==2 else 0.)*np.exp(-r2/(2*Rc*Rc))
   self.u+=(u-1)+deformation*(1-u);vdprime=sum(vel[i]*xp[i] for i in range(3));rad_safe=np.maximum(rad,1e-100)
   self.pu+=h**3*vol*(-gamma*du*vdprime/rad_safe)
   for si,(f,df,w,s) in enumerate([(fp,dp,wp,1),(fm,dm,wm,-1)]):
    phase=np.exp(1j*(w*gamma*vd+body.get('phase',0.)));factor=1+deformation
    self.psi[si]+=f*factor*phase
    self.p[si]+=h**3*vol*phase*factor*(-gamma*df*vdprime/rad_safe-1j*gamma*(w-s*a)*f)
   # Exact flat Lorentz electric field and covariant potential, followed by one
   # constraint solve for lattice/metric differences. No later projection.
   for i in range(3):
    xx=[self.edge_xyz[i][j]-center[j] for j in range(3)];vd0=sum(vel[j]*xx[j] for j in range(3));xxp=[xx[j]+((gamma-1)/v2*vel[j]*vd0 if v2 else 0.) for j in range(3)];rr=np.sqrt(sum(z*z for z in xxp));val=profile(row,rr);aa=sign*val[6];dar=sign*val[7];Er=[-dar*z/np.maximum(rr,1e-100) for z in xxp];vEr=sum(vel[j]*Er[j] for j in range(3));Ei=gamma*Er[i]-gamma**2/(gamma+1)*vel[i]*vEr
    self.theta[i]+=-h*gamma*vel[i]*aa;self.e[i]+=h*Ei/self.ke[i]
  self.initial_gauss=self.gauss_solve()
 def metric(self,xyz,t):
  kind=self.metric_kind;cfg=self.metric_cfg;x,y,z=xyz
  if kind=='flat':return 1.,[1.,1.,1.],1.,[0.,0.,0.],0.,[0.,0.,0.]
  if kind=='bg':
   B=cfg['Bg'];hx=-B*y/2;hy=B*x/2;N=np.sqrt(1+hx*hx+hy*hy);return N,[1.,1.,1.],1.,[-hx,-hy,0.],0.,[0.,0.,0.]
  if kind=='tt':
   eps=cfg['amplitude'];omega=cfg['omega'];ramp=cfg.get('ramp',0.)
   env=1. if not ramp or t>=ramp else np.sin(np.pi*t/(2*ramp))**2
   denv=0. if not ramp or t>=ramp else np.pi/(2*ramp)*np.sin(np.pi*t/ramp)
   strain=eps*env*np.sin(omega*t);rate=eps*(denv*np.sin(omega*t)+env*omega*np.cos(omega*t));g=[1+strain,1-strain,1.];return 1.,g,np.sqrt(1-strain*strain),[0.,0.,0.],0.,[rate/g[0],-rate/g[1],0.]
  if kind=='tidal':
   ramp=cfg.get('ramp',0.);env=1. if not ramp or t>=ramp else np.sin(np.pi*t/(2*ramp))**2;denv=0. if not ramp or t>=ramp else np.pi/(2*ramp)*np.sin(np.pi*t/ramp)
   r2=x*x+y*y+z*z;base=.5*cfg['strength']*(2*z*z-x*x-y*y)*np.exp(-(r2/cfg['cutoff']**2)**2);U=base*env;Ud=base*denv;N=np.exp(U);g=np.exp(-2*U);return N,[g,g,g],np.exp(-3*U),[0.,0.,0.],Ud,[-2*Ud]*3
  raise ValueError('unknown prescribed metric '+kind)
 def set_weights(self,t):
  h=self.h;N,g,V,beta,nd,gd=self.metric(self.xyz,t);vd=sum(gd)/2
  self.k=N/(V*h**3);self.vcoef=N*V*h**3;self.dk=nd-vd;self.dv=nd+vd;self.beta=beta
  self.w=[];self.ke=[];self.dw=[];self.de=[];self.wb={};self.db={}
  for i in range(3):
   N,g,V,beta,nd,gd=self.metric(self.edge_xyz[i],t);vd=sum(gd)/2;shape=self.theta[i].shape
   self.w.append(np.broadcast_to(N*V*h/g[i],shape)[inner(i)]);self.ke.append(np.broadcast_to(self.alpha*N*g[i]/(V*h),shape));self.dw.append(np.broadcast_to(nd+vd-gd[i],shape)[inner(i)]);self.de.append(np.broadcast_to(nd+gd[i]-vd,shape))
  for i,j in PAIRS:
   N,g,V,beta,nd,gd=self.metric(self.plaq_xyz[i,j],t);vd=sum(gd)/2;self.wb[i,j]=N*V/(self.alpha*g[i]*g[j]*h);self.db[i,j]=nd+vd-gd[i]-gd[j]
 def extended(self,x,vac=0.):return np.pad(x,[(1,1)]*3,mode='constant',constant_values=vac)
 def pairs(self,x,i):
  l=[slice(1,-1)]*3;r=list(l);l[i]=slice(None,-1);r[i]=slice(1,None);return x[tuple(l)],x[tuple(r)]
 def curl(self,i,j):return self.theta[i][sl(j,None,-1)]+self.theta[j][sl(i,1,None)]-self.theta[i][sl(j,1,None)]-self.theta[j][sl(i,None,-1)]
 def charges(self):return -2*np.imag(self.psi.conj()*self.p)
 def div(self):
  out=np.zeros_like(self.u)
  for i in range(3):e=self.e[i][inner(i)];out+=e[sl(i,1,None)]-e[sl(i,None,-1)]
  return out
 def gauss_solve(self):
  q=self.charges();source=q[0]-q[1];rhs=source-self.div();n=self.n;weights=[1/self.ke[i][inner(i)] for i in range(3)];diagonal=np.zeros_like(rhs)
  def mv(v):
   p=self.extended(v.reshape((n,)*3));out=np.zeros_like(rhs)
   for i in range(3):
    a,b=self.pairs(p,i);flux=weights[i]*(b-a);out-=flux[sl(i,1,None)]-flux[sl(i,None,-1)]
   return out.ravel()
  eig=np.zeros_like(rhs);frequency=np.arange(1,n+1);centerweights=[float(w[tuple(s//2 for s in w.shape)]) for w in weights]
  for i in range(3):
   shape=[1]*3;shape[i]=n;eig+=2*centerweights[i]*(1-np.cos(np.pi*frequency/(n+1))).reshape(shape)
  def pre(v):return idstn(dstn(v.reshape((n,)*3),type=1,norm='ortho')/eig,type=1,norm='ortho').ravel()
  calls=[0]
  if self.metric_kind in ['flat','tt']:sol=pre(rhs.ravel());info=0;calls[0]=1
  else:
   op=LinearOperator((n**3,n**3),matvec=mv,dtype=float);M=LinearOperator(op.shape,matvec=pre,dtype=float)
   def cb(x):calls[0]+=1
   sol,info=cg(op,rhs.ravel(),M=M,rtol=3e-12,atol=2e-14,maxiter=12000,callback=cb)
  ext=self.extended(sol.reshape((n,)*3))
  for i in range(3):self.e[i]-=(ext[sl(i,1,None)]-ext[sl(i,None,-1)])/self.ke[i]
  residual=self.div()-source
  return {'method':'3D DST-I Dirichlet solve' if self.metric_kind in ['flat','tt'] else 'variable-coefficient CG with DST-I preconditioner','iterations':calls[0],'info':int(info),'initial_integrated_Gauss_max':float(np.max(abs(residual))),'initial_density_Gauss_max':float(np.max(abs(residual))/self.h**3),'boundary':'Zero Dirichlet correction to the summed analytic flat boosted fields. Domain and metric controls retain its finite-boundary dependence.'}
 def kick(self,dt):
  abs2=np.sum(abs(self.psi)**2,axis=0);fu=-self.vcoef*(self.u*(self.u*self.u-1)/(2*self.eta**2)+2*self.u*abs2);fp=-self.vcoef*self.u[None,...]**2*self.psi;ue=self.extended(self.u,1.)
  for i in range(3):
   l,r=self.pairs(ue,i);flux=self.w[i]*(r-l);fu+=flux[sl(i,1,None)]-flux[sl(i,None,-1)]
   for a,s in enumerate([1,-1]):
    pe=self.extended(self.psi[a]);l,r=self.pairs(pe,i);U=np.exp(1j*s*self.theta[i][inner(i)]);flux=self.w[i]*(U*r-l)
    fp[a]+=flux[sl(i,1,None)]-(U.conj()*flux)[sl(i,None,-1)]
    self.e[i][inner(i)]-=dt*2*s*self.w[i]*np.imag(l.conj()*U*r)
  for i,j in PAIRS:
   f=dt*self.wb[i,j]*self.curl(i,j);self.e[i][sl(j,None,-1)]-=f;self.e[i][sl(j,1,None)]+=f;self.e[j][sl(i,1,None)]-=f;self.e[j][sl(i,None,-1)]+=f
  self.pu+=dt*fu;self.p+=dt*fp
 def drift(self,dt):
  self.u+=dt*self.k*self.pu;self.psi+=dt*self.k[None,...]*self.p if isinstance(self.k,np.ndarray) else dt*self.k*self.p
  for i in range(3):self.theta[i]+=dt*self.ke[i]*self.e[i]
 def shift_matter_edge(self,i,color,dt):
  beta=np.broadcast_to(self.beta[i],self.u.shape)
  if not np.any(beta):return
  l=sl(i,color,self.n-1,2);r=sl(i,color+1,self.n,2);edge=[slice(1,-1)]*3;edge[i]=slice(color+1,self.n,2);edge=tuple(edge)
  ka=beta[l]/(2*self.h);kb=beta[r]/(2*self.h);om=np.sqrt(abs(ka*kb));arg=om*dt;c=np.where(ka*kb>=0,np.cos(arg),np.cosh(arg));S=np.where(ka*kb>=0,dt*np.sinc(arg/np.pi),dt*np.where(abs(arg)<1e-12,1.,np.sinh(arg)/np.where(arg==0,1.,arg)))
  a=(self.u[l]-1).copy();b=(self.u[r]-1).copy();pa=self.pu[l].copy();pb=self.pu[r].copy();self.u[l]=1+c*a+S*ka*b;self.u[r]=1+c*b-S*kb*a;self.pu[l]=c*pa+S*kb*pb;self.pu[r]=c*pb-S*ka*pa
  change=np.zeros_like(a)
  for si,s in enumerate([1,-1]):
   a=self.psi[si][l].copy();b=self.psi[si][r].copy();pa=self.p[si][l].copy();pb=self.p[si][r].copy();U=np.exp(1j*s*self.theta[i][edge]);before=-2*s*np.imag(a.conj()*pa)
   na=c*a+S*ka*U*b;nb=c*b-S*kb*U.conj()*a;npa=c*pa+S*kb*U*pb;npb=c*pb-S*ka*U.conj()*pa
   self.psi[si][l]=na;self.psi[si][r]=nb;self.p[si][l]=npa;self.p[si][r]=npb;change+=-2*s*np.imag(na.conj()*npa)-before
  self.e[i][edge]+=change
 def shift_EM_plaquette(self,i,j,ci,cj,dt):
  shape=list(self.curl(i,j).shape);base=[slice(None)]*3;base[i]=slice(ci,shape[i],2);base[j]=slice(cj,shape[j],2);base=tuple(base)
  N,g,V,beta,nd,gd=self.metric(self.plaq_xyz[i,j],0.);bi=np.broadcast_to(beta[i],shape)[base];bj=np.broadcast_to(beta[j],shape)[base]
  if not (np.any(bi) or np.any(bj)):return
  il=list(base);ih=list(base);jl=list(base);jh=list(base);il[j]=slice(cj,shape[j],2);ih[j]=slice(cj+1,shape[j]+1,2);jl[i]=slice(ci,shape[i],2);jh[i]=slice(ci+1,shape[i]+1,2);il,ih,jl,jh=map(tuple,[il,ih,jl,jh])
  curl=self.theta[i][il]+self.theta[j][jh]-self.theta[i][ih]-self.theta[j][jl]
  api=(bi*(self.e[j][jl]+self.e[j][jh])-bj*(self.e[i][il]+self.e[i][ih]))/(2*self.h)
  self.theta[i][il]-=dt*bj*curl/(2*self.h);self.theta[i][ih]-=dt*bj*curl/(2*self.h);self.theta[j][jl]+=dt*bi*curl/(2*self.h);self.theta[j][jh]+=dt*bi*curl/(2*self.h)
  self.e[i][il]-=dt*api;self.e[j][jh]-=dt*api;self.e[i][ih]+=dt*api;self.e[j][jl]+=dt*api
 def shift(self,dt):
  if self.metric_kind!='bg':return
  flow=[('m',i,c) for i in range(3) for c in range(2)]+[('e',i,j,ci,cj) for i,j in PAIRS for ci in range(2) for cj in range(2)]
  for f in flow+flow[::-1]:
   if f[0]=='m':self.shift_matter_edge(*f[1:],dt/2)
   else:self.shift_EM_plaquette(*f[1:],dt/2)
 def step(self,t,dt):
  self.set_weights(t+dt/2);self.kick(dt/2);self.shift(dt/2);self.drift(dt);self.shift(dt/2);self.kick(dt/2)
 def measure(self,t):
  self.set_weights(t);u=self.u;h=self.h;abs2=np.sum(abs(self.psi)**2,axis=0);kin=self.k*(self.pu*self.pu/2+np.sum(abs(self.p)**2,axis=0));pot=self.vcoef*((u*u-1)**2/(8*self.eta**2)+u*u*abs2);node=kin+pot;energies=[(node,self.xyz)];Hmatter=float(np.sum(node));Hem=0.;Hshift=0.;power=float(np.sum(kin*self.dk+pot*self.dv));P=np.zeros(3);ue=self.extended(u,1.);gradient_components=[];electric_components=[];magnetic_components={}
  for i in range(3):
   l,r=self.pairs(ue,i);grad=.5*self.w[i]*(r-l)**2
   # Gauge-improved momentum, central covariant derivative on matter nodes.
   P[i]-=float(np.sum(self.pu*(ue[sl(i,2,None)][tuple(slice(None) if k==i else slice(1,-1) for k in range(3))]-ue[sl(i,None,-2)][tuple(slice(None) if k==i else slice(1,-1) for k in range(3))])/(2*h)))
   for si,s in enumerate([1,-1]):
    pe=self.extended(self.psi[si]);l,r=self.pairs(pe,i);U=np.exp(1j*s*self.theta[i][inner(i)]);grad+=self.w[i]*abs(U*r-l)**2;cov=(U*r)[sl(i,1,None)]-(U.conj()*l)[sl(i,None,-1)];P[i]-=float(2*np.real(np.sum(self.p[si].conj()*cov/(2*h))))
   xyz=[z if k==i else z[sl(k,1,-1)] for k,z in enumerate(self.edge_xyz[i])];energies.append((grad,xyz));Hmatter+=float(np.sum(grad));gradient_components.append(float(np.sum(grad)));power+=float(np.sum(grad*self.dw[i]));ee=.5*self.ke[i]*self.e[i]**2;energies.append((ee,self.edge_xyz[i]));Hem+=float(np.sum(ee));electric_components.append(float(np.sum(ee)));power+=float(np.sum(ee*self.de[i]))
  for i,j in PAIRS:
   curl=self.curl(i,j);eb=.5*self.wb[i,j]*curl*curl;energies.append((eb,self.plaq_xyz[i,j]));Hem+=float(np.sum(eb));magnetic_components[i,j]=float(np.sum(eb));power+=float(np.sum(eb*self.db[i,j]));ei=(self.e[i][sl(j,None,-1)]+self.e[i][sl(j,1,None)])/2;ej=(self.e[j][sl(i,None,-1)]+self.e[j][sl(i,1,None)])/2;P[i]-=float(np.sum(ej*curl/h));P[j]+=float(np.sum(ei*curl/h))
   if self.metric_kind=='bg':
    N,g,V,beta,nd,gd=self.metric(self.plaq_xyz[i,j],t);hs=(beta[i]*ej-beta[j]*ei)*curl/h;energies.append((hs,self.plaq_xyz[i,j]));Hshift+=float(np.sum(hs))
  if self.metric_kind=='bg':
   for i in range(3):
    l=sl(i,None,-1);r=sl(i,1,None);beta=np.broadcast_to(self.beta[i],u.shape);hs=(beta[l]*self.pu[l]*(u[r]-1)-beta[r]*self.pu[r]*(u[l]-1))/(2*h);ed=[slice(1,-1)]*3;ed[i]=slice(1,-1);U0=self.theta[i][tuple(ed)]
    for si,s in enumerate([1,-1]):
     U=np.exp(1j*s*U0);hs+=np.real(beta[l]*self.p[si][l].conj()*U*self.psi[si][r]-beta[r]*self.p[si][r].conj()*U.conj()*self.psi[si][l])/h
    xyz=list(self.xyz);xyz[i]=(self.xyz[i][sl(i,None,-1)]+self.xyz[i][sl(i,1,None)])/2;energies.append((hs,xyz));Hshift+=float(np.sum(hs))
  H=Hmatter+Hem+Hshift;moment=np.array([sum(float(np.sum(e*x[i])) for e,x in energies) for i in range(3)]);quadzz=sum(float(np.sum(e*(2*x[2]**2-x[0]**2-x[1]**2))) for e,x in energies);quadxy=sum(float(np.sum(e*(x[0]**2-x[1]**2))) for e,x in energies);monopole=sum(float(np.sum(e*sum(z*z for z in x))) for e,x in energies)
  q=self.charges();qn=q.sum(axis=0);Q=np.sum(q,axis=(1,2,3));qc=np.array([np.sum(qn*x) for x in self.xyz])/np.sum(qn);gauss=self.div()-(q[0]-q[1]);coord=(qc/self.h+self.n/2-.5).reshape(3,1);core=float(map_coordinates(self.u,coord,order=1,mode='nearest')[0]);amp=float(map_coordinates(abs(self.psi[0]),coord,order=1,mode='nearest')[0]);bodies=[]
  if len(self.cfg['bodies'])==2:
   axis=self.cfg.get('partition_axis',0)
   for side in [-1,1]:
    epart=sum(float(np.sum(e*(side*x[axis]>0))) for e,x in energies);cm=[sum(float(np.sum(e*x[k]*(side*x[axis]>0))) for e,x in energies)/epart for k in range(3)];mask=side*self.xyz[axis]>0;qq=float(np.sum(qn*mask));cc=[float(np.sum(qn*mask*x)/qq) for x in self.xyz];bodies.append({'side':side,'H_partition':epart,'CoE':cm,'Q_number':qq,'Qp':float(np.sum(q[0]*mask)),'Qm':float(np.sum(q[1]*mask)),'charge_center':cc})
  core_moments={}
  for radius in [8.,12.,16.]:
   Hc=Qz=Qxy=0.
   for energy,xyz in energies:
    xx=[xyz[j]-qc[j] for j in range(3)];mask=sum(z*z for z in xx)<radius*radius;Hc+=float(np.sum(energy*mask));Qz+=float(np.sum(energy*mask*(2*xx[2]**2-xx[0]**2-xx[1]**2)));Qxy+=float(np.sum(energy*mask*(xx[0]**2-xx[1]**2)))
   core_moments[str(radius)]={'H':Hc,'quadrupole_zz':Qz,'quadrupole_xx_minus_yy':Qxy}
  components={str(level):int(label(abs2>level*np.max(abs2))[1]) for level in [.10,.25,.50]}
  tt_stress=None;tt_work=None
  if self.metric_kind=='tt':
   N,g,V,beta,nd,gd=self.metric(self.xyz,t);G=gradient_components;EE=electric_components;MB=magnetic_components;common=float(np.sum(kin-pot))-sum(G)
   tt_stress=common*(1/g[0]-1/g[1])+2*G[0]/g[0]-2*G[1]/g[1]+Hem*(1/g[0]-1/g[1])-2*(EE[0]+MB[1,2])/g[0]+2*(EE[1]+MB[0,2])/g[1]
   tt_work=-.5*gd[0]*g[0]*tt_stress
  return {'t':t,'H':H,'TT_integral_sqrtgamma_Txx_minus_Tyy':tt_stress,'TT_stress_power':tt_work,'H_matter':Hmatter,'H_EM':Hem,'H_shift':Hshift,'power_metric':power,'CoE':moment/H,'charge_center':qc,'P_improved':P,'Qp':float(Q[0]),'Qm':float(Q[1]),'Gauss_integrated_max':float(np.max(abs(gauss))),'Gauss_density_max':float(np.max(abs(gauss))/h**3),'Gauss_L1':float(np.sum(abs(gauss))),'quadrupole_zz':quadzz,'quadrupole_xx_minus_yy':quadxy,'monopole_r2':monopole,'u_core':core,'Phi_plus_core':amp,'u_min':float(np.min(u)),'Phi_density_max':float(np.max(abs2)),'bodies':bodies,'core_moments':core_moments,'density_component_counts':components}
 def save(self,path):np.savez_compressed(path,u=self.u,pu=self.pu,psi=self.psi,p=self.p,theta_x=self.theta[0],theta_y=self.theta[1],theta_z=self.theta[2],e_x=self.e[0],e_y=self.e[1],e_z=self.e[2])
