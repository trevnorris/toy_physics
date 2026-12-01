"""Standalone follow-ups. All evolution and frequencies use substrate t.
No production state is loaded. Each sector writes raw measurements before guards.
"""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.integrate import quad,solve_ivp
from scipy.linalg import eigh
from scipy.optimize import root
import mpmath as mp
from mouth_torsion_power import spectrum,MASS,SPRING,PLANES

def emit(rows,**r):
 print(json.dumps(r),flush=True);rows.append(r)
mp.mp.dps=35
C=mp.mpf(2);rho=mp.mpf(4);Ir=mp.mpf(8192);w0=mp.sqrt(C/Ir)
def mod(w):return -C*Ir*w*w/(C-Ir*w*w)
def F(k,w,H,faces):
 d=H/faces;p=mp.sqrt(rho*w*w/C-k*k);b=mp.sqrt(k*k-rho*w*w/mod(w))
 return mp.re(C*p*mp.tan(p*d)-mod(w)*b)
def mode(w,H,faces):
 lo=w*mp.sqrt(rho/C);hi=2*lo
 while F(lo,w,H,faces)*F(hi,w,H,faces)>0:hi*=2
 fl=F(lo,w,H,faces)
 for _ in range(140):
  mid=(lo+hi)/2;fm=F(mid,w,H,faces)
  if fl*fm<=0:hi=mid
  else:lo=mid;fl=fm
 k=(lo+hi)/2;fk=mp.diff(lambda x:F(x,w,H,faces),k);fw=mp.diff(lambda x:F(k,x,H,faces),w);fh=mp.diff(lambda x:F(k,w,x,faces),H)
 return k,w/k,-fk/fw,H*fh/(k*fk)
def optics():
 rows=[];H=mp.mpf(80)
 for faces in (1,2):
  for rat in ('0.0001','0.001','0.01','0.03','0.1','0.3','0.6'):
   w=mp.mpf(rat)*w0;k,cp,cg,a=mode(w,H,faces)
   emit(rows,test='guided',loaded_faces=faces,H=float(H),ratio=float(rat),k=float(k),phase=float(cp),group=float(cg),alpha=float(a),dispersion=float((cp-cg)/cp),residual=float(F(k,w,H,faces)))
   assert abs(F(k,w,H,faces))<mp.mpf('1e-28')
   if faces==1 and rat in ('0.0001','0.1','0.6'):
    # Longitudinal standing wave between imposed reflecting ends, same guided branch.
    eps=mp.mpf('.001')
    for length_exponent in (0,1):
     freqs=[]
     for sign in (-1,1):
      hn=H*mp.exp(sign*eps);kn=k*mp.exp(-sign*eps*length_exponent)
      wn=mp.findroot(lambda z:F(kn,z,hn,1),(w*mp.mpf('.999'),w*mp.mpf('1.001')))
      freqs.append(wn)
     clock=mp.log(freqs[1]/freqs[0])/(2*eps)
     emit(rows,test='clock',ratio=float(rat),length_exponent=length_exponent,length=float(mp.pi/k),omega_t=float(w),omega_minus=float(freqs[0]),omega_plus=float(freqs[1]),dlog_omega_clock_dlog_H=float(clock),ray_phase_alpha=float(a),clock_over_ray=float(clock/a),operational_phase_speed_sensitivity=float(a-clock))
  # Matching an optical tail supplies a source amplitude; it does not predict it.
  k,cp,cg,a=mode(mp.mpf('.0001')*w0,H,faces)
  emit(rows,test='scalar_ratio',loaded_faces=faces,alpha=float(a),coefficient_of_beta_H=float(4/a**2),beta_definition='4*pi*G*T_H*H0^2/c^4',ratio='4*beta_H/alpha_H^2',source_amplitude='A=2*G*M*H0/(alpha_H*c^2)',coupling='h=-4*pi*T_H*A',pair_energy='-h1*h2/(4*pi*T_H*r)',field_cross_energy='+h1*h2/(4*pi*T_H*r)',required_assumption='reciprocal local source energy -h*eta; gradient energy alone does not fix attractive force')
 # Viscous-only welded receiver, exp(-iwt), M=-i eta_v w. Complex tangential root.
 for rat in (.0001,.001,.01,.1):
  w=float(w0)*rat;Hf=float(H);ks=w*np.sqrt(2);Mv=-1j*128*w
  def equation(parts):
   k=complex(*parts);p=np.sqrt(2*w*w-k*k+0j);b=np.sqrt(k*k-4*w*w/Mv+0j)
   if b.real<0:b=-b
   f=2*p*np.tan(p*Hf)-Mv*b
   return [f.real,f.imag]
  sol=root(equation,[ks*1.05,ks*.1],tol=1e-11);k=complex(*sol.x)
  emit(rows,test='viscous_only',ratio=rat,eta_v=128.,real_k=k.real,imag_k=k.imag,residual=float(np.linalg.norm(equation(sol.x))),power_survival_per_wavelength=float(np.exp(-4*np.pi*k.imag/k.real)),phase=w/k.real)
  assert sol.success and np.linalg.norm(equation(sol.x))<1e-10 and k.imag>0
 emit(rows,test='disconnected',phase=float(mp.sqrt(C/rho)),alpha=0.,premise='depth-uniform free-face core, no receiver torque or spring')
 return rows

def density():
 rows=[]
 for delta in (0.,.01,.1,1.):
  for L in (1e2,1e3,1e4,1e6,1e9):
   low=2*np.pi/L
   # fixed profile eta_k=-exp(-k^2/2)/k^2, I_ord=1, rho_bulk=1.
   local=quad(lambda k:np.exp(-k*k)/(6*np.pi**2),low,12,epsabs=1e-12)[0]
   bulk=quad(lambda x:delta**2*np.exp(-np.exp(2*x))/(6*np.pi**2),np.log(low),np.log(12),epsabs=1e-12)[0]
   emit(rows,test='density_mismatch',delta=delta,L=L,local_mass=local,bulk_mass=bulk,total_mass=local+bulk,log_slope_asymptotic=delta**2/(6*np.pi**2),local_infinite_limit=float(np.sqrt(np.pi)/(12*np.pi**2)))
   assert local>0 and bulk>=0
 # Symbolic coefficients retain all dimensions and source work.
 import sympy as s
 T,H,G,M,c,a,r=s.symbols('T H G M c alpha r',positive=True)
 A=2*G*M*H/(a*c*c);h=-4*s.pi*T*A
 U=-h*h/(4*s.pi*T*r);Fmag=s.diff(U,r);ratio=s.simplify(Fmag/(G*M*M/r**2))
 emit(rows,test='scalar_symbolic',amplitude=str(A),source=str(h),pair_energy=str(U),force_magnitude=str(Fmag),ratio=str(ratio),mass_derivative=str(s.diff(ratio,M)))
 return rows

def live():
 rows=[];side=4;ncell=side**3;nd=15*ncell
 def cell(x):return np.ravel_multi_index(tuple(np.array(x)%side),(side,)*3)
 S=np.zeros((12*ncell,nd))
 for xyz in np.ndindex((side,)*3):
  base=15*cell(xyz);rowbase=12*cell(xyz)
  for plane,(i,j) in enumerate(PLANES):
   for corner,(axis,sign,shift) in enumerate(((i,1,None),(j,1,i),(i,-1,j),(j,-1,None))):
    rr=rowbase+4*plane+corner;S[rr,base+3+4*plane+corner]=-1;S[rr,base+3+4*plane+(corner+1)%4]=1
    xx=np.array(xyz)
    if shift is not None:xx[shift]+=1
    S[rr,15*cell(xx)+axis]=-sign
 K0=SPRING*S.T@S;K=np.zeros((nd+2,nd+2));K[:nd,:nd]=K0
 v=np.zeros(nd+2);v[0]=-1;v[-2]=-1;v[-1]=1;G=4.;K+=G*np.outer(v,v)
 mass=np.r_[np.tile(MASS,ncell),1.,1.];sm=np.sqrt(mass)
 lam,V=eigh(K/sm[:,None]/sm[None,:]);fullzero=lam<1e-9;lam[fullzero]=0
 f=V.T@(-G*v/sm);active=abs(f)>1e-11
 Va=V[:,active];la=lam[active];fa=f[active];contact_coordinate=(v/sm)@Va
 emit(rows,test='live_setup',side=side,dofs=len(mass),full_nullity=int(fullzero.sum()),active_modes=int(active.sum()),max_null_force=float(np.max(abs(f[fullzero]))),min_positive_frequency=float(np.sqrt(min(la))),roll_reference_frequency=float(np.sqrt(2*G)))
 assert np.max(abs(f[fullzero]))<1e-10
 # Bare exterior mass-normalized Fourier basis; four zeros per nonzero k.
 freqs=2*np.pi*np.fft.fftfreq(side);spect=[]
 for idx in np.ndindex((side,)*3):
  k=np.array([freqs[i] for i in idx]);ev,coord=spectrum(k);ev[ev<1e-9]=0;positive=np.flatnonzero(ev>0);ac=positive[:2] if np.linalg.norm(k)>0 else np.array([],int)
  spect.append((idx,ev,coord*np.sqrt(MASS)[:,None],ac))
 for protocol,T in [('pulse',10.),('pulse',40.),('pulse',160.),('harmonic',4*2*np.pi/.02)]:
  amp=.001
  def drive(t):
   if t<=0 or t>=T:return 0.,0.
   z=np.pi*t/T;env=np.sin(z)**4;ed=4*np.sin(z)**3*np.cos(z)*np.pi/T
   if protocol=='pulse':return amp*env,amp*ed
   return amp*env*np.sin(.02*t),amp*(ed*np.sin(.02*t)+env*.02*np.cos(.02*t))
  nn=len(la)
  def rhs(t,state):
   y=state[:nn];p=state[nn:2*nn];q,qd=drive(t);ext=q+contact_coordinate@y
   return np.r_[p,-la*y+fa*q,G*ext*qd]
  ts=np.unique(np.r_[np.linspace(0,T,241),np.linspace(T,2*T,121)])
  sol=solve_ivp(rhs,[0,2*T],np.zeros(2*nn+1),method='DOP853',rtol=1e-9,atol=1e-13,t_eval=ts)
  assert sol.success
  for it,t in enumerate(ts):
   y=sol.y[:nn,it];p=sol.y[nn:2*nn,it];x=Va@y/sm;vel=Va@p/sm;q,qd=drive(t)
   xx=np.fft.fftn((x[:nd]*np.tile(np.sqrt(MASS),ncell)).reshape((side,side,side,15)),axes=(0,1,2),norm='ortho')
   vv=np.fft.fftn((vel[:nd]*np.tile(np.sqrt(MASS),ncell)).reshape((side,side,side,15)),axes=(0,1,2),norm='ortho')
   zero=acoustic=gapped=0.
   for idx,ev,Q,ac in spect:
    yy=Q.conj().T@xx[idx];pp=Q.conj().T@vv[idx];en=(abs(pp)**2+ev*abs(yy)**2)/2
    zero+=en[ev==0].sum();acoustic+=en[ac].sum();gapped+=en[ev>0].sum()-en[ac].sum()
   contact=G*(q+v@x)**2/2;roll=np.sum(vel[-2:]**2)/2;energy=zero+acoustic+gapped+contact+roll
   # Small nonzero eigenvalues never treated as zero unless within the explicit null tolerance.
   fullzero_energy=float(np.sum((V[:,fullzero].T@(sm*vel))**2)/2)
   emit(rows,test='live_partition',protocol=protocol,T=T,t=float(t),q=q,bare_zero_kinetic=float(zero),transverse_acoustic=float(acoustic),gapped=float(gapped),contact=float(contact),roll_kinetic=float(roll),total=float(energy),work=float(sol.y[-1,it]),energy_work_error=float(energy-sol.y[-1,it]),coupled_zero_kinetic=fullzero_energy)
   assert abs(energy-sol.y[-1,it])<2e-10 and fullzero_energy<1e-20
 return rows

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('sector',choices=('density','optics','live'));ap.add_argument('--output',required=True,type=Path);a=ap.parse_args()
 r=globals()[a.sector]();a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps({'sector':a.sector,'rows':r},indent=2)+'\n')
