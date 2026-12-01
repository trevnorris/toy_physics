"""Live positive-energy slab U and bulk theta_x/theta_w; implicit midpoint.
References are advanced in time. Algebraic Schur elimination is of a time step,
not frequency-domain substitution. Static geometry uses volume-fraction edges.
"""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu,eigsh
from scipy.optimize import brentq

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();cfg=json.loads(a.input.read_text());rows=[]
 def emit(**r):rows.append(r);print(json.dumps(r),flush=True)
 def save():a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps({'config':cfg,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'rows':rows},indent=2)+'\n')
 C=cfg['C'];rho=cfg['rho'];Ib=cfg['I_b'];H0=cfg['H0'];omega0=np.sqrt(C/Ib);om=cfg['omega_ratio']*omega0
 def analytic(w,H):
  mb=-C*Ib*w*w/(C-Ib*w*w)
  def fun(k):
   p2=rho*w*w/C-k*k
   if p2>=0:p=np.sqrt(p2);tr=p*np.tan(p*H/2)
   else:p=np.sqrt(-p2);tr=-p*np.tanh(p*H/2)
   return C*tr-mb*np.sqrt(k*k-rho*w*w/mb)
  lo=w*np.sqrt(rho/C)*(1+1e-10);hi=4*lo
  k=brentq(fun,lo,hi,xtol=1e-16);return k
 k0=analytic(om,H0);eps=1e-4;cg=2*eps*om/(analytic(om*(1+eps),H0)-analytic(om*(1-eps),H0));lam=2*np.pi/k0
 W=cfg['width_wavelengths']*lam;L=cfg['domain_widths']*W;nx=cfg['Nx'];nw=cfg['Nw'];wm=cfg['w_max'];dx=L/nx;dw=2*wm/(nw-1);x=(np.arange(nx)-nx//2)*dx;w=np.linspace(-wm,wm,nw);vw=np.full(nw,dw);vw[[0,-1]]*=.5
 xstart=-cfg['start_widths']*W;end=cfg['end_widths']*W;tend=(end-xstart)/cg;steps=int(np.ceil(tend/cfg['dt']));dt=tend/steps;h=dt/2;den=1+h*h*C/Ib
 Hx=H0*(1-cfg['thin_fraction']*np.exp(-.5*(x/W)**2));Hxe=H0*(1-cfg['thin_fraction']*np.exp(-.5*((x+dx/2)/W)**2))
 # Fraction of each w control interval outside the ordered slab.
 def outside(lo,hi,H):return 1-np.maximum(0,np.minimum(hi,H/2)-np.maximum(lo,-H/2))/(hi-lo)
 lo=w-vw/2;hi=w+vw/2;lo[0]=w[0];hi[0]=w[0]+dw/2;lo[-1]=w[-1]-dw/2;hi[-1]=w[-1]
 fx=outside(lo[None,:],hi[None,:],Hxe[:,None]);fw=outside(w[:-1][None,:],w[1:][None,:],Hx[:,None]);fx=np.clip(fx,0,1);fw=np.clip(fw,0,1)
 Dx=sparse.coo_matrix((np.tile([-1/dx,1/dx],nx),(np.repeat(np.arange(nx),2),np.stack((np.arange(nx),(np.arange(nx)+1)%nx),axis=1).ravel())),shape=(nx,nx)).tocsr();Dw=sparse.diags([-np.ones(nw-1)/dw,np.ones(nw-1)/dw],[0,1],shape=(nw-1,nw)).tocsr();Gx=sparse.kron(Dx,sparse.eye(nw),format='csr');Gw=sparse.kron(sparse.eye(nx),Dw,format='csr')
 vx=np.tile(vw,(nx,1))*dx;vwedge=np.full((nx,nw-1),dx*dw);mU=rho*vx;ax=C*vx*((1-fx)+fx/den);aw=C*vwedge*((1-fw)+fw/den)
 A=sparse.diags(mU.ravel())+h*h*(Gx.T@sparse.diags(ax.ravel())@Gx+Gw.T@sparse.diags(aw.ravel())@Gw)
 emit(test='setup',Nx=nx,Nw=nw,L=L,dx=dx,dw=dw,W=W,wavelength=lam,omega=om,omega0=omega0,omega_ratio=om/omega0,analytic_cg=cg,dt=dt,steps=steps,thin_fraction=cfg['thin_fraction'],live_fields=['U','U_dot','theta_x','theta_x_dot','theta_w','theta_w_dot'],time='substrate t',outer_boundary='free traction; diagnose flux on internal far-bulk planes, not the boundary condition',geometry='finite-volume bulk fraction, refined independently',solver='implicit midpoint of full positive quadratic Hamiltonian')
 solve=splu(A.tocsc()).solve;del A,Gx,Gw
 # Initial packet from actual uniform-grid generalized eigenmodes, never a ray.
 f0x=outside(lo,hi,H0);f0w=outside(w[:-1],w[1:],H0);ix=np.flatnonzero(f0x>1e-12);iw=np.flatnonzero(f0w>1e-12);nr=len(ix)+len(iw);mf=np.r_[rho*vw,Ib*vw[ix]*f0x[ix],Ib*dw*f0w[iw]]
 def eigen(k):
  g=(np.exp(1j*k*dx)-1)/dx;gx=sparse.eye(nw,format='csr')*g
  Ex=sparse.coo_matrix((np.ones(len(ix)),(ix,np.arange(len(ix)))),shape=(nw,nr)).tocsr();Ew=sparse.coo_matrix((np.ones(len(iw)),(iw,len(ix)+np.arange(len(iw)))),shape=(nw-1,nr)).tocsr()
  Kuu=C*(gx.conj().T@sparse.diags(vw)@gx+Dw.T@Dw*dw);Kut=-C*(gx.conj().T@sparse.diags(vw*f0x)@Ex+Dw.T@sparse.diags(dw*f0w)@Ew);Ktt=C*sparse.diags(np.r_[vw[ix]*f0x[ix],dw*f0w[iw]])
  K=sparse.bmat([[Kuu,Kut],[Kut.conj().T,Ktt]],format='csc');M=sparse.diags(mf);val,vec=eigsh(K,k=1,M=M,sigma=(.48435*k)**2,which='LM',tol=1e-11);ev=float(val[0]);v=vec[:,0];v=v/v[nw//2];thx=np.zeros(nw,complex);thw=np.zeros(nw-1,complex);thx[ix]=v[nw:nw+len(ix)];thw[iw]=v[nw+len(ix):]
  return np.sqrt(ev),v[:nw],thx,thw,float(np.linalg.norm(K@v-ev*mf*v)/np.linalg.norm(K@v))
 freq=np.fft.fftfreq(nx,d=dx)*2*np.pi;packet_width=cfg['packet_wavelengths']*lam
 Uh=np.zeros((nx,nw),complex);Vh=Uh.copy();Txh=Uh.copy();Zxh=Uh.copy();Twh=np.zeros((nx,nw-1),complex);Zwh=Twh.copy();res=[]
 for j,k in enumerate(freq):
  if k<=0 or abs(k-k0)*packet_width>5.5:continue
  omk,uk,tx,tw,rr=eigen(k);res.append(rr);amp=np.exp(-.5*((k-k0)*packet_width)**2)*np.exp(-1j*k*(xstart+L/2))
  for arr,vec in ((Uh,uk),(Vh,-1j*omk*uk),(Txh,tx),(Zxh,-1j*omk*tx),(Twh,tw),(Zwh,-1j*omk*tw)):
   arr[j]=amp*vec;arr[-j]=np.conj(amp*vec)
 U,V,tx,zx,tw,zw=[np.fft.ifft(arr,axis=0).real for arr in (Uh,Vh,Txh,Zxh,Twh,Zwh)];del Uh,Vh,Txh,Zxh,Twh,Zwh
 omlo=eigen(k0*(1-eps))[0];omhi=eigen(k0*(1+eps))[0];gridcg=(omhi-omlo)/(2*eps*k0)
 emit(test='initial_eigenmode',grid_cg=gridcg,analytic_cg=cg,max_eigen_residual=max(res),spectral_modes=len(res),packet_width=packet_width)
 def gradients(u):return (np.roll(u,-1,axis=0)-u)/dx,np.diff(u,axis=1)/dw
 def divergence_adj(ex,ew):
  ans=(np.roll(ex,1,axis=0)-ex)/dx;ans[:,:-1]-=ew/dw;ans[:,1:]+=ew/dw;return ans
 def energy(u,v,tx,zx,tw,zw):
  gx,gw=gradients(u);ek=.5*mU*v*v;ex=.5*C*vx*((1-fx)*gx*gx+fx*(gx-tx)**2)+.5*Ib*vx*fx*zx*zx;ew=.5*C*vwedge*((1-fw)*gw*gw+fw*(gw-tw)**2)+.5*Ib*vwedge*fw*zw*zw
  en=ek+ex;en[:,:-1]+=ew/2;en[:,1:]+=ew/2
  eb=.5*mU*v*v*fx+.5*C*vx*fx*(gx-tx)**2+.5*Ib*vx*fx*zx*zx
  ewb=.5*C*vwedge*fw*(gw-tw)**2+.5*Ib*vwedge*fw*zw*zw
  return en,float(eb.sum()+ewb.sum())
 Einit=None;det=int(np.argmin(abs(x-cfg['detector_widths']*W)));ref=int(np.argmin(abs(x+cfg['detector_widths']*W)));far=np.flatnonzero(abs((w[:-1]+w[1:])/2)>=cfg['flux_w']);faridx=[far[0],far[-1]] if len(far) else [0,nw-2]
 # Select first crossing of the named +/- internal flux planes.
 faridx=[int(np.argmin(abs((w[:-1]+w[1:])/2+cfg['flux_w']))),int(np.argmin(abs((w[:-1]+w[1:])/2-cfg['flux_w'])))];flux_integral=np.zeros(4);previous_flux=None;emax=0.
 for it in range(steps+1):
  time=it*dt;gx,gw=gradients(U);px=-C*np.sum(vw[None,:]*(gx-fx*tx)*(V+np.roll(V,-1,axis=0))/2,axis=1);pw=-C*(gw-fw*tw)*(V[:,:-1]+V[:,1:])/2
  flux=np.array([px[det],px[ref],-dx*pw[:,faridx[0]].sum(),dx*pw[:,faridx[1]].sum()])
  if previous_flux is not None:flux_integral+=dt*(previous_flux+flux)/2
  previous_flux=flux
  if it%cfg['observe_every']==0 or it==steps:
   en,eb=energy(U,V,tx,zx,tw,zw);E=float(en.sum());Ex=en.sum(axis=1);cent=float(x@Ex/E)
   if Einit is None:Einit=E
   er=(E-Einit)/Einit;emax=max(emax,abs(er));emit(test='sample',t=time,centroid=cent,total_energy=E,relative_energy_error=er,bulk_energy_fraction=eb/E,far_bulk_energy_fraction=float(en[:,abs(w)>=cfg['flux_w']].sum()/E),detector_power=float(flux[0]),reference_power=float(flux[1]),outward_internal_bulk_power=flux[2:].tolist(),integrated_flux=flux_integral.tolist(),energy_left=float(Ex[x<-W].sum()/E),energy_right=float(Ex[x>W].sum()/E))
   if not np.isfinite(E) or abs(er)>cfg['energy_relative_stop']:emit(test='stop',reason='nonfinite or energy conservation',time=time);save();raise RuntimeError('STOP: guided conservation')
  if it==steps:break
  rx=C*vx*fx*(tx+h*zx)/den;rw=C*vwedge*fw*(tw+h*zw)/den;rhs=mU*(U+h*V)+h*h*divergence_adj(rx,rw);um=solve(rhs.ravel()).reshape(nx,nw);gxm,gwm=gradients(um);txm=(tx+h*zx+h*h*C/Ib*gxm)/den;twm=(tw+h*zw+h*h*C/Ib*gwm)/den
  Unew=2*um-U;Vnew=2*(um-U)/h-V;txnew=2*txm-tx;zxnew=2*(txm-tx)/h-zx;twnew=2*twm-tw;zwnew=2*(twm-tw)/h-zw
  U,V,tx,zx,tw,zw=Unew,Vnew,txnew,zxnew,twnew,zwnew
 emit(test='completed',max_relative_energy_error=emax);save()
if __name__=='__main__':main()
