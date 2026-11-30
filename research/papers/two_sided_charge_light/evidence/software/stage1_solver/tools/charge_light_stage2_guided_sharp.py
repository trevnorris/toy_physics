"""Sharp phase interfaces in fitted coordinates; live cell-center bulk references.
Cell-center gradients, lumped nodal kinetic energy, symmetric positive quadratic
Hamiltonian. Reduced quadrature has an explicit checkerboard null diagnostic.
Implicit midpoint with local reference Schur elimination, exact midpoint flux.
"""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu,eigsh
from scipy.optimize import brentq
from scipy.integrate import quad

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);args=ap.parse_args();cfg=json.loads(args.input.read_text());rows=[]
 def emit(**r):rows.append(r);print(json.dumps(r),flush=True)
 def save():args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps({'config':cfg,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'rows':rows},indent=2)+'\n')
 C=cfg['C'];rho=cfg['rho'];Ib=cfg['I_b'];H0=cfg['H0'];omega0=np.sqrt(C/Ib);omega=cfg['omega_ratio']*omega0;delta=cfg['thin_fraction']
 def wave(om,H):
  mb=-C*Ib*om*om/(C-Ib*om*om)
  def fun(k):
   p2=rho*om*om/C-k*k
   if p2>=0:p=np.sqrt(p2);z=p*np.tan(p*H/2)
   else:p=np.sqrt(-p2);z=-p*np.tanh(p*H/2)
   return C*z-mb*np.sqrt(k*k-rho*om*om/mb)
  lo=om*np.sqrt(rho/C)*(1+1e-10);return brentq(fun,lo,4*lo,xtol=1e-16)
 def cg(H):
  ep=1e-4;return 2*ep*omega/(wave(omega*(1+ep),H)-wave(omega*(1-ep),H))
 k0=wave(omega,H0);lam=2*np.pi/k0;W=cfg['width_wavelengths']*lam;L=cfg['domain_widths']*W;nx=cfg['Nx'];nw=cfg['Nw'];dx=L/nx;xi=np.linspace(-cfg['w_max'],cfg['w_max'],nw);dw=xi[1]-xi[0];xc=(np.arange(nx)+.5-nx/2)*dx;x=(np.arange(nx)-nx/2)*dx;zc=(xi[:-1]+xi[1:])/2;bulk=abs(zc)>H0/2;nb=int(bulk.sum());H=H0*(1-delta*np.exp(-.5*(xc/W)**2));Hp=H0*delta*xc/W**2*np.exp(-.5*(xc/W)**2)
 J=np.where(bulk[None,:],1.,H[:,None]/H0);s=np.where(bulk[None,:],np.sign(zc)[None,:]*Hp[:,None]/2,Hp[:,None]*zc[None,:]/H0);vol=J*dx*dw
 # Corner order: bottom-left, bottom-right, top-left, top-right.
 gx=np.stack([np.full_like(J,-1/(2*dx)),np.full_like(J,1/(2*dx)),np.full_like(J,-1/(2*dx)),np.full_like(J,1/(2*dx))])
 gz=np.stack([-np.ones_like(J),-np.ones_like(J),np.ones_like(J),np.ones_like(J)])/(2*dw);gw=gz/J;gx=gx-s/J*gz
 def distribute(corners):
  ans=np.zeros((nx,nw),dtype=corners.dtype);ans[:,:-1]+=corners[0]+np.roll(corners[1],1,axis=0);ans[:,1:]+=corners[2]+np.roll(corners[3],1,axis=0);return ans
 mass=distribute(np.broadcast_to(rho*vol/4,(4,nx,nw-1)))
 def corner_values(u):return np.stack([u[:,:-1],np.roll(u,-1,axis=0)[:,:-1],u[:,1:],np.roll(u,-1,axis=0)[:,1:]])
 def gradients(u):cv=corner_values(u);return np.sum(gx*cv,axis=0),np.sum(gw*cv,axis=0)
 def adj(ex,ew):return distribute(gx*ex+gw*ew)
 endtime=(cfg['start_widths']+cfg['end_widths'])*W/cg(H0);steps=int(np.ceil(endtime/cfg['dt']));dt=endtime/steps;h=dt/2;den=1+h*h*C/Ib
 ncell=nx*(nw-1);ids=np.arange(nx*nw).reshape(nx,nw);cols=corner_values(ids).reshape(4,-1);rr=np.tile(np.arange(ncell),4)
 Gx=sparse.coo_matrix((gx.ravel(),(rr,cols.ravel())),shape=(ncell,nx*nw)).tocsr();Gw=sparse.coo_matrix((gw.ravel(),(rr,cols.ravel())),shape=(ncell,nx*nw)).tocsr();cw=C*vol*np.where(bulk[None,:],1/den,1.);A=sparse.diags(mass.ravel())+h*h*(Gx.T@sparse.diags(cw.ravel())@Gx+Gw.T@sparse.diags(cw.ravel())@Gw)
 interface_error=float(np.max([np.min(abs(xi-H0/2)),np.min(abs(xi+H0/2))]));emit(test='setup',name=cfg['name'],Nx=nx,Nw=nw,L=L,dx=dx,dw=dw,W=W,wavelength=lam,omega=omega,omega0=omega0,analytic_cg=cg(H0),dt=dt,steps=steps,time_end=endtime,thin_fraction=delta,partial_phase_cells=0,bulk_cells=nx*nb,reference_coordinates=2*nx*nb,interface_grid_error=interface_error,min_J=float(J.min()),time='substrate t',quadrature='cell-center bilinear gradients with lumped nodal mass; checkerboard null retained and monitored',map='slab w=H(x)xi/H0; bulk w=xi+sign(xi)(H(x)-H0)/2',boundary_energy_fraction_limit=cfg['boundary_limit'],energy_relative_stop=cfg['energy_relative_stop'])
 if interface_error>1e-10 or J.min()<=0:save();raise RuntimeError('invalid fitted geometry')
 solve=splu(A.tocsc()).solve;del A,Gx,Gw,cols,rr
 # Uniform discrete eigenmodes for a right-moving packet; only bulk references.
 vw=np.full(nw,dw);vw[[0,-1]]*=.5;Av=sparse.diags([np.ones(nw-1)/2,np.ones(nw-1)/2],[0,1],shape=(nw-1,nw)).tocsr();Dv=sparse.diags([-np.ones(nw-1)/dw,np.ones(nw-1)/dw],[0,1],shape=(nw-1,nw)).tocsr();ib=np.flatnonzero(bulk);E=sparse.coo_matrix((np.ones(nb),(ib,np.arange(nb))),shape=(nw-1,nb)).tocsr();me=np.r_[rho*vw,np.full(2*nb,Ib*dw)]
 def eigen(k):
  phase=np.exp(1j*k*dx);bx=(phase-1)/dx*Av;bw=(phase+1)/2*Dv;kuu=C*dw*(bx.conj().T@bx+bw.conj().T@bw);kut=-C*dw*sparse.hstack([bx.conj().T@E,bw.conj().T@E]);K=sparse.bmat([[kuu,kut],[kut.conj().T,C*dw*sparse.eye(2*nb)]],format='csc');val,vec=eigsh(K,k=1,M=sparse.diags(me),sigma=(.48435*k)**2,which='LM',tol=1e-11);v=vec[:,0]/vec[nw//2,0];om=np.sqrt(float(val[0]));return om,v[:nw],v[nw:nw+nb],v[nw+nb:],float(np.linalg.norm(K@v-val[0]*me*v)/np.linalg.norm(K@v))
 freq=np.fft.fftfreq(nx,d=dx)*2*np.pi;packetwidth=cfg['packet_wavelengths']*lam;xstart=-cfg['start_widths']*W;arrays=[np.zeros((nx,n),complex) for n in [nw,nw,nb,nb,nb,nb]];errors=[]
 for i,k in enumerate(freq):
  if k<=0 or abs(k-k0)*packetwidth>5.5:continue
  om,u,tx,tw,err=eigen(k);errors.append(err);amp=np.exp(-.5*((k-k0)*packetwidth)**2)*np.exp(-1j*k*(xstart+L/2))
  for ar,v in zip(arrays,[u,-1j*om*u,tx,-1j*om*tx,tw,-1j*om*tw]):ar[i]=amp*v;ar[-i]=np.conj(amp*v)
 U,V,tx,zx,tw,zw=[np.fft.ifft(ar,axis=0).real for ar in arrays];del arrays
 eg=1e-4;gridcg=(eigen(k0*(1+eg))[0]-eigen(k0*(1-eg))[0])/(2*eg*k0);emit(test='initial_eigenmode',grid_cg=gridcg,max_eigen_residual=max(errors),packet_width=packetwidth,spectral_modes=len(errors))
 # Cell energy includes quarter of each cell's contribution to nodal mass.
 def energy(u,v,tx,zx,tw,zw):
  ux,uw=gradients(u);ex=ux.copy();ew=uw.copy();ex[:,bulk]-=tx;ew[:,bulk]-=tw;en=.5*C*vol*(ex*ex+ew*ew)+rho*vol/8*np.sum(corner_values(v)**2,axis=0);en[:,bulk]+=.5*Ib*vol[:,bulk]*(zx*zx+zw*zw);return en
 # Midpoint local power from the same cell force/mass partition as the energy.
 def fluxes(vm,ux,uw,txm,twm):
  ex=ux.copy();ew=uw.copy();ex[:,bulk]-=txm;ew[:,bulk]-=twm;ac=C*vol*(gx*ex+gw*ew)
  ar=np.zeros((nx,nw));al=ar.copy();mr=ar.copy();ml=ar.copy();ar[:,:-1]+=ac[0];ar[:,1:]+=ac[2];al[:,:-1]+=np.roll(ac[1],1,axis=0);al[:,1:]+=np.roll(ac[3],1,axis=0);mr[:,:-1]+=rho*vol/4;mr[:,1:]+=rho*vol/4;ml[:,:-1]+=rho*np.roll(vol,1,axis=0)/4;ml[:,1:]+=rho*np.roll(vol,1,axis=0)/4;sig=mr/(mr+ml);px=np.sum(vm*((1-sig)*ar-sig*al),axis=1)
  aa=np.zeros((nx,nw));ab=aa.copy();ma=aa.copy();mb=aa.copy();aa[:,:-1]+=ac[0]+np.roll(ac[1],1,axis=0);ab[:,1:]+=ac[2]+np.roll(ac[3],1,axis=0);ma[:,:-1]+=rho*(vol+np.roll(vol,1,axis=0))/4;mb[:,1:]+=rho*(vol+np.roll(vol,1,axis=0))/4;sig=ma/(ma+mb);pw=np.sum(vm*((1-sig)*aa-sig*ab),axis=0);return px,pw
 ref=int(np.argmin(abs(x+cfg['detector_widths']*W)));det=int(np.argmin(abs(x-cfg['detector_widths']*W)));bottom=int(np.argmin(abs(xi+cfg['flux_w'])));top=int(np.argmin(abs(xi-cfg['flux_w'])));central=abs(xc)<W;boundary=abs(xc)>.9*L/2;checker=(-1.)**(np.arange(nx)[:,None]+np.arange(nw)[None,:]);checkmass=float(np.sum(mass*checker**2));cumulative=np.zeros(4);moments=np.zeros(2);negative=np.zeros(2);E0=None;strip0=None;far0=None;emax=0.;lmax=0.;bmax=0.;lastpower=np.zeros(4);half=None;oldcum=0.
 pred=quad(lambda zz:1/cg(H0*(1-delta*np.exp(-.5*(zz/W)**2)))-1/cg(H0),xstart,x[det],epsabs=1e-5)[0];emit(test='optical_comparator',geometric_optics_delay=pred,detector_x=float(x[det]),reference_x=float(x[ref]),xstart=xstart,scope='monochromatic continuum group speed; finite-bandwidth and spatial/time discretization retained separately')
 for step in range(steps+1):
  time=step*dt
  if step%cfg['observe_every']==0 or step==steps:
   en=energy(U,V,tx,zx,tw,zw);total=float(en.sum());strip=float(en[ref:det].sum());far=float(en[:,:bottom].sum()+en[:,top:].sum())
   if E0 is None:E0=total;strip0=strip;far0=far
   er=(total-E0)/E0;local=(strip-strip0-cumulative[0]+cumulative[1])/E0;flocal=(far-far0-cumulative[2]-cumulative[3])/E0;frac=float(en[boundary].sum()/E0);emax=max(emax,abs(er));lmax=max(lmax,abs(local),abs(flocal));bmax=max(bmax,frac)
   emit(test='sample',t=time,total_energy=total,relative_energy_error=er,strip_flux_closure=local,far_bulk_flux_closure=flocal,periodic_boundary_energy_fraction=frac,centroid=float(np.sum(xc*en.sum(axis=1))/total),bulk_energy_fraction=float(en[:,bulk].sum()/total),energy_left=float(en[xc<-W].sum()/E0),energy_middle=float(en[central].sum()/E0),energy_right=float(en[xc>W].sum()/E0),far_bulk_energy_fraction=far/E0,integrated_flux=cumulative.tolist(),integrated_negative_plane_flux=negative.tolist(),flux_time_moment=moments.tolist(),last_midpoint_power=lastpower.tolist(),checkerboard_kinetic=float(.5*np.sum(mass*V*checker)**2/checkmass),half_input_flux_time=half)
   if not np.isfinite(total) or abs(er)>cfg['energy_relative_stop'] or frac>cfg['boundary_limit']:emit(test='stop',reason='Hamiltonian/finite-state or boundary-contamination guard',t=time);save();raise RuntimeError('STOP: sharp numerical validity')
  if step==steps:break
  rx=np.zeros_like(J);rw=rx.copy();rx[:,bulk]=C*vol[:,bulk]*(tx+h*zx)/den;rw[:,bulk]=C*vol[:,bulk]*(tw+h*zw)/den;um=solve((mass*(U+h*V)+h*h*adj(rx,rw)).ravel()).reshape(nx,nw);vm=(um-U)/h;ux,uw=gradients(um);txm=(tx+h*zx+h*h*C/Ib*ux[:,bulk])/den;twm=(tw+h*zw+h*h*C/Ib*uw[:,bulk])/den
  px,pw=fluxes(vm,ux,uw,txm,twm);lastpower=np.array([px[ref],px[det],-pw[bottom],pw[top]]);oldcum=cumulative[1];cumulative+=dt*lastpower;moments+=dt*(time+dt/2)*lastpower[:2];negative+=dt*np.maximum(-lastpower[:2],0)
  if half is None and oldcum<E0/2<=cumulative[1]:half=float(time+dt*(E0/2-oldcum)/(cumulative[1]-oldcum))
  U,V,tx,zx,tw,zw=2*um-U,2*vm-V,2*txm-tx,2*(txm-tx)/h-zx,2*twm-tw,2*(twm-tw)/h-zw
 emit(test='completed',max_relative_energy_error=emax,max_local_flux_closure=lmax,max_boundary_energy_fraction=bmax,half_input_flux_time=half,conditional_flux_mean_arrival=float(moments[1]/cumulative[1]),reflected_plane_fraction=float(negative[0]/E0),transmitted_plane_fraction=float(cumulative[1]/E0));save()
if __name__=='__main__':main()
