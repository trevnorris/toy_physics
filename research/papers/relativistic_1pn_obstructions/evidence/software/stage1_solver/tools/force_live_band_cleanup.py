"""Direct-coordinate live lattice with in-band forcing and smooth detachment.
All dynamics use substrate t; no production states or truncated evolution modes.
"""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from mouth_torsion_power import MASS,SPRING,PLANES,spring_rows

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--side',type=int,default=32);ap.add_argument('--dt',type=float,default=.04);ap.add_argument('--protocols',nargs='+',default=['harmonic','pulse','detach']);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
 n=a.side;nc=n**3;nd=15*nc;mass=np.r_[np.tile(MASS,nc),1.,1.];sm=np.sqrt(mass)
 coords=np.indices((n,n,n)).reshape(3,-1).T;cells=np.arange(nc);rr=[];cc=[];dd=[]
 for plane,(i,j) in enumerate(PLANES):
  for corner,(axis,sign,shift) in enumerate(((i,1,None),(j,1,i),(i,-1,j),(j,-1,None))):
   row=12*cells+4*plane+corner;xx=coords.copy()
   if shift is not None:xx[:,shift]=(xx[:,shift]+1)%n
   neighbor=np.ravel_multi_index(xx.T,(n,n,n))
   for col,val in [(15*cells+3+4*plane+corner,-1),(15*cells+3+4*plane+(corner+1)%4,1),(15*neighbor+axis,-sign)]:rr.append(row);cc.append(col);dd.append(np.full(nc,val))
 S=coo_matrix((np.concatenate(dd),(np.concatenate(rr),np.concatenate(cc))),shape=(12*nc,nd)).tocsr();K=(SPRING*S.T@S).tocsr();del S,rr,cc,dd
 ks=2*np.pi*np.fft.fftfreq(n);kv=np.stack(np.meshgrid(ks,ks,ks,indexing='ij'),axis=-1).reshape(-1,3)
 mats=np.array([spring_rows(k)[0]/np.sqrt(MASS) for k in kv]);dyn=SPRING*np.swapaxes(mats.conj(),1,2)@mats;del mats
 ev,Q=np.linalg.eigh(dyn);del dyn
 zero=ev<1e-9;ac=np.zeros_like(zero)
 for j in range(1,nc):ac[j,np.flatnonzero(~zero[j])[:2]]=True
 positive=ev[ac];wmin=float(np.sqrt(positive.min()));drive_index=np.ravel_multi_index((0,2,0),(n,n,n));omega=float(np.sqrt(ev[drive_index,np.flatnonzero(ac[drive_index])[0]]));roll=np.sqrt(8.)
 # Mass-normalized bare null projector applied to a unit physical contact vector.
 b=np.zeros((nc,15),complex);b[:,0]=-1/np.sqrt(2*nc)
 bcoef=np.einsum('nij,ni->nj',Q.conj(),b)*zero
 bnorm=float(np.sum(abs(bcoef)**2)+2)
 rows=[]
 def emit(**r):rows.append(r);print(json.dumps(r),flush=True)
 emit(test='setup',side=n,dofs=nd+2,dt=a.dt,omega_min=wmin,omega_drive=omega,omega_roll=roll,drive_over_roll=omega/roll,drive_over_min=omega/wmin,band_max=float(np.sqrt(positive.max())),bare_null_count=int(zero.sum()),null_contact_norm=bnorm)
 assert wmin<omega<.15*roll
 for protocol in a.protocols:
  T=(4 if protocol=='harmonic' else 1)*2*np.pi/omega;steps=int(np.ceil(2*T/a.dt));dt=2*T/steps
  def controls(t):
   z=np.pi*np.clip(t/T,0,1);env=np.sin(z)**4 if 0<t<T else 0.;ed=4*np.sin(z)**3*np.cos(z)*np.pi/T if 0<t<T else 0.
   q=.001*env;qd=.001*ed
   if protocol=='harmonic':q,qd=q*np.sin(omega*t),qd*np.sin(omega*t)+q*omega*np.cos(omega*t)
   G=4.;gd=0.
   if protocol=='detach':
    u=np.clip((t/T-.35)/.3,0,1);smooth=10*u**3-15*u**4+6*u**5
    G=4*(1-smooth);gd=-4*(30*u**2-60*u**3+30*u**4)/(.3*T) if 0<u<1 else 0.
   return q,qd,G,gd
  def force(t,x):
   q,qd,G,gd=controls(t);e=q+x[-1]-x[-2]-x[0];f=np.zeros_like(x);f[:nd]=-K@x[:nd];f[0]+=G*e;f[-2]+=G*e;f[-1]-=G*e
   return f, G*e*qd+.5*gd*e*e
  x=np.zeros(nd+2);v=x.copy();f,power=force(0,x);work=0.;stride=max(1,steps//160)
  for it in range(steps+1):
   t=it*dt
   if it%stride==0 or it==steps:
    yy=np.fft.fftn((sm[:nd]*x[:nd]).reshape(n,n,n,15),axes=(0,1,2),norm='ortho').reshape(nc,15)
    vv=np.fft.fftn((sm[:nd]*v[:nd]).reshape(n,n,n,15),axes=(0,1,2),norm='ortho').reshape(nc,15)
    yc=np.einsum('nij,ni->nj',Q.conj(),yy);vc=np.einsum('nij,ni->nj',Q.conj(),vv)
    en=.5*(abs(vc)**2+np.maximum(ev,0)*abs(yc)**2);ez=float(.5*np.sum(abs(vc[zero])**2));ea=float(en[ac].sum());eg=float(en[~(zero|ac)].sum())
    overlap=np.vdot(bcoef,vc*zero).real-v[-2]+v[-1];coupled=.5*(2*ez+sum(v[-2:]**2)-overlap**2/bnorm)
    q,qd,G,gd=controls(t);contact=.5*G*(q+x[-1]-x[-2]-x[0])**2;er=.5*sum(v[-2:]**2);total=.5*np.dot(mass*v,v)+.5*np.dot(x[:nd],K@x[:nd])+contact
    emit(test='sample',protocol=protocol,T=T,t=t,G=G,q=q,bare_zero_kinetic=ez,transverse=ea,gapped=eg,roll=er,contact=contact,total=float(total),work=float(work),energy_error=float(total-work),partition_error=float(total-ez-ea-eg-er-contact),coupled_null_kinetic_if_fixed=float(coupled),bare_zero_displacement_norm=float(np.linalg.norm(yc[zero])),transverse_over_bare_zero=ea/ez if ez>0 else None)
    assert abs(total-ez-ea-eg-er-contact)<1e-12
   if it==steps:break
   vn=v+.5*dt*f/mass;xn=x+dt*vn;fn,pn=force(t+dt,xn);v=vn+.5*dt*fn/mass;x=xn;f=fn;work+=.5*dt*(power+pn);power=pn
  emit(test='protocol_done',protocol=protocol,steps=steps,actual_dt=dt)
 a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps({'rows':rows},indent=2)+'\n')
if __name__=='__main__':main()
