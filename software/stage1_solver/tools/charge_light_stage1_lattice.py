"""Direct-coordinate moving contacts; substrate t, no modal truncation.
Econtact=sum G_j(t)/2 [q(t)+chi2-chi1-l_j(t).a]^2.
All prescribed-geometry work is counted, including -G e ldot.a.
"""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from mouth_torsion_power import MASS,SPRING,PLANES,spring_rows

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();cfg=json.loads(a.input.read_text());n=cfg['side'];nc=n**3;nd=15*nc
 rows=[]
 def emit(**r):
  rows.append(r);print(json.dumps(r),flush=True)
 def save():
  a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps({'config':cfg,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'rows':rows},indent=2)+'\n')
 mass=np.r_[np.tile(MASS,nc),1.,1.];sm=np.sqrt(mass)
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
 omega=cfg['omega_drive'];T=2*np.pi/omega;steps=int(np.ceil(2*T/cfg['dt']));dt=2*T/steps
 def edge(x,axis):return 15*np.ravel_multi_index(tuple(np.array(x)%n),(n,)*3)+axis
 def loop(y):return {edge((0,y,0),0):1.,edge((1,y,0),1):1.,edge((0,y+1,0),0):-1.,edge((0,y,0),1):-1.}
 p1,p2=loop(0),loop(1)
 emit(test='setup',dofs=nd+2,side=n,omega_min=float(np.sqrt(ev[ac].min())),omega_drive=omega,omega_roll=float(np.sqrt(8)),actual_dt=dt,zero_count=int(zero.sum()),time_variable='substrate t',baseline='force_live_band_cleanup.py, unchanged sparse exterior')
 for protocol in cfg['protocols']:
  eps=protocol.get('epsilon',0.);name=protocol['name'];kind=protocol['kind']
  base1={edge((0,0,0),0):1.} if kind=='open' else p1
  base2={edge((1,0,0),0):1.} if kind=='open' else p2
  ids=sorted(set(base1)|set(base2));ls=np.array([[p.get(i,0.) for i in ids] for p in (base1,base2)])
  pert=ids.index(edge((0,1,0),0)) if kind!='open' else 0
  def controls(t):
   z=np.pi*np.clip(t/T,0,1);env=np.sin(z)**4 if 0<t<T else 0.;ed=4*np.sin(z)**3*np.cos(z)*np.pi/T if 0<t<T else 0.
   q=cfg['amplitude']*env;qd=cfg['amplitude']*ed
   u=np.clip((t/T-.35)/.3,0,1);h=10*u**3-15*u**4+6*u**5;hd=(30*u*u-60*u**3+30*u**4)/(.3*T) if 0<u<1 else 0.
   gs=4*np.array([1-h,h]);gds=4*np.array([-hd,hd]);l=ls.copy();ld=np.zeros_like(l)
   if kind=='perturbed' and 0<u<1:
    l[0,pert]+=eps*np.sin(np.pi*u)**2;ld[0,pert]=eps*np.pi*np.sin(2*np.pi*u)/(.3*T)
   return q,qd,gs,gds,l,ld
  def force(t,x):
   q,qd,gs,gds,l,ld=controls(t);e=q+x[-1]-x[-2]-l@x[ids];ge=gs*e
   f=np.zeros_like(x);f[:nd]=-K@x[:nd];f[ids]+=ge@l;f[-2]+=sum(ge);f[-1]-=sum(ge)
   power=np.dot(ge,qd-ld@x[ids])+.5*np.dot(gds,e*e)
   return f,power
  x=np.zeros(nd+2);v=x.copy();f,power=force(0,x);work=0.;stride=max(1,steps//100);samples=[];errmax=0.
  for it in range(steps+1):
   t=it*dt
   # Conservation stop checked every step, raw state summary emitted before stopping.
   q,qd,gs,gds,l,ld=controls(t);e=q+x[-1]-x[-2]-l@x[ids];contact=.5*np.dot(gs,e*e)
   total=.5*np.dot(mass*v,v)+.5*np.dot(x[:nd],K@x[:nd])+contact;err=float(total-work);errmax=max(errmax,abs(err))
   failed=not np.isfinite(total) or abs(err)>cfg['energy_work_stop_absolute']
   if it%stride==0 or it==steps or failed:
    yy=np.fft.fftn((sm[:nd]*x[:nd]).reshape(n,n,n,15),axes=(0,1,2),norm='ortho').reshape(nc,15);vv=np.fft.fftn((sm[:nd]*v[:nd]).reshape(n,n,n,15),axes=(0,1,2),norm='ortho').reshape(nc,15)
    yc=np.einsum('nij,ni->nj',Q.conj(),yy);vc=np.einsum('nij,ni->nj',Q.conj(),vv);en=.5*(abs(vc)**2+np.maximum(ev,0)*abs(yc)**2)
    ez=float(.5*np.sum(abs(vc[zero])**2));ea=float(en[ac].sum());eg=float(en[~(zero|ac)].sum());er=float(.5*sum(v[-2:]**2))
    # Direct divergence of applied edge torque, independent of eigenvectors.
    tor=np.zeros((nc,3));ge=gs*e
    for ii,val in zip(ids,ge@l):tor[ii//15,ii%15]+=val
    tor=tor.reshape(n,n,n,3);div=np.zeros((n,n,n))
    for ax in range(3):div+=tor[...,ax]-np.roll(tor[...,ax],1,axis=ax)
    row=dict(test='sample',protocol=name,t=float(t),T=T,E_zero=ez,E_transverse=ea,E_gapped=eg,E_roll=er,E_contact=float(contact),total=float(total),work=float(work),energy_work_error=err,partition_error=float(total-ez-ea-eg-er-contact),edge_torque_divergence_norm=float(np.linalg.norm(div)),zero_displacement_squared=float(np.sum(abs(yc[zero])**2)),transverse_over_zero=ea/ez if ez>0 else None)
    emit(**row);samples.append(row)
   if failed:
    emit(test='stop',reason='numerical conservation/finite-state stop',protocol=name,t=t);save();raise RuntimeError('STOP: lattice energy/work error or nonfinite state')
   if it==steps:break
   vn=v+.5*dt*f/mass;xn=x+dt*vn;fn,pn=force(t+dt,xn);v=vn+.5*dt*fn/mass;x=xn;f=fn;work+=.5*dt*(power+pn);power=pn
  post=[s for s in samples if s['t']>=T];tt=np.array([s['t']-T for s in post]);ez=np.array([s['E_zero'] for s in post]);ea=np.array([s['E_transverse'] for s in post]);fit=np.polyfit(tt,[s['zero_displacement_squared'] for s in post],2)
  mean=lambda x:float(np.trapz(x,tt)/(tt[-1]-tt[0]))
  emit(test='summary',protocol=name,epsilon=eps,post_E_zero=mean(ez),post_E_transverse=mean(ea),post_transverse_over_zero=mean(ea)/mean(ez) if mean(ez)>0 else None,zero_energy_range=[float(ez.min()),float(ez.max())],drift_quadratic_coefficient=float(fit[0]),twice_mean_zero_energy=2*mean(ez),max_energy_work_error=errmax,final_roll_energy=samples[-1]['E_roll'],max_torque_divergence=max(s['edge_torque_divergence_norm'] for s in samples),steps=steps)
  save()
 save()
if __name__=='__main__':main()
