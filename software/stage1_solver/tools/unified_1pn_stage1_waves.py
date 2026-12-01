"""Live spectral PDE with the literal spatially divergence-free stress control.
T_ij=epsilon_ikm epsilon_jln partial_k partial_l[Q_mn(t) g_sigma].
This source cannot test ordinary mass-quadrupole power or vector emission.
No source substitution, no target physics assertions. Substrate time only.
"""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
from scipy.fft import irfftn
from scipy.ndimage import map_coordinates

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();cfg=json.loads(a.input.read_text());rows=[]
 def emit(test,**kw):
  rr={'test':test,**kw};rows.append(rr);print(json.dumps(rr),flush=True)
 N=cfg['N'];L=cfg['L'];dx=L/N;vol=L**3;G=cfg['G'];dt=cfg['dt'];end=cfg['time_end'];om=cfg['omega'];sig=cfg['sigma'];amp=cfg['amplitude'];ramp=cfg['ramp_time'];cr=cfg['c_gw'];cs=cfg['c_s'];kd=cfg['K_div_over_K'];shape=(N,N,N//2+1)
 ks=[2*np.pi*np.fft.fftfreq(N,dx),2*np.pi*np.fft.fftfreq(N,dx),2*np.pi*np.fft.rfftfreq(N,dx)];kk=np.array(np.broadcast_arrays(ks[0][:,None,None],ks[1][None,:,None],ks[2][None,None,:]));k2=np.sum(kk**2,axis=0);kn=np.sqrt(k2);nh=np.divide(kk,kn[None],out=np.zeros_like(kk),where=kn[None]>0);wgt=np.ones(shape);wgt[:,:,1:]=2;g=np.exp(-sig*sig*k2/2)
 cross=np.zeros((3,3)+shape);cross[0,1]=-kk[2];cross[0,2]=kk[1];cross[1,0]=kk[2];cross[1,2]=-kk[0];cross[2,0]=-kk[1];cross[2,1]=kk[0]
 Qs=[np.diag([1.,-1.,0.]),np.array([[0.,1.,0.],[1.,0.,0.],[0.,0.,0.]])];sources=[];div_res=[]
 for Q in Qs:
  T=-np.einsum('im...,mn,jn...->ij...',cross,Q,cross,optimize=True)*g
  div_res.append(float(np.max(np.abs(np.einsum('i...,ij...->j...',kk,T)))))
  tr=sum(T[i,i] for i in range(3));S=T.copy()
  for i in range(3):S[i,i]-=tr/3
  Sn=np.einsum('ij...,j...->i...',S,nh);qn=np.sum(Sn*nh,axis=0);v=Sn-qn[None]*nh
  S0=1.5*qn[None,None]*(np.einsum('i...,j...->ij...',nh,nh)-np.eye(3)[:,:,None,None,None]/3)
  S1=np.einsum('i...,j...->ij...',nh,v)+np.einsum('i...,j...->ij...',v,nh);S2=S-S0-S1;sources.append([S2,S1,S0])
 SA=np.array(sources[0]);SB=np.array(sources[1]);del sources,cross,T,S,Sn,S0,S1,S2
 AA=np.sum(SA*SA,axis=(1,2));AB=np.sum(SA*SB,axis=(1,2));BB=np.sum(SB*SB,axis=(1,2));speeds=np.array([cr,cr*np.sqrt(1+kd/2),cr*np.sqrt(1+2*kd/3)]);freq2=speeds[:,None,None,None]**2*k2
 emit('setup',N=N,L=L,dx=dx,dt=dt,c_gw=cr,c_s=cs,c_gamma=cfg['c_gamma'],source_divergence_residual=div_res,source_norm_by_helicity=[float(np.sum(wgt*x)/vol) for x in AA],T1_speeds=speeds.tolist(),physical_mass_quadrupole_second_derivative=0,scope='Spatial stress double curl with zero time-dependent T00,T0i is exactly conserved. Five T1 DOFs are retained; source vector overlap can vanish. T2 TT projection is imposed, not emergent.')
 if N%2!=1 or not np.isfinite(AA).all():raise RuntimeError('Geometry/finiteness guard after raw setup')
 # Shared helicity-2 propagation is the same PDE in T2 and T1; no duplicate evolution.
 qa=np.zeros((3,)+shape);qb=qa.copy();va=qa.copy();vb=qa.copy();sphi=np.zeros(shape);spv=sphi.copy();fsc2=cs*cs*k2
 work=np.zeros(3);swork=0.;maxerr=0.;history=[];snapshots=[]
 angles=[(th,ph) for th in [0.,np.pi/6,np.pi/3,np.pi/2] for ph in [0.,np.pi/4]]
 detector=[]
 for rad in cfg['radii']:
  detector.append((rad,0.,0.))
 for th,ph in angles:detector.append((cfg['angular_radius'],th,ph))
 pos=np.array([[r*np.sin(th)*np.cos(ph),r*np.sin(th)*np.sin(ph),r*np.cos(th)] for r,th,ph in detector]);coords=(pos/dx)%N
 eplus=[];ecross=[]
 for r,th,ph in detector:
  et=np.array([np.cos(th)*np.cos(ph),np.cos(th)*np.sin(ph),-np.sin(th)]);ep=np.array([-np.sin(ph),np.cos(ph),0.]);eplus.append((np.outer(et,et)-np.outer(ep,ep))/2);ecross.append((np.outer(et,ep)+np.outer(ep,et))/2)
 eplus=np.array(eplus);ecross=np.array(ecross)
 def drive(t):
  z=np.clip(t/ramp,0,1);en=10*z**3-15*z**4+6*z**5
  return amp*en*np.cos(om*t),amp*en*np.sin(om*t)
 def energy(q1,q2,v1,v2):
  return np.sum(wgt[None]*(AA*(v1*v1+freq2*q1*q1)+2*AB*(v1*v2+freq2*q1*q2)+BB*(v2*v2+freq2*q2*q2)),axis=(1,2,3))/(64*np.pi*G*vol)
 for step in range(1,int(round(end/dt))+1):
  t=step*dt;fa,fb=drive(t-dt/2);FA=16*np.pi*G*fa;FB=16*np.pi*G*fb;den=1+dt*dt*freq2/4
  na=((1-dt*dt*freq2/4)*qa+dt*va+dt*dt*FA/2)/den;nb=((1-dt*dt*freq2/4)*qb+dt*vb+dt*dt*FB/2)/den
  da=na-qa;db=nb-qb
  work+=np.sum(wgt[None]*(fa*(AA*da+AB*db)+fb*(AB*da+BB*db)),axis=(1,2,3))/(2*vol)
  va+=dt*(FA-freq2*(qa+na)/2);vb+=dt*(FB-freq2*(qb+nb)/2);qa=na;qb=nb
  Fs=4*np.pi*G*fa*g;ns=((1-dt*dt*fsc2/4)*sphi+dt*spv+dt*dt*Fs/2)/(1+dt*dt*fsc2/4);swork+=float(np.sum(wgt*(fa*g)*(ns-sphi))/vol);spv+=dt*(Fs-fsc2*(sphi+ns)/2);sphi=ns
  if step%cfg['observe_every']==0 or step==int(round(end/dt)):
   en=energy(qa,qb,va,vb);sen=float(np.sum(wgt*(spv*spv+fsc2*sphi*sphi))/(8*np.pi*G*vol));err=float(max(np.max(abs(en-work))/max(np.max(abs(work)),1e-30),abs(sen-swork)/max(abs(swork),1e-30)));maxerr=max(maxerr,err)
   emit('wave_energy',t=t,T1_energy_helicity=en.tolist(),T1_source_work_helicity=work.tolist(),T2_TT_energy=float(en[0]),T2_TT_work=float(work[0]),scalar_energy=sen,scalar_work=swork,energy_work_relative_error=err,periodic_net_boundary_flux=0.)
   # Field values on detectors, using the live grid, not a far-zone formula.
   fields=np.zeros((3,3,len(detector)));t1det=np.zeros_like(fields)
   for i in range(3):
    for j in range(i,3):
     hk=SA[0,i,j]*qa[0]+SB[0,i,j]*qb[0];grid=irfftn(hk,s=(N,N,N))*N**3/vol;vals=map_coordinates(grid,coords.T,order=3,mode='grid-wrap');fields[i,j]=fields[j,i]=vals
     hk=np.sum(SA[:,i,j]*qa+SB[:,i,j]*qb,axis=0);grid=irfftn(hk,s=(N,N,N))*N**3/vol;vals=map_coordinates(grid,coords.T,order=3,mode='grid-wrap');t1det[i,j]=t1det[j,i]=vals
   scalargrid=irfftn(sphi,s=(N,N,N))*N**3/vol;sv=map_coordinates(scalargrid,coords.T,order=3,mode='grid-wrap')
   hp=np.einsum('dij,ijd->d',eplus,fields);hx=np.einsum('dij,ijd->d',ecross,fields);lp=np.einsum('dij,ijd->d',eplus,t1det)
   history.append({'t':t,'plus':hp.tolist(),'cross':hx.tolist(),'T1_plus':lp.tolist(),'scalar':sv.tolist()})
   a.output.write_text(json.dumps({'config':cfg,'rows':rows,'history':history},indent=2)+'\n')
   if not np.isfinite(en).all() or err>cfg['conservation_limit']:raise RuntimeError('Driven-PDE conservation stop after raw emission')
 # Harmonic fits restricted by retarded time; no continuum-target acceptance check.
 times=np.array([q['t'] for q in history]);hplus=np.array([q['plus'] for q in history]);hcross=np.array([q['cross'] for q in history]);scalar=np.array([q['scalar'] for q in history]);fits=[]
 for j,(r,th,ph) in enumerate(detector):
  mask=times>r/cr+ramp+2*sig/cr;tt=times[mask];mat=np.array([np.cos(om*tt),np.sin(om*tt),np.ones(len(tt))]).T
  out={'r':r,'theta':th,'phi':ph,'window':tt.tolist(),'cycles_in_window':float((tt[-1]-tt[0])*om/(2*np.pi)) if len(tt)>1 else 0.}
  for name,field in [('plus',hplus),('cross',hcross),('scalar',scalar)]:
   co=np.linalg.lstsq(mat,field[mask,j],rcond=None)[0];out[name+'_amplitude']=float(np.hypot(co[0],co[1]));out[name+'_fit_residual']=float(np.sqrt(np.mean((mat@co-field[mask,j])**2)))
  fits.append(out);emit('detector_fit',**out)
 # On-shell double-curl source equals +k^2 Q_TT (up to the common sign).
 # For Q=A diag(cos,-cos,0)+A offdiag(sin), Q_ij'''Q_ij'''=2 A^2 omega^6.
 Pstress=8*G*amp*amp*om**6/(5*cr**9)*np.exp(-sig*sig*om*om/cr**2)
 emit('source_specific_radiation',stress_far_zone_power=Pstress,ordinary_mass_quadrupole_power=0,gaussian_form_factor=np.exp(-sig*sig*om*om/cr**2),scope='Stress-multipole analytic benchmark only: TT on-shell source k^2 Q_TT gives radiation although the ordinary mass quadrupole is constant. No claim this verifies a conserved orbiting mass binary quadrupole formula. Detector fits include finite-radius and finite-window errors.',max_energy_work_error=maxerr)
 out={'base_commit':cfg['base_commit'],'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'input_sha256':hashlib.sha256(a.input.read_bytes()).hexdigest(),'config':cfg,'rows':rows,'detectors':detector,'history':history,'fits':fits};a.output.write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
