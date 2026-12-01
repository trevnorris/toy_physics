"""Real-coordinate 32^3 spring lattice with history-sheet rest-angle shifts.
The two extra site rolls remain free and unforced. Static preparation may solve
in Fourier space; no modes are removed during time evolution.
"""
import argparse,json,hashlib,sys
from pathlib import Path
sys.dont_write_bytecode=True
PACKAGE=Path(__file__).resolve().parents[4]
sys.path.insert(0,str(PACKAGE/'evidence/software/stage1_solver/tools'))
sys.path.insert(0,str(PACKAGE/'calculations/option_b/pass4/attachment'))
from attachment_null_split import stage2_split
import numpy as np
from scipy.sparse import coo_matrix
from scipy.special import erf
from mouth_torsion_power import MASS,SPRING,PLANES,spring_rows

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();cfg=json.loads(a.input.read_text());
 if a.output.exists():raise SystemExit('Existing output: no implicit replay')
 baseline=json.loads((PACKAGE/'evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_monopole.json').read_text());diagnostics=[]
 n=cfg['side'];nc=n**3;nd=15*nc;q=cfg['charge'];T=cfg['T'];rows=[]
 def emit(**r):rows.append(r);print(json.dumps(r),flush=True)
 def save():a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps({'config':cfg,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'rows':rows,'pass6_diagnostics':diagnostics,'authorship':'Author-written post-baseline instrumented rest-offset control; not independently reviewed'},indent=2)+'\n')
 mass=np.r_[np.tile(MASS,nc),1.,1.];sm=np.sqrt(mass);coords=np.indices((n,n,n)).reshape(3,-1).T;cells=np.arange(nc);rr=[];cc=[];dd=[]
 for plane,(i,j) in enumerate(PLANES):
  for corner,(axis,sign,shift) in enumerate(((i,1,None),(j,1,i),(i,-1,j),(j,-1,None))):
   row=12*cells+4*plane+corner;xx=coords.copy()
   if shift is not None:xx[:,shift]=(xx[:,shift]+1)%n
   neighbor=np.ravel_multi_index(xx.T,(n,n,n))
   for col,val in [(15*cells+3+4*plane+corner,-1),(15*cells+3+4*plane+(corner+1)%4,1),(15*neighbor+axis,-sign)]:rr.append(row);cc.append(col);dd.append(np.full(nc,val))
 S=coo_matrix((np.concatenate(dd),(np.concatenate(rr),np.concatenate(cc))),shape=(12*nc,nd)).tocsr();K=(SPRING*S.T@S).tocsr();del rr,cc,dd
 ks=2*np.pi*np.fft.fftfreq(n);kv=np.stack(np.meshgrid(ks,ks,ks,indexing='ij'),axis=-1).reshape(-1,3);mats=np.array([spring_rows(k)[0]/np.sqrt(MASS) for k in kv]);dyn=SPRING*np.swapaxes(mats.conj(),1,2)@mats;del mats
 ev,Q=np.linalg.eigh(dyn);del dyn;zero=ev<1e-9;ac=np.zeros_like(zero)
 for j in range(1,nc):ac[j,np.flatnonzero(~zero[j])[:2]]=True
 gaps=~(zero|ac);divsymbol=1-np.exp(-1j*kv);physical_edges=Q[:,:3,:]/np.sqrt(MASS[:3])[None,:,None]
 divmodes=np.einsum('ni,nij->nj',divsymbol,physical_edges)
 edge_norm=np.linalg.norm(physical_edges,axis=1)
 diagnostics.append(dict(test='lattice_gap',grid_side=n,grid_points=nc,I_edge=float(MASS[0]),J_corner=float(MASS[3]),K_spring=SPRING,
  optical_minimum_omega=float(np.sqrt(ev[gaps].min())),acoustic_maximum_omega=float(np.sqrt(ev[ac].max())),
  drive_omega=0.2765604075652983,gap_over_drive=float(np.sqrt(ev[gaps].min())/0.2765604075652983),
  max_acoustic_edge_divergence=float(np.max(abs(divmodes[ac]))),
  max_acoustic_relative_edge_divergence=float(np.max(abs(divmodes[ac])/edge_norm[ac])),
  scope='All 32^3 Fourier wavevectors; two lowest positive modes at nonzero k classified acoustic. No continuum-zone extremum claim beyond sampled grid.'))
 print(json.dumps(diagnostics[-1]),flush=True);save()
 inv=np.zeros_like(ev);inv[~zero]=1/ev[~zero]
 def modal(y):
  fy=np.fft.fftn(y.reshape(n,n,n,15),axes=(0,1,2),norm='ortho').reshape(nc,15)
  return np.einsum('nij,ni->nj',Q.conj(),fy)
 def equilibrium(offset):
  rhs=SPRING*(S.T@offset)/sm[:nd];coef=modal(rhs)*inv;fy=np.einsum('nij,nj->ni',Q,coef);xx=np.fft.ifftn(fy.reshape(n,n,n,15),axes=(0,1,2),norm='ortho').real.ravel()/sm[:nd]
  ext=S@xx-offset;return xx,float(.5*SPRING*np.dot(ext,ext)),float(np.linalg.norm(K@xx-SPRING*(S.T@offset)))
 def curl_edge(flat):
  edge=flat[:nd].reshape(n,n,n,15)[...,:3];F=np.empty((n,n,n,3))
  for pl,(i,j) in enumerate(PLANES):F[...,pl]=edge[...,i]+np.roll(edge[...,j],-1,axis=i)-np.roll(edge[...,i],-1,axis=j)-edge[...,j]
  return F
 normals=(2,0,1)
 def divergence(F):return sum(np.roll(F[...,p],-1,axis=ax)-F[...,p] for p,ax in enumerate(normals))
 c0=(n//2-2,n//2,n//2);c1=(n//2,n//2,n//2);c2=(n//2+1,n//2,n//2);base=np.zeros((n,n,n,3));base[c1+(1,)]=-q;base[(n//2-1,n//2,n//2,1)]=-q;hop=(n//2+1,n//2,n//2,1)
 emit(test='setup',dofs=nd+2,side=n,T=T,charge=q,dt=cfg['dt'],zero_modes=int(zero.sum()),initial_negative_cube=c0,initial_positive_cube=c1,final_positive_cube=c2,source_law='E=K/2 ||S x-offset(t)||^2; D_EM=curl a+D_string, sum_corner(offset)=D_string',time='substrate t')
 for protocol in cfg['protocols']:
  steps=int(np.ceil(2*T/cfg['dt']));dt=2*T/steps;stride=max(1,steps//90)
  if protocol=='M3_gaussian':
   sig=cfg['sigma'];center=n/2+.5;xx=np.arange(n)
   def cdf(z):return .5*(1+erf(z/(np.sqrt(2)*sig)))
   def cellmass(X):return sum(cdf(xx+1-X+im*n)-cdf(xx-X+im*n) for im in (-2,-1,0,1,2))
   yz=cellmass(center)[:,None]*cellmass(center)[None,:];px0=cellmass(center);rho0=q*px0[:,None,None]*yz[None,:,:]-q/nc
   rh=np.fft.fftn(rho0);g=[np.exp(1j*kv[:,ax].reshape(n,n,n))-1 for ax in normals];norm=sum(abs(gp)**2 for gp in g);norm[0,0,0]=1
   d0=np.stack([np.fft.ifftn(np.conj(gp)*rh/norm).real for gp in g],axis=-1)
  def controls(t):
   u=np.clip(t/T,0,1);h=10*u**3-15*u**4+6*u**5;hd=(30*u*u-60*u**3+30*u**4)/T if 0<u<1 else 0.
   if protocol=='M3_gaussian':
    X=center+2*h;Xd=2*hd;integ=sum(cdf(xx-center+im*n)-cdf(xx-X+im*n) for im in (-2,-1,0,1,2));dens=sum(np.exp(-.5*((xx-X+im*n)/sig)**2)/(np.sqrt(2*np.pi)*sig) for im in (-2,-1,0,1,2))
    ds=d0.copy();ds[...,1]-=q*integ[:,None,None]*yz[None,:,:];dsd=np.zeros_like(ds);dsd[...,1]=-q*Xd*dens[:,None,None]*yz[None,:,:]
    charge=q*cellmass(X)[:,None,None]*yz[None,:,:]-q/nc
    charged=q*Xd*(dens-np.roll(dens,-1))[:,None,None]*yz[None,:,:]
   else:
    ds=base.copy();ds[hop]-=q*h;dsd=np.zeros_like(ds);dsd[hop]=-q*hd;charge=np.zeros((n,n,n));charge[c0]=-q;charge[c1]=q*(1-h);charge[c2]=q*h;charged=np.zeros_like(charge);charged[c1]=-q*hd;charged[c2]=q*hd
   off=np.repeat((ds/4)[...,None],4,axis=-1);offd=np.repeat((dsd/4)[...,None],4,axis=-1)
   if protocol=='M2_single_spring':
    off[hop+(slice(None),)]=0;off[hop+(0,)]=ds[hop];offd[hop+(slice(None),)]=0;offd[hop+(0,)]=dsd[hop]
   return ds,dsd,off.ravel(),offd.ravel(),charge,charged
  _,_,off0,_,_,_=controls(0);x0,E0,res0=equilibrium(off0);_,_,off1,_,_,_=controls(T);xf,Ef,resf=equilibrium(off1)
  emit(test='static',protocol=protocol,initial_energy=E0,final_equilibrium_energy=Ef,delta_static=Ef-E0,initial_force_residual=res0,final_force_residual=resf)
  def force(t,x):
   _,_,off,offd,_,_=controls(t);ext=S@x[:nd]-off;f=np.zeros_like(x);f[:nd]=-SPRING*(S.T@ext);return f,float(-SPRING*np.dot(ext,offd))
  x=np.r_[x0,0.,0.];v=np.zeros_like(x);f,powr=force(0,x);work=0.;ss=[];emax=0.
  for it in range(steps+1):
   tt=it*dt;ds,dsd,off,offd,rhoe,rhod=controls(tt);ext=S@x[:nd]-off;energy=float(.5*np.dot(mass*v,v)+.5*SPRING*np.dot(ext,ext));err=energy-E0-work;emax=max(emax,abs(err));failed=not np.isfinite(energy) or abs(err)>cfg['energy_stop_absolute']
   if it%stride==0 or it==steps or failed:
    D=curl_edge(x)+ds;Dd=curl_edge(v)+dsd;current=-dsd;amp=curl_edge(v)-current-Dd
    vc=modal(sm[:nd]*v[:nd]);yc=modal(sm[:nd]*(x[:nd]-xf));ens=.5*(abs(vc)**2+np.maximum(ev,0)*abs(yc)**2);ez=float(.5*np.sum(abs(vc[zero])**2));et=float(ens[ac].sum());eg=float(ens[~(zero|ac)].sum())
    realv=v[:nd].reshape(nc,15);corner=.5*float(np.sum(realv[:,3:].reshape(nc,3,4).sum(axis=2)**2/4));corner0=.5*float(np.sum(realv[:,3:].reshape(nc,3,4).sum(axis=2).sum(axis=0)**2/(4*nc)));zero0=.5*float(np.sum(abs(vc[0,zero[0]])**2));harmonic=zero0-corner0;long=ez-corner-harmonic
    sample=dict(test='sample',protocol=protocol,t=tt,T=T,energy=energy,work=work,energy_work_error=err,Gauss_max=float(np.max(abs(divergence(D)-rhoe))),continuity_max=float(np.max(abs(rhod+divergence(current)))),Ampere_max=float(np.max(abs(amp))),rho_c1=float(divergence(D)[c1]),rho_c2=float(divergence(D)[c2]),total_charge=float(np.sum(rhoe)),E_zero=ez,E_corner_zero=corner,E_longitudinal_zero=long,E_harmonic_zero=harmonic,E_transverse=et,E_gapped=eg,E_roll=float(.5*np.dot(v[-2:],v[-2:])),zero_displacement_squared=float(np.sum(abs(modal(sm[:nd]*x[:nd])[zero])**2)),energy_minus_final_static=energy-Ef)
    emit(**sample);ss.append(sample)
    split=stage2_split(v,vc,zero,Q,sm,n,nc,nd,K)
    diagnostics.append(dict(test='divergence_sample',protocol=protocol,t=tt,T=T,**split))
    print(json.dumps(diagnostics[-1]),flush=True)
   if failed:emit(test='stop',protocol=protocol,t=tt,reason='energy/work or finite-state guard');save();raise RuntimeError('STOP: lattice numerical conservation')
   if it==steps:break
   vn=v+.5*dt*f/mass;xn=x+dt*vn;fn,pn=force(tt+dt,xn);v=vn+.5*dt*fn/mass;x=xn;f=fn;work+=dt*(powr+pn)/2;powr=pn
  post=[r for r in ss if r['t']>=T];times=np.array([r['t']-T for r in post]);mean=lambda key:float(np.trapz([r[key] for r in post],times)/(times[-1]-times[0]));fit=np.polyfit(times,[r['zero_displacement_squared'] for r in post],2)
  emit(test='summary',protocol=protocol,actual_dt=dt,post_E_zero=mean('E_zero'),post_E_transverse=mean('E_transverse'),post_E_gapped=mean('E_gapped'),post_E_corner_zero=mean('E_corner_zero'),post_E_longitudinal_zero=mean('E_longitudinal_zero'),post_E_harmonic_zero=mean('E_harmonic_zero'),drift_quadratic_coefficient=float(fit[0]),twice_Ezero=2*mean('E_zero'),max_energy_work_error=emax,max_Gauss=max(r['Gauss_max'] for r in ss),max_continuity=max(r['continuity_max'] for r in ss),max_Ampere=max(r['Ampere_max'] for r in ss),delta_static=Ef-E0,final_work=work)
  dd=[z for z in diagnostics if z['test']=='divergence_sample' and z['protocol']==protocol and z['t']>=T]
  velocity=np.sqrt(2*mean('E_transverse')/MASS[0])
  normmean=lambda key:float(np.trapz([z[key] for z in dd],times)/(times[-1]-times[0]))
  raw=normmean('edge_velocity_divergence_l2');null=normmean('bare_null_edge_velocity_divergence_l2')
  diagnostics.append(dict(test='normalized_divergence',protocol=protocol,window=[float(post[0]['t']),float(post[-1]['t'])],samples=len(post),
   transverse_energy_speed_scale=float(velocity),post_E_transverse=mean('E_transverse'),raw_divergence_l2=raw,null_divergence_l2=null,
   raw_divergence_normalized=float(raw/velocity),null_divergence_normalized=float(null/velocity),
   definition='a_lat times trapezoidal post-drive mean L2 divergence / sqrt(2 mean(E_transverse)/I_edge), a_lat=1; energy scale is not an edge norm'))
  print(json.dumps(diagnostics[-1]),flush=True);save()
 old=baseline['rows'];comparisons=[]
 for i,(new,prior) in enumerate(zip(rows,old)):
  delta={key:abs(new[key]-value) for key,value in prior.items() if isinstance(value,(int,float)) and isinstance(new.get(key),(int,float))}
  comparisons.append(dict(row=i,test=prior['test'],protocol=prior.get('protocol'),max_absolute_discrepancy=max(delta.values(),default=0),field_discrepancies=delta,all_other_fields_equal=all(new.get(key)==value for key,value in prior.items() if key not in delta)))
 diagnostics.append(dict(test='baseline_comparison',new_rows=len(rows),baseline_rows=len(old),rows= comparisons,
  maximum_absolute_discrepancy=max(z['max_absolute_discrepancy'] for z in comparisons),
  statement='Descriptive full baseline-row comparison; no target-agreement assertion'))
 print(json.dumps({k:v for k,v in diagnostics[-1].items() if k!='rows'}),flush=True)
 diagnostics.append(dict(test='completed',protocols=cfg['protocols']))
 save()
if __name__=='__main__':main()
