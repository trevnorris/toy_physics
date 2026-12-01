"""Pass 4 author-written instrumented attachment evolution (not reviewed).

The evolution body is copied from the frozen Stage 1 direct-coordinate source.
Additions record the exact Stage 2 bare-null split and independent direct-norm
diagnostics; no projected coordinate is fed back into the evolution. This is a
new post-baseline diagnostic evolution, not reduction of an archived state.
Econtact=sum G_j(t)/2 [q(t)+chi2-chi1-l_j(t).a]^2; substrate time.
All prescribed-geometry work is counted, including -G e ldot.a.
"""
import argparse,json,hashlib,sys
from pathlib import Path
sys.dont_write_bytecode=True
PACKAGE=Path(__file__).resolve().parents[4]
sys.path.insert(0,str(PACKAGE/'evidence/software/stage1_solver/tools'))
import numpy as np
import scipy
from scipy.sparse import coo_matrix
from mouth_torsion_power import MASS,SPRING,PLANES,spring_rows

def digest(path):
 return hashlib.sha256(path.read_bytes()).hexdigest()

def stage2_split(v,vc,zero,Q,sm,n,nc,nd,K):
 # These first five assignments reproduce charge_light_stage2_monopole.py:74.
 ez=float(.5*np.sum(abs(vc[zero])**2))
 realv=v[:nd].reshape(nc,15)
 corner=.5*float(np.sum(realv[:,3:].reshape(nc,3,4).sum(axis=2)**2/4))
 corner0=.5*float(np.sum(realv[:,3:].reshape(nc,3,4).sum(axis=2).sum(axis=0)**2/(4*nc)))
 zero0=.5*float(np.sum(abs(vc[0,zero[0]])**2))
 harmonic=zero0-corner0;long=ez-corner-harmonic
 # Non-subtractive diagnostics do not replace the Stage 2 reported definition.
 zfourier=np.einsum('nij,nj->ni',Q,np.where(zero,vc,0.))
 zcomplex=np.fft.ifftn(zfourier.reshape(n,n,n,15),axes=(0,1,2),norm='ortho').reshape(nc,15)/sm[:nd].reshape(nc,15)
 zv=zcomplex.real
 cv=np.zeros_like(realv)
 cv[:,3:]=np.repeat(realv[:,3:].reshape(nc,3,4).mean(axis=2),4,axis=1)
 hv=np.broadcast_to((zfourier[0]/np.sqrt(nc)/np.sqrt(MASS)).real-cv.mean(axis=0),(nc,15))
 lv=zv-cv-hv
 direct_long=float(.5*np.sum(MASS*lv*lv))
 direct_harmonic=float(.5*np.sum(MASS*hv*hv))
 def edge_divergence(vv):
  edges=vv.reshape(n,n,n,15)[...,:3]
  return sum(edges[...,ax]-np.roll(edges[...,ax],1,axis=ax) for ax in range(3))
 div_full=edge_divergence(realv);div_null=edge_divergence(zv)
 return dict(E_corner_zero=corner,E_harmonic_zero=harmonic,E_longitudinal_zero=long,
  E_zero_k0=zero0,E_corner_zero_k0=corner0,
  E_longitudinal_zero_direct=direct_long,E_harmonic_zero_direct=direct_harmonic,
  zero_split_residual=float(ez-corner-harmonic-long),
  zero_split_direct_residual=float(ez-corner-direct_harmonic-direct_long),
  projected_null_stiffness_norm=float(np.linalg.norm(K@zv.ravel())),
  projected_null_imaginary_norm=float(np.linalg.norm(zcomplex.imag)),
  edge_velocity_divergence_l2=float(np.linalg.norm(div_full)),
  edge_velocity_divergence_max=float(np.max(abs(div_full))),
  bare_null_edge_velocity_divergence_l2=float(np.linalg.norm(div_null)),
  bare_null_edge_velocity_divergence_max=float(np.max(abs(div_null))))

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);ap.add_argument('--state-output',type=Path,required=True);a=ap.parse_args();cfg=json.loads(a.input.read_text());n=cfg['side'];nc=n**3;nd=15*nc
 for destination in (a.output,a.state_output):
  if not destination.resolve().is_relative_to(PACKAGE):raise ValueError('output must remain inside this paper package')
  if destination.exists():raise FileExistsError('fresh explicit output required: '+str(destination))
 spec=cfg['instrumentation'];frozen_cfg_path=PACKAGE/spec['baseline_config'];frozen_cfg=json.loads(frozen_cfg_path.read_text())
 reference_path=PACKAGE/spec['baseline_result'];reference=json.loads(reference_path.read_text())
 reference_samples=reference[spec['baseline_rows_key']]
 baseline_protocol=spec['baseline_protocol']
 expected_protocol=[p for p in frozen_cfg['protocols'] if p['name']==baseline_protocol]
 observed_dynamics={k:v for k,v in cfg.items() if k!='instrumentation'}
 expected_dynamics={**frozen_cfg,'protocols':expected_protocol}
 dependency_paths=[a.input,Path(__file__),frozen_cfg_path,reference_path,
  PACKAGE/spec['baseline_source'],PACKAGE/spec['projector_source'],
  PACKAGE/'evidence/software/stage1_solver/tools/mouth_torsion_power.py']
 provenance=dict(status='author-written post-baseline supplement control; not yet independently reviewed',
  calculation_kind='instrumented new attachment evolution; not a saved-state reduction',
  frozen_baseline='3b9e18415017f3dcdee0f21771ab17ce8290fef8',
  inputs=[dict(path=str(p.resolve().relative_to(PACKAGE)),sha256=digest(p),bytes=p.stat().st_size) for p in dependency_paths],
  exact_dynamics_config_match=observed_dynamics==expected_dynamics,
  original_executed_source_sha256=(reference.get('recovered_A_source_sha256') if spec.get('recovered_A') else reference.get('source_sha256')),
  python=sys.version,numpy=np.__version__,scipy=scipy.__version__,
  projector_definition='Stage 2 monopole line 74; ev<1e-9 mass-weighted Fourier bare-null projector',
  magnetic_diagnostic='backward edge-velocity divergence in native lattice units; no SI or B normalization imposed')
 if spec.get('recovered_A'):
  original=reference['recovered_A_source_snapshot']
  provenance['recovered_A_source_audit']=dict(
   snapshot_hash_matches=hashlib.sha256(original.encode()).hexdigest()==reference['recovered_A_source_sha256'],
   only_numpy_api_change_to_frozen_source=original.replace('np.trapezoid','np.trapz')==(PACKAGE/spec['baseline_source']).read_text(),
   change='np.trapezoid to np.trapz in post-run scalar reduction; identical evolution body')
 rows=[]
 def emit(**r):
  rows.append(r);print(json.dumps(r),flush=True)
 def save():
  a.output.parent.mkdir(parents=True,exist_ok=True);tmp=a.output.with_suffix(a.output.suffix+'.tmp');tmp.write_text(json.dumps({'schema':'paper2-pass4-attachment-null-split-v1','config':cfg,'source_sha256':digest(Path(__file__)),'provenance':provenance,'rows':rows},indent=2)+'\n');tmp.replace(a.output)
 emit(test='input_audit',exact_dynamics_config_match=provenance['exact_dynamics_config_match'],baseline_config=spec['baseline_config'],baseline_protocol=baseline_protocol,requested_protocol=spec['requested_protocol']);save()
 if not provenance['exact_dynamics_config_match']:raise ValueError('instrumentation config differs from its declared frozen preparation')
 if 'recovered_A_source_audit' in provenance:
  emit(test='recovered_A_source_audit',**provenance['recovered_A_source_audit']);save()
  if not all(provenance['recovered_A_source_audit'][key] for key in ('snapshot_hash_matches','only_numpy_api_change_to_frozen_source')):raise ValueError('recovered A source identity differs from declaration')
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
    row.update(stage2_split(v,vc,zero,Q,sm,n,nc,nd,K))
    emit(**row);samples.append(row);save()
   if failed:
    emit(test='stop',reason='numerical conservation/finite-state stop',protocol=name,t=t);save();raise RuntimeError('STOP: lattice energy/work error or nonfinite state')
   if it==steps:break
   vn=v+.5*dt*f/mass;xn=x+dt*vn;fn,pn=force(t+dt,xn);v=vn+.5*dt*fn/mass;x=xn;f=fn;work+=.5*dt*(power+pn);power=pn
  post=[s for s in samples if s['t']>=T];tt=np.array([s['t']-T for s in post]);ez=np.array([s['E_zero'] for s in post]);ea=np.array([s['E_transverse'] for s in post]);fit=np.polyfit(tt,[s['zero_displacement_squared'] for s in post],2)
  mean=lambda x:float(np.trapz(x,tt)/(tt[-1]-tt[0]))
  emit(test='summary',protocol=name,epsilon=eps,post_E_zero=mean(ez),post_E_transverse=mean(ea),post_transverse_over_zero=mean(ea)/mean(ez) if mean(ez)>0 else None,zero_energy_range=[float(ez.min()),float(ez.max())],drift_quadratic_coefficient=float(fit[0]),twice_mean_zero_energy=2*mean(ez),max_energy_work_error=errmax,final_roll_energy=samples[-1]['E_roll'],max_torque_divergence=max(s['edge_torque_divergence_norm'] for s in samples),steps=steps)
  split_keys=('E_zero','E_corner_zero','E_harmonic_zero','E_longitudinal_zero','E_longitudinal_zero_direct','E_harmonic_zero_direct')
  means={key:mean([s[key] for s in post]) for key in split_keys}
  emit(test='null_split_summary',protocol=name,requested_protocol=spec['requested_protocol'],
   statistic='trapezoidal time mean of diagnostic samples with t>=T, matching the declared frozen reduction',
   nominal_post_window=[T,2*T],actual_post_window=[post[0]['t'],post[-1]['t']],post_samples=len(post),
   **{'post_'+key:value for key,value in means.items()},
   **{'post_fraction_'+key:(value/means['E_zero'] if means['E_zero'] else None) for key,value in means.items() if key!='E_zero'},
   max_abs_zero_split_residual=max(abs(s['zero_split_residual']) for s in samples),
   max_abs_zero_split_direct_residual=max(abs(s['zero_split_direct_residual']) for s in samples),
   post_edge_velocity_divergence_l2=mean([s['edge_velocity_divergence_l2'] for s in post]),
   post_bare_null_edge_velocity_divergence_l2=mean([s['bare_null_edge_velocity_divergence_l2'] for s in post]),
   max_projected_null_stiffness_norm=max(s['projected_null_stiffness_norm'] for s in samples),
   final_contact_energy=samples[-1]['E_contact'],max_energy_work_error=errmax,
   limitation=('final open contact remains attached; bare-null energy includes reactive motion' if kind=='open' else 'post-transfer bare-null coordinates are diagnostic; roundoff components are not a resolved energy ratio'))
  old={s['t']:s for s in reference_samples if s.get('test')=='sample' and s.get('protocol')==baseline_protocol}
  matched=[(s,old[s['t']]) for s in samples if s['t'] in old]
  common_keys=('E_zero','E_transverse','E_gapped','E_roll','E_contact','total','work','energy_work_error','zero_displacement_squared','edge_torque_divergence_norm')
  emit(test='baseline_sample_comparison',protocol=name,baseline_result=spec['baseline_result'],
   baseline_rows_key=spec['baseline_rows_key'],new_samples=len(samples),baseline_samples=len(old),matched_samples=len(matched),
   maxima_absolute_discrepancy={key:max((abs(new[key]-prior[key]) for new,prior in matched),default=None) for key in common_keys},
   comparison_status='descriptive only; no agreement target or pass/fail test')
  a.state_output.parent.mkdir(parents=True,exist_ok=True)
  with a.state_output.open('wb') as state_file:np.savez_compressed(state_file,x=x,v=v,t=t,dt=dt,work=work,mass=mass,protocol=np.array(name))
  provenance['final_state_record']=dict(storage='paper-local runtime; excluded from portable evidence',path=str(a.state_output.resolve().relative_to(PACKAGE)),sha256=digest(a.state_output),bytes=a.state_output.stat().st_size)
  emit(test='completed',protocol=name,steps=steps,samples=len(samples),last_time=float(t),state_sha256=provenance['final_state_record']['sha256'])
  save()
 save()
if __name__=='__main__':main()
