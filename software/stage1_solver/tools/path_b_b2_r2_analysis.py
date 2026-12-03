#!/usr/bin/env python3
"""Zero-replay R2 analysis: core diagnostics, matched controls and free-limit fits."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
from path_b_b2_common import BASE,emit,encode

CHANNELS=['z_CoE','z_matter_CoE','z_charge_number','z_r_lt_12_CoE','z_chi_CoE','z_Phi_CoE','z_EM_CoE']
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def endpoint(path,cfg):
 """Evaluate saved R1 arrays only; no initialization, Gauss solve or time step."""
 d=np.load(path);u,pu,psi,p,tr,tz,er,ez=[d[k] for k in ['u','pu','psi','p','tr','tz','er','ez']]
 h=cfg['h'];nr,nz=u.shape;rr=(np.arange(nr+1)+.5)*h;zz=(np.arange(nz+2)-nz/2-.5)*h
 zf=(zz[:-1]+zz[1:])/2;rf=np.arange(1,nr+1)*h;vol=2*np.pi*rr[:-1,None]*h*h+np.zeros((1,nz))
 metric=lambda z:(np.exp(cfg['g']*z),np.exp(-cfg['g']*z) if cfg['spatial_gradient'] else np.ones_like(z))
 A,B=metric(zz[None,1:-1]);Ar,Br=metric(zz[None,:]);Az,Bz=metric(zf[None,:]);alpha=.01
 kr=alpha*Ar/Br/(2*np.pi*rf[:,None]);kz=alpha*Az/Bz/(2*np.pi*rr[:,None]);wmag=Az/Bz/alpha*2*np.pi*rf[:,None]/h**2
 wr=(Ar*Br*2*np.pi*rf[:,None])[:,1:-1];wz=(Az*Bz*2*np.pi*rr[:,None])[:-1]
 ext=lambda x,v:np.pad(x,((0,1),(1,1)),constant_values=v)
 ue=ext(u,1.);ku=.5*A/B**3/vol*pu*pu;kp=A/B**3/vol*np.sum(abs(p)**2,axis=0)
 # These reused cases all have the fixed primary eta=1, alpha=.010.
 vu=A*B**3*vol*(u*u-1)**2/8;vp=A*B**3*vol*u*u*np.sum(abs(psi)**2,axis=0)
 gr=.5*wr*(ue[1:,1:-1]-ue[:-1,1:-1])**2;gz=.5*wz*(ue[:-1,1:]-ue[:-1,:-1])**2
 for i,sign in enumerate([1,-1]):
  pe=ext(psi[i],0.);gr+=wr*abs(np.exp(1j*sign*tr[:,1:-1])*pe[1:,1:-1]-pe[:-1,1:-1])**2
  gz+=wz*abs(np.exp(1j*sign*tz[:-1])*pe[:-1,1:]-pe[:-1,:-1])**2
 node=ku+kp+vu+vp;ee_r=.5*kr*er*er;ee_z=.5*kz*ez*ez;curl=tr[:,:-1]+tz[1:]-tr[:,1:]-tz[:-1];eb=.5*wmag*curl*curl
 es=[node,gr,gz,ee_r,ee_z,eb];zs=[zz[None,1:-1],zz[None,1:-1],zf[None,:],zz[None,:],zf[None,:],zf[None,:]]
 rs=[rr[:-1,None],rf[:,None],rr[:-1,None],rf[:,None],rr[:,None],rf[:,None]]
 energy=sum(np.sum(e) for e in es);moment=sum(np.sum(e*z) for e,z in zip(es,zs))
 matter=sum(np.sum(e) for e in es[:3]);zm=sum(np.sum(e*z) for e,z in zip(es[:3],zs[:3]))
 core=sum(np.sum(e*(r*r+z*z<144)) for e,r,z in zip(es,rs,zs));zc=sum(np.sum(e*z*(r*r+z*z<144)) for e,r,z in zip(es,rs,zs))
 q=-2*np.imag(psi.conj()*p);qn=q.sum(axis=0);Q=qn.sum();Ezl=kz*ez/h;Ezn=(Ezl[:-1,:-1]+Ezl[:-1,1:])/2
 return {'H':float(energy),'z_CoE':float(moment/energy),'z_matter_CoE':float(zm/matter),
  'z_charge_number':float(np.sum(qn*zz[None,1:-1])/Q),'z_r_lt_12_CoE':float(zc/core),
  'E_z_charge_weighted':float(np.sum(qn*Ezn)/Q),'Q_total':float(Q)}

def timefit(rows,channel,window):
 rr=[x for x in rows if window[0]<=x['t']<=window[1]]
 if not rr or any(x.get(channel) is None for x in rr):return None
 tt=np.array([x['t'] for x in rr]);zz=np.array([x[channel] for x in rr]);X=np.column_stack([np.ones_like(tt),tt,tt*tt])
 c,_,rank,svals=np.linalg.lstsq(X,zz,rcond=None);res=zz-X@c;dof=len(tt)-3;variance=float(res@res/dof)
 cov=variance*np.linalg.inv(X.T@X)
 return {'window':window,'coefficients':c,'acceleration':float(2*c[2]),'acceleration_fit_SE':float(2*np.sqrt(cov[2,2])),
  'max_fit_residual':float(np.max(abs(res))),'rms_fit_residual':float(np.sqrt(np.mean(res*res))),'samples':len(tt)}

def design(rows,joint,cd,gd,coarse=False):
 names=['a0'];names+=[] if coarse else ['d0_q']
 bcs=['flat','curved_exact'] if joint else ['single']
 for bc in bcs:
  names += [f'{bc}_c{j}_x' for j in range(1,cd+1)]
  if not coarse:names += [f'{bc}_d{j}_qx' for j in range(1,gd+1)]
 X=[]
 for row in rows:
  x=24/row['R'];q=(row['h']/.3)**2;v=[1.]+([] if coarse else [q])
  for bc in bcs:
   active=1. if bc=='single' or row['gauss_bc']==bc else 0.
   v.extend(active*x**j for j in range(1,cd+1))
   if not coarse:v.extend(active*q*x**j for j in range(1,gd+1))
  X.append(v)
 return np.array(X),names

def fit_model(rows,bc,cd,gd,window,subset='all',coarse=False):
 use=[r for r in rows if bc=='common' or r['gauss_bc']==bc]
 if coarse:use=[r for r in use if r['h']==.3]
 if subset=='Rmin36':use=[r for r in use if r['R']>=36]
 elif subset.startswith('omit'):use=[r for r in use if r['R']!=int(subset[4:])]
 X,names=design(use,bc=='common',cd,gd,coarse);Y=np.array([r['windows'][window] for r in use])
 co,_,rank,sv=np.linalg.lstsq(X,Y,rcond=None);res=Y-X@co;df=len(Y)-len(co)
 raw={'bc':bc,'inverse_R_degree':cd,'grid_shift_degree':gd,'coarse_only':coarse,'time_window':window,'subset':subset,
  'parameters':dict(zip(names,co)),'rank':int(rank),'parameter_count':len(co),'samples':len(Y),'residual_df':df,
  'singular_values':sv,'condition_number':float(sv[0]/sv[-1]) if sv[-1] else None,
  'observations':[{'case':r['case'],'R':r['R'],'h':r['h'],'gauss_bc':r['gauss_bc'],'y':r['windows'][window]} for r in use],
  'residuals':res,'rms_residual':float(np.sqrt(np.mean(res*res))),'max_abs_residual':float(max(abs(res))),
  'a0':float(co[0]),'admissible':bool(rank==len(co) and df>0)}
 if raw['admissible']:
  variance=float(res@res/df);cov=variance*np.linalg.pinv(X.T@X)
  raw['a0_residual_scaled_SE']=float(np.sqrt(max(0,cov[0,0])));raw['parameter_covariance']=cov
  raw['a0_plus_minus_2_fit_SE']=[raw['a0']-2*raw['a0_residual_scaled_SE'],raw['a0']+2*raw['a0_residual_scaled_SE']]
 else:raw['exclusion_reason']='rank deficiency or no residual degrees of freedom; not a physics-target filter'
 return raw

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args();cfg=json.loads(Path(args.input).read_text())
 study=json.loads(Path(cfg['study']).read_text());legacy=json.loads(Path(cfg['round1_analysis']).read_text())
 out=dict(legacy);out['base_commit']=BASE;out['round1_analysis_source']={'path':cfg['round1_analysis'],'sha256':sha(cfg['round1_analysis'])}
 r2={'review_verdict_received':'REVISE','review_source':'User-supplied Round-1 review findings; no fabricated independent-review artifact',
  'physics_target_assertions':0,'cases':[],'fit_coordinate':'x=24/R, q=(h/0.30)^2',
  'fit_limit':'Both a0 and all finite-radius/grid coefficients are free. No a0=0 or a0=1 constraint.',
  'uncertainty_definition':'Prespecified model/subset/time-window sensitivity envelope, expanded by residual-scaled ±2 fit SE. Deterministic numerical sensitivity, not a confidence interval.'}
 out['round2']=r2
 # N1: merge independent grids attached to the same saved stationary state.
 groups={}
 for row in legacy['gravity_checks']:
  key=(row['state'],row['kappa'],row['R'])
  if key not in groups:groups[key]={**row,'independent':list(row['independent'])}
  else:
   other=groups[key];other['independent'].extend(x for x in row['independent'] if x['N'] not in [v['N'] for v in other['independent']])
 out['gravity_checks']=list(groups.values());r2['N1_deduplication']={'before':len(legacy['gravity_checks']),'after':len(groups),'removed_duplicate_key':['secondary_charged',.03,50.]}
 windows=[study['primary_time_window']]+study['sensitivity_time_windows']
 for case in study['cases']:
  data=json.loads(Path(case['path']).read_text());rr=data['rows'];entry={**case,'source_sha256':sha(case['path']),
   'initial_gauss':data['initial_gauss'],'global_summary':data['summary'],'time_fits':{},'samples':rr}
  for window in windows:
   tag=f'{window[0]:g}:{window[1]:g}';entry['time_fits'][tag]={}
   for channel in CHANNELS:
    fit=timefit(rr,channel,window)
    if fit is not None:entry['time_fits'][tag][channel]=fit
  entry['total_momentum_fit']={}
  for channel in ['Pz_improved','Pz_canonical_raw']:
   ts=np.array([x['t'] for x in rr]);ps=np.array([x[channel] for x in rr]);slope,intercept=np.polyfit(ts,ps,1)
   entry['total_momentum_fit'][channel]={'slope':float(slope),'intercept':float(intercept),
    'slope_over_minus_g_Hinitial':float(slope/(-case['g']*rr[0]['H'])),
    'max_linear_fit_residual':float(np.max(abs(ps-slope*ts-intercept)))}
  if 'z_matter_CoE' in rr[0]:
   entry['core_observation_availability']='full sampled trajectory'
   entry['endpoints']=[{k:rr[j].get(k) for k in ['H','z_CoE','z_matter_CoE','z_charge_number','z_r_lt_12_CoE','E_z_charge_weighted']} for j in [0,-1]]
   entry['relative_centroid_diagnostics']={}
   for ch in ['z_matter_CoE','z_charge_number','z_r_lt_12_CoE','z_EM_CoE','z_Phi_CoE','z_chi_CoE']:
    if any(v.get(ch) is None for v in rr):
     entry['relative_centroid_diagnostics'][ch]={'available':False,'reason':'Component energy vanishes; its centroid is undefined.'}
     continue
    vals=np.array([v[ch]-v['z_CoE'] for v in rr]);t=np.array([v['t'] for v in rr]);vel=np.diff(vals)/np.diff(t)
    entry['relative_centroid_diagnostics'][ch]={'initial':float(vals[0]),'final':float(vals[-1]),'range':float(np.ptp(vals)),
     'sampled_velocity_sign_changes':int(np.count_nonzero(vel[1:]*vel[:-1]<0)),
     'scope':'Internal component/core displacement relative to total CoE, not a global equivalence observable or an established normal-mode frequency.'}
  else:
   entry['core_observation_availability']='saved initial/final fields only; no replay and no interpolated core time history'
   entry['endpoints']=[endpoint(data[k],data['config']['lattice']) for k in ['initial_fields','final_fields']]
   entry['endpoint_reconstruction_residuals']=[{'H':entry['endpoints'][i]['H']-rr[j]['H'],'z_CoE':entry['endpoints'][i]['z_CoE']-rr[j]['z_CoE']} for i,j in enumerate([0,-1])]
  entry['endpoint_displacements']={ch:entry['endpoints'][1][ch]-entry['endpoints'][0][ch] for ch in ['z_CoE','z_matter_CoE','z_charge_number','z_r_lt_12_CoE']}
  r2['cases'].append(entry);emit(args.output,out)
 # Pair different composition at exactly matched h/R/metric/BC, without calibration subtraction.
 r2['differences']=[]
 for case in r2['cases']:
  if case['state']=='neutral':continue
  neutral=next(x for x in r2['cases'] if x['state']=='neutral' and all(x[k]==case[k] for k in ['h','R','metric','gauss_bc']))
  r2['differences'].append({'state':case['state'],'neutral_job':neutral['job'],'case':case['job'],
   **{k:case[k] for k in ['h','R','Z','metric','gauss_bc']},
   'windows':{tag:(fit['z_CoE']['acceleration']-neutral['time_fits'][tag]['z_CoE']['acceleration'])/(-case['g']) for tag,fit in case['time_fits'].items()}})
 r2['boundary_core_comparisons']=[]
 for case in r2['cases']:
  if case['gauss_bc']!='curved_exact':continue
  flat=next(x for x in r2['cases'] if x['state']==case['state'] and x['gauss_bc']=='flat' and all(x[k]==case[k] for k in ['h','R','metric']))
  C=case['initial_gauss']['exterior_C_from_B1'];deltaE=flat['endpoints'][0]['E_z_charge_weighted']-case['endpoints'][0]['E_z_charge_weighted']
  record={'state':case['state'],'R':case['R'],'h':case['h'],'metric':case['metric'],
   'flat_initial_core_Ez':flat['endpoints'][0]['E_z_charge_weighted'],'curved_initial_core_Ez':case['endpoints'][0]['E_z_charge_weighted'],
   'flat_minus_curved_initial_core_Ez':deltaE,'C_B1':C,
   'delta_Ez_R_over_gC':deltaE*case['R']/(case['g']*C) if case['state']!='neutral' else None,
   'flat_minus_curved_endpoint_displacements':{ch:flat['endpoint_displacements'][ch]-case['endpoint_displacements'][ch] for ch in flat['endpoint_displacements']}}
  r2['boundary_core_comparisons'].append(record)
 # Fixed-box h^2 shifts, separately for each BC and composition.
 r2['grid_shifts']=[]
 for case in r2['cases']:
  if case['h']!=.15 or case['metric']!='gr':continue
  coarse=next(x for x in r2['cases'] if x['h']==.3 and all(x[k]==case[k] for k in ['state','R','metric','gauss_bc']))
  y=case['time_fits']['0:12']['z_CoE']['acceleration']/(-case['g']);yc=coarse['time_fits']['0:12']['z_CoE']['acceleration']/(-case['g'])
  r2['grid_shifts'].append({'state':case['state'],'gauss_bc':case['gauss_bc'],'R':case['R'],'fine_a_over_minus_g':y,'coarse_a_over_minus_g':yc,
   'measured_h2_coefficient':(y-yc)/(.15**2-.3**2),'fixed_box_Richardson_h0':(4*y-yc)/3})
 r2['fits']={};r2['fit_summaries']={}
 subsets=study['fit_policy']['subsets'];forms=study['fit_policy']['polynomial_degree_pairs']
 for target in ['neutral','charged','high_em','charged_minus_neutral','high_em_minus_neutral']:
  if target.endswith('_minus_neutral'):
   name=target.removesuffix('_minus_neutral');rows=[x for x in r2['differences'] if x['state']==name and x['metric']=='gr']
  else:
   rows=[{'case':x['job'],'R':x['R'],'h':x['h'],'gauss_bc':x['gauss_bc'],
    'windows':{tag:y['z_CoE']['acceleration']/(-x['g']) for tag,y in x['time_fits'].items()}} for x in r2['cases'] if x['state']==target and x['metric']=='gr']
  fits=[]
  for bc in ['flat','curved_exact','common']:
   fits.append(fit_model(rows,bc,2,0,'0:12',coarse=True))
   for cd,gd in forms:
    for subset in subsets:
     for window in ['0:12','2:12','0:10']:
      fits.append(fit_model(rows,bc,cd,gd,window,subset))
  r2['fits'][target]=fits;summary={}
  for bc in ['flat','curved_exact','common']:
   ensemble=[x for x in fits if x['bc']==bc and x['admissible'] and not x['coarse_only']]
   primary=next(x for x in ensemble if x['inverse_R_degree']==2 and x['grid_shift_degree']==1 and x['subset']=='all' and x['time_window']=='0:12')
   summary[bc]={'primary_a0':primary['a0'],'primary_fit_SE':primary['a0_residual_scaled_SE'],
    'primary_fit_rms':primary['rms_residual'],'primary_parameters':primary['parameters'],
    'model_fit_window_range':[min(x['a0'] for x in ensemble),max(x['a0'] for x in ensemble)],
    'expanded_sensitivity_range':[min(x['a0_plus_minus_2_fit_SE'][0] for x in ensemble),max(x['a0_plus_minus_2_fit_SE'][1] for x in ensemble)],
    'admissible_sensitivity_fits':len(ensemble),'coarse_only_quadratic':next(x for x in fits if x['bc']==bc and x['coarse_only'])}
  allfits=[x for x in fits if x['admissible'] and not x['coarse_only']]
  summary['all_BC_model_envelope']=[min(x['a0_plus_minus_2_fit_SE'][0] for x in allfits),max(x['a0_plus_minus_2_fit_SE'][1] for x in allfits)]
  r2['fit_summaries'][target]=summary;emit(args.output,out)
  print(json.dumps({'target':target,'fit_summary':summary},default=encode),flush=True)
 r2['limitations']=['Only the complete total energy centroid and total momentum are global equivalence observables; all core/component centroids are internal diagnostics.',
  'The initial elliptic solve is globally sensitive to its Dirichlet data at t=0; later hyperbolic causal separation does not remove an injected core field.',
  'R-infinity is an inverse-radius extrapolation of the prescribed weak-gradient sequence, with g R<=0.0192. It does not prove uniform convergence as gR becomes large.',
  'Old core trajectories cannot be recovered between saved endpoints without replay; no such trajectories are manufactured.']
 emit(args.output,out)
if __name__=='__main__':main()
