#!/usr/bin/env python3
"""Guarded analysis of already saved trajectories and BVPs. No PDE replay."""
import argparse,json
from pathlib import Path
import numpy as np
from path_b_b3_common import BASE,state,saved_gravity,emit,clean

def fit(X,y):
 X=np.asarray(X,float);y=np.asarray(y,float);scale=np.linalg.norm(X,axis=0);scale=np.where(scale>0,scale,1);c,res,rank,sing=np.linalg.lstsq(X/scale,y,rcond=None);c=c/scale;errors=y-X@c
 return {'coefficients':c,'residuals':errors,'rms_residual':float(np.sqrt(np.mean(errors*errors))),'max_residual':float(np.max(abs(errors))),'rank':int(rank),'scaled_condition':float(sing[0]/sing[-1]),'count':len(y)}
def accel(t,z,window):
 t=np.asarray(t);z=np.asarray(z);sel=(t>=window[0]-1e-10)&(t<=window[1]+1e-10);tt=t[sel];xx=tt-(window[0]+window[1])/2;f=fit(np.array([np.ones_like(xx),xx,xx*xx]).T,z[sel]);f['acceleration']=2*f['coefficients'][2];f['window']=window;return f

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args();cfg=json.loads(Path(args.input).read_text());root=Path(cfg['root']);out={'base_commit':BASE,'physics_target_assertions':0,'input_paths':[],'scope':'Numerical values are measurements; no physics-target acceptance guards. Model sensitivities are deterministic spreads, not statistical confidence intervals.'}
 def save(k,v):out[k]=v;emit(args.output,out)
 data={}
 for p in sorted(root.glob('*.json')):
  if p.name.startswith(('3d_','axis_')):
   d=json.loads(p.read_text())
   if 'summary' in d and 'rows' in d:data[p.stem]=d;out['input_paths'].append(str(p))
 catalog=[]
 for name,d in data.items():
  c=d['config'];l=c['lattice'];catalog.append({'name':name,'h':l['h'],'L':l.get('L'),'R':l.get('R'),'Z':l.get('Z'),'T':d['rows'][-1]['t'],'dt':c['dt'],'state':l['bodies'][0]['state'],'metric':l.get('metric',{}),'initial_gauss':d['initial_gauss'],'summary':d['summary']})
 save('PDE_catalog',catalog)
 # Stationary subtraction, energy moments and topology diagnostics, without a
 # fitted growth threshold being promoted to an asymptotic stability proof.
 stability=[]
 for name,d in data.items():
  l=d['config']['lattice'];b=l['bodies'][0]
  if name.startswith('3d_l'):
   st=b['state'];h=l['h'];reference='3d_rest_'+st+('_h06' if h==.6 else '_h04');ref=data.get(reference);t=np.array([r['t'] for r in d['rows']]);tt=np.array([r['t'] for r in ref['rows']]) if ref else None;r0=state(st);record={'name':name,'state':st,'ell':b['ell'],'h':h,'L':l['L'],'amplitude':b['perturbation'],'reference':reference,'t':t,'Qzz':np.array([r['quadrupole_zz'] for r in d['rows']]),'u_core':np.array([r['u_core'] for r in d['rows']]),'Phi_plus_core':np.array([r['Phi_plus_core'] for r in d['rows']]),'charge_center':np.array([r['charge_center'] for r in d['rows']]),'component_count_max':{key:max(r['density_component_counts'][key] for r in d['rows']) for key in ['0.1','0.25','0.5']},'summary':d['summary']}
   if ref:
    qref=np.interp(t,tt,[r['quadrupole_zz'] for r in ref['rows']]);dq=record['Qzz']-qref;norm=r0['E_hat']*r0['R_rms']**2*b['perturbation'];record['quadrupole_delta_normalized']=dq/norm;record['maximum_abs_normalized_quadrupole_delta']=float(np.max(abs(dq))/norm);record['core_u_delta']=record['u_core']-np.interp(t,tt,[r['u_core'] for r in ref['rows']]);record['core_Phi_delta']=record['Phi_plus_core']-np.interp(t,tt,[r['Phi_plus_core'] for r in ref['rows']]);record['late_to_early_max_quadrupole_envelope']=float(np.max(abs(dq[t>=t[-1]/2]))/max(np.max(abs(dq[t<=t[-1]/2])),1e-100))
   stability.append(record)
 save('nonspherical_stability',stability)
 # Axisymmetric body forces. Global energy partitions, localized energy and
 # charge centers are all retained; their differences are systematic evidence.
 pair=[];source=[]
 for name,d in data.items():
  if not name.startswith('axis_'):continue
  lat=d['config']['lattice'];t=np.array([r['t'] for r in d['rows']]);win=[[0.,float(t[-1])],[2.,float(t[-1])],[0.,float(t[-1])/2]];keys=['charge_center','total_partition_CoE','matter_partition_CoE','core_6.0_CoE','core_8.0_CoE','core_10.0_CoE'];rec={'name':name,'lattice':lat,'T':float(t[-1]),'summary':d['summary'],'fits':[]}
  for key in keys:
   for w in win:
    ff=[accel(t,[r['partitions'][j][key] for r in d['rows']],w) for j in range(len(lat['bodies']))];val=(ff[1]['acceleration']-ff[0]['acceleration'])/2 if len(ff)==2 else ff[0]['acceleration'];rec['fits'].append({'centroid':key,'window':w,'individual':ff,'acceleration':val})
  if 'source' not in lat:
   d0=lat['bodies'][1]['z']-lat['bodies'][0]['z'];r0=state(lat['bodies'][0]['state']);Q=r0['Qp_hat']-r0['Qm_hat'];sign=lat['bodies'][1].get('charge_sign',1);pred=r0['alpha']*Q*Q*sign/(4*np.pi*d0*d0*r0['E_hat']);rec.update({'separation':d0,'state':r0['state_id'],'charge_sign':sign,'point_Coulomb_comparison':pred})
   for f in rec['fits']:f['ratio_to_Coulomb']=f['acceleration']/pred if pred else None
   pair.append(rec)
  else:source.append(rec)
 save('two_body_Coulomb',pair)
 combination=[]
 for d in source:
  l=d['lattice'];sc=l['source']
  if not(sc['gravity'] and sc['electric']):continue
  matched={}
  for cand in source:
   ll=cand['lattice']
   if all(ll[k]==l[k] for k in ['h','R','Z','bodies']):matched[(ll['source']['gravity'],ll['source']['electric'])]=cand
  if len(matched)!=4:continue
  entries=[]
  for j,f in enumerate(d['fits']):
   ab=f['acceleration'];ag=matched[True,False]['fits'][j]['acceleration'];ae=matched[False,True]['fits'][j]['acceleration'];a0=matched[False,False]['fits'][j]['acceleration'];entries.append({'centroid':f['centroid'],'window':f['window'],'a_both':ab,'a_gravity':ag,'a_electric':ae,'a_flat':a0,'superposition_residual':ab-ag-ae+a0,'residual_over_sum_magnitudes':(ab-ag-ae+a0)/(abs(ag-a0)+abs(ae-a0)) if abs(ag-a0)+abs(ae-a0) else None})
  combination.append({'name':d['name'],'lattice':l,'results':entries})
 save('external_source_raw',source);save('EM_gravity_superposition',combination)
 # True 3D two-body magnetic shifts, all independent initial velocities.
 magnetic=[]
 for name,d in data.items():
  if not name.startswith('3d_pair_'):continue
  l=d['config']['lattice'];t=np.array([r['t'] for r in d['rows']]);b=l['bodies'];v=b[0]['velocity'][1];ori=1 if not v or b[1]['velocity'][1]*v>0 else -1;rec={'name':name,'state':b[0]['state'],'h':l['h'],'L':l['L'],'v':v,'orientation':ori,'summary':d['summary'],'fits':[]}
  for key in ['CoE','charge_center']:
   for w in [[0.,float(t[-1])],[2.,float(t[-1])],[0.,float(t[-1])/2]]:
    ff=[accel(t,[r['bodies'][j][key][0] for r in d['rows']],w) for j in range(2)];rec['fits'].append({'centroid':key,'window':w,'a_transverse':(ff[1]['acceleration']-ff[0]['acceleration'])/2,'individual':ff})
  magnetic.append(rec)
 for rec in magnetic:
  refs=[r for r in magnetic if r['state']==rec['state'] and r['h']==rec['h'] and r['L']==rec['L'] and r['v']==0]
  if not refs:continue
  row=state(rec['state']);Q=row['Qp_hat']-row['Qm_hat'];a0=row['alpha']*Q*Q/(4*np.pi*20**2*row['E_hat'])
  for j,ff in enumerate(rec['fits']):ff['a_stationary']=refs[0]['fits'][j]['a_transverse'];ff['shift']=ff['a_transverse']-ff['a_stationary'];ff['point_magnetic_comparison']=-rec['orientation']*rec['v']**2*a0;ff['shift_over_v_squared']=ff['shift']/rec['v']**2 if rec['v'] else None
 save('magnetic_interaction',magnetic)
 # Gravitomagnetic metric: raw ±B fits and odd-in-B response.
 gm=[]
 for name,d in data.items():
  if not name.startswith('3d_bg_'):continue
  l=d['config']['lattice'];v=l['bodies'][0]['velocity'][0];B=l['metric'].get('Bg',0.);t=np.array([r['t'] for r in d['rows']]);r={'name':name,'state':l['bodies'][0]['state'],'h':l['h'],'v':v,'Bg':B,'summary':d['summary'],'fits':[]}
  for key in ['CoE','charge_center']:
   for w in [[0.,float(t[-1])],[2.,float(t[-1])],[0.,float(t[-1])/2]]:
    f=accel(t,[z[key][1] for z in d['rows']],w);r['fits'].append({'centroid':key,'window':w,'fit':f,'ratio_a_over_vBg':f['acceleration']/(v*B) if v*B else None})
  gm.append(r)
 for r in gm:
  if r['Bg']<=0:continue
  partner=next((z for z in gm if z['state']==r['state'] and z['h']==r['h'] and z['v']==r['v'] and z['Bg']==-r['Bg']),None)
  if partner:
   for j,f in enumerate(r['fits']):f['odd_acceleration']=(f['fit']['acceleration']-partner['fits'][j]['fit']['acceleration'])/2;f['odd_ratio']=f['odd_acceleration']/(r['v']*r['Bg']) if r['v'] else None
 save('gravitomagnetism',gm)
 # TT and static tidal diagnostics. No equilibrium or infinite-domain Love
 # number is inferred from a finite undamped transient.
 tt=[];tidal=[]
 for name,d in data.items():
  l=d['config']['lattice'];metric=l.get('metric',{});kind=metric.get('kind');t=np.array([r['t'] for r in d['rows']]);st=l['bodies'][0]['state']
  if kind=='tt':
   eps=metric['amplitude'];om=metric['omega'];q=np.array([r['quadrupole_xx_minus_yy'] for r in d['rows']]);mono=np.array([r['monopole_r2'] for r in d['rows']]);power=np.array([r['power_metric'] for r in d['rows']]);stresspower=np.array([r['TT_stress_power'] for r in d['rows']]);record={'name':name,'state':st,'h':l['h'],'dt':d['config']['dt'],'L':l['L'],'metric':metric,'t':t,'quadrupole':q,'monopole':mono,'power_metric':power,'power_stress':stresspower,'max_independent_power_discrepancy':float(np.max(abs(power-stresspower))),'summary':d['summary'],'core':{},'projections':[]}
   for radius in ['8.0','12.0','16.0']:record['core'][radius]=np.array([r['core_moments'][radius]['quadrupole_xx_minus_yy'] for r in d['rows']])
   ref=data.get('3d_rest_'+st+('_h06' if l['h']==.6 else '_h04'))
   if ref:
    tr=np.array([r['t'] for r in ref['rows']]);mask=t<=tr[-1]+1e-10;delta=mono[mask]-np.interp(t[mask],tr,[r['monopole_r2'] for r in ref['rows']]);record['matched_monopole_t']=t[mask];record['matched_monopole_delta']=delta;record['max_abs_matched_monopole_delta']=float(np.max(abs(delta)));record['max_abs_quadrupole']=float(np.max(abs(q)))
   for w in [[metric.get('ramp',0.),float(t[-1])],[float(t[-1])/2,float(t[-1])]]:
    mask=(t>=w[0])&(t<=w[1]);X=np.array([np.ones(mask.sum()),t[mask]-np.mean(t[mask]),np.sin(om*t[mask]),np.cos(om*t[mask])]).T
    for label,yy in [('global',q),*record['core'].items()]:ff=fit(X,yy[mask]/eps);record['projections'].append({'moment':label,'window':w,'response_per_strain':ff})
   tt.append(record)
  elif kind=='tidal':
   record={'name':name,'state':st,'h':l['h'],'L':l['L'],'metric':metric,'t':t,'Qzz':np.array([r['quadrupole_zz'] for r in d['rows']]),'summary':d['summary'],'core':{},'finite_window_response':[]}
   for radius in ['8.0','12.0','16.0']:record['core'][radius]=np.array([r['core_moments'][radius]['quadrupole_zz'] for r in d['rows']])
   for w in [[metric['ramp'],float(t[-1])],[float(t[-1])*2/3,float(t[-1])]]:
    mask=(t>=w[0])&(t<=w[1])
    for label,yy in [('global',record['Qzz']),*record['core'].items()]:rr=yy[mask]/metric['strength'];record['finite_window_response'].append({'moment':label,'window':w,'mean_Qzz_over_tide':float(np.mean(rr)),'min':float(np.min(rr)),'max':float(np.max(rr)),'standard_deviation_in_time':float(np.std(rr))})
   tidal.append(record)
 save('TT_response',tt);save('static_tidal_diagnostic',tidal)
 # Fixed-charge binding sequences. No intercept or slope is constrained.
 grav=saved_gravity();checks=[]
 for p in root.glob('gravity_*.json'):
  d=json.loads(p.read_text());out['input_paths'].append(str(p))
  if p.stem.startswith('gravity_checks'):checks.extend(d.get('rows',[]))
  else:grav.extend([r for r in d.get('rows',[]) if r.get('status')==0 and 'M_ADM' in r]);checks.extend(d.get('checks',[]))
 binding=[]
 for st in ['neutral','charged','high_em','partial','secondary_neutral','secondary_charged']:
  rows=sorted([r for r in grav if r['state_id']==st and r['R']==50.],key=lambda r:r['kappa']);E=state(st)['E_hat'];fits=[]
  for upper in [.005,.015,.04,.08]:
   select=[r for r in rows if r['kappa']<=upper];k=np.array([r['kappa'] for r in select]);y=np.array([r['M_ADM']/E for r in select])
   for order in [2,3]:
    ff=fit(np.array([k**i for i in range(order+1)]).T,y);ff.update({'max_kappa':upper,'order':order});fits.append(ff)
  binding.append({'state':st,'E_flat':E,'rows':[{k:r.get(k) for k in ['kappa','R','M_ADM','ADM_over_Eflat','minimum_F','center_lapse','R_wall','Qp_hat','Qm_hat','wp','wm','Komar_over_ADM']} for r in rows],'fits':fits})
 save('self_binding',binding)
 checksummary=[]
 for r in checks:
  if 'M_ADM' not in r:continue
  ref=next(x for x in grav if x['state_id']==r['state_id'] and x['kappa']==r['kappa'] and x['R']==50.)
  checksummary.append({'state':r['state_id'],'kappa':r['kappa'],'R':r['R'],'mass_difference':r['M_ADM']-ref['M_ADM'],'frequency_difference':r['wp']-ref['wp'],'independent':[{k:fd[k] for k in ['N','newton_residual','max_field_discrepancy','max_scaled_integral_discrepancy','M_ADM','M_Komar','frequency_discrepancy']} for fd in r.get('independent',[])]})
 save('radial_convergence',checksummary)
 # Geodesic coefficients fitted jointly across compositions and couplings, so
 # mass-squared and charge-squared columns are not degenerate.
 geos=[]
 for p in root.glob('geodesics_*.json'):
  d=json.loads(p.read_text());geos.extend(d['rows']);out['input_paths'].append(str(p))
 deflection=[];shapiro=[];orbitfits=[];metricfits=[]
 for gr in geos:
  for ma in gr['maps']:
   metricfits.append({'state':gr['state'],'kappa':gr['kappa'],'m':gr['m'],'q_squared':gr['q_squared'],'tol':ma['tol'],'fits':ma['result']['fits'],'RN_g00_max_discrepancy':ma['result']['exterior']['RN_g00_max_discrepancy'],'isotropic_map_max_discrepancy':ma['result']['exterior']['isotropic_algebraic_map_max_discrepancy']})
 for outer in [100.,300.,1000.]:
  for tol in [2e-10,2e-12]:
   for lower in [12.,20.,30.]:
    for order in [2,3]:
     X=[];yy=[];tags=[]
     for gr in geos:
      for r in gr['null']:
       if r['outer_factor']!=outer or r['tol']!=tol or r['impact_over_wall']<lower:continue
       x=gr['m']/r['b'];z=gr['q_squared']/r['b']**2;X.append([x,x*x,z]+([x**3,x*z] if order==3 else []));yy.append(r['deflection_subtracted_flat_finite_angle']);tags.append([gr['state'],gr['kappa'],r['b']])
     ff=fit(X,yy);ff.update({'outer_over_b':outer,'tol':tol,'min_b_over_wall':lower,'order':order,'column_names':['m/b','m^2/b^2','q2/b^2']+(['m^3/b^3','m*q2/b^3'] if order==3 else []),'raw_y':yy,'sample_tags':tags});deflection.append(ff)
 for outer in [16.,32.,64.]:
  for lower in [12.,20.,30.]:
   for order in [2,3]:
    X=[];yy=[]
    for gr in geos:
     for r in gr['shapiro']:
      if r['outer_factor']!=outer or r['tol']!=2e-12 or r['impact_over_wall']<lower:continue
      b=r['flat_endpoint_impact'];x=gr['m']/b;z=gr['q_squared']/b**2;X.append([x,x*x,z]+([x**3,x*z] if order==3 else []));yy.append(r['delay_fixed_endpoints']/b)
    ff=fit(X,yy);ff.update({'outer_over_flat_b':outer,'min_b_over_wall':lower,'order':order,'column_names':['m/b','m^2/b^2','q2/b^2']+(['m^3/b^3','m*q2/b^3'] if order==3 else []),'raw_y':yy});shapiro.append(ff)
 for ecc in [.1,.3,.5]:
  for lower in [20.,30.,45.]:
   for order in [2,3]:
    X=[];yy=[]
    for gr in geos:
     for r in gr['orbits']:
      if r['eccentricity']!=ecc or r['p_over_wall']<lower or r['tol']!=2e-12:continue
      x=gr['m']/r['p_orb'];chi=gr['q_squared']/gr['m']**2;X.append([x,chi*x,x*x,chi*x*x,chi*chi*x*x]+([x**3,chi*x**3,chi**2*x**3,chi**3*x**3] if order==3 else []));yy.append(r['advance'])
    ff=fit(X,yy);ff.update({'eccentricity':ecc,'min_p_over_wall':lower,'order':order,'columns':['m/p','q2/(m*p)','m^2/p^2','q2/p^2','q2^2/(m^2*p^2)']+(['m^3/p^3','m*q2/p^3','q2^2/(m*p^3)','q2^3/(m^3*p^3)'] if order==3 else []),'raw_y':yy});orbitfits.append(ff)
 save('isotropic_metric_fits',metricfits)
 metric_structure=[]
 for lower in [1.,2.,4.]:
  for order in [3,4,5]:
   selected=[(r,next(f for f in r['fits'] if f['min_r_over_R']==lower and f['order']==order)) for r in metricfits if r['tol']==2e-12]
   for sector in ['g00_coefficients','spatial_coefficients']:
    for power in [1,2,3]:
     X=[];yy=[]
     for r,f in selected:
      m=r['m'];q=r['q_squared'];X.append([m] if power==1 else [m*m,q] if power==2 else [m**3,m*q]);yy.append(f[sector][power-1])
     ff=fit(X,yy);ff.update({'min_r_over_R':lower,'radial_fit_order':order,'sector':sector,'rho_inverse_power':power,'columns':['m'] if power==1 else ['m^2','q2'] if power==2 else ['m^3','m*q2']});metric_structure.append(ff)
 save('isotropic_mass_charge_structure',metric_structure);save('deflection_fits',deflection);save('Shapiro_fits',shapiro);save('orbital_precession_fits',orbitfits)
 out['complete']=True;emit(args.output,out);print(json.dumps({'PDE_runs_analyzed':len(catalog),'geodesic_spacetimes':len(geos),'binding_states':len(binding),'physics_target_assertions':0}),flush=True)
if __name__=='__main__':main()
