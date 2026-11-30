#!/usr/bin/env python3
"""Restore the measured torus field to explicit saved-trajectory comparators.

Read only the three frozen JSON inputs. No PDE imports or trajectory retiming.
Raw calculated rows precede finite/denominator validity checks. No target-match
assertions. All means are unweighted means over the declared saved integer times.
"""
import argparse,json,hashlib,math
from pathlib import Path
import numpy as np

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();root=a.input.resolve().parent.parent;cfg=json.loads(a.input.read_text());rows=[];inputs={}
 def read(key):
  f=root/cfg['inputs'][key];inputs[str(f.relative_to(root))]=sha(f);return json.loads(f.read_text())
 def emit(**r):rows.append(r);print(json.dumps(r),flush=True)
 summary=read('summary');lw={(r['name'],r['body'],r['t']):(i,r) for i,r in enumerate(summary['closeout_LW_rows']) if r['test']=='collinear_LW'}
 for case in ['E1','E2']:
  d=read(case);cfg0=d['config'];setup=next(r for r in d['rows'] if r['test']=='setup');samples=[(i,r) for i,r in enumerate(d['rows']) if r['test']=='sample'];initial=samples[0][1];X0=np.array(initial['X']);q=np.array(cfg0['charges']);mass=np.array(setup['body_mass'])+np.array(setup['EM_mass_open_benchmark']);eps=cfg0['epsilon'];V=cfg0['L']**3
  nh0=(X0[1]-X0[0])/np.linalg.norm(X0[1]-X0[0]);image0=[]
  for i in range(2):
   dr=X0[i]-X0[1-i];point=q[i]*q[1-i]*dr/(4*np.pi*eps*np.linalg.norm(dr)**3)
   image0.append(np.array(initial['frozen_partner_open_dressed_acceleration'])[i]*mass[i]-point)
  for idx,r in samples:
   t=r['t'];xx=np.array(r['X']);nh=(xx[1]-xx[0])/np.linalg.norm(xx[1]-xx[0]);acc=np.array(r['acceleration']);E0=np.array(r['uniform_E']);Eidentity=-np.sum(q[:,None]*(xx-X0),axis=0)/(eps*V)
   for i in range(2):
    ar=float(acc[i]@nh);fu=float(q[i]*E0@nh);astat=float(np.array(r['instantaneous_open_dressed_acceleration'])[i]@nh);fstat=astat*mass[i];ffrozen=float(np.array(r['frozen_partner_open_dressed_acceleration'])[i]@nh)*mass[i]
    rec=dict(test='sample',case=case,body=i+1,t=t,raw_selector='/rows/'+str(idx),uniform_E=E0.tolist(),uniform_identity_residual=(E0-Eidentity).tolist(),uniform_force_radial=fu,instantaneous_static_force_radial=fstat,live_acceleration_radial=ar,effective_mass=float(mass[i]),opposition_percent_static=-100*fu/fstat,opposition_percent_frozen=-100*fu/ffrozen,opposition_percent_live=-100*fu/(ar*mass[i]))
    if (case,i+1,t) in lw:
     li,l=lw[case,i+1,t];fac=l['LW_over_open_instantaneous_E'];box=astat*fac;sourcefrozen=ar/l['radial_over_LW_with_frozen_static_images'];dr=xx[i]-xx[1-i];point=q[i]*q[1-i]*fac*dr/(4*np.pi*eps*np.linalg.norm(dr)**3);fixedimage=float((point+image0[i])@nh)/mass[i];au=fu/mass[i];selfimage=float((-q[i]**2*(xx[i]-X0[i])/(3*eps*V))@nh)/mass[i]
     rec.update(lw_selector='/closeout_LW_rows/'+str(li),LW_factor=fac,raw_box=ar/box,restored_box=ar/(box+au),raw_source_frozen_images=ar/sourcefrozen,restored_source_frozen_images=ar/(sourcefrozen+au),raw_initial_frozen_images=ar/fixedimage,restored_initial_frozen_images=ar/(fixedimage+au),analytic_self_image_acceleration=selfimage,restored_source_images_plus_analytic_self=ar/(sourcefrozen+au+selfimage),restored_initial_images_plus_analytic_self=ar/(fixedimage+au+selfimage),restored_box_plus_analytic_self=ar/(box+au+selfimage),longitudinal_mass_raw=l['radial_over_collinear_LW_gamma3_EM_mass'])
    emit(**rec)
  for i in [1,2]:
   for name,window in [('pre',cfg['pre_window']),('late',cfg['late_window'])]:
    ss=[r for r in rows if r['test']=='sample' and r['case']==case and r['body']==i and window[0]<=r['t']<=window[1]]
    result=dict(test='window',case=case,body=i,window_name=name,window=window,sample_times=[r['t'] for r in ss],statistic='arithmetic mean; ranges over the same seven saved integer times')
    for field in ['opposition_percent_static','opposition_percent_frozen','opposition_percent_live']:
     vv=[r[field] for r in ss];result[field+'_min']=min(vv);result[field+'_max']=max(vv)
    if name=='late':
     for field in ['raw_box','restored_box','raw_source_frozen_images','restored_source_frozen_images','raw_initial_frozen_images','restored_initial_frozen_images','restored_source_images_plus_analytic_self','restored_initial_images_plus_analytic_self','restored_box_plus_analytic_self','longitudinal_mass_raw']:result[field+'_mean']=float(np.mean([r[field] for r in ss]))
    emit(**result)
 out={'input_config':cfg,'inputs_sha256':inputs,'source_sha256':sha(Path(__file__)),'config_sha256':sha(a.input),'arithmetic':'IEEE float64 on full saved numeric tokens; output repr retains full precision; no claim of exact continuum accuracy','image_conventions':{'source_frozen':'Baseline saved comparator holds partner at its initial position but evaluates the image contribution at the moving target.','initial_frozen':'Pass 2 freezes the initial static periodic-minus-open force at both initial positions, then adds the saved point-charge LW field at the current target.','self_image':'Separate analytic unretarded estimate -q_i^2 [X_i(t)-X_i(0)]/(3 epsilon V); not a periodic retarded solution.'},'rows':rows,'review':'Author-written diagnostic, not independent review'}
 a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(out,indent=2)+'\n')
 def finite(x):
  if isinstance(x,float):return math.isfinite(x)
  if isinstance(x,dict):return all(finite(v) for v in x.values())
  if isinstance(x,list):return all(finite(v) for v in x)
  return True
 if not finite(rows):raise ValueError('Nonfinite raw diagnostic emitted and saved')
if __name__=='__main__':main()
