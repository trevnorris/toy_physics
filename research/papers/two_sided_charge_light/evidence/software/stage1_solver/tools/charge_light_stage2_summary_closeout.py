"""Append LW diagnostics in a new summary; preserve original summary fields.
No EM PDE replay. The exact point-charge LW factor is distinguished from the
periodic-box normalization and frozen-image diagnostics.
"""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def main():
 p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();cfg=json.loads(a.input.read_text());base=json.loads(Path(cfg['legacy_summary']).read_text());rows=[];datasets={}
 def emit(**r):rows.append(r);print(json.dumps(r),flush=True)
 for name,path in cfg['runs'].items():
  d=json.loads(Path(path).read_text());ss=[r for r in d['rows'] if r['test']=='sample'];setup=next(r for r in d['rows'] if r['test']=='setup');times=np.array([r['t'] for r in ss]);X=np.array([r['X'] for r in ss]);v=np.array([r['velocity'] for r in ss]);spl=[CubicHermiteSpline(times,X[:,i,:],v[:,i,:]) for i in range(2)];cg=setup['c_gamma'];body=np.array(setup['body_mass']);mf=np.array(setup['EM_mass_open_benchmark']);md=body+mf;q=np.array(d['config']['charges']);eps=d['config']['epsilon'];local=[]
  for r in ss:
   t=r['t']
   if t<24 or t>30:continue
   xx=np.array(r['X']);vv=np.array(r['velocity']);acc=np.array(r['acceleration']);dist=np.linalg.norm(xx[1]-xx[0]);nh=(xx[1]-xx[0])/dist
   for i in range(2):
    j=1-i
    def delay(tr):return t-tr-np.linalg.norm(xx[i]-spl[j](tr))/cg
    tr=brentq(delay,0,t,xtol=1e-13) if delay(0)>0 else 0.;xr=spl[j](tr);vr=spl[j](tr,1);dr=xx[i]-xr;R=np.linalg.norm(dr);n=dr/R;beta=float(n@vr/cg);fac=(dist/R)**2*(1-float(vr@vr)/cg**2)/(1-beta)**2;gamma=(1-float(vv[i]@vv[i])/cg**2)**-.5
    # Requested factor applied to the existing static-box/open-self-mass comparator.
    astat=np.array(r['instantaneous_open_dressed_acceleration'])[i]@nh;abench=astat*fac;ar=float(acc[i]@nh);ratio=ar/abench;mgamma=body[i]+gamma**3*mf[i]
    fpoint=q[i]*q[j]/(4*np.pi*eps)*fac*(xx[i]-xx[j])/dist**3
    fbox0=np.array(r['frozen_partner_open_dressed_acceleration'])[i]*md[i];df0=xx[i]-X[0,j];fp0=q[i]*q[j]/(4*np.pi*eps)*df0/np.linalg.norm(df0)**3;fimage=fbox0-fp0
    rec=dict(test='collinear_LW',name=name,t=t,body=i+1,t_ret=float(tr),retarded_equation_residual=float(delay(tr)),R_ret=float(R),instantaneous_distance=float(dist),beta_r=beta,source_speed_over_cgamma=float(np.linalg.norm(vr)/cg),LW_over_open_instantaneous_E=float(fac),gamma_target=float(gamma),instantaneous_ratio=r['radial_over_instantaneous'][i],radial_over_collinear_LW_open_dressed=float(ratio),radial_over_collinear_LW_gamma3_EM_mass=float(ratio*mgamma/md[i]),radial_over_open_point_LW=float(ar/(fpoint@nh/md[i])),radial_over_LW_with_frozen_static_images=float(ar/((fpoint+fimage)@nh/md[i])),source_transverse_velocity=float(np.linalg.norm(vr-n*(n@vr))),scope='Exact collinear point-charge velocity-field factor; requested ratio rescales the static periodic-box force and is not an exact periodic retarded field. Frozen static images and Gaussian/core self-force remain separate approximations.')
    emit(**rec);local.append(rec)
  for i in [1,2]:
   rr=[r for r in local if r['body']==i];emit(test='LW_window',name=name,body=i,window=[24,30],LW_factor_mean=float(np.mean([r['LW_over_open_instantaneous_E'] for r in rr])),instantaneous_mean=float(np.mean([r['instantaneous_ratio'] for r in rr])),LW_rescaled_box_mean=float(np.mean([r['radial_over_collinear_LW_open_dressed'] for r in rr])),LW_gamma3_mean=float(np.mean([r['radial_over_collinear_LW_gamma3_EM_mass'] for r in rr])),LW_frozen_images_mean=float(np.mean([r['radial_over_LW_with_frozen_static_images'] for r in rr])),LW_rescaled_box_range=[min(r['radial_over_collinear_LW_open_dressed'] for r in rr),max(r['radial_over_collinear_LW_open_dressed'] for r in rr)])
  datasets[name]=ss
 base['closeout_LW_rows']=rows;base['closeout_source_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest();base['closeout_input_sha256']={str(p):hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in [cfg['legacy_summary'],*cfg['runs'].values()]};base['closeout_config']=cfg;a.output.write_text(json.dumps(base,indent=2)+'\n')
 if any(not np.isfinite(r['radial_over_collinear_LW_open_dressed']) for r in rows if r['test']=='collinear_LW'):raise RuntimeError('nonfinite LW reduction after raw emission')
 fig,ax=plt.subplots(2,2,figsize=(11,7))
 for column,name in enumerate(datasets):
  ss=datasets[name]
  for i in [1,2]:
   rr=[r for r in rows if r['test']=='collinear_LW' and r['name']==name and r['body']==i];t=[r['t'] for r in rr];ax[0,column].plot(t,[r['LW_over_open_instantaneous_E'] for r in rr],label=f'body {i} LW factor');ax[1,column].plot(t,[r['instantaneous_ratio'] for r in rr],ls=':',label=f'body {i} instantaneous');ax[1,column].plot(t,[r['radial_over_collinear_LW_open_dressed'] for r in rr],label=f'body {i} LW box-rescaled');ax[1,column].plot(t,[r['radial_over_collinear_LW_gamma3_EM_mass'] for r in rr],ls='--',label=f'body {i} gamma³ EM mass')
  ax[0,column].set(title=name,xlabel='substrate t',ylabel='point-charge LW / instantaneous field');ax[1,column].set(xlabel='substrate t',ylabel='live acceleration / comparator');ax[1,column].axhline(1,color='grey',lw=.8);ax[0,column].legend(fontsize=8);ax[1,column].legend(fontsize=7)
 fig.suptitle('Post-crossing Maxwell comparator; original dynamics figure preserved as *_pre_sharp.png');fig.tight_layout();fig.savefig(cfg['figure_output'],dpi=160);plt.close(fig)
if __name__=='__main__':main()
