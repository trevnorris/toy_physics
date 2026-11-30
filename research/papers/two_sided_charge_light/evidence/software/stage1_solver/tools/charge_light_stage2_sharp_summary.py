"""Saved sharp/graded optical comparisons, no target-answer pass/fail tests."""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def main():
 p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();cfg=json.loads(a.input.read_text());rows=[];loaded={};hashes={}
 def emit(**r):rows.append(r);print(json.dumps(r),flush=True)
 for name,path in cfg['sharp_runs'].items():
  f=Path(path);hashes[path]=hashlib.sha256(f.read_bytes()).hexdigest();d=json.loads(f.read_text());loaded[name]=d;ss=[r for r in d['rows'] if r['test']=='sample'];last=ss[-1];setup=next(r for r in d['rows'] if r['test']=='setup');completed=d['rows'][-1];comparator=next(r for r in d['rows'] if r['test']=='optical_comparator');eigen=next(r for r in d['rows'] if r['test']=='initial_eigenmode');time=np.array([r['t'] for r in ss]);cent=np.array([r['centroid'] for r in ss]);E0=ss[0]['total_energy']
  emit(test='sharp_run',name=name,terminal_record=completed['test'],time_end=last['t'],half_input_arrival=completed.get('half_input_flux_time'),mean_arrival=completed.get('conditional_flux_mean_arrival'),predicted_delay=comparator['geometric_optics_delay'],centroid_fit_speed=float(np.polyfit(time,cent,1)[0]),discrete_group_speed=eigen['grid_cg'],analytic_group_speed=setup['analytic_cg'],max_relative_energy_error=max(abs(r['relative_energy_error']) for r in ss),max_strip_flux_closure=max(abs(r['strip_flux_closure']) for r in ss),max_far_flux_closure=max(abs(r['far_bulk_flux_closure']) for r in ss),max_boundary_energy_fraction=max(r['periodic_boundary_energy_fraction'] for r in ss),transmitted=completed.get('transmitted_plane_fraction'),reflected=completed.get('reflected_plane_fraction'),energy_middle=last['energy_middle'],energy_left=last['energy_left'],energy_right=last['energy_right'],net_far_flux_over_E0=float(sum(last['integrated_flux'][2:])/E0),max_checkerboard_kinetic_over_E0=max(r['checkerboard_kinetic']/E0 for r in ss),bulk_energy_initial=ss[0]['bulk_energy_fraction'],bulk_energy_final=last['bulk_energy_fraction'])
 summary={r['name']:r for r in rows if r['test']=='sharp_run'};diffs={}
 for name in summary:
  if 'uniform' in name:continue
  ref='sharp_uniform_refine' if 'refine' in name else 'sharp_uniform';d=summary[name];u=summary[ref];delta=d['half_input_arrival']-u['half_input_arrival'] if d['half_input_arrival'] is not None and u['half_input_arrival'] is not None else None;mean=d['mean_arrival']-u['mean_arrival'] if d['mean_arrival'] is not None else None;diffs[name]=delta
  emit(test='sharp_delay',name=name,reference=ref,half_input_delay=delta,mean_delay=mean,continuum_delay=d['predicted_delay'],half_input_residual=None if delta is None else delta-d['predicted_delay'],half_input_ratio=None if delta is None else delta/d['predicted_delay'],mean_ratio=None if mean is None else mean/d['predicted_delay'])
 if 'sharp_thin_refine' in diffs and diffs['sharp_thin_refine'] is not None and diffs['sharp_thin'] is not None:
  emit(test='refinement_comparison',primary_delay=diffs['sharp_thin'],refined_delay=diffs['sharp_thin_refine'],primary_absolute_error=abs(diffs['sharp_thin']-summary['sharp_thin']['predicted_delay']),refined_absolute_error=abs(diffs['sharp_thin_refine']-summary['sharp_thin_refine']['predicted_delay']),scope='Raw error comparison; stop decision belongs to review of the declared criterion, not a target-answer assertion.')
 # Reproduce only the old material-fraction geometry, not its PDE.
 oldloaded={}
 for name,path in cfg['graded_runs'].items():
  f=Path(path);hashes[path]=hashlib.sha256(f.read_bytes()).hexdigest();old=json.loads(f.read_text());oldloaded[name]=old;c=old['config'];setup=next(r for r in old['rows'] if r['test']=='setup');nx=c['Nx'];nw=c['Nw'];dw=2*c['w_max']/(nw-1);x=(np.arange(nx)-nx//2)*setup['dx'];w=np.linspace(-c['w_max'],c['w_max'],nw);H=c['H0']*(1-c['thin_fraction']*np.exp(-.5*(x/setup['W'])**2));He=c['H0']*(1-c['thin_fraction']*np.exp(-.5*((x+setup['dx']/2)/setup['W'])**2));vw=np.full(nw,dw);vw[[0,-1]]*=.5;lo=w-vw/2;hi=w+vw/2;lo[0]=w[0];hi[0]=w[0]+dw/2;lo[-1]=w[-1]-dw/2;hi[-1]=w[-1]
  def frac(lo,hi,H):return 1-np.maximum(0,np.minimum(hi,H/2)-np.maximum(lo,-H/2))/(hi-lo)
  fx=np.clip(frac(lo[None,:],hi[None,:],He[:,None]),0,1);fw=np.clip(frac(w[:-1][None,:],w[1:][None,:],H[:,None]),0,1);star=1-c['omega_ratio']**2
  for channel,arr,coord in [('fx',fx,w),('fw',fw,(w[:-1]+w[1:])/2)]:
   limits=[]
   for j in range(arr.shape[1]):
    mn=float(arr[:,j].min());mx=float(arr[:,j].max())
    if mx-mn>1e-12:limits.append({'xi':float(coord[j]),'min':mn,'max':mx,'fstar_straddled':bool(mn<star<mx),'closest_sample_distance':float(np.min(abs(arr[:,j]-star)))})
   emit(test='graded_resonance_geometry',name=name,channel=channel,dw=dw,f_star=star,varying_layers=limits,scope='Crossing is of the smooth parallel-mixture law along x; a finite grid need not place a sample exactly at its zero modulus.')
 result={'config':cfg,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'inputs_sha256':hashes,'rows':rows};a.output.write_text(json.dumps(result,indent=2)+'\n')
 for name,d in loaded.items():
  if d['rows'][-1]['test']!='completed':raise RuntimeError('Incomplete numerical run '+name)
 fig,ax=plt.subplots(2,2,figsize=(11,8))
 for name,d in loaded.items():
  ss=[r for r in d['rows'] if r['test']=='sample'];tt=np.array([r['t'] for r in ss]);E0=ss[0]['total_energy'];ax[0,0].plot(tt/1e5,[r['integrated_flux'][1]/E0 for r in ss],label=name);ax[0,1].semilogy(tt/1e5,[max(abs(r['strip_flux_closure']),1e-18) for r in ss],label=name)
 for name,d in oldloaded.items():
  if 'uniform' in name:continue
  ss=[r for r in d['rows'] if r['test']=='sample'];tt=np.array([r['t'] for r in ss]);E0=ss[0]['total_energy'];ax[1,0].plot(tt/1e5,[r['integrated_flux'][0]/E0 for r in ss],label=name)
 delays=[r for r in rows if r['test']=='sharp_delay'];pos=np.arange(len(delays));ax[1,1].bar(pos-.17,[np.nan if r['half_input_delay'] is None else r['half_input_delay'] for r in delays],width=.34,label='measured half-input delay');ax[1,1].bar(pos+.17,[r['continuum_delay'] for r in delays],width=.34,label='continuum group integral');ax[1,1].set_xticks(pos,[r['name'].replace('sharp_','') for r in delays]);ax[0,0].set(title='Sharp-interface detector transport',xlabel='substrate t / 1e5',ylabel='net detector energy / initial');ax[0,1].set(title='Exact discrete local flux accounting',xlabel='substrate t / 1e5',ylabel='strip energy-flux closure');ax[1,0].set(title='Preserved graded-interface controls',xlabel='substrate t / 1e5',ylabel='old detector diagnostic / initial');ax[1,1].set(title='Delay signs and convergence',ylabel='substrate-time delay')
 for axx in ax.ravel():axx.legend(fontsize=6)
 fig.suptitle('Sharp coexistence interface versus parallel-mixture resonance');fig.tight_layout();fig.savefig(cfg['figure_output'],dpi=160);plt.close(fig)
if __name__=='__main__':main()
