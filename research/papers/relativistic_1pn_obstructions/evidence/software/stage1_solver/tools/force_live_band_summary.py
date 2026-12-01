"""Reduce direct-coordinate live-band measurements; no production input."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--refinement',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();a.output.mkdir(parents=True,exist_ok=True)
data=json.loads(a.input.read_text());fine=json.loads(a.refinement.read_text());out=[]
def emit(**r):out.append(r);print(json.dumps(r),flush=True)
def reduce(data,label):
 for protocol in ('harmonic','pulse','detach'):
  z=[r for r in data['rows'] if r['test']=='sample' and r['protocol']==protocol]
  if not z:continue
  T=z[0]['T'];post=[r for r in z if r['t']>=T];during=[r for r in z if 0<r['t']<T]
  avg=lambda seq,key:float(np.trapz([r[key] for r in seq],[r['t'] for r in seq])/(seq[-1]['t']-seq[0]['t']))
  tau=np.array([r['t']-T for r in post]);norm2=np.array([r['bare_zero_displacement_norm']**2 for r in post]);poly=np.polynomial.polynomial.polyfit(tau,norm2,2)
  r=dict(test='summary',label=label,protocol=protocol,T=T,final_energy=z[-1]['total'],final_work=z[-1]['work'],max_energy_error=max(abs(r['energy_error']) for r in z),max_partition_error=max(abs(r['partition_error']) for r in z),max_fixed_null_energy_abs=max(abs(r['coupled_null_kinetic_if_fixed']) for r in z),during_transverse=avg(during,'transverse'),during_zero=avg(during,'bare_zero_kinetic'),post_transverse=avg(post,'transverse'),post_zero=avg(post,'bare_zero_kinetic'),post_zero_relative_range=(max(r['bare_zero_kinetic'] for r in post)-min(r['bare_zero_kinetic'] for r in post))/avg(post,'bare_zero_kinetic'),post_norm2_quadratic_coefficient=float(poly[2]),twice_post_zero=2*avg(post,'bare_zero_kinetic'))
  r['during_ratio']=r['during_transverse']/r['during_zero'];r['post_ratio']=r['post_transverse']/r['post_zero'];emit(**r)
reduce(data,'coarse');reduce(fine,'fine')
c=next(r for r in out if r['label']=='coarse' and r['protocol']=='detach');f=next(r for r in out if r['label']=='fine');emit(test='refinement',post_zero_relative_change=f['post_zero']/c['post_zero']-1,post_transverse_relative_change=f['post_transverse']/c['post_transverse']-1,post_ratio_relative_change=f['post_ratio']/c['post_ratio']-1,drift_quadratic_relative_error=f['post_norm2_quadratic_coefficient']/f['twice_post_zero']-1)
fig,ax=plt.subplots(2,2,figsize=(11,8),layout='constrained')
for j,protocol in enumerate(('harmonic','pulse','detach')):
 z=[r for r in data['rows'] if r['test']=='sample' and r['protocol']==protocol];p=ax.flat[j]
 for key in ('transverse','bare_zero_kinetic','roll','contact'):
  p.semilogy([r['t']/r['T'] for r in z],[max(r[key],1e-30) for r in z],label=key)
 p.axvline(1,color='black',ls=':');p.set(title=protocol,xlabel='Substrate t / drive duration',ylabel='Energy',ylim=(1e-18,1e-6));p.legend(fontsize=7)
z=[r for r in fine['rows'] if r['test']=='sample' and r['protocol']=='detach'];post=[r for r in z if r['t']>=r['T']]
ax[1,1].plot([r['t']/r['T'] for r in post],[r['bare_zero_displacement_norm'] for r in post]);ax[1,1].set(title='Detached zero-mode displacement continues growing',xlabel='Substrate t / drive duration',ylabel='Mass-weighted displacement norm')
fig.savefig(a.output/'force_live_band_cleanup.png',dpi=150)
(a.output/'summary.json').write_text(json.dumps(out,indent=2)+'\n')
