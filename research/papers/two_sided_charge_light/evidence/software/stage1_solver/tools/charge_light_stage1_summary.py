"""Collect guarded Stage-1 evidence, compute comparisons and create figures.
No production states or Paper-1 files are written. No physics pass/fail guards.
"""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);ap.add_argument('--figure',type=Path,required=True);a=ap.parse_args();cfg=json.loads(a.input.read_text())
 loaded={k:json.loads(Path(v).read_text()) for k,v in cfg['measurements'].items()};out={'base_commit':cfg['base_commit'],'review_status':'uncommitted working results; formal review pending','inputs':{k:{'path':v,'sha256':hashlib.sha256(Path(v).read_bytes()).hexdigest()} for k,v in cfg['measurements'].items()},'comparisons':[]}
 def emit(test,**kw):
  row=dict(test=test,**kw);out['comparisons'].append(row);print(json.dumps(row),flush=True)
 summaries=[r for key in ('lattice_remaining','lattice_refined') for r in loaded[key]['rows'] if r['test']=='summary'];recovered=next(r for r in loaded['checks']['rows'] if r['test']=='recovered_A');summaries.insert(0,dict(recovered,protocol='A_open_transfer'));out['lattice_summaries']=summaries
 byname={r['protocol']:r for r in summaries}
 for name in ('B_closed_loop','C_mismatch_01'):
  coarse=byname[name];fine=byname[name+'_refined'];emit('refinement',protocol=name,zero_fractional_change=fine['post_E_zero']/coarse['post_E_zero']-1,transverse_fractional_change=fine['post_E_transverse']/coarse['post_E_transverse']-1,ratio_fractional_change=fine['post_transverse_over_zero']/coarse['post_transverse_over_zero']-1,coarse_error=coarse['max_energy_work_error'],fine_error=fine['max_energy_work_error'],scope='B zero is roundoff, so its relative change has no physical interpretation')
 mismatches=[byname[k] for k in ('C_mismatch_001','C_mismatch_01','C_mismatch_03')];xe=np.array([r['epsilon'] for r in mismatches]);yy=np.array([r['post_E_zero']/r['post_E_transverse'] for r in mismatches]);slope=float(np.polyfit(np.log(xe),np.log(yy),1)[0]);emit('mismatch_scaling',epsilon=xe.tolist(),Ezero_over_Etransverse=yy.tolist(),fitted_log_slope=slope,scope='three specified perturbations; asymptotic quadratic behavior of linear forced null directions, not all nonlinear contact mechanisms')
 erows=loaded['em']['rows'];iso=[r for r in erows if r['test']=='isolated'];families={}
 for name in dict.fromkeys(r['family'] for r in iso):
  vals=[r for r in iso if r['family']==name];dm=[r['D_over_M'] for r in vals];families[name]={'D_over_M_min':min(dm),'D_over_M_max':max(dm),'fractional_spread_over_min':max(dm)/min(dm)-1,'max_abs_MminusE':max(abs(r['equal_reference_mass_energy_discrepancy']) for r in vals),'radii':[r['R_g'] for r in vals]}
 emit('family_comparisons',families=families)
 guided=[r for r in loaded['bulk']['rows'] if r['test']=='guided'];loss=[r for r in loaded['bulk']['rows'] if r['test']=='loss_control'];r0=loss[0];bound=-np.log(.999)*r0['D_over_Iomega0']/r0['power_log_loss_per_wavelength']
 emit('optical_loss_bound',frequency_ratio=r0['ratio'],linearized_D_over_Iomega0_for_0p1percent_loss=bound,scope='weak-loss local tangent; not an exact root at the requested bound',max_group_energy_error=max(abs(r['power_group_residual']) for r in guided))
 # Every run: exact command, raw stdout, guard outcomes, source/config hashes.
 runs=[]
 for entry in cfg['runs']:
  folder=Path(entry['log_directory']);inv=json.loads((folder/'invocation.json').read_text());outcome=json.loads((folder/'outcome.json').read_text());limits=json.loads((folder/'effective-limits.json').read_text());stdout=(folder/'stdout').read_text();stderr=(folder/'stderr').read_text();cmd=inv['command'];sources={}
  for file in [cmd[1],cmd[cmd.index('--input')+1]]:
   p=Path(file);sources[file]=hashlib.sha256(p.read_bytes()).hexdigest()
  row={'label':entry['label'],'guarded_command':['python3','scripts/s11c_guarded_run.py','--pool',inv['pool'],'--memory-gib',str(inv['memoryMax']//2**30),'--log-directory',entry['log_directory'],'--']+cmd,'sources_current_sha256':sources,'startedUtc':inv['startedUtc'],'exit_code':outcome['exitCode'],'wall_seconds':outcome['wallSeconds'],'memory_max':limits['memory.max'],'swap_max':limits['memory.swap.max'],'wall_deadline':inv['wallDeadlineSeconds'],'inactivity_deadline':inv['inactivityDeadlineSeconds'],'literal_stdout':stdout,'literal_stderr':stderr}
  if entry['label']=='lattice_A_initial':
   row['executed_source_sha256']=loaded['checks']['recovered_A_source_sha256'];row['executed_source_snapshot']=loaded['checks']['recovered_A_source_snapshot'];row['disposition']='A integration completed through 2T; summary failed on NumPy API; data recovered without replay; later script changes only np.trapezoid to np.trapz'
  samples=[json.loads(line) for line in (folder/'resource-samples.jsonl').read_text().splitlines()]
  row['recorded_peak_memory_bytes']=max((int(s.get('memory.peak',0)) for s in samples),default=0)
  row['last_resource_sample_utc']=samples[-1]['utc'] if samples else None
  row['stdout_sha256']=hashlib.sha256((folder/'stdout').read_bytes()).hexdigest()
  row['stdout_bytes']=(folder/'stdout').stat().st_size
  runs.append(row);emit('provenance',label=entry['label'],exit_code=outcome['exitCode'],memory_max=limits['memory.max'],swap_max=limits['memory.swap.max'],deadlines=[inv['wallDeadlineSeconds'],inv['inactivityDeadlineSeconds']])
 out['runs']=runs;out['source_sha256']={p:hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in cfg['sources']};out['baseline_hashes']={p:hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in cfg['baselines']}
 out['scope']=['Maxwell minimal coupling and bulk internal-reference action are hypotheses, not emerged laws.','No unified Part-2 action locked; no production state loaded.','Closed-loop torque continuity is not by itself moving-monopole charge continuity.','Helicity census is of the specified isotropic quadratic sectors and their stated couplings, not every possible supersolid.','No formal review launched.']
 fig,axs=plt.subplots(2,3,figsize=(14,8));ax=axs.ravel()
 for name in ['neutral','mixed_plus','negative_collar','area_collar','speed_low','speed_high','different_lambda']:
  v=[r for r in iso if r['family']==name];ax[0].plot([r['R_g'] for r in v],[r['D_over_M'] for r in v],'o-',label=name)
 ax[0].set(xlabel='Drain radius Rg',ylabel='D_mass / M',title='Homogeneous support vs area and speed controls');ax[0].legend(fontsize=7)
 for name in ['B_closed_loop_refined','C_mismatch_01_refined']:
  ss=[r for r in loaded['lattice_refined']['rows'] if r.get('test')=='sample' and r.get('protocol')==name];ax[1].semilogy([r['t']/r['T'] for r in ss],[max(r['E_zero'],1e-42) for r in ss],label=name+' zero');ax[1].semilogy([r['t']/r['T'] for r in ss],[max(r['E_transverse'],1e-42) for r in ss],ls='--',label=name+' transverse')
 ax[1].axvline(1,color='gray');ax[1].set(xlabel='t / T',ylabel='Stored energy',title='Direct-coordinate transport (B zero at roundoff)');ax[1].legend(fontsize=6)
 ax[2].loglog(xe,yy,'o-');ax[2].loglog(xe,yy[0]*(xe/xe[0])**2,'--',label='quadratic guide');ax[2].set(xlabel='Loop-balance perturbation',ylabel='E_zero / E_transverse',title=f'Residual leakage slope {slope:.6f}');ax[2].legend(fontsize=8)
 ax[3].semilogx([r['ratio'] for r in guided],[r['c_ph'] for r in guided],'o-',label='phase');ax[3].semilogx([r['ratio'] for r in guided],[r['c_g'] for r in guided],'s-',label='group');ax[3].set(xlabel='omega / omega0',ylabel='Speed per substrate t',title='Two identical optical polarizations');ax[3].legend()
 for damp in sorted(set(r['D_over_Iomega0'] for r in loss)):
  ss=[r for r in loss if r['D_over_Iomega0']==damp];ax[4].loglog([r['ratio'] for r in ss],[r['power_log_loss_per_wavelength'] for r in ss],'o-',label=f'D/(I omega0)={damp:g}')
 ax[4].set(xlabel='omega / omega0',ylabel='Power log-loss per wavelength',title='Small bulk damping is restrictive at low frequency');ax[4].legend(fontsize=7)
 bal=[r for r in loaded['balance']['rows'] if r['test']=='normal_budget' and r['delta_P']==0];ax[5].loglog([r['L'] for r in bal],[r['outer_advective'] for r in bal],'o-',label='outer advective');ax[5].loglog([r['L'] for r in bal],[r['plane_dynamic_pressure_flux'] for r in bal],'s-',label='plane pressure flux');ax[5].set(xlabel='CV outer radius',ylabel='Normal momentum flux magnitude',title='Vanishing far advection does not remove near traction');ax[5].legend(fontsize=8)
 ax[5].set_title('Far advection vs near pressure traction')
 for panel in ax:panel.title.set_fontsize(10)
 fig.tight_layout();a.figure.parent.mkdir(parents=True,exist_ok=True);fig.savefig(a.figure,dpi=170,bbox_inches='tight');plt.close(fig);out['figure']={'path':str(a.figure),'sha256':hashlib.sha256(a.figure.read_bytes()).hexdigest()}
 a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
