"""Reduce saved Stage 2 trajectories without replaying an evolution.
No physics target assertions. Raw summaries precede numerical validity checks.
"""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();cfg=json.loads(a.input.read_text());rows=[];loaded={};inputs={}
 def emit(**r):rows.append(r);print(json.dumps(r),flush=True)
 def save():a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps({'config':cfg,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'inputs_sha256':inputs,'rows':rows},indent=2)+'\n')
 for name,path in cfg['runs'].items():
  p=Path(path);inputs[str(p)]=hashlib.sha256(p.read_bytes()).hexdigest();d=json.loads(p.read_text());loaded[name]=d;rr=d['rows'];ss=[r for r in rr if r['test']=='sample'];setup=next((r for r in rr if r['test']=='setup'),{})
  if name.startswith('em_'):
   E0=ss[0]['total_energy'];last=ss[-1];body=np.array(setup['body_mass']);mf=np.array(setup['EM_mass_open_benchmark']);pre=[r for r in ss if 8<=r['t']<=14];post=[r for r in ss if 25<=r['t']<=30]
   apparent=[]
   for r in pre:
    sep=np.diff(np.array(r['X']),axis=0)[0];nh=sep/np.linalg.norm(sep);acc=np.array(r['acceleration'])@nh;fe=np.array(r['electric_force_by_source']);fb=np.array(r['magnetic_force_by_source']);partner=np.array([(fe[i,1-i]+fb[i,1-i])@nh for i in range(2)]);apparent.append((partner/acc-body)/mf)
   emit(test='em_summary',name=name,time_end=last['t'],max_absolute_energy_error=max(abs(r['energy_error']) for r in ss),max_relative_energy_error=max(abs(r['energy_error']/E0) for r in ss),max_momentum_norm_error=max(float(np.linalg.norm(r['momentum_error'])) for r in ss),max_relative_Gauss=max(r['gauss_relative'] for r in ss),max_magnetic_Gauss=max(r['magnetic_gauss_L2'] for r in ss),max_longitudinal_W_kinetic=max(r['longitudinal_W_kinetic'] for r in ss),initial_acceleration=ss[0]['acceleration'],initial_over_open_dressed=ss[0]['radial_over_frozen'],pre_window=[8,14],pre_frozen_ratio_mean=np.mean([r['radial_over_frozen'] for r in pre],axis=0).tolist(),pre_frozen_ratio_min=np.min([r['radial_over_frozen'] for r in pre],axis=0).tolist(),pre_frozen_ratio_max=np.max([r['radial_over_frozen'] for r in pre],axis=0).tolist(),pre_apparent_mass_over_4thirds_mean=np.mean(apparent,axis=0).tolist(),post_instantaneous_ratio_mean=np.mean([r['radial_over_instantaneous'] for r in post],axis=0).tolist(),post_instantaneous_ratio_min=np.min([r['radial_over_instantaneous'] for r in post],axis=0).tolist(),post_instantaneous_ratio_max=np.max([r['radial_over_instantaneous'] for r in post],axis=0).tolist(),final_velocity=last['velocity'],scope='apparent partner-force/acceleration includes radiation, finite-box and evolving-field effects; it is not an independent mass fit or an exact causal comparator')
  if name.startswith('guided_'):
   tt=np.array([r['t'] for r in ss]);E0=ss[0]['total_energy'];cent=np.array([r['centroid'] for r in ss]);F=np.array([r['integrated_flux'][0]/E0 for r in ss]);R=np.array([r['integrated_flux'][1]/E0 for r in ss]);eigen=next(r for r in rr if r['test']=='initial_eigenmode');slope=float(np.polyfit(tt,cent,1)[0]);last=ss[-1]
   # Arrival conditional on flux observed by t_end, using cumulative flux rather
   # than undersampled carrier-scale instantaneous power.
   arrival=float((tt[-1]*F[-1]-np.trapz(F,tt))/F[-1]) if F[-1]!=0 else None
   crossing=None
   for i in range(1,len(tt)):
    if F[i-1]<.5<=F[i]:crossing=float(tt[i-1]+(tt[i]-tt[i-1])*(.5-F[i-1])/(F[i]-F[i-1]));break
   H0=d['config']['H0'];I=d['config']['I_b'];rho=d['config']['rho'];C=d['config']['C'];omega=setup['omega'];eps=1e-4
   def wave(w,H):
    mb=-C*I*w*w/(C-I*w*w)
    def fun(k):
     p2=rho*w*w/C-k*k
     if p2>=0:p=np.sqrt(p2);z=p*np.tan(p*H/2)
     else:p=np.sqrt(-p2);z=-p*np.tanh(p*H/2)
     return C*z-mb*np.sqrt(k*k-rho*w*w/mb)
    lo=w*np.sqrt(rho/C)*(1+1e-10);return brentq(fun,lo,4*lo,xtol=1e-16)
   def cg(H):return 2*eps*omega/(wave(omega*(1+eps),H)-wave(omega*(1-eps),H))
   alpha_ph=float(-(np.log(wave(omega,H0*(1+eps)))-np.log(wave(omega,H0*(1-eps))))/(np.log(1+eps)-np.log(1-eps)))
   alpha_g=float((np.log(cg(H0*(1+eps)))-np.log(cg(H0*(1-eps))))/(np.log(1+eps)-np.log(1-eps)))
   W=setup['W'];delta=d['config']['thin_fraction'];x0=-d['config']['start_widths']*W;xd=d['config']['detector_widths']*W;pred=quad(lambda x:1/cg(H0*(1-delta*np.exp(-.5*(x/W)**2)))-1/cg(H0),x0,xd,epsabs=1e-5,limit=150)[0]
   emit(test='guided_summary',name=name,max_relative_energy_error=max(abs(r['relative_energy_error']) for r in ss),centroid_fit_speed=slope,discrete_center_group_speed=eigen['grid_cg'],continuum_center_group_speed=setup['analytic_cg'],centroid_fit_over_continuum=slope/setup['analytic_cg'],centroid_fit_over_discrete=slope/eigen['grid_cg'],final_centroid=cent[-1],final_bulk_energy_fraction=last['bulk_energy_fraction'],initial_bulk_energy_fraction=ss[0]['bulk_energy_fraction'],final_energy_right=last['energy_right'],final_energy_left=last['energy_left'],final_energy_middle=1-last['energy_right']-last['energy_left'],final_transmitted_flux_over_E0=F[-1],final_reference_net_flux_over_E0=R[-1],conditional_flux_arrival=arrival,half_input_flux_time=crossing,net_far_bulk_flux_over_E0=(np.array(last['integrated_flux'][2:])/E0).tolist(),maximum_far_bulk_energy_fraction=max(r['far_bulk_energy_fraction'] for r in ss),maximum_absolute_internal_bulk_power=max(float(np.max(abs(np.array(r['outward_internal_bulk_power'])))) for r in ss),alpha_phase=alpha_ph,alpha_group=alpha_g,geometric_optics_delay_prediction=pred,scope='finite observation window; final spatial partitions are not asymptotic scattering coefficients; cumulative flux uses full-time-step trapezoidal quadrature, not exact midpoint work')
  if name.startswith('monopole'):
   for r in rr:
    if r['test']=='summary':emit(test='lattice_summary',name=name,**{k:v for k,v in r.items() if k!='test'},post_transverse_over_zero=r['post_E_transverse']/r['post_E_zero'],scope='ratio denominator is roundoff-level zero energy, not a resolved leakage measurement')
 save()
 for name in ['em_e4_grid','em_e4_dt']:
  s0=[r for r in loaded['em_e1']['rows'] if r['test']=='sample'];s1=[r for r in loaded[name]['rows'] if r['test']=='sample'];pairs=[(r,next(z for z in s1 if abs(z['t']-r['t'])<1e-8)) for r in s0];dx=max(float(np.max(abs(np.array(r['X'])-np.array(z['X'])))) for r,z in pairs);da=max(float(np.max(abs(np.array(r['acceleration'])-np.array(z['acceleration'])))) for r,z in pairs);scale=max(float(np.max(abs(np.array(r['acceleration'])))) for r in s0)
  emit(test='em_refinement',name=name,max_position_difference=dx,max_acceleration_difference=da,max_acceleration_difference_over_primary_peak=da/scale)
 for time in [0,5,10,15,20,25,30]:
  samples={n:next(r for r in loaded[n]['rows'] if r['test']=='sample' and abs(r['t']-time)<1e-8) for n in ['em_e3_parallel','em_e3_antiparallel','em_e3_turnon']};pa=samples['em_e3_parallel'];an=samples['em_e3_antiparallel'];tu=samples['em_e3_turnon'];fm=lambda r:np.array([r['magnetic_force_by_source'][i][1-i][0] for i in range(2)]);fe=lambda r:np.array([r['electric_force_by_source'][i][1-i][0] for i in range(2)]);fd=lambda r:np.array(r['finite_box_Darwin_magnetic'])[:,0];delta=fm(pa)-fm(an);dd=fd(pa)-fd(an)
  emit(test='magnetic_comparison',t=time,parallel_partner_magnetic_x=fm(pa).tolist(),antiparallel_partner_magnetic_x=fm(an).tolist(),magnetic_difference=delta.tolist(),instantaneous_Darwin_difference=dd.tolist(),difference_ratio=(delta/dd).tolist(),electric_difference=(fe(pa)-fe(an)).tolist(),turnon_partner_magnetic_x=fm(tu).tolist(),turnon_over_instantaneous_Darwin=(fm(tu)/fd(tu)).tolist(),scope='t=0 boosted comparison isolates magnetic sign reversal at common geometry; later freely moving configurations differ and have retarded acceleration fields')
 summaries={r['name']:r for r in rows if r['test']=='guided_summary'}
 for thin,uniform in [('guided_thin','guided_uniform'),('guided_thick','guided_uniform'),('guided_thin_refine','guided_uniform_refine')]:
  t=summaries[thin];u=summaries[uniform];delay=t['half_input_flux_time']-u['half_input_flux_time'] if t['half_input_flux_time'] is not None and u['half_input_flux_time'] is not None else None
  emit(test='guided_comparison',name=thin,reference=uniform,half_input_flux_delay=delay,conditional_mean_flux_delay=t['conditional_flux_arrival']-u['conditional_flux_arrival'],centroid_lag_distance=u['final_centroid']-t['final_centroid'],centroid_equivalent_delay=(u['final_centroid']-t['final_centroid'])/u['centroid_fit_speed'],geometric_optics_delay_prediction=t['geometric_optics_delay_prediction'],half_input_delay_over_prediction=delay/t['geometric_optics_delay_prediction'] if delay is not None else None,scope='different distortions/reflections and an unfinished arrival invalidate a single pure delay interpretation')
 # Independent sparse-kernel nullspace forcing theorem, no target assertion.
 emit(test='null_forcing_identity',identity='z^T S^T offset=(S z)^T offset=0 for every z in ker S; symmetric sharing is unnecessary for an additive rest-angle offset',distinction='time-dependent rank-one attachment changes stiffness/nullspace; this calculation changes spring rest offsets at fixed S')
 save()
 # Numerical data guards only, after raw emission; no equality to physics targets.
 for name,d in loaded.items():
  if any(r.get('test')=='stop' for r in d['rows']):raise RuntimeError('Saved numerical stop in '+name)
  if name.startswith(('em_','guided_')) and d['rows'][-1]['test']!='completed':raise RuntimeError('Incomplete trajectory '+name)
 figures=Path(cfg['figure_directory']);figures.mkdir(parents=True,exist_ok=True)
 fig,ax=plt.subplots(2,2,figsize=(11,7));s0=[r for r in loaded['em_e1']['rows'] if r['test']=='sample'];tt=[r['t'] for r in s0]
 for i in range(2):ax[0,0].plot(tt,[r['radial_over_frozen'][i] for r in s0],label=f'body {i+1}: frozen/open mass')
 ax[0,0].axvline(20,color='k',ls=':');ax[0,0].axhline(1,color='grey',ls='--');ax[0,0].set(ylabel='acceleration / diagnostic',xlabel='substrate t',title='Self-dressing: comparator is approximate');ax[0,0].legend(fontsize=7)
 for n in ['em_e3_parallel','em_e3_antiparallel','em_e3_turnon']:
  ss=[r for r in loaded[n]['rows'] if r['test']=='sample'];ax[0,1].plot([r['t'] for r in ss],[r['magnetic_force_by_source'][0][1][0] for r in ss],label=n.replace('em_e3_',''))
 ax[0,1].axvline(20,color='k',ls=':');ax[0,1].set(xlabel='substrate t',ylabel='partner magnetic force x',title='Live causal magnetic force');ax[0,1].legend(fontsize=8)
 for n in ['em_e1','em_e4_grid','em_e4_dt']:
  ss=[r for r in loaded[n]['rows'] if r['test']=='sample'];t=[r['t'] for r in ss];ax[1,0].semilogy(t,[max(abs(r['energy_error']/ss[0]['total_energy']),1e-19) for r in ss],label=n);ax[1,1].semilogy(t,[max(np.linalg.norm(r['momentum_error']),1e-21) for r in ss],label=n)
 ax[1,0].set(xlabel='substrate t',ylabel='relative energy error');ax[1,1].set(xlabel='substrate t',ylabel='total momentum error norm');ax[1,0].legend(fontsize=8);ax[1,1].legend(fontsize=8);fig.tight_layout();fig.savefig(figures/'charge_light_stage2_em.png',dpi=160);plt.close(fig)
 fig,ax=plt.subplots(2,2,figsize=(11,7))
 for n in summaries:
  ss=[r for r in loaded[n]['rows'] if r['test']=='sample'];t=np.array([r['t'] for r in ss]);E0=ss[0]['total_energy'];lab=n.replace('guided_','');ax[0,0].plot(t/1e5,[r['centroid']/1e4 for r in ss],label=lab);ax[0,1].plot(t/1e5,[r['integrated_flux'][0]/E0 for r in ss],label=lab);ax[1,0].plot(t/1e5,[r['bulk_energy_fraction'] for r in ss],label=lab);ax[1,1].semilogy(t/1e5,[max(abs(r['relative_energy_error']),1e-16) for r in ss],label=lab)
 ax[0,0].set(xlabel='substrate t / 1e5',ylabel='energy centroid / 1e4');ax[0,1].set(xlabel='substrate t / 1e5',ylabel='cumulative detector flux / initial energy');ax[1,0].set(xlabel='substrate t / 1e5',ylabel='bulk energy fraction');ax[1,1].set(xlabel='substrate t / 1e5',ylabel='relative energy error');ax[0,0].legend(fontsize=7);fig.suptitle('Guided packets: energy conservation does not establish convergence');fig.tight_layout();fig.savefig(figures/'charge_light_stage2_guided.png',dpi=160);plt.close(fig)
 emit(test='completed',figures=[str(figures/'charge_light_stage2_em.png'),str(figures/'charge_light_stage2_guided.png')]);save()
if __name__=='__main__':main()
