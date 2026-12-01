"""Read completed runs once, emit compact measurements and reproducible figures."""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def main():
 p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();c=json.loads(a.input.read_text());data={k:json.loads(Path(v).read_text()) for k,v in c['measurements'].items()};rows=[]
 def emit(test,**kw):
  z={'test':test,**kw};rows.append(z);print(json.dumps(z),flush=True)
 orbs=[r for r in data['orbits']['rows'] if r['test']=='orbit'];rays=[r for r in data['rays']['rows'] if r['test']=='ray'];fine={r['name']:r for r in orbs if r['refinement']==2}
 for name,r in fine.items():
  coarse=next(x for x in orbs if x['name']==name and x['refinement']==1)
  emit('orbit_summary',name=name,ratio=r['ratio'],ratio_dt_difference=r['ratio']-coarse['ratio'],energy_error=r['energy_relative_error'],angular_error=r['angular_relative_error'],eccentricity_change=r['eccentricity_pericenter'][-1]-r['eccentricity_pericenter'][0],e_vector_drift=r['eccentricity_vector_drift_per_time'])
 for kap in [-1,0,1,2]:
  r=fine[f'S2_k{kap}_rest'];b=fine[f'S2_k{kap}_boost'];srest=fine['S1_rest'];sboost=fine['S1_boost']
  emit('boosted_orbit_difference',kappa=kap,delta_ratio=b['ratio']-r['ratio'],S1_subtracted_delta_ratio=(b['ratio']-r['ratio'])-(sboost['ratio']-srest['ratio']),delta_e_vector_drift=(np.array(b['eccentricity_vector_drift_per_time'])-r['eccentricity_vector_drift_per_time']).tolist(),scope='Same-coordinate initial-data subtraction. Not an observer-frame Lorentz transform or a fitted alpha1/alpha2.')
 probes=[r for r in data['orbits']['rows'] if r['test']=='boost_force_probe']
 for r in probes:
  baseline=next(x for x in probes if x['kappa']==-1 and x['cs_over_c']==1 and x['orientation']==r['orientation'])
  emit('boost_force_summary',kappa=r['kappa'],cs_over_c=r['cs_over_c'],orientation=r['orientation'],delta_G_over_G_coordinate=r['delta_G_over_G_coordinate'],S1_subtracted_delta_G=r['delta_G_over_G_coordinate']-baseline['delta_G_over_G_coordinate'],coefficient_over_w2=r['delta_div_w2'])
 for r in rays:
  if r['refinement']!=2:continue
  coarse=next(x for x in rays if x['model']==r['model'] and x['b_over_rs']==r['b_over_rs'] and x['refinement']==1)
  emit('ray_summary',model=r['model'],b_over_rs=r['b_over_rs'],bend_ratio=r['deflection']/r['first_order_finite_endpoint_deflection'],straight_Shapiro_ratio=r['straight_index_delay']/r['first_order_Shapiro'],full_path_delay=r['delay'],bend_dt_difference=r['deflection']-coarse['deflection'],delay_dt_difference=r['delay']-coarse['delay'],hamiltonian_error=r['hamiltonian_relative_error'],clock_slopes=r['clock_slope_per_Phi_over_c2'])
 wr=data['waves']['rows'];en=[r for r in wr if r['test']=='wave_energy'];fits=data['waves']['fits'];radii=data['waves']['config']['radii'];om=data['waves']['config']['omega'];G=data['waves']['config']['G'];rr=data['waves']['config']['angular_radius'];far=fits[:len(radii)]
 exponent=float(np.polyfit(np.log(radii),np.log([r['plus_amplitude'] for r in far]),1)[0]);scalar_exponent=float(np.polyfit(np.log(radii),np.log([r['scalar_amplitude'] for r in far]),1)[0]);last=en[-1]
 tt=np.array([r['t'] for r in en]);ew=np.array([r['T2_TT_work'] for r in en]);mask=tt>tt[-1]-2*np.pi/om*2
 design=np.array([tt[mask],np.ones(np.sum(mask)),np.cos(2*om*tt[mask]),np.sin(2*om*tt[mask])]).T;power_work=np.linalg.lstsq(design,ew[mask],rcond=None)[0][0]
 ang=fits[len(radii):];mu=np.cos([x['theta'] for x in ang]);intens=np.array([x['plus_amplitude']**2+x['cross_amplitude']**2 for x in ang]);poly=np.polynomial.polynomial.polyfit(mu*mu,intens,2);integ=4*np.pi*sum(poly[j]/(2*j+1) for j in range(3));power_det=rr*rr*om*om*integ/(32*np.pi*G)
 analytic=next(r for r in wr if r['test']=='source_specific_radiation')['stress_far_zone_power']
 emit('wave_summary',TT_amplitude_radius_exponent=exponent,scalar_amplitude_radius_exponent=scalar_exponent,T1_energy_helicity=last['T1_energy_helicity'],T1_extra_scalar_over_TT=last['T1_energy_helicity'][2]/last['T1_energy_helicity'][0],T1_vector_over_TT=last['T1_energy_helicity'][1]/last['T1_energy_helicity'][0],max_energy_work_error=max(r['energy_work_relative_error'] for r in en),stress_analytic_power=analytic,TT_late_work_slope=float(power_work),TT_detector_power_angular_polynomial_fit=float(power_det),work_power_over_stress_analytic=float(power_work/analytic),detector_power_over_stress_analytic=float(power_det/analytic),scope='Finite-grid stress-source benchmark; angular integral fits an even quartic to eight detector directions. Ordinary mass quadrupole is zero. No ordinary binary power validation; no vector-mode exclusion can be inferred from zero vector forcing.')
 emit('numerical_maxima',orbit_energy=max(r['energy_relative_error'] for r in orbs),orbit_angular=max(r['angular_relative_error'] for r in orbs),ray_H=max(r['hamiltonian_relative_error'] for r in rays),wave_work=max(r['energy_work_relative_error'] for r in en),orbit_runs=len(orbs),ray_runs=len(rays))
 fig,ax=plt.subplots(2,2,figsize=(12,8));names=['S1_rest','S2_k0_rest','S2_k1_rest','S2_k2_rest','EH','linear_beta0','T3b_f0.1','T3b_f1e-05'];labs=['S1','S2 κ=0','S2 κ=1','S2 κ=2','EH','β=0 control','T3b .1','T3b 1e-5'];ax[0,0].bar(range(len(names)),[fine[n]['ratio'] for n in names]);ax[0,0].set_xticks(range(len(names)),labs,rotation=35,ha='right');ax[0,0].set_ylabel('Measured perihelion / GR leading order');ax[0,0].axhline(1,color='k',ls=':',lw=1);ax[0,0].set_title('Live 1PN-truncated Hamiltonian, dt/2')
 for model in ['unmatched','coscaled','T2_lin']:
  rs=[r for r in rows if r['test']=='ray_summary' and r['model']==model];ax[0,1].plot([r['b_over_rs'] for r in rs],[r['bend_ratio'] for r in rs],'o-',label=model)
 ax[0,1].set(xlabel='b / r_s',ylabel='Bending / leading finite-endpoint value');ax[0,1].legend();ax[0,1].set_title('Ray agreement does not fix clocks')
 rrays=[r for r in rows if r['test']=='ray_summary' and r['b_over_rs']==400]
 for i,r in enumerate(rrays):
  vals=list(r['clock_slopes'].values());ax[1,0].bar(np.arange(3)+i*.25,vals[:3],.25,label=r['model'])
 ax[1,0].set_xticks(np.arange(3)+.25,['atomic','cavity','throat']);ax[1,0].set_ylabel('δ ln ω / (Φ/c²), b/r_s=400');ax[1,0].legend()
 for r in data['algebra']['rows']:
  if r['test']=='global_thickness':gg=r
 uu=np.linspace(0,1,500);hh=(1+gg['c1']*uu)**-gg['p'];ax[1,1].plot(uu,hh,label='declared positive completion');ax[1,1].plot(uu,np.maximum(0,1-gg['beta1']*uu),'--',label='linear extrapolation');ax[1,1].set(xlabel='u = |Φ|/c²',ylabel='H/H₀',title='Global completion is an added law');ax[1,1].legend();fig.tight_layout();fig.savefig(c['figure_comparison'],dpi=160);plt.close(fig)
 bound=next(r for r in data['bounds']['rows'] if r['test']=='single_observable_curves');yuk=next(r for r in data['bounds']['rows'] if r['test']=='EotWash_curve');fig,ax=plt.subplots(figsize=(9,5));ax.loglog(bound['ell_m'],bound['T3a_MICROSCOPE_f_upper'],label='T3a MICROSCOPE; uniform Earth');ax.loglog(bound['ell_m'],bound['T3a_T3b_Cassini_template_f_upper'],label='T3a/b Cassini template; G at 1 AU');ax.loglog(yuk['ell_m'],yuk['f_upper'],label='Eöt-Wash 2020 digitized boundary');ax.set(xlabel='Scalar range ℓ [m]',ylabel='Unscreened fraction f upper contour',ylim=(1e-13,1.2),title='Separate observables; no combined likelihood');ax.legend();ax.grid(alpha=.2);fig.tight_layout();fig.savefig(c['figure_bounds'],dpi=160);plt.close(fig)
 fig,ax=plt.subplots(2,2,figsize=(11,8));ax[0,0].loglog(radii,[x['plus_amplitude'] for x in far],'o-',label=f'TT slope {exponent:.4f}');ax[0,0].loglog(radii,[x['plus_amplitude']*radii[i]/radii[i] for i,x in enumerate(far)],alpha=0);ax[0,0].set(xlabel='Radius',ylabel='Plus amplitude',title='Literal divergence-free stress source');ax[0,0].legend()
 for j,l in enumerate(['|helicity| 2','|helicity| 1','helicity 0']):ax[0,1].semilogy(tt,[max(x['T1_energy_helicity'][j],1e-55) for x in en],label=l)
 ax[0,1].set(xlabel='Substrate t',ylabel='T1 field energy',title='Vector source overlap vanishes');ax[0,1].legend()
 for name,key in [('plus','plus_amplitude'),('cross','cross_amplitude')]:
  aa=[x for x in ang if x['phi']==0];ax[1,0].plot([x['theta'] for x in aa],[x[key] for x in aa],'o-',label=name)
 ax[1,0].set(xlabel='Polar angle',ylabel='Harmonic amplitude at r=96');ax[1,0].legend();ax[1,1].semilogy(tt,[max(x['energy_work_relative_error'],1e-18) for x in en]);ax[1,1].set(xlabel='Substrate t',ylabel='|E−W| / |W|',title='Periodic-box driven energy balance');fig.tight_layout();fig.savefig(c['figure_waves'],dpi=160);plt.close(fig)
 out={'base_commit':c['base_commit'],'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'input_sha256':hashlib.sha256(a.input.read_bytes()).hexdigest(),'dependency_sha256':{v:hashlib.sha256(Path(v).read_bytes()).hexdigest() for v in c['measurements'].values()},'config':c,'rows':rows};a.output.write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
