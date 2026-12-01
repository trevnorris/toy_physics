"""Separate observational/template contours, with no combined likelihood or target guards."""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

def transfer(r,R,ell):
 x=R/ell;y=r/ell
 if x<1e-3:form=1+x*x/10+x**4/280;return form*(1+y)*np.exp(-y)
 return 3*((x-1)*np.exp(x-y)+(x+1)*np.exp(-x-y))/(2*x**3)*(1+y)

def bound_from_fraction(limit,A):
 # f A/(1-f+f A) <= limit; f is unscreened coupling fraction.
 return limit/(A*(1-limit)+limit)

def main():
 p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();c=json.loads(a.input.read_text());rows=[]
 def emit(test,**kw):
  r={'test':test,**kw};rows.append(r);print(json.dumps(r),flush=True)
 sigma=np.hypot(*c['MICROSCOPE_sigma']);eta_limit=abs(c['MICROSCOPE_mean'])+c['z_confidence']*sigma;cass=abs(c['Cassini_mean'])+c['z_confidence']*c['Cassini_sigma'];ell=np.logspace(-6,18,241)
 Acal=np.array([transfer(c['r_cal_m'],c['R_sun_m'],ll) for ll in ell]);Ae=np.array([transfer(c['R_earth_m']+c['altitude_m'],c['R_earth_m'],ll) for ll in ell]);Ap=np.array([transfer(c['R_earth_m']+c['altitude_m'],0,ll) for ll in ell])
 emit('observational_inputs',MICROSCOPE_eta_abs_budget=eta_limit,quadrature_sigma=sigma,Cassini_gamma_abs_budget=cass,confidence_rule='abs(mean)+1.96*quadrature_sigma illustrative conservative two-sided envelope; no refit/systematic likelihood',EM_composition_difference=c['Delta_e_EM'],scope='Pt/Ti EM mass-fraction difference is an inherited approximate composition model, not a measured MICROSCOPE charge. T3b closed stationary supports give zero EM-binding contrast.')
 emit('calibration',G_N='G_star*[1-f_sc+f_sc*A_sun(r_cal,ell)]',r_cal_m=c['r_cal_m'],f_definition='unscreened scalar fraction G_sc/(G_sc+G_tensor)',point_force='A=(1+r/ell)*exp(-r/ell)',uniform_sphere='A=3*(x*cosh(x)-sinh(x))/x^3 * (1+y)*exp(-y), x=R/ell,y=r/ell',Cassini_template='gamma_apparent-1=-2*f_sc*A_cal/(1-f_sc+f_sc*A_cal)',scope='Conformal scalar contributes no photon deflection. G_N is calibrated by the declared single solar force measurement, not refitted planetary ephemerides. Thus the Cassini template uses this calibration scale; an actual finite-range exclusion requires the real ephemeris/radio-link fit.')
 emit('single_observable_curves',ell_m=ell.tolist(),solar_force_transfer=Acal.tolist(),earth_uniform_sphere_transfer=Ae.tolist(),earth_point_transfer=Ap.tolist(),T3a_MICROSCOPE_f_upper=bound_from_fraction(eta_limit/c['Delta_e_EM'],Ae).tolist(),T3a_MICROSCOPE_point_f_upper=bound_from_fraction(eta_limit/c['Delta_e_EM'],Ap).tolist(),T3b_MICROSCOPE_f_upper=None,T3a_T3b_Cassini_template_f_upper=bound_from_fraction(cass/2,Acal).tolist(),scope='Each curve stands alone. No multiplication of heterogeneous likelihoods. Values approaching f=1 mean loss of sensitivity, not a positive discovery.')
 curve=json.loads(Path(c['yukawa_input']).read_text())['curves'][0];alpha=np.array(curve['alpha_abs_95_plot'])
 emit('EotWash_curve',ell_m=curve['lambda_m'],alpha_95_plot=alpha.tolist(),f_upper=(alpha/(1+alpha)).tolist(),published_alpha1_lambda_m=38.6e-6,vector_plot_alpha1_lambda_m=float(10**np.interp(0,np.log10(alpha[::-1]),np.log10(np.array(curve['lambda_m'])[::-1]))),scope='Lee et al. 2020 Fig.5 green boundary digitization; long-distance G_tensor calibration, alpha_Y=f/(1-f). Published finite apparatus geometry already included. Plot precision, not original likelihood; T3a composition factors omitted at leading order. Do not extend this curve outside its plotted domain.')
 excess=c['binary_ratio']-1+c['z_confidence']*c['binary_sigma'];omega=2*np.pi/c['binary_period_s'];rad=np.sqrt(np.maximum(0,1-(c['c_m_s']/(omega*ell))**2))
 for ampl in c['binary_response_coefficients']:
  ub=np.divide(excess,ampl*rad,out=np.full_like(rad,np.inf),where=rad>0)
  emit('binary_sensitivity_template',response_coefficient=ampl,excess_budget=excess,ell_m=ell.tolist(),f_upper=[None if not np.isfinite(x) else min(1.,float(x)) for x in ub],scope='Single-frequency weak-coupling template P_extra/P_GR=f*A_binary*sqrt(1-c^2/(omega*ell)^2). A=0.0147 is inherited fixed-drop unscreened B1913 benchmark, NOT a prediction for universal-trace T3b or neutron-star scalar charges. Eccentric harmonics, scalarization, sensitivities and mass refitting prevent a model-independent pulsar exclusion curve.')
 for budget in c['perihelion_budgets']:
  root=brentq(lambda f:4*f/3-f*f/6-budget,0,1)
  emit('T3b_perihelion_template',fractional_precision_budget=budget,f_upper_unscreened=root,scope='Declared A(varphi)=1+alpha0*varphi completion, beta=1-f^2/2. Supplied precision contour, not an independently published exclusion or a finite-range orbital fit.')
 emit('preferred_frame_reference',alpha1_weak_reference=1e-4,alpha1_pulsar_interval_95=[-3.5e-5,3.3e-5],alpha2_pulsar_abs_95=1.6e-9,w_over_c=c['w_over_c'],alpha1_w2_template=1e-4*c['w_over_c']**2,alpha2_w2_template=1.6e-9*c['w_over_c']**2,scope='Shao/Wex strong-field hatted parameters; raw S2 coordinate acceleration coefficients are not these fitted metric PPN parameters. Only scale comparison until full non-metric timing/ephemeris response is supplied.')
 out={'base_commit':c['base_commit'],'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'input_sha256':hashlib.sha256(a.input.read_bytes()).hexdigest(),'dependency_sha256':{c['yukawa_input']:hashlib.sha256(Path(c['yukawa_input']).read_bytes()).hexdigest()},'config':c,'rows':rows};a.output.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
