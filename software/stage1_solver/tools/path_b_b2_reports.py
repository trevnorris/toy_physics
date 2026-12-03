#!/usr/bin/env python3
"""Render B2 reports from the measured raw results, retaining qualifications."""
import argparse,json
from pathlib import Path
from path_b_b2_common import BASE,emit
def fmt(v):
 if v is None:return '—'
 if isinstance(v,bool):return str(v)
 if isinstance(v,float):return format(v,'.12g')
 return str(v)
def table(headers,rows):
 return '\n'.join(['| '+' | '.join(headers)+' |','| '+' | '.join(['---']*len(headers))+' |']+['| '+' | '.join(fmt(v) for v in row)+' |' for row in rows])+'\n'
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args();cfg=json.loads(Path(args.input).read_text())
 root=Path(cfg['root']);load=lambda n:json.loads((root/(n+'.json')).read_text())
 d=load('analysis');diag=load('diagnostics');bound=diag['global_bounds'];sections={}
 sections['SELECTION']='Tables display 12 significant digits; complete binary64/raw symbolic precision is retained in the data archives. Neutral EM fractions are analytically zero; the tiny raw roundoff values are not overwritten.\n\n'
 sections['SELECTION']+=table(['state','eta','w+','w−','Q+','Q−','E/Q','Rrms','Rwall','fEM'],[[x[k] for k in ['state_id','eta','wp','wm','Qp_hat','Qm_hat','E_over_Q_hat','R_rms','R_wall','f_EM']] for x in d['selection']])
 sections['SELECTION']+='\nConstant-metric fixed-composition variations mapped back to flat coordinates:\n\n'+table(['state','d²Eflat/dQtotal²','dQtotal/dweighted wflat'],[[x[k] for k in ['state','d2Eflat_dQtotal2','dQtotal_dweighted_flat_frequency']] for x in diag['flat_covariant_ray_curvatures']])
 br=load('boost')['rows'];rows=[];tails=[]
 for b in br:
  for rat in b['main']['ratios']:
   ss=[x for x in b['main']['boosted_sectors'] if x['v']==rat['v']];em=next(x for x in ss if x['sector']=='EM')
   rows.append([b['state']['state_id'],rat['v']]+[x['E'] for x in ss]+[x['P'] for x in ss]+[rat['E_over_gamma_Erest'],rat['P_over_gamma_v_Erest']])
   tails.append([b['state']['state_id'],rat['v'],em['E_box'],em['E_tail'],em['P_box'],em['P_tail'],rat['P_EM_over_gamma_v'],rat['P_matter_over_gamma_v']])
 sections['BOOST']=table(['state','v','Echi','EPhi','EEM','Pchi','PPhi','PEM','E/(γE0)','P/(γvE0)'],rows)
 sections['BOOST']+='\nElectromagnetic box/tail accounting and inertial sector weights:\n\n'+table(['state','v','EEM box','EEM tail','PEM box','PEM tail','PEM/(γv)','Pmatter/(γv)'],tails)
 sections['BOOST']+='\nQuadrature refinement (sector discrepancies divided by total rest energy):\n\n'+table(['state','max ΔE/E0','max Δinertia/E0','max E ratio error','max P ratio error'],[[x[k] for k in ['state','max_energy_refinement_relative','max_inertia_refinement_relative','max_E_Lorentz_relative','max_P_Lorentz_relative']] for x in d['boost']])
 ur=load('uniform')['rows'];sections['UNIFORM']=table(['state','path','U','E/(AEflat)','R/(Rflat/B)','w+/(Aw+flat)','fEM−fEMflat'],[[x[k] for k in ['state_id','path','U','E_over_A_Eflat','R_over_Rflat_div_B','wp_over_A_wpflat','f_EM_minus_flat']] for x in ur if not x['fixed_frequency_ablation']])
 sections['UNIFORM']+='\nRaw coordinate energy sectors at the largest GR-like probe (`U=0.01`):\n\n'+table(['state','Igrad','Ipot','Ikin','IE box','IE tail','Q+','Q−'],[[x[k] for k in ['state_id','I_grad','I_pot','I_kin','I_E_box','coordinate_EM_tail','Qp_hat','Qm_hat']] for x in ur if x['path']=='GR_like' and x['U']==.01])
 sections['UNIFORM']+='\nFixed-coordinate-frequency ablation (relative changes, not percentages):\n\n'+table(['state','ΔQ+/Q+','ΔQ−/Q−','E scaling residual','R scaling residual'],[[x[k] for k in ['state','ablation_Qp_relative_change','ablation_Qm_relative_change','ablation_E_scale_residual','ablation_radius_scale_residual']] for x in d['uniform']])
 sections['GRAVITY']=table(['state','kappa','m(R)','Kvol(R)','Ksurface(R)','ADM tail','Komar tail','MADM','MKomar/MADM','MADM/Eflat'],[[x[k] for k in ['state_id','kappa','m_R','Komar_R_volume','Komar_R_surface','ADM_tail','Komar_tail','M_ADM','Komar_over_ADM','ADM_over_Eflat']] for x in d['gravity']])
 sections['GRAVITY']+='\nWeak-limit fit and exterior checks:\n\n'+table(['state','M/E intercept','linear binding slope','min F','min N(0)','max Komar ratio residual','max RN M fit residual'],[[x[k] for k in ['state','M_over_Eflat_kappa_zero_fit','linear_binding_slope','minimum_F','minimum_center_lapse','max_Komar_ratio_error','max_RN_fit_M_relative']] for x in d['gravity_limits']])
 sections['GRAVITY_CHECKS']='Successful box comparisons:\n\n'+table(['state','kappa','R','MADM','MKomar','ΔMADM/M at R50'],[[x[k] for k in ['state','kappa','R','M_ADM','M_Komar','ADM_relative_to_R50']] for x in d['gravity_checks']])
 fd=[]
 for x in d['gravity_checks']:
  for y in x['independent']:fd.append([x['state'],x['kappa'],y['N'],y['newton_residual'],y['max_field_discrepancy'],y['ADM_relative_error'],y['Komar_relative_error']])
 sections['GRAVITY_CHECKS']+='\nIndependent finite-difference Newton comparisons:\n\n'+table(['state','kappa','N','Newton residual','max profile difference','ΔMADM/M','ΔMKomar/M'],fd)
 sections['GRAVITY_CHECKS']+='\nExcluded cold-start trial (not a physical nonexistence result):\n\n'+table(['state','kappa','R','status','nodes','max collocation residual'],[[x[k] for k in ['state','kappa','R','status','nodes','max_collocation_residual']] for x in d['excluded_numerical_trials']])
 sections['FIRST_LAW']='Numerical first law from symmetric charge-factor steps `1±0.001`, including exterior-tail variations:\n\n'+table(['state','kappa / uniform','dM/(Σw dQ)','Δenergy','ΔQ+','ΔQ−','ray curvature'],[[x[k] for k in ['state','kappa','ratio','delta_E','delta_Qp','delta_Qm','ray_E_Q_curvature']] for x in d['first_law']])
 pde=d['PDE'];sections['PDE']='All live trajectory preparations and raw fitted measurements:\n\n'+table(['job','h','Rrho','g','spatial gradient','initial v','mean vCoE','raw a','raw a/(−g)'],[[x[k] for k in ['job','h','R','g','spatial_gradient','boost','fitted_velocity','fitted_acceleration']]+[x.get('a_over_minus_g')] for x in pde])
 sections['PDE']+='\nRaw conservation maxima over the full trajectory (unoccupied Q− has no relative drift; its absolute drift is zero):\n\n'+table(['job','max |ΔH|/H','max |ΔQ+|/Q+','max |ΔQ−|/Q−','max Gauss density','max |ΔPimp|'],[[x[k] for k in ['job','max_H_relative_drift','max_Qp_relative_drift','max_Qm_relative_drift','max_Gauss_density','maximum_P_change']] for x in pde])
 sections['PDE']+='\nFlat moving-inertia measurements. The listed tail-completed ratio uses the **initial** exact-boost tail estimate; the main live ratio is the **time-mean finite-box momentum** divided by measured mean CoE velocity. They are different observables.\n\n'+table(['job','vCoE','charge-center endpoint velocity','Pimp/(γvCoE Erest)','Pcan/(γvCoE Erest)','initial tail-completed P/(γvinit Erest)'],[[x['job'],x['fitted_velocity'],x['species_charge_center_velocities'][0],x['P_over_gamma_vCoE_Erest'],x['Praw_over_gamma_vCoE_Erest'],x['initial_P_tail_completed_over_gamma_v_Erest']] for x in pde if x['boost'] and not x['g']])
 sections['PDE']+='\nMatched neutral/charged acceleration comparisons (raw fits):\n\n'+table(['h','Rrho','g','spatial gradient','initial v','neutral a/(−g)','charged a/(−g)','(ach−aneu)/(−g)'],[[x[k] for k in ['h','R','g','spatial_gradient','boost','neutral_a_over_minus_g','charged_a_over_minus_g','charged_minus_neutral_over_minus_g']] for x in d['fall_comparisons']])
 sections['PDE']+='\nSecond-order joint grid/time-step extrapolations at fixed finite box:\n\n'+table(['state','Rrho','a/(−g), h→0 estimate','fine−coarse'],[[x[k] for k in ['state','R','second_order_extrapolated_a_over_minus_g','fine_minus_coarse']] for x in d['PDE_Richardson']])
 sections['PDE']+='\nNo second grid exists for the larger-box higher-EM state, so it has no Richardson extrapolation. Full saved arrays and per-step histories accompany every preparation.\n'
 sections['PAIRED']='Explicit moving-metric paired controls at `vinit=0.10`, `h=0.15`, `Rrho=24`:\n\n'+table(['state','spatial gradient','raw curved a','raw flat a','raw curved a/(−g)','(acurved−aflat)/(−g)'],[[x[k] for k in ['state','spatial_gradient','raw_curved_acceleration','raw_flat_acceleration','raw_curved_a_over_minus_g','explicit_difference_over_minus_g']] for x in diag['paired_moving_controls']])
 sections['PAIRED']+='\nThe subtraction is shown explicitly. The flat charged CoE acceleration is a substantial finite-domain diagnostic; paired differences cannot by themselves establish an infinite-domain bound. The charged core charge-center translation is much less box dependent than the global EM-inclusive centroid.\n\n![Visually inspected B2 summary](figures/path_b_stage2_b2.png)\n'
 template=Path(cfg['template']).read_text()
 for k,v in sections.items():template=template.replace('{{'+k+'}}',v)
 Path(cfg['methods']).write_text(template)
 findings=f'''# Path B Stage B2 — findings and audit handoff

**Uncommitted author package; B2 review pending.** Base commit `{BASE}`. B1 was checkpointed locally and unsigned with literal review verdict **`SCOPED CLEAR`**. All 880 B1 artifact hashes matched before that commit; packaging preservation checks are recorded in the B2 manifest. The preregistration contents were not read.

Six bound B1 states were used without material retuning: primary neutral, charged, higher-EM (`w+=0.6691073772199654`, `f_EM=0.06349883916331052`), partial, and secondary neutral/charged. Constant-metric charge variations confirm negative local curvature along each fixed-composition ray. This does not claim every possible two-charge fission channel was surveyed.

* **Boosts:** direct 3D sector quadrature, with exact exterior electric/magnetic tails, gives maximum total energy-ratio residual `{bound['boost_max_abs_E_ratio_minus_one']}` and momentum-ratio residual `{bound['boost_max_abs_P_ratio_minus_one']}`. EM contributes `4 E_EM/3` to inertial weight; matter stress supplies the compensation. The transformed magnetic-field identity checks exactly.
* **Uniform metric:** fixed charges give `E_coord=A E_flat`, `omega=A omega_flat`, `R_coord=R_flat/B`, unchanged `f_EM`, and coordinate tension proportional to `A B²`. For the GR-like path, `(a_E,p,s_cov)=(1/2,1/2,−1/2)`. Maximum energy-scaling residual is `{bound['uniform_max_abs_E_scale_residual']}`. Holding coordinate frequency fixed changes charge and is not the same preparation.
* **Self-gravity:** the locked EH sign and RN exterior check exactly. Six couplings through `kappa=0.03` show negative self-binding and the flat-energy limit. Tail-completed Komar/ADM ratios agree internally within `{bound['max_Komar_ratio_residual_collocation']}`; the independent `N=1200` mass discrepancy is `{bound['max_independent_N1200_ADM_relative_discrepancy']}`, decreasing approximately fourfold on doubling N. First-law ratio errors are at most `{bound['max_first_law_ratio_residual_at_charge_step_0p001']}` at the stated charge step. An optional secondary-neutral `kappa=0.03,R=70` cold start failed; its raw result is excluded, not interpreted as nonexistence.
* **Live dynamics:** 29 nonlinear axisymmetric runs include flat rest/boost, two gradients, spatial-metric ablation, grid and box changes, and the higher-EM state. Fine-grid maximum energy drift is `{bound['max_PDE_H_relative_drift_fine']}`; charge drift is at most `{max(bound['max_PDE_Qp_relative_drift'],bound['max_PDE_Qm_relative_drift_occupied'])}`. Gauss is solved once initially and then monitored during full dynamical EM evolution. At `g=0.0002,h=0.15,Rrho=48`, raw `a/(−g)` is `0.9994085009077203` neutral and `0.9979724117049644` charged. The raw difference is `−0.0014360892027558414`; its magnitude falls with box size. Flat charged boosts expose a global CoE boundary bias. Raw canonical/improved momenta, tail estimates and explicit paired-control differences are all retained. **An infinite-domain charged PDE equivalence precision is unresolved.**

Read [methods and all comparison tables](path_b_stage2_b2_methods.md), [figure](figures/path_b_stage2_b2.png), and the complete manifest `research/pde_ledger_v3/_measurements/path_b_stage2_b2.json` with its data directory. The figure was visually inspected.

This supplies a stress-consistent inertia and gravity-response test for the assumed covariant parent. It does not derive `G_ind` or the Newtonian force of two draining mouths. Locked papers, Stages 1A–1E, B1, paused R4 step 10, held-out 2PN and blind R3 remain untouched. **STOP for orchestrator audit and fresh independent Claude Opus review; no push or B2 commit.**
'''
 Path(cfg['findings']).write_text(findings)
 emit(args.output,{'base_commit':BASE,'methods':cfg['methods'],'findings':cfg['findings'],'figure':cfg['figure'],
  'tables_display_significant_digits':12,'physics_target_assertions':0,'review_status':'pending orchestrator audit and fresh independent Claude Opus'})
if __name__=='__main__':main()
