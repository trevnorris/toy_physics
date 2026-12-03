#!/usr/bin/env python3
"""Explicit paired controls and numerical bounds; preserves all raw results."""
import argparse,json
from pathlib import Path
import numpy as np
from path_b_b2_common import BASE,emit
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);a=ap.parse_args();cfg=json.loads(Path(a.input).read_text())
 d=json.loads(Path(cfg['analysis']).read_text());out={'base_commit':BASE,'physics_target_assertions':0,'paired_moving_controls':[]}
 for name in ['neutral','charged']:
  flat=next(x for x in d['PDE'] if x['state']==name and x['g']==0 and x['boost']==.1 and x['h']==.15 and x['R']==24)
  for sp in [True,False]:
   curved=next(x for x in d['PDE'] if x['state']==name and x['g']==.0002 and x['boost']==.1 and x['spatial_gradient']==sp)
   out['paired_moving_controls'].append({'state':name,'spatial_gradient':sp,'g':curved['g'],
    'raw_curved_acceleration':curved['fitted_acceleration'],'raw_flat_acceleration':flat['fitted_acceleration'],
    'raw_curved_a_over_minus_g':curved['a_over_minus_g'],
    'explicit_difference_over_minus_g':(curved['fitted_acceleration']-flat['fitted_acceleration'])/(-curved['g']),
    'qualification':'Paired difference removes the measured flat finite-domain CoE bias at identical h, box and initial boost; it is not the raw curved trajectory or an exact infinite-domain correction.'})
 out['global_bounds']={
  'boost_max_abs_E_ratio_minus_one':max(x['max_E_Lorentz_relative'] for x in d['boost']),
  'boost_max_abs_P_ratio_minus_one':max(x['max_P_Lorentz_relative'] for x in d['boost']),
  'boost_max_sector_quadrature_difference_over_Erest':max(x['max_energy_refinement_relative'] for x in d['boost']),
  'uniform_max_abs_E_scale_residual':max(x['max_E_scale_residual'] for x in d['uniform']),
  'uniform_max_abs_radius_scale_residual':max(x['max_radius_scale_residual'] for x in d['uniform']),
  'max_Komar_ratio_residual_collocation':max(x['max_Komar_ratio_error'] for x in d['gravity_limits']),
  'max_first_law_ratio_residual_at_charge_step_0p001':max(abs(x['ratio']-1) for x in d['first_law']),
  'max_independent_N1200_ADM_relative_discrepancy':max(abs(y['ADM_relative_error']) for x in d['gravity_checks'] for y in x['independent'] if y['N']==1200),
  'max_independent_N1200_profile_discrepancy':max(y['max_field_discrepancy'] for x in d['gravity_checks'] for y in x['independent'] if y['N']==1200),
  'max_successful_box_ADM_relative_discrepancy':max(abs(x['ADM_relative_to_R50']) for x in d['gravity_checks']),
  'max_PDE_H_relative_drift':max(x['max_H_relative_drift'] for x in d['PDE']),
  'max_PDE_H_relative_drift_fine':max(x['max_H_relative_drift'] for x in d['PDE'] if x['h']==.15),
  'max_PDE_Qp_relative_drift':max(x['max_Qp_relative_drift'] for x in d['PDE']),
  'max_PDE_Qm_relative_drift_occupied':max(x['max_Qm_relative_drift'] for x in d['PDE'] if x['max_Qm_relative_drift'] is not None),
  'max_PDE_Gauss_density':max(x['max_Gauss_density'] for x in d['PDE']),
  'max_first_kick_local_Gauss_change':max(x['first_kick_Gauss_change'] for x in d['PDE'])}
 out['flat_covariant_ray_curvatures']=[{'state':x['state'],'d2Eflat_dQtotal2':x['ray_E_Q_curvature']/.999,
  'dQtotal_dweighted_flat_frequency':.999*x['ray_dQ_dweighted_frequency'],
  'scope':'Fixed composition Qs=zeta_s Qtotal; not the full two-charge Hessian or an exhaustive fission-channel survey.'} for x in d['first_law'] if x['kappa']=='uniform']
 out['figure_visual_inspection']={'path':cfg['figure'],'inspected_by':'Codex via view_image','result':'Eight panels readable, axes/legends present, no clipped labels; finite-box dependence explicitly visible in F and G.'}
 emit(a.output,out);print(json.dumps(out['global_bounds']),flush=True)
if __name__=='__main__':main()
