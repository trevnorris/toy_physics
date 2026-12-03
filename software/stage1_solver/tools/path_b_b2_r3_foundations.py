#!/usr/bin/env python3
"""Third-order series bookkeeping for the supplied exterior Green function.

No fitted acceleration enters the analytic prediction.
"""
import argparse,json
from pathlib import Path
import sympy as s
from path_b_b2_common import BASE,emit,state
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args();cfg=json.loads(Path(args.input).read_text())
 rho=s.symbols('rho',positive=True);z,g,k,C=s.symbols('z g k C',real=True);r=s.sqrt(rho*rho+z*z)
 phi=C/r*s.exp(k*g*(z-r)/2);series=s.series(phi,g,0,3).removeO().expand();second=s.expand(series).coeff(g,2)*g*g
 uniform=-k*k*g*g*C*z/4;Ez=-s.diff(uniform,z)
 alpha,Q,E=s.symbols('alpha Q_net E_rest',real=True);force=Q*Ez.subs(C,alpha*Q/(4*s.pi));relative=s.simplify(force/(-g*E));slope=s.simplify(relative/g)
 R=s.symbols('R',positive=True);b=s.symbols('b',real=True)
 # Independent spherical interior polynomial for the curved-minus-flat BC error.
 d1=C*b*(z/R-1)/2;d2=C*b*b*((rho*rho+4*z*z)/(24*R)+R/12-z/4)
 lap=lambda p:s.diff(p,rho,2)+s.diff(p,rho)/rho+s.diff(p,z,2)
 interior_residual=s.expand(lap(d1+d2)-b*s.diff(d1+d2,z))
 mu=s.symbols('mu',real=True);bound=(d1+d2).subs({rho:s.sqrt(R*R-z*z)}).subs(z,R*mu)
 expected=C*b*(mu-1)/2+C*b*b*R*(mu-1)**2/8
 out={'base_commit':BASE,'physics_target_assertions':0,'symbolic':{
  'potential':str(phi),'series_through_g2':str(series),'second_order_term':str(s.factor(second)),
  'linear_z_piece':str(uniform),'remaining_second_order_even_in_z':str(s.simplify(second-uniform)),
  'uniform_electric_field':str(Ez),'force_on_net_charge':str(force),
  'relative_acceleration_shift':str(relative),'relative_acceleration_g_slope':str(slope),
  'linear_piece_weighted_operator_starts_at_g3':str(s.expand(lap(uniform)-k*g*s.diff(uniform,z))),
  'spherical_boundary_error_through_g2':str(d1+d2),'spherical_boundary_match_residual':str(s.simplify(bound-expected)),
  'spherical_interior_equation_residual':str(interior_residual),
  'spherical_interior_residual_through_b2':str(s.series(interior_residual,b,0,3).removeO()),
  'interpretation':'curved_exact removes the leading O(g C/R) flat-boundary dipole mismatch but contains an R-independent O(g^2 C) uniform field. This is an analytic boundary-preparation term, not an imposed acceleration target.'},'predictions':[]}
 emit(args.output,out);print(json.dumps(out['symbolic']),flush=True)
 for name in cfg['states']:
  row=state(name);Qnet=row['Qp_hat']-row['Qm_hat'];energy=row['E_hat'];a=row['alpha']
  for metric,kk in [('gr',2),('lapse',1)]:
   val=float(slope.subs({k:kk,alpha:a,Q:Qnet,E:energy}))
   record={'state':name,'metric':metric,'k':kk,'alpha':a,'Q_net':Qnet,'E_rest':energy,'C_B1':a*Qnet/(4*float(s.pi)),
    'predicted_curved_relative_g_slope':val,'predicted_flat_boundary_uniform_g_slope':0.,
    'shifts':[{'g':gg,'predicted_curved_relative_shift':val*gg} for gg in cfg['gradients']],
    'source':row['source'],'scope':'Coefficient of the identified uniform boundary field only; other finite-domain, nonlinear-gradient and discretization terms remain measured.'}
   out['predictions'].append(record);emit(args.output,out);print(json.dumps(record),flush=True)
if __name__=='__main__':main()
