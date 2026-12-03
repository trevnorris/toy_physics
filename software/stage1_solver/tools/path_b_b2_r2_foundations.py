#!/usr/bin/env python3
"""Round-2 boundary Green function and potential-derived Lorentz fields."""
import argparse,json,resource
from pathlib import Path
import sympy as s
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args();cfg=json.loads(Path(args.input).read_text());out={'base_commit':cfg['base_commit'],'physics_target_assertions':0}
 def emit(key,value):
  out[key]=value;out['process_hwm_bytes']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024
  Path(args.output).parent.mkdir(parents=True,exist_ok=True);Path(args.output).write_text(json.dumps(out,default=str,indent=2)+'\n')
  print(json.dumps({key:value},default=str),flush=True)
 rho=s.symbols('rho',positive=True);z,g,k,C=s.symbols('z g k C',real=True);r=s.sqrt(rho*rho+z*z)
 W=s.exp(-k*g*z);phi=C/r*s.exp(k*g*(z-r)/2)
 weighted=s.diff(rho*W*s.diff(phi,rho),rho)/rho+s.diff(W*s.diff(phi,z),z)
 residual=s.simplify(weighted/(W*phi))
 expansion=s.series(phi,g,0,2).removeO().expand();rr,mu=s.symbols('r mu',positive=True);b=s.symbols('b',real=True)
 flux_integrand=C*s.exp(-b*rr*(mu+1)/2)*(-1+b*rr*(mu-1)/2)
 anti=-C*s.exp(-b*rr*(mu+1)/2)*(mu-1)
 flux=2*s.pi*(anti.subs(mu,1)-anti.subs(mu,-1))
 R=s.symbols('R',positive=True);error=-k*g*C*z/(2*R)
 emit('initial_Gauss_exterior',{'operator':'rho^-1 d_rho(rho W d_rho phi)+d_z(W d_z phi)',
  'weight':W,'potential':phi,'operator_divided_by_W_phi':residual,'expansion_through_Og':expansion,
  'dipole_coefficient_of_g':s.diff(phi,g).subs(g,0),'radial_flux_antiderivative_residual':s.simplify(s.diff(anti,mu)-flux_integrand),
  'flux_all_r':flux,'exterior_C':'alpha*(Qhat_plus-Qhat_minus)/(4*pi), fixed from the immutable B1 state',
  'domain':'r>0, real g; the requested decaying branch for the positive gradients used here. Point-source fundamental solution, not an exact finite-source multipole completion.',
  'sphere_Og_flat_boundary_core_error_potential':error,'sphere_Og_extra_core_Ez':-s.diff(error,z),
  'sphere_error_Laplacian':s.diff(error,z,2),
  'mechanism':'At O(g) the omitted dipole produces a homogeneous-core field O(g C/R) during the initial elliptic solve. Its cylinder coefficient is measured, not borrowed from the sphere example.'})
 tau,v=s.symbols('tau v',real=True);gamma=1/s.sqrt(1-v*v);zp=gamma*(z-v*tau);rp=s.sqrt(rho*rho+zp*zp)
 a=s.Function('a');potential=s.Matrix([gamma*a(rp),0,-gamma*v*a(rp)])
 xx=[tau,rho,z];F=s.Matrix(3,3,lambda i,j:s.diff(potential[j],xx[i])-s.diff(potential[i],xx[j]))
 ar=s.Subs(s.Derivative(a(s.Symbol('q')),s.Symbol('q')),s.Symbol('q'),rp)
 # Rest covariant tensor derives from A'_0=a(r'), A'_i=0, not a desired B field.
 Er=-ar*rho/rp;Ez=-ar*zp/rp
 Frest=s.Matrix([[0,Er,Ez],[-Er,0,0],[-Ez,0,0]])
 J=s.Matrix([[gamma,0,-gamma*v],[0,1,0],[-gamma*v,0,gamma]])
 transformed=J.T*Frest*J
 comparison=F-transformed
 comparison=comparison.applyfunc(s.simplify)
 emit('Lorentz_from_covariant_potential',{'coordinates':{'tau_prime':gamma*(tau-v*z),'rho_prime':rho,'z_prime':zp},
  'rest_potential':'(a(r_prime),0,0)','pullback_J':J,'lab_covariant_potential':potential,
  'F_from_differentiating_lab_potential':F.applyfunc(s.simplify),
  'F_from_J_transpose_Frest_J':transformed.applyfunc(s.simplify),'tensor_route_residual':comparison,
  'F_rho_z_minus_v_F_0rho':s.simplify(F[1,2]-v*F[0,1]),
  'F_0z_minus_Eparallel_rest':s.simplify(F[0,2]-Ez),
  'physical_conversion':'B_phi_phys=F_rho_z; E_rho_phys=c*F_0rho; v_phys=c*v, hence B_phys=(v_phys/c^2) cross E_phys',
  'domain':'|v|<1, r_prime>0, differentiable arbitrary rest electrostatic potential',
  'old_boost_numerical_subtraction':'retained solely as historical raw output; superseded as an independent check by this potential-derivative and tensor-pullback calculation'})
if __name__=='__main__':main()
