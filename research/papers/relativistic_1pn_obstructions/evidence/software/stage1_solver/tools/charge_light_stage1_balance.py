"""Two-sided normal momentum and sign/optical symmetry discriminators.
Closed 4D hemispherical-annulus CV, with explicit core and planar tractions.
"""
import argparse,json,hashlib,itertools
from pathlib import Path
import sympy as s
import numpy as np
from scipy.integrate import quad

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);args=ap.parse_args();cfg=json.loads(args.input.read_text());rows=[]
 def emit(test,**kw):
  row=dict(test=test,**kw);rows.append(row);print(json.dumps(row),flush=True)
 rho,Q,L,r0,rr,theta=s.symbols('rho_bulk Q_volume L r0 r theta',positive=True)
 angular=s.integrate(4*s.pi*s.sin(theta)**2*s.cos(theta),(theta,0,s.pi/2));v=Q/(s.pi**2*rr**3)
 adv=s.simplify(rho*v*v*rr**3*angular);press=-adv/2;net=adv+press
 plane=s.integrate(rho*Q**2/(2*s.pi**4*rr**6)*4*s.pi*rr**2,(rr,r0,L));inner=-net.subs(rr,r0);outer=net.subs(rr,L)
 emit('closed_4D_CV',half_solid_angle=str(s.pi**2),velocity=str(v),normal_angular_integral=str(angular),outer_advective=str(adv),outer_Bernoulli=str(press),outer_net=str(net),plane_pressure_momentum_flux=str(plane),inner_core_momentum_flux=str(inner),complete_flux_sum=str(s.simplify(plane+inner+outer)),scope='steady incompressible radial discharge into +w half-space; delta p=-rho v^2/2; ambient pressure subtracted consistently; core injection stress required, not inferred from vanishing far advective flux')
 for radius in cfg['cv_outer_radii']:
  q=cfg['Q_volume'];rb=cfg['rho_bulk'];a=cfg['core_radius']
  ang=quad(lambda th:4*np.pi*np.sin(th)**2*np.cos(th),0,np.pi/2)[0]
  outeradv=rb*(q/(np.pi**2*radius**3))**2*radius**3*ang;outerp=-outeradv/2
  planar=quad(lambda z:rb*q*q/(2*np.pi**4*z**6)*4*np.pi*z*z,a,radius,epsabs=1e-13)[0]
  innerflux=-rb*(q/(np.pi**2*a**3))**2*a**3*ang/2
  for dp in cfg['delta_pressures']:
   pressure_force=dp*4*np.pi*(radius**3-a**3)/3
   emit('normal_budget',L=radius,inner_radius=a,delta_P=dp,outer_advective=outeradv,outer_dynamic_pressure=outerp,plane_dynamic_pressure_flux=planar,inner_core_flux=innerflux,closed_dynamic_sum=outeradv+outerp+planar+innerflux,ambient_jump_force_on_annulus=pressure_force,required_balancing_reservoir_or_tension_force=-pressure_force,scope='F_total=0 only after all core, face, reservoir and tension terms included; ambient jump is separate across the two faces')
 T,B,r=s.symbols('T_z B_z r',positive=True);ell=s.sqrt(B/T);G=(1-s.exp(-r/ell))/(4*s.pi*T*r)
 lap=lambda f:s.simplify(s.diff(r*r*s.diff(f,r),r)/r**2)
 emit('midpoint_green',operator='K_z - T_z laplacian + B_z laplacian^2',K_z=0,tension_bending_point_G=str(G),outside_residual=str(s.simplify(-T*lap(G)+B*lap(lap(G)))),pure_tension='F_w/(4*pi*T_z*r)',pure_bending='-F_w*r/(8*pi*B_z), up to homogeneous pieces',normal_force_condition='F_core+F_face_pressure+F_order_traction+F_reservoir-dP_bulk_w/dt=0; cannot infer F_core from far discharge alone',correction='F_w != 0 does not imply unbounded displacement for a three-dimensional tensionful brane. A 1/r tail is decaying but transmits net force to infinity; finite unsupported total system recoils. Pure bending gives unbounded linear tail.')
 # A compact Gaussian normal load versus compensated two-width load, under tension.
 # z(r)=F erf(r/(sqrt(2)sigma))/(4 pi T r).
 from scipy.special import erf
 for rnum in cfg['dimple_radii']:
  sigma=1.;zmono=erf(rnum/(np.sqrt(2)*sigma))/(4*np.pi*rnum)
  zbal=(erf(rnum/np.sqrt(2))-erf(rnum/(2*np.sqrt(2))))/(4*np.pi*rnum)
  emit('dimple',r=rnum,z_nonzero_net_force=zmono,z_zero_net_force=zbal,T_z=1.,net_force_cases=[1.,0.],scope='prescribed loads, not a solved conversion throat; establishes different force multipoles')
 # Exact discrete sign census for independent neutral births.
 for h1,h2 in itertools.product([-1,1],repeat=2):
  charges=[[-ss*h for ss in (1,-1)] for h in (h1,h2)]
  emit('pair_registration',h_pair1=h1,h_pair2=h2,pair_charges=charges,upward_charge_product=charges[0][0]*charges[1][0],neutral_each_pair=[sum(pair) for pair in charges])
 for kind in ['P_w_only','paired_registration','uniform_chiral_order']:
  allowed=[(-1,1),(1,-1)] if kind!='uniform_chiral_order' else [(1,-1)]
  emit('sign_selection',mechanism=kind,allowed_plus_minus_charge_pairs=allowed,universal_side_sign=(kind=='uniform_chiral_order'),assumptions='uniform h=-1 selects n=s; spontaneous opposite domain selects reversed global convention; domain alignment/formation not calculated',far_optical_consequence='symmetry permits parity-odd response but does not fix its coefficient or require nonzero far-brane coupling')
 # Isotropic T-even natural optical activity: higher-gradient parity odd term.
 # L=I dotW^2/2-K curlW^2/2-chi curlW.curlcurlW/2.
 for chi in cfg['chiral_stiffnesses']:
  for k in cfg['optical_wave_numbers']:
   eig=np.linalg.eigvalsh(np.array([[k*k,1j*chi*k**3],[-1j*chi*k**3,k*k]],complex));freq=np.sqrt(np.maximum(eig,0))
   emit('natural_optical_activity',chi=chi,k=k,omega_squared=eig.tolist(),omega=freq.tolist(),fractional_split=float((freq[1]-freq[0])/(.5*sum(freq))) if sum(freq)>0 else None,stability_condition='|chi| k < K, within specified continuum cutoff',time_reversal='even chiral order; reciprocal optical activity, not Faraday rotation',uniform_h='same value can coexist with chi=0 if far-brane optical overlap vanishes; independent coefficient')
 I,K,chi,k=s.symbols('I K chi k',positive=True)
 emit('chiral_low_derivative_control',stiffness_eigenvalues=[str(K*k*k-chi*k),str(K*k*k+chi*k)],obstruction='W.curlW term gives negative stiffness at sufficiently small k for any nonzero chi if no mass/gap is added; uniform W^2 gap sacrifices two gapless optical modes')
 for b in cfg['gyroscopic_coefficients']:
  for k0 in cfg['optical_wave_numbers']:
   root=np.sqrt(b*b+4*k0*k0);ws=[(root-b)/2,(root+b)/2]
   emit('Faraday_control',gyro=b,k=k0,omega=ws,scope='requires T-odd axial order beyond T-even handedness; at nonzero gyro one branch gapped and other quadratic as k->0')
 args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps({'config':cfg,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'rows':rows},indent=2)+'\n')
if __name__=='__main__':main()
