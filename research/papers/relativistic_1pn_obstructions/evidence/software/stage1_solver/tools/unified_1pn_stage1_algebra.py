"""Action-level 1PN reduction and constitutive discriminators; raw before guards."""
import argparse,json,hashlib
from pathlib import Path
import sympy as s
import numpy as np

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();cfg=json.loads(a.input.read_text());rows=[]
 def emit(test,**kw):
  z={'test':test,**kw};rows.append(z);print(json.dumps(z),flush=True)
 k,eta,cs,zeta=s.symbols('kappa eta cs_over_c zeta',real=True)
 # Inverse bi-Laplacian -r/(8 pi) and translating point densities, conservative near-zone expansion.
 x,y,z=s.symbols('x y z',real=True);r=s.sqrt(x*x+y*y+z*z)
 kernel=s.Matrix(3,3,lambda i,j:-s.diff(-r/(8*s.pi),(x,y,z)[i],(x,y,z)[j]))
 emit('retarded_reduction',inverse_bilaplacian='-r/(8*pi)',cross_density_derivative_kernel=str(kernel),
      near_zone='1/(k_wave^2-omega^2/c_s^2)=1/k_wave^2+omega^2/(c_s^2*k_wave^4)+...',
      L_pair='G*m1*m2/r * [1+kappa*(v1^2+v2^2)/(2*c^2)+(v1.v2-(n.v1)*(n.v2))/(2*c_s^2)]',
      L_free='sum(m*v^2/2+m*v^4/(8*c^2)); rest constants omitted',
      scope='Conservative 1PN part of retarded scalar action; point self terms renormalized into masses. Dissipative radiation is beyond this truncation. S2 kappa=-1 equals S1 through 1PN, not exactly at all velocities.')
 # Average first-order Hamiltonian on Newton ellipse: coefficient of 1/sqrt(1-e^2).
 A=(1-3*eta)/8;B=(k*(1-2*eta)-eta/cs**2)/2;C=eta/(2*cs**2)
 ratio=s.simplify((4*A+2*B+C)/3)
 emit('scalar_secular',eta='m1*m2/(m1+m2)^2',ratio=str(ratio),S1_reduction=str(s.simplify(ratio.subs({k:-1,cs:1}))),
      kinetic_charge_defect_before_support=str(k-1),monopole_factor=str((2*zeta-k)**2),
      scan_note="Numerical kappa controls emitted separately below")
 for q in cfg['kappa_scan']:
  emit('scalar_scan',kappa=q,ratio_eta016=float(ratio.subs({k:s.Rational(str(q)),cs:1,eta:s.Rational(4,25)})),test_mass_ratio=float(ratio.subs({k:s.Rational(str(q)),cs:1,eta:0})),monopole_zeta05=float(((2*zeta-k)**2).subs({zeta:s.Rational(1,2),k:s.Rational(str(q))})))
 f=s.symbols('f_sc',nonnegative=True)
 emit('hybrid_declared_completion',Einstein_frame='S_EH + canonical scalar with A(varphi)=1+alpha0*varphi, physical metric A^2*g_E; alpha0^2=f/(1-f)',
      beta0='d alpha/d varphi=-alpha0^2 at ambient',beta_PPN=str(1-f*f/2),gamma_PPN=str(1-2*f),
      perihelion_ratio=str(1-4*f/3+f*f/6),L_velocity_coefficients=['3/2-2f','-7/2+4f','-1/2'],L_G2_coefficient='-(1-f^2)/2',
      scope='Explicit minimal universal scalar-tensor embedding selected for T3b. Other A curvature changes beta; this is not a unique prediction from f alone. f->1 reproduces scalar Darwin and f=0 EIH.')
 alpha=s.Rational(cfg['alpha_H']);b1=2/alpha;b2=4/alpha**2-s.Rational(15,4)/alpha
 p=s.simplify(b1*b1/(2*b2-b1*b1));c1=s.simplify(b1/p)
 emit('global_thickness',alpha_H=float(alpha),beta1=float(b1),beta2=float(b2),p=float(p),c1=float(c1),law='h=(1+c1*u)^(-p), u>=0',
      scope='Declared global positive ansatz at finite u; tends zero only at infinity. Matched to local optical series, not derived from F[H]. Cross terms destroy additive deltaH superposition.')
 emit('clock_extension',n_a0=str(alpha/2),n_Erest=str(alpha/2),expansion={'m_coord':'1+3u','a0':'1-u','omega':'1-u'},
      unmatched_alpha_em_slope_per_Phi_over_c2=-2,coscaled_alpha_em_slope=0,annual_potential_interval=cfg['annual_potential_interval'],
      unmatched_annual_alpha_drift=-2*cfg['annual_potential_interval'],
      literature_LPI_slope={'mean':14e-9,'sigma':11e-9,'source':'https://arxiv.org/abs/2010.06620'},
      scope='Bohr input law and fixed q,hbar. Coordinate mass is coefficient of substrate-time kinetic term, not an altitude variation of locally measured invariant rest mass.')
 au=149597870700.;G=6.67430e-11;c=299792458.;Msun=1.98847e30
 for ell_au in [1,10,100,1000]:
  ell=ell_au*au;xx=au/ell
  emit('slab_range',ell_AU=ell_au,K_over_T=1/ell**2,force_departure_at_AU=1-(1+xx)*np.exp(-xx))
 emit('slab_laws',cases=[{'V':'K*(H-H0)^2/2','K_ord':'K>0','status':'strict local minimum; Yukawa screening'}, {'V':'lambda4*(H-H0)^4/4','K_ord':0,'status':'nonlinear minimum; linear massless but cubic restoring force spoils exact global linear superposition'}, {'V':'constant','K_ord':0,'status':'coexistence neutral direction, no unique selected H0 without boundary/constraint'}],source_Euler_Lagrange='-T_H laplacian H+V_prime(H)+lambda_H*rho_matter/H=0',
      source_normalization='lambda_H=2*T_H*H0^2*G/(alpha_H*c^2) for linear optical amplitude',force_ratio_per_beta_tension=float(4/alpha**2),
      scope='Scalar force cannot be translated to Cassini/perihelion without total metric/source response. If added alongside a GR-normalized force with no extra light response, gamma_eff-1=-2*f_scalar/(1+f_scalar).')
 # Density floor requires constitutive D/M. Reference drain C/D=1 -> D/M=sqrt(4pi rho3 G).
 for radius_au in [0.387,1,5.2]:
  radius=radius_au*au;u=G*Msun/(radius*c*c)
  for qtol in [1.,.01]:
   # bound vflow^2/c^2 < qtol*u^2 (relative 2PN coefficient bound)
   rho_min=c*c/(4*np.pi*G*radius**2*qtol)
   emit('inflow_density_floor',radius_AU=radius_au,u=u,tolerance_times_u2=qtol,rho3_min_kg_m3=rho_min,
        scope='Conditional C_push/D_mass=1 and D_mass/M=sqrt(4pi rho3 G); L_med=c/sqrt(4pi G rho3). The tolerance is a supplied budget, not an observational exclusion.')
 # Selected kinetic deformation: add -epsilon/2*(dot h_trace)^2 to reduced physical action -> wrong-sign independent scalar.
 emit('ghost_ablation_definitions',massless_detune='Add -epsilon/2*(partial_mu h)*(partial^mu h) with signature +---: trace kinetic becomes negative for epsilon>0; must evaluate full unreduced constraints, not count gauge components as ghosts.',
      massive_detune='L_mass=-m1^2/2*(h_munu h^munu)+m2^2/2*h^2: h00^2 coefficient=(m2^2-m1^2)/2 restores sixth scalar; detuned pole residue negative in Lorentz-invariant completion.',
      vDVZ='Ghost-free massive spin-2 exchange T_munu Tprime^munu-(1/3)T*Tprime versus massless -(1/2)T*Tprime; Newton-normalized photon force ratio 3/4, gamma=1/2.',
      scope='Definitions and analytic diagnostics; not a claim every kinetic detuning is ghostly. Detailed constraint calculation remains separate.')
 out={'base_commit':cfg['base_commit'],'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'input_sha256':hashlib.sha256(a.input.read_bytes()).hexdigest(),'config':cfg,'rows':rows}
 a.output.write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
