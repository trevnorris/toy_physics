"""Conditional Maxwell parent action plus stabilized scalar mouths.
No production input. Raw algebra and numerical values precede validity checks.
Electric displacement D_EM is distinct from material mass intake D_mass.
"""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
import sympy as s
from scipy.integrate import quad
from scipy.optimize import brentq

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);args=ap.parse_args();cfg=json.loads(args.input.read_text());rows=[]
 def emit(test,**kw):
  r=dict(test=test,**kw);rows.append(r);print(json.dumps(r),flush=True)
 # One charge multiplies both A and Phi in the autonomous minimal coupling.
 x=s.Matrix(s.symbols('x y z',real=True));v=s.Matrix(s.symbols('vx vy vz',real=True));q,eps,mu=s.symbols('q_e epsilon mu',positive=True);t=s.symbols('t',real=True)
 A=s.Matrix([s.Function('A'+str(i))(*x,t) for i in range(3)]);Phi=s.Function('Phi')(*x,t);Lint=q*(v.dot(A)-Phi)
 force=s.Matrix([s.diff(Lint,x[i])-s.diff(s.diff(Lint,v[i]),t)-sum(v[j]*s.diff(s.diff(Lint,v[i]),x[j]) for j in range(3)) for i in range(3)])
 E=-s.Matrix([s.diff(Phi,z) for z in x])-s.diff(A,t);B=s.Matrix([s.diff(A[2],x[1])-s.diff(A[1],x[2]),s.diff(A[0],x[2])-s.diff(A[2],x[0]),s.diff(A[1],x[0])-s.diff(A[0],x[1])])
 emit('minimal_coupling_EL',parent_action='integral(epsilon E^2/2-B^2/(2 mu))+sum q_e(v.A-Phi)+L_drain+L_support',force=[str(s.simplify(f)) for f in force],lorentz_residual=[str(s.simplify(f)) for f in force-q*(E+v.cross(B))],charge_parameters=['q_e'],time='t',b_equals_mu='required by B=mu H')
 # Solve transverse tensor normalization from divergence and trace.
 aa,bb=s.symbols('aa bb');sol=s.solve([bb-aa,3*aa+bb-2/(4*s.pi)],[aa,bb]);r=s.sqrt(x.dot(x));n=x/r
 kernel=(sol[aa]*s.eye(3)+sol[bb]*n*n.T)/r
 v2=s.Matrix(s.symbols('ux uy uz'));q2=s.symbols('q2',real=True);cg=s.symbols('c_gamma',positive=True)
 LD=s.simplify(mu*q*q2*(v.T*kernel*v2)[0]);coul=q*q2/(4*s.pi*eps*r)
 emit('coulomb_darwin',kernel_coefficients={str(k):str(val) for k,val in sol.items()},darwin=str(LD),r_BA=str(s.simplify(mu*eps*cg**2).subs(cg**2,1/(eps*mu))),coulomb_force=[str(s.simplify(-s.diff(coul,z))) for z in x],assumption='gauge-invariant minimal coupling; microscopic contact realization not derived')
 # Charged completion: longitudinal Coulomb field alone has dot Dq=-j_L.
 kk=np.array([.4,.7,1.1]);jj=np.array([.3,-.2,.5]);jL=kk*np.dot(kk,jj)/np.dot(kk,kk);jT=jj-jL;Hq=1j*np.cross(kk,jT)/np.dot(kk,kk)
 emit('dual_current_completion',k=kk.tolist(),j=jj.tolist(),j_longitudinal=jL.tolist(),naive_Ampere_residual=(-jT).tolist(),completion_residual_norm=float(np.linalg.norm(1j*np.cross(kk,Hq)-jT)),definition='D_EM=curl W+D_Coulomb; H=dot W+H_j; curl H_j=j+dot D_Coulomb=j_T',scope='H=dot W alone fails for generic transverse current with instantaneous longitudinal D_Coulomb; a history/string D_mono with dot D_mono=-j is an alternative preparation')
 # Direct angular integrations of boosted spherical electrostatic exterior.
 # Lorentz-contracted field and transformed volume, beta=u/c_gamma.
 for beta in cfg['boosts']:
  gam=1/np.sqrt(1-beta*beta)
  Efac=quad(lambda z:(z*z+gam*gam*(1-z*z))/gam,-1,1)[0]/2
  Bfac=quad(lambda z:gam*beta*beta*(1-z*z),-1,1)[0]/2
  Pfac=quad(lambda z:2*gam*(1-z*z),-1,1)[0]/2
  stress=quad(lambda z:1-2*z*z,-1,1)[0]/2
  emit('EM_boost_integrals',beta=beta,electric_energy_over_rest=Efac,magnetic_energy_over_rest=Bfac,total_energy_over_rest=Efac+Bfac,P_over_u_in_units_E_over_cgamma2=Pfac,rest_integrated_Txx_over_E=stress,EM_energy_shift_over_beta2=(Efac+Bfac-1)/beta**2,trace='T00-sum(Tii)=0 for Maxwell exterior')
 # Homogeneous virial equations with negative 1/R collar and area control.
 R,a,zeta,bn,ee,lam,bc,S,cs,cw,cg,c=s.symbols('R a zeta B_neut e lambda_e B_col S_area c_s c_w c_gamma c',positive=True)
 Ef=a*R;Er=zeta*a*R;En=bn/R;EE=ee/(lam*R);Ec=-bc/R;Ea=S*R**2;Et=Ef+Er+En+EE+Ec+Ea
 stress=(-Ef-Er+En+EE+Ec-2*Ea)/3
 M=(2*(Ef)/cs**2+2*Er/cw**2+4*(En+EE+Ec)/cg**2+Ea/cw**2)/3
 emit('virial_symbolic',energy=str(Et),radial_derivative=str(s.diff(Et,R)),Laue_plus_R_dE_over3=str(s.simplify(stress+R*s.diff(Et,R)/3)),mass=str(M),equal_speed_mass_minus_E_over_c2=str(s.simplify((M-Et/c**2).subs({cs:c,cg:c,cw:c}))),area_law='area stress=-2E_area/3, so its boost inertia=E_area/(3 c_w^2); collar stress/inertia assumes a covariant signed binding sector')
 rho=cfg['rho_3'];dp=cfg['delta_phi'];av=2*np.pi*rho*dp*dp
 for case in cfg['families']:
  zv=case['zeta'];lv=case['lambda_e'];qe=case['q_e'];ev=qe*qe/(8*np.pi*cfg['epsilon']);bv=case['B_col'];sv=case['S_area'];csv=case['c_s'];cgv=case['c_gamma'];cwv=case['c_w'];A0=av*(1+zv)
  for Bn in case['B_neut_values']:
   net=Bn+ev/lv-bv
   if net<=0:
    emit('isolated_no_radial_minimum',family=case['name'],net_inverse_radius_coefficient=net);continue
   Rstar=brentq(lambda rr:A0+2*sv*rr-net/rr**2,1e-10,max(1.,2*np.sqrt(net/A0)),xtol=1e-13)
   # Explicit forbidden radius guard is geometry validity only, after raw root is emitted.
   ef=av*Rstar;er=zv*ef;en=Bn/Rstar;el=ev/(lv*Rstar);ec=-bv/Rstar;ea=sv*Rstar**2;energy=ef+er+en+el+ec+ea
   mass=(2*ef/csv**2+2*er/cwv**2+4*(en+el+ec)/cgv**2+ea/cwv**2)/3;D=4*np.pi*rho*dp*Rstar;G=(D/mass)**2/(4*np.pi*rho)
   ratio=qe*qe/(4*np.pi*cfg['epsilon']*G*mass**2)
   emit('isolated',family=case['name'],B_neut=Bn,R_g=Rstar,R_e=lv*Rstar,E_flow=ef,E_rim=er,E_neutral=en,E_electric=el,E_col=ec,E_area=ea,E_total=energy,M=mass,D_mass=D,C=D,C_over_D=1.,D_over_M=D/mass,C_over_M=D/mass,G_eff=G,stress=(-ef-er+en+el+ec-2*ea)/3,equal_reference_mass_energy_discrepancy=mass-energy/cfg['c']**2,force_ratio=ratio,proposed_bound=lv*(1+zv),ratio_to_proposed_bound=ratio/(lv*(1+zv)),radial_hessian=2*sv+2*net/Rstar**3)
   if abs(Rstar-3)<1e-10:raise RuntimeError('Forbidden radius encountered; raw emitted, no further evaluation')
 # Exact hierarchy, including what the inequality actually assumes.
 eint=En+EE+Ec;force_ratio=ee/(a*R**2)
 emit('hierarchy_symbolic',ratio=str(force_ratio),on_shell_ratio='lambda_e*(1+zeta)*E_E/(E_neut+E_E+E_col) [S_area=0]',inequality_condition='E_neut+E_col >= 0; net E_i>0 alone is insufficient',fixed_lambda='No dependence of isolated D/M on lambda_e at equal speeds and homogeneous 1/R support, even when lambda_e differs across species',independent_core_gradient=str(s.diff(ee/s.Symbol('R_e',positive=True),s.Symbol('R_e',positive=True))),independent_core_obstruction='without new core binding, E decreases monotonically as R_e grows; no finite two-radius equilibrium',strong_equivalence_obstruction='intermouth Coulomb binding is independent of R_g at leading 1/d for disjoint spherical cores; adds orbital/binding energy without corresponding scalar intake response at that order')
 # Envelope theorem in a declared common-speed covariant scalar completion.
 dphi,u=s.symbols('Delta_phi u',positive=True);Afun=s.symbols('Acoef',positive=True);K=s.symbols('K',positive=True)
 Ropt=s.sqrt(K/(Afun*dphi**2));Estar=2*s.sqrt(K*Afun)*dphi;Lstar=-Estar*s.sqrt(1-u*u/c**2);source=-s.diff(Lstar,dphi);weight=s.simplify(source/source.subs(u,0));kap=s.simplify(c*c*s.diff(weight,u,2).subs(u,0))
 emit('scalar_covariant_completion',Lstar=str(Lstar),source_weight=str(weight),kappa=str(kap),composition_dependence=str(s.diff(kap,K)),scope='conditional common-speed Lorentz-covariant scalar source and complete support stresses; Maxwell equations alone do not select the scalar coupling',gate1='kappa=-1 fails required +1 even when no charged/neutral split occurs',unequal_speed='no common boost symmetry; kappa cannot be inferred from rest energies alone')
 for lv in cfg['routeB_lambdas']:
  # Fix positive R_e and charge; neutral and collar zero, so Rg follows equilibrium.
  re=cfg['routeB_Re'];rg=re/lv;zv=.5;ef=av*rg;mass=2*(1+zv)*ef/cfg['c']**2;D=4*np.pi*rho*dp*rg;G=(D/mass)**2/(4*np.pi*rho);qreq=np.sqrt(8*np.pi*cfg['epsilon']*(1+zv)*av*rg*re)
  emit('routeB',lambda_e=lv,R_e=re,R_g=rg,M=mass,D_over_M=D/mass,charge_required_for_pure_electric_equilibrium=qreq,Fe_over_Fg=lv*(1+zv),Rg_over_lattice_cutoff=rg/cfg['lattice_cutoff'],cluster_NRg_over_L_at_fixed_M='(1+zeta)*G_eff*M_cluster/(L*c^2)',scope='varying lambda at fixed Re requires charge/material/support retuning; not a family with all these independently fixed',leading_neutral_binding_match='zeta=1/2 only; electromagnetic orbital binding not included by this match')
 args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps({'config':cfg,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'rows':rows},indent=2)+'\n')
if __name__=='__main__':main()
