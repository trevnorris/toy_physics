#!/usr/bin/env python3
"""Exact first-law boundary identity and literal axisymmetric variations."""
import argparse,json,resource
from pathlib import Path
import sympy as s

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args()
 cfg=json.loads(Path(args.input).read_text());out={'base_commit':cfg['base_commit'],'physics_target_assertions':0}
 def put(key,value):
  out[key]=value;out['process_hwm_bytes']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024
  Path(args.output).write_text(json.dumps(out,default=str,indent=2)+'\n');print(key,flush=True)
 # The mass constraint linearization, with variations left independent.
 r,N,F,G,K,EM,kap,al,ap,H=s.symbols('r N F G K EM kappa alpha a_prime H',positive=True)
 dm,dF,dnu,dap,dG,dV=s.symbols('delta_m delta_F delta_nu delta_a_prime delta_G delta_V')
 vp,vm,fp,fm,dvp,dvm,dfp,dfm=s.symbols('vp vm fp fm delta_vp delta_vm delta_fp delta_fm')
 Kexpr=vp**2*fp**2+vm**2*fm**2
 dK=2*vp*fp**2*dvp+2*vm*fm**2*dvm+2*vp**2*fp*dfp+2*vm**2*fm*dfm
 em=F*ap**2/(2*al*N**2)
 drho=dF*G+F*dG+dV+dK/N**2-2*Kexpr*dnu/N**2+em*(dF/F-2*dnu)+F*ap*dap/(al*N**2)
 dqp=8*s.pi*r**2/(N*s.sqrt(F))*(fp**2*dvp+2*vp*fp*dfp-vp*fp**2*(dnu+dF/(2*F)))
 dqm=8*s.pi*r**2/(N*s.sqrt(F))*(fm**2*dvm+2*vm*fm*dfm-vm*fm**2*(dnu+dF/(2*F)))
 dQflux=-4*s.pi*r**2*s.sqrt(F)/(al*N)*(dap+ap*(dF/(2*F)-dnu))
 # Bmatter'=4pi r² H (F delta G + delta V - 2sum(v² f delta f)/N²).
 Bprime=4*s.pi*r**2*N/s.sqrt(F)*(F*dG+dV-2*(vp**2*fp*dfp+vm**2*fm*dfm)/N**2)
 Hprime=N/s.sqrt(F)*kap*r*(G+Kexpr/(N**2*F))
 identity=(N/s.sqrt(F)*4*s.pi*r**2*drho+Hprime*dm-vp*dqp-vm*dqm+ap*dQflux-Bprime).subs(dF,-kap*dm/(4*s.pi*r))
 put('curved_first_law',{
  'linearized_mass_equation':'delta m_prime=4pi r² delta rho',
  'H':'exp(nu+lambda)=N/sqrt(F)',
  'H_prime_over_H':'kappa*r*(G+K/(N² F))',
  'matter_surface':'Bmatter=4pi r² N sqrt(F) [u_prime delta u+2sum f_s_prime delta f_s]',
  'exact_local_residual':s.simplify(identity),
  'conserved_variation':'d_r [H delta m - Bmatter - sum_s w_s delta q_s + a delta(q_plus-q_minus)] = 0',
  'origin_boundary':'m=q_s=0 and regular derivatives => surface combination=0',
  'infinity_boundary':'H->1,a->0,Bmatter->0 => delta M_ADM=sum_s w_s_infinity delta Qhat_s',
  'finite_R_mass_tail_variation':'delta M_ADM=delta m(R)+alpha Qnet delta Qnet/(4pi R)',
  'scope':'variations between stationary solutions, fixed eta/alpha/kappa, fixed asymptotic lapse and gauge; no added action terms'})
 # Literal axisymmetric real fields, one species with symbolic signed charge.
 t,rho,z=s.symbols('tau rho z',real=True);eta,alpha,charge=s.symbols('eta alpha charge',nonzero=True,real=True)
 coords=(t,rho,z);A=s.Function('A')(z);B=s.Function('B')(z)
 u,R,I,ar,az,a0=[s.Function(n)(t,rho,z) for n in ['u','R','I','a_rho','a_z','a_0']]
 def cov(mu,a):return s.diff(R,mu)-charge*a*I,s.diff(I,mu)+charge*a*R
 Dt=cov(t,a0);Dr=cov(rho,ar);Dz=cov(z,az)
 Er=s.diff(ar,t)-s.diff(a0,rho);Ez=s.diff(az,t)-s.diff(a0,z);C=s.diff(az,rho)-s.diff(ar,z)
 V=(u*u-1)**2/(8*eta**2)+u*u*(R*R+I*I)
 L=rho*(B**3/A*(s.diff(u,t)**2/2+sum(x*x for x in Dt))-A*B*(s.diff(u,rho)**2/2+s.diff(u,z)**2/2+sum(x*x for x in Dr+Dz))-A*B**3*V+B/(2*alpha*A)*(Er*Er+Ez*Ez)-A/(2*alpha*B)*C*C)
 EL={str(q):s.simplify(s.diff(L,q)-sum(s.diff(s.diff(L,s.diff(q,x)),x) for x in coords)) for q in [u,R,I,ar,az,a0]}
 # Verify Maxwell variations against explicit canonical equations before gauge fixing.
 pir=B/(alpha*A)*Er;piz=B/(alpha*A)*Ez;Hmag=A/(alpha*B)*C
 density_charge=-2*charge*B**3/A*(R*Dt[1]-I*Dt[0])
 gauss=(s.diff(rho*pir,rho)/rho+s.diff(piz,z)-density_charge)
 jr=2*charge*A*B*(R*Dr[1]-I*Dr[0]);jz=2*charge*A*B*(R*Dz[1]-I*Dz[0])
 maxwell_r=-s.diff(pir,t)-s.diff(Hmag,z)-jr
 maxwell_z=-s.diff(piz,t)+s.diff(rho*Hmag,rho)/rho-jz
 put('axisymmetric_variation',{'L_per_2pi':L,'Euler_Lagrange':EL,
  'Gauss_EL_residual':s.simplify(EL[str(a0)]/rho-gauss),
  'rho_Maxwell_EL_residual':s.simplify(EL[str(ar)]/rho-maxwell_r),
  'z_Maxwell_EL_residual':s.simplify(EL[str(az)]/rho-maxwell_z),
  'pi_rho':pir,'pi_z':piz,'charge_density':density_charge,
  'two_species':'sum the R/I sectors with signed charge +1 and -1; chi and Maxwell sectors occur once',
  'temporal_gauge':'Set a0=0 only after deriving Gauss; solve it once on initial data and evolve all spatial links and electric momenta.',
  'invariant_axisymmetric_sector':'psi,u independent of phi; A_phi=0; E_phi=B_rho=B_z=0 stay zero. E_rho,E_z,B_phi remain fully dynamical.'})
 # The finite-lattice Gauss identity follows locally on each oriented edge.
 x,y,p,q=s.symbols('R_i I_i R_j I_j',real=True);theta,w,sign=s.symbols('theta weight sign',real=True)
 zi=x+s.I*y;zj=p+s.I*q;U=s.exp(s.I*sign*theta)
 edge=s.expand_complex(w*(U*zj-zi)*s.conjugate(U*zj-zi))
 force_theta=-s.diff(edge,theta)
 dQi=-2*sign*s.im(s.conjugate(zi)*w*(U*zj-zi))
 put('discrete_local_constraint',{'edge_H':edge,'electric_momentum_force':s.simplify(force_theta),
  'charge_change_at_left':s.simplify(dQi),'edge_Gauss_residual':s.simplify(force_theta-dQi),
  'magnetic_identity':'div(curl_transpose C)=0 by each plaquette incidence; kinetic drift preserves Im(psi* p); hence Strang composition preserves Gauss and species charges.',
  'energy':'The split flow preserves a nearby modified Hamiltonian; raw H drift is measured, not imposed.',
  'boundaries':'Vacuum matter ghosts carry zero charge/current; outer gauge links remain dynamical. Full Hamiltonian includes all boundary links and plaquettes.'})
if __name__=='__main__':main()
