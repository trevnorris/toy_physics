"""Constraint/form ablations and source-compatibility diagnostics, raw before checks.
Reduced FP actions use the normalizations of hep-th/0606019 (39)--(70).
They are declared analytical inputs, not a microscopic derivation of a tensor brane.
"""
import argparse,json,hashlib
from pathlib import Path
import sympy as s
import numpy as np

def main():
 p=s.symbols('p');ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();cfg=json.loads(a.input.read_text());rows=[]
 def emit(test,**kw):
  row={'test':test,**kw};rows.append(row);print(json.dumps(row),flush=True)
 k,rho,K,Kd=s.symbols('k rho_Q K_Q K_div',positive=True)
 basis=[s.diag(1,-1,0)/s.sqrt(2),s.Matrix([[0,1,0],[1,0,0],[0,0,0]])/s.sqrt(2),s.Matrix([[0,0,1],[0,0,0],[1,0,0]])/s.sqrt(2),s.Matrix([[0,0,0],[0,0,1],[0,1,0]])/s.sqrt(2),s.diag(-1,-1,2)/s.sqrt(6)]
 gram=s.Matrix(5,5,lambda i,j:s.trace(basis[i].T*basis[j]));div=s.Matrix(5,5,lambda i,j:(basis[i][:,2].T*basis[j][:,2])[0]);stiff=k*k*(K*gram+Kd*div)
 emit('T1_spectrum',Gram=str(gram),divergence_Gram=str(div),omega2=[str(x/rho) for x in stiff.diagonal()],helicities=[2,-2,1,-1,0],kinetic_eigenvalues=[str(rho)]*5,static_pressureless_Tij=[0]*5)
 beta,aa,bb,hd,Fd,Vd,F,V=s.symbols('beta a b hdot Fdot Vdot F V',real=True)
 Lvec=k*k*(V-Fd)**2/2+(beta-1)*(k*k*F+Vd)**2/2
 emit('massless_vector_ablation',L=str(Lvec),velocity_Hessian=str(s.hessian(Lvec,[Fd,Vd])),beta1_constraint=str(s.diff(Lvec.subs(beta,1),V)),reduced_beta1=str(s.simplify(Lvec.subs({beta:1,V:Fd}))),beta0_kinetic_eigenvalues=[1,-1],normalization='k=1 for numerical eigenvalues')
 db=bb-(1-2*aa+3*aa*aa)/2
 for eps in cfg['kinetic_trace_detunings']:
  d=s.simplify(db.subs({aa:1,bb:1+s.Rational(str(eps))}));Ls=-d*hd**2/4
  emit('massless_trace_ablation',a=1,b=1+eps,Delta_b=str(d),trace_kinetic_Hessian=str(s.diff(Ls,hd,2)),trace_dof=int(eps!=0),tensor_dof=2,scope='TDiff constraint (N-1)psi=(a-1)h has been eliminated. Negative Hessian is a ghost; positive is a healthy additional scalar, not pure spin-2.')
 U,V,h,Ud,Vd,m1sq,m2sq=s.symbols('U V h Udot Vdot m1sq m2sq',real=True);N=s.Integer(3)
 W=(N-1)**2*(m2sq-m1sq)*h*h+(N-1)*m1sq**2*((N-2)*k*k-N*m1sq)*V*V-m1sq*(4*(N-1)**2*k**4+(2+N-3*N*N)*m1sq*k*k+N*(N+1)*m1sq**2)*U*U+4*(N-1)*m1sq*k*k*(N*m1sq-(N-1)*k*k)*U*V+2*m1sq*(N-1)*((N*m1sq-(N-1)*k*k)*U-(N-1)*k*k*V)*h
 A=(N*m1sq-2*(N-1)*k*k)*m1sq/(4*(N-1));Ls=A*(Vd*Vd-Ud*Ud)+W/(4*(N-1)**2)
 for delta in cfg['mass_detunings']:
  Lnum=s.expand(Ls.subs({m1sq:1,m2sq:1+s.Rational(str(delta)),k:1}));constraint=s.diff(Lnum,h)
  if delta:
   hs=s.solve(constraint,h)[0];red=s.simplify(Lnum.subs(h,hs));Hess=s.hessian(red,[Ud,Vd])
  else:
   vs=s.solve(constraint,V)[0];red=s.simplify(Lnum.subs({V:vs,Vd:s.diff(vs,U)*Ud}));Hess=s.hessian(red,[Ud])
  emit('massive_mass_term_ablation',m1sq=1,m2sq=1+delta,k=1,h_constraint=str(constraint),reduced_L=str(red),kinetic_Hessian=str(Hess),eigenvalues=[str(x) for x in Hess.eigenvals()],scope='Massless FP kinetic ratios retained. At exact mass tuning h is a multiplier; detuning makes h algebraic and releases the second scalar.')
 z=s.symbols('z',real=True);massless=s.Rational(1,2);massive=s.Rational(2,3);photon=massless/massive
 emit('vDVZ',massless_trace_weight='-1/2',massive_trace_weight='-1/3',dust_exchange=[str(massless),str(massive)],Newton_normalized_light_ratio=str(photon),gamma_PPN=str(2*photon-1),scope='Ghost-free linear massive m->0 limit, five polarizations. Distinct from either ghost ablation; nonlinear Vainshtein recovery is outside this test.')
 u=s.symbols('u');Ametric=1-u;Bmetric=1+u
 emit('universal_metric_linear',A=str(Ametric),B=str(Bmetric),optical_index=str(s.series(Bmetric/Ametric,u,0,2)),coordinate_mass=str(s.series(Bmetric**2/Ametric,u,0,2)),epsilon_relative=str(s.series(Bmetric/Ametric,u,0,2)),mu_relative=str(s.series(Bmetric/Ametric,u,0,2)),impedance_relative=1,alpha_em_relative=1,clock_relative=str(Ametric),c_gw=cfg['c_gw'],c_gamma=cfg['c_gamma'],speed_fraction=cfg['c_gw']/cfg['c_gamma']-1,beta='Not determined by quadratic action',scope='Universal metric matter coupling is imposed. All coordinate evolution remains substrate t; local clock rates are outputs of the assumed matter coupling.')
 x,y,zz,J,G,cc=s.symbols('x y z J G c',real=True);r=s.sqrt(x*x+y*y+zz*zz);Avec=s.Matrix([-G*J*y/(2*r**3),G*J*x/(2*r**3),0]);curl=s.Matrix([s.diff(Avec[2],y)-s.diff(Avec[1],zz),s.diff(Avec[0],zz)-s.diff(Avec[2],x),s.diff(Avec[1],x)-s.diff(Avec[0],y)])
 emit('Lense_Thirring',potential=str(Avec),Omega=[str(s.simplify(2*v/cc**2)) for v in curl],scope='Linear metric h0i=-4 V_i/c^3 and geodesic spin transport; same G as Poisson constraint.')
 v=s.symbols('v');gamma=1/s.sqrt(1-v*v)
 emit('trace_and_energy_boost',trace_source_relative=str(s.series(1/gamma,v,0,4)),total_energy_relative=str(s.series(gamma,v,0,4)),S1_kappa=-1,tensor_energy_kappa=1,scope='Closed stationary stresses integrate to zero by von Laue. Tensor energy boost is not a complete scalar source law; T0i and Tij also couple. Internal EM/kinetic WEP follows only with all supports and boundary stresses retained.')
 tx,ty,txy=s.symbols('Txx Tyy Txy');T=s.Matrix([[tx,txy,0],[txy,ty,0],[0,0,0]])
 emit('spatial_divergence_free_source',k_direction='z',helicity_amplitudes=[str(s.trace(b.T*T)) for b in basis],identity='Integral T_ij = integral partial_k(x_i T_kj) = 0 for compact support and partial_k T_kj=0',mass_quadrupole_identity='d^2/dt^2 integral rho*x_i*x_j = 2 integral T_ij = 0 for a conserved full source',scope='A purely spatial divergence-free stress can drive T1 helicity 0 and +/-2, but not +/-1; it cannot supply an ordinary varying mass quadrupole. This is a source limitation, not a tensor constraint generated by the medium.')
 out={'base_commit':cfg['base_commit'],'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'input_sha256':hashlib.sha256(a.input.read_bytes()).hexdigest(),'config':cfg,'rows':rows};a.output.write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
