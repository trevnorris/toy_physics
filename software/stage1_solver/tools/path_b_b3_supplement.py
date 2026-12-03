#!/usr/bin/env python3
"""Additional exact lattice/metric and weak-optical derivations, emitted first."""
import argparse,json
from pathlib import Path
import sympy as s
from path_b_b3_common import BASE,emit
ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);a=ap.parse_args();cfg=json.loads(Path(a.input).read_text());out={'base_commit':BASE,'physics_target_assertions':0}
def save(k,v):out[k]=v;emit(a.output,out);print(json.dumps({k:v}),flush=True)
h,alpha=s.symbols('h alpha',real=True);K,V,Gx,Gy,Gz,px,py,pz,bxy,bxz,byz=s.symbols('K V Gx Gy Gz Pi_x Pi_y Pi_z Fxy Fxz Fyz',real=True);gx=1+h;gy=1-h;vol=s.sqrt(1-h*h);G=[vol*Gx/gx,vol*Gy/gy,vol*Gz];EE=[alpha*gx*px*px/(2*vol),alpha*gy*py*py/(2*vol),alpha*pz*pz/(2*vol)];BB=[vol*bxy*bxy/(2*alpha*gx*gy),vol*bxz*bxz/(2*alpha*gx),vol*byz*byz/(2*alpha*gy)];H=K/vol+vol*V+sum(G)+sum(EE)+sum(BB);common=K/vol-vol*V-sum(G);Hem=sum(EE)+sum(BB);stress=common*(1/gx-1/gy)+2*G[0]/gx-2*G[1]/gy+Hem*(1/gx-1/gy)-2*(EE[0]+BB[2])/gx+2*(EE[1]+BB[1])/gy
save('TT_metric_stress_variation',{'H':str(H),'integrated_densitized_stress_difference':str(stress),'dH_dh_plus_half_stress':str(s.simplify(s.diff(H,h)+stress/2)),'bare_coordinate_measure_stress':str(stress/vol),'scope':'The exact work identity uses densitized stress or the explicit sqrt(gamma) volume element. Core and global quadrupoles are reported separately for charged Coulomb tails.'})
# Direct Euler-Lagrange geodesic calculation in the supplied shift metric,
# used as an independently derived comparison, never to prescribe acceleration.
x,y,z,t=s.symbols('x y z t',real=True);B=s.symbols('B_g',real=True);v=s.Matrix(s.symbols('v_x v_y v_z',real=True));g=s.diag(1,-1,-1,-1);g[0,1]=g[1,0]=-B*y/2;g[0,2]=g[2,0]=B*x/2;iv=g.inv();coords=[t,x,y,z];vel=s.Matrix([1,*v]);Gam=[[[sum(iv[i,l]*(s.diff(g[l,k],coords[j])+s.diff(g[l,j],coords[k])-s.diff(g[j,k],coords[l]))/2 for l in range(4)) for k in range(4)] for j in range(4)] for i in range(4)];acc=[sum((-Gam[i+1][j][k]+v[i]*Gam[0][j][k])*vel[j]*vel[k] for j in range(4) for k in range(4)) for i in range(3)];at0=[s.simplify(q.subs({x:0,y:0,z:0})) for q in acc];save('shift_geodesic_comparison',{'coordinate_acceleration_at_origin':list(map(str,at0)),'small_B_coefficients':[str(s.diff(q,B).subs(B,0)) for q in at0],'rest_acceleration_at_origin':[str(q.subs(dict.fromkeys(v,0))) for q in at0],'interpretation':'A point-probe comparison for the supplied exact g00=1 shift metric. Live field compositions supply their measured accelerations independently.'})
# Incidence identity on one real cubic cell: face curls from oriented edges,
# and oriented sum of six faces. This is the spatial div(curl)=0 algebra.
vertices=[(i,j,k) for i in [0,1] for j in [0,1] for k in [0,1]];edges=[]
for axis in range(3):
 for p in vertices:
  if p[axis]==0:
   q=list(p);q[axis]=1;edges.append((p,tuple(q)))
D=s.zeros(8,12)
for j,(p,q) in enumerate(edges):D[vertices.index(p),j]=-1;D[vertices.index(q),j]=1
loops=[]
for i,j in [(0,1),(0,2),(1,2)]:
 rem=3-i-j
 for fix in [0,1]:
  p=[0,0,0];p[rem]=fix;q=p.copy();q[i]=1;r=q.copy();r[j]=1;w=p.copy();w[j]=1;loop=[tuple(p),tuple(q),tuple(r),tuple(w),tuple(p)];c=s.zeros(12,1)
  for aa,bb in zip(loop[:-1],loop[1:]):
   if (aa,bb) in edges:c[edges.index((aa,bb)),0]+=1
   else:c[edges.index((bb,aa)),0]-=1
  loops.append(c)
C=s.Matrix.hstack(*loops);save('cubic_lattice_incidence',{'node_edge_incidence':str(D),'edge_face_incidence':str(C),'div_curl':str(D*C),'canonical_structure':'Gauge links transform theta_ij -> theta_ij + Lambda_i-Lambda_j, psi_i -> exp(i s Lambda_i) psi_i. Every potential edge and local shift term is gauge invariant; kinetic flow preserves node charges. Gauss is the moment map, not a projected condition.'})
# Derive exterior null bending coefficients by expanding the actual geodesic
# integrand using a turning radius; convert that radius to impact parameter.
w=s.symbols('w',nonnegative=True);c=(1-w*w)/(1+w*w);dtheta=2/(1+w*w);U=s.cancel(c+1/(1+c));VV=1+c*c;IU=s.integrate(s.cancel(U*dtheta),(w,0,1));IU2=s.integrate(s.cancel(U**2*dtheta),(w,0,1));IV=s.integrate(s.cancel(VV*dtheta),(w,0,1));save('null_exterior_asymptotic_derivation',{'turning_radius_integrand':'[1 - 2 (m/r0) U + (q2/r0^2) V]^{-1/2}; U=cos(theta)+1/(1+cos(theta)), V=1+cos(theta)^2','integral_U':str(IU),'integral_U_squared':str(IU2),'integral_V':str(IV),'r0_coefficients':[str(2*IU),str(3*IU2),str(-IV)],'impact_parameter_coefficients':[str(2*IU),str(s.simplify(3*IU2+2*IU)),str(-IV)],'separation':'Analytic comparison derived from the exterior field equations; no fitted coefficient or trajectory is constrained to these values.'})
S=s.symbols('S',positive=True);zz,bb=s.symbols('z b',positive=True);endpoint=s.integrate((2/s.sqrt(zz*zz+bb*bb)-bb*bb/(zz*zz+bb*bb)**s.Rational(3,2)),zz);save('Shapiro_endpoint_convention',{'first_order_integral_primitive':str(endpoint),'areal_fixed_endpoint_first_coefficient':str(4*s.asinh(s.sqrt(S*S-1))-2*s.sqrt(S*S-1)/S),'scope':'Both endpoints have areal radius R and fixed angular separation defined by flat impact b0, S=R/b0. The -2 sqrt(1-S^-2) term is coordinate/endpoint dependent; a different isotropic endpoint prescription has different finite terms. All numerical coefficients are fitted freely.'})
# Exact continuum equations in component Hamilton form.
save('full_ADM_field_equations',{'chi_dot':'N*pi_u/sqrt(gamma)+beta^i partial_i u','pi_u_dot':'partial_i(N sqrt(gamma) gamma^ij partial_j u + beta^i pi_u) - N sqrt(gamma) [u(u^2-1)/(2 eta^2)+2u sum_s |psi_s|^2]','psi_s_dot':'N p_s/sqrt(gamma)+beta^i D_i^s psi_s','p_s_dot':'D_i^s[N sqrt(gamma) gamma^ij D_j^s psi_s + beta^i p_s] - N sqrt(gamma) u^2 psi_s','a_i_dot':'N alpha gamma_ij Pi^j/sqrt(gamma) - beta^j F_ij','Pi_i_dot':'partial_j[N sqrt(gamma) F^{ji}_spatial/alpha + beta^j Pi^i - beta^i Pi^j] - 2 N sqrt(gamma) sum_s s Im(psi_s^* gamma^ij D_j^s psi_s) + beta^i sum_s s Q_s_density','Gauss':'partial_i Pi^i = sum_s s Q_s_density (+ rho_ext only in explicitly supplied static-source approximation)','species_charge':'Q_s_density=-2 Im(psi_s^* p_s); dot Q_s = -2 partial_i Im(N sqrt(gamma) psi_s^* gamma^ij D_j psi_s) + partial_i(beta^i Q_s).','flat_axisymmetric_reduction':'Replace volume dx dy dz by 2 pi rho d rho dz. Retain E_rho,E_z,B_phi with A_phi=0; all coefficients are derived from the same parent Hamiltonian.'})
