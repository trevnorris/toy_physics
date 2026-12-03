#!/usr/bin/env python3
"""Literal-parent ADM, shift, TT work, isotropic and geodesic derivations."""
import argparse,json
from pathlib import Path
import sympy as s
from path_b_b3_common import BASE,emit
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args();cfg=json.loads(Path(args.input).read_text());out={'base_commit':BASE,'physics_target_assertions':0}
 def save(k,v):
  out[k]=v;emit(args.output,out);print(json.dumps({k:v}),flush=True)
 hx,hy,hz=s.symbols('h_x h_y h_z',real=True);h=s.Matrix([hx,hy,hz]);metric=s.eye(4);metric[1:,1:]=-s.eye(3);metric[0,1:]=h.T;metric[1:,0]=h
 inv=metric.inv().applyfunc(s.factor);N=s.sqrt(1+hx*hx+hy*hy+hz*hz)
 save('gravitomagnetic_metric',{'g_cov':str(metric),'inverse':str(inv),'determinant':str(s.factor(metric.det())),'ADM_lapse':str(N),'ADM_shift':str(-h),
  'inverse_check':str((metric*inv-s.eye(4)).applyfunc(s.simplify)),
  'linearized_Einstein':'In Lorenz gauge, Box hbar_mu_nu=-2*kappa*T_mu_nu with the locked Einstein/Ricci convention. Stationary: Laplace hbar_0i=2*kappa*T_0i=-2*kappa*T^{0i}; h_0i=kappa/(2*pi) integral T^{0i}(xprime)/|x-xprime| d3xprime. Trace reversal does not change 0i.',
  'point_current_coefficient':'kappa P_i/(2*pi r)=4 (G_ind/c^4)*physical momentum-energy current normalization; physical units restored with B1 E0,P0.'})
 xx=s.symbols('tau x y z',real=True);eta=s.diag(1,-1,-1,-1);pert=s.zeros(4);hs=[s.Function('h'+str(j))(*xx[1:]) for j in range(3)]
 for j in range(3):pert[0,j+1]=pert[j+1,0]=hs[j]
 Gam=[[[sum(eta[a,l]*(s.diff(pert[l,c],xx[b])+s.diff(pert[l,b],xx[c])-s.diff(pert[b,c],xx[l]))/2 for l in range(4)) for c in range(4)] for b in range(4)] for a in range(4)]
 Ric=s.Matrix(4,4,lambda a,b:sum(s.diff(Gam[l][a][b],xx[l])-s.diff(Gam[l][a][l],xx[b]) for l in range(4)))
 divergence=sum(s.diff(hs[j],xx[j+1]) for j in range(3));expected0=[(sum(s.diff(hs[i],x,2) for x in xx[1:])-s.diff(divergence,xx[i+1]))/2 for i in range(3)]
 save('linearized_shift_Einstein',{'R0i_direct_from_Christoffels':[str(Ric[0,i+1]) for i in range(3)],'direct_minus_half_laplace_minus_gradient_divergence':[str(s.simplify(Ric[0,i+1]-expected0[i])) for i in range(3)],'Lorenz_condition':str(divergence)+' = 0'})
 n,b1,b2,b3,al=s.symbols('N b_x b_y b_z alpha',positive=True);gam=s.diag(b1*b1,b2*b2,b3*b3);vol=b1*b2*b3;beta=s.Matrix(s.symbols('beta_x beta_y beta_z',real=True));ud=s.symbols('u_dot',real=True);ug=s.Matrix(s.symbols('u_x u_y u_z',real=True));pu=s.symbols('p_u',real=True)
 L=vol*((ud-(beta.dot(ug)))**2/(2*n)-n*(ug.dot(gam.inv()*ug))/2);udsol=s.solve(s.diff(L,ud)-pu,ud)[0];H=s.factor((pu*ud-L).subs(ud,udsol));save('scalar_ADM_legendre',{'L_chi_kin_grad':str(L),'u_dot':str(udsol),'H_chi_kin_grad':str(H),'Hamilton_equation_residual':str(s.simplify(s.diff(H,pu)-udsol))})
 X,Y,Xd,Yd,pR,pI=s.symbols('X Y Xdot Ydot pR pI',real=True);Xg=s.Matrix(s.symbols('DX_x DX_y DX_z',real=True));Yg=s.Matrix(s.symbols('DY_x DY_y DY_z',real=True))
 Lp=vol/n*((Xd-beta.dot(Xg))**2+(Yd-beta.dot(Yg))**2)-n*vol*(Xg.dot(gam.inv()*Xg)+Yg.dot(gam.inv()*Yg));vels={Xd:n*pR/vol+beta.dot(Xg),Yd:n*pI/vol+beta.dot(Yg)};Hp=s.factor((2*pR*Xd+2*pI*Yd-Lp).subs(vels,simultaneous=True))
 save('complex_ADM_and_Noether',{'Phi':'X+iY; p=pR+i pI; real canonical momenta=(2pR,2pI)','L_Phi_kin_grad':str(Lp),'Hamiltonian':str(Hp),'Q_species_density':str(2*(Y*pR-X*pI)),'Hamilton_velocity_residuals':[str(s.simplify(s.diff(Hp,pR)/2-vels[Xd])),str(s.simplify(s.diff(Hp,pI)/2-vels[Yd]))],'spatial_covariant_parts':'D_i X=partial_i X-s A_i Y; D_i Y=partial_i Y+s A_i X'})
 Ed=s.Matrix(s.symbols('F_0x F_0y F_0z',real=True));Bxy,Bxz,Byz=s.symbols('F_xy F_xz F_yz',real=True);F=s.Matrix([[0,Bxy,Bxz],[-Bxy,0,Byz],[-Bxz,-Byz,0]]);Pi=s.Matrix(s.symbols('Pi_x Pi_y Pi_z',real=True));eshift=Ed+F*beta
 Lem=vol/(2*al*n)*(eshift.dot(gam.inv()*eshift))-n*vol/(2*al)*(Bxy**2/(b1*b1*b2*b2)+Bxz**2/(b1*b1*b3*b3)+Byz**2/(b2*b2*b3*b3));Esol=al*n/vol*gam*Pi-F*beta;Hem=s.factor((Pi.dot(Ed)-Lem).subs(dict(zip(Ed,Esol)),simultaneous=True));expected=al*n/(2*vol)*Pi.dot(gam*Pi)+n*vol/(2*al)*(Bxy**2/(b1*b1*b2*b2)+Bxz**2/(b1*b1*b3*b3)+Byz**2/(b2*b2*b3*b3))+beta.dot(F*Pi)
 save('Maxwell_ADM_legendre',{'L_EM':str(Lem),'F0_solution':str(Esol),'H_EM':str(Hem),'derived_minus_ADM_expression':str(s.simplify(Hem-expected)),
  'parent_Hamiltonian':'H = integral [N/sqrt(gamma)*(pu^2/2+sum|p_s|^2+alpha gamma_ij Pi^i Pi^j/2)+N sqrt(gamma)*(gamma^ij*(u_i u_j/2+sum(D_i psi_s)^*D_j psi_s)+V+F_ij F_kl gamma^ik gamma^jl/(4 alpha))+beta^i*(pu u_i+2 Re sum p_s^*D_i psi_s+Pi^j F_ij)] d3x.',
  'constraint':'div Pi=-2 sum_s s Im(psi_s^* p_s). The external static source-charge density, when present, is separately added and conserved.'})
 eps=s.symbols('h_plus',real=True);gammaTT=s.diag(1+eps,1-eps,1);detTT=s.factor(gammaTT.det());save('TT_exact_work',{'spatial_metric':str(gammaTT),'sqrt_gamma':str(s.sqrt(detTT)),
  'exact_identity':'dH/dtau=-1/2*hdot_plus*integral sqrt(gamma)*(T^{xx}-T^{yy}) d3x for unit lapse and zero shift.',
  'requested_bare_measure_scope':'The formula without sqrt(gamma) is exact for the densitized stress mathcalT^{ij}=sqrt(gamma) T^{ij}, or at leading weak-strain order. Both stress conventions must be labeled. No metric-volume factor is silently discarded.',
  'lattice_check':'Compute partial H_h/partial h_plus from all metric weights; compare integrated work to H(t)-H(0) with dt refinement. The response is to supplied spatially homogeneous TT strain, not a solved vacuum gravitational wave.'})
 m,q2,rho=s.symbols('m q2 rho',positive=True);r=rho+m+(m*m-q2)/(4*rho);A=1-2*m/r+q2/r**2;B2=(r/rho)**2;x=s.symbols('x');save('RN_isotropic_series',{'areal_radius':str(r),'g00_series':str(s.series(A.subs(rho,1/x),x,0,5)),'minus_gij_series':str(s.series(B2.subs(rho,1/x),x,0,5)),
  'radial_map_residual':str(s.simplify(s.diff(r,rho)**2/(A*(r/rho)**2)-1)),
  'normalization':'m=kappa*M_ADM/(8*pi), q2=kappa*alpha*Qnet^2/(32*pi^2); no new material parameter.'})
 rr,LL,EE=s.symbols('r L E',positive=True);AA=s.Function('A')(rr);FF=s.Function('F')(rr);Lc=rr**3*s.diff(AA,rr)/(2*AA-rr*s.diff(AA,rr));Ec=2*AA**2/(2*AA-rr*s.diff(AA,rr));save('geodesics',{'null_radial':'(dr/dlambda)^2=F*(E^2/A-L^2/r^2)','timelike_radial':'(dr/ds)^2=F*(E^2/A-1-L^2/r^2)','circular_L_squared':str(Lc),'circular_E_squared':str(Ec),'circular_extremum_residual':str(s.simplify(s.diff(AA*(1+LL**2/rr**2),rr).subs(LL**2,Lc))),
  'RN_Binet':'u_second+u=m/L^2+3*m*u^2-q2*u/L^2-2*q2*u^3',
  'charge_order_warning':'Neutral test-particle RN precession includes a leading q2/(m*p_orb) term as well as second-order terms. Fit a free polynomial in charge ratio q2/m^2 at each 1/p order rather than omitting this contribution.',
  'Shapiro_geometry':'State finite emitter/receiver coordinates and flat baseline explicitly. Fixed impact parameter and fixed endpoints define different delay coefficients; do not conflate them.'})
 # Exact local gauge-invariant shift subflow: the electric increment follows its Hamilton equation.
 ar,ai,br,bi,pr,pi,qr,qi,th,ka,kb=s.symbols('ar ai br bi pr pi qr qi theta ka kb',real=True);a=ar+s.I*ai;b=br+s.I*bi;p=pr+s.I*pi;q=qr+s.I*qi;U=s.exp(s.I*th);Hs=s.expand_complex(2*s.re(ka*s.conjugate(p)*U*b-kb*s.conjugate(q)*s.conjugate(U)*a));charge=-2*s.im(s.conjugate(a)*p)
 # For complex p, canonical real momenta are 2 Re p,2 Im p.
 dotcharge=sum(s.diff(charge,v)*s.diff(Hs,pv)/2-s.diff(charge,pv)*s.diff(Hs,v)/2 for v,pv in [(ar,pr),(ai,pi)])
 save('local_shift_Gauss_identity',{'edge_H':str(Hs),'charge_rate_plus_H_theta':str(s.simplify(dotcharge+s.diff(Hs,th))),
  'update_scope':'Updating the edge electric momentum by the exactly integrated endpoint charge change is this local Hamiltonian flow, not a constraint projection. The opposite endpoint changes by the negative amount.',
  'EM_shift_shear':'For one plaquette H=(a dot Pi)(b dot theta), with b its oriented curl and opposite-edge coefficients equal, b dot a=0. Exact theta += dt*a*(b dot theta); Pi -= dt*b*(a dot Pi). Incidence times b=0 preserves Gauss.'})
if __name__=='__main__':main()
