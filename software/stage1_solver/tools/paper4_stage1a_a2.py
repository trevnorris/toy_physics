#!/usr/bin/env python3
"""Classical A2 matrices, source stresses and local principal symbols from its parent."""
import argparse, hashlib, json
from pathlib import Path
import sympy as s


def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--input',type=Path,required=True); ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args(); cfg=json.loads(args.input.read_text()); out={}
    rho,lam,mu,ell,Ir,Kr,Kd,kc=s.symbols('rho_el lambda_el mu_el ell_lat I_rot K_rot K_div_theta kappa_c',positive=True)
    k,omega,z=s.symbols('k omega z',real=True)
    ua=s.Matrix(s.symbols('u_x u_y u_z',real=True)); ta=s.Matrix(s.symbols('theta_x theta_y theta_z',real=True))
    du=s.Matrix(s.symbols('ut_x ut_y ut_z',real=True)); dt=s.Matrix(s.symbols('thetat_x thetat_y thetat_z',real=True))
    # Real cosine displacement and sine rotation; the common period average is removed.
    G=s.zeros(3); G[:,2]=-k*ua; F=s.eye(3)-z*G; EA=(s.eye(3)-F.T*F)/2
    elastic=lam*s.trace(EA)**2/2+mu*s.trace(EA*EA)
    V=s.diff(elastic,z,2).subs(z,0)/2+mu*ell**2*k**4*ua.dot(ua)/2
    curlu=s.Matrix([G[2,1]-G[1,2],G[0,2]-G[2,0],G[1,0]-G[0,1]])
    V+=Kr*k**2*(ta[0]**2+ta[1]**2)/2+Kd*k**2*ta[2]**2/2+kc*(ta-curlu/2).dot(ta-curlu/2)/2
    M=s.hessian(rho*du.dot(du)/2+Ir*dt.dot(dt)/2,list(du)+list(dt))
    stiffness=s.hessian(V,list(ua)+list(ta)); w2=s.symbols('w2')
    block=stiffness.extract([0,4],[0,4])-w2*M.extract([0,4],[0,4])
    det=s.factor(block.det()); roots=s.solve(det,w2)
    out['modes']={'mass_matrix':str(M),'stiffness_matrix':str(stiffness),'transverse_block':str(block),
      'transverse_characteristic':str(det),'transverse_roots':[str(v) for v in roots],
      'transverse_small_k':[str(s.series(v,k,0,5)) for v in roots],
      'longitudinal_u_w2':str(stiffness[2,2]/M[2,2]),'longitudinal_theta_w2':str(stiffness[5,5]/M[5,5]),
      'transverse_static_schur':str(s.factor(stiffness[0,0]-stiffness[0,4]**2/stiffness[4,4]))}
    # Arbitrary strain direction in the supplied F, J, EA, matter and curl actions.
    G=s.Matrix(3,3,lambda i,j:s.Symbol(f'G{i}{j}',real=True)); F=s.eye(3)-z*G; J=F.det(); C=F.inv()*F.inv().T
    EA=(s.eye(3)-F.T*F)/2; p1,p2=s.symbols('p1 p2',real=True)
    B=F.T*F/J+p1*s.trace(EA)*s.eye(3)+p2*EA
    j1=s.diff(J,z).subs(z,0); c1=C.diff(z).subs(z,0).applyfunc(s.simplify); b1=B.diff(z).subs(z,0).applyfunc(s.simplify)
    rp,cp,om,eps,muem=s.symbols('rho_psi c_psi omega_psi eps_EM mu_EM',positive=True)
    psi,pt=s.symbols('psi psi_t',real=True); pg=s.Matrix(s.symbols('psi_x psi_y psi_z',real=True)); curl=s.Matrix(s.symbols('D_x D_y D_z',real=True))
    Lpsi1=rp*(j1*(pt**2-cp**2*pg.dot(pg)-om**2*psi**2)-cp**2*(pg.T*c1*pg)[0])/2
    Lw1=-(curl.T*b1*curl)[0]/(2*eps)
    Spsi=s.Matrix(3,3,lambda i,j:s.simplify(s.diff(Lpsi1,G[i,j])))
    Sw=s.Matrix(3,3,lambda i,j:s.simplify(s.diff(Lw1,G[i,j])))
    out['parent_linear_stresses']={'J_first':str(j1),'C_first':str(c1),'B_first':str(b1),'scalar_S':str(Spsi),'curl_S':str(Sw),
      'EL_force_Fourier':'-i k_j S_ij; obtained by varying S_ij partial_j u_i',
      'EL_force_real':str(-s.Matrix([sum(s.diff(s.Function(f'S{i}{j}')(*s.symbols('x y z')),s.symbols('x y z')[j]) for j in range(3)) for i in range(3)]))}
    # Gaussian moment integration: integrate each polynomial against exp(-r^2/a^2).
    x=s.Matrix(s.symbols('x y zz',real=True)); a,A,wp,Aw=s.symbols('a_p psi_amp omega_p W_amp',positive=True)
    def gauss(poly):
        ans=0
        for powers,coeff in s.Poly(s.expand(poly),list(x)).terms():
            product=coeff
            for n in powers:
                product*=0 if n%2 else a**(n+1)*s.gamma(s.Rational(n+1,2))
            ans+=product
        return s.simplify(ans)
    scalar_preps={}
    for name,average,frequency in [('oscillating',s.Rational(1,2),wp),('static',s.Integer(1),s.Integer(0))]:
        substitutions={psi**2:average*A**2,pt**2:average*A**2*frequency**2}
        # Substitute gradients before gaussian integration; all products carry the same envelope squared.
        S=Spsi.subs(dict(zip(pg,-x/a**2*psi))).subs(substitutions)
        Pint=S.applyfunc(gauss)
        scalar_preps[name]={'integrated_stress_P':str(Pint),'amplitude_squared_integral':str(gauss(average*A**2))}
    envelope=s.exp(-x.dot(x)/(2*a**2)); W=Aw*envelope*s.Matrix([-x[1],x[0],0])/a
    D=s.Matrix([sum(s.LeviCivita(i,j,l)*s.diff(W[l],x[j]) for j in range(3) for l in range(3)) for i in range(3)])
    dpoly=D.applyfunc(lambda v:s.simplify(v/envelope))
    DD=s.Matrix(3,3,lambda i,j:gauss(dpoly[i]*dpoly[j])); Pw=Sw.subs(dict(zip(curl,dpoly))).applyfunc(gauss)
    out['gaussian_sources']={'scalar':scalar_preps,'curl_packet':str(D),'integrated_DiDj':str(DD),'curl_integrated_stress_P':str(Pw)}
    # Invert the long-wavelength elastic matrix and Fourier transform its two Green kernels.
    q=s.Matrix(s.symbols('q_x q_y q_z',real=True)); q2=q.dot(q); K0=mu*q2*s.eye(3)+(lam+mu)*q*q.T
    Kinv=K0.inv().applyfunc(s.factor); rr=s.sqrt(x.dot(x)); L=lam+2*mu
    # Inverse transforms of q^-2 and q^-4 fix the decaying infinite-space Green function.
    green=s.eye(3)/(4*s.pi*mu*rr)+(1/mu-1/L)*s.hessian(-rr/(8*s.pi),list(x))
    Pper,Ppar,Ps=s.symbols('P_perp P_parallel P_s',real=True); P=s.diag(Pper,Pper,Ppar)
    disp=s.Matrix([-sum(P[b,c]*s.diff(green[i,b],x[c]) for b in range(3) for c in range(3)) for i in range(3)])
    strain=s.Matrix(3,3,lambda i,j:s.simplify((s.diff(disp[i],x[j])+s.diff(disp[j],x[i]))/2))
    interaction=s.simplify(sum(P[i,j]*P[b,c]*s.diff(green[i,b],x[j],x[c]) for i in range(3) for j in range(3) for b in range(3) for c in range(3)))
    R=s.symbols('R',positive=True)
    Uaxis=s.factor(interaction.subs({x[0]:0,x[1]:0,x[2]:R})); Uequ=s.factor(interaction.subs({x[0]:R,x[1]:0,x[2]:0}))
    Uiso=s.simplify(interaction.subs({Pper:Ps,Ppar:Ps}))
    out['far_static']={'K0_inverse':str(Kinv),'Kelvin_Green':str(green),'axisymmetric_u':str(disp.applyfunc(s.simplify)),
      'axisymmetric_strain':str(strain),'pair_U_axis':str(Uaxis),'pair_U_equator':str(Uequ),'isotropic_pair_U_outside_support':str(Uiso),
      'scalar_u':str(disp.subs({Pper:Ps,Ppar:Ps}).applyfunc(s.simplify)),
      'scalar_strain':str(strain.subs({Pper:Ps,Ppar:Ps}).applyfunc(s.simplify)),
      'curl_U_axis':str(s.factor(Uaxis.subs({Pper:Pw[0,0],Ppar:Pw[2,2]}))),
      'curl_U_equator':str(s.factor(Uequ.subs({Pper:Pw[0,0],Ppar:Pw[2,2]})))}
    # Exact homogeneous diagonal strain, then linearize; rotate any symmetric strain into its eigenbasis.
    ex,ey,ez=s.symbols('e_x e_y e_z',real=True); Fe=s.diag(1-z*ex,1-z*ey,1-z*ez); Je=Fe.det(); Ce=Fe.inv()*Fe.inv().T
    Ee=(s.eye(3)-Fe.T*Fe)/2; Te=muem*Je*Ce; Be=(Fe.T*Fe/Je+p1*s.trace(Ee)*s.eye(3)+p2*Ee)/eps
    cross=s.Matrix([[0,-k,0],[k,0,0],[0,0,0]]); waveK=cross.T*Be*cross
    speedx=s.factor(waveK[0,0]/Te[0,0]/k**2); speedy=s.factor(waveK[1,1]/Te[1,1]/k**2)
    vx=s.simplify(s.diff(speedx,z).subs(z,0)*eps*muem); vy=s.simplify(s.diff(speedy,z).subs(z,0)*eps*muem)
    pvar=s.Matrix([pt,*pg]); vel=s.Matrix(s.symbols('v_x v_y v_z',real=True))
    scalar_local=rp*Je*((pt+vel.dot(pg))**2-cp**2*(pg.T*Ce*pg)[0]-om**2*psi**2)/2
    principal=s.hessian(scalar_local,list(pvar))/(rp*Je)
    out['propagation']={'scalar_principal_normalized':str(principal),'W_kinetic_matrix':str(Te),'W_spatial_matrix':str(waveK),
      'W_x_speed_squared':str(speedx),'W_y_speed_squared':str(speedy),'W_fractional_c2_linear_x':str(vx),'W_fractional_c2_linear_y':str(vy),
      'birefringent_c2_difference_linear':str(s.simplify(vx-vy)),
      'scalar_rest_frequency_squared':str(s.simplify(-s.diff(scalar_local,psi,2)/s.diff(scalar_local,pt,2))),
      'scalar_c2_linear_z':str(s.diff(Ce[2,2],z).subs(z,0)),
      'W_isotropic_fractional_speed_coefficient':str(s.simplify(vx.subs({ex:1,ey:1,ez:1})/2)),
      'W_longitudinal_spatial_eigenvalue':str(waveK[2,2]),'W_longitudinal_time_coefficient':str(Te[2,2])}
    out['zero_background_variations']={'elastic_first_jet':str(s.diff(elastic,z).subs(z,0)),'cosserat_at_zero':str(s.Matrix([s.diff(V,v) for v in list(ua)+list(ta)]).subs(dict.fromkeys(list(ua)+list(ta),0))),
      'matter_at_zero':'Every supplied matter term is quadratic in its matter field; zero matter and constant zero strain make its EL terms zero.'}
    out['base_commit']=cfg['base_commit']; out['source_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(); out['sympy']=s.__version__
    args.output.write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,sort_keys=True),flush=True)


if __name__=='__main__': main()
