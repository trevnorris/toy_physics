#!/usr/bin/env python3
"""Literal covariant Path B action, locked MTW sign, scaling and axisymmetric Hamiltonian."""
import argparse,json,resource
from pathlib import Path
import sympy as s

def encode(x):
    if isinstance(x,s.MatrixBase):return encode(x.tolist())
    if isinstance(x,s.Basic):return str(x)
    if isinstance(x,dict):return {str(k):encode(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)):return [encode(v) for v in x]
    return x

def geometry(g,coords):
    n=len(coords);iv=g.inv();Gamma={}
    for i in range(n):
        for j in range(n):
            for k in range(n):
                v=s.simplify(sum(iv[i,l]*(s.diff(g[l,j],coords[k])+s.diff(g[l,k],coords[j])-s.diff(g[j,k],coords[l])) for l in range(n))/2)
                if v!=0:Gamma[i,j,k]=v
    C=lambda i,j,k:Gamma.get((i,j,k),s.S.Zero)
    Ric=s.Matrix(n,n,lambda i,j:s.simplify(sum(s.diff(C(k,i,j),coords[k])-s.diff(C(k,i,k),coords[j])+sum(C(k,k,l)*C(l,i,j)-C(k,j,l)*C(l,i,k) for l in range(n)) for k in range(n))))
    R=s.simplify(s.trace(iv*Ric));return Ric,R,s.simplify(iv*Ric-s.eye(n)*R/2)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',required=True,type=Path);ap.add_argument('--output',required=True,type=Path);ar=ap.parse_args();cfg=json.loads(ar.input.read_text());out={'base_commit':cfg['base_commit']}
    def emit(key,val):
        out[key]=encode(val);out['process_hwm_bytes']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024
        ar.output.parent.mkdir(parents=True,exist_ok=True);ar.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({key:out[key]},sort_keys=True),flush=True)
    M,L,T,Q=[s.eye(4)[:,i] for i in range(4)];zero=s.zeros(4,1);c=L-T;hb=M+2*L-T;chi=M/2+L/2-T;m=-L;G=3*L-M-2*T;mu0=M+L-2*Q
    dims={}
    for name,val,target in [('EH_density',4*c-G-2*L,M-L-2*T),('EH_action',4*c-G-2*L+T+3*L,hb),('kappa',G+2*chi-4*c,zero),('E0',2*chi-m,M+2*L-2*T),('momentum_scale',2*chi-m-c,M+L-T),('beta',2*chi-hb-c-2*m,zero),('alpha',mu0+2*Q+2*chi-2*hb-2*m,zero),('RN_mass_term',G+(M+2*L-2*T)-4*c-L,zero),('RN_charge_term',G+mu0+2*Q-2*c-2*L,zero),('surface_tension',2*chi+m,M-2*T),('g_dimensional',-L,-L)]:dims[name]={'actual':val,'target':target,'residual':val-target}
    emit('dimensions',{'basis':['M','L','T','Q'],'rows':dims,'Ephys':'E0*Ehat','Pphys':'E0/c*Phat','Qphys_number':'beta*Qhat','physical_first_law':'dE = sum hbar omega_s dQ_s'})
    t,r,th,ph=s.symbols('tau r theta phi',real=True);nu=s.Function('nu')(r);la=s.Function('lam')(r)
    g=s.diag(s.exp(2*nu),-s.exp(2*la),-r*r,-r*r*s.sin(th)**2)
    Ric,R,Ein=geometry(g,[t,r,th,ph]);kap,al,eta=s.symbols('kappa alpha eta',positive=True)
    u,fp,fm,a=[s.Function(n)(r) for n in ['u','fp','fm','a']];wp,wm=s.symbols('wp wm',real=True)
    grad=s.diff(u,r)**2/2+s.diff(fp,r)**2+s.diff(fm,r)**2
    kin=(wp-a)**2*fp**2+(wm+a)**2*fm**2;V=(u*u-1)**2/(8*eta**2)+u*u*(fp*fp+fm*fm)
    em=s.exp(-2*nu-2*la)*s.diff(a,r)**2/(2*al)
    density=s.exp(-2*nu)*kin-s.exp(-2*la)*grad-V+em
    rho=s.exp(-2*nu)*kin+s.exp(-2*la)*grad+V+em
    pr=s.exp(-2*nu)*kin+s.exp(-2*la)*grad-V-em
    pt=s.exp(-2*nu)*kin-s.exp(-2*la)*grad-V+em
    radial=s.exp(nu+la)*r*r*(-R/(2*kap)+density)
    def EL(q):return s.simplify(s.diff(radial,q)-s.diff(s.diff(radial,s.diff(q,r)),r)+s.diff(s.diff(radial,s.diff(q,r,2)),r,2))
    enu=EL(nu);ela=EL(la)
    emit('geometry_and_EH_sign',{'Ricci_MTW':Ric,'R_MTW':R,'Einstein_mixed':Ein,
        'EH_lagrangian':'-R_MTW/(2*kappa)','EH_variation_convention':'delta S_m=+1/2 integral sqrt(-g) T_munu delta g^munu',
        'nu_EL_residual':s.simplify(enu/(r*r*s.exp(nu+la))-(Ein[0,0]/kap-rho)),
        'lambda_EL_residual':s.simplify(ela/(r*r*s.exp(nu+la))-(Ein[1,1]/kap+pr)),
        'rho':rho,'p_r':pr,'p_t':pt,'rho_plus_spatial_trace':s.simplify(rho+pr+2*pt),
        'literal_radial_matter_EL':{str(q):s.simplify(EL(q)/(r*r*s.exp(nu+la))) for q in [u,fp,fm,a]}})
    mass=s.Function('mhat')(r);F=1-kap*mass/(4*s.pi*r)
    subs={la:-s.log(F)/2,s.diff(la,r):-s.diff(F,r)/(2*F)}
    e00=s.simplify(Ein[0,0].subs(subs,simultaneous=True));err=s.simplify(Ein[1,1].subs(subs,simultaneous=True))
    rr,pp=s.symbols('rho p_r');nusol=s.solve(err+kap*pp,s.diff(nu,r))[0]
    emit('Einstein_constraints',{'G0_0_in_mass_variable':e00,'mass_equation_solution':s.solve(e00-kap*rr,s.diff(mass,r)),
        'nu_prime_solution':nusol,'lambda_prime':-s.diff(F,r)/(2*F),
        'Qhat_radial_density':['8*pi*r^2*exp(lambda-nu)*(wp-a)*fp^2','8*pi*r^2*exp(lambda-nu)*(wm+a)*fm^2'],
        'Gauss_flux':'Qhat_net = -4*pi*r^2*exp(-nu-lambda)*a_prime/alpha',
        'Komar_surface':'(8*pi/kappa)*r^2*exp(nu-lambda)*nu_prime',
        'Komar_volume':'4*pi integral r^2 exp(nu+lambda) (rho+p_r+2p_t) dr',
        'first_law':'d M_ADM = wp_infinity dQhat_plus + wm_infinity dQhat_minus at fixed kappa, alpha, eta; lapse_infinity=1 and a_infinity=0'})
    MM,qq=s.symbols('M_ADM Qhat_net',real=True);D=al*qq**2/(8*s.pi);C=al*qq/(4*s.pi)
    Frn=1-kap*MM/(4*s.pi*r)+kap*D/(4*s.pi*r*r)
    substitution={nu:s.log(Frn)/2,la:-s.log(Frn)/2}
    for j in [1,2]:substitution[s.diff(nu,r,j)]=s.diff(s.log(Frn)/2,r,j);substitution[s.diff(la,r,j)]=-s.diff(s.log(Frn)/2,r,j)
    Ern=s.simplify(Ein.subs(substitution,simultaneous=True));ern=C*C/(2*al*r**4)
    kom=s.simplify(8*s.pi*r*r*Frn*s.diff(s.log(Frn)/2,r)/kap)
    emit('RN_exterior',{'F_RN':Frn,'a_RN':C/r,'mhat_RN':MM-D/r,'Einstein_minus_kappa_T':s.simplify(Ern-kap*s.diag(ern,ern,-ern,-ern)),
        'Maxwell_flux_derivative':s.diff(r*r*s.diff(C/r,r),r),'mass_tail':D/r,'Komar_surface':kom,'Komar_tail':s.simplify(MM-kom),
        'mass_ODE_residual':s.simplify(s.diff(MM-D/r,r)-4*s.pi*r*r*ern)})
    A,B,U,v=s.symbols('A B U v',positive=True);gam=1/s.sqrt(1-v*v);ep,pr0,pt0,ct=s.symbols('epsilon p_r p_t cos_theta',real=True)
    stress=s.zeros(4);stress[0,0]=ep;stress[1,1]=pt0;stress[2,2]=pt0;stress[3,3]=pt0+(pr0-pt0)*ct*ct
    boost=s.eye(4);boost[0,0]=gam;boost[3,3]=gam;boost[0,3]=gam*v;boost[3,0]=gam*v
    Tb=s.simplify(boost*stress*boost.T)
    Ex,Ez=s.symbols('Eperp Eparallel',real=True);Frest=s.Matrix([[0,Ex,0,Ez],[-Ex,0,0,0],[0,0,0,0],[-Ez,0,0,0]])
    inverse=boost.inv();Flab=s.simplify(inverse.T*Frest*inverse)
    emit('boost',{'Lorentz_matrix':boost,'T00_boost':Tb[0,0],'T0z_boost':Tb[0,3],'lab_equal_time_jacobian':1/gam,
        'solid_angle_mean_Tzz':s.integrate(stress[3,3],(ct,-1,1))/2,'boosted_F_covariant':Flab,
        'Bphi_minus_v_Erho':s.simplify(-Flab[3,1]-v*Flab[0,1]),
        'physical_field_conversion':'E_phys=c*F_0i; B_phys=-curl(A_cov); hence B_phys=(velocity/c^2) cross E_phys',
        'electromagnetic_inertial_weight':s.simplify((ep+(pr0+2*pt0)/3).subs({pr0:-ep,pt0:ep})),
        'sector_inertial_integral':'P_sector/(gamma v)=E_sector+integral Tzz_sector; total trace cancels only after every sector and tail is included'})
    scalings={'E_coord':A,'omega_coord':A,'R_coord':1/B,'Qhat':s.S.One,'f_EM':s.S.One,'I_grad_coord':A,'I_pot_coord':A,'I_kin_coord':A,'I_E_coord':A,'a_coord':A,'sigma_coordinate':A*B**2,'c_local':A/B}
    paths={'GR_like':{A:s.exp(-U),B:s.exp(U)},'lapse_only':{A:s.exp(-U),B:1},'space_only':{A:1,B:s.exp(U)}}
    exponents={}
    for label,sub in paths.items():
        dlogc=s.diff(s.log((A/B).subs(sub)),U)
        exponents[label]={k:s.simplify(s.diff(s.log(expr.subs(sub)),U)/dlogc) for k,expr in scalings.items()}
    x=s.symbols('x',real=True);kink=s.tanh(x/(2*eta));kinkV=lambda val:(val*val-1)**2/(8*eta**2)
    z=s.symbols('z');kinktension=s.integrate((1-z*z)/(2*eta),(z,-1,1))
    emit('uniform_metric_scaling',{'fixed_charge_scalings':scalings,'proper_coordinates':'T=A*tau; R=B*r; a_coord(r)=A*a_rest(B*r)',
        'path_dependent_exponents':exponents,'no_unique_c_only_scaling':'A and B are independent. Exponents require specifying a path in (A,B).',
        'uniform_radial_equations':['Delta u=B^2*(u*(u^2-1)/(2eta^2)+2u*sum f^2)','Delta f_s=B^2*(u^2-(w_s-s*a)^2/A^2)*f_s','Delta a=-2alpha B^2*sum s*(w_s-s*a)*f_s^2'],
        'Qhat_density':'2 B^3/A (w_s-s*a) f_s^2','E_coord_tail':'(A/B)*alpha*Qhat_net^2/(8*pi*R_coord)',
        'kink_residual':s.simplify(s.diff(kink,x,2)-(z*(z*z-1)/(2*eta**2)).subs(z,kink)),
        'planar_reference_sigma_proper':kinktension,'sigma_dimensionful':'chi0^2*mPhi*2/(3eta); reference planar +/-chi0 wall, not an added soliton surface term'})
    rho=s.symbols('rho',positive=True);Az,Bz=s.symbols('A_z B_z',real=True);vel=s.symbols('velocity',real=True)
    uv,rv,iv,E1,E2,bb,gu,gr,gi,uu,f2=s.symbols('u_t R_t I_t F0rho F0z F_rhoz grad_u2 grad_R2 grad_I2 u absPhi2',real=True)
    aa=s.symbols('a0',real=True);Re,Im,charge=s.symbols('RePhi ImPhi charge',real=True)
    W=2*s.pi*rho
    Lax=W*(B**3/A*(uv**2/2+(rv-charge*aa*Im)**2+(iv+charge*aa*Re)**2)-A*B*(gu/2+gr+gi)-A*B**3*(kinkV(uu)+uu**2*f2)+B/(2*al*A)*(E1**2+E2**2)-A/(2*al*B)*bb**2)
    momenta={str(z):s.diff(Lax,z) for z in [uv,rv,iv,E1,E2]};H=s.expand(sum(s.diff(Lax,z)*z for z in [uv,rv,iv,E1,E2])-Lax)
    zacc=-A*Az/B**2+(2*Az/A-Bz/B)*vel**2
    emit('axisymmetric_parent',{'coordinate_density':Lax,'canonical_momenta':momenta,'Legendre_density_in_velocities':H,
        'Hamiltonian_in_canonical_fields':'H=integral dV [A/B^3*(p_chi^2/2+sum|p_s|^2)+A*B*(grad_chi^2/2+sum|D_i psi_s|^2)+A*B^3*V+alpha*A/(2B)*pi_i^2+A/(2alpha*B)*F_rhoz^2]',
        'Gauss':'(1/rho) partial_rho(rho*pi_rho)+partial_z(pi_z)=sum_s s*(-2 Im(psi_s^* p_s))',
        'scalar_PDE':'partial_tau(B^3/A D_tau psi_s) - (1/rho)D_rho(rho A B D_rho psi_s) - D_z(A B D_z psi_s) + A B^3 u^2 psi_s=0',
        'chi_PDE':'partial_tau(B^3/A u_tau) -(1/rho)partial_rho(rho A B u_rho)-partial_z(A B u_z)+A B^3*[u(u^2-1)/(2eta^2)+2u sum|psi|^2]=0',
        'Maxwell_PDE':'partial_mu(sqrt(-g)*F^munu)=alpha*sqrt(-g)*sum_s s*j_s^nu; temporal gauge a0=0 after initialization; pi_i=B/(alpha*A)*F0i',
        'geodesic_coordinate_acceleration':zacc,'at_rest_GR_like_origin':s.simplify(zacc.subs({A:1,B:1,Az:s.Symbol('g'),Bz:-s.Symbol('g'),vel:0})),
        'at_rest_lapse_only_origin':s.simplify(zacc.subs({A:1,B:1,Az:s.Symbol('g'),Bz:0,vel:0})),
        'translation_force_density':'-(A_prime/A)*H_density + (B_prime/B)*spatial_trace_density; flat rest integrated spatial trace vanishes only for total stress'})
    emit('completion',{'raw_before_guards':True,'physics_target_assertions':0})
if __name__=='__main__':main()
