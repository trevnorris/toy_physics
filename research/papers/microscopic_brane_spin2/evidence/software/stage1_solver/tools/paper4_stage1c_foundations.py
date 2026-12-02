#!/usr/bin/env python3
"""Dimensions, actual matter-parent variations, source identities and probe cones."""
import argparse,json
from pathlib import Path
import sympy as s
from paper4_stage1c_parent import sym,PAIRS
from paper4_stage1c_tensor import encode

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args();cfg=json.loads(args.input.read_text());out={'base_commit':cfg['base_commit']}
    def emit():args.output.write_text(json.dumps(encode(out),indent=2)+'\n');print(json.dumps(encode(out)),flush=True)
    # Multiplication adds M,L,T,Q exponent vectors; inverse metrics are dimensionless.
    zero=s.zeros(4,1);dim=lambda *v:s.Matrix(v);energy=dim(1,-1,-2,0)
    d={'Aij':zero,'phi_g':dim(0,2,-1,0),'chi':dim(0,2,0,0),'dt':dim(0,0,-1,0),'dx':dim(0,-1,0,0),
       'rho_E':dim(1,-1,0,0),'KB':dim(1,1,-2,0),'KR':dim(1,3,-2,0),'kappa_g':dim(0,0,-1,0),'rho_src':dim(1,-3,0,0),'Jij':dim(1,-1,-1,0),
       'hij':zero,'N':dim(0,1,-1,0),'n':zero,'M2':dim(1,-1,0,0),'speed':dim(0,1,-1,0),'UV':dim(0,-1,0,0),
       'calE':energy,'j':dim(1,-2,-1,0),'Tij':energy,'m':dim(1,0,0,0),'rho_psi':dim(1,-1,0,0),'psi':zero,'omega_psi':dim(0,0,-1,0),
       'A0':dim(1,2,-2,-1),'Ai':dim(1,1,-1,-1),'mu0':dim(1,1,0,-2),'Lambda_vac':energy}
    E=d['dt'];B=d['dx'];R=2*d['dx'];K=d['dt'];EE=d['A0']+d['dx'];BB=d['Ai']+d['dx']
    terms={'C1_E2':d['rho_E']+2*E,'C1_traceE2':d['rho_E']+2*E,'C1_Bij2':d['KB']+2*B,'C1_BijBji':d['KB']+2*B,
        'C1_R2':d['KR']+2*R,'C1_Ric2':d['KR']+2*R,'C1_rho_phi':d['kappa_g']+d['rho_src']+d['phi_g'],'C1_JA':d['kappa_g']+d['Jij'],
        'C2_Kij2':d['M2']+2*K,'C2_Ktrace2':d['M2']+2*K,'C2_VEH':d['M2']+2*d['speed']+2*d['dx'],
        'C2_nR':d['M2']+2*d['speed']+R,'C2_gradn2':d['M2']+2*d['speed']+2*d['dx'],
        'C2_R2':d['M2']+2*d['speed']-2*d['UV']+2*R,'C2_Ric2':d['M2']+2*d['speed']-2*d['UV']+2*R,
        'C2_En':d['calE'],'C2_jN':d['j']+d['N'],'C2_Th':d['Tij'],'pp':d['m']+2*d['speed'],
        'psi_time':d['rho_psi']+2*d['dt'],'psi_space':d['rho_psi']+2*d['speed']+2*d['dx'],'psi_rest':d['rho_psi']+2*d['omega_psi'],
        'EM_E2':-d['mu0']-2*d['speed']+2*EE,'EM_B2':-d['mu0']+2*BB,'vac':d['Lambda_vac']}
    out['dimensions']={'basis':['M','L','T','Q'],'registry':d,'term_dimensions':terms,'residuals':{a:v-energy for a,v in terms.items()},
       'kinematic_residuals':{'E_subtraction':d['dt']-(2*d['dx']+d['phi_g']),'N_cross_B_vs_E':d['N']+BB-EE,'electric_time_vs_space':d['Ai']+d['dt']-EE}};emit()
    t,x,y,z=s.symbols('t x y z',real=True);coords=[x,y,z]
    rho=s.Function('rho_src')(t,x,y,z);J=sym([s.Function('J'+str(i))(t,x,y,z) for i in range(6)])
    chi=s.Function('chi')(t,x,y,z);kap=s.symbols('kappa_g',real=True)
    source_variation=-kap*rho*s.diff(chi,t)+kap*sum(J[i,j]*s.diff(chi,coords[i],coords[j]) for i in range(3) for j in range(3))
    # Euler derivative in the gauge parameter automatically performs integrations by parts.
    source_identity=-s.diff(s.diff(source_variation,s.diff(chi,t)),t)
    for i in range(3):
        for j in range(i,3):source_identity+=s.diff(s.diff(source_variation,s.diff(chi,coords[i],coords[j])),coords[i],coords[j])
    xi=[s.Function('xi'+str(i))(t,x,y,z) for i in range(3)];jj=s.Matrix([s.Function('j'+str(i))(t,x,y,z) for i in range(3)]);TT=sym([s.Function('T'+str(i))(t,x,y,z) for i in range(6)])
    var2=sum(jj[i]*s.diff(xi[i],t) for i in range(3))+sum(TT[i,j]*s.diff(xi[i],coords[j]) for i in range(3) for j in range(3))
    identities=[-s.diff(s.diff(var2,s.diff(xi[i],t)),t)-sum(s.diff(s.diff(var2,s.diff(xi[i],v)),v) for v in coords) for i in range(3)]
    out['source_gauge_variations']={'C1_variation':source_variation,'C1_Euler_chi':s.expand(source_identity),'C2_Euler_xi':identities};emit()
    # Differentiate each exact ADM parent, one independent geometric component at a time.
    a=s.symbols('amplitude',real=True);m,cm,cp,cg,rp,om,mu=s.symbols('m c_m c_psi c_gamma rho_psi omega_psi mu_0',positive=True)
    vel=s.Matrix(s.symbols('wx wy wz',real=True));ps,pt=s.symbols('psi psi_t',real=True);pg=s.Matrix(s.symbols('psi_x psi_y psi_z',real=True))
    ef=s.Matrix(s.symbols('Ex Ey Ez',real=True));bf=s.Matrix(s.symbols('Bx By Bz',real=True));F=s.Matrix(3,3,lambda i,j:sum(s.LeviCivita(i,j,k)*bf[k] for k in range(3)))
    vac=s.symbols('Lambda_vac',real=True)
    def matter(h,Ncov,n):
        g=s.eye(3)+h;iv=g.inv();N=iv*Ncov;lapse=1+n;root=s.sqrt(g.det())
        pp=-m*cm**2*s.sqrt(lapse**2-((vel+N).T*g*(vel+N))[0]/cm**2)
        psi=rp*lapse*root*((pt-N.dot(pg))**2/lapse**2-cp**2*(pg.T*iv*pg)[0]-om**2*ps**2)/2
        el=ef-N.cross(bf)
        ff=sum(iv[i,k]*iv[j,l]*F[i,j]*F[k,l] for i in range(3) for j in range(3) for k in range(3) for l in range(3))
        em=lapse*root*((el.T*iv*el)[0]/(cg**2*lapse**2)-ff/2)/(2*mu)
        return {'pp':pp,'psi':psi,'EM':em,'vac':-vac*lapse*root}
    couplings={n:[] for n in ['pp','psi','EM','vac']}
    for idx in range(10):
        h=sym([a if i==idx else 0 for i in range(6)]);Nv=s.Matrix([a if i+6==idx else 0 for i in range(3)]);n=a if idx==9 else 0
        for name,L in matter(h,Nv,n).items():couplings[name].append(s.simplify(s.diff(L,a).subs(a,0)))
    flat=matter(s.zeros(3),s.zeros(3,1),0);sources={}
    for name,cc in couplings.items():
        T=sym([2*cc[i] if i<3 else cc[i] for i in range(6)])
        sources[name]={'energy':-cc[9],'momentum':s.Matrix(cc[6:9]),'stress':T}
    out['matter_parent_derivatives']={'flat':flat,'linear_coefficients_order':'xx yy zz xy xz yz Nx Ny Nz n','coefficients':couplings,'sources':sources};emit()
    # Direct Noether check from arbitrary scalar jets, not an assumed stress tensor.
    psi=s.Function('psi')(t,x,y,z);sub={ps:psi,pt:s.diff(psi,t),**{pg[i]:s.diff(psi,coords[i]) for i in range(3)}}
    lp=flat['psi'].subs(sub);euler=s.diff(lp,psi)-s.diff(s.diff(lp,s.diff(psi,t)),t)-sum(s.diff(s.diff(lp,s.diff(psi,v)),v) for v in coords)
    j=sources['psi']['momentum'].subs(sub);T=sources['psi']['stress'].subs(sub);energypsi=sources['psi']['energy'].subs(sub)
    scalar_noether=[s.simplify(s.diff(j[i],t)+sum(s.diff(T[i,l],coords[l]) for l in range(3))-euler*s.diff(psi,coords[i])) for i in range(3)]
    scalar_energy=s.simplify(s.diff(energypsi,t)+cp**2*sum(s.diff(j[i],coords[i]) for i in range(3))+euler*s.diff(psi,t))
    # EM check uses potentials, so the Bianchi identity is exact before imposing Maxwell EOM.
    A0=s.Function('A0')(t,x,y,z);Avec=s.Matrix([s.Function('A'+str(i))(t,x,y,z) for i in range(3)])
    E=s.Matrix([-s.diff(A0,coords[i])-s.diff(Avec[i],t) for i in range(3)])
    B=s.Matrix([sum(s.LeviCivita(i,l,m)*s.diff(Avec[m],coords[l]) for l in range(3) for m in range(3)) for i in range(3)])
    emsub={**dict(zip(ef,E)),**dict(zip(bf,B))};je=sources['EM']['momentum'].subs(emsub);Te=sources['EM']['stress'].subs(emsub)
    rhom=sum(s.diff(E[i],coords[i]) for i in range(3))/(mu*cg**2)
    Jm=s.Matrix([sum(s.LeviCivita(i,l,m)*s.diff(B[m],coords[l]) for l in range(3) for m in range(3))/mu-s.diff(E[i],t)/(mu*cg**2) for i in range(3)])
    emres=[s.simplify(s.expand(s.diff(je[i],t)+sum(s.diff(Te[i,l],coords[l]) for l in range(3))+rhom*E[i]+Jm.cross(B)[i])) for i in range(3)]
    out['Noether_checks']={'scalar_spatial_residual':scalar_noether,'scalar_energy_residual':scalar_energy,'scalar_Euler':euler,'EM_momentum_residual_using_Maxwell_Euler':emres,
       'particle_momentum_conservation':'For a free worldline, parent-derived j=m gamma w delta and T=m gamma ww delta satisfy d_t j+d_j T=0; acceleration supplies m d_t(gamma w) delta.'};emit()
    # Explicit on-shell free scalar and EM waves against C1's different identity.
    kval,freq,c=s.symbols('k_wave omega_wave c',positive=True)
    pw=s.cos(kval*z-freq*t)
    ein=energypsi.subs(psi,pw).doit();tin=T.subs(psi,pw).doit()
    violation=s.diff(ein/c**2,t)+sum(s.diff(tin[i,j]/kap,coords[i],coords[j]) for i in range(3) for j in range(3))
    violation=s.trigsimp(s.expand(violation).subs(freq**2,cp**2*kval**2+om**2))
    amp=s.symbols('A_wave',real=True);plane={ef[0]:amp*s.cos(kval*z-freq*t),ef[1]:0,ef[2]:0,bf[0]:0,bf[1]:amp*s.cos(kval*z-freq*t)/cg,bf[2]:0}
    ev=sources['EM']['energy'].subs(plane);tv=sources['EM']['stress'].subs(plane)
    evio=s.trigsimp((s.diff(ev/c**2,t)+s.diff(tv[2,2]/kap,z,2)).subs(freq,cg*kval))
    out['C1_stress_source_test']={'mapping':'rho_src=calE/c^2, J_ij=T_ij/kappa_g (dimensions match); ordinary conservation is not rank-2 continuity.',
       'scalar_wave_violation':violation,'EM_wave_violation':evio,
       'invariant_strength_coupling':'Local couplings built from E,B,Ric,R are gauge invariant without a charged-source identity; they are derivative/multipolar couplings, not an independently supplied universal monopole.'};emit()
    # Uniform isotropic probe dispersion from the exact matter parent, rather than a metric guess.
    h,n,Nx,Ny,Nz=s.symbols('h_iso n Nx Ny Nz',real=True);wv=s.Matrix([Nx,Ny,Nz]);kk=s.Matrix(s.symbols('kx ky kz',real=True));omega=s.symbols('omega',real=True)
    liso=matter(h*s.eye(3),wv,n)
    sdisp=s.factor(2*liso['psi'].subs({ps:1,pt:-omega,**{pg[i]:kk[i] for i in range(3)}})/rp/((1+n)*(1+h)**s.Rational(3,2)))
    out['probes']={'scalar_characteristic_polynomial':sdisp,'scalar_k0_frequency':s.solve(sdisp.subs({q:0 for q in kk}),omega),
       'isotropic_EM_electric_coefficient':s.diff(liso['EM'],ef[0],2).subs({Nx:0,Ny:0,Nz:0}),
       'isotropic_EM_magnetic_coefficient':-s.diff(liso['EM'],bf[0],2).subs({Nx:0,Ny:0,Nz:0}),
       'vacuum_linear_tadpoles':couplings['vac'],'zero_source_flat_stationarity':'All fixed gravitational terms are quadratic and have vanishing first derivative at zero fields.'}
    out['probe_shift_and_spatial_metric']={'psi_time_derivative_coeff':s.diff(flat['psi'],pt,2),
        'psi_common_symbol_condition':'c_psi=c_gamma; spatial diffeomorphisms alone do not lock c_2, c_m, c_psi or c_gamma.',
        'time_reparam_source_identity':'d_t calE + c_ref^2 div j=0; scalar/EM energy equations instead use their own squared speed.'}
    emit()

if __name__=='__main__':main()
