#!/usr/bin/env python3
"""Author-written symbolic identity checks of stipulated laws, not a review.
Independent SymPy construction; no numerical model, solvers or frozen states.
Raw expressions and differences are emitted before validity/status reporting.
"""
import argparse,json,hashlib
from pathlib import Path
import sympy as s
def main():
 p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();cfg=json.loads(a.input.read_text());rows=[]
 def ck(name,lhs,rhs=0):
  l=s.simplify(lhs);r=s.sympify(rhs);d=s.factor(s.simplify(l-r));v=dict(name=name,computed=str(l),comparison=str(r),residual=str(d));print(json.dumps(v),flush=True);v['identity_holds']=d==0;rows.append(v)
 def vec(name,lhs,rhs):
  for i in range(len(lhs)):ck(name+'_'+str(i),lhs[i],rhs[i])
 x,y,z,t=s.symbols('x y z t',real=True);xyz=[x,y,z];b,ep=s.symbols('b ep',positive=True)
 W=s.Matrix([s.Function('W'+str(i))(x,y,z,t) for i in range(3)]);Dstr=s.Matrix([s.Function('D'+str(i))(x,y,z,t) for i in range(3)])
 curl=lambda v:s.Matrix([s.diff(v[2],y)-s.diff(v[1],z),s.diff(v[0],z)-s.diff(v[2],x),s.diff(v[1],x)-s.diff(v[0],y)])
 div=lambda v:sum(s.diff(v[i],xyz[i]) for i in range(3))
 D=curl(W)+Dstr;H=W.diff(t);B=b*H;E=D/ep;L=b*H.dot(H)/2-D.dot(D)/(2*ep)
 EL=s.Matrix([s.diff(s.diff(L,s.diff(W[i],t)),t)+sum(s.diff(s.diff(L,s.diff(W[i],v)),v) for v in xyz)-s.diff(L,W[i]) for i in range(3)])
 vec('dual_EL',EL,B.diff(t)+curl(E));vec('Ampere_identity',curl(H),-Dstr.diff(t)+D.diff(t));ck('electric_Gauss',div(D),div(Dstr));ck('continuity',s.diff(div(Dstr),t)+div(-Dstr.diff(t)));ck('magnetic_constraint_preservation',div(-curl(E)))
 q=s.symbols('q',real=True);rho=s.Function('f')(x,y,z,t);v=s.Matrix(s.symbols('v0:3'));xi=s.Matrix([s.Function('xi'+str(i))(t) for i in range(3)])
 drho=-sum(xi[i]*s.diff(rho,xyz[i]) for i in range(3));dj=q*(rho*xi.diff(t)+v*drho);rhs=q*(rho*xi).diff(t)+curl(q*rho*xi.cross(v));res=(dj-rhs).subs(s.diff(rho,t),-sum(v[i]*s.diff(rho,xyz[i]) for i in range(3)));vec('worldline_current',res,s.zeros(3,1))
 u=s.symbols('u',real=True);g=s.Function('history_integrand');hist=s.Integral(g(u),(u,0,t));ck('history_FTC',s.diff(hist,t),g(t))
 ee=s.Matrix(s.symbols('E0:3'));bb=s.Matrix(s.symbols('B0:3'));bf=s.Matrix(s.symbols('Bf0:3'));eta=s.Matrix(s.symbols('eta0:3'));ck('endpoint_triple_product',bf.dot(eta.cross(v)),eta.dot(v.cross(bf)));vec('endpoint_completed_force',q*(ee+v.cross(bb-bf))+q*v.cross(bf),q*(ee+v.cross(bb)))
 lam=s.Matrix([s.Function('lambda'+str(i))(x,y,z,t) for i in range(3)]);ck('relabel_D_invariant',sum((curl(W-lam)+Dstr+curl(lam)-D)[i]**2 for i in range(3)))
 vec('relabel_B_change',b*(W-lam).diff(t)-B,-b*lam.diff(t));vec('relabel_current_change',-(Dstr+curl(lam)).diff(t)+Dstr.diff(t),-curl(lam.diff(t)))
 wd=s.Matrix(s.symbols('wd0:3'));ld=s.Matrix(s.symbols('ld0:3'));change=s.expand(b*((wd-ld).dot(wd-ld)-wd.dot(wd))/2);ck('relabel_delta_L',change,-b*wd.dot(ld)+b*ld.dot(ld)/2);ck('time_independent_residual',change.subs(dict.fromkeys(ld,0)))
 # General rectangular spring map, no symmetric-offset premise.
 Sm=s.Matrix(2,3,s.symbols('s0:6'));zz=s.Matrix(s.symbols('z0:3'));oo=s.Matrix(s.symbols('o0:2'));K=s.symbols('K',positive=True);ck('null_orthogonality_pairing',(zz.T*Sm.T*oo)[0],(Sm*zz).dot(oo));null=Sm.row(0).cross(Sm.row(1)).T;ck('null_forcing',null.dot(K*Sm.T*oo))
 xx=s.Matrix(s.symbols('a0:3'));vv=s.Matrix(s.symbols('aDot0:3'));od=s.Matrix(s.symbols('oDot0:2'));mass=s.diag(*s.symbols('m0:3',positive=True));ext=Sm*xx-oo;acc=-K*mass.inv()*Sm.T*ext;ck('rest_offset_energy_work',vv.dot(mass*acc)+K*ext.dot(Sm*vv-od),-K*ext.dot(od))
 Ef=s.Matrix([s.Function('e'+str(i))(x,y,z) for i in range(3)]);Hf=s.Matrix([s.Function('h'+str(i))(x,y,z) for i in range(3)]);jf=s.Matrix(s.symbols('j0:3'));ck('Poynting_energy_identity',Ef.dot(curl(Hf)-jf)-Hf.dot(curl(Ef))+div(Ef.cross(Hf)),-Ef.dot(jf));vec('Poynting_momentum',Ef.cross(Hf)*ep*b,(ep*Ef).cross(b*Hf))
 mu,energy,c=s.symbols('mu energy c',positive=True);ck('isotropic_stress_fraction',s.integrate(mu**2,(mu,-1,1))/2,s.Rational(1,3));ck('EM_stress_inertia',(energy+energy/3)/c**2,4*energy/(3*c**2))
 beta,d,RR=s.symbols('beta d RR',positive=True);ck('collinear_LW_factor',(d/RR)**2*(1-beta**2)*(1-beta)/(1-beta)**3,(d/RR)**2*(1-beta**2)/(1-beta)**2);nz=s.Matrix([0,0,1]);az=s.Matrix([0,0,s.Symbol('az')]);vec('collinear_acceleration_term',nz.cross(nz.cross(az)),s.zeros(3,1));tr=s.symbols('tr');ck('retarded_time_relation',(t-tr-RR/c).subs(tr,t-RR/c))
 C,Ib,rhob,omega,gamma=s.symbols('C Ib rhob omega gamma',positive=True);theta,grad=s.symbols('theta grad');sol=s.solve((-Ib*omega**2-s.I*gamma*omega)*theta+C*(theta-grad),theta)[0];mod=s.simplify(C*(1-sol/grad));ck('bulk_reference_response',sol/grad,C/(C-Ib*omega**2-s.I*gamma*omega));ck('bulk_dynamic_modulus',mod,C*(1-C/(C-Ib*omega**2-s.I*gamma*omega)));ck('bulk_static_relaxation',(C*(grad-theta)**2/2).subs(theta,grad));ck('bulk_low_frequency',s.limit(mod.subs(gamma,0)/omega**2,omega,0),-Ib)
 loss=s.simplify(s.im(mod)/s.re(mod));ck('bulk_weak_loss_tangent',s.diff(loss,gamma).subs(gamma,0),C/(Ib*omega*(C-Ib*omega**2)));ck('bulk_low_frequency_loss',s.limit(omega*s.diff(loss,gamma).subs(gamma,0),omega,0),1/Ib)
 f,r=s.symbols('f r');mixed=s.factor(1-f+f*(-r**2/(1-r**2)));ck('parallel_mixture',mixed,(1-f-r**2)/(1-r**2));ck('mixture_zero',s.solve(mixed,f)[0],1-r**2);ck('mixture_zero_test_frequency',(1-r**2).subs(r,s.Rational(1,20)),s.Rational(399,400));ck('mixture_slope',s.diff(mixed,f),-1/(1-r**2));ck('mixture_frequency_denominator',(1-r**2).subs(r,s.Rational(1,20)),s.Rational(399,400))
 rho4,Q,r0,rad,outer=s.symbols('rho4 Q r0 rad outer',positive=True);th=s.symbols('th',real=True);vr=Q/(s.pi**2*rad**3);adv=4*s.pi*rho4*vr**2*rad**3*s.integrate(s.sin(th)**2*s.cos(th),(th,0,s.pi/2));ck('hemisphere_advection',adv,4*rho4*Q**2/(3*s.pi**3*rad**3));press=-adv/2;fo=(adv+press).subs(rad,outer);fi=-(adv+press).subs(rad,r0);plane=s.integrate(4*s.pi*rad**2*rho4*vr**2/2,(rad,r0,outer));ck('plane_traction',plane,2*rho4*Q**2*(r0**-3-outer**-3)/(3*s.pi**3));ck('closed_4D_CV',fo+fi+plane);DP=s.symbols('DP');ck('reservoir_pressure',s.integrate(4*s.pi*rad**2*DP,(rad,r0,outer)),4*s.pi*DP*(outer**3-r0**3)/3)
 tension,bend,ell,k=s.symbols('tension bend ell k',positive=True);lap=lambda h:s.diff(rad**2*s.diff(h,rad),rad)/rad**2;Green=(1-s.exp(-rad/ell))/(4*s.pi*tension*rad);ck('tension_bending_off_origin',(-tension*lap(Green)+tension*ell**2*lap(lap(Green))));ck('tension_bending_fourier',1/(tension*k**2+bend*k**4),(1/k**2-1/(k**2+tension/bend))/tension);ck('tension_flux_at_infinity',s.limit(-4*s.pi*tension*rad**2*s.diff(Green,rad),rad,s.oo),1);Gb=-rad/(8*s.pi*bend);ck('bending_off_origin',bend*lap(lap(Gb)));ck('bending_delta_normalization',4*s.pi*bend*rad**2*s.diff(lap(Gb),rad),1)
 alat,Is,Js,gq,Fp,Udot=s.symbols('alat Is Js gq Fp Udot',positive=True);eps1=4*gq**2/(K*alat);mu1=(Is+2*Js)/(alat*gq**2);ck('single_face_electric_energy',(gq*Fp/alat**2)**2*alat**3/(2*eps1),K*Fp**2/8);ck('single_face_kinetic_energy',mu1*(gq*Udot/alat)**2*alat**3/2,(Is+2*Js)*Udot**2/2);ck('lattice_speed',1/(eps1*mu1),K*alat**2/(4*(Is+2*Js)));ck('two_face_speed',1/((eps1/2)*(2*mu1)),1/(eps1*mu1));ck('two_face_curl_modulus',2*K/(4*alat),K/(2*alat));ck('uniform_projection',s.integrate(rho4,(z,-s.Symbol('H')/2,s.Symbol('H')/2)),rho4*s.Symbol('H'))
 R,aa,zet,Sa,Bn,Bc,el,le,cs,cw,cg=s.symbols('R aa zet Sa Bn Bc el le cs cw cg',positive=True);ef=aa*R;er=aa*zet*R;ea=Sa*R**2;en=Bn/R;eE=el/(le*R);ec=-Bc/R;et=ef+er+ea+en+eE+ec;stress=(-ef-er+en+eE+ec-2*ea)/3;M=(2*ef/(3*cs**2)+2*er/(3*cw**2)+4*(en+eE+ec)/(3*cg**2)+ea/(3*cw**2));Meq=M.subs({cs:c,cw:c,cg:c});ck('virial_stress',stress,-R*s.diff(et,R)/3);ck('equal_speed_mass_energy',Meq-et/c**2,-R*s.diff(et,R)/(3*c**2));elsol=s.solve(s.diff(et,R),el)[0];ck('stationary_mass_energy',(Meq-et/c**2).subs(el,elsol));delta=s.symbols('delta');ck('stress_assignment_sensitivity',s.diff(Meq+delta*eE/c**2,delta),eE/c**2);ck('area_assignment_sensitivity',s.diff(Meq+delta*ea/c**2,delta),ea/c**2)
 ck('negative_collar_hierarchy',(el/(aa*R**2)-le*(1+zet)*eE/(en+eE+ec)).subs({el:elsol}).subs(Sa,0));en0,ec0,ee0=s.symbols('en0 ec0 ee0');ck('hierarchy_bound_gap',le*(1+zet)-le*(1+zet)*ee0/(en0+ec0+ee0),le*(1+zet)*(en0+ec0)/(en0+ec0+ee0));rho3,drop=s.symbols('rho3 drop',positive=True);ck('isolated_D_over_M',(4*s.pi*rho3*drop*R/Meq).subs(el,elsol).subs(Sa,0),2*s.pi*rho3*drop*c**2/(aa*(1+zet)));q1,q2,dist=s.symbols('q1 q2 dist');ck('Coulomb_binding_no_radius_source',s.diff(q1*q2/(4*s.pi*ep*dist),R))
 Ac,Kc=s.symbols('Ac Kc',positive=True);vel=s.symbols('vel',real=True);Ls=-2*s.sqrt(Ac*Kc)*drop*s.sqrt(1-vel**2/c**2);source=-s.diff(Ls,drop);weight=s.simplify(source/source.subs(vel,0));ck('scalar_source_weight',weight,s.sqrt(1-vel**2/c**2));ck('scalar_kappa',c**2*s.diff(weight,vel,2).subs(vel,0),-1);ck('scalar_composition_independence',s.diff(c**2*s.diff(weight,vel,2).subs(vel,0),Kc))
 # Exact block determinant and rotation eigenvalues, not a numeric spectrum sweep.
 lamv=s.symbols('lamv');block=s.Matrix([[C*k**2/rhob,s.I*C*k/s.sqrt(rhob*Ib)],[-s.I*C*k/s.sqrt(rhob*Ib),C/Ib]])
 ck('bulk_coupled_characteristic',block.charpoly(lamv).as_expr(),lamv*(lamv-C/Ib-C*k**2/rhob));ck('bulk_total_characteristic',block.charpoly(lamv).as_expr()**3*(C/Ib-lamv)**9,(-1)**9*lamv**3*(lamv-C/Ib-C*k**2/rhob)**3*(lamv-C/Ib)**9)
 J3=s.Matrix([[0,-s.I,0],[s.I,0,0],[0,0,0]]);Jremaining=s.diag(J3[:2,:2],s.zeros(1));Jinternal=s.kronecker_product(Jremaining,s.eye(3))+s.kronecker_product(s.eye(3),J3);ck('internal_helicity_characteristic',Jinternal.charpoly(lamv).as_expr(),lamv**3*(lamv-1)**2*(lamv+1)**2*(lamv-2)*(lamv+2));ck('vector_helicity_characteristic',J3.charpoly(lamv).as_expr(),lamv*(lamv-1)*(lamv+1));ck('bulk_coordinate_count',3+4*3,15)
 pg,hg,bg,mb=s.symbols('pg hg bg mb');depth=s.cos(pg*z);tail=s.cos(pg*hg/2)*s.exp(-bg*(z-hg/2));ck('guide_slab_ODE',s.diff(depth,z,2)+pg**2*depth);ck('guide_bulk_ODE',s.diff(tail,z,2)-bg**2*tail);ck('guide_interface_continuity',depth.subs(z,hg/2)-tail.subs(z,hg/2));ck('guide_traction_condition',(-C*s.diff(depth,z)+mb*s.diff(tail,z)).subs(z,hg/2),s.cos(pg*hg/2)*(C*pg*s.tan(pg*hg/2)-mb*bg))
 qi=s.symbols('q1 q2');volume=s.symbols('volume',positive=True);xc=[s.Matrix([s.Function('X'+str(i)+str(j))(t) for j in range(3)]) for i in range(2)];xx0=[s.Matrix([s.Symbol('xinit_'+str(i)+'_'+str(j)) for j in range(3)]) for i in range(2)];torus=-sum((qi[i]*(xc[i]-xx0[i]) for i in range(2)),s.zeros(3,1))/(ep*volume);vec('uniform_field_current_identity',s.diff(torus,t),-sum((qi[i]*s.diff(xc[i],t) for i in range(2)),s.zeros(3,1))/(ep*volume))
 # Major-revision closed-form and constraint identities; no target-answer assertions.
 rs,hs,amp=s.symbols('rho_s H_s A_wave',positive=True);load=s.sqrt(rhob*Ib);den=rs*hs+2*load;v0=s.sqrt(C*hs/den);beta0=s.sqrt(rhob/Ib)
 ck('guide_lowfreq_matching',C*(2*load/(C*hs))*hs/2,load)
 ck('guide_loaded_speed_squared',v0**2,C/(rs+2*load/hs))
 alpha=s.simplify(hs*s.diff(s.log(v0),hs));fb=load/den
 ck('guide_Hellmann_Feynman',alpha,fb);ck('guide_tail_length',beta0*s.sqrt(Ib/rhob),1)
 eb=load*omega**2*amp**2/2;etotal=den*omega**2*amp**2/2
 ck('guide_bulk_energy_fraction',eb/etotal,fb)
 powerloss=gamma*omega**2*beta0*amp**2/2
 rate=s.simplify(powerloss/etotal)
 ck('guide_energy_decay_rate',rate,fb*gamma/Ib)
 w0=s.sqrt(C/Ib);gg,rrat=s.symbols('g_dim r_dim',positive=True)
 ck('guide_loss_per_wavelength',(2*s.pi*rate/omega).subs({gamma:gg*Ib*w0,omega:rrat*w0}),2*s.pi*fb*gg/rrat)
 ck('guide_loss_per_distance',rate/v0,fb*gamma/(Ib*v0))
 ck('bulk_fixed_damping_lowfreq_order',s.limit(mod/omega,omega,0),-s.I*gamma)
 aa2=2*load/(C*hs);kk2=rs/C+aa2
 bb4=aa2*(Ib/C+Ib*((rs-rhob)/C+aa2)/(2*rhob))+aa2**2*hs**2/12
 ck('guide_dispersion_omega4_balance',C*hs*bb4/2-C*hs**3*aa2**2/24,load*(Ib/C+Ib*(kk2-rhob/C)/(2*rhob)))
 kseries=s.sqrt(kk2)*omega*(1+bb4*omega**2/(2*kk2))
 ck('guide_group_quadratic_coefficient',s.limit((1/(s.diff(kseries,omega)*v0)-1)/omega**2,omega,0),-3*bb4/(2*kk2))
 sig=s.symbols('sigma',positive=True);kr=s.symbols('kr',positive=True)
 gaussianE=q**2/(2*ep)*4*s.pi/(2*s.pi)**3*s.integrate(s.exp(-sig**2*kr**2),(kr,0,s.oo))
 ck('Gaussian_open_self_energy',gaussianE,q**2/(8*s.pi**s.Rational(3,2)*ep*sig))
 support=s.symbols('M_support',positive=True);ck('Gaussian_initial_acceleration_ratio',(support+4*gaussianE/(3*c**2))/support,1+q**2/(6*s.pi**s.Rational(3,2)*ep*sig*c**2*support))
 slope,flux,ycrit=s.symbols('slope flux ycrit',nonzero=True,real=True);yc=s.symbols('yc',positive=True);logU=flux*s.log(yc)/slope
 ck('normal_simple_zero_flux',slope*yc*s.diff(logU,yc),flux)
 ck('normal_simple_zero_ODE',s.diff(slope*yc*s.diff(logU,yc),yc))
 ck('zero_flux_regular_solution',s.diff(slope*yc*s.diff(s.Symbol('constant_U'),yc),yc))
 ck('tangential_zero_no_normal_degeneracy',s.diff(slope*yc*(x**2)/2,x,2),slope*yc)
 ck('pole_regular_field_control',(slope/yc)*s.diff(flux*yc**2/(2*slope),yc),flux)
 chi=s.symbols('chi_B',positive=True);beta_asym=omega**2*hs*(rs-C*rhob/chi)/(2*chi)
 ck('Love_low_frequency_traction',chi*beta_asym,C*hs*(rs*omega**2/C-rhob*omega**2/chi)/2)
 ck('Love_slow_layer_condition',rs-C*rhob/chi,rs*(1-(C/rs)/(chi/rhob)))
 ncoef,An=s.symbols('n A_n',real=True);ck('Laue_homogeneous_power',An*R**ncoef-R*s.diff(An*R**ncoef,R)/3,(1-ncoef/3)*An*R**ncoef)
 ph,ppn,al=s.symbols('Phi_abs gamma_PPN alpha_H',positive=True);dh=-(1+ppn)*ph/(al*c**2)
 ck('PPN_thickness_delay',-al*dh,(1+ppn)*ph/c**2);ck('PPN_GR_factor_two',dh.subs(ppn,1),-2*ph/(al*c**2))
 ag,eqg,eephys=s.symbols('a_group E_QG E_photon',positive=True);omegaenergy=s.sqrt(2*ag/3)*eqg
 ck('dispersion_QG_conversion',ag*(eephys/omegaenergy)**2,s.Rational(3,2)*(eephys/eqg)**2)
 mismatch,df=s.symbols('delta_EM Delta_f',real=True);ck('WEP_binding_composition_difference',(1+mismatch*(s.Symbol('f1')))-(1+mismatch*(s.Symbol('f2'))),mismatch*(s.Symbol('f1')-s.Symbol('f2')))
 ratio=s.symbols('force_ratio',positive=True);ck('charge_hierarchy_positive_gap',le*(1+zet)-le*(1+zet)*ee0/(en0+ec0+ee0),le*(1+zet)*(en0+ec0)/(en0+ec0+ee0))
 result={'engine':'SymPy','version':s.__version__,'authorship':'Author-written verification; not independent review','config':cfg,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'rows':rows,'all_algebraic_identities_hold':all(r['identity_holds'] for r in rows)};a.output.write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps({'identities':len(rows),'nonzero_residuals':[r['name'] for r in rows if not r['identity_holds']]}),flush=True)
if __name__=='__main__':main()
