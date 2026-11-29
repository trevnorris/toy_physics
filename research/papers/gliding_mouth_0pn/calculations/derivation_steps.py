"""Explicit action, Fourier and orbital steps supplementing derive_sympy.py.
No evolution. Prescribed action, periodic boundary identities and GR quadrupole
law are premises; differential/algebraic consequences are computed below.
Every check prints operands before the equality guard in the calling driver.
"""
def run(emit,report):
 import sympy as s
 rr,rho,cs,c,R,sg,kk,dd,vol=s.symbols('dv_r dv_rho dv_cs dv_c dv_R dv_sigma dv_k dv_d dv_V',positive=True)
 xx,mu,u,phase=s.symbols('dv_x dv_mu dv_u dv_phase',real=True)
 # Rigid-sphere potential and its exterior kinetic energy.
 potential=-u*R**3*mu/(2*rr**2)
 emit('steps_rigid_boundary',s.diff(potential,rr).subs(rr,R),u*mu)
 gradient=s.diff(potential,rr)**2+(1-mu**2)*s.diff(potential,mu)**2/rr**2
 rigidE=rho*s.pi*s.integrate(s.integrate(rr**2*gradient,(mu,-1,1)),(rr,R,s.oo))
 emit('steps_rigid_added_mass',s.diff(rigidE,u,2),2*s.pi*rho*R**3/3)
 # Gaussian normalisation, transform and Coulomb capacity via Fourier integral.
 gauss=s.exp(-rr**2/(2*sg**2))/(2*s.pi*sg**2)**s.Rational(3,2)
 emit('steps_gaussian_normalization',4*s.pi*s.integrate(rr**2*gauss,(rr,0,s.oo)),1)
 fourier=s.integrate(s.exp(-xx**2/(2*sg**2))*s.cos(kk*xx),(xx,-s.oo,s.oo))/(s.sqrt(2*s.pi)*sg)
 emit('steps_gaussian_fourier',fourier,s.exp(-sg**2*kk**2/2))
 width=s.symbols('dv_combined_width',positive=True)
 # Derivative in d of sin(k*d)/k; value is zero at d=0. Dominated Gaussian.
 sine_derivative=s.integrate(s.exp(-width**2*kk**2/2)*s.cos(kk*dd),(kk,0,s.oo))
 primitive=s.integrate(sine_derivative,(dd,0,dd))
 mutual=primitive/(2*s.pi**2*dd)
 emit('steps_gaussian_mutual_kernel',mutual,s.erf(dd/(s.sqrt(2)*width))/(4*s.pi*dd))
 selfkernel=s.limit(mutual.subs(width,s.sqrt(2)*sg),dd,0)
 emit('steps_gaussian_self_kernel',selfkernel.subs(sg,R/s.sqrt(s.pi)),1/(4*s.pi*R))
 # Euler-Lagrange density, multiplier constraint and force, with live jets.
 ph,pt,ptt,source=s.symbols('dv_phi dv_phi_t dv_phi_tt dv_source',real=True)
 g=s.Matrix(s.symbols('dv_g0:3',real=True));H=s.Matrix(3,3,lambda i,j:s.Symbol('dv_H'+str(min(i,j))+str(max(i,j)),real=True))
 ht=s.Matrix(s.symbols('dv_gt0:3',real=True))
 density=rho*(pt**2/cs**2-g.dot(g))/2+source*ph
 euler=s.diff(density,ph)-s.diff(density,pt,2)*ptt-sum(s.diff(density,g[i],g[j])*H[j,i] for i in range(3) for j in range(3))
 emit('steps_wave_euler_lagrange',euler,source-rho*(ptt/cs**2-s.trace(H)))
 D,drop,probe=s.symbols('dv_D dv_drop dv_probe',real=True);field=s.Function('dv_field')(xx)
 coupling=D*(field-probe*xx-drop)
 emit('steps_multiplier_constraint',s.diff(coupling,D),field-probe*xx-drop)
 emit('steps_reciprocal_probe_force',s.diff(coupling,xx),D*(s.diff(field,xx)-probe))
 # Static energy and eliminated L at constrained drop: general symmetric J.
 j11,j12,j22,q1,q2=s.symbols('dv_j11 dv_j12 dv_j22 dv_q1 dv_q2',real=True)
 J=s.Matrix([[j11,j12],[j12,j22]]);qq=J.inv()*s.ones(2,1)*drop
 estat=rho*(qq.T*J*qq)[0]/2
 emit('steps_capacity_energy',estat,rho*drop*sum(qq)/2)
 emit('steps_static_eliminated_action',-estat+rho*(qq.T*(J*qq-drop*s.ones(2,1)))[0],-rho*drop*sum(qq)/2)
 # Local stress, energy and pseudomomentum balance; periodic/no-flux integral.
 stress=rho*(g*g.T-s.eye(3)*g.dot(g)/2)
 divergence=s.Matrix([sum(s.diff(stress[i,j],g[l])*H[l,j] for j in range(3) for l in range(3)) for i in range(3)])
 for i in range(3):emit('steps_static_stress_divergence_'+str(i),divergence[i],rho*g[i]*s.trace(H))
 energy=rho*(pt**2/cs**2+g.dot(g))/2
 energy_t=s.diff(energy,pt)*ptt+sum(s.diff(energy,g[i])*ht[i] for i in range(3))
 fluxdiv=-rho*(ht.dot(g)+pt*s.trace(H))
 emit('steps_local_energy_balance',(energy_t+fluxdiv).subs(ptt,cs**2*(s.trace(H)+source/rho)),source*pt)
 # Time derivative of -rho*phi_t*grad(phi)/cs^2 plus dynamic stress divergence.
 momt=-rho*(ptt*g+pt*ht)/cs**2
 dynamic_div=divergence+rho*pt*ht/cs**2
 for i in range(3):emit('steps_local_momentum_balance_'+str(i),(momt[i]+dynamic_div[i]).subs(ptt,cs**2*(s.trace(H)+source/rho)),-source*g[i])
 # One conjugate Fourier pair, integrated over its phase, fixes signs/weights.
 ar,ai,br,bi=s.symbols('dv_ar dv_ai dv_br dv_bi',real=True)
 realphi=2*(ar*s.cos(phase)-ai*s.sin(phase))/vol
 realpt=2*(br*s.cos(phase)-bi*s.sin(phase))/vol
 realgrad=kk*s.diff(realphi,phase)
 avg=lambda ex:s.integrate(s.expand_trig(ex),(phase,0,2*s.pi))*vol/(2*s.pi)
 emit('steps_fourier_kinetic_pair',rho*avg(realpt**2)/(2*cs**2),rho*(br**2+bi**2)/(vol*cs**2))
 emit('steps_fourier_gradient_pair',rho*avg(realgrad**2)/2,rho*kk**2*(ar**2+ai**2)/vol)
 emit('steps_fourier_momentum_pair',-rho*avg(realpt*realgrad)/cs**2,2*rho*kk*(br*ai-bi*ar)/(vol*cs**2))
 # Differentiating the live drop twice; projected wave RHS supplies h_tt.
 time=s.symbols('dv_t',real=True);X=s.Function('dv_X')(time);U=s.Function('dv_U')(time);hfun=s.Function('dv_h')
 constraint=hfun(X,time)-U*X-drop
 vel,acc=s.symbols('dv_vel dv_acc',real=True)
 hx,ht0,hxx,hxt,htt=s.symbols('dv_hx dv_ht dv_hxx dv_hxt dv_htt',real=True)
 at=constraint.diff(time).subs({X.diff(time):vel})
 expected=hfun(X,time).diff(time)-hfun(X,time).diff(X)*X.diff(time)+(hfun(X,time).diff(X)-U)*vel-U.diff(time)*X
 emit('steps_probe_constraint_first',at,s.simplify(expected))
 # Independent total-derivative operator on an arbitrary h(x,t) avoids frozen X.
 hxtfun=hfun(xx,time);dt=lambda expr:s.diff(expr,time)+vel*s.diff(expr,xx)+acc*s.diff(expr,vel)
 cfirst=dt(hxtfun-U*xx-drop);csecond=dt(cfirst)
 emit('steps_probe_constraint_second',csecond,s.diff(hxtfun,time,2)+2*vel*s.diff(hxtfun,xx,time)+vel**2*s.diff(hxtfun,xx,2)+(s.diff(hxtfun,xx)-U)*acc-U.diff(time,2)*xx-2*U.diff(time)*vel)
 lapavg,kij,Mbody=s.symbols('dv_lapavg dv_kij dv_Mbody',real=True)
 projected=csecond.subs({s.diff(hxtfun,time,2):cs**2*lapavg+cs**2*D*kij/rho,s.diff(hxtfun,xx,time):hxt,s.diff(hxtfun,xx,2):hxx,s.diff(hxtfun,xx):hx,acc:D*(hx-U)/Mbody})
 emit('steps_probe_intake_jacobian',s.diff(projected,D),cs**2*kij/rho+(hx-U)**2/Mbody)
 emit('steps_probe_intake_rhs',-projected.subs(D,0),-cs**2*lapavg-2*vel*hxt-vel**2*hxx+U.diff(time,2)*xx+2*U.diff(time)*vel)
 # Integrated field work D<h_t> and body work D(g-U)v use first constraint.
 work=D*ht0+D*(hx-U)*vel
 emit('steps_probe_total_work',work.subs(ht0,U.diff(time)*xx-(hx-U)*vel),D*U.diff(time)*xx)
 # RATTLE's position multiplier changes field and body position simultaneously.
 step,oldg,newg,overlap=s.symbols('dv_step dv_oldg dv_newg dv_overlap',real=True)
 multiplier=s.symbols('dv_multiplier',real=True)
 dfield=step**2*overlap*multiplier/2;dX=step**2*oldg*multiplier/(2*Mbody)
 emit('steps_rattle_position_jacobian',s.diff(dfield+newg*dX,multiplier),step**2*(overlap+newg*oldg/Mbody)/2)
 # Reduced energy, implicit radial response and leapfrog stability polynomial.
 vr,force,muM,damping,Vprime,radpower=s.symbols('dv_vr dv_force dv_mu dv_damping dv_Vprime dv_radpower',real=True)
 edot=muM*vr*(-Vprime-damping*vr)/muM+Vprime*vr+damping*vr**2
 emit('steps_ode_energy_balance',edot,0)
 H11,H12,H22,vd1,vd2=s.symbols('dv_H11 dv_H12 dv_H22 dv_vd1 dv_vd2',real=True)
 Hess=s.Matrix([[H11,H12],[H12,H22]]);vd=s.Matrix([vd1,vd2]);response=-Hess.inv()*vd
 for i in range(2):emit('steps_implicit_radial_response_'+str(i),(Hess*response+vd)[i],0)
 nu,lam=s.symbols('dv_nu dv_lam',real=True)
 transfer=s.Matrix([[2-nu**2,-1],[1,0]])
 emit('steps_verlet_characteristic',(lam*s.eye(2)-transfer).det(),lam**2-(2-nu**2)*lam+1)
 emit('steps_verlet_discriminant',s.discriminant((lam*s.eye(2)-transfer).det(),lam),nu**2*(nu**2-4))
 # Frozen finite-grid gradient is differentiated, not assigned by sign.
 px,x0=s.symbols('dv_px dv_x0',real=True)
 kernel=s.exp(s.I*kk*(xx-x0))*s.exp(-sg**2*kk**2)/kk**2
 emit('steps_frozen_fourier_gradient',s.diff(kernel,xx),s.I*kk*kernel)
 # Translation response: displaced source + sampling of its initial field.
 omega=s.symbols('dv_omega',positive=True);kx=s.symbols('dv_kx',real=True)
 response_kernel=kx**2*(1/(kk**2-omega**2/cs**2)-1/kk**2)
 emit('steps_translational_response_kernel',response_kernel,omega**2*kx**2/(cs**2*kk**2*(kk**2-omega**2/cs**2)))
 angular=2*s.pi*s.integrate(mu**2,(mu,-1,1))/(2*s.pi)**3
 emit('steps_translational_response_angular',angular,1/(6*s.pi**2))
 emit('steps_impedance_sign',(-omega**2*Mbody)/(-s.I*omega),-s.I*omega*Mbody)
 # Monopole flux at fixed retarded time; derivative before far-zone limit.
 charge,qdot=s.symbols('dv_charge dv_qdot',real=True)
 flux=-rho*qdot/(4*s.pi*rr)*(-qdot/(4*s.pi*cs*rr)-charge/(4*s.pi*rr**2))*4*s.pi*rr**2
 emit('steps_outgoing_monopole_flux',s.limit(flux,rr,s.oo),rho*qdot**2/(4*s.pi*cs))
 qprime,dvel=s.symbols('dv_qprime dv_dvel',real=True)
 emit('steps_radial_radiation_coefficient',s.diff((rho*qdot**2/(4*s.pi*cs)).subs(qdot,qprime*dvel),dvel,2)/2,rho*qprime**2/(4*s.pi*cs))
 # Imposed screening and finite-speed point-source kernels; exact gradients.
 ell=s.symbols('dv_ell',positive=True);y=s.symbols('dv_y',positive=True)
 screened=s.exp(-rr/ell)/(4*s.pi*rr)
 emit('steps_screened_gradient',(-s.diff(screened,rr)*4*s.pi*rr**2).subs(rr,y*ell),(1+y)*s.exp(-y))
 harmonic=s.exp(s.I*omega*rr/cs)/(4*s.pi*rr)
 emit('steps_harmonic_gradient',-s.diff(harmonic,rr)*4*s.pi*rr**2,(1-s.I*omega*rr/cs)*s.exp(s.I*omega*rr/cs))
 rin,rout=s.symbols('dv_rin dv_rout',positive=True)
 emit('steps_radial_tail_divergence',s.integrate(4*s.pi*rr**2*(qprime/(4*s.pi*rr))**2,(rr,rin,rout)),qprime**2*(rout-rin)/(4*s.pi))
 emit('steps_subsonic_denominator',kk**2-(kk*mu*u)**2/cs**2,kk**2*(1-u**2*mu**2/cs**2))
 # Uniform-ball pair potential and mean-field 6/5 coefficient, not a PDE.
 radi=s.symbols('dv_ball_radius',positive=True);inner=s.symbols('dv_inner',positive=True)
 nden=s.symbols('dv_number_density',positive=True)
 ballpot=4*s.pi*nden*(s.integrate(inner**2,(inner,0,rr))/rr+s.integrate(inner,(inner,rr,radi)))
 N=4*s.pi*nden*radi**3/3
 mean=s.integrate(4*s.pi*nden*rr**2*ballpot,(rr,0,radi))/N
 emit('steps_uniform_ball_mean_potential',mean,6*N/(5*radi))
 capenergy=s.integrate(4*s.pi*rr**2*s.diff(radi/rr,rr)**2,(rr,radi,s.oo))
 emit('steps_enclosing_sphere_capacity',capenergy,4*s.pi*radi)
 report('steps_scope',premises='Specified action and boundary identities, differentiability, Gaussian/Fourier conventions. Capacity monotonicity is a variational theorem, not proved by a CAS scalar identity; sphere comparison energy is checked. No microscopic laws or PN completeness established.')
 # Kepler orbit and eccentric-to-true-anomaly transformation.
 G,m1,m2,axis=s.symbols('orb_G orb_m1 orb_m2 orb_a',positive=True)
 ecc=s.symbols('orb_e',nonnegative=True);th=s.symbols('orb_theta',real=True)
 # Rational parameterization of the real bound-orbit branch. For b>0,
 # e=(1-b^2)/(1+b^2) covers -1<e<1, including the physical 0<=e<1
 # subset (b<=1). Proving the larger signed-e interval is sufficient.
 branch_parameter=s.symbols('orb_bound_b',positive=True)
 bound_e=(1-branch_parameter**2)/(1+branch_parameter**2)
 def orbit_emit(name,lhs,rhs):
  report(name+'_domain',computed=lhs,comparison=rhs,
         substitution='orb_e=(1-orb_bound_b**2)/(1+orb_bound_b**2), orb_bound_b>0; physical e>=0 subset',
         scope='Exact branch restriction, no force=True power rewrite')
  normalize=lambda value:s.simplify(s.sympify(value).subs(ecc,bound_e))
  emit(name,normalize(lhs),normalize(rhs))
 Acoef=s.symbols('orb_A',real=True);total=m1+m2
 Qinf=total*s.sqrt(4*s.pi*G/rho)
 Ug=-G*m1*m2/dd;Qdot=Acoef*Qinf*s.diff(Ug,dd)*dvel/(total*c**2)
 power=s.factor(rho*Qdot**2/(4*s.pi*c))
 orbit_emit('orbit_instantaneous_monopole',power,Acoef**2*G**3*m1**2*m2**2*dvel**2/(c**5*dd**4))
 rorb=axis*(1-ecc**2)/(1+ecc*s.cos(th));angular_momentum=s.sqrt(G*total*axis*(1-ecc**2))
 radial_speed=s.simplify(s.diff(rorb,th)*angular_momentum/rorb**2)
 # Bound Kepler branch 0 <= e < 1: use its positive sqrt(1-e^2)
 # explicitly rather than asking SymPy to identify sqrt(1/x) across cuts.
 orbit_emit('orbit_radial_speed',radial_speed,s.sqrt(G*total/axis)*ecc*s.sin(th)/s.sqrt(1-ecc**2))
 cosE=(ecc+s.cos(th))/(1+ecc*s.cos(th));sinE=s.sqrt(1-ecc**2)*s.sin(th)/(1+ecc*s.cos(th))
 jac=s.factor(cosE*s.diff(sinE,th)-sinE*s.diff(cosE,th))
 orbit_emit('orbit_anomaly_unit_circle',s.trigsimp(cosE**2+sinE**2),1)
 orbit_emit('orbit_anomaly_jacobian',s.trigsimp(jac),s.sqrt(1-ecc**2)/(1+ecc*s.cos(th)))
 transformed=sinE**2/(1-ecc*cosE)**5*jac
 true_integrand=s.sin(th)**2*(1+ecc*s.cos(th))**2/(1-ecc**2)**s.Rational(7,2)
 orbit_emit('orbit_anomaly_integrand',s.trigsimp(transformed),true_integrand)
 numerator=s.integrate(s.expand(s.sin(th)**2*(1+ecc*s.cos(th))**2),(th,0,2*s.pi))/(2*s.pi)
 Iaverage=numerator/(1-ecc**2)**s.Rational(7,2)
 orbit_emit('orbit_monopole_integral',Iaverage,(4+ecc**2)/(8*(1-ecc**2)**s.Rational(7,2)))
 period=2*s.pi*s.sqrt(axis**3/(G*total))
 weighted=s.simplify(radial_speed**2/rorb**4*(rorb**2/angular_momentum)/period)
 orbit_emit('orbit_time_average_measure',weighted,G*total*ecc**2*true_integrand/(2*s.pi*axis**5))
 averaged=power/(dvel**2/dd**4)*G*total*ecc**2*Iaverage/axis**5
 # Compute quadrupole third derivative from Newtonian r,v,a,jerk, then average.
 vr,vt=s.symbols('orb_vr orb_vt',real=True);reduced=m1*m2/total
 rvec=s.Matrix([dd,0,0]);vvec=s.Matrix([vr,vt,0]);avec=s.Matrix([-G*total/dd**2,0,0]);jerk=s.Matrix([2*G*total*vr/dd**3,-G*total*vt/dd**3,0])
 Qthird=reduced*(jerk*rvec.T+rvec*jerk.T+3*(avec*vvec.T+vvec*avec.T)-s.eye(3)*2*(3*vvec.dot(avec)+rvec.dot(jerk))/3)
 # This tensor derivative follows by three product-rule differentiations.
 ztime=s.symbols('orb_time',real=True);traj=s.Matrix([s.Function('orb_r'+str(i))(ztime) for i in range(3)])
 Qstf=reduced*(traj*traj.T-s.eye(3)*traj.dot(traj)/3)
 sub={}
 for i in range(3):sub.update({traj[i]:rvec[i],traj[i].diff(ztime):vvec[i],traj[i].diff(ztime,2):avec[i],traj[i].diff(ztime,3):jerk[i]})
 derivative=Qstf.diff(ztime,3).subs(sub,simultaneous=True)
 orbit_emit('orbit_quadrupole_third_derivative',sum(s.factor(v)**2 for v in derivative-Qthird),0)
 gr_inst=G*sum(v**2 for v in Qthird)/(5*c**5)
 orbit_emit('orbit_quadrupole_instantaneous',gr_inst,8*G**3*m1**2*m2**2*(vr**2+12*vt**2)/(15*c**5*dd**4))
 gr_time=s.factor(gr_inst.subs({dd:rorb,vr:radial_speed,vt:angular_momentum/rorb})*(rorb**2/angular_momentum)/period)
 # Polynomial trigonometric integrals are exact; no numerical quadrature.
 gr_mean=s.simplify(s.integrate(s.expand(gr_time),(th,0,2*s.pi)))
 fe=(1+s.Rational(73,24)*ecc**2+s.Rational(37,96)*ecc**4)/(1-ecc**2)**s.Rational(7,2)
 orbit_emit('orbit_peters_mathews_average',gr_mean,s.Rational(32,5)*G**4*m1**2*m2**2*total*fe/(c**5*axis**5))
 ratio=s.factor(averaged/gr_mean)
 orbit_emit('orbit_mass_scale_cancellation',ratio,s.Rational(5,32)*Acoef**2*ecc**2*Iaverage/fe)
 orbit_emit('orbit_rational_power_ratio',ratio,s.Rational(15,8)*Acoef**2*ecc**2*(4+ecc**2)/(96+292*ecc**2+37*ecc**4))
 # Same Kepler E(a), P(a): fractional period-decay ratio equals power ratio.
 orbital_energy=-G*m1*m2/(2*axis);orbital_period=2*s.pi*s.sqrt(axis**3/(G*total));loss=s.symbols('orb_loss',positive=True)
 pdot=s.diff(orbital_period,axis)*(-loss/s.diff(orbital_energy,axis))
 orbit_emit('orbit_period_decay_power_ratio',pdot.subs(loss,averaged)/pdot.subs(loss,gr_mean),ratio)
 for tag,evalue in [('B1913',s.Rational(61713,100000)),('J0737',s.Rational(8778,100000))]:
  for factor in [1,4]:
   number=ratio.subs({ecc:evalue,Acoef:s.sqrt(factor)})
   report('orbit_benchmark_'+tag+'_'+str(factor),eccentricity=evalue,coefficient_squared=factor,ratio_exact=number,ratio_decimal=s.N(number,18),scope='Illustrative weak-field scalar add-on to a GR quadrupole completion, not a fitted pulsar prediction.')

 # Derive the finite-speed sector kernels used above, rather than treating
 # their geometry and phase gauge as an unexamined pre-expanded answer.
 sh,ang,spd,cw=s.symbols('ks_shape ks_mu ks_speed ks_cw',positive=True)
 shape_squared=1+(sh**2-1)*ang**2
 # Radial Fourier integral evaluated for an independent positive shape,
 # then substituted. Physical angular range is 0<=mu<=1, shape>0.
 shape_norm=s.symbols('ks_shape_norm',positive=True)
 radial=s.integrate(s.exp(-sg**2*kk**2*shape_norm**2),(kk,0,s.oo))
 radial0=s.integrate(s.exp(-sg**2*kk**2),(kk,0,s.oo))
 emit('kernel_carrier_radial_reduction',(radial/radial0).subs(shape_norm,s.sqrt(shape_squared))/(1-spd**2*ang**2/cs**2),1/((1-spd**2*ang**2/cs**2)*s.sqrt(shape_squared)))
 tangent_squared=sh**2*ang**2+1-ang**2
 perpendicular_speed_squared=spd**2*(1-sh**2*ang**2/tangent_squared)
 emit('kernel_rim_geometric_integrand_squared',tangent_squared*(1-perpendicular_speed_squared/cw**2),sh**2*ang**2+(1-spd**2/cw**2)*(1-ang**2))
 # Moving Dirichlet wave: material xi=(x-u*t)/(s*R), phase exp(i*alpha*xi).
 # Direct differentiation on arbitrary mode chi retains every first/second jet.
 xi,eta,nu,tt=s.symbols('ks_xi ks_eta ks_nu ks_t',real=True)
 freq,alpha=s.symbols('ks_omega ks_alpha',real=True)
 chi=s.Function('ks_chi')(xi,eta,nu)
 phase=s.exp(-s.I*freq*tt+s.I*alpha*xi);wave=phase*chi
 material_dt=lambda expr:s.diff(expr,tt)-spd/(sh*R)*s.diff(expr,xi)
 op=material_dt(material_dt(wave))/cs**2-s.diff(wave,xi,2)/(sh*R)**2-(s.diff(wave,eta,2)+s.diff(wave,nu,2))/R**2
 bkin=1-spd**2/cs**2
 gauged=s.expand(op/phase).subs(alpha,freq*spd*sh*R/(cs**2*bkin))
 emit('kernel_cavity_first_derivative',gauged.coeff(s.diff(chi,xi)).simplify(),0)
 operator=-bkin*s.diff(chi,xi,2)/(sh*R)**2-(s.diff(chi,eta,2)+s.diff(chi,nu,2))/R**2-freq**2*chi/(cs**2*bkin)
 emit('kernel_cavity_gauged_operator',gauged,operator)
 eigen,lam0=s.symbols('ks_lambda ks_lambda0',positive=True)
 # K(bkin/s^2) chi=lambda chi, omega0^2=cs^2*lambda0/R^2.
 freq2=s.solve(eigen/R**2-freq**2/(cs**2*bkin),freq**2)[0]
 emit('kernel_cavity_frequency_ratio_squared',freq2/(cs**2*lam0/R**2),bkin*eigen/lam0)
 # Canonical energy and translation charges computed from the action density.
 free=density-source*ph
 emit('kernel_hamiltonian_density',pt*s.diff(free,pt)-free,energy)
 canonical=s.Matrix([-s.diff(free,pt)*g[i] for i in range(3)])
 emit('kernel_translation_density',sum(s.expand(v)**2 for v in canonical+rho*pt*g/cs**2),0)
 static_free=free.subs(pt,0)
 canonical_stress=s.Matrix(3,3,lambda i,j:-s.diff(static_free,g[j])*g[i]+(static_free if i==j else 0))
 emit('kernel_static_noether_stress',sum(s.expand(v)**2 for v in canonical_stress-stress),0)
 report('kernel_scope',domain='shape>0, angular cosine in [0,1], speed below sector speed, simple differentiable Dirichlet mode, positive frequency branch; the squared kernel/frequency checks use that branch. Nambu-Goto and neutral scalar actions are constitutive inputs.')
