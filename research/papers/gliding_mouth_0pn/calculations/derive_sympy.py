"""Author CAS reproduction from the stipulated kernels, not independent review.
Domains: positive energies/radii/speeds, z>=0, |u|<sector speeds, shape>0;
large-separation branch with nonsingular capacity. The zero-rim exact branch
uses (p+q)*x<1. LW source strength is constant and its local path quadratic.
No PDE/ODE evolution. Operands and residuals are printed before every guard.
"""
import json, sys
import sympy as s
print(json.dumps({'engine':'SymPy','version':s.__version__,'python':sys.version.split()[0]}),flush=True)
nchecks=0
names=[]
def emit(name,lhs,rhs):
 global nchecks
 lhs=s.factor(lhs); rhs=s.sympify(rhs)
 res=s.factor(s.simplify(lhs-rhs))
 print(json.dumps({'name':name,'computed':str(lhs),'comparison':str(rhs),'residual':str(res)}),flush=True)
 if res!=0: raise ArithmeticError(name)
 names.append(name); nchecks+=1
def report(name,**values):
 print(json.dumps({'name':name,**{k:str(v) for k,v in values.items()}}),flush=True)
def tay(expr,var,order):
 # Differentiate the unexpanded expression; truncate only afterwards.
 out=0
 for k in range(order+1):
  out+=s.factor(expr.subs(var,0))*var**k/s.factorial(k)
  if k<order: expr=s.diff(expr,var)
 return s.factor(out)
u,mu,h,R,B,a,cs,cw,cg,c,Ef,Er,Ei=s.symbols('u mu h R B a cs cw cg c Ef Er Ei',positive=True)
z=s.symbols('z',nonnegative=True)
# Exact Appendix A integrands, with live longitudinal shape h=s.
gf=1/((1-u**2*mu**2/cs**2)*s.sqrt(1+(h**2-1)*mu**2))
gr=s.sqrt(h**2*mu**2+(1-u**2/cw**2)*(1-mu**2))
Lf=-Ef/s.Integral(gf,(mu,0,1)); Lr=-Er*s.Integral(gr,(mu,0,1))
rest={u:0,h:1}
mf=s.diff(Lf,u,2).subs(rest).doit(); mr=s.diff(Lr,u,2).subs(rest).doit()
sf=s.diff(Lf,h).subs(rest).doit(); sr=s.diff(Lr,h).subs(rest).doit()
emit('carrier_mass',mf,2*Ef/(3*cs**2)); emit('rim_mass',mr,2*Er/(3*cw**2))
emit('carrier_shape',sf,-Ef/3); emit('rim_shape',sr,-Er/3)
# Unit-ball Dirichlet mode; radial gradient integral evaluated by verified
# integration by parts, including the removable origin and both endpoint terms.
r=s.symbols('r',positive=True); psi=s.sin(s.pi*r)/r
lap=s.diff(r**2*s.diff(psi,r),r)/r**2
emit('ball_eigen_equation',-lap,s.pi**2*psi)
emit('ball_boundary',psi.subs(r,1),0); emit('ball_origin',s.limit(psi,r,0),s.pi)
bound=r**2*psi*s.diff(psi,r)
emit('ball_gradient_ibp',s.diff(bound,r),r**2*s.diff(psi,r)**2+r**2*psi*lap)
emit('ball_origin_flux',s.limit(bound,r,0),0); emit('ball_boundary_flux',bound.subs(r,1),0)
normrad=s.integrate(r**2*psi**2,(r,0,1))
energyrad=s.limit(bound,r,1)-s.limit(bound,r,0)+s.pi**2*normrad
norm3=4*s.pi*normrad; grad3=4*s.pi*energyrad
xgrad3=2*s.pi*s.integrate(mu**2,(mu,-1,1))*energyrad
report('ball_volume_integrals',norm=norm3,gradient=grad3,x_gradient=xgrad3)
emit('ball_rayleigh',grad3/norm3,s.pi**2)
slope=s.factor(xgrad3/grad3); emit('isotropic_gradient_fraction',slope,s.Rational(1,3))
# Do not replace lambda(b) by a linear function. Its first derivative is
# supplied by the computed Hellmann--Feynman volume quotient above.
lam=s.Function('lam'); b=1-u**2/cg**2
Li=-Ei*s.sqrt(b*lam(b/h**2)/lam(1))
mi_general=s.simplify(s.diff(Li,u,2).subs(rest))
# diff(lam(t),t).subs(t,1) is SymPy's canonical representation at 1.
t=s.symbols('t'); lprime=s.diff(lam(t),t).subs(t,1)
emit('internal_mass_arbitrary_lambda',mi_general,Ei*(lam(1)+lprime)/(cg**2*lam(1)))
lsecond=s.diff(lam(t),t,2).subs(t,1)
emit('internal_lambda_second_coefficient',s.diff(mi_general.xreplace({lsecond:s.Symbol('lambda_second')}),s.Symbol('lambda_second')),0)
spectrum={lprime:xgrad3/norm3,lam(1):grad3/norm3}
mi=s.simplify(mi_general.xreplace(spectrum)); si=s.simplify(s.diff(Li,h).subs(rest).xreplace(spectrum))
emit('internal_mass',mi,4*Ei/(3*cg**2)); emit('internal_shape',si,Ei/3)
emit('virial_shape_sum',(sf+sr+si).subs(Ei,Ef+Er),0)
# Exact contracted pullback, 0<h<=1 and u^2=c^2(1-h^2).
contract={u**2:c**2*(1-h**2),cs:c,cw:c,cg:c}
gfc=s.simplify(gf.subs({cs:c,u**2:c**2*(1-h**2)}))
primitive=mu/s.sqrt(1-(1-h**2)*mu**2)
emit('contracted_carrier_primitive',s.diff(primitive,mu),gfc)
jc=primitive.subs(mu,1)-primitive.subs(mu,0)
emit('contracted_carrier',-Ef/jc,-Ef*h)
emit('contracted_rim',-Er*s.integrate(s.simplify(gr.subs({cw:c,u**2:c**2*(1-h**2)})),(mu,0,1)),-Er*h)
emit('contracted_internal',s.simplify(Li.subs({cg:c,u**2:c**2*(1-h**2)})),-Ei*h)
E=(1+z)*a*R+B/R; Beq=s.solve(s.diff(E,R),B)[0]
emit('radial_equilibrium',Beq,a*(1+z)*R**2)
emit('radial_hessian',s.diff(E,R,2).subs(B,Beq),2*a*(1+z)/R)
M=mf+mr+mi; energy={Ef:a*R,Er:a*z*R,Ei:a*(1+z)*R}
Mis=s.factor(M.subs(energy).subs({cs:c,cw:c,cg:c}))
emit('equal_speed_closure',Mis,E.subs(B,Beq)/c**2)
for zz,cc,expected in [(s.Rational(1,2),s.Rational(1,2),s.Rational(2,3)),(s.Rational(1,2),2,-s.Rational(1,6)),(0,s.Rational(1,2),1),(0,2,-s.Rational(1,4))]:
 deviation=(M.subs(energy).subs({cs:cc*c,cw:c,cg:c})/Mis-1).subs(z,zz)
 emit('unequal_speed_z'+str(zz)+'_cs'+str(cc),deviation,expected)
rho,drop=s.symbols('rho drop',positive=True); D=4*s.pi*rho*drop*R
Ge=s.factor((D/Mis)**2/(4*s.pi*rho))
emit('compactness',(Ge*Mis/(R*c**2)).subs(a,2*s.pi*rho*drop**2),1/(1+z))

# General speeds: derive G from source/inertia, not the equal-speed expression.
Mgen=s.factor(M.subs(energy)); Ggen=(D/Mgen)**2/(4*s.pi*rho)
Kgen=s.factor((Ggen*Mgen/(R*c**2)).subs(a,2*s.pi*rho*drop**2))
Kexpected=1/(c**2/(3*cs**2)+z*c**2/(3*cw**2)+2*(1+z)*c**2/(3*cg**2))
emit('compactness_general_speeds',Kgen,Kexpected)
emit('compactness_energy_identity',Kgen,2*a*R/(Mgen*c**2))
emit('compactness_slow_carrier',s.limit(Kgen/cs**2,cs,0),3/c**2)
emit('compactness_slow_internal',s.limit(Kgen/cg**2,cg,0),3/(2*(1+z)*c**2))
emit('carrier_inertia_fraction_rim_half',(mf.subs(energy)/Mis).subs({cs:c,z:s.Rational(1,2)}),s.Rational(2,9))

# Cluster identities in the monopole-mutual approximation.
emit('compactness_rest_energy',Kgen,E.subs(B,Beq)/((1+z)*Mgen*c**2))
rk,rk0,qk=s.symbols('rk rk0 qk',positive=True)
station=rho*qk**2/(8*s.pi*rk**2)+z*a-a*(1+z)*rk0**2/rk**2
normalized=s.factor((station*rk**2/(a*rk0**2)).subs(a,2*s.pi*rho*drop**2))
emit('cluster_stationarity',normalized,(qk/(4*s.pi*drop*rk0))**2+z*(rk/rk0)**2-1-z)
# Each unordered edge contributes R_i R_j/d_ij to W; S=sum R_i0.
# The local first-order drop and stationarity equations are solved before summing.
pot,dr,dq=s.symbols('pot dr dq',real=True)
local=s.solve([dq-dr/rk0+pot,dq+z*dr/rk0],(dq,dr))
emit('cluster_local_intake',local[dq],-z*pot/(1+z))
W,S=s.symbols('W S',positive=True)
deltaQ=4*s.pi*drop*(-z/(1+z))*2*W
Ug=-2*a*W;Mcluster=2*a*(1+z)*S/c**2
emit('cluster_weak_binding',s.cancel((deltaQ/(4*s.pi*drop*S))/(Ug/(Mcluster*c**2))),2*z)
# Equal-speed relaxed cluster: retain self shifts and carrier cross tensor.
ctef=a*rk0*(2*local[dq]-local[dr]/rk0)
cter=z*a*local[dr]
ctei=-a*(1+z)*local[dr]
emit('cluster_self_virial_shift',(-ctef-cter+ctei)/3,0)
ctmass=(2*ctef+2*cter+4*ctei)/(3*c**2)
emit('cluster_local_self_mass',ctmass,-2*a*rk0*pot/c**2)
# sum_i R_i0 pot_i=2W counts each unordered edge twice.
emit('cluster_total_self_mass',ctmass.subs(pot,2*W/rk0),2*Ug/c**2)
# The regulated convolution of Coulomb Green functions is -|d|/(8pi)
# up to a separation-independent infrared constant. Its mixed Hessian
# is the convergent cross-gradient integral; no finite core enters at 1/d.
ctv=s.Matrix(s.symbols('ct_x ct_y ct_z',real=True));ctd=s.sqrt(ctv.dot(ctv))
ctconv=-ctd/(8*s.pi)
ctlap=sum(s.diff(ctconv,v,2) for v in ctv)
emit('cluster_green_convolution_poisson',ctlap,-1/(4*s.pi*ctd))
ctK=-s.hessian(ctconv,ctv);ctn=ctv/ctd
ctexpected=(s.eye(3)-ctn*ctn.T)/(8*s.pi*ctd)
def tensorcheck(name,computed,comparison):
 # Sum of squares of all real component residuals, emitted before guard.
 report(name+'_operands',computed=computed,comparison=comparison)
 emit(name,sum(s.factor(v)**2 for v in computed-comparison),0)
tensorcheck('cluster_cross_gradient_tensor',ctK,ctexpected)
ctqi,ctqj=s.symbols('ct_qi ct_qj',positive=True)
ctu=-rho*ctqi*ctqj/(4*s.pi*ctd)
ctcross=2*rho*ctqi*ctqj*ctK/c**2
ctstress=rho*ctqi*ctqj*(2*ctK-s.eye(3)*s.trace(ctK))
tensorcheck('cluster_cross_momentum_tensor',ctcross,ctu*(-s.eye(3)+ctn*ctn.T)/c**2)
tensorcheck('cluster_cross_stress_tensor',ctstress,ctu*ctn*ctn.T)
cttotal=2*ctu*s.eye(3)/c**2+ctcross
tensorcheck('cluster_total_inertia_tensor',cttotal,ctu*(s.eye(3)+ctn*ctn.T)/c**2)
tensorcheck('cluster_anisotropy_equals_stress',c**2*cttotal-ctu*s.eye(3),ctstress)
# This is the stress contribution only. Any balancing energy must be counted
# separately; its boost law is an additional completion assumption.
tensorcheck('cluster_balancing_stress_cancellation',cttotal-ctstress/c**2,ctu*s.eye(3)/c**2)
epsb=s.symbols('epsb',real=True)
emit('conditional_nordtvedt',s.diff((1+2*z*epsb)/(1+epsb),epsb).subs(epsb,0),2*z-1)
rr,LL=s.symbols('rr LL',positive=True)
background=4*s.pi*rr**3/(3*LL**3)
emit('periodic_background_gauss',s.diff(background,rr),4*s.pi*rr**2/LL**3)
emit('periodic_gradient_factor',(1-background),1-4*s.pi*rr**3/(3*LL**3))

# Analytic sensitivity of this action, holding rest-energy coefficients fixed.
ds,dw,dg,small=s.symbols('ds dw dg small',real=True)
Mspeed=M.subs(energy).subs({cs:c*(1+small*ds),cw:c*(1+small*dw),cg:c*(1+small*dg)})
speedcoef=s.factor(s.diff(Mspeed/Mis-1,small).subs(small,0))
speed_expected=-2*ds/(3*(1+z))-2*z*dw/(3*(1+z))-4*dg/3
emit('speed_linear_sensitivity',speedcoef,speed_expected)
emit('speed_linear_rim_half',speedcoef.subs(z,s.Rational(1,2)),-4*ds/9-2*dw/9-4*dg/3)
emit('speed_common_fractional_change',speedcoef.subs({ds:1,dw:1,dg:1}),-2)
emit('speed_internal_common_fraction',s.diff(speedcoef,dg)/sum(s.diff(speedcoef,dv) for dv in (ds,dw,dg)),s.Rational(2,3))
emit('speed_common_radius_independence',s.diff(D/Mspeed,R),0)
# Explicit new sensitivity sector, absent from all baseline ODE/PDE runs:
# an isotropic Nambu--Goto membrane with geometric area transformation.
Ea,ca,Sa,Rref,Q0,Rbar=s.symbols('Ea ca Sa Rref Q0 Rbar',positive=True)
eta,radial_shift=s.symbols('eta radial_shift',real=True)
deformation=s.diag(h,1,1); normal=s.Matrix([mu,s.sqrt(1-mu**2),0])
area_vector=deformation.det()*deformation.inv().T*normal
area_sq=s.expand(area_vector.dot(area_vector))
normal_x_sq=s.factor(area_vector[0]**2/area_sq)
ga=s.sqrt(s.factor(area_sq*(1-u**2*normal_x_sq/ca**2)))
emit('membrane_geometric_integrand',ga,s.sqrt(h**2*(1-mu**2)+(1-u**2/ca**2)*mu**2))
La=-Ea*s.Integral(ga,(mu,0,1))
ma=s.diff(La,u,2).subs(rest).doit(); sa=s.diff(La,h).subs(rest).doit()
emit('membrane_mass',ma,Ea/(3*ca**2))
emit('membrane_shape',sa,-2*Ea/3)
emit('membrane_contracted',-Ea*s.integrate(s.simplify(ga.subs({ca:c,u**2:c**2*(1-h**2)})),(mu,0,1)),-Ea*h)
Eplus=(1+z)*a*R+Sa*R**2+B/R
Bplus=s.solve(s.diff(Eplus,R),B)[0]
emit('membrane_radial_support',Bplus/R,a*(1+z)*R+2*Sa*R**2)
emit('membrane_radial_hessian',s.diff(Eplus,R,2).subs(B,Bplus),2*a*(1+z)/R+6*Sa)
emit('membrane_virial_stress',(sf+sr+si+sa).subs(Ei,Ef+Er+2*Ea),0)
Mplus=s.factor((M+ma).subs({Ef:a*R,Er:a*z*R,Ei:a*(1+z)*R+2*Sa*R**2,Ea:Sa*R**2}).subs({cs:c,cw:c,cg:c,ca:c}))
emit('membrane_total_mass',Mplus,(2*a*(1+z)*R+3*Sa*R**2)/c**2)
emit('membrane_laue_closure',Mplus,Eplus.subs(B,Bplus)/c**2)
DMarea=s.factor(D/Mplus)
spread=s.factor(DMarea.subs(R,Q0*Rref)/DMarea.subs(R,Rref)-1)
area_coefficient=s.factor(s.diff(spread.subs(Sa,eta*a/Rref),eta).subs(eta,0))
emit('area_universality_linear',area_coefficient,-3*(Q0-1)/(2*(1+z)))
emit('area_universality_no_rim',area_coefficient.subs(z,0),-3*(Q0-1)/2)
emit('area_universality_rim_half',area_coefficient.subs(z,s.Rational(1,2)),-(Q0-1))
# Fixed conserved support: verify that the induced radius changes do not
# change this leading coefficient, using Q0 as the unperturbed radius ratio.
support_poly=a*(1+z)*R**2+2*eta*a*R**3/Rref-a*(1+z)*Rbar**2
shift_eq=s.diff(support_poly.subs(R,Rbar+radial_shift*eta),eta).subs(eta,0)
shift_sol=s.solve(shift_eq,radial_shift)[0]
emit('area_fixed_support_radius_shift',shift_sol,-Rbar**2/((1+z)*Rref))
radius_ref=Rref+shift_sol.subs(Rbar,Rref)*eta
radius_other=Q0*Rref+shift_sol.subs(Rbar,Q0*Rref)*eta
dm_eta=DMarea.subs(Sa,eta*a/Rref)
fixed_support_spread=dm_eta.subs(R,radius_other)/dm_eta.subs(R,radius_ref)-1
emit('area_fixed_support_universality',s.diff(fixed_support_spread,eta).subs(eta,0),area_coefficient)

# Live monopole-mutual capacity; exponentially small Gaussian overlap omitted.
r1,r2,p,q,x,S,B1,B2=s.symbols('r1 r2 p q x S B1 B2',positive=True)
J=s.Matrix([[1/(4*s.pi*r1),x/(4*s.pi)],[x/(4*s.pi),1/(4*s.pi*r2)]])
intake=(J.inv()*s.ones(2,1)*drop).applyfunc(s.factor)
Vraw=rho*drop*sum(intake)/2+S*(r1+r2)+B1/r1+B2/r2
for i,(rr,bb) in enumerate([(r1,B1),(r2,B2)]):
 emit('potential_radius'+str(i+1),s.diff(Vraw,rr),rho*intake[i]**2/(8*s.pi*rr**2)+S-bb/rr**2)
emit('potential_force',-x**2*s.diff(Vraw,x),rho*intake[0]*intake[1]*x**2/(4*s.pi))
V=s.factor(Vraw.subs({rho:a/(2*s.pi*drop**2),S:a*z,B1:a*(1+z)*p**2,B2:a*(1+z)*q**2}))
h1,h2,g1,g2=s.symbols('h1 h2 g1 g2',real=True)
grad=[s.diff(V,rr) for rr in (r1,r2)]
trial={r1:p+h1*x,r2:q+h2*x}
grad1=[s.diff(f.subs(trial),x).subs(x,0) for f in grad]
sol=s.solve(grad1,(h1,h2)); report('live_radius_first_order',gradients=grad1,solution=sol)
emit('radius1_first_order',sol[h1],p*q/(1+z)); emit('radius2_first_order',sol[h2],p*q/(1+z))
live={r1:p+sol[h1]*x,r2:q+sol[h2]*x}
trial2={r1:live[r1]+g1*x**2,r2:live[r2]+g2*x**2}
grad2=[s.diff(f.subs(trial2),x,2).subs(x,0)/2 for f in grad]
sol2=s.solve(grad2,(g1,g2)); report('live_radius_second_order',gradients=grad2,solution=sol2)
live2={rr:val.subs(sol2) for rr,val in trial2.items()}
for i,f in enumerate(grad):emit('stationarity_through_x2_'+str(i+1),tay(f.subs(live2),x,2),0)
# Total and partial derivatives are independently formed BEFORE truncation.
Ftotal=-x**2*tay(s.diff(V.subs(live2),x),x,2)
Fpartial=-x**2*tay(s.diff(V,x).subs(live2),x,2)
emit('envelope_through_x4',Ftotal,Fpartial)
Q=sum(intake); Qinf=Q.subs({r1:p,r2:q,x:0})
qfrac=tay(Q.subs(live)/Qinf-1,x,1)
ub=tay(V.subs(live)-V.subs({r1:p,r2:q,x:0}),x,1)
masssum=2*a*(1+z)*(p+q)/c**2
emit('binding_energy',ub,-2*a*p*q*x)
emit('binding_source_ratio',s.cancel(qfrac/(ub/(masssum*c**2))),2*z)
force=-x*x*s.diff(V,x); F0=2*a*p*q*x*x
emit('force_shielding',tay((force/F0).subs(live),x,1),1-z*(p+q)*x/(1+z))
emit('held_width_shielding',tay((force/F0).subs({r1:p,r2:q}),x,1),1-(p+q)*x)
Qprime=-x**2*tay(s.diff(Q.subs(live2),x),x,0)
emit('intake_derivative_signed',Qprime,8*s.pi*drop*p*q*z*x**2/(1+z))
gamma=rho*Qprime**2/(4*s.pi*c); m1=2*a*(1+z)*p/c**2; m2=2*a*(1+z)*q/c**2
reduced=m1*m2/(m1+m2); v=s.symbols('v',positive=True)
ratio=(gamma/(reduced*v*x)).subs({a:2*s.pi*rho*drop**2})
emit('monopole_kepler',s.factor(ratio.subs(x,(1+z)*v**2/(c**2*(p+q)))),4*z*z*p*q/(p+q)**2*(v/c)**5)
zero={z:0,r1:p/(1-q*x),r2:q/(1-p*x)}
for i in range(2):
 emit('no_rim_stationarity'+str(i+1),grad[i].subs(zero),0)
 emit('no_rim_intake'+str(i+1),intake[i].subs(zero),4*s.pi*drop*[p,q][i])
# Derive the scalar LW force on each side by implicit differentiation of
# retardation. tau=t-tr, source position now=0, observer coordinate xo.
tau,xo,vel,acc,beta,eps,enow,k1,k2=s.symbols('tau xo vel acc beta eps enow k1 k2',real=True)
qq=s.symbols('qq',positive=True)
for side in (1,-1):
 suffix='plus' if side==1 else 'minus'
 xs=-vel*tau+acc*tau**2/2; vr=vel-acc*tau
 retard=cs*tau-side*(xo-xs)
 taux=s.factor(-s.diff(retard,xo)/s.diff(retard,tau))
 phi=qq/(4*s.pi*cs*tau*(1-side*vr/cs))
 f=-s.diff(phi,tau)*taux
 xonow=s.solve(retard,xo)[0]; dnow=side*xonow
 ratioLW=s.factor((f*4*s.pi*xo**2/(side*qq)).subs(xo,xonow))
 LW=s.factor(ratioLW.subs({vel:beta*cs,acc:eps*cs/tau}))
 report('lw_implicit_'+suffix,retardation=retard,delay_gradient=taux,force=f,derived_ratio=LW)
 expected=(1-side*beta+side*eps/2)**2*(1-side*beta+2*side*eps)/(1-side*beta+side*eps)**3
 emit('lw_retarded_ratio_'+suffix,LW,expected)
 emit('lw_uniform_velocity_'+suffix,LW.subs(eps,0),1)
 emit('lw_velocity_quadratic_'+suffix,s.diff(LW.subs(eps,0),beta,2),0)
 nowmap=s.factor((acc*dnow/cs**2).subs({vel:beta*cs,acc:eps*cs/tau}))
 invtrial=k1*enow+k2*enow**2
 invpoly=tay(nowmap.subs(eps,invtrial)-enow,enow,2)
 invsol=s.solve([s.expand(invpoly).coeff(enow,j) for j in (1,2)],(k1,k2),dict=True)[0]
 inv=invtrial.subs(invsol); emit('lw_separation_inverse_'+suffix,tay(nowmap.subs(eps,inv),enow,2),enow)
 nowseries=tay(LW.subs(eps,inv),enow,2)
 report('lw_current_separation_series_'+suffix,series=nowseries,parameter='enow=a*dnow/cs^2; signed acceleration')
 emit('lw_current_linear_'+suffix,s.expand(nowseries).coeff(enow,1),0)
 emit('lw_current_quadratic_'+suffix,s.expand(nowseries).coeff(enow,2),-s.Rational(3,4)/(1-side*beta)**4)
# Conditional continuum static asymptote. The Green-function rank-one shift
# is a SUPPLIED asymptotic kernel, not derived or fitted from finite boxes.
xi,ell=s.symbols('xi ell',positive=True)
Jshift=J-xi*ell/(4*s.pi)*s.ones(2)
shiftintake=(Jshift.inv()*s.ones(2,1)*drop).applyfunc(s.factor)
staticratio=s.factor(shiftintake[0]*shiftintake[1]/(intake[0]*intake[1]))
coefficient=s.factor(s.diff(staticratio,ell).subs(ell,0))
emit('static_rank_one_coefficient',coefficient,2*xi*(r1+r2-2*r1*r2*x)/(1-r1*r2*x*x))
emit('static_distant_coefficient',coefficient.subs({r1:1,r2:4,x:0}),10*xi)
# Outgoing self-inertia at zero frequency.
k,sigma=s.symbols('k sigma',positive=True)
mzero=rho*qq**2/(6*s.pi**2*cs**2)*s.integrate(s.exp(-sigma*sigma*k*k),(k,0,s.oo))
Efq=rho*qq**2/(8*s.pi*R)
emit('outgoing_zero_frequency_mass',mzero.subs(sigma,R/s.sqrt(s.pi)),2*Efq/(3*cs**2))
# Evaluate the convergent imaginary-frequency integral, then continue to
# kappa=-i omega/c_s (outgoing boundary value); no hand-expanded integrand.
kap,om=s.symbols('kap om',positive=True)
Iimag=s.integrate(k**2*s.exp(-sigma**2*k**2)/(k**2+kap**2),(k,0,s.oo))
Iclosed=s.sqrt(s.pi)/(2*sigma)-s.pi*kap*s.exp(kap**2*sigma**2)*s.erfc(kap*sigma)/2
emit('impedance_imaginary_axis_integral',Iimag,Iclosed)
outgoing=s.expand_complex(Iclosed.subs(kap,-s.I*om/cs)).rewrite(s.erfi)
zz=om*sigma/cs;dawson=s.sqrt(s.pi)*s.exp(-zz**2)*s.erfi(zz)/2
emit('impedance_dawson_real',s.re(outgoing),s.sqrt(s.pi)/(2*sigma)*(1-2*zz*dawson))
emit('impedance_damping_residue',s.im(outgoing)*rho*qq**2*om/(6*s.pi**2*cs**2),rho*qq**2*om**2*s.exp(-zz**2)/(12*s.pi*cs**3))
# Local isotropic quadratic term of the initialized periodic Green field.
# This is a leading-background diagnostic, not the entire evolving self field.
bgx,bgy,bgz,bgcoef,bgacc=s.symbols('bgx bgy bgz bgcoef bgacc',real=True)
bgq,bgL,bgD,bgrho,bgR,bgcs,bgom=s.symbols('bgq bgL bgD bgrho bgR bgcs bgom',positive=True)
bgtrial=bgcoef*(bgx**2+bgy**2+bgz**2)
bglap=sum(s.diff(bgtrial,v,2) for v in (bgx,bgy,bgz))
bgsolution=s.solve(-bglap+bgq/bgL**3,bgcoef)[0]
emit('probe_background_potential_coefficient',bgsolution,bgq/(6*bgL**3))
bgphi=bgtrial.subs(bgcoef,bgsolution)
emit('probe_background_poisson',-sum(s.diff(bgphi,v,2) for v in (bgx,bgy,bgz)),-bgq/bgL**3)
bgforce=(bgD*s.diff(bgphi,bgx)).subs(bgq,bgD/bgrho)
emit('probe_background_force',bgforce,bgD**2*bgx/(3*bgrho*bgL**3))
bgmass=bgD**2/(12*s.pi*bgrho*bgR*bgcs**2)
bgshift=s.factor(-bgforce/(bgmass*bgacc))
emit('probe_background_mass_shift',bgshift,-4*s.pi*bgR*bgcs**2*bgx/(bgL**3*bgacc))
# Harmonic acceleration has the opposite sign to displacement.
emit('probe_background_harmonic_shift',bgshift.subs(bgacc,-bgom**2*bgx),4*s.pi*bgR*bgcs**2/(bgom**2*bgL**3))
# Speed-dependent intake from exact kernels. Radius is live until equilibrium.
kvbeta,kvR0=s.symbols('kvbeta kvR0',positive=True)
kvr=s.symbols('kv_radius_coefficient',real=True)
kvj=s.Integral(gf.subs({h:1,cs:c,u:kvbeta*c}),(mu,0,1))
kvfixed=s.diff(1/kvj,kvbeta,2).subs(kvbeta,0).doit()/2
emit('intake_fixed_beta2',kvfixed,-s.Rational(1,3))
emit('intake_kappa_fixed',2*kvfixed,-s.Rational(2,3))
emit('intake_contracted_exact',1/jc,h)
kvcontractB=s.solve(s.diff(-E*h,R),B)[0]
emit('intake_contracted_radius_independent',kvcontractB,Beq)
kvcontract=s.diff(s.sqrt(1-kvbeta**2),kvbeta,2).subs(kvbeta,0)
emit('intake_kappa_contracted',kvcontract,-1)
kvMfree=M.subs({Ef:a*R,Er:z*a*R,Ei:B/R}).subs({cs:c,cw:c,cg:c})
kvL=-E+kvMfree*c**2*kvbeta**2/2
kvR=kvR0*(1+kvr*kvbeta**2)
kvstat=s.diff(kvL,R).subs({B:a*(1+z)*kvR0**2,R:kvR})
kvsol=s.solve(s.diff(kvstat,kvbeta,2).subs(kvbeta,0),kvr)[0]
emit('intake_relaxed_radius_beta2',kvsol,-s.Rational(1,6))
kvqrel=(kvR/kvR0)/kvj
kvrel=s.diff(kvqrel,kvbeta,2).subs(kvbeta,0).doit().subs(kvr,kvsol)/2
emit('intake_relaxed_beta2',kvrel,-s.Rational(1,2))
emit('intake_kappa_relaxed',2*kvrel,-1)
# Common q0/M weights turn the sum of moving-source changes into kappa K/Mc2.
kvM1,kvM2,kvv1,kvv2,kveta=s.symbols('kvM1 kvM2 kvv1 kvv2 kveta',positive=True)
kappa,kveps,kvU,kvEb,kvOrb=s.symbols('kappa kveps kvU kvEb kvOrb',real=True)
kvMc2=s.symbols('kvMc2',positive=True)
kvsource=kappa*(kvM1*kvv1**2+kvM2*kvv2**2)/(2*(kvM1+kvM2)*c**2)
emit('intake_common_kinetic_weight',kvsource,kappa*(kvM1*kvv1**2/2+kvM2*kvv2**2/2)/((kvM1+kvM2)*c**2))
kvqorb=(2*z*kvU+kappa*(kvOrb-kvU))/kvMc2
kvcoef=s.diff(kvqorb,kvU)*kvMc2
emit('intake_eccentric_monopole_derivative',kvcoef,2*z-kappa)
emit('intake_eccentric_monopole_square',kvcoef**2,(2*z-kappa)**2)
emit('intake_quasistatic_monopole_limit',(kvcoef**2).subs(kappa,0),4*z**2)
emit('intake_negative_kappa_nonvanishing',((kvcoef**2)-kappa**2).subs(kappa,-kveta),4*z*(z+kveta))
# Ebal must carry source weight kappa; inertial energy closure is a premise.
kvMG=1+kveps*(2*z*kvU+kappa*kvEb)/kvMc2
kvMI=1+kveps*(kvU+kvEb)/kvMc2
kvlinear=s.diff(kvMG/kvMI-1,kveps).subs(kveps,0)
emit('intake_general_bound_mass_ratio',kvlinear,((2*z-1)*kvU+(kappa-1)*kvEb)/kvMc2)
emit('intake_zero_balancing_energy',kvlinear.subs(kvEb,0)*kvMc2/kvU,2*z-1)
emit('intake_energy_tracking_balance',kvlinear.subs(kappa,1)*kvMc2/kvU,2*z-1)
kvvirial=s.factor(kvlinear.subs(kvEb,-kvU/2)*kvMc2/kvU)
emit('intake_kinetic_nordtvedt',kvvirial,2*z-(1+kappa)/2)
kvheldweight=s.cancel(tay((Q/Qinf).subs({r1:p,r2:q})-1,x,1)/(ub/(masssum*c**2)))
kvheldeta=kvheldweight-(1+2*kvfixed)/2
emit('intake_held_kinetic_expression',kvheldeta,2*z+s.Rational(11,6))
emit('intake_held_kinetic_positive',int(s.ask(s.Q.positive(s.factor(kvheldeta)))),1)
emit('intake_kinetic_root_relaxed',s.solve(kvvirial.subs(kappa,-1),z)[0],0)
emit('intake_tracking_joint_eta',kvvirial.subs({kappa:1,z:s.Rational(1,2)}),0)
emit('intake_tracking_joint_monopole',(kvcoef**2).subs({kappa:1,z:s.Rational(1,2)}),0)
emit('intake_internal_energy_composition',s.diff(kvlinear,kvEb), (kappa-1)/kvMc2)
# A fully held-width mutual preparation has a different static source weight.
kvheldq=tay((Q/Qinf).subs({r1:p,r2:q})-1,x,1)
emit('intake_held_binding_source_weight',s.cancel(kvheldq/(ub/(masssum*c**2))),2*(1+z))
# Normalize the harmonic background force by reactive mass at this frequency.
kvReM=s.symbols('kvReM',positive=True)
kvbg=(-bgforce/(kvReM*bgacc)).subs(bgacc,-bgom**2*bgx)
emit('probe_background_relative_reactive_mass',kvbg,4*s.pi*bgR*bgcs**2*bgmass/(bgom**2*bgL**3*kvReM))
for val in ('9.86960441298482','9.869604401089433'):
 report('ritz_error',saved=val,absolute_residual=s.N(abs(s.Float(val,30)-s.pi**2),12))

from derivation_steps import run as run_derivation_steps
run_derivation_steps(emit,report)

from pathlib import Path
boxconfig=json.loads((Path(__file__).resolve().parents[1]/'evidence/software/stage1_solver/tools/zero_pn_effective_wave_configs/z05_d40_box384.json').read_text())
nold=boxconfig['N']; nnew=int(1920/s.Rational(3,4))|1
mode_ratio=s.Rational(nnew**3,nold**3); scaled_cap_tib=28*mode_ratio/1024
report('periodic_allocation_scaling',baseline_L=boxconfig['L'],baseline_N=nold,baseline_modes=nold**3,proposed_L=1920,proposed_N=nnew,proposed_modes=nnew**3,mode_ratio_exact=mode_ratio,mode_ratio_decimal=s.N(mode_ratio,17),baseline_cap_gib=28,scaled_cap_tib=s.N(scaled_cap_tib,17),qualification='Cap scaling only, not measured peak memory; proposed grid is not run.')

print(json.dumps({'equalities_checked':nchecks,'check_names':names,'new_trajectories':0,'scope':'Author algebra reproduction; no microscopic derivation or formal review'}),flush=True)
