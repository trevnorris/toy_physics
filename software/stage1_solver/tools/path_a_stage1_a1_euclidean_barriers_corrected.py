"""Exact scalar-ODE comparison certificates for Euclidean kernel signs."""
import json
from pathlib import Path
import sympy as s
from path_a_stage1_a1_metric_kernel import populations
u,f,xi=s.symbols('u f xi',positive=True);d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
def emit(k,v):out[k]=v;(d/'euclidean_barriers_sympy_corrected.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
FW={'scalar':(6*f+u-6)/(12*u*u),'Dirac':-(3*f*u+12*f-u-12)/(6*u*u),'Maxwell':(3*f*u*u+12*f*u+12*f-10*u-12)/(12*u*u)}
FR={'scalar':(144*f*u*u*xi*xi-72*f*u*u*xi+9*f*u*u-144*f*u*xi+36*f*u+60*f+144*u*xi-26*u-60)/(288*u*u),'Dirac':-(3*f*u+30*f+2*u-30)/(36*u*u),'Maxwell':-(3*f*u*u+12*f*u-60*f-22*u+60)/(144*u*u)}
A={'scalar':s.Rational(1,6)-xi,'Dirac':s.Rational(1,3),'Maxwell':-s.Rational(2,3)}
exact=s.sqrt(s.pi/u)*s.exp(-u/4)*s.erfi(s.sqrt(u)/2)
term=s.erfi(s.sqrt(u)/2);ode_a=s.simplify(s.expand(s.diff(exact,u)).coeff(term)/s.expand(exact).coeff(term));ode_b=s.simplify(s.diff(exact,u)-ode_a*exact);ode_scale=s.lcm(s.denom(ode_a),s.denom(ode_b));mu=s.simplify(s.exp(-s.integrate(ode_a,u)))
emit('f_ODE',{'f_closed':str(exact),'derived_a':str(ode_a),'derived_b':str(ode_b),'derived_multiplier':str(ode_scale),'integrating_factor':str(mu),'operator_residual':str(s.simplify(ode_scale*(s.diff(exact,u)-ode_a*exact-ode_b))),'f_at_zero':str(s.limit(exact,u,0)),'comparison_identity':'The coefficients a,b are derived by differentiating the closed form: fprime=a*f+b. For delta=f-R, (mu*delta)prime=-mu*(Rprime-a*R-b), with mu=exp(-integral a). This replaces the preserved draft ODE, whose printed residual was nonzero.','kernel_identity':'K2_E/h=integral ds w(s)exp(-m2*s)g2(sq)/s^3, and likewise K0s_E. All positive KK multiplicities and nonnegative sharp/smooth windows preserve a common integrand sign.'})
def certify(expr):
 aa=s.factor(s.diff(expr,f));bb=s.factor(expr.subs(f,0))
 if aa==0:return {'a':'0','b':str(bb),'method':'pure rational integrand; inspect exact factors'}
 R=s.cancel(-bb/aa);residual=s.factor(ode_scale*(s.diff(R,u)-ode_a*R-ode_b));num,den=map(s.factor,s.fraction(residual));an,ad=s.fraction(aa)
 counts={}
 for name,poly in [('a_numerator',an),('a_denominator',ad),('L_numerator',num),('L_denominator',den)]:
  if poly==0:continue
  polynomial=s.Poly(poly,u)
  while polynomial.eval(0)==0:polynomial=s.quo(polynomial,s.Poly(u,u))
  counts[name]=polynomial.count_roots(0,s.oo)
 initial=s.limit(mu*(exact-R),u,0,dir='+');sign=-s.sign(aa.subs(u,1))*s.sign(residual.subs(u,1));valid=all(v==0 for v in counts.values()) and initial==0
 return {'a':str(aa),'b':str(bb),'R':str(s.factor(R)),'L_R':str(residual),'positive_axis_root_counts':{k:int(v) for k,v in counts.items()},'initial_integrating_factor_limit':str(initial),'candidate_sign':str(sign),'uniform_sign_certificate':bool(valid),'scope':'A nonzero sign is certified only when all displayed positive-axis zero counts vanish and the integrating-factor boundary term is zero.'}
for name,species in populations():
 for positive in [False,True]:
  forms=[s.Integer(0),s.Integer(0)]
  for spin,x,m,n in species:
   x=s.Rational(x);multi=n*(2 if positive and spin=='Dirac' else 1)
   forms[0]+=multi*(A[spin]*u/2-u*u*FW[spin]).subs(xi,x);forms[1]+=multi*(A[spin]*u+6*u*u*FR[spin]).subs(xi,x)
   if positive and spin=='Maxwell':
    forms[0]+=n*(A['scalar']*u/2-u*u*FW['scalar']).subs(xi,0);forms[1]+=n*(A['scalar']*u+6*u*u*FR['scalar']).subs(xi,0)
  for ch,form in zip(['FW','FR'],forms):
   form=s.factor(form);der=s.factor(s.diff(form,u)+s.diff(form,f)*(ode_a*f+ode_b));key=name+('_positive_KK_' if positive else '_zero_mode_')+ch
   emit(key+'_operands',{'g':str(form),'gprime_reduced':str(der),'small_u':str(s.series(form.subs(f,exact),u,0,4))})
   emit(key+'_sign',certify(form));emit(key+'_derivative_sign',certify(der))
