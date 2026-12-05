"""Exact scalar spin-2 dispersion and causal-response identities.

This supplies analytic representations, not numerical time-grid completion.
The complete positive KK measure is retained throughout.
"""
import json
from pathlib import Path
import sympy as s
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
def emit(k,v):
    out[k]=v;(D/'r3_scalar_response_identity_sympy.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
q,Q,R,t=s.symbols('q Q R t',positive=True);a,b,nu=s.symbols('a b nu',real=True);ss=s.symbols('ss',positive=True)
J=s.symbols('J',positive=True)
emit('divided_difference_raw',{'integrand_difference':str(1/(R+t*q)-1/(R+t*Q)),
    'positive_divided_difference_residual':str(s.factor((1/(R+t*q)-1/(R+t*Q))-(Q-q)*t/((R+t*q)*(R+t*Q)))),
    'conformal_residual':str(s.factor(1/(R+t*q)-1/R+q*t/(R*(R+t*q))))})
negative=-(a+b*q)/(q*(q-Q))-nu/((q-Q)*(q+ss))
partial=a/(Q*q)-(a/Q+b+nu/(Q+ss))/(q-Q)+nu/((Q+ss)*(q+ss))
emit('tachyon_partial_fractions_raw',{'before':str(negative),'after':str(partial),'residual':str(s.factor(negative-partial)),
    'sum_of_weights':str(s.simplify(a/Q-(a/Q+b+nu/(Q+ss))+nu/(Q+ss))),
    'root_weight':str(-(a/Q+b+nu/(Q+ss)))})
conformal=-(a+b*q)/(q*q)-nu/(q*(q+ss))
emit('conformal_subtraction_raw',{'before':str(conformal),'after':str(-a/q**2-b/q-nu/ss*(1/q-1/(q+ss))),
    'residual':str(s.factor(conformal-(-a/q**2-b/q-nu/ss*(1/q-1/(q+ss)))))})
p,k,time=s.symbols('p k time',positive=True)
base=s.sin(k*time)/k;double=(s.sin(k*time)-k*time*s.cos(k*time))/(2*k**3)
shift=s.sin(s.sqrt(k*k+ss)*time)/s.sqrt(k*k+ss)
for label,function,expected in [('simple',base,1/(p*p+k*k)),('double',double,1/(p*p+k*k)**2),('subtracted_cut',(base-shift)/ss,1/((p*p+k*k)*(p*p+k*k+ss)))]:
    actual=s.laplace_transform(function,time,p,noconds=True)
    emit('Laplace_'+label+'_raw',{'function':str(function),'computed_transform':str(actual),'residual':str(s.factor(actual-expected))})
hr,hi,zz=s.symbols('hr hi zz',real=True)
rho=-s.im(1/(zz*(hr+s.I*hi)))/s.pi
emit('cut_density_raw',{'density':str(s.simplify(rho)),'residual':str(s.simplify(rho-hi/(s.pi*zz*(hr**2+hi**2))))})
beta=s.symbols('beta',real=True);tt=(1-beta**2)/4
co=s.Rational(1,4)*s.integrate(beta**2*tt,(beta,s.Rational(1,4),s.Rational(1,2)))
emit('Bromwich_lower_bound_raw',{'beta_interval':['1/4','1/2'],'square_region':'u,v in[1/4,1/2], area1/16','coefficient_before_square_area':str(co),'coefficient_after_square_area':str(co/16),
    'bound':'|Im H(q)| >= c*|Im q|/(5/4+|q|/4)^2, c=the displayed positive coefficient, from the scalar zero mode alone, m^2<=1/4. Every remaining mode has the same imaginary sign. On p=sigma+i*y, q=p^2+k^2, |Im q|=2sigma|y|. This supplies a polynomial bound on 1/(q H(q)) at large |y| on any fixed sigma>0 Bromwich line.'})
emit('representation',{'variables':'q=Q^2/kappa^2, z=-q; h=hbar*c/(32*pi^2). F(q)=1/(q H(q)), 1/K2(z)=-F(-z)/(h*kappa^4). Time responses carry c/(h*kappa^3).',
    'representation_justification':'Approximate each positive Stieltjes measure by finitely many positive atoms, preserving compact convergence off the negative axis. The rational functions have strictly negative derivatives between their simple negative-axis poles, so their zeros interlace. The inverse has negative residues at these zeros; writing each as nu*q/(q+s) gives nu>=0. Its value at0 and slope at infinity are nonnegative. The measures are locally bounded by their value at q=1, which controls integral nu/(1+s); convergent subsequences therefore give the displayed complete-Bernstein representation, with any escaped linear or constant part retained. Applying the same interlacing argument to1/(qH) when aH>=0 gives the positive Stieltjes representation. This construction uses the entire KK limit and does not impose a finite physical pole prescription.',
    'complete_positive_measure':'H(q)=aH+J0(q), aH=-xi E/2, J0(q)=integral beta^2/[4(R+tq)] d(beta,u,v,n), t=(1-beta^2)/4, R=lambda_n+m^2+u+v. E=sum_n I1(lambda_n+m^2). All modes are included with scalar multiplicity one.',
    'xi_nonpositive':'For xi<=0, H is a nonzero Stieltjes function. Therefore qH is a complete Bernstein function and F=1/(qH) is Stieltjes: F(q)=R0/q+integral rho(s)/(q+s) ds. The constant term at infinity is zero. R0=1/H(0). For xi<0 the total measure is finite, R0+integral rho=1/aH. For xi=0 the Weyl leading term gives F~constant/sqrt(q), and the zeroth spectral moment diverges; the weighted dispersion integral remains convergent.',
    'xi_between_zero_and_one_sixth':'Let Q>0 be the unique certified H zero. H(q)=(Q-q)Jstar(q), Jstar=integral beta^2*t/[4(R+tQ)(R+tq)] d(beta,u,v,n), a strictly positive Stieltjes function. Its reciprocal is complete Bernstein, 1/Jstar=a+bq+integral q/(q+s) nu(ds), a,b>=0 and integral nu/(1+s)<infinity. The emitted partial fractions yield the exact single tachyon pole plus positive continuum. R0=a/Q; RQ=-(a/Q+b+integral nu/(Q+s)); rho(ds)=nu(ds)/(Q+s); R0+RQ+integral rho=-b=1/aH. No additional pole or subtraction is inserted.',
    'conformal':'At xi=1/6, H(q)=-q Jstar(q) with Q=0. The exact representation is F=-a/q^2-b/q-integral nu(ds)/[q(q+s)]. Retain this combined integral at the origin; splitting its two terms can produce individually divergent integrals. Here a=lim_q->0 1/Jstar(q), possibly zero in the massless case. The continuum density away from zero remains the supplied rho=Im H(-s-i0)/(pi*s*|H|^2).',
    'causality':'These physical-sheet functions are analytic on a full Bromwich half-plane to the right of the finite scalar tachyon set and polynomially bounded there. The inverse is a causal distribution. Its restriction to t<0 is zero by closing to the right. Exact local impulse/contact terms, if present, are supported at t=0. No acausal pole deformation is made.',
    'simple_origin_wave':'For xi<1/6 the exact origin pole contributes -R0 sin(k t)/k to G_ret. Its frequencies are omega=+-c*k. The nonzero xi=1/12 pole contributes -RQ sin(sqrt(k^2-Q)*t)/sqrt(k^2-Q), with the entire limit at k^2=Q. For k^2<Q this is a hyperbolic-sine contribution and its growth rate is sqrt(Q-k^2).',
    'conformal_time':'For t>0, G_ret=a*(sin(k t)-k t cos(k t))/(2 k^3)+b*sin(k t)/k+integral nu(ds)/s*[sin(k t)/k-sin(sqrt(k^2+s)*t)/sqrt(k^2+s)]. The combined difference is O(s) at s=0 and bounded at infinity after the displayed1/s factor, so the complete-Bernstein integrability condition controls this expression. No simple Einstein wave residue is assigned to the degenerate origin.',
    'minimal_time':'For xi=0 the continuum sine integral is understood as the limit furnished by the analytic retarded Laplace inverse. Numerical Bromwich/cut comparison and high-frequency remainder are still required; this identity alone does not complete a time grid.',
    'scope':'Only R3-smooth scalar spin2. No assertion about spin0, other populations, adjacent sheets or their retarded existence.'})
emit('coverage',{'analytic_scalar_physical_preparations':30,'numerical_dispersion_integrals_computed':0,'new_time_grid_samples':0,'independent_verification_complete':False,'Stage_A1_complete':False})
