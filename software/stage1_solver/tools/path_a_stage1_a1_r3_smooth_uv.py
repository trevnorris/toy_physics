"""Derive the full-tower smooth-window ultraviolet terms by Mellin integration."""
import json
from pathlib import Path
import sympy as s
from path_a_stage1_a1_metric_kernel import populations

u,f,fp,xi,alpha=s.symbols('u f fp xi alpha');d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
def emit(k,v):out[k]=v;(d/'r3_smooth_uv_sympy.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
FW={'scalar':(6*f+u-6)/(12*u**2),'Dirac':-(3*f*u+12*f-u-12)/(6*u**2),'Maxwell':(3*f*u**2+12*f*u+12*f-10*u-12)/(12*u**2)}
FR={'scalar':(144*f*u**2*xi**2-72*f*u**2*xi+9*f*u**2-144*f*u*xi+36*f*u+60*f+144*u*xi-26*u-60)/(288*u**2),'Dirac':-(3*f*u+30*f+2*u-30)/(36*u**2),'Maxwell':-(3*f*u**2+12*f*u-60*f-22*u+60)/(144*u**2)}
A={'scalar':s.Rational(1,6)-xi,'Dirac':s.Rational(1,3),'Maxwell':-s.Rational(2,3)}
J=s.sqrt(s.pi)*s.gamma(s.Rational(1,2))**2/s.gamma(1)
I=-2*s.sqrt(s.pi)*s.gamma(s.Rational(3,2))**2/s.gamma(3)
emit('integral_operands',{'J':'integral_0^infinity u^(-1/2) f(u) du = sqrt(pi) integral_0^1 [alpha(1-alpha)]^(-1/2) dalpha','J_value':str(s.simplify(J)),'I':'integral_0^infinity u^(-3/2)(f(u)-1) du = -2 sqrt(pi) integral_0^1 sqrt(alpha(1-alpha)) dalpha','I_value':str(s.simplify(I)),'integration_by_parts':'integral u^(1/2) fprime = -J/2; u^(1/2) f vanishes at both endpoints. No divergent Mellin term is assigned a finite value.'})
forms={}
for spin in FW:
    forms[spin]=[s.factor(A[spin]*u/2-u*u*FW[spin]),s.factor(A[spin]*u+6*u*u*FR[spin])]
def derive(g):
    ap=s.Poly(s.diff(g,f),u);a0,a1,a2=[ap.nth(j) for j in range(3)];bp=s.Poly(g.subs(f,0),u);linear=s.factor(2*a2+bp.nth(1));rewrite=-4*a2*u*u*fp+(a1-2*a2)*u*f+a0*(f-1)
    residual=s.factor(g-linear*u-rewrite.subs(fp,(2-(u+2)*f)/(4*u)));mellin=s.factor((-4*a2)*(-J/2)+(a1-2*a2)*J+a0*I)
    return {'g':str(g),'linear_u_coefficient':str(linear),'constant_reconstruction_residual':str(s.factor(bp.nth(0)+a0)),'ODE_integration_by_parts_residual':str(residual),'Mellin_integral':str(mellin),'sqrt_q_coefficient_over_transverse_length':str(s.factor(mellin/(2*s.sqrt(s.pi)))),'a_f_polynomial':[str(a0),str(a1),str(a2)]}
for spin,pair in forms.items():
    for ch,g in zip(['FW','FR'],pair):emit(spin+'_'+ch,derive(g))
for name,species in populations():
    for positive in [False,True]:
        pair=[s.Integer(0),s.Integer(0)]
        for spin,x,m,n in species:
            multi=n*(2 if positive and spin=='Dirac' else 1)
            for ch in range(2):pair[ch]+=multi*forms[spin][ch].subs(xi,s.Rational(x))
            if positive and spin=='Maxwell':
                for ch in range(2):pair[ch]+=n*forms['scalar'][ch].subs(xi,0)
        for ch,g in zip(['FW','FR'],pair):emit(name+('_positive_KK_' if positive else '_zero_mode_')+ch,derive(s.factor(g)))
emit('full_tower_asymptotics',{'window':'(1-exp(-s))^2','KK_heat_trace':'For the positive spectrum, the proved quadratic lower/upper eigenvalue bounds imply T(s)=L/(2 sqrt(pi*s))+O(1), as s approaches zero. L is the dimensionless transverse length kappa*(2 wc).','kernel':'K_E(q)=q*(ell_zero*I1_zero + ell_positive*I1_positive) + L*M_positive/(2 sqrt(pi))*sqrt(q) + O(log q), where ell and M are the emitted coefficients.','mass_dependence':'Fixed base masses affect the retained I1 moments and subleading terms, not the displayed sqrt(q) coefficient.','cancellations':'A zero sqrt(q) coefficient leaves its logarithmic/subleading behavior unresolved; it is not assigned a nonzero ultraviolet limit.','static_use':'For nonzero sqrt(q) leading coefficient and zero linear term, k/K_E(k^2) tends to the reciprocal sqrt(q) coefficient. Fourier inversions must retain this ultraviolet term and their subleading tail.'})
