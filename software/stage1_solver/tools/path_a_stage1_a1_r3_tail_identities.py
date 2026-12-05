"""Exact identities supporting the continuum KK tail and local pole enclosure."""
import json
from pathlib import Path
import sympy as s

x,a,b,t,A,n,L,y=s.symbols('x a b t A n L y',positive=True)
out={};path=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/r3_tail_identities_sympy.json')
def enc(v):
    if isinstance(v,dict):return {k:enc(x) for k,x in v.items()}
    if isinstance(v,list):return [enc(x) for x in v]
    return str(v)
def emit(k,v):
    value=enc(v);out[k]=value;path.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':value}),flush=True)
I1=s.integrate(s.integrate(1/(x+a+b),(a,0,1)),(b,0,1))
I0=s.integrate(s.integrate(1/(x+a+b)**2,(a,0,1)),(b,0,1))
emit('window_integrals',{'I1_double_integral':s.simplify(I1),'I0_double_integral':s.simplify(I0),
     'I1_log_formula':(x+2)*s.log(x+2)-2*(x+1)*s.log(x+1)+x*s.log(x),
     'I0_log_formula':s.log((x+1)**2/(x*(x+2))),
     'I1_difference':s.expand_log(s.simplify(I1-((x+2)*s.log(x+2)-2*(x+1)*s.log(x+1)+x*s.log(x))),force=True),
     'I0_difference':s.expand_log(s.simplify(I0-s.log((x+1)**2/(x*(x+2)))),force=True),
     'Jensen_scope':'Uniform independent a,b on [0,1] have mean a+b=1. Positive decreasing convex x^(-p) gives (lambda+1)^(-p)<=double integral (lambda+a+b)^(-p)<=lambda^(-p).'})
emit('mass_derivatives',{'I0_prime':s.factor(s.diff(I0,x)),'I0_second':s.factor(s.diff(I0,x,2)),
     'first_rational_residual':s.factor(s.diff(I0,x)+2/(x*(x+1)*(x+2))),
     'second_rational_residual':s.factor(s.diff(I0,x,2)-2/(x*(x+1)*(x+2))*(1/x+1/(x+1)+1/(x+2)))})
V=4*(2*t*t+(3*A-2)*t-A)/((1+t)**2*(1-t));lower_num=2*(1-t)**3+4*A*(3*t-1)
upper_num=4*A*(3+t+2*t*t)+8*t*(1-t)
emit('potential_bounds',{'V':V,'lower_identity':s.factor((V+2)*(1+t)**2*(1-t)-lower_num),
     'upper_identity':s.factor((8*A/(1-t)-V)*(1+t)**2*(1-t)-upper_num),
     'lower_split_margin_t_below_one_third':s.Rational(16,27)-s.Rational(4,11),
     'parameter_domain':'0<A<=1/11, 0<=t<1. For t>=1/3 both terms of lower_num are nonnegative; below 1/3 use the displayed strictly positive margin. Every term of upper_num is nonnegative.',
     'profile_second_derivative':s.diff(A*s.sinh(y)**2,y,2),
     'trial_domain':'Convexity and t(0)=0,t(L/2)=1 imply 1-t(L/2-delta)>=2delta/L. Choose delta=L/(2(n+1)).'})
weyl=(s.pi/L)**2
upper=weyl*(n+1)**4/n**2+8*A*(n+1)
emit('spectral_tail_quadratics',{'upper_eigenvalue':upper,'upper_over_nplus1_squared':s.factor(upper/(n+1)**2),
     'upper_ratio_derivative':s.factor(s.diff(upper/(n+1)**2,n)),
     'lower_eigenvalue':weyl*(n+1)**2-2,
     'lower_ratio_derivative':s.factor(s.diff((weyl*(n+1)**2-2)/(n+1)**2,n)),
     'scope':'Use n>=N+1. The first omitted index has n+1=N+2. Dirichlet min-max and the separately audited comparison spectra supply the finite eigenvalue brackets.'})
q,P=s.symbols('q P',positive=True);Pint=s.symbols('P',integer=True,nonnegative=True);j=s.symbols('j',integer=True,nonnegative=True)
tail=s.summation((j+Pint+2)*q**j,(j,0,s.oo))
emit('curvature_tail_remainder',{'geometric_sum':tail,'closed_form':(Pint+2-(Pint+1)*q)/(1-q)**2,
     'domain':'0<=q<1; multiply by norm(P_beta)*(|z|/4)^(P+1)*sum lambda_n^(-P-3).',
     'power_sum_bounds':'For decreasing v^(-p), sum_{j=start}^J j^(-p)+integral_{J+1}^infinity v^(-p) dv <= full sum <= same finite sum+integral_J^infinity v^(-p) dv.'})
z,T=s.symbols('z T');xx=-T*z
der1=2*T/(xx*(xx+1)*(xx+2));der2=2*T*T/(xx*(xx+1)*(xx+2))*(1/xx+1/(xx+1)+1/(xx+2))
emit('massless_endpoint_cancellations',{'first_residual':s.factor(der1+2/(z*(xx+1)*(xx+2))),
     'second_residual':s.factor(der2-(2/(z*z*(xx+1)*(xx+2))-2*T/(z*(xx+1)*(xx+2))*(1/(xx+1)+1/(xx+2)))),
     'meaning':'These cancellations remove apparent endpoint divisions by T=0 before derivative bounds are formed.'})
