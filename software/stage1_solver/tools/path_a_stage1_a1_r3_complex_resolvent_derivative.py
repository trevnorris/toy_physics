"""Complex mass-derivative bounds for the exact smooth micro-resolvents.

This supplies a possible continuum-error estimate near the timelike cut.
It is not a free-tower asymptotic theorem or a new pole-family certificate.
"""
import json
from pathlib import Path
import sympy as s
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
def emit(k,v):
    out[k]=v;(D/'r3_complex_resolvent_derivative_sympy.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
delta=s.symbols('delta',positive=True);v=1+delta;A=s.atanh(1/s.sqrt(v));logA=s.log(1+s.sqrt(v))-s.log(delta)/2
h=[4/v-4*A/v**s.Rational(3,2),4*A/s.sqrt(v),4*s.sqrt(v)*A-4]
form=[(2-4*delta)/v**2+6*delta*A/v**s.Rational(5,2),-2/v-2*delta*A/v**s.Rational(3,2),2*delta*A/s.sqrt(v)-2]
for name,hh,ff in zip(['h0','hJ0','hJ2'],h,form):emit(name+'_identity',{'micro_function':str(hh),'delta_derivative':str(ff),'residual':str(s.simplify(delta*s.diff(hh,delta)-ff))})
emit('log_identity',{'derivative_residual':str(s.simplify(s.diff(A-logA,delta))),
    'anchor_ratio_residual':str(s.simplify((s.sqrt(2)+1)/(s.sqrt(2)-1)-(1+s.sqrt(2))**2)),
    'branch':'The positive real identity extends analytically to the physical upper delta half-plane. Conjugation gives the opposite half-plane. Principal sqrt(1+delta) has nonnegative real part.'})
small=[16+72*s.sqrt(2),4+12*s.sqrt(2),2+6*s.sqrt(2)];medium=[210,66,66];large=[4,2,6];constants=[256,80,80]
emit('majorants_raw',{'small_disk_bounds':list(map(str,small)),'middle_annulus_scaled_bounds':list(map(str,medium)),'large_disk_bounds':list(map(str,large)),
    'selected_constants':constants,'small_margins':[str(s.simplify(c-b)) for c,b in zip(constants,small)],'middle_margins':[c-b for c,b in zip(constants,medium)],'large_margins':[c-b for c,b in zip(constants,large)]})
emit('majorants_assessment',{'small_margins_strict':[bool(s.simplify(c-b)>0) for c,b in zip(constants,small)],'middle_margins_strict':[c>b for c,b in zip(constants,medium)],'large_margins_strict':[c>b for c,b in zip(constants,large)]})
emit('proof',{'small_disk':'For |delta|<=1/2, |1+delta|>=1/2. The logarithmic representation, x|log x|<=1/e, pi<4, e>5/2 and log(1+sqrt(3/2))<1 give |delta*A|<3. The displayed direct derivative bounds follow.',
    'middle_annulus':'For 1/2<=|delta|<=4, |1+sqrt(1+delta)| lies between1 and1+sqrt5. Its principal argument has magnitude at most pi/2; |arg delta|<=pi. With log4<2 and log(1+sqrt5)<2, |A|<8 and |delta*A|<32. The three derivative bounds are respectively 18/|v|^2+192/|v|^(5/2), 2/|v|+64/|v|^(3/2), and2+64/sqrt|v|. Separate |v|<=1 and|v|>=1 to obtain the displayed scaled constants.',
    'large_disk':'For |delta|>=4, |v|>=3 and the absolutely convergent atanh series gives |A|<=(3/2)/sqrt|v|. With |v|>=3|delta|/4, the displayed derivative bounds are at most4,2,6.',
    'global_bound':'|delta*h0prime|<=256 max(1,|1+delta|^(-5/2)); |delta*hJ0prime|<=80 max(1,|1+delta|^(-3/2)); |delta*hJ2prime|<=80 max(1,|1+delta|^(-1/2)). The latter may be weakened to80[1+|1+delta|^(-3/2)]. These bounds apply away from the real cut and singular endpoints on the stated physical branch.',
    'mass_transfer':'Integrate dR/R times these bounds along the actual-to-reference squared-mass segment and then over the positive Schwinger square. The constant part uses the already bounded complete sum of absolute log mass ratios. The singular part is localized to R near |z|/4.',
    'separated_node_bound':'For positive b and real nodes separated by d, splitting left/right of the nearest point gives sum[b^2+(x_n-x)^2]^(-p/2) <=2 b^(-p)+sqrt(pi)Gamma((p-1)/2)/(d Gamma(p/2))*b^(1-p), p>1. Each side is bounded by its first value plus the monotone integral.',
    'remaining_requirements':'A population-specific spectral-spacing domain and quantitative far/resonant split must still be supplied. The free-theta stationary-phase expansion, actual pole disks, global census and retarded conclusions have not been established by this lemma.'})
x,b=s.symbols('x b',positive=True)
for pp in [s.Rational(3,2),s.Rational(5,2)]:
    integral=s.integrate((b*b+x*x)**(-pp/2),(x,0,s.oo));expected=s.sqrt(s.pi)*s.gamma((pp-1)/2)/(2*s.gamma(pp/2)*b**(pp-1))
    emit('node_integral_p'+str(pp),{'integral':str(integral),'gamma_expression':str(expected),'residual':str(s.simplify(integral-expected))})
X,eta,spacing,Dmax,Cbase=s.symbols('X eta spacing Dmax Cbase',positive=True)
for pp in [s.Rational(3,2),s.Rational(5,2)]:
    Cp=s.sqrt(s.pi)*s.gamma((pp-1)/2)/s.gamma(pp/2)
    near=16*Dmax/X**2*X**(2*pp)*(2/(2*X*eta)**pp+Cp/(spacing*X)*(2*X*eta)**(1-pp))
    scaled=s.simplify(near.subs({eta:s.log(X),Dmax:1+s.log(X)}))
    denominator=s.log(X) if pp==s.Rational(3,2) else X
    emit('conditional_scaling_p'+str(pp),{'near_band_expression':str(s.factor(near)),'conditional_eta_logX_and_D_logX':str(scaled),'normalized_limit':str(s.limit((Cbase+scaled)/denominator,X,s.oo)),
        'qualification':'Algebraic conditional scaling only. No physical population spacing, free-tower expansion, or pole family has been certified here.'})
emit('coverage',{'exact_micro_derivatives':3,'uniform_complex_derivative_lemma':True,'population_exterior_certificate':False,'new_R3_smooth_pole_families':0,'independent_verification_complete':False})
