"""Sharper uniform Dirac mass derivative, retaining completed spectral bounds."""
import json
from fractions import Fraction as F
from pathlib import Path
import sympy as sy
import mpmath as mp
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi
mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
def txt(x):return mp.nstr(x,90)
def enc(x):return [txt(lo(x)),txt(hi(x))]
def interval(pair):
    a,b=map(F,pair);pad=F(1,10**84)*(1+max(abs(a),abs(b)))
    return iv.mpf([iq(a-pad).a,iq(b+pad).b])
def emit(k,v):
    out[k]=v;(D/'r3_dirac_mass_derivative.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
d=sy.symbols('delta',positive=True);t=1/sy.sqrt(1+d);A=sy.atanh(t)
ff=4-2*(1+2*d)*A/sy.sqrt(1+d)
hj0=4*A/sy.sqrt(1+d);hj2=4*sy.sqrt(1+d)*A-4
deriv=(1+2*d)/(1+d)-d*(3+2*d)*A/(1+d)**sy.Rational(3,2)
upper=sy.simplify(deriv.subs(A,t));lower=sy.simplify(deriv.subs(A,t+t**3/(3*(1-t*t))))
emit('identity_raw',{'F_micro':str(ff),'stable_Dirac_reduction_residual':str(sy.simplify(hj0/2-hj2-ff)),'delta_Fprime':str(deriv),'derivative_residual':str(sy.simplify(d*sy.diff(ff,d)-deriv)),
    'upper_bound':str(upper),'lower_bound':str(lower),'upper_residual':str(sy.simplify(upper-1/(1+d)**2)),
    'lower_residual':str(sy.simplify(lower+2*d/(3*(1+d)**2))),
    'lower_plus_one_sixth':str(sy.factor(lower+sy.Rational(1,6))),
    'small_q_upper_margin':str(sy.factor(2/(3*d)-upper)),
    'small_q_lower_margin':str(sy.factor(2/(3*d)+lower))})
emit('proof',{'atanh_bracket':'For 0<t<1, t<=atanh(t)<=t+t^3/[3(1-t^2)]. Expand the positive power series; every coefficient beyond the linear term is at most 1/3.',
    'mass_derivative':'-1/6<=delta*Fprime(delta)<=1, hence |dF(q,R)/dR|<=1/R. Also |delta*Fprime|<=min(1,2/(3delta)), giving the small-q bound q/(6R^2).',
    'integrated_mass_distance':'For any two positive squared masses, after the Schwinger square average, |F(q,r1)-F(q,r2)| <= min(|log(r1/r2)|,q*|1/r1-1/r2|/6). A common nonnegative base-mass shift can be retained or dropped conservatively.',
    'log_q_derivative':'|dF/dlog(q)|<=min(1,q I1(r)/6) for one mode after averaging. Positive towers sum these bounds with their exact multiplicities.',
    'new_exterior':'Reuse the original exact free-theta comparison and winding majorant, replacing Cdelta=(14/3)*sum log distances by 2*sum log distances. No eigenvalue, portal, or completed root calculation is replayed.',
    'scope':'Sharper positive-axis exterior and a derivative bound for future finite-axis certification; no finite-axis or complex completeness claim.'})
prior=json.loads((D/'r3_dirac_outer.json').read_text());cases=[]
for key,row in prior.items():
    if not key.endswith('_operands'):continue
    base=key[:-len('_operands')];a=interval(row['a']);wind=interval(row['Cwind']);old_delta=interval(row['Cdelta']);delta=iq(F(3,7))*old_delta
    mass=F('1/100') if base.endswith('m0p1') else F(0)
    threshold=(a+iq(mass)+2)*iv.exp((8+wind+delta+iq(F(1,8)))/2);q0=1
    while q0<=hi(threshold):q0*=2
    margin=2*iv.log(iq(q0)/(a+iq(mass)+2))-8-wind-delta
    emit(base+'_raw',{'prior_Cdelta':row['Cdelta'],'new_Cdelta':enc(delta),'Cwind':enc(wind),'a':enc(a),'mass_squared':str(mass),
                     'raw_threshold':enc(threshold),'Q2_threshold':q0,'prior_Q2_threshold':row['Q2_threshold'],'signed_margin':enc(margin)})
    emit(base+'_assessment',{'full_continuum_K2_E_positive_above_threshold':lo(margin)>0,'finite_axis_remaining':[0,q0]})
    cases.append(base)
emit('coverage',{'new_exterior_bounds':len(cases),'finite_axis_complete':False,'complex_census_complete':False})
