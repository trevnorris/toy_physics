"""A complete-spectrum Euclidean exterior lower bound for R3-smooth Dirac spin 2.

This is an exterior statement, not a no-zero claim about the remaining finite
axis interval. All finite eigenvalue and infinite-tail uncertainties remain.
"""
import json
from pathlib import Path
from fractions import Fraction as F
import sympy as sy
import mpmath as mp
from path_a_stage1_a1_r3_smooth_enclosed_logtail import EnclosedTower
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi
mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv;D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
def txt(x):return mp.nstr(x,90)
def enc(x):return [txt(lo(x)),txt(hi(x))]
def emit(k,v):out[k]=v;(D/'r3_dirac_outer.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
z,b=sy.symbols('z b',positive=True);off=[sy.simplify(sy.residue(sy.pi*sy.cot(sy.pi*z)/(z*z+b*b),z,sgn*sy.I*b)) for sgn in [1,-1]];resolvent=sy.simplify((-sum(off)-1/b**2)/2);emit('free_resolvent_sympy',{'off_axis_residues':list(map(str,off)),'positive_integer_sum':str(resolvent),'coth_difference':str(sy.simplify(resolvent-(sy.pi*sy.coth(sy.pi*b)/(2*b)-1/(2*b*b)))),'contour_proof':'Half-integer rectangular contours avoid cot poles; bounded cot and the quadratic denominator make the boundary integral O(1/R). Integer residues are 1/(n²+b²). The two off-axis residues therefore give the infinite integer sum.'})
x=sy.symbols('x',positive=True);expr=x/(4*(1+3*x/16)**2);emit('mass_derivative_bound_sympy',{'one_third_minus_ratio':str(sy.factor(sy.Rational(1,3)-expr)),'moment_integral':str(sy.factor(sy.gamma(5)*sy.zeta(5)*4/(2**5)))})
emit('proof',{'single_mode':'F(q,r)=q int_0^1 (1/2-beta²) I1(r+q(1-beta²)/4) dbeta. I1(r)=int_0^1 du dv /(r+u+v).','free_comparison':'a=(pi/L)^2. Physical Dirac tower = theta tower - 2*mode(a) + 2 sum_n>=1 [mode(lambda_n)-mode(a(n+1)^2)], with common base mass added.','continuous_term':'The theta resolvent is L/sqrt(y)*coth(L sqrt(y)). Its continuous part has nonnegative F: for delta=4(r+u+v)/q, F_cont=L sqrt(q)[sqrt(delta)-delta atan(1/sqrt(delta))]>=0.','winding_bound':'For W(y)=2L/[sqrt(y)(exp(2L sqrt(y))-1)], the negative winding contribution is at most q W(3q/16)/4 + 2 int_0^infinity Ewind(x) dx <= 4/3 + 3 zeta(5)/L^4. The triangular u+v density is bounded by s; integrating y²W(y) gives the zeta constant. Positive base mass decreases W.','single_subtracted_mode':'F(q,r)<=4-log(q/(r+2)): the exact integrand is 4-2(1+2v)/sqrt(1+v)*atanh(1/sqrt(1+v)), v=4(r+u+v_parameter)/q; prefactor ratio >=1 and atanh >=(1/2)log(q/(r+u+v_parameter)).','mass_derivative':'|dF/dr| <= 2 I1(r)+sup_q q I0(r+3q/16)/4 <= 7/(3r). Hence |F(q,r1)-F(q,r2)| <= (7/3)|log(r1/r2)|.','result':'K2_E/h >= 2 log[q/(a+m²+2)] - 8 - Cwind - Cdelta. The bound applies to the full supplied Dirac pair tower and all q>0, with a positive right side beyond the recorded threshold.','exclusions':'No statement about zeros below the threshold, other channels, complex planes or retarded existence.'})
zN=512;zfinite=sum(iq(F(1,n**5)) for n in range(1,zN+1));zeta5=zfinite+iv.mpf([iq(F(1,4*(zN+1)**4)).a,iq(F(1,4*zN**4)).b]);emit('zeta5_enclosure',{'terms':zN,'interval':enc(zeta5)})
for eps in ['0p1','0p01','0p001']:
 source=json.loads((D/f'r3_interval_serialized8192_eps{eps}.json').read_text());L=iv.mpf([iq(F(v)).a if i==0 else iq(F(v)).b for i,v in enumerate(source['continuum_operands']['length_interval'])]);aa=(iv.pi/L)**2;wind=iq(F(4,3))+3*zeta5/L**4
 for mass in ['0','0.1']:
  name='eps'+eps+'_m'+mass.replace('.','p');model=EnclosedTower(source,8192,dict(populations())['Pop-D_m'+mass],0);m=iq(F(mass)**2);finite=[]
  for n,lam in enumerate(model.intervals,1):
   ratio=(lam+m)/(aa*(n+1)**2+m);finite.append(iv.mpf(hi(abs(iv.log(ratio)))))
  J=model.count+2;M=4*J;logs=sum(iv.log(iq(F(n,J)))/n**2 for n in range(J,M+1))+(iv.log(iq(F(M,J)))+1)/M;tail=(model.phase_tail_operands['D_at_start']*model.power_sums[2]+model.phase_tail_operands['beta']*logs)/model.lower_quadratic;delta=iq(F(14,3))*(sum(finite)+tail);rawthreshold=(aa+m+2)*iv.exp((8+wind+delta+2)/2);q0=1
  while q0<=hi(rawthreshold):q0*=2
  lower=2*iv.log(iq(q0)/(aa+m+2))-8-wind-delta
  emit(name+'_operands',{'length':enc(L),'a':enc(aa),'finite_absolute_log_bounds':list(map(enc,finite)),'tail_absolute_log_bound':enc(tail),'Cdelta':enc(delta),'Cwind':enc(wind),'raw_threshold_for_margin2':enc(rawthreshold),'Q2_threshold':q0,'lower_bound_at_threshold':enc(lower)})
  emit(name+'_assessment',{'full_continuum_K2_E_positive_for_q_ge_threshold':lo(lower)>0,'finite_interval_remaining':[0,q0],'complex_census':False})
emit('coverage',{'Dirac_preparations':6,'full_KK_tail_retained':True,'finite_axis_interval_complete':False})
