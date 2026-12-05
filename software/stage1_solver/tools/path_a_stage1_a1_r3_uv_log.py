"""Pruefer spectral remainder and full smooth-tower logarithmic UV coefficient."""
import json
from pathlib import Path
import sympy as s
import mpmath as mp
from fractions import Fraction as F
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi

mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv;d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
def emit(k,v):out[k]=v;(d/'r3_uv_log_sympy.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
def enc(x):return [mp.nstr(lo(x),90),mp.nstr(hi(x),90)]
k,psi,dp,U,L,C,dist,aa,ss,h=s.symbols('k psi dp U L C d a s h',positive=True);yy=s.symbols('y',real=True);A=s.symbols('A',positive=True)
phase=s.factor(k*(dp**2-psi*(U-k*k)*psi)/(dp**2+k*k*psi**2));target=k-U/k*(k*k*psi**2/(dp**2+k*k*psi**2))
near=s.integrate(C/dist*(k*dist)**2,(dist,0,1/k));far=s.integrate(C/dist,(dist,1/k,L/2));phase_bound=s.simplify(2*L+2*(near+far))
gaussian=s.integrate(s.exp(-aa*ss*yy**2)*s.cos(2*s.pi*h*yy),(yy,-s.oo,s.oo));expected=s.sqrt(s.pi/(aa*ss))*s.exp(-s.pi**2*h**2/(aa*ss))
emit('Pruefer_operands',{'theta_prime':str(phase),'theta_prime_residual':str(s.factor(phase-target)),'transverse_profile_second_derivative':str(s.diff(A*s.sinh(yy)**2,yy,2).expand(trig=True)),'potential_premises':'Earlier independent potential audit proves -2<=V<=8A/(1-t), t=A*sinh(y)^2. Convexity and t(wc)=1 give 1-t>=d/wc, hence 0<=U=V+2<=2+C/d with C=8A*wc=4A*L.','endpoint_phase':'theta_prime<=k, and a multiple of pi can only be crossed upward (theta_prime=k there). Both Dirichlet endpoints therefore give sin^2(theta)<=min(1,k^2*d^2).','near_endpoint_integral':str(near),'middle_integral_per_endpoint':str(far),'integral_U_sin2_upper':str(phase_bound),'integral_bound_residual':str(s.simplify(phase_bound-(2*L+C+2*C*s.log(k*L/2)))),'quantization':'N*pi=k*L-J/k, N=n+1, k^2=lambda_n+2, 0<=J<=2L+C+2C log(kL/2). kL>=N*pi>=pi ensures 1/k<L/2.','spectral_bound':'a*N^2-2 <= lambda_n <= a*N^2+2+2C/L+4C/L*log(k_upper*L/2), a=(pi/L)^2. The upper bound follows from (k-k0)(k+k0)<=2J/L.'})
emit('Gaussian_transform',{'computed':str(gaussian),'residual':str(s.simplify(gaussian-expected)),'Poisson_consequence':'sum_(N>=1) exp(-a*s*N^2) = sqrt(pi)/(2sqrt(a*s))-1/2 + sqrt(pi/(a*s))*sum_(j>=1) exp(-pi^2*j^2/(a*s)).'})
emit('heat_remainder_proof',{'eigenvalue_shift':'For N>=2 the previous bound gives |lambda_(N-1)-a*N^2|<=D0+beta log N for explicit finite D0,beta. The zero-mode replacement differs from the free N=1 term by O(s).','termwise_difference':'|exp(-s*lambda)-exp(-s*a*N^2)| <= s*(D0+beta log N)*exp(2s)*exp(-a*s*N^2). Summing and rescaling x=sqrt(s)*N gives O(sqrt(s)*(1+|log s|)).','full_scalar_heat_trace':'T_full(s)=L/(2sqrt(pi*s))-1/2+O(sqrt(s)*(1+|log s|)).','positive_heat_trace':'T_positive(s)=L/(2sqrt(pi*s))-3/2+O(sqrt(s)*(1+|log s|)).','regulator':'w(s)=s^2+O(s^3). For gtilde(u)=g(u)-ell*u=O(u) at zero and gtilde(u)=g_infinity+O(1/u) at infinity, the constant heat term contributes g_infinity log q; every displayed heat remainder contributes O(1).','scope':'Asymptotic decomposition of the unchanged determinant, not an inserted ultraviolet term or a pole prescription.'})
for eps in ['0.1','0.01','0.001']:
    av=iq(F(eps))/(1+iq(F(eps)));length=2*iv.ln(1/iv.sqrt(av)+iv.sqrt(1+1/av));av0=(iv.pi/length)**2;J=82;cc=4*av*length;kk2=av0*iq(F(J,J-1))**2+8*av/J+iq(F(2,J*J));beta=4*cc/length;D0=2+2*cc/length+beta*iv.log(iv.sqrt(kk2)*length/2);DJ=D0+beta*iv.log(iq(J));derivative_margin=2*DJ-beta;cnew=av0+DJ/J**2;cold=av0*iq(F(J,J-1))**2+8*av/J
    emit('epsilon_'+eps+'_tail_operands',{'length':enc(length),'A':enc(av),'C':enc(cc),'a':enc(av0),'K_squared_upper':enc(kk2),'D0':enc(D0),'beta':enc(beta),'first_tail_N':J,'D_at_J':enc(DJ),'monotonicity_margin_2D_minus_beta':enc(derivative_margin),'new_upper_quadratic_coefficient':enc(cnew),'old_upper_quadratic_coefficient':enc(cold)})
    emit('epsilon_'+eps+'_assessment',{'D_over_N2_decreases_for_all_N_ge_J':lo(derivative_margin)>0,'new_coefficient_strictly_smaller':hi(cnew)<lo(cold)})
uv=json.loads((d/'r3_smooth_uv_sympy.json').read_text());u,f=s.symbols('u f');rows={}
for key,v in uv.items():
    if not isinstance(v,dict) or 'g' not in v:continue
    g=s.sympify(v['g']);ell=s.sympify(v['linear_u_coefficient']);constant=s.simplify(s.limit(g.subs(f,2/u+4/u**2+24/u**3)-ell*u,u,s.oo));rows[key]=constant;emit(key+'_constant',{'gtilde_infinity':str(constant)})
for key in rows:
    if '_zero_mode_' not in key:continue
    pos=key.replace('_zero_mode_','_positive_KK_');logcoef=s.factor(rows[key]-s.Rational(3,2)*rows[pos]);emit(key.replace('_zero_mode_','_full_tower_'),{'linear_q_coefficient':'('+uv[key]['linear_u_coefficient']+')*I1_zero + ('+uv[pos]['linear_u_coefficient']+')*I1_positive','sqrt_q_coefficient_over_length':uv[pos]['sqrt_q_coefficient_over_transverse_length'],'log_q_coefficient':str(logcoef),'remainder':'O(1), for each fixed epsilon, population and base mass.'})
