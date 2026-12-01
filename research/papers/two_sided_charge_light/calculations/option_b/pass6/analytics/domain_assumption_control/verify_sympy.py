#!/usr/bin/env python3
"""Author-written Pass 6 algebra; no earlier CAS output is read."""
import argparse, hashlib, json
from pathlib import Path
import sympy as s

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
 cfg=json.loads(a.input.read_text());rows=[]
 def ck(name,lhs,rhs=0):
  lhs=s.simplify(lhs);rhs=s.sympify(rhs);res=s.factor(s.simplify(lhs-rhs))
  row=dict(name=name,computed=str(lhs),comparison=str(rhs),residual=str(res));print(json.dumps(row),flush=True)
  rows.append(dict(**row,identity_holds=res==0))
 C,I,rho,om,r,f,g,t,h,lb,rs,rb,k,fpz,fpp,E,P=s.symbols('C I rho om r f g t h lb rs rb k fpz fpp E P',positive=True)
 potential=C*(g-s.sqrt(f)*t)**2/2
 sol=s.solve(s.diff(potential,t)-I*om**2*t,t)[0]
 modulus=s.simplify(s.diff(potential,g).subs(t,sol)/g)
 ck('pole_reference_elimination',sol,C*s.sqrt(f)*g/(C*f-I*om**2))
 ck('pole_effective_modulus',modulus.subs(om,r*s.sqrt(C/I)),C*r*r/(r*r-f))
 mp=C*r*r/(r*r-f)
 ck('pure_brane_modulus',mp.subs(f,0),C)
 ck('pure_bulk_modulus',mp.subs(f,1),-C*r*r/(1-r*r))
 ck('pole_residue_in_fraction',s.limit((f-r*r)*mp,f,r*r),-C*r*r)
 V=s.hessian(potential,(g,t))
 ck('potential_matrix_determinant',V.det(),0)
 ck('potential_matrix_positive_trace',s.trace(V),C*(1+f))
 ck('inverse_inertia_identification',(C*(r*r/f)/(r*r/f-1)),mp)
 ck('constant_inertia_coordinate_map', (I/f)* (s.sqrt(f)*t)**2,I*t*t)
 z=s.symbols('z',real=True);e=s.symbols('e',positive=True)
 ck('passive_pole_imaginary_kernel',s.im(1/(z+s.I*e)),-e/(z*z+e*e))
 ck('lorentzian_delta_weight',s.integrate(e/(z*z+e*e),(z,-s.oo,s.oo)),s.pi)
 J,U=s.symbols('J U',positive=True)
 alpha=s.pi*om*k*k*U*U*C*r*r/(2*fpp*P)
 ck('pole_amplitude_rate_from_energy_loss',(s.pi*om*k*k*U*U*C*r*r/fpp)/(2*P),alpha)
 ck('pole_temporal_spatial_conversion',alpha*P/E,s.pi*om*k*k*U*U*C*r*r/(2*fpp*E))
 az=s.pi*om*J*J*(1-r*r)/(2*C*fpz*P)
 ck('finite_frequency_pole_zero_ratio',alpha/az,C*C*k*k*U*U*r*r*fpz/(J*J*(1-r*r)*fpp))
 q2=om**2*rb*lb/(C*h);kk=om**2*(rs+rb*lb/h)/C
 ratio=kk*(om**2*I/C)/(q2*q2*h*h)
 ck('low_frequency_ratio_theorem',ratio.subs(I,rb*lb*lb)*fpz/fpp,(lb/h+rs/rb)*fpz/fpp)
 ck('equal_density_ratio', (lb/h+rs/rb).subs(rs,rb),1+lb/h)
 x=s.symbols('x',real=True);F=6*x**5-15*x**4+10*x**3
 ck('quintic_mirror_profile',F.subs(x,1-x),1-F)
 ck('quintic_mirror_slope',s.diff(F,x).subs(x,1-x),s.diff(F,x))
 T=(1+s.tanh(x))/2
 ck('tanh_mirror_profile',T.subs(x,-x),1-T)
 ck('tanh_mirror_slope',s.diff(T,x).subs(x,-x),s.diff(T,x))
 ck('linear_mirror_slope',s.diff(x,x),1)
 for name,exponent in [('linear',3),('quintic',s.Rational(5,3)),('tanh',1)]:
  ck(name+'_pole_frequency_power',r*s.diff(s.log((lb/h+rs/rb)*r**exponent),r),exponent)
 scale,L0,H0,frac,Lp,p=s.symbols('scale L0 H0 frac Lp p',positive=True)
 ck('linear_calibration_width_ratio',(L0*scale)/(H0/scale),L0*scale**2/H0)
 ck('fractional_width_calibration',(L0*scale-frac*H0/scale).subs(scale,s.sqrt(frac*H0/L0)),0)
 ck('planck_width_calibration',(L0*scale).subs(scale,Lp/L0),Lp)
 ck('thickness_at_planck_width',(H0/scale).subs(scale,Lp/L0),H0*L0/Lp)
 ck('pole_width_bound_tightening',1/((lb/h+rs/rb)*p),(1/p)/(lb/h+rs/rb))
 y8,y4,y2=s.symbols('y8 y4 y2');X=s.Matrix([[8,1],[4,1],[2,1]])
 fit=(X.T*X).inv()*X.T*s.Matrix([y8,y4,y2])
 ck('three_width_linear_intercept',fit[1],-s.Rational(1,2)*y8+s.Rational(1,2)*y4+y2)
 ck('three_width_linear_slope',fit[0],(5*y8-y4-4*y2)/28)
 out=dict(engine='SymPy',version=s.__version__,authorship=cfg['authorship'],config=cfg,source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),rows=rows,all_algebraic_identities_hold=all(z['identity_holds'] for z in rows))
 a.output.write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
