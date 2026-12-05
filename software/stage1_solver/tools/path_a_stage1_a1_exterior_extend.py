"""Extend physical exterior series for independent fast time quadrature; no count replay."""
import json
from pathlib import Path
import sympy as s
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_boundary import beta_weights
from fractions import Fraction as F
import math
N=26;d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');saved=json.loads((d/'r2_outer.json').read_text());out={};cache={}
def rat(x):x=F(x);return s.Rational(x.numerator,x.denominator)
def pieces(m,l):
 key=(m,l)
 if key in cache:return cache[key]
 beta=[s.binomial(s.Rational(2*l+1,2),n)*(-4*m)**n for n in range(N)];logarithm=[s.Integer(0)]+[-s.binomial(2*n,n)*m**n/(2*n) for n in range(1,N)];product=[s.expand(sum(beta[j]*logarithm[n-j] for j in range(n+1))) for n in range(N)];polynomial=[sum(s.binomial(j,n)*(-4*m)**n/s.Rational(2*(l-j)+1) for j in range(n,l+1)) if n<=l else s.Integer(0) for n in range(N)];a=[s.expand(((s.Integer(n==0)-beta[n])*s.log(m) if m else 0)+2*product[n]-2*polynomial[n])/(2*l+1) for n in range(N)];b=[x/(2*l+1) for x in beta];cache[key]=(a,b);return a,b
for reg in ['R2a','R2b2','R2b3']:
 for name,species in populations():
  aa=[s.Integer(0)]*N;bb=aa.copy();rr=aa.copy();ss=aa.copy();A=0
  for spin,xi,m,n in species:
   m2=s.Rational(m)**2;a1,w,r=beta_weights(spin,xi)
   if reg=='R2a':masses=[m2,s.Integer(2),s.Integer(4),s.Integer(6)];co=[s.Integer(1),-(m2-4)*(m2-6)/8,(m2-2)*(m2-6)/4,-(m2-2)*(m2-4)/8]
   else:
    power=int(reg[-1]);masses=[m2+j for j in range(power+1)];co=[s.Integer((-1)**j*math.comb(power,j)) for j in range(power+1)]
   A+=n*rat(a1)*sum(c*x*s.log(x) for c,x in zip(co,masses) if x)
   for mass,c in zip(masses,co):
    for l in range(3):
     ja,jb=pieces(mass,l)
     for j in range(N):aa[j]-=n*c*rat(w[l])*ja[j];bb[j]-=n*c*rat(w[l])*jb[j];rr[j]-=6*n*c*rat(r[l])*ja[j];ss[j]-=6*n*c*rat(r[l])*jb[j]
  aa[1]+=A/2;rr[1]-=A
  for ch,x,y in [('FW',aa,bb),('FR',rr,ss)]:
   key=reg+'_'+name+'_'+ch+'_physical';coeff=[{'power':2-j,'constant':str(s.expand(x[j])),'log_minus_z':str(s.expand(y[j]))} for j in range(N)];prior=saved[key]['series_coefficients'];differences=[{'constant':str(s.simplify(s.sympify(c['constant'])-s.sympify(p['constant']))),'log_minus_z':str(s.simplify(s.sympify(c['log_minus_z'])-s.sympify(p['log_minus_z'])))} for c,p in zip(coeff,prior)];out[key]={'series_coefficients':coeff,'previous_order_differences':differences};(d/'exterior_extended.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':key,'value':out[key]}),flush=True)
