"""Exact infrared Laurent data and 5D Weyl leading coefficients from alpha moments."""
import json
from pathlib import Path
import sympy as s
v,xi=s.symbols('v xi');out={};d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data')
def emit(k,x):out[k]=x;(d/'ir_domains_sympy.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':x}),flush=True)
polys={'scalar':[v**4/24,(xi-s.Rational(1,4))**2/2+(xi/4-s.Rational(1,16))*v*v+s.Rational(5,288)*v**4],'Dirac':[v*v/4-v**4/6,v*v/24-s.Rational(5,72)*v**4],'Maxwell':[s.Rational(1,4)-v*v/2+v**4/12,-s.Rational(1,48)+v*v/24+s.Rational(5,144)*v**4]}
for spin,pr in polys.items():
 rows=[]
 for poly in pr:
  coeff=[s.expand(poly).coeff(v,2*l) for l in range(3)];mom=[s.integrate(poly*((1-v*v)/4)**n,(v,0,1)) for n in range(5)];constant=s.simplify(sum(2*coeff[l]*sum(s.Rational(1,2*j+1) for j in range(l+1))/s.Rational(2*l+1) for l in range(3)));mellin=s.simplify(sum(coeff[l]*4*s.gamma(l+s.Rational(1,2))*s.gamma(-s.Rational(1,2))/s.gamma(l) for l in range(3)))
  rows.append({'polynomial':str(poly),'moments_n0_to4':[str(x) for x in mom],'massless_log_coefficient':str(-mom[0]),'massless_constant':str(constant),'continued_integral_P_t_minus3over2':str(mellin)})
 emit(spin,rows)
 if spin=='scalar':
  emit('conformal_scalar',[{key:([str(s.sympify(z).subs(xi,s.Rational(1,6))) for z in val] if isinstance(val,list) else str(s.sympify(val).subs(xi,s.Rational(1,6)))) for key,val in row.items()} for row in rows])
# Derive finite-mass Taylor series after the signed mass sum, without choosing its value.
z,B0,S1,S2,S3,S4=s.symbols('z B0 S1 S2 S3 S4');conf=[p.subs(xi,s.Rational(1,6)) for p in polys['scalar']];symbols=[S1,S2,S3,S4]
for ch,poly in enumerate(conf):
 b=s.integrate(poly,(v,0,1));curv=b*B0+sum(s.integrate(poly*((1-v*v)/4)**n,(v,0,1))*symbols[n-1]*z**n/n for n in range(1,5));K=(1 if ch==0 else 6)*z*z*curv;emit('conformal_massive_'+str(ch),{'definitions':'B0=-sum_a C_a log(M_a^2), Sj=sum_a C_a/(M_a^2)^j. All masses in this expansion are positive. A1=0 is computed from 1/6-xi.','A1':str((s.Rational(1,6)-xi).subs(xi,s.Rational(1,6))),'K_through_z6':str(s.expand(K)),'G_Laurent':str(s.series(1/K,z,0,1))})
emit('massless_IR_domains',{'spectral_limit':'K2/z^2=-(1/120)Log(-z)+finite constant+O(z). Hence rho2(s)=120/[s^2*((log(s)-constant)^2+pi^2)] asymptotically, which is not locally integrable at zero.','spin0':'Read its exact massless coefficient above; a nonzero z^2 coefficient produces a double origin pole and a derivative-delta spectral distribution, not an ordinary spectral measure.','static':'For A=0 the absolute 3D inverse transform has an infrared divergence (q^-4/log q or higher powers). Homogeneous infrared boundary terms have not been specified; no finite absolute Newton-normalized Phi/Psi is assigned.','R3':'The same statements apply to a conformal scalar tower: its higher positive KK masses contribute analytic terms; the exact zero mode retains the massless singularity.','Weyl_coefficient_scope':'The reported Mellin coefficients give the leading bulk-length term for the R3-smooth kernel after the EH cancellation. If a coefficient vanishes, endpoint/subleading spectral terms must be computed; no global pole exclusion follows from this calculation alone.'})
