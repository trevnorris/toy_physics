"""Exact physical-cut signs after the authorized bilayer KK multiplicities."""
import json
from pathlib import Path
import sympy as s
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_boundary import beta_weights
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={};journal=(D/'r3_sharp_cut_sign.raw.jsonl').open('x');b,x,xi=s.symbols('beta x xi',real=True)
def emit(k,v):
 out[k]=v;journal.write(json.dumps({'key':k,'value':v})+'\n');journal.flush();print(json.dumps({'key':k,'value':v}),flush=True)
def rat(v):return s.Rational(v.numerator,v.denominator)
polys={'scalar':[b**4/24,(xi-s.Rational(1,4))**2/2+(xi/s.Integer(4)-s.Rational(1,16))*b*b+s.Rational(5,288)*b**4],'Dirac':[b*b/4-b**4/6,b*b/24-s.Rational(5,72)*b**4],'Maxwell':[s.Rational(1,4)-b*b/2+b**4/12,-s.Rational(1,48)+b*b/24+s.Rational(5,144)*b**4]};prim={}
for spin,ps in polys.items():
 for ch,p in zip(['FW','FR'],ps):
  T=s.integrate(p,(b,0,b));prim[spin,ch]=T;emit(spin+'_'+ch,{'beta_polynomial':str(p),'primitive':str(s.factor(T)),'derivative_residual':str(s.simplify(s.diff(T,b)-p)),'massless_value':str(s.factor(T.subs(b,1)))})
for ch in ['FW','FR']:
 T=s.factor(prim['Maxwell',ch]+prim['scalar',ch].subs(xi,0));prim['Proca',ch]=T;px=s.Poly(s.cancel(T/b).subs(b*b,x),x);cs=px.all_coeffs();degree=px.degree();bern=[s.simplify(sum(px.nth(k)*s.binomial(j,k)/s.binomial(degree,k) for k in range(j+1))) for j in range(degree+1)];emit('Proca_'+ch,{'primitive':str(T),'polynomial_in_beta2':str(px.as_expr()),'Bernstein_coefficients_on_0_1':list(map(str,bern)),'strict_positive_Bernstein':all(v>0 for v in bern)})
emit('identities',{'scalar_FR_square_residual':str(s.factor(prim['scalar','FR']-b*(b*b+12*xi-3)**2/288)),'Dirac_FR_factor_residual':str(s.factor(prim['Dirac','FR']-b**3*(1-b*b)/72)),'Proca_FR_positive_square_residual':str(s.factor(prim['Proca','FR']-b*(3*(b*b-s.Rational(1,3))**2+s.Rational(8,3))/288)),'Maxwell_FR_massless_cut':str(s.factor(prim['Maxwell','FR'].subs(b,1)))})
records=[]
for name,species in populations():
 for ch in ['FW','FR']:
  zero=s.Integer(0);positive=s.Integer(0);mass=s.Rational(species[0][2]);terms=[]
  for spin,xis,m,n in species:
   T=prim[spin,ch].subs(xi,s.Rational(xis));zero+=n*T;Tp=(prim['Proca',ch] if spin=='Maxwell' else 2*T if spin=='Dirac' else T);positive+=n*Tp;terms.append({'spin':spin,'count':n,'zero_primitive':str(s.factor(T)),'positive_level_primitive':str(s.factor(Tp))})
  t0=s.factor(zero.subs(b,1));first='4*m0^2' if mass>0 else '0' if t0!=0 else '4*lambda_1';row={'population':name,'channel':ch,'mass_squared':str(mass**2),'zero_primitive':str(s.factor(zero)),'positive_level_primitive':str(s.factor(positive)),'massless_zero_cut_coefficient':str(t0),'first_strict_cut':first,'terms':terms};records.append(row);emit(name+'_'+ch,row)
emit('consequence',{'exact_bank':'Im K2(s+i0)/h=pi*s^2*sum_n T_W,n(sqrt(1-4M_n^2/s))*Theta(s-4M_n^2); Im K0s uses6*pi*s^2 and T_R,n. Only finitely many terms are open at any finite s. Sharp proper-time subtraction is entire and changes no cut coefficient.','sign_scope':'For the fixed populations, each open spin2 term is positive. Spin0 scalar/Dirac/Proca primitives are nonnegative and strictly positive away from their displayed endpoint zeros; the zero-mode Maxwell massless spin0 cut vanishes exactly.','zero_exclusion':'At every point strictly above the first nonzero threshold the physical bank has nonzero positive imaginary part. Hence there is no zero on that part of either physical cut bank. The threshold itself, real interval below the first threshold, origin and nonreal plane remain separate.','spectral_sign':'Where the bank is nonzero, rho=Im K/(pi*|K|^2) is positive. This does not imply an ordinary Kallen-Lehmann representation: the separately proved nonreal physical poles obstruct that representation.','scope':'R3-sharp only; signed smooth/PV finite differences are not covered by this positivity argument.'})
emit('coverage',{'population_channels':len(records),'epsilon_values':['0.1','0.01','0.001'],'full_pole_census_complete':False});(D/'r3_sharp_cut_sign.json').write_text(json.dumps(out,indent=2)+'\n');journal.close()
