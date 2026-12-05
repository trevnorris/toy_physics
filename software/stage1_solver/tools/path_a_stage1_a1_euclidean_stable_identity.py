"""Integration by parts removing large cancelling Euclidean kernel terms."""
import json
from pathlib import Path
import sympy as s
b,q,p0,p2,p4,A,ec=s.symbols('b q p0 p2 p4 A ec');E=s.Function('E')(b);pol=p0+p2*b**2+p4*b**4;out={};d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/euclidean_stable_identity_sympy.json')
def emit(k,v):out[k]=v;d.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
rhs=2*q*(s.diff(pol/b*(E-ec),b)-s.diff(pol/b,b)*(E-ec));lhs=2*q*pol*s.diff(E,b)/b
emit('integrand_identity',{'lhs':str(lhs),'rhs':str(rhs),'difference':str(s.simplify(lhs-rhs))})
e0,e1,e2,J0,J2,D=s.symbols('e0 e1 e2 J0 J2 D');jet=ec+e2*b**2+e0*b**4
emit('endpoint',{'boundary_at_zero':str(s.limit(pol/b*(jet-ec),b,0)),'boundary_at_one':str(s.expand((pol/b*(E-ec)).subs(b,1)))})
Cq2=2*q*((p0+p2+p4)*e1-p0*ec+p0*D-p2*J0-3*p4*J2)
K2=q*A*e1/2-Cq2;K0=q*A*e1+6*Cq2
emit('stable_kernels',{'symbols':'E(beta)=sum I1(m_n^2+q(1-beta^2)/4); ec=E(0); e1=E(1); J0=int E; J2=int beta^2 E; D=int (E-ec)/beta^2; each zero/positive tower evaluated separately.','K2_E':str(s.collect(s.expand(K2/q),e1)*q),'K0s_E':str(s.collect(s.expand(K0/q),e1)*q),'normalization':'kernels divided by h; q=Q^2; I1 includes the fixed positive proper-time window.'})
xi=s.symbols('xi');species={'scalar':(s.Rational(1,6)-xi,[0,0,s.Rational(1,24)],[(xi-s.Rational(1,4))**2/2,xi/4-s.Rational(1,16),s.Rational(5,288)]),'Dirac':(s.Rational(1,3),[0,s.Rational(1,4),-s.Rational(1,6)],[0,s.Rational(1,24),-s.Rational(5,72)]),'Maxwell':(-s.Rational(2,3),[s.Rational(1,4),-s.Rational(1,2),s.Rational(1,12)],[-s.Rational(1,48),s.Rational(1,24),s.Rational(5,144)])}
for name,(aa,w,r) in species.items():emit(name,{'spin2_local_coefficient':str(s.factor(aa/2-2*sum(w))),'spin0_local_coefficient':str(s.factor(aa+12*sum(r))),'K2_E':str(s.factor(K2.subs(dict(zip([A,p0,p2,p4],[aa,*w]))))),'K0s_E':str(s.factor(K0.subs(dict(zip([A,p0,p2,p4],[aa,*r])))))})
emit('scope',{'purpose':'Independent stable Euclidean quadrature representation; no change of regulator, subtraction prescription or physics.','requires':'I1prime=-I0 and dE/dbeta=q beta I0/2; smooth beta-even E at beta=0 for q>0.','global_census_claim':False})
