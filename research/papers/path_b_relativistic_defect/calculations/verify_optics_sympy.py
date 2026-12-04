#!/usr/bin/env python3
"""Independent RN local series and finite-endpoint identities; no saved solver execution."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common import *
import sympy as s
root,out=cli();guarded();rows=[];objects={}
def emit(n,e,cat='algebraic',neg=False):rows.append(dict(id=n,category=cat,value=str(s.simplify(e)),negative_control=neg))
m,q,rho,z=s.symbols('m q2 rho z',positive=True);r=rho+m+(m*m-q)/(4*rho);F=1-2*m/r+q/r**2
emit('isotropic-map',s.diff(r,rho)**2/F-r*r/rho**2)
g00=s.series(F.subs(rho,1/z),z,0,4).removeO().expand();sp=s.expand((r/rho)**2).subs(rho,1/z).expand();objects['g00']=str(g00);objects['spatial']=str(sp)
for i,ref in enumerate([-2*m,2*m*m+q,-s.Rational(3,2)*m**3-s.Rational(5,2)*m*q],1):emit('isotropic-g00-'+str(i),g00.coeff(z,i)-ref)
for i,ref in enumerate([2*m,(3*m*m-q)/2],1):emit('isotropic-spatial-'+str(i),sp.coeff(z,i)-ref)
t,y=s.symbols('theta y',real=True);u0=s.sin(t)
u1=s.simplify(s.integrate(s.sin(t-y)*3*s.sin(y)**2,(y,0,t)))
objects['Binet_first_solution']=str(u1)
emit('null-Binet-first',s.diff(u1,t,2)+u1-3*u0*u0)
d1=u1.subs(t,s.pi);d2=s.integrate(6*s.sin(t)**2*u1,(t,0,s.pi));dq=s.integrate(-2*s.sin(t)**4,(t,0,s.pi))
for n,value,ref in [('null-m',d1,4),('null-m2',d2,15*s.pi/4),('null-q2',dq,-3*s.pi/4)]:emit(n,value-ref);objects[n]=str(value)
x,chi,e,u,C=s.symbols('x chi e u C',real=True);ff=lambda vv:1-2*x*vv+chi*x*x*vv*vv
um=1-e;up=1+e;Ls=s.cancel((ff(um)-ff(up))/(ff(up)*up**2-ff(um)*um**2));Es=ff(up)*(1+Ls*up**2)
rad=s.cancel((Es-ff(u)*(1+Ls*u*u))/Ls);K=s.cancel(rad/(e*e-(u-1)**2));emit('orbit-factorization',rad-(e*e-(u-1)**2)*K)
anomaly=s.series(K.subs(u,1+e*C)**(-s.Rational(1,2)),x,0,3).removeO().expand()
def period(poly):
 p=s.Poly(poly,C);return s.expand(sum(co*2*s.pi*s.binomial(j,j//2)/2**j if j%2==0 else 0 for (j,),co in p.terms()))
advance=period(anomaly)-2*s.pi;objects['orbital_series']=str(advance)
for ecc in [s.Rational(1,10),s.Rational(3,10),s.Rational(1,2)]:
 refs=[6*s.pi,-s.pi,3*s.pi*(18+ecc*ecc)/2,-s.pi*(24+ecc*ecc)/2,-s.pi/4]
 vals=[advance.coeff(x,1).coeff(chi,0),advance.coeff(x,1).coeff(chi,1),advance.coeff(x,2).coeff(chi,0),advance.coeff(x,2).coeff(chi,1),advance.coeff(x,2).coeff(chi,2)]
 for i,(val,ref) in enumerate(zip(vals,refs)):emit('orbit-'+str(ecc)+'-'+str(i),val.subs(e,ecc)-ref)
S=s.symbols('S',positive=True);b,Rend,eps=s.symbols('b R m',positive=True)
# Differentiate the implicit roots U(theta;m,b)=b/R. The first-order
# solution is obtained above by the Binet Green integral, not supplied.
root_eq=u0+eps*u1/b-b/Rend
incoming=s.asin(b/Rend);outgoing=s.pi-incoming
dm=lambda th:s.simplify((-s.diff(root_eq,eps)/s.diff(root_eq,t)).subs(eps,0).subs(t,th))
angle_dm=s.simplify((dm(outgoing)-dm(incoming)).subs({b:1,Rend:S}))
angle_db=s.simplify(s.diff(outgoing-incoming,b).subs({b:1,Rend:S}))
objects['angle_dm_from_roots']=str(angle_dm);objects['angle_db_from_roots']=str(angle_db)
db=s.simplify(-angle_dm/angle_db)
objects['fixed_endpoint_db_dm']=str(s.simplify(db));emit('endpoint-impact-exact',db-(2*S-1/S));emit('endpoint-claimed-2S',(db-2*S).subs(S,32),'mutation',True)
zz,bb=s.symbols('z b',positive=True);primitive=2*s.asinh(zz/bb)-zz/s.sqrt(bb*bb+zz*zz)
emit('Shapiro-first-integrand',s.diff(primitive,zz)-(1/s.sqrt(bb*bb+zz*zz)+zz*zz/(bb*bb+zz*zz)**s.Rational(3,2)))
cend=4*s.asinh(s.sqrt(S*S-1))-2*s.sqrt(S*S-1)/S
cfix=cend+2*db/s.sqrt(S*S-1)
objects['Shapiro-endpoint-c1']=str(cend);objects['Shapiro-fixed-b-c1']=str(s.simplify(cfix))
emit('Shapiro-endpoint-chain',cfix-2*db/s.sqrt(S*S-1)-cend,'structural')
for v in [16,32,64]:
 rows.append(dict(id='endpoint-c1-'+str(v),category='paired_value',value=str(s.N(cend.subs(S,v),60)),negative_control=False))
 rows.append(dict(id='fixedb-c1-'+str(v),category='paired_value',value=str(s.N(cfix.subs(S,v),60)),negative_control=False))
write(out,{'engine':'SymPy','version':s.__version__,'checks':rows,'objects':objects,'scope':'Exact analytic RN exterior. Conserved b differs from a coordinate turning radius. Finite endpoint S=R/b0.'})
