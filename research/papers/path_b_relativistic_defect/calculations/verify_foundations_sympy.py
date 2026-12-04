#!/usr/bin/env python3
"""New local algebra only: no historical producer imports or field evolution."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common import *
import sympy as s
root,out=cli();guarded();rows=[];objects={}
def emit(name,expr,category='algebraic',negative=False):
 v=s.simplify(expr);v=s.N(v,60) if v.is_number and v.has(s.exp) else v;rows.append(dict(id=name,category=category,value=str(v),negative_control=negative));return v
def obj(name,expr):objects[name]=str(expr)
R=s.Rational
L=s.Matrix([0,1,0,0]);T=s.Matrix([0,0,1,0]);M=s.Matrix([1,0,0,0]);Q=s.Matrix([0,0,0,1])
f=(M+L)/2-T;mu=-L;h=M+2*L-T;c=L-T;A=M+L-Q-T;mu0=M+L-2*Q;G=-M+3*L-2*T;D=M-L-2*T
dim=[('chi-kinetic',2*f-2*L,D),('chi-potential',2*mu+2*f,D),('Phi-kinetic',2*f-2*L,D),('trapping',2*mu+2*f,D),('Maxwell',2*A-2*L-mu0,D),('energy',D+3*L,M+2*L-2*T),('Noether-number',2*f-L+3*L-h-c,s.zeros(4,1)),('alpha',mu0+2*Q+2*f-2*h-2*mu,s.zeros(4,1)),('kappa',G+2*f-4*c,s.zeros(4,1)),('action',D+3*L+T,h)]
for name,x,y in dim:emit('dim-'+name,(x-y).dot(x-y),'dimensional');objects['dim-'+name]={'actual':list(map(str,x)),'target':list(map(str,y))}
for name,x,y in dim[:3]:emit('bad-dim-'+name,(x+L-y).dot(x+L-y),'mutation',True)
r,eta,alpha,w,a,u,f0=s.symbols('r eta alpha w a u f',positive=True)
up,upp,fp,fpp,ap,app=s.symbols('up upp fp fpp ap app')
lag=r*r*(-up**2/2-(u*u-1)**2/(8*eta**2)-fp**2+((w-a)**2-u*u)*f0*f0+ap*ap/(2*alpha))
def dr(x):return s.diff(x,r)+s.diff(x,u)*up+s.diff(x,up)*upp+s.diff(x,f0)*fp+s.diff(x,fp)*fpp+s.diff(x,a)*ap+s.diff(x,ap)*app
for name,q,dq,factor,eq in [('u',u,up,-r*r,upp+2*up/r-u*(u*u-1)/(2*eta**2)-2*u*f0*f0),('f',f0,fp,-2*r*r,fpp+2*fp/r+((w-a)**2-u*u)*f0),('a',a,ap,r*r/alpha,app+2*ap/r+2*alpha*(w-a)*f0*f0)]:
 el=(dr(s.diff(lag,dq))-s.diff(lag,q))/factor;obj('EL-'+name,el);emit('EL-'+name,el-eq)
rr,ii,rt,it,rtt,itt,Vp=s.symbols('R I Rt It Rtt Itt Vprime',real=True)
J=2*(ii*rt-rr*it);divJ=2*(ii*rtt-rr*itt);emit('Noether-off-shell',divJ-(ii*(2*rtt+2*Vp*rr)-rr*(2*itt+2*Vp*ii)),'structural')
la,Igrad,IE,Ipot,Ikin=s.symbols('lambda Igrad IE Ipot Ikin',positive=True)
Ls=(Ikin-Ipot)/la**3+(IE-Igrad)/la
virial=s.diff(Ls,la).subs(la,1);obj('Derrick',virial);emit('Derrick-stress',virial-(Igrad-IE+3*Ipot-3*Ikin))
wf,qq=s.symbols('w Q');lg=s.Function('L')(wf);energy=wf*s.diff(lg,wf)-lg
emit('first-law',s.diff(energy,wf)-wf*s.diff(lg,wf,2));emit('Legendre-Gauss',((Igrad+Ipot+Ikin+IE)+(Ikin-Igrad-Ipot+IE))-2*(Ikin+IE),'structural')
v,E,S=s.symbols('v E S',real=True);gam=1/s.sqrt(1-v*v)
boost=s.Matrix([[gam,gam*v],[gam*v,gam]]);tensor=boost*s.diag(E,S)*boost.T/gam
emit('boost-energy',tensor[0,0]-gam*(E+v*v*S));emit('boost-momentum',tensor[0,1]-gam*v*(E+S))
Ee,Em=s.symbols('Ee Em');emit('Poincare-cancellation',(Ee+Ee/3)+(Em-Ee/3)-(Ee+Em),'structural');emit('EM-four-thirds',tensor[0,1].subs(S,E/3)/(gam*v*E)-R(4,3))
emit('bad-uncancelled-stress',((Ee+Ee/3)+Em-(Ee+Em)).subs(Ee,3),'mutation',True)
AA,BB=s.symbols('A B',positive=True);grad,kin,pot,em=s.symbols('grad kin pot em')
for name,term,target in [('gradient',AA*BB*(BB**2*grad)/BB**3,AA*grad),('kinetic',BB**3/AA*(AA**2*kin)/BB**3,AA*kin),('potential',AA*BB**3*pot/BB**3,AA*pot),('electric',BB/AA*(AA**2*BB**2*em)/BB**3,AA*em)]:emit('uniform-'+name,term-target,'structural')
emit('uniform-charge',BB**3/AA*AA/BB**3-1,'structural');emit('uniform-radius',1/BB-1/BB,'structural')
U=s.symbols('U');slope=s.diff(s.log(AA*BB**2).subs({AA:s.exp(-U),BB:s.exp(U)}),U)/s.diff(s.log(AA/BB).subs({AA:s.exp(-U),BB:s.exp(U)}),U)
obj('s_cov',slope);emit('surface-exponent',slope+R(1,2))
mass,q2=s.symbols('m q2');F=1-2*mass/r+q2/r**2;mk=r*r*s.diff(F,r)/2
emit('RN-Komar-tail',mass-mk-q2/r);emit('RN-ADM-tail',mass-r*(1-F)/2-q2/(2*r))
rho,z,k,g,C=s.symbols('rho z k g C',positive=True);radius=s.sqrt(rho*rho+z*z);phi=C/radius*s.exp(k*g*(z-radius)/2);W=s.exp(-k*g*z)
emit('curved-Gauss',s.diff(rho*W*s.diff(phi,rho),rho)/rho+s.diff(W*s.diff(phi,z),z))
series=s.series(phi,g,0,3).removeO();obj('Gauss-series',series)
# Extract the g^2 electric field from the computed series, then average
# on a spherical shell: mu=cos(theta), rho=r sqrt(1-mu^2), z=r mu.
mu=s.symbols('mu',real=True);rad=s.symbols('shell_r',positive=True)
Ez2=-s.diff(series.coeff(g,2).expand(),z)
shell=s.simplify(Ez2.subs({rho:rad*s.sqrt(1-mu**2),z:rad*mu}))
mean=s.simplify(s.integrate(shell,(mu,-1,1))/2)
obj('Gauss-Ez2-shell',shell);obj('Gauss-Ez2-shell-mean',mean)
emit('Gauss-uniform-field',mean-k*k*C/4)
qn,er=s.symbols('Qnet Erest',positive=True)
force=s.simplify(-g*qn*mean.subs(C,alpha*qn/(4*s.pi))/er)
obj('boundary-relative-acceleration',force)
emit('boundary-force',force+(k/2)**2*g*alpha*qn**2/(4*s.pi*er))
emit('Gauss-second-order',s.expand(series).coeff(g,2)-k*k*C*(z-radius)**2/(8*radius))
emit('bad-flat-Gauss',((s.diff(rho*W*s.diff(C/radius,rho),rho)/rho+s.diff(W*s.diff(C/radius,z),z)).subs({rho:3,z:4,k:2,g:1,C:1})), 'mutation',True)
write(out,{'engine':'SymPy','version':s.__version__,'checks':rows,'objects':objects,'scope':'Exact local scalar variational and integrated scaling identities. No numerical field solve.'})
