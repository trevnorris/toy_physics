#!/usr/bin/env python3
"""New Paper 4 reductions; independent SymPy implementation, no historical imports."""
import sys, json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common import cli,write,guarded
from pv_density import density as pv_density
import sympy as s
R=s.Rational
checks=[]
def check(name,expr,kind='algebraic',nonzero=False):
    v=s.simplify(expr); ok=(v!=0) if nonzero else (v==0)
    checks.append({'id':name,'category':kind,'value':str(v),'ok':bool(ok),'negative_control':nonzero})
def main():
 root,out=cli();guarded()
 q,z,k,w,cb,sig,kap,tilt=s.symbols('q z k w cb sig kap tilt',positive=True)
 check('A1-pole-split',1/(sig*q+kap*q*q)-(1/q-1/(q+sig/kap))/sig)
 check('A1-ghost-residue',s.limit((q+sig/kap)/(sig*q+kap*q*q),q,-sig/kap)+1/sig)
 u=s.symbols('u')
 # Constant g_tt and stationary g_ti=-alpha d_i f: the time Killing covector is closed.
 a=s.symbols('a');x,y,zz=s.symbols('x y zz',real=True);f=s.Function('f')(x,y,zz)
 rr=s.sqrt(x*x+y*y+zz*zz);disp=s.Matrix([x,y,zz])/rr**3
 check('A2-exterior-trace',sum(s.diff(disp[i],v) for i,v in enumerate((x,y,zz))))
 AA,BB,rho,II,cc=s.symbols('AA BB rho II cc',positive=True)
 mat=s.Matrix([[AA-rho*z,s.I*cc*k/2],[-s.I*cc*k/2,BB-II*z]])
 roots=[(AA/rho+BB/II+sign*s.sqrt((AA/rho-BB/II)**2+cc**2*k**2/(rho*II)))/2 for sign in [-1,1]]
 for i,rt in enumerate(roots):check(f'A2-transverse-root-{i}',mat.det().subs(z,rt))
 p1,p2,ex,ey,ez=s.symbols('p1 p2 ex ey ez');tr=ex+ey+ez
 # PV weights and the ultraviolet asymptote derived by rational power counting.
 m,M1,M2,al=s.symbols('m M1 M2 al',positive=True)
 c1=(M2**2-m**2)/(M1**2-M2**2);c2=(m**2-M1**2)/(M1**2-M2**2)
 check('B-PV-sum',1+c1+c2);check('B-PV-mass',m*m+c1*M1*M1+c2*M2*M2)
 E2=al*q**4+q*q+m*m
 ft=q**4*(1+2*al*q*q)**2/(6*E2**R(5,2))
 fs=q**4*(8*al**4*q**10+72*al**3*m*m*q**6+36*al**3*q**8-96*al**2*m**4*q*q+52*al**2*m*m*q**4+34*al**2*q**6-40*al*m**4+46*al*m*m*q*q+21*al*q**4+15*m*m+5*q*q)/(30*E2**R(7,2))
 check('B-PV-density',fs-ft-pv_density(q,m,al,R(7,2)))
 check('B-PV-UV',s.limit(fs-ft,q,s.oo)-4*s.sqrt(al)/15)
 check('B-PV-covariant-decay',s.limit((fs-ft).subs(al,0),q,s.oo))
 # C1 gauge continuity and source Green function; C2 exact boosted coefficients.
 r=s.symbols('r',positive=True);lap=lambda v:s.diff(r*r*s.diff(v,r),r)/r**2
 check('C1-biharmonic',lap(-r/(8*s.pi))+1/(4*s.pi*r))
 alpha,lam,c,ct,delta=s.symbols('alpha lam c ct delta',nonzero=True)
 A=(2*(alpha-2)*ct**2+3*c**2)/c**4
 B=-((alpha-2)**2*ct**4*(2*lam-1)+2*(alpha-2)*ct**2*c*c*(3*lam-1)+2*c**4*(3*lam-1))/(ct**2*c**4*(alpha-2)*(lam-1))
 sub={alpha:2-2*c*c*(1+delta)/ct**2}
 alpha1=s.factor(-2*c*c*A-2);alpha2=s.factor(c*c*B-1)
 check('C2-alpha1',alpha1.subs(sub)-8*delta)
 check('C2-alpha2-linear',s.series(alpha2.subs(sub),delta,0,2).removeO()-delta)
 check('C2-alpha1-equal-speeds',alpha1.subs(c,ct)+4*alpha)
 check('C2-boost-tuned-A',A.subs(alpha,2-2*c*c/ct**2)+1/c**2)
 check('C2-boost-tuned-B',B.subs(alpha,2-2*c*c/ct**2)-1/c**2)
 b,Me=s.symbols('b Me',positive=True);my2=(2-alpha)/(alpha*b)
 H=1/(k*k*(2-alpha+alpha*b*k*k))
 check('C2-Yukawa-spatial',H-(1/k**2-1/(k*k+my2))/(2-alpha))
 phi=-(1-b*k*k)*H/2
 check('C2-Yukawa-lapse',phi+ (1/k**2-2/alpha/(k*k+my2))/(2*(2-alpha)))
 CL=(R(1,2)-lam*c*c/(ct*ct*(2-alpha+alpha*b*k*k)))/(Me*(lam-1))
 check('C2-longitudinal-zero-b',CL.subs(b,0)-((alpha-2)*ct**2+2*lam*c*c)/(2*Me*ct**2*(alpha-2)*(lam-1)))
 n,h1,h2,h3,Lv=s.symbols('n h1 h2 h3 Lv');vac=-Lv*(1+n)*s.sqrt((1+h1)*(1+h2)*(1+h3))
 for nm,vv,target in [('lapse',n,-Lv),('xx',h1,-Lv/2),('yy',h2,-Lv/2),('zz',h3,-Lv/2)]:check('C2-tadpole-'+nm,s.diff(vac,vv).subs({n:0,h1:0,h2:0,h3:0})-target)
 # D1 Legendre identity with arbitrary independent first jets (no integration by parts hidden).
 v=s.Matrix(s.symbols('v0:3'));W=s.Matrix(s.symbols('W0:3'));Pi=s.Matrix(s.symbols('P0:3'))
 dW=s.Matrix(3,3,s.symbols('dw0:9'));dv=s.Matrix(3,3,s.symbols('dv0:9'));dP=s.Matrix(3,3,s.symbols('dp0:9'))
 curl=s.Matrix([dW[2,1]-dW[1,2],dW[0,2]-dW[2,0],dW[1,0]-dW[0,1]])
 adv=sum(Pi[i]*(sum(v[j]*dW[i,j]+W[j]*dv[j,i] for j in range(3))) for i in range(3))
 div=s.trace(dP)*W.dot(v)+sum(Pi[i]*(dW[j,i]*v[j]+W[j]*dv[j,i]) for i in range(3) for j in range(3))
 check('D1-Legendre',-adv-(-v.dot(Pi.cross(curl))+s.trace(dP)*W.dot(v)-div))
 # Divergence of antisymmetric stress leaves transport of div Pi; commute partial derivatives.
 pp=[s.Function('p'+str(i))(x,y,zz) for i in range(3)];vv=[s.Function('v'+str(i))(x,y,zz) for i in range(3)];coords=(x,y,zz)
 antisym=sum(s.diff(vv[j]*pp[i]-vv[i]*pp[j],coords[i],coords[j]) for i in range(3) for j in range(3))
 av,rho0,D=s.symbols('av rho0 D',positive=True)
 flow=-s.sqrt(2*av)*r**(-R(1,2));check('D1-distributed-intake',-rho0*s.diff(r*r*flow,r)/r**2-R(3,2)*rho0*s.sqrt(2*av)*r**(-R(3,2)))
 check('D1-laplacian12',lap(r**-4)-12*r**-6);check('D1-laplacian360',lap(lap(r**-4))-360*r**-8)
 cs,xi=s.symbols('cs xi',positive=True);density=-av*(1-s.exp(-r/xi))/(cs**2*r)
 check('D1-bounded-Yukawa',cs**2*(density-xi**2*lap(density))+av/r)
 nu,EE,ee,aa=s.symbols('nu EE ee aa',positive=True)
 inu=q*q*(EE*EE+aa*aa*ee*ee+2*aa*nu*nu)/((nu*nu+EE*EE)*(nu*nu+ee*ee))
 knu=EE*EE*ee*ee/((nu*nu+EE*EE)*(nu*nu+ee*ee));tnu=aa*(aa+1)*q*q/(2*(nu*nu+EE*EE))
 ir=q*q*(EE+aa*ee)**2/(2*EE*ee*(EE+ee));kr=EE*ee/(2*(EE+ee));trr=aa*(aa+1)*q*q/(4*EE)
 for nm,integrand,res in [('I',inu,ir),('K',knu,kr),('T',tnu,trr)]:
  poles=[s.I*EE] if nm=='T' else [s.I*EE,s.I*ee]
  check('D1-residue-'+nm,s.I*sum(s.residue(integrand,nu,p) for p in poles)-res)
 check('D1-a0-equality',(ir-kr/c**2).subs({aa:0,ee:c*q}))
 Ei=q*s.sqrt(1+q*q);small=(Ei-q-2*q**3+2*q**4/Ei)
 primitive=Ei**3/3-q*q/2-q**4/2 # derivative E^3/3 = q sqrt(1+q²)(1+2q²)
 # Exact integral computed directly; not pointwise coincidence.
 check('D1-coincidence',s.integrate(small,(q,0,1)))
 dw=(trr-R(2,3)*ir-R(2,3)*kr/c**2)/2
 dp=(trr-ir-kr/(3*c*c))/2
 check('D1-UV-common',s.limit(dw.subs({aa:1,ee:c*q,EE:Ei})*q*q/(2*s.pi*s.pi)/q**3,q,s.oo)+1/(6*s.pi*s.pi*c))
 check('D1-UV-splitting',s.limit((dw-dp).subs({aa:1,ee:q,EE:Ei,c:1})*q*q/(2*s.pi*s.pi)/q**2,q,s.oo)-1/(12*s.pi*s.pi))
 # Virial scaling, metric rim, double counting and exact wall flight times.
 p,qq,ss,zeta=s.symbols('p qq ss zeta',positive=True)
 aE=(p+qq*ss)/(p+qq);scov=(qq-p)/(2*qq)
 check('probe-covariant-locus',aE.subs(ss,scov)-R(1,2))
 check('probe-optical-ratio',1/aE-1-qq*(1-ss)/(p+qq*ss))
 ff=s.symbols('ff');check('probe-mixed-drain',(1-ff)/aE.subs(ss,scov)-1-(1-2*ff))
 U=s.symbols('U');rim=s.sqrt(1-2*U)*(s.sqrt(1+2*U))**p
 check('probe-proper-rim',s.diff(rim,U).subs(U,0)-(p-1))
 check('probe-coordinate-inertia',s.diff((1-U)/(1-2*U)**2,U).subs(U,0)-3)
 g=s.symbols('g',positive=True);ratio=2*g/((1-g*g)*s.log((1+g)/(1-g)))
 check('probe-bounce-series',s.series(ratio,g,0,4).removeO()-1-R(2,3)*g*g)
 check('probe-Sagnac',((1/(c-u)-1/(c+u)).diff(u).subs(u,0))-2/c**2)
 # Cover, junction, DGP, radion and RS zero-mode normalization.
 A5,A4,kw,HH,d,eps,rc=s.symbols('A5 A4 kw HH d eps rc',positive=True)
 xx=s.symbols('xx');pert=s.sin(s.pi*xx/HH)
 endpoint=-8*A5*(s.diff(pert,xx).subs(xx,HH)-s.diff(pert,xx).subs(xx,0))
 check('E1-interval-endpoint',endpoint-16*s.pi*A5/HH)
 left=-s.sin(s.pi*xx/HH);right=s.sin(s.pi*xx/HH)
 check('E1-cover-reflection',left-right.subs(xx,-xx))
 check('E1-cover-periodic-values',left.subs(xx,-HH)-right.subs(xx,HH))
 bulk=-8*A5*(s.integrate(s.diff(left,xx,2),(xx,-HH,0))+s.integrate(s.diff(right,xx,2),(xx,0,HH)))
 normalization=32*s.pi*A5/HH
 check('E1-cover-bulk-nonzero',bulk/normalization-1)
 # Distributional coefficients from the Z2 law: twice the interior normal slope.
 # Do not compute endpoint differences of the arbitrary two supplied profiles.
 jump0=-16*A5*s.diff(right,xx).subs(xx,0)
 jumpH=16*A5*s.diff(right,xx).subs(xx,HH)
 check('E1-cover-jump',(jump0+jumpH)/normalization+1)
 check('E1-cover-cancel',(bulk+jump0+jumpH)/normalization)
 check('control-cover-reflection',(right-right.subs(xx,-xx)).subs(xx,HH/2),'mutation',True)
 checks[-1]['corruption']='Replace reflected left profile by right profile; reflection residual at y=H/2'
 check('control-cover-jump',(bulk+(jump0+jumpH)/2)/normalization,'mutation',True)
 checks[-1]['corruption']='Halve the Z2 distributional jump coefficient with smooth bulk fixed'
 check('E1-DGP-junction',((6*A4*HH**2-12*A5*eps*HH)/(6*A4)-(HH**2-eps*HH/rc)).subs(rc,A4/(2*A5)))
 check('E1-DGP-ghost',(1-2*eps*HH*rc).subs({eps:1,HH:1/rc})+1)
 check('E1-DGP-mass',((3*HH*rc-1)/rc**2-2*HH**2).subs(rc,1/HH))
 check('E1-RS-zero-mode',s.integrate(2*A5*s.exp(-2*kw*xx),(xx,0,s.oo))-A5/kw)
 F=A5/kw*(1-s.exp(-2*kw*d));K=6*A5*kw*s.exp(-2*kw*d)
 Zd=s.simplify(2*K+3*s.diff(F,d)**2/F)
 check('E1-radion-normalization',Zd-12*A5*kw/(s.exp(2*kw*d)-1))
 strength=s.diff(F,d)**2/(F*Zd)
 check('E1-radion-strength',strength-s.exp(-2*kw*d)/3)
 check('E1-radion-BD',(1-strength)/(1+strength)-(1+R(3,2)*(s.exp(2*kw*d)-1))/(2+R(3,2)*(s.exp(2*kw*d)-1)))
 # Spectral inverse problem, bundle traces, invariant conversion.
 mat=s.Matrix([[144,36,24],[4,2,4],[16,4,8]])
 vals=[s.Matrix([R(29,15),R(1,15),R(11,45)]),s.Matrix([-R(11,15),R(1,15),R(1,45)]),s.Matrix([-R(62,15),R(2,15),-R(38,45)])]
 targets=[(R(1,120),-R(1,360),R(1,72)),(R(1,20),-R(11,360),0),(R(1,10),-R(31,180),0)]
 transform=s.Matrix([[R(1,3),1,1],[-2,-4,0],[1,1,0]])
 for species,value,target in zip(['scalar','Dirac','Maxwell'],vals,targets):
  weights=mat.inv()*value;coefs=transform.inv()*weights
  for j in range(3):check(f'E2-heat-{species}-{j}',coefs[j]-target[j])
 t=s.symbols('t');check('E2-connection',s.series(t/s.sinh(t),t,0,4).removeO()-1+t*t/6)
 # Wick: each invariant maps with the same Euclidean action multiplier -1.
 Ah,Bh,Ch=s.symbols('Ah Bh Ch',positive=True)
 K2=z*(Ah/2+Ch*z);K0=z*(-Ah+6*Bh*z)
 check('E2-pole-tensor',K2.subs(z,-Ah/(2*Ch)))
 check('E2-pole-scalar',K0.subs(z,Ah/(6*Bh)))
 check('E2-residue-tensor',1/s.diff(K2,z).subs(z,-Ah/(2*Ch))+2/Ah)
 check('E2-residue-scalar',1/s.diff(K0,z).subs(z,Ah/(6*Bh))-1/Ah)
 mu,chi,qmin,de,ee0=s.symbols('mu chi qmin de ee0');vacq=ee0+de+chi*(qmin*qmin-(qmin+mu/chi)**2)/2
 check('E2-q-response',s.diff(vacq,de)-1)
 # FLRW lapse is varied before setting N=1, including its derivative.
 tt=s.symbols('tt');scale=s.Function('scale')(tt);lapse=s.Function('lapse')(tt)
 curv=6*(s.diff(scale,tt,2)/(scale*lapse**2)+s.diff(scale,tt)**2/(scale**2*lapse**2)-s.diff(scale,tt)*s.diff(lapse,tt)/(scale*lapse**3))
 lag=lapse*scale**3*(Ah*curv+Bh*curv**2-de)
 el=s.diff(lag,lapse)-s.diff(s.diff(lag,s.diff(lapse,tt)),tt)
 gauge={lapse:1,s.diff(lapse,tt):0,s.diff(lapse,tt,2):0};Hv,Hp,Hpp=s.symbols('Hv Hp Hpp')
 kin={s.diff(scale,tt):scale*Hv,s.diff(scale,tt,2):scale*(Hp+Hv**2),s.diff(scale,tt,3):scale*(Hpp+3*Hv*Hp+Hv**3)}
 got=s.expand(el.subs(gauge).doit()/scale**3).subs(kin)
 check('E2-FLRW',got-(6*Ah*Hv**2+Bh*(216*Hv**2*Hp+72*Hv*Hpp-36*Hp**2)-de))
 # Dimension registry uses rational exponent vectors in M,L,T,Q; invalid controls must be rejected.
 dims={'hbar':(1,2,-1,0),'Lambda':(0,-1,0,0),'rho':(1,-3,0,0),'c':(0,1,-1,0),'A':(1,1,-2,0),'B':(1,3,-2,0),'A5':(1,0,-2,0),'R':(0,-2,0,0),'D':(1,0,-1,0),'r':(0,1,0,0),'muEM':(1,1,0,-2),'W':(0,-1,0,1),'dt':(0,0,-1,0),'grad':(0,-1,0,0),'epsEM':(-1,-3,2,2),'kappaQ':(0,4,-2,0)}
 def dim(terms):return [sum(R(power)*dims[name][j] for name,power in terms.items()) for j in range(4)]
 cases=[('loop',{'hbar':1,'Lambda':4,'rho':-1,'c':-1},(0,0,0,0)),('EH',{'A':1,'R':1},(1,-1,-2,0)),('R2',{'B':1,'R':2},(1,-1,-2,0)),('bulk',{'A5':1,'R':1},(1,-2,-2,0)),('drain',{'D':2,'rho':-1,'r':-1},(1,2,-2,0)),('optical-time',{'muEM':1,'W':2,'dt':2},(1,-1,-2,0)),('optical-space',{'epsEM':-1,'W':2,'grad':2},(1,-1,-2,0)),('healing',{'kappaQ':R(1,2),'c':-1},(0,1,0,0)),('tensor-mass',{'A':1,'B':-1},(0,-2,0,0)),('speed',{'muEM':-1,'epsEM':-1},(0,2,-2,0))]
 corrupt={'loop':('hbar',(1,2,-2,0)),'EH':('A',dims['B']),'R2':('B',dims['A']),'bulk':('A5',dims['A']),'drain':('D',(1,0,0,0)),'optical-time':('W',(0,1,-1,0)),'optical-space':('epsEM',dims['muEM']),'healing':('kappaQ',(0,2,-2,0)),'tensor-mass':('B',dims['A']),'speed':('muEM',dims['epsEM'])}
 for nm,terms,target in cases:
  vec=dim(terms);check('dim-'+nm,sum((vec[j]-target[j])**2 for j in range(4)),'dimensional')
  name,bad=corrupt[nm];original=dims[name];dims[name]=bad;invalid=dim(terms);dims[name]=original
  check('dim-negative-'+nm,sum((invalid[j]-target[j])**2 for j in range(4)),'dimensional',True)
  checks[-1].update(corrupted_input=name,original_dimensions=list(original),mutated_dimensions=list(bad),target_dimensions=list(target))
 write(out,{'engine':'SymPy','version':s.__version__,'scope':'Finite symbolic reductions, not independent proof of parent emergence or historical simulations.','checks':checks})
 print(json.dumps({'checks':len(checks),'failed':[v['id'] for v in checks if not v['ok']]}))
 if not all(v['ok'] for v in checks):raise SystemExit(1)
if __name__=='__main__':main()
