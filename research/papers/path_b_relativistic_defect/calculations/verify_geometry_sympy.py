#!/usr/bin/env python3
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common import *
import sympy as s
root,out=cli();guarded();rows=[];objects={}
def emit(n,e,cat='algebraic',neg=False):rows.append(dict(id=n,category=cat,value=str(s.simplify(e)),negative_control=neg))
N,vol,alpha=s.symbols('N volume alpha',positive=True);b=s.symbols('b1:4');grad=s.symbols('u1:4');p,ud=s.symbols('p ud');V=s.symbols('V');beta=sum(bi*di for bi,di in zip(b,grad))
lag=vol*(ud-beta)**2/(2*N)-N*vol*V;vel=s.solve(s.diff(lag,ud)-p,ud)[0];H=s.expand((p*ud-lag).subs(ud,vel));objects['scalar_H']=str(H);emit('ADM-real-scalar',H-(N*p*p/(2*vol)+p*beta+N*vol*V))
vels=s.symbols('d1:4');Pi=s.symbols('P1:4');ginv=s.symbols('q1:4',positive=True);F12,F13,F23=s.symbols('F12 F13 F23');F=s.Matrix([[0,F12,F13],[-F12,0,F23],[-F13,-F23,0]])
sh=[sum(b[j]*F[j,i] for j in range(3)) for i in range(3)];le=vol/(2*alpha*N)*sum(ginv[i]*(vels[i]-sh[i])**2 for i in range(3))-N*vol/alpha*sum(F[i,j]**2*ginv[i]*ginv[j]/2 for i in range(3) for j in range(i+1,3))
sol={vels[i]:alpha*N*Pi[i]/(vol*ginv[i])+sh[i] for i in range(3)};he=s.expand((sum(Pi[i]*vels[i] for i in range(3))-le).subs(sol));expected=alpha*N/(2*vol)*sum(Pi[i]**2/ginv[i] for i in range(3))+sum(Pi[i]*sh[i] for i in range(3))+N*vol/(2*alpha)*sum(F[i,j]**2*ginv[i]*ginv[j] for i in range(3) for j in range(i+1,3))
emit('ADM-Maxwell',he-expected);objects['Maxwell_H']=str(he)
ri,ii,rj,ij,pr,pi,theta,weight=s.symbols('Ri Ii Rj Ij Pr Pi theta beta',real=True)
link=weight*(pr*(rj*s.cos(theta)-ij*s.sin(theta))+pi*(rj*s.sin(theta)+ij*s.cos(theta))-pr*ri-pi*ii)
left=-ii*s.diff(link,ri)+ri*s.diff(link,ii)-pi*s.diff(link,pr)+pr*s.diff(link,pi)+s.diff(link,theta)
right=-ij*s.diff(link,rj)+rj*s.diff(link,ij)-s.diff(link,theta)
emit('shift-local-Gauss-left',left);emit('shift-local-Gauss-right',right);emit('bad-link-no-connection',left.subs(theta,0)-s.diff(link,theta).subs({theta:0,weight:1,pr:2,pi:1,rj:3,ij:5}),'mutation',True)
dx,dy,dz=s.symbols('Dx Dy Dz');ax,ay,az=s.symbols('Ax Ay Az');curl=s.Matrix([dy*az-dz*ay,dz*ax-dx*az,dx*ay-dy*ax]);emit('cubic-div-curl',s.Matrix([dx,dy,dz]).dot(curl));emit('bad-curl-sign',s.Matrix([dx,dy,dz]).dot(curl+s.Matrix([2*dz*ay,0,0])).subs({dx:1,dz:2,ay:3}),'mutation',True)
h=s.symbols('h',real=True);q=s.symbols('q1:4',positive=True);vg=s.sqrt(q[0]*q[1]*q[2]);L=vg*(ud*ud-sum(grad[i]**2/q[i] for i in range(3)))/2
Hv=p*p/(2*vg)+vg*sum(grad[i]**2/q[i] for i in range(3))/2;subs={q[0]:1+h,q[1]:1-h,q[2]:1};stress=[2*s.diff(L,x)/vg for x in q]
work=-vg*(stress[0]-stress[1])/2
emit('TT-scalar-densitized-work',s.diff(Hv.subs(subs),h)-work.subs(ud,p/vg).subs(subs))
EML=vg/(2*alpha)*sum(vels[i]**2/q[i] for i in range(3))-vg/(2*alpha)*sum(F[i,j]**2/(q[i]*q[j]) for i in range(3) for j in range(i+1,3))
EMH=alpha/(2*vg)*sum(Pi[i]**2*q[i] for i in range(3))+vg/(2*alpha)*sum(F[i,j]**2/(q[i]*q[j]) for i in range(3) for j in range(i+1,3))
workEM=-(s.diff(EML,q[0])-s.diff(EML,q[1]));emit('TT-Maxwell-densitized-work',s.diff(EMH.subs(subs),h)-workEM.subs({vels[i]:alpha*q[i]*Pi[i]/vg for i in range(3)}).subs(subs))
t,x,y,z=s.symbols('t x y z');coords=[t,x,y,z];B=s.symbols('Bg');met=s.Matrix([[1,-B*y/2,B*x/2,0],[-B*y/2,-1,0,0],[B*x/2,0,-1,0],[0,0,0,-1]])
inv=met.inv();at={x:0,y:0};vel=s.symbols('vx vy vz');four=[1,*vel]
Gamma=lambda a,b,c:s.simplify(sum(inv[a,d]*(s.diff(met[d,c],coords[b])+s.diff(met[d,b],coords[c])-s.diff(met[b,c],coords[d]))/2 for d in range(4))).subs(at)
for i,target in enumerate([-B*vel[1],B*vel[0],0],1):
 acc=-sum(Gamma(i,j,k)*four[j]*four[k] for j in range(4) for k in range(4))+vel[i-1]*sum(Gamma(0,j,k)*four[j]*four[k] for j in range(4) for k in range(4));emit('shift-geodesic-'+str(i),acc-target)
kv=s.symbols('kx ky kz');hv=s.symbols('hx hy hz');dot=sum(kv[i]*hv[i] for i in range(3));kk=sum(k*k for k in kv)
# Direct Fourier-space linearized Ricci contraction for stationary h_0i.
sg=[1,-1,-1,-1];mom=[0,*kv];ht=s.zeros(4)
for i in range(3):ht[0,i+1]=ht[i+1,0]=hv[i]
for i in range(1,4):
 Ric=(sum(sg[d]*(-mom[d]*mom[0]*ht[d,i]-mom[d]*mom[i]*ht[d,0]) for d in range(4))+sum(sg[d]*mom[d]**2 for d in range(4))*ht[0,i])/2
 emit('Einstein-shift-'+str(i),Ric-(-kk*hv[i-1]+kv[i-1]*dot)/2)
r=s.symbols('r',positive=True);pulse=s.Function('pulse');kernel=pulse(t-r)/r
emit('retarded-wave-away-source',s.diff(kernel,t,2)-s.diff(r*r*s.diff(kernel,r),r)/r**2);emit('Green-flux',s.limit(r*r*s.diff(1/(4*s.pi*r),r),r,0)+1/(4*s.pi))
emit('metric-determinant',met.det()+1+B*B*(x*x+y*y)/4)
write(out,{'engine':'SymPy','version':s.__version__,'checks':rows,'objects':objects,'scope':'Local ADM Legendre transforms, link Ward identities, metric work and exact origin geodesics; not a dynamical Einstein solver.'})
