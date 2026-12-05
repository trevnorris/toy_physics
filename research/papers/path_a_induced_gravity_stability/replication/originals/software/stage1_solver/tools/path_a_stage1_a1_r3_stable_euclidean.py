"""Positive Euclidean I1 quadrature and stable integration-by-parts kernels.

For guarded jobs only. Finite eigenvalues remain saved comparison estimates.
The complete quadratic tail uses Euler--Maclaurin, with explicit analytic
remainder bounds; Gauss quadrature and rounding controls are separate.
"""
import math
import numpy as np
import mpmath as mp
import sympy as sy
from path_a_stage1_a1_r3_smooth_response import SmoothTower
ld=np.longdouble

def i1_array(x):
 x=np.asarray(x,dtype=ld);ans=np.empty_like(x);zero=x==0;small=(x>0)&(x<=16);large=x>16;ans[zero]=ld(str(2*mp.log(2)));y=x[small];ans[small]=(y+2)*np.log1p(1/(y+1))-y*np.log1p(1/y)
 # Geometric expansion of integral_0^1 da db /(x+a+b), with positive remainder.
 for lower,upper,order in [(16,128,24),(128,1000,12),(1000,np.inf,7)]:
  mask=(x>lower)&(x<=upper);y=x[mask];h=1/y;v=np.zeros_like(y)
  for j in reversed(range(order)):v=h*(ld((-1)**j*(2**(j+2)-2))/ld((j+1)*(j+2))+v)
  ans[mask]=v
 return ans

class StableTower:
 def __init__(self,lam,epsilon,tail_order=64):
  self.lam=np.asarray(lam,dtype=ld);self.original=SmoothTower(lam,epsilon);self.a,self.b,self.c=[ld(str(v)) for v in self.original.center];self.J=ld(len(lam)+1);self.tail_order=tail_order
  xn,wn=np.polynomial.legendre.leggauss(tail_order);self.v=(np.asarray(xn,dtype=ld)+1)/(2*self.J);self.vw=np.asarray(wn,dtype=ld)/(2*self.J)
  n,a,b,c,x=sy.symbols('n a b c x');r=a*n*n+b*n+c+x;self.derivatives={}
  for p in range(1,6):
   num=sy.Integer(1)
   for k in range(1,8):
    num=sy.expand(sy.diff(num,n)*r-(p+k-1)*num*sy.diff(r,n))
    if k%2:self.derivatives[p,k]=sy.lambdify((n,a,b,c,x),num/r**(p+k),'numpy',cse=True)
  self.em_coeff={2:ld(1)/12,4:-ld(1)/720,6:ld(1)/30240,8:-ld(1)/1209600}
 def powers(self,x,ps):
  x=np.asarray(x,dtype=ld).reshape(-1);vv=self.v[:,None];den=self.a+self.b*vv+(self.c+x[None,:])*vv*vv;at=self.a*self.J*self.J+self.b*self.J+self.c+x;ans={}
  for p in ps:
   value=np.sum(self.vw[:,None]*vv**(2*p-2)/den**p,axis=0)+ld('.5')/at**p
   for order,coef in self.em_coeff.items():value-=coef*self.derivatives[p,order-1](self.J,self.a,self.b,self.c,x)
   ans[p]=value
  return ans
 def I1(self,x):
  xx=np.asarray(x,dtype=ld);shape=xx.shape;flat=xx.reshape(-1);vals=np.sum(i1_array(self.lam[:,None]+flat[None,:]),axis=0);p=self.powers(flat,[1,2,3,4]);vals+=p[1]-p[2]+ld(7)*p[3]/6-ld(3)*p[4]/2;return vals.reshape(shape)
 def I0(self,x):
  xx=np.asarray(x,dtype=ld);shape=xx.shape;flat=xx.reshape(-1);rr=self.lam[:,None]+flat[None,:];vals=np.sum(np.log1p(1/(rr*(rr+2))),axis=0);p=self.powers(flat,[2,3,4,5]);vals+=p[2]-2*p[3]+ld(7)*p[4]/2-6*p[5];return vals.reshape(shape)
 def tail_bounds(self):
  # Re(lambda(n+z)+x)>=a*n^2/3 on |z|<=n/4 for n>=J, x>=0.
  a,b,c=map(mp.mpf,map(str,[self.a,self.b,self.c]));J=mp.mpf(str(self.J));aeff=a+min(c,0)/J**2
  condition=a*J**2/6+c>0 and b>0
  coeff=[mp.mpf(1),-mp.mpf(1),mp.mpf(7)/6,-mp.mpf(3)/2];M=8
  rem=2*mp.zeta(M)/(2*mp.pi)**M*mp.factorial(M)*4**M*sum(abs(cp)*3**p/a**p*J**(-(2*p+M-1))/(2*p+M-1) for p,cp in enumerate(coeff,1));geom=mp.mpf(31)/15/aeff**5*(J**-10+J**-9/9)
  return {'Cauchy_domain_condition':bool(condition),'I1_tail_EM_remainder_upper':mp.nstr(rem,70),'I1_tail_geometric_remainder_upper':mp.nstr(geom,70),'scope':'Uniform x>=0 analytic remainder bounds for the displayed quadratic comparison tail. Finite mode/rounding/Gauss errors separate.'}
 def beta_integrals(self,q,mass2,order=32):
  q=ld(q);mass2=ld(mass2);center=mass2+q/4
  # Geometric panels resolve the endpoint beta=1 at scale (m0^2+lambda1)/q.
  edges=[ld(0),ld('.5')];v=ld('.1');minimum=min(ld('1e-2'),max(ld('1e-16'),(mass2+self.lam[0])/q/16))
  while v>minimum:edges.append(1-v);v/=10
  edges+=[1-v,ld(1)];edges=sorted(set(edges));xn,wn=np.polynomial.legendre.leggauss(order);xn=np.asarray(xn,dtype=ld);wn=np.asarray(wn,dtype=ld);beta=np.concatenate([(l+r)/2+(r-l)/2*xn for l,r in zip(edges[:-1],edges[1:])]);wg=np.concatenate([(r-l)/2*wn for l,r in zip(edges[:-1],edges[1:])]);x=mass2+q*(1-beta*beta)/4;E=self.I1(x);ec=self.I1(np.array([center]))[0];diff=(E-ec)/(beta*beta)
  small=beta<ld('.01')
  if np.any(small):
   an,aw=np.polynomial.legendre.leggauss(8);an=(np.asarray(an,dtype=ld)+1)/2;aw=np.asarray(aw,dtype=ld)/2;dd=q*beta[small]**2/4;diff[small]=q/4*np.sum(aw[:,None]*self.I0(center-an[:,None]*dd[None,:]),axis=0)
  return np.array([self.I1(np.array([mass2]))[0],ec,np.sum(wg*E),np.sum(wg*beta*beta*E),np.sum(wg*diff)],dtype=ld)

def zero_beta_integrals(q,mass2,order=32):
 q=ld(q);mass2=ld(mass2);center=mass2+q/4;edges=[ld(0),ld('.5')];v=ld('.1');minimum=min(ld('1e-2'),max(ld('1e-18'),max(mass2,ld(1))/q/32))
 while v>minimum:edges.append(1-v);v/=10
 edges+=[1-v,ld(1)];edges=sorted(set(edges));xn,wn=np.polynomial.legendre.leggauss(order);xn=np.asarray(xn,dtype=ld);wn=np.asarray(wn,dtype=ld);beta=np.concatenate([(l+r)/2+(r-l)/2*xn for l,r in zip(edges[:-1],edges[1:])]);wg=np.concatenate([(r-l)/2*wn for l,r in zip(edges[:-1],edges[1:])]);x=mass2+q*(1-beta*beta)/4;E=i1_array(x);ec=i1_array(np.array([center]))[0];diff=(E-ec)/beta**2;small=beta<ld('.01')
 if np.any(small):
  an,aw=np.polynomial.legendre.leggauss(8);an=(np.asarray(an,dtype=ld)+1)/2;aw=np.asarray(aw,dtype=ld)/2;xx=center-q*beta[small][None,:]**2*an[:,None]/4;diff[small]=q/4*np.sum(aw[:,None]*np.log1p(1/(xx*(xx+2))),axis=0)
 return np.array([i1_array(np.array([mass2]))[0],ec,np.sum(wg*E),np.sum(wg*beta*beta*E),np.sum(wg*diff)],dtype=ld)

def stable_kernel(q,A1,poly,mom,ch):
 e1,ec,J0,J2,D=mom;p0,p2,p4=poly
 if ch==0:return q*((A1/2-2*(p0+p2+p4))*e1+2*p0*(ec-D)+2*p2*J0+6*p4*J2)
 return q*((A1+12*(p0+p2+p4))*e1-12*p0*(ec-D)-12*p2*J0-36*p4*J2)
