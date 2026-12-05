"""R3-smooth loop evaluator with a complete quadratic spectral tail.

Finite mesh modes are estimates. The analytic comparison tail has an explicit
error envelope; it is never silently truncated. Import from guarded jobs only.
"""
import math
import numpy as np
import mpmath as mp
from scipy.integrate import quad_vec

class SmoothTower:
 def __init__(self,eigenvalues,epsilon):
  self.lam=np.array(eigenvalues,dtype=np.longdouble);self.N=len(self.lam);self.eps=mp.mpf(str(epsilon));self.aa=self.eps/(1+self.eps);self.L=2*mp.asinh(1/mp.sqrt(self.aa));self.a=(mp.pi/self.L)**2
  a=self.a;aa=self.aa;N=self.N;self.lower=(a,2*a,a-2);self.upper=(a,4*a+8*aa,a*(6+mp.mpf(4)/(N+1)+mp.mpf(1)/(N+1)**2)+8*aa);self.center=tuple((u+l)/2 for u,l in zip(self.upper,self.lower));self.mom=np.array([[float(mp.beta(l+mp.mpf('.5'),n+1)/(2*4**n*n)) for n in range(1,25)] for l in range(3)],dtype=np.longdouble)
 def tail_trace(self,x,which='center'):
  a,b,c=getattr(self,which);delta=mp.sqrt(b*b-4*a*(c+x));rp=(b+delta)/(2*a);rm=(b-delta)/(2*a);start=self.N+1
  if delta==0:return mp.polygamma(1,start+rp)/a
  return (mp.digamma(start+rp)-mp.digamma(start+rm))/delta
 def tail_I0(self,x,which='center'):
  a,b,c=getattr(self,which);start=self.N+1
  def logdet(y):
   delta=mp.sqrt(b*b-4*a*(c+y));return mp.loggamma(start+(b+delta)/(2*a))+mp.loggamma(start+(b-delta)/(2*a))
  return logdet(x)-2*logdet(x+1)+logdet(x+2)
 def tail_I1(self,x,which='center'):
  return mp.quad(lambda v:v*self.tail_trace(x+v,which),[0,1])+mp.quad(lambda v:(2-v)*self.tail_trace(x+v,which),[1,2])
 def I1(self,m2):
  xx=self.lam+np.longdouble(str(m2));large=xx>16;vals=np.empty_like(xx);x=xx[large];vals[large]=sum(np.longdouble((-1)**j*(2**(j+2)-2))/((j+1)*(j+2)*x**(j+1)) for j in range(24));x=xx[~large];vals[~large]=(x+2)*np.log1p(1/(x+1))-x*np.log1p(1/x)
  return mp.mpf(str(np.sum(vals)))+mp.re(self.tail_I1(mp.mpf(str(m2))))
 def finite_moments(self,m2,z):
  z=np.clongdouble(complex(z));lam=self.lam+np.longdouble(str(m2));small=abs(z)<lam/2;total=np.zeros(3,dtype=np.clongdouble);x=lam[small]
  if len(x):
   total+=np.sum(np.log1p(1/(x*(x+2))))/np.array([1,3,5],dtype=np.longdouble);h=1/x
   for n in range(1,25):
    low=x<=1000;factor=np.empty_like(x);factor[low]=1-2*(x[low]/(x[low]+1))**n+(x[low]/(x[low]+2))**n
    hh=h[~low];factor[~low]=sum(np.longdouble((-1)**k*math.comb(n+k-1,k)*(2**k-2))*hh**k for k in range(2,15))
    total+=np.sum((z/x)**n*factor)*self.mom[:,n-1]
  x=lam[~small]
  if len(x):
   for shift,c in [(0,1),(1,-2),(2,1)]:
    xx=x+shift;q=-z;aa=xx+q/4;bb=q/4;sa=np.sqrt(aa);sb=np.sqrt(bb);ln=np.arctanh(sb/sa)/(sa*sb)
    for l in range(3):
     ln=aa*ln/bb-1/(bb*(2*l+1));J=(np.log(xx)+2*bb*ln)/(2*l+1);total[l]-=c*np.sum(J)
  return total
 def moments(self,m2,z):
  finite=self.finite_moments(m2,z);zz=mp.mpc(z);mass=mp.mpf(str(m2));scale=1+abs(complex(z))
  def fun(v):
   value=complex(self.tail_I0(mass-(1-mp.mpf(float(v))**2)*zz/4));return scale*value*np.array([1.,v*v,v**4])
  tail,error=quad_vec(fun,0,1,epsabs=1e-11,epsrel=1e-11,limit=256)
  return finite+tail/scale,float(error/scale)
 def tail_error(self,m2,z):
  # |I0'(lambda+x)| <= 2/(lambda-|z|/4+m2)^3.
  # Both comparison quadratics enclose every physical n>N; the center has
  # half their width. The monotone positive tail is bounded by g(N+1)+int g.
  a,b,c=self.lower;_,bu,cu=self.upper;bound=mp.mpf(abs(complex(z)))/4-mp.mpf(str(m2));start=mp.mpf(self.N+1)
  def fun(n):return ((bu-b)*n+(cu-c))/(a*n*n+b*n+c-bound)**3
  if a*start*start+b*start+c<=bound:return mp.inf
  return fun(start)+mp.quad(fun,[start,mp.inf])
 def cut_imag_moments(self,m2,s):
  # Every omitted threshold lies above the requested s if this check holds.
  mass=self.lam+np.longdouble(str(m2));ss=np.longdouble(str(s));ans=np.zeros(3,dtype=np.longdouble)
  for j,c in [(0,1),(1,-2),(2,1)]:
   x=mass+j;active=4*x<ss;beta=np.sqrt(1-4*x[active]/ss)
   for l in range(3):ans[l]+=c*np.sum(beta**(2*l+1))/(2*l+1)
  lo=self.lower[0]*(self.N+1)**2+self.lower[1]*(self.N+1)+self.lower[2]+mp.mpf(str(m2))
  return np.longdouble(str(mp.pi))*ans,4*lo>mp.mpf(str(s))
