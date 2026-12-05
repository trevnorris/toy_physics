"""Stable R3-sharp Euclidean quadrature with an explicit omitted KK bound.

Only for guarded jobs. Saved finite eigenvalues are mesh estimates. The sharp
heat tail is bounded separately, never equated to zero. Quadrature differences
and independent high-precision checks remain separate from that analytic bound.
"""
import math
from fractions import Fraction as F
from functools import lru_cache
import numpy as np
import mpmath as mp
from scipy.special import exp1
from path_a_stage1_a1_metric_kernel import logarithm_moments
ld=np.longdouble
_nodes={}
def laguerre(order=64):
 if order not in _nodes:_nodes[order]=tuple(np.asarray(v,dtype=ld) for v in np.polynomial.laguerre.laggauss(order))
 return _nodes[order]
def sharp_i1(x,order=64):
 x=np.asarray(x,dtype=ld);shape=x.shape;xx=x.reshape(-1);ans=np.empty_like(xx);zero=xx==0;low=(xx>0)&(xx<=8);large=xx>8;ans[zero]=1
 ans[low]=np.exp(-xx[low])-xx[low]*np.asarray(exp1(np.asarray(xx[low],dtype=float)),dtype=ld)
 if np.any(large):
  u,w=laguerre(order);v=xx[large];ans[large]=np.exp(-v)*np.sum(w[:,None]*u[:,None]/(v[None,:]+u[:,None]),axis=0)
 return ans.reshape(shape)
def sharp_i0(x,order=64):
 x=np.asarray(x,dtype=ld);shape=x.shape;xx=x.reshape(-1);ans=np.empty_like(xx);low=xx<=8;large=xx>8;ans[low]=np.asarray(exp1(np.asarray(xx[low],dtype=float)),dtype=ld)
 if np.any(large):
  u,w=laguerre(order);v=xx[large];ans[large]=np.exp(-v)*np.sum(w[:,None]/(v[None,:]+u[:,None]),axis=0)
 return ans.reshape(shape)
@lru_cache(maxsize=None)
def moment(l,j):return mp.mpf(math.factorial(j))/(2**j*math.prod(2*l+1+2*i for i in range(j+1)))
def zero_curvature(q,mass2):
 q=mp.mpf(str(q));m=mp.mpf(str(mass2));logs=logarithm_moments(m,q);ans=[-mp.euler/(2*l+1)-logs[l] for l in range(3)]
 for n in range(1,33):
  coefficient=mp.mpf((-1)**(n+1))/(n*math.factorial(n))
  for l in range(3):ans[l]+=coefficient*sum(math.comb(n,j)*m**(n-j)*q**j*moment(l,j) for j in range(n+1))
 return np.array([ld(str(mp.re(v))) for v in ans],dtype=ld)

class SharpTower:
 def __init__(self,eigenvalues,epsilon,modes=64,laguerre_order=64):
  self.lam=np.asarray(eigenvalues[:modes],dtype=ld);self.eps=mp.mpf(str(epsilon));self.modes=modes;self.order=laguerre_order
 def I1(self,x):return np.sum(sharp_i1(self.lam[:,None]+np.asarray(x,dtype=ld).reshape(-1)[None,:],self.order),axis=0).reshape(np.asarray(x).shape)
 def I0(self,x):return np.sum(sharp_i0(self.lam[:,None]+np.asarray(x,dtype=ld).reshape(-1)[None,:],self.order),axis=0).reshape(np.asarray(x).shape)
 def tail_bounds(self,mass2=0):
  length=2*mp.asinh(mp.sqrt((1+self.eps)/self.eps));aa=(mp.pi/length)**2;J=self.modes+2;first=aa*J**2-2+mp.mpf(str(mass2));ratio=mp.exp(-aa*(2*J+1));bound=mp.exp(-first)/(first*(1-ratio))
  return {'finite_positive_modes':self.modes,'first_omitted_lambda_lower':mp.nstr(first,75),'omitted_I1_and_I0_upper':mp.nstr(bound,75),'proof':'lambda_n/kappa² >= (pi/L)^2(n+1)^2-2; I1(x)<=exp(-x)/x and E1(x)<=exp(-x)/x. Successive Gaussian heat terms have ratio at most the recorded first ratio.','heat_ratio_upper':mp.nstr(ratio,75),'scope':'Uniform nonnegative Euclidean mass shift; finite-mesh uncertainty and quadrature are separate.'}
 def beta_integrals(self,q,mass2,order=48):return beta_integrals(self.I1,self.I0,q,mass2,self.lam[0]+mass2,order)
 def curvature(self,q,mass2,order=64):
  xx,ww=np.polynomial.legendre.leggauss(order);b=(np.asarray(xx,dtype=ld)+1)/2;w=np.asarray(ww,dtype=ld)/2;values=self.I0(mass2+q*(1-b*b)/4)
  return np.array([np.sum(w*b**(2*l)*values) for l in range(3)],dtype=ld)

def beta_integrals(I1,I0,q,mass2,first_mass,order):
 q=ld(q);mass2=ld(mass2);center=mass2+q/4;edges=[ld(0),ld('.5')];v=ld('.1');minimum=min(ld('1e-2'),max(ld('1e-18'),max(ld(first_mass),ld('1e-3'))/q/32))
 while v>minimum:edges.append(1-v);v/=10
 edges+=[1-v,ld(1)];edges=sorted(set(edges));xx,ww=np.polynomial.legendre.leggauss(order);xx=np.asarray(xx,dtype=ld);ww=np.asarray(ww,dtype=ld);b=np.concatenate([(l+r)/2+(r-l)*xx/2 for l,r in zip(edges[:-1],edges[1:])]);w=np.concatenate([(r-l)*ww/2 for l,r in zip(edges[:-1],edges[1:])]);x=mass2+q*(1-b*b)/4;E=I1(x);ec=I1(np.array([center]))[0];diff=(E-ec)/(b*b);small=b<ld('.01')
 if np.any(small):
  u,uw=np.polynomial.legendre.leggauss(8);u=(np.asarray(u,dtype=ld)+1)/2;uw=np.asarray(uw,dtype=ld)/2;diff[small]=q/4*np.sum(uw[:,None]*I0(center-q*b[small][None,:]**2*u[:,None]/4),axis=0)
 return np.array([I1(np.array([mass2]))[0],ec,np.sum(w*E),np.sum(w*b*b*E),np.sum(w*diff)],dtype=ld)
def zero_beta_integrals(q,mass2,order=48):return beta_integrals(sharp_i1,sharp_i0,q,mass2,max(ld(mass2),ld(1)),order)
