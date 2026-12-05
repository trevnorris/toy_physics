"""Outward Taylor jets of the complete sharp kernel, including cancellations.

All jets use interval arithmetic. The logarithmic remainder is bounded on a
complex disk avoiding its branch points; the entire remainder is bounded from
its defining exponential integral. Earlier running implementations are intact.
"""
import math
from fractions import Fraction as F
import mpmath as mp
from path_a_stage1_a1_sharp_series import SharpSeries as Original
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi
iv=mp.iv


class SharpSeries(Original):
 def H(self,z,ch,adjacent=0,interval=False):
  if not interval:return super().H(z,ch,adjacent,False)
  N=8;zero=iv.mpc(0)
  def const(x):return [x]+[zero]*N
  def add(x,y):return [a+b for a,b in zip(x,y)]
  def scale(x,c):return [a*c for a in x]
  def mul(x,y):return [sum(x[j]*y[n-j] for j in range(n+1)) for n in range(N+1)]
  def inv(x):
   ans=[1/x[0]]
   for n in range(1,N+1):ans.append(-sum(x[j]*ans[n-j] for j in range(1,n+1))/x[0])
   return ans
  def sqrt(x):
   ans=[x[0]**iq(F(1,2))]
   for n in range(1,N+1):ans.append((x[n]-sum(ans[j]*ans[n-j] for j in range(1,n)))/(2*ans[0]))
   return ans
  def log(x):
   inverse=inv(x);return [iv.log(x[0])]+[sum(j*x[j]*inverse[n-j] for j in range(1,n+1))/n for n in range(1,N+1)]
  def power(x,n):
   ans=const(iv.mpc(1))
   for _ in range(n):ans=mul(ans,x)
   return ans
  center=iv.mpc(iq(F(str((lo(z.real)+hi(z.real))/2))),iq(F(str((lo(z.imag)+hi(z.imag))/2))));delta=z-center;Z=const(center);Z[1]=iv.mpc(1);mass=iq(self.mass)
  distance=min(lo(abs(center)),lo(abs(center-4*mass))) if self.mass else lo(abs(center));D=iq(F(str(distance))/2)
  if hi(abs(delta))>=lo(D)/2:
   # No analytic expansion is used outside its declared disk. The parent
   # enclosure remains valid and causes the contour driver to subdivide.
   return super().H(z,ch,adjacent,True)
  p=list(map(iq,self.poly[ch]));logs=const(zero);beta=None
  if not self.mass:
   lz=log(scale(Z,-1))
   for l in range(3):logs=add(logs,scale(add(lz,const(-2*sum(iq(F(1,2*j+1)) for j in range(l+1)))),-p[l]/(2*l+1)))
   if adjacent:logs=add(logs,const(adjacent*2*iv.j*iv.pi*sum(p[l]/(2*l+1) for l in range(3))))
   lbound=abs(iv.log(-center))+D/(abs(center)-D)
   bound=sum(abs(p[l])*(lbound+2*sum(iq(F(1,2*j+1)) for j in range(l+1)))/(2*l+1) for l in range(3))
   if adjacent:bound+=abs(adjacent)*2*iv.pi*sum(abs(p[l])/(2*l+1) for l in range(3))
  else:
   beta=sqrt(add(const(iv.mpc(1)),scale(inv(Z),-4*mass)));oneplus=add(const(iv.mpc(1)),beta);lr=add(log(scale(Z,-1/mass)),scale(log(scale(oneplus,iq(F(1,2)))),2))
   for l in range(3):
    j=add(const(iv.log(mass)),mul(power(beta,2*l+1),lr))
    for k in range(l+1):j=add(j,scale(power(beta,2*k),-iq(F(2,2*(l-k)+1))))
    logs=add(logs,scale(j,-p[l]/(2*l+1)))
    if adjacent:logs=add(logs,scale(power(beta,2*l+1),adjacent*2*iv.j*iv.pi*p[l]/(2*l+1)))
   zmin=abs(center)-D;zmax=abs(center)+D;B=iv.sqrt(1+4*mass/zmin);bmin=iv.sqrt((abs(center-4*mass)-D)/zmax)
   # Along a radius in this branch-point-free disk, integrate the exact
   # logarithmic derivatives. This bounds the chosen analytic germs without
   # imposing an artificial principal-argument cut through the disk.
   lrbound=abs(lr[0])+D/zmin+D*zmax*(1+B)/(zmin*zmin*bmin)
   bound=sum(abs(p[l])*(abs(iv.log(mass))+B**(2*l+1)*lrbound+2*sum(B**(2*k)/(2*(l-k)+1) for k in range(l+1)))/(2*l+1) for l in range(3))
   if adjacent:bound+=abs(adjacent)*2*iv.pi*sum(abs(p[l])*B**(2*l+1)/(2*l+1) for l in range(3))
  jet=[zero]*(N+1)
  for c in reversed([self.constants[ch],*self.coeff[ch]]):
   for j in range(N,0,-1):jet[j]=jet[j]*center+jet[j-1]
   jet[0]=jet[0]*center+c
  norm=iq(sum(abs(self.poly[ch][l])/F(2*l+1) for l in range(3)));radius=abs(center)/4
  for j in range(N+1):
   error=hi(norm*radius**(self.order+1-j)/(4**j*math.factorial(j)*(self.order+1)*math.factorial(self.order+1-j)*(1-radius/(self.order+2-j))))
   jet[j]+=iv.mpc(iv.mpf([-error,error]),iv.mpf([-error,error]))
  curvature=add(jet,logs);factor=1 if ch==0 else 6
  # Keep the Einstein cancellation inside the constant Taylor coefficient.
  hjet=scale(mul(Z,curvature),factor);hjet[0]+=self.A/2 if ch==0 else -self.A
  value=hjet[-1]
  for c in reversed(hjet[:-1]):value=c+delta*value
  # Multiplication by z adds the explicitly retained degree N+1 term.
  value+=factor*curvature[-1]*delta**(N+1)
  erem=norm*iv.exp(max(0,hi(z.real))/4)*abs(delta)**(N+1)/((N+1)*4**(N+1)*math.factorial(N+1))
  ratio=abs(delta)/D;lrem=bound*ratio**(N+1)/(1-ratio)
  error=hi(factor*abs(z)*(erem+lrem))
  return value+iv.mpc(iv.mpf([-error,error]),iv.mpf([-error,error]))
