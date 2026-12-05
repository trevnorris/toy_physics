"""Sharp Euclidean propagator with explicit UV series and contact separation."""
import math
from fractions import Fraction as F
import mpmath as mp
from path_a_stage1_a1_metric_kernel import curvature_moments,einstein_moment
from path_a_stage1_a1_r2_boundary import beta_weights


def rat(x):
 x=F(x);return mp.mpf(x.numerator)/x.denominator


class SharpEuclidean:
 def __init__(self,species,order=28):
  self.mass=species[0][2];self.order=order;self.a1=F(0);self.poly=[[F(0)]*3 for _ in range(2)]
  for spin,xi,m,n in species:
   if m!=self.mass:raise ValueError('The fixed preparation must have a common physical mass.')
   a,w,r=beta_weights(spin,xi);self.a1+=n*a
   for ch,p in enumerate([w,r]):self.poly[ch]=[x+n*y for x,y in zip(self.poly[ch],p)]
  mass2=mp.mpf(self.mass)**2;self.I=[None]+[mp.mpf(1)/j if mass2==0 else mp.expint(j+1,mass2) for j in range(1,order+2)];self.A=rat(self.a1)*self.I[1];self.EH=[self.A/2,-self.A];self.R0=[1/x for x in self.EH];self.Kcoeff=[];self.Gcoeff=[];self.contact=[]
  for ch,p in enumerate(self.poly):
   scale=1 if ch==0 else 6;leading=(-self.a1/2 if ch==0 else self.a1)+2*scale*sum(p);coeff=[rat(leading)*self.I[1]]
   for n in range(1,order+1):
    value=sum(p[l]*F((-4)**n)*F(math.prod([F(2*l-1,2)-j for j in range(n)]),math.factorial(n)) for l in range(3));coeff.append(2*scale*rat(value)*math.factorial(n)*self.I[n+1])
   first=0 if leading else next(j for j in range(1,len(coeff)) if coeff[j]!=0);power=1-first;den=coeff[first:];inverse=[1/den[0]]
   for n in range(1,len(den)):inverse.append(-sum(den[j]*inverse[n-j] for j in range(1,n+1))/den[0])
   table={power+n:v for n,v in enumerate(inverse)};self.Kcoeff.append(coeff);self.Gcoeff.append(table);self.contact.append(table.get(0,mp.mpf(0)))

 def curvature(self,q):
  values=curvature_moments('R1',self.mass,mp.mpc(q))
  return [mp.re(sum(rat(p[l])*values[l] for l in range(3))) for p in self.poly]

 def kernels(self,q):
  curv=self.curvature(q);return [-q*self.EH[ch]+(1 if ch==0 else 6)*q*q*curv[ch] for ch in range(2)]

 def regular_integrand(self,k):
  if k==0:return [mp.mpf(0),mp.mpf(0)]
  q=k*k
  if q>=1024:
   return [k*(sum(v/q**j for j,v in self.Gcoeff[ch].items() if j!=0)+self.R0[ch]/q) for ch in range(2)]
  curv=self.curvature(q);ans=[]
  for ch in range(2):
   scale=1 if ch==0 else 6;eh=self.EH[ch]
   ans.append(k*(-scale*curv[ch]/(eh*(eh-scale*q*curv[ch]))-self.contact[ch]))
  return ans
