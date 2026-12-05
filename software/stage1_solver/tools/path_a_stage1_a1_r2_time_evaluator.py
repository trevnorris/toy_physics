"""Extended UV and analytically subtracted IR evaluation for independent CQ."""
import numpy as np
import mpmath as mp
from path_a_stage1_a1_r2_fast_response import FastResponse,comp,real,fraction
from path_a_stage1_a1_r2_response import numeric,rat
class TimeEvaluator(FastResponse):
 def __init__(self,model,extended,origin):
  super().__init__(model);self.origin=origin;self.series=[[(v['power'],comp(numeric(v['constant'])),comp(numeric(v['log_minus_z']))) for v in extended[model.reg+'_'+model.name+'_'+ch+'_physical']['series_coefficients']] for ch in ['FW','FR']];positive=[rat(m) for m in model.entries if m];self.inner=float(min([mp.mpf('.01'),*[m/8 for m in positive]]));self.irpoly=[];self.irlog=[];self.inverse_numerators=[];self.inverse_denominators=[]
  for ch in range(2):
   coeff=[mp.mpf(0)]*25;logcoef=mp.mpf(0)
   for mass in model.entries:
    b,c,cs=model.ir[mass,ch]
    if mass==0:coeff[0]+=rat(c);logcoef-=rat(b)
    else:
     m=rat(mass);coeff[0]-=rat(b)*mp.log(m)
     for n in range(1,25):coeff[n]+=rat(cs[n-1])/m**n
   self.irpoly.append(np.array([comp(v) for v in coeff]));self.irlog.append(comp(logcoef));numerator=denominator=None
   if model.A==0 and origin[ch]:
    order=max(n for n,c in origin[ch]);scale=1 if ch==0 else 6;g=[scale*v for v in coeff[order-2:]];inverse=[]
    for j in range(order):inverse.append((mp.mpf(1) if j==0 else -sum(g[k]*inverse[j-k] for k in range(1,min(j,len(g)-1)+1)))/g[0])
    # Polynomial division removes the derived Laurent part algebraically.
    numerator=[-sum(inverse[k]*g[j-k] for k in range(order) if 0<=j-k<len(g)) for j in range(order,len(g)+order-1)];denominator=g
   self.inverse_numerators.append(None if numerator is None else np.array([comp(v) for v in numerator]));self.inverse_denominators.append(None if denominator is None else np.array([comp(v) for v in denominator]))
 def regular(self,z):
  z=np.asarray(z,dtype=np.clongdouble);result=self.K(z,regular_inverse=True)
  for ch in range(2):
   for n,c in self.origin[ch]:result[ch]-=comp(c)/z**n
  small=abs(z)<self.inner;zz=z[small]
  for ch in range(2):
   if self.A:
    curvature=np.polynomial.polynomial.polyval(zz,self.irpoly[ch])+self.irlog[ch]*np.log(-zz);eh=self.A/2 if ch==0 else -self.A;scale=1 if ch==0 else 6;result[ch,small]=-scale*curvature/(eh*(eh+scale*zz*curvature))-self.contact[ch]
   elif self.origin[ch]:result[ch,small]=np.polynomial.polynomial.polyval(zz,self.inverse_numerators[ch])/np.polynomial.polynomial.polyval(zz,self.inverse_denominators[ch])-self.contact[ch]
  return result
