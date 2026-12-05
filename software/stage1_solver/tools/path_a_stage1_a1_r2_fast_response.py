"""Independent vectorized extended-precision evaluator for causal time discretization."""
import numpy as np
from path_a_stage1_a1_r2_response import Response

def real(x):return np.longdouble(str(x))
def comp(x):return np.clongdouble(real(x.real)+1j*real(x.imag))
def fraction(x):return np.longdouble(x.numerator)/np.longdouble(x.denominator)
class FastResponse:
 def __init__(self,model):
  self.model=model;self.A=real(model.A);self.contact=np.array([comp(x) for x in model.contact]);self.entries=model.entries;self.switch=64*max(np.longdouble(1),fraction(max(model.entries)));self.series=[[(power,comp(a),comp(b)) for power,a,b in v] for v in model.series]
 def K(self,z,regular_inverse=False):
  z=np.asarray(z,dtype=np.clongdouble);K=np.zeros((2,len(z)),dtype=np.clongdouble);outer=abs(z)>self.switch;inner=~outer
  zz=z[outer]
  for ch,series in enumerate(self.series):
   constant=sum(a for power,a,b in series if power==0 and b==0);delta=sum(zz**power*(a+b*np.log(-zz)) for power,a,b in series if not (power==0 and b==0));value=constant+delta
   if regular_inverse and self.contact[ch]!=0:K[ch,outer]=-delta/(constant*value)
   elif regular_inverse:K[ch,outer]=1/value-self.contact[ch]
   else:K[ch,outer]=value
  zz=z[inner];cr=np.zeros((2,len(zz)),dtype=np.clongdouble)
  for mass,polys in self.entries.items():
   m=fraction(mass)
   if mass==0:
    for ch in range(2):
     b,c,_=self.model.ir[mass,ch];cr[ch]+=-fraction(b)*np.log(-zz)+fraction(c)
   else:
    small=abs(zz)<m/2;big=~small
    for ch in range(2):
     b,c,co=self.model.ir[mass,ch];cr[ch,small]+=-fraction(b)*np.log(m)+np.polynomial.polynomial.polyval(zz[small]/m,np.array([0]+[fraction(v) for v in co[:24]],dtype=np.longdouble))
    q=-zz[big];aa=m+q/4;bb=q/4;sa=np.sqrt(aa);sb=np.sqrt(bb);ln=np.arctanh(sb/sa)/(sa*sb);mom=[]
    for l in range(3):
     ln=aa*ln/bb-1/(bb*(2*l+1));mom.append((np.log(m)+2*bb*ln)/(2*l+1))
    for ch in range(2):cr[ch,big]-=sum(fraction(v)*j for v,j in zip(polys[ch],mom))
  Ki=np.array([zz*(self.A/2+zz*cr[0]),zz*(-self.A+6*zz*cr[1])])
  K[:,inner]=1/Ki-self.contact[:,None] if regular_inverse else Ki
  return K
