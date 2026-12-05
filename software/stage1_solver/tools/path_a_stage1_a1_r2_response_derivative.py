"""Analytic derivative of the physical R2 kernel; no differencing across evaluator switches."""
import mpmath as mp
from path_a_stage1_a1_r2_response import Response as Base,rat
class Response(Base):
    def derivative(self,z):
        z=mp.mpc(z);curvprime=[mp.mpc(0),mp.mpc(0)]
        for mass,polys in self.entries.items():
            m=rat(mass)
            if mass==0:
                for ch in range(2):curvprime[ch]-=rat(self.ir[mass,ch][0])/z
            elif abs(z)<m/2:
                for ch in range(2):curvprime[ch]+=sum(n*rat(v)*(z/m)**(n-1)/m for n,v in enumerate(self.ir[mass,ch][2],1))
            else:
                a=m-z/4;b=z/4;ints=[mp.atan(mp.sqrt(b/a))/mp.sqrt(a*b)]
                for l in range(1,4):ints.append((1/mp.mpf(2*l-1)-a*ints[-1])/b)
                for ch in range(2):curvprime[ch]+=sum(rat(v)*(ints[l]-ints[l+1])/4 for l,v in enumerate(polys[ch]))
        K=self.K(z)
        return 2*K[0]/z-self.A/2+z*z*curvprime[0],2*K[1]/z+self.A+6*z*z*curvprime[1]
