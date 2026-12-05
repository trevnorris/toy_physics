"""Stable physical-sheet R2 evaluator for dispersion and real-time inversion.

Import only from guarded jobs. This is a new evaluation route using exact
IR Taylor coefficients and the saved convergent exterior expansion.
"""
from fractions import Fraction as F
from functools import lru_cache
import mpmath as mp
import sympy as sy
from path_a_stage1_a1_metric_kernel import logarithm_moments
from path_a_stage1_a1_r2_boundary import BoundaryKernel,beta_weights


def rat(x):x=F(x);return mp.mpf(x.numerator)/x.denominator
def betaint(l,n):
    import math
    return F(2**n*math.factorial(n),math.prod(2*l+1+2*j for j in range(n+1)))
def numeric(expr):
    x=sy.N(sy.sympify(expr),110);return mp.mpc(str(sy.re(x)),str(sy.im(x)))


class Response:
    def __init__(self,reg,species,outer,name):
        self.bank=BoundaryKernel(reg,species);self.A=self.bank.A;self.entries=self.bank.channels;self.reg=reg;self.name=name
        self.series=[];self.contact=[];self.ir={}
        for ch,channel in enumerate(['FW','FR']):
            row=outer[reg+'_'+name+'_'+channel+'_physical'];coeff=[(v['power'],numeric(v['constant']),numeric(v['log_minus_z'])) for v in row['series_coefficients']];self.series.append(coeff)
            first=next(v for v in coeff if v[1]!=0 or v[2]!=0)
            self.contact.append(1/first[1] if first[0]==0 and first[2]==0 else mp.mpf(0))
            for mass,polys in self.entries.items():
                poly=polys[ch];b=sum(poly[l]/F(2*l+1) for l in range(3));constant=sum(2*poly[l]*sum(F(1,2*j+1) for j in range(l+1))/F(2*l+1) for l in range(3));coeff=[sum(poly[l]*betaint(l,n) for l in range(3))/F(n*4**n) for n in range(1,81)];self.ir[mass,ch]=(b,constant,coeff)
        self.asymptotic_switch=mp.mpf('1e7')*max(mp.mpf(1),rat(max(self.entries)))

    @lru_cache(maxsize=16384)
    def K(self,z):
        z=mp.mpc(z)
        if abs(z)>self.asymptotic_switch:return tuple(sum(z**power*(ca+cb*mp.log(-z)) for power,ca,cb in series) for series in self.series)
        curvature=[mp.mpc(0),mp.mpc(0)]
        for mass,polys in self.entries.items():
            m=rat(mass)
            if mass==0:
                for ch in range(2):
                    b,c,_=self.ir[mass,ch];curvature[ch]+=-rat(b)*mp.log(-z)+rat(c)
            elif abs(z)<m/2:
                for ch in range(2):
                    b,_,coeff=self.ir[mass,ch];curvature[ch]+=-rat(b)*mp.log(m)+sum(rat(v)*(z/m)**n for n,v in enumerate(coeff,1))
            else:
                values=logarithm_moments(m,-z)
                for ch in range(2):curvature[ch]-=sum(rat(v)*j for v,j in zip(polys[ch],values))
        return z*(self.A/2+z*curvature[0]),z*(-self.A+6*z*curvature[1])

    @lru_cache(maxsize=32768)
    def cut(self,s):
        s=mp.mpf(s)
        if s>self.asymptotic_switch:
            return tuple(sum(s**power*(ca+cb*(mp.log(s)-1j*mp.pi)) for power,ca,cb in series) for series in self.series)
        cr=[mp.mpf(0),mp.mpf(0)];ci=[mp.mpf(0),mp.mpf(0)]
        for mass,polys in self.entries.items():
            m=rat(mass)
            if mass==0:
                for ch in range(2):
                    b,c,_=self.ir[mass,ch];cr[ch]+=-rat(b)*mp.log(s)+rat(c);ci[ch]+=mp.pi*rat(b)
                continue
            if s<m/2:
                for ch in range(2):
                    b,_,coeff=self.ir[mass,ch];cr[ch]+=-rat(b)*mp.log(m)+sum(rat(v)*(s/m)**n for n,v in enumerate(coeff,1))
            else:
                if s==4*m:values=[mp.log(m)/(2*l+1)-mp.mpf(2)/(2*l+1)**2 for l in range(3)]
                else:values=[mp.re(v) for v in logarithm_moments(m,-mp.mpc(s))]
                for ch in range(2):cr[ch]-=sum(rat(v)*j for v,j in zip(polys[ch],values))
            if s>4*m:
                beta=mp.sqrt(1-4*m/s)
                for ch in range(2):ci[ch]+=mp.pi*sum(rat(polys[ch][l])*beta**(2*l+1)/(2*l+1) for l in range(3))
        return s*(self.A/2+s*mp.mpc(cr[0],ci[0])),s*(-self.A+6*s*mp.mpc(cr[1],ci[1]))

    def rho(self,s,ch):
        K=self.cut(s)[ch]
        if mp.im(K)==0:return mp.mpf(0) # Continuum only; isolated pole distributions are supplied separately.
        return mp.im(K)/(mp.pi*abs(K)**2)

