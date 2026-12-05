#!/usr/bin/env python3
"""Arbitrary-precision analytic 4D metric-kernel evaluator.

Import only from pooled-guarded jobs. Rational UV windows use exact integrated
logarithms. The massless sharp window uses exact hypergeometric masters.
"""
import math
from functools import lru_cache
import mpmath as mp


def rational(a,b=1):return mp.mpf(a)/b


def weights(spin,xi=0):
    xi=mp.mpf(xi)
    if spin=='scalar':aa=rational(1,6)-xi;w=[rational(1,24),-rational(1,3),rational(2,3)];r=[xi*xi/2-rational(1,72),rational(1,9)-xi,rational(5,18)]
    elif spin=='Dirac':aa=rational(1,3);w=[rational(1,12),rational(1,3),-rational(8,3)];r=[-rational(1,36),rational(7,18),-rational(10,9)]
    else:aa=-rational(2,3);w=[-rational(1,6),rational(4,3),rational(4,3)];r=[rational(1,18),-rational(4,9),rational(5,9)]
    def beta(c):return [c[0]+c[1]/4+c[2]/16,-c[1]/4-c[2]/8,c[2]/16]
    return aa,beta(w),beta(r)


def regulators(reg,mass):
    r=mp.mpf(mass)**2
    if reg=='R2a':return [r,mp.mpf(2),mp.mpf(4),mp.mpf(6)],[mp.mpf(1),-(r-4)*(r-6)/8,(r-2)*(r-6)/4,-(r-2)*(r-4)/8]
    n=int(reg[-1]);return [r+j for j in range(n+1)],[mp.mpf((-1)**j*math.comb(n,j)) for j in range(n+1)]


def einstein_moment(reg,mass):
    r=mp.mpf(mass)**2
    if reg=='R1':return mp.mpf(1) if r==0 else mp.exp(-r)-r*mp.e1(r)
    masses,co=regulators(reg,mass);return sum(c*x*mp.log(x) for c,x in zip(co,masses) if x!=0)


def logarithm_moments(m2,q):
    """Integrals int_0^1 v^(2j) Log(m2+q*(1-v^2)/4) dv."""
    if m2==0:return [(mp.log(q/4)+mp.digamma(1)-mp.digamma(mp.mpf(j)+mp.mpf('1.5')))/(2*j+1) for j in range(3)]
    aa=m2+q/4;bb=q/4;sa=mp.sqrt(aa);sb=mp.sqrt(bb)
    ln=mp.atanh(sb/sa)/(sa*sb);result=[]
    for j in range(3):
        ln=aa*ln/bb-1/(bb*(2*j+1))
        result.append((mp.log(m2)+2*bb*ln)/(2*j+1))
    return result


def sharp_massless_moments(q):
    f=mp.hyp1f1(1,mp.mpf('1.5'),-q/4)
    fp=(1-(1+q/2)*f)/(2*q)
    fpp=(f*q*q+4*f*q+12*f-2*q-12)/(16*q*q)
    one=-mp.euler-mp.log(q)+2+q*mp.hyper([1,1],[2,mp.mpf('2.5')],-q/4,maxterms=1000000)/6
    return [one,one/3+2*(f+4*fp)/3,one/5+2*(2*f+12*fp+16*fpp)/5]


@lru_cache(maxsize=16384)
def curvature_moments(reg,mass,q):
    mass=mp.mpf(mass);q=mp.mpc(q);m2=mass*mass
    if reg!='R1':
        masses,co=regulators(reg,mass);parts=[logarithm_moments(x,q) for x in masses]
        return [-sum(c*part[j] for c,part in zip(co,parts)) for j in range(3)]
    if m2==0:return sharp_massless_moments(q)
    cache={}
    if mp.im(q)==0 and mp.re(q)>32:
        q=mp.re(q);upper=q/4
        splits=sorted({mp.mpf(0),upper,*[min(upper,mp.mpf(x)) for x in ['.001','.01','.1','1','4','16','64','256','1024']]})
        def fun(x,j):
            if x==upper:return mp.mpf(0)
            if x not in cache:cache[x]=mp.e1(m2+x)/mp.sqrt(1-4*x/q)
            return 2*(1-4*x/q)**j*cache[x]/q
        return [mp.quad(lambda x:fun(x,j),splits) for j in range(3)]
    splits=[mp.mpf(0),mp.mpf('.25'),mp.mpf('.5'),mp.mpf('.75'),mp.mpf(1)]
    def fun(v,j):
        if v not in cache:cache[v]=mp.e1(m2+q*(1-v*v)/4)
        return v**(2*j)*cache[v]
    return [mp.quad(lambda v:fun(v,j),splits) for j in range(3)]


def populations():
    rows=[]
    for m in ['0','0.01','0.1','0.5']:rows.append(('Pop-S0_m'+m,[('scalar','0',m,1)]))
    for x in ['-1/2','1/12','1/6']:
        for m in ['0','0.1']:rows.append(('Pop-Sxi_xi'+x.replace('/','over')+'_m'+m,[('scalar',x,m,1)]))
    for m in ['0','0.1']:rows.append(('Pop-D_m'+m,[('Dirac','0',m,1)]))
    rows.extend([('Pop-M',[('Maxwell','0','0',1)]),('Pop-PathB',[('scalar','0','0',5),('Maxwell','0','0',1)]),('Pop-Mix1',[('scalar','0','0',4),('Dirac','0','0',1),('Maxwell','0','0',1)]),('Pop-Mix2',[('scalar','0','0',10),('Dirac','0','0',1),('Maxwell','0','0',1)])])
    return rows


def parse_fraction(value):
    if isinstance(value,str) and '/' in value:
        a,b=value.split('/');return mp.mpf(a)/mp.mpf(b)
    return mp.mpf(value)


class MetricKernel:
    def __init__(self,reg,species):
        self.reg=reg;self.species=[(spin,parse_fraction(xi),mp.mpf(mass),n) for spin,xi,mass,n in species]
        self.A=sum(n*weights(spin,xi)[0]*einstein_moment(reg,mass) for spin,xi,mass,n in self.species)
    def curvature(self,q,sheets=None):
        CC=mp.mpc(0);BB=mp.mpc(0)
        for spin,xi,mass,n in self.species:
            _,w,r=weights(spin,xi);vals=curvature_moments(self.reg,mass,q)
            CC+=n*sum(c*v for c,v in zip(w,vals));BB+=n*sum(c*v for c,v in zip(r,vals))
            if sheets:
                masses,co=([mass*mass],[mp.mpf(1)]) if self.reg=='R1' else regulators(self.reg,mass)
                for j,(m2,coeff) in enumerate(zip(masses,co)):
                    winding=sheets.get((str(mass),j),0)
                    if winding:
                        beta=mp.sqrt(1+4*m2/q)
                        CC+=n*coeff*2j*mp.pi*winding*sum(w[l]*beta**(2*l+1)/(2*l+1) for l in range(3))
                        BB+=n*coeff*2j*mp.pi*winding*sum(r[l]*beta**(2*l+1)/(2*l+1) for l in range(3))
        return CC,BB
    def euclidean(self,q):
        CC,BB=self.curvature(q);return q*(self.A/2-q*CC),q*(self.A+6*q*BB)
    def lorentzian(self,z,sheets=None):
        CC,BB=self.curvature(-z,sheets);return z*(self.A/2+z*CC),z*(-self.A+6*z*BB)
