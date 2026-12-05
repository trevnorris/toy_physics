#!/usr/bin/env python3
"""Exact cut-bank formulas for the rational-window/PV kernels.

Import from guarded jobs only. Physical discontinuities and adjacent-sheet
monodromies are kept separately, avoiding a finite i-epsilon prescription.
"""
from fractions import Fraction as F
from functools import lru_cache
import math
import mpmath as mp


def mpfraction(x):return mp.mpf(x.numerator)/x.denominator


def beta_weights(spin,xi):
    xi=F(xi)
    if spin=='scalar':return F(1,6)-xi,[F(0),F(0),F(1,24)],[(xi-F(1,4))**2/2,xi/4-F(1,16),F(5,288)]
    if spin=='Dirac':return F(1,3),[F(0),F(1,4),-F(1,6)],[F(0),F(1,24),-F(5,72)]
    return -F(2,3),[F(1,4),-F(1,2),F(1,12)],[-F(1,48),F(1,24),F(5,144)]


class BoundaryKernel:
    def __init__(self,reg,species):
        self.reg=reg;self.species=species;self.channels={};self.A=mp.mpf(0)
        for spin,xi,mass,n in species:
            r=F(mass)**2;a1,w,rr=beta_weights(spin,xi)
            if reg=='R2a':masses=[r,F(2),F(4),F(6)];coeff=[F(1),-(r-4)*(r-6)/8,(r-2)*(r-6)/4,-(r-2)*(r-4)/8]
            else:
                order=int(reg[-1]);masses=[r+j for j in range(order+1)];coeff=[F((-1)**j*math.comb(order,j)) for j in range(order+1)]
            self.A+=n*mpfraction(a1)*sum(mpfraction(c*m)*mp.log(mpfraction(m)) for c,m in zip(coeff,masses) if m)
            for m,c in zip(masses,coeff):
                entry=self.channels.setdefault(m,[[F(0)]*3,[F(0)]*3])
                for ch,ww in enumerate([w,rr]):
                    for l,v in enumerate(ww):entry[ch][l]+=n*c*v
        self.thresholds=sorted(self.channels)

    @lru_cache(maxsize=8192)
    def pieces(self,s):
        result={};logcut=mp.log(s)-1j*mp.pi
        for mass,polys in self.channels.items():
            lam=mpfraction(mass)
            if mass==0:
                beta=mp.mpf(1);dbeta=mp.mpf(0)
                J=[(logcut-2*sum(mp.mpf(1)/(2*j+1) for j in range(l+1)))/(2*l+1) for l in range(3)]
                JP=[1/(s*(2*l+1)) for l in range(3)]
            else:
                beta=mp.sqrt(1-4*lam/s)
                if beta==0:raise ValueError('Derivative is requested exactly at a threshold; use its one-sided integral limit.')
                dbeta=2*lam/(s*s*beta);logratio=mp.log(s/lam)-1j*mp.pi+2*mp.log((1+beta)/2)
                J=[(mp.log(lam)+beta**(2*l+1)*logratio-2*sum(beta**(2*j)/(2*(l-j)+1) for j in range(l+1)))/(2*l+1) for l in range(3)]
                L=[-2*logratio/(s*beta)]
                for n in range(1,4):L.append(beta*beta*L[-1]+4/(s*(2*n-1)))
                JP=[-(L[l]-L[l+1])/4 for l in range(3)]
            entry=[]
            for polynomial in polys:
                co=list(map(mpfraction,polynomial));re=-sum(c*mp.re(j) for c,j in zip(co,J));dre=-sum(c*mp.re(j) for c,j in zip(co,JP))
                if mass==0:
                    cut=mpfraction(sum(polynomial[l]/(2*l+1) for l in range(3)));dcut=mp.mpf(0)
                elif s>4*lam:
                    cut=sum(co[l]*beta**(2*l+1)/(2*l+1) for l in range(3));dcut=sum(co[l]*beta**(2*l)*dbeta for l in range(3))
                else:cut=dcut=mp.mpf(0)
                physical=mp.mpc(re,mp.pi*cut);dphysical=mp.mpc(dre,mp.pi*dcut)
                monoup=2j*mp.pi*(cut if mass==0 else sum(co[l]*beta**(2*l+1)/(2*l+1) for l in range(3)))
                dmonoup=mp.mpc(0) if mass==0 else 2j*mp.pi*sum(co[l]*beta**(2*l)*dbeta for l in range(3))
                # The i factor is fixed; only beta and beta-prime are conjugated.
                monodown=-mp.conj(monoup);dmonodown=-mp.conj(dmonoup)
                entry.append((physical,dphysical,monoup,dmonoup,monodown,dmonodown))
            result[mass]=entry
        return result

    def banks(self,s,crossed=None):
        parts=self.pieces(s);answer=[]
        for ch in range(2):
            cu=cd=du=dd=mp.mpc(0)
            for mass,row in parts.items():
                physical,dphysical,monoup,dmonoup,monodown,dmonodown=row[ch]
                cu+=physical;cd+=mp.conj(physical);du+=dphysical;dd+=mp.conj(dphysical)
                if crossed is not None and mass<=crossed:cu+=monoup;cd+=monodown;du+=dmonoup;dd+=dmonodown
            scale=1 if ch==0 else 6;constant=self.A/2 if ch==0 else -self.A
            answer.append((constant+scale*s*cu,scale*(cu+s*du),constant+scale*s*cd,scale*(cd+s*dd)))
        return answer

    def first_cut(self,ch,crossed=None):
        if crossed is not None:return mp.mpf(0)
        for mass,polys in sorted(self.channels.items()):
            p=polys[ch]
            if (mass==0 and sum(p[l]/(2*l+1) for l in range(3))!=0) or (mass!=0 and any(p)):
                return 4*mpfraction(mass)
        return None

    def monodromy_at_zero_coefficient(self,ch,crossed):
        scale=1 if ch==0 else 6
        return 2j*mp.pi*scale*sum(mpfraction(polys[ch][2])*(4*mpfraction(mass))**mp.mpf('2.5')/5 for mass,polys in self.channels.items() if mass>0 and mass<=crossed)

    def sheet_map(self,model,crossed):
        if crossed is None:return None
        from path_a_stage1_a1_metric_kernel import regulators
        return {(str(mass),j):1 for spin,xi,mass,n in model.species for j,lam in enumerate(regulators(self.reg,mass)[0]) if lam<=mpfraction(crossed)}
