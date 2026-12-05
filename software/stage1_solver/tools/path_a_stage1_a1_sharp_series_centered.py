"""Centered analytic enclosures of the sharp entire remainder.

Bounds derivatives of the defining positive-parameter exponential integral,
avoiding dependency inflation in a global monomial interval polynomial.
The original running enclosure implementation is preserved unchanged.
"""
import math
from fractions import Fraction as F
import mpmath as mp
from path_a_stage1_a1_sharp_series import SharpSeries as Original
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi
iv=mp.iv


class SharpSeries(Original):
    def curvature(self,z,ch,adjacent=0,interval=False):
        if not interval:
            return super().curvature(z,ch,adjacent,interval)
        center=iv.mpc(iq(F(str((lo(z.real)+hi(z.real))/2))),iq(F(str((lo(z.imag)+hi(z.imag))/2))))
        delta=z-center;order=8
        coefficients=[self.constants[ch],*self.coeff[ch]]
        jet=[iv.mpc(0) for _ in range(order+1)]
        for c in reversed(coefficients):
            for j in range(order,0,-1):
                jet[j]=jet[j]*center+jet[j-1]
            jet[0]=jet[0]*center+c
        norm=iq(sum(abs(self.poly[ch][l])/F(2*l+1) for l in range(3)))
        radius=abs(center)/4
        for j in range(order+1):
            ratio=radius/(self.order+2-j)
            error=hi(norm*radius**(self.order+1-j)/(4**j*math.factorial(j)*(self.order+1)*math.factorial(self.order+1-j)*(1-ratio)))
            jet[j]+=iv.mpc(iv.mpf([-error,error]),iv.mpf([-error,error]))
        value=jet[-1]
        for c in reversed(jet[:-1]):value=c+delta*value
        remainder=norm*iv.exp(max(0,hi(z.real))/4)*abs(delta)**(order+1)/((order+1)*4**(order+1)*math.factorial(order+1))
        error=hi(remainder)
        value+=iv.mpc(iv.mpf([-error,error]),iv.mpf([-error,error]))
        return value+self.logarithmic(z,ch,adjacent,True)
