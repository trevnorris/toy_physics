"""Rational heat coefficients for massless scalars, one Dirac and one Maxwell field."""
from fractions import Fraction as F
from math import comb

def beta_weights(spin,xi):
    if spin=="scalar":
        return F(1,6)-xi,[0,0,F(1,24)],[(xi-F(1,4))**2/2,xi/4-F(1,16),F(5,288)]
    if spin=="Dirac":
        return F(1,3),[0,F(1,4),-F(1,6)],[0,F(1,24),-F(5,72)]
    return -F(2,3),[F(1,4),-F(1,2),F(1,12)],[-F(1,48),F(1,24),F(5,144)]

def terms(case):
    result={}
    for spin,count,scale in [("scalar",case["Ns"],F(1)),("Dirac",1,F(case["r"])**2),("Maxwell",1,F(case["r"])**2)]:
        a,w,b=beta_weights(spin,F(0))
        for j in range(case["n"]+1):
            row=result.setdefault(j*scale,[F(0)]*7)
            for i,value in enumerate([a,*w,*b]):
                row[i]+=(-1)**j*comb(case["n"],j)*count*value
    return result
