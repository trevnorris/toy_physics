"""Threshold crossing at the physical two-particle endpoint."""
from fractions import Fraction as F
from path_a_stage3_a3a_common import Ledger
from path_a_stage3_a3a_kernel import Model,num
out=Ledger("gap_critical")
for n in (2,3):
    for xi in ("0","-1/2","1/12"):
        a,b=F(1,10),F(1,2)
        for _ in range(50):
            m=(a+b)/2
            model=Model(dict(group="heavy",n=n,m=str(m),xi=xi))
            h=model.H(4*num(m)**2)[1].real
            if h>0:b=m
            elif h<0:a=m
            else:break
        out.emit("scalaron_threshold",n=n,xi=xi,bracket=list(map(str,(a,b))),decimal=list(map(float,(a,b))),equation="H0(4m^2,m)=0",residue_sign_above=1)
