"""Gauge harmonic bookkeeping and the separate wide-wall scalar diagnostics."""
from itertools import product
from math import asinh,sqrt
import numpy as np
from scipy.linalg import eigh
from m1e_census import BOXES,wall,EPS,prepare
from m1e_response import write_csv
from m1e_spectra import (MOMENTS,REGULATORS,CUTOFFS,dsg,factored_potential,kinetic,normal_grid)


def main():
    modes=[]
    for fam,lengths in BOXES.items():
        for L,h in product(lengths,(4,6,8)):
            W,_,_=wall(fam,h,L,L)
            for beta in (1.27,1.60):
                b=.45+(beta-.45)*W
                perp=(b+np.roll(b,-1))/2
                for reg in REGULATORS:
                    for model,c,a0,profile in (
                        ("G1-Maxwell-harmonic",-2/3,2,b),
                        ("G1-aw-harmonic",1/6,1,1/perp),
                        ("G3-no-aw",-2/3,2,np.eye(1,L,L//2).ravel()),
                        ("G3-plus-aw",-.5,3,np.eye(1,L,L//2).ravel())):
                        hom=0. if model.startswith("G3") else 1.
                        wt=(profile@(W**2))/profile.sum()
                        loc=c*MOMENTS[reg]*(wt-hom*np.mean(W**2))
                        modes.append(dict(family=fam,Lw=L,H=h,beta_in=beta,reg=reg,model=model,
                            a1=c,a0=a0,A_tot=c*MOMENTS[reg],A_hom=hom*c*MOMENTS[reg],
                            A_ex=(1-hom)*c*MOMENTS[reg],A_loc_peak=loc/W.max()**2,
                            A_loc_unit=loc/(W@W),profile="delta at midplane (imposed)" if not hom else
                            ("normalized beta" if a0==2 else "normalized inverse midpoint beta")))
    write_csv("gauge_harmonics.csv",modes)
    wide=[]
    for eps,L in ((1e-6,340),(1e-3,200),(.1,120),(.5,80)):
        ma=.2
        h=2*asinh(sqrt((4+eps)/eps))/(ma*sqrt(1+eps/4))
        W,_,f=dsg(normal_grid(L,L),L,ma,eps)
        K,k2=kinetic(L,L,False)
        val,v=eigh(K+np.diag(factored_potential(f,1)),driver="evd")
        prepare(wide,dict(family="W-DSG-wide",Lw=L,H=h,eps=eps,ma=ma),W,val,k2+ma**2*(1+eps/4),
            (v*v).T@W**2,sector="theta",model="Qfac",exact_zero=True)
    write_csv("wide_scalar.csv",wide)


if __name__=="__main__":
    main()

