"""Unextrapolated final toy refinement and momentum-resolved native Wilson eigenlevels."""
import csv
from itertools import product
import numpy as np
from scipy.linalg import eigh
from m1e_spectra import spectral_weight,MOMENTS
from m1e_response import OUT,write_csv
from m1e_thin import box,REGS
from m1e_census import BOXES,PRIMARY,wall
from m1e_combine import load_rows,selection


def thin():
    with (OUT/"thin_continuum.csv").open() as f:
        target={(int(r["M"]),r["reg"]):float(r["ratio"]) for r in csv.DictReader(f)}
    raw,fac,hom,images=box(64,.005)
    rows=[]
    for method,spec in (("factorized",fac),("projected-raw",raw)):
        for M,reg in product((1,2,4,10),REGS):
            ratio=1+(spectral_weight(spec[1:]*M**2,reg).sum()
                     -spectral_weight(hom*M**2,reg).sum())/MOMENTS[reg]
            rows.append(dict(operator=method,Lw_Mout=64,hw_Mout=.005,N=12800,images=images,
                M=M,reg=reg,light_e0_over_Lambda2=spec[0]*M**2,ratio=ratio,
                difference=ratio-target[M,reg]))
    write_csv("thin_final_mesh.csv",rows)
    if max(abs(r["difference"]) for r in rows)>=1e-5:
        raise ArithmeticError("unextrapolated toy refinement")


def levels():
    rows=[]
    for fam,boxes in BOXES.items():
        for L in boxes:
            source=load_rows(fam,L)
            heights=(4,5.5,6,6.5,8) if L==PRIMARY[fam] else (4,6,8)
            S=np.roll(np.eye(L),1,axis=1)
            k=2*np.pi*np.fft.fftfreq(L)
            low=abs(k)<np.pi/2
            for h in heights:
                W,_,_=wall(fam,h,L,L)
                E=selection(source,h,"PV3",1.)
                for mout,rw in product((.30,1.87),(.5,.8,1.,1.2)):
                    m=mout-(mout+1.1)*W
                    D=np.diag(m+rw)-(rw/2)*(S+S.T)-(S-S.T)/2
                    mass2,vec=eigh(D.T@D,driver="evd")
                    proj=(abs(np.fft.fft(vec,axis=0)[low])**2).sum(axis=0)/L
                    eout=(mout+rw*(1-np.cos(k)))**2+np.sin(k)**2
                    r=E["F2",mout,rw,1,None,None,L]
                    ex=(spectral_weight(np.maximum(mass2,0),"PV3")@proj
                        -spectral_weight(eout,"PV3")@low)/3
                    if abs(ex-float(r["A_low_ex"]))>1e-10:
                        raise ArithmeticError("native Wilson low-band reconciliation")
                    for i,(v,u) in enumerate(zip(mass2,proj)):
                        rows.append(dict(family=fam,H=h,Lw=L,m_out=mout,rw=rw,
                            m_in_plus_2rw=-1.1+2*rw,level=i,mu2_a2=v,prob_low=u,prob_high=1-u,
                            hom_k=k[i],hom_mu2_a2=eout[i],hom_low=int(low[i])))
    write_csv("wilson_normal_levels.csv",rows)


if __name__=="__main__":
    thin()
    levels()

