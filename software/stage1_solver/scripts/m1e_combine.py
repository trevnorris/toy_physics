"""Assemble explicitly enumerated matter census, gauge extrapolations and Wilson diagnostics."""
import csv
from itertools import product
from math import pi,sqrt
import numpy as np
from m1e_census import PRIMARY,BOXES
from m1e_response import OUT,write_csv
from m1e_spectra import REGULATORS,CUTOFFS,MOMENTS


def load_rows(family,length):
    with (OUT/f"sector_{family}_{length}.csv").open() as f:
        return list(csv.DictReader(f))


def number(v):
    return float(v) if v!="" else None


def selection(rows,h,reg,cut):
    return {(r["model"],number(r["m_out"]),number(r["rw"]),number(r["s"]),
             number(r["beta_in"]),number(r["cg"]),int(r["Nw"])):r for r in rows
             if float(r["H"])==h and r["reg"]==reg and float(r["Lambda_a"])==cut}


def gauge_choices(entries,length,reg,col):
    for b in (1.27,1.60):
        def take(mod,cg,beta):
            return float(entries[mod,None,None,1,beta,cg,length][col])
        yield "G1",b,"",take("G1",None,b)
        for cg in (1,2,3):
            proca=take("G2",cg,b)
            aw=take("G2-T2-add",cg,None)
            yield "G2-T1",b,cg,proca
            yield "G2-T2",b,cg,proca+aw
    for label,a1 in (("G3-no-aw",-2/3),("G3-plus-aw",-.5)):
        yield label,"","",a1*MOMENTS[reg]


def main():
    fieldnames=("family","Lw","H","reg","Lambda_a","xi","m_out","fermion","s","gauge",
                "beta_in","cg","Npsi","Nz","set","S","Lambda_over_MPl","sub_Planckian")
    ferm,gfits=[],[]
    with (OUT/"matter_census.csv").open("x") as f:
        out=csv.writer(f)
        out.writerow(fieldnames)
        for fam,length in PRIMARY.items():
            bybox={L:load_rows(fam,L) for L in BOXES[fam]}
            for h,reg,cut in product((4,6,8),REGULATORS,CUTOFFS):
                E=selection(bybox[length],h,reg,cut)
                def val(key):
                    return float(E[key]["A_ex"])
                t=val(("Qfac",None,None,1,None,None,length)) if fam=="W-DSG-matched" else 0.
                z=val(("Gaussian",None,None,1,None,None,length))
                for b in (1.27,1.60):
                    Ls=np.array([24,48,64,128])
                    y=np.array([float(selection(bybox[L],h,reg,cut)["G1",None,None,1,b,None,L]["A_ex"]) for L in Ls])
                    xp=[]
                    for p in (1,2):
                        X=np.stack((np.ones(4),1./Ls**p),axis=1)
                        coeff=np.linalg.lstsq(X,y,rcond=None)[0]
                        resid=y-X@coeff
                        se=sqrt((resid@resid)/2*np.linalg.inv(X.T@X)[0,0])
                        xp.append((coeff,se,max(abs(resid))))
                    for p,(coeff,se,err) in enumerate(xp,1):
                        gfits.append(dict(family=fam,H=h,reg=reg,Lambda_a=cut,beta_in=b,p=p,
                             A_inf=coeff[0],c=coeff[1],OLS_intercept_SE=se,max_residual=err,
                             model_spread=abs(xp[0][0][0]-xp[1][0][0])))
                for mout in (.30,1.87):
                    continuum=val(("F1",mout,None,None,None,None,960))
                    methods=[("F1","",continuum)]
                    ref=continuum
                    points=[]
                    for s in (.1,.25,.5,1.):
                        model="F2" if s==1 else "F3"
                        row=E[model,mout,1,s,None,None,round(length/s)]
                        value=float(row["A_ex"])
                        points.append((s,value))
                        methods.append((model,s,value))
                    brackets=[(s0,s1) for (s0,v0),(s1,v1) in zip([(0.,ref),*points],points) if v0*v1<0]
                    for s,value in points:
                        ferm.append(dict(family=fam,H=h,Lw=length,reg=reg,Lambda_a=cut,m_out=mout,s=s,
                            F1_960=ref,F3=value,absolute_difference=abs(value-ref),
                            crossover_brackets="|".join(f"[{lo:g},{hi:g}]" for lo,hi in brackets)))
                    for model,s,psi in methods:
                        for gauge,b,cg,g in gauge_choices(E,length,reg,"A_ex"):
                            for xi in (0.,1/6,3/16):
                                counts=[(np_,nz,"minimal") for np_,nz in product(range(3),range(3))]
                                counts.extend((1,nz,"Gaussian" if i<4 else "Gaussian-sensitivity")
                                              for i,nz in enumerate((94,199,304,514,186,392,598,1011)))
                                for np_,nz,label in counts:
                                    S=(1-6*xi)*(t+nz*z)+np_*psi+g
                                    out.writerow((fam,length,h,reg,cut,xi,mout,model,s,gauge,b,cg,np_,nz,label,
                                         S,sqrt(2*pi/S) if S>0 else "",int(S>2*pi)))
    write_csv("fermion_scaling.csv",ferm)
    write_csv("gauge_extrapolation.csv",gfits)


if __name__=="__main__":
    main()

