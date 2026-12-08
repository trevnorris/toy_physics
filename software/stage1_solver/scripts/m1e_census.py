"""Periodic wall and exterior traces. All masses and lengths use the native unit a."""
import argparse
from itertools import product
from math import pi, sqrt
import numpy as np
from scipy.linalg import eigh, svd

from m1e_response import write_csv
from m1e_spectra import (CUTOFFS, MOMENTS, REGULATORS, dsg, factored_potential,
                         kinetic, normal_grid, spectral_weight, tangent_window)
from m1e_wall_check import PREPARATIONS

EPS = dict((h,float(e)) for h,e in PREPARATIONS)
BOXES = {"W-M1c":(24,48,64,128),"W-DSG-matched":(24,48,64,96,128)}
PRIMARY = {"W-M1c":24,"W-DSG-matched":96}


def wall(family,width,length,nodes):
    w = normal_grid(length,nodes)
    if family=="W-M1c":
        W = tangent_window(w,length,width)
        z = np.arcsinh(3.)*np.tan(pi*w/length)/np.tan(pi*width/(2*length))
        dz = (pi/length)*np.arcsinh(3.)/(np.cos(pi*w/length)**2*np.tan(pi*width/(2*length)))
        dW = -2*W**2*np.sinh(np.clip(z,-60,60))*np.cosh(np.clip(z,-60,60))*dz/9
        dW[abs(z)>=60] = 0
        return W,dW,None
    eps = EPS[width]
    W,_,f = dsg(w,length,.5,eps)
    amp = sqrt(eps/(4+eps))
    rate = .5*sqrt(1+eps/4)
    dW = -2*W**2*(amp*np.sinh(rate*w))*(amp*rate*np.cosh(rate*w))
    dW[0] = 0.  # symmetric derivative at the periodic seam
    return W,dW,f


def prepare(rows,base,W,levels,hom,local,**kw):
    """Unweighted real-block traces; a1 and signed a0 applied explicitly in each row."""
    sector = kw["sector"]
    a1,a0 = {"theta":(1/6,1),"z":(1/3,2),"psi":(1/3,-4),"Proca":(-.5,3),
             "aw":(1/6,1),"G1":(-.5,3)}[sector]
    f2 = W**2
    norm = np.sum(f2)*base["Lw"]/len(W)
    band = kw.pop("band",None)
    min_raw = min(levels)
    ground = kw.pop("exact_zero",False)
    # Raw Fourier ground is retained in e0_raw including roundoff.
    if min_raw < -1e-8:
        raise ArithmeticError(f"negative spectrum {base} {kw} {min_raw}")
    levels = np.maximum(levels,0.)
    if ground:
        levels[0] = 0.
    for reg,cut in product(REGULATORS,CUTOFFS):
        fv = spectral_weight(levels/cut**2,reg)
        outer = spectral_weight(hom/cut**2,reg)
        total = fv.sum()
        excess = total-outer.sum()
        loc = fv@local-outer.sum()*f2.mean()
        vacuum = ""
        if reg!="PV2":
            vacuum = -a0*cut**4*(spectral_weight(levels/cut**2,reg,True).sum()
                                   -spectral_weight(hom/cut**2,reg,True).sum())/(32*pi**2)
        r = dict(**base,**kw,Nw=len(W),reg=reg,Lambda_a=cut,H_eff=W.sum()*base["Lw"]/len(W),
            f2_integral=norm,e0_raw=min_raw,e1=levels[1],a1_minimal=a1,signed_a0=a0,
            A_tot=total*a1,A_hom=outer.sum()*a1,A_ex=excess*a1,
            A_loc_peak=loc*a1/W.max()**2,A_loc_unit=loc*a1/norm,
            A_light=a1*fv[0],A_next=a1*fv[1],A_rest_ex=a1*(excess-fv[0]-fv[1]),
            A_low_ex="",A_high_ex="",E_ex_a4=vacuum)
        if band is not None:
            low = fv@band[0]-outer@band[1]
            r.update(A_low_ex=a1*low,A_high_ex=a1*(excess-low))
        rows.append(r)


def bosons(rows,base,W,profile):
    n = len(W)
    K,k2 = kinetic(n,n,False)
    def process(h,hom,sector,model,beta="",cg="",zero=False):
        val,v = eigh(h,driver="evd")
        prepare(rows,base,W,val,hom,(v**2).T@W**2,sector=sector,model=model,
                beta_in=beta,cg=cg,m_out="",rw="",s=1,exact_zero=zero)
    if profile is not None:
        process(K+np.diag(factored_potential(profile,1)),k2+.25*(1+EPS[base["H"]]/4),
                "theta","Qfac",zero=True)
    process(K+np.diag(1-.99*W),k2+1,"z","Gaussian")
    D = np.roll(np.eye(n),1,axis=1)-np.eye(n)
    for beta_in in (1.27,1.60):
        beta = .45+(beta_in-.45)*W
        B = (np.sqrt((beta+np.roll(beta,-1))/2)[:,None]*D)/np.sqrt(beta)[None,:]
        H = B.T@B
        # Combined harmonic Maxwell plus a_w has the same total a1,a0 as Proca,
        # but different local profiles. Correct the local positive-zero block below.
        start = len(rows)
        process(H,k2,"G1","G1",beta_in,zero=True)
        # For the a_w bond zero mode use the site w convention w+1/2.
        prob_v = beta/beta.sum()
        inv_mid = 2/(beta+np.roll(beta,-1))
        prob_w = inv_mid/inv_mid.sum()
        delta = (prob_w-prob_v)@(W**2)/6
        for row in rows[start:]:
            row["A_loc_peak"] += MOMENTS[row["reg"]]*delta/W.max()**2
            row["A_loc_unit"] += MOMENTS[row["reg"]]*delta/row["f2_integral"]
        for cg in (1,2,3):
            mb2 = 1.5*cg**2
            process(H+np.diag(mb2*(1-W)),k2+mb2,"Proca","G2",beta_in,cg)
            if beta_in==1.27:
                process(K+np.diag(mb2*(1-W)),k2+mb2,"aw","G2-T2-add","",cg)


def fermions(rows,base):
    length = base["Lw"]
    for n in (240,480,960):
        W,dW,_ = wall(base["family"],base["H"],length,n)
        K,k2 = kinetic(n,length,True)
        for mout in (.30,1.87):
            m = mout-(mout+1.1)*W
            # Reflection w -> -w interchanges the two partner blocks, and W^2 is even.
            val,vec = eigh(K+np.diag(m*m-(mout+1.1)*dW),driver="evd")
            prepare(rows,base,W,val,k2+mout**2,(vec**2).T@W**2,sector="psi",model="F1",
                    beta_in="",cg="",m_out=mout,rw="",s="")
    for spacing,rw in ((1,.5),(1,.8),(1,1.),(1,1.2),(.5,1.),(.25,1.),(.1,1.)):
        n = round(length/spacing)
        W,_,_ = wall(base["family"],base["H"],length,n)
        S = np.roll(np.eye(n),1,axis=1)
        k = 2*pi*np.fft.fftfreq(n,spacing)
        for mout in (.30,1.87):
            m = mout-(mout+1.1)*W
            D = np.diag(m+rw/spacing)-((rw+1)*S+(rw-1)*S.T)/(2*spacing)
            # For an even wall reflection maps right to left singular subspaces.
            val,vt = None,None
            _,sig,vt = svd(D,full_matrices=False,lapack_driver="gesdd")
            val = sig[::-1]**2
            v = vt[::-1]
            hom = (mout+rw*(1-np.cos(spacing*k))/spacing)**2+(np.sin(spacing*k)/spacing)**2
            band = None
            if spacing==1:
                low = abs(np.fft.fftfreq(n)*n)<n/4
                band = ((abs(np.fft.fft(v,axis=1)[:,low])**2).sum(axis=1)/n,low.astype(float))
            prepare(rows,base,W,val,hom,(v**2)@W**2,sector="psi",model="F2" if spacing==1 else "F3",
                    beta_in="",cg="",m_out=mout,rw=rw,s=spacing,band=band)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("family",choices=BOXES)
    parser.add_argument("length",type=int)
    args=parser.parse_args()
    family,length=args.family,args.length
    rows=[]
    for width in PREPARATIONS:
        h=width[0]
        if h not in (4,6,8) and length!=PRIMARY[family]:
            continue
        base=dict(family=family,H=h,Lw=length)
        W,_,f=wall(family,h,length,length)
        bosons(rows,base,W,f)
        fermions(rows,base)
    write_csv(f"sector_{family}_{length}.csv",rows)


if __name__=="__main__":
    main()

