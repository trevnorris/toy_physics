"""Representative cut spectra, static force, and independent right-half-plane inversion."""
import json
import math
import sys
from functools import lru_cache
from fractions import Fraction as F
import mpmath as mp
import numpy as np
from scipy.integrate import quad
from path_a_stage3_a3a_common import Ledger,DATA,PREFIX,terms
from path_a_stage3_a3a_bank import Adaptive
from path_a_stage3_a3a_kernel import acb,arb,ctx
from path_a_stage1_a1_metric_kernel import logarithm_moments
def mpq(q):
    return mp.mpf(q.numerator)/q.denominator
def dec(x):
    return mp.nstr(x,45)
def midpoint(a):
    return mp.mpf(a.mid().str(65, radius=False))
def rho_value(model,s):
    hh=model.H(acb(s))
    return [float((h.imag/(arb.pi()*arb(s)*abs(h)**2)).mid()) for h in hh]
def finite_integrals(func,cuts,orders):
    totals=[]
    for n in orders:
        nodes,weights=np.polynomial.legendre.leggauss(n);s=0.0
        for a,b in zip(cuts,cuts[1:]):
            for x,w in zip(nodes,weights):
                th=(x+1)*math.pi/4
                t=a+(b-a)*math.sin(th)**2
                s+=w*(math.pi/4)*(b-a)*math.sin(2*th)*func(t)
        totals.append(s)
    return totals

def response(pop,n):
    out=Ledger("response_"+pop+str(n))
    case=dict(group="composite",n=n,pop=pop,r=".05")
    glob=[json.loads(l) for l in (DATA/(PREFIX+"_composite_global.jsonl")).read_text().splitlines()]
    check=next(i for i in glob if i["case"]==case)
    if any(c["upper"] or c["euclidean"] for c in check["channels"]):
        out.emit("domain",case=case,global_count=check);return
    model=Adaptive(case);A=midpoint(model.A);R=[2/A,-1/A]
    cuts=sorted(map(float,model.thresholds))
    ext=[model.exterior(ch) for ch in range(2)]
    contact=[0 if b!=0 or index!=1 else -1/float(a) for S,index,a,b,rel in ext]
    out.emit("spectral_representation",case=case,A=dec(A),origin_residues=[dec(r) for r in R],contact=contact,thresholds=cuts,continuum="Im H+/(pi s |H+|^2); plus R0 delta(s)",global_counts=check["channels"])
    @lru_cache(maxsize=196608)
    def rho(s):
        return rho_value(model.model,s)
    for s in [(a+b)/2 for a,b in zip(cuts,cuts[1:])]+[2*cuts[-1],10*cuts[-1],100*cuts[-1]]:
        hs=model.model.H(acb(s))
        out.emit("spectral_sample",s=s,density=[(h.imag/(arb.pi()*s*abs(h)**2)).str(45) for h in hs])
    for r in (1.,10.,100.,1000.):
        nodes=sorted({0.,*(math.sqrt(d) for d in cuts if math.sqrt(d)<80/r),80/r,1/r,4/r,16/r,40/r})
        val=[]
        for ch in range(2):
            f=lambda u:2*u*rho(u*u)[ch]*math.exp(-r*u)
            v=finite_integrals(f,nodes,(32,64))
            d=finite_integrals(lambda u:-u*f(u),nodes,(32,64))
            val.append((float(R[ch])+v[-1],d[-1]))
            out.emit("static_basis",r=r,ch=ch,integrals=v,radial_derivatives=d,mu_max=nodes[-1])
        g=float(A);phi=g*(2*val[0][0]+val[1][0])/3;psi=g*(val[0][0]-val[1][0])/3
        deriv=g*(2*val[0][1]+val[1][1])/3
        out.emit("static",r=r,Phi_over_minus_GM_r=phi,Psi_over_minus_GM_r=psi,gamma=psi/phi,G_eff_over_G=phi-r*deriv)
    entries=terms(case)
    def inv(p,k,ch):
        z=-p*p-k*k
        if mp.im(z)<0:return mp.conj(inv(mp.conj(p),k,ch))
        bulk=mp.mpc(0)
        for d,row in entries.items():
            js=logarithm_moments(mpq(d),-z)
            bulk-=sum(mpq(w)*v for w,v in zip(row[1+3*ch:4+3*ch],js))
        zA=sum(mpq(row[0]*d)*mp.log(mpq(d)) for d,row in entries.items() if d)
        H=(zA/2 if ch==0 else -zA)+(1 if ch==0 else 6)*z*bulk
        return 1/(z*H)
    for k in (.01,.1,.5,1.,2.,5.):
        for t in (1.,3.):
            omega=sorted({math.sqrt(k*k+d) for d in cuts})
            split=omega[-1]+2*math.pi/t;omega.append(split)
            for ch in range(2):
                def dens(w):
                    return 2*rho(max(w*w-k*k,1e-300))[ch]
                f=lambda w:dens(w)*math.sin(w*t)
                finite=finite_integrals(f,omega,(48,96))
                tail,err=quad(dens,split,math.inf,weight="sin",wvar=t,epsabs=5e-11,limlst=150,limit=200)
                cut=-float(R[ch])*math.sin(k*t)/k-finite[-1]-tail
                values=[mp.invertlaplace(lambda p:inv(p,mp.mpf(str(k)),ch)-contact[ch],t,method="dehoog",degree=d) for d in (36,55)]
                out.emit("retarded",k=k,t=t,ch=ch,negative_t_minus_one=0,cut=cut,bromwich=list(map(dec,values)),cut_minus_bromwich=cut-float(values[-1]),finite_panels=finite,oscillatory_tail=tail,tail_quad_error=err)
if __name__=="__main__":
    mp.mp.dps=65
    response(sys.argv[1],int(sys.argv[2]))
