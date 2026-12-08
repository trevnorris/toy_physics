"""Spin-factored continuum thin-wall model and independently discretized finite boxes."""
from math import ceil, log
import mpmath as mp
import numpy as np
from scipy.linalg import eigh_tridiagonal
from m1e_response import write_csv
from m1e_spectra import MOMENTS, spectral_weight, factored_potential

REGS = ("PV2","PV3","G","sharp")


def deficit(M,reg):
    M = mp.mpf(M)
    def integrand(u):
        if not u:
            return mp.mpf(0)
        x = (u/M)**2
        w = (-mp.expm1(-x))**int(reg[-1]) if reg.startswith("PV") else (
            mp.exp(-1/x) if reg=="G" else 1)
        return 2*M**2*w*mp.erfc(u)/u**3
    moment = {"PV2":mp.log(4),"PV3":mp.log(mp.mpf(64)/27)}.get(reg,1)
    if reg=="sharp":
        # Translate, scale and remove the common exponential before quadrature.
        value = mp.quad(lambda v:mp.exp(M*M)*integrand(M+v/(2*M))/(2*M),[0,1,8,mp.inf])
        return mp.exp(-M*M)*value
    return mp.quad(integrand,[0,1,mp.sqrt(M) if M>1 else 2,mp.inf])/moment


def formulas(M,reg):
    M = mp.mpf(M)
    if reg=="G":
        return mp.exp(-2*M),mp.exp(-2*M)
    if reg=="sharp":
        return (1+2*M**2)*mp.erfc(M)-2*M/mp.sqrt(mp.pi)*mp.exp(-M**2),mp.exp(-M**2)/(mp.sqrt(mp.pi)*M**3)
    if reg=="PV2":
        return None,1/(2*mp.log(4)*M**2)
    return None,3/(8*mp.log(mp.mpf(64)/27)*M**4)


def finite_levels(diag,spacing):
    # Reflection about site zero splits the periodic nearest-neighbour matrix.
    # Normalize endpoint vectors in the even block; odd block has Dirichlet endpoints.
    half = len(diag)//2
    even = np.full(half,-1/spacing**2)
    even[[0,-1]] *= np.sqrt(2)
    odd = np.full(half-2,-1/spacing**2)
    e = eigh_tridiagonal(diag[:half+1],even,eigvals_only=True,lapack_driver="sterf")
    o = eigh_tridiagonal(diag[1:half],odd,eigvals_only=True,lapack_driver="sterf")
    return np.sort(np.r_[e,o])


def box(length,spacing):
    nodes = round(length/spacing)
    w = ((np.arange(nodes)+nodes//2)%nodes-nodes//2)*spacing
    images = ceil(-log(1e-19)/length)
    f = sum(1/np.cosh(w+j*length) for j in range(-images,images+1))
    fac = finite_levels(2/spacing**2+factored_potential(f,spacing),spacing)
    raw = finite_levels(2/spacing**2+1-2/np.cosh(w)**2,spacing)
    ref = 1+(2*np.sin(np.pi*np.arange(nodes)/nodes)/spacing)**2
    return raw,fac,ref,images


def main():
    mp.mp.dps=70
    rows,masses,boxes = [],[],[]
    target = {}
    for reg,points in (("PV2",(20,50,1000)),("PV3",(30,50,100)),("G",(20,)),("sharp",(30,))):
        for M in sorted({1,2,4,10,*points}):
            d = deficit(M,reg)
            exact,tail = formulas(M,reg)
            if exact is not None and abs(d/exact-1)>mp.mpf("1e-45"):
                raise ArithmeticError((M,reg,d,exact))
            rows.append(dict(reg=reg,M=M,deficit=mp.nstr(d,48),ratio=mp.nstr(1-d,48),
                exact=mp.nstr(exact,48) if exact is not None else "",leading=mp.nstr(tail,48),
                deficit_over_leading=mp.nstr(d/tail,24)))
            target[M,reg] = float(1-d)
        z = mp.mpf("1e-8")
        w = {"PV2":lambda x:(-mp.expm1(-x))**2,"PV3":lambda x:(-mp.expm1(-x))**3,
             "G":lambda x:mp.exp(-1/x),"sharp":lambda x:mp.mpf(1)}[reg]
        start = 1 if reg=="sharp" else 0
        moment = {"PV2":mp.log(4),"PV3":mp.log(mp.mpf(64)/27)}.get(reg,1)
        shift = mp.quad(lambda x:w(x)*(-mp.expm1(-z*x))/x**2,[start,2,1/z,mp.inf])/moment
        masses.append(dict(reg=reg,m_b_over_Lambda="0.0001",one_minus_F_over_F0=mp.nstr(shift,48)))
    write_csv("thin_continuum.csv",rows)
    write_csv("thin_shift.csv",masses)
    prior = {}
    for length in (32,48,64):
        for spacing in (.04,.02,.01):
            raw,fac,ref,images = box(length,spacing)
            for label,spec in (("factorized",fac),("projected-raw",raw)):
                for M in (1,2,4,10):
                    for reg in REGS:
                        weights = spectral_weight(spec[1:]*M**2,reg)
                        value = 1+(sum(weights)-sum(spectral_weight(ref*M**2,reg)))/MOMENTS[reg]
                        key = (length,label,M,reg)
                        older = prior.get(key)
                        extrap = (4*value-older)/3 if older is not None else None
                        boxes.append(dict(Lw_Mout=length,hw_Mout=spacing,N=round(length/spacing),
                            images_each_side=images,operator=label,M=M,reg=reg,light_e0_over_Lambda2=spec[0]*M**2,
                            lowest_excited_over_Lambda2=spec[1]*M**2,ratio=value,
                            difference=value-target[M,reg],Richardson=extrap if extrap is not None else "",
                            Richardson_difference=extrap-target[M,reg] if extrap is not None else ""))
                        prior[key] = value
    write_csv("thin_boxes.csv",boxes)
    final = [r for r in boxes if r["Lw_Mout"]==64 and r["hw_Mout"]==.01]
    if max(abs(r["Richardson_difference"]) for r in final)>=1e-5:
        raise ArithmeticError("thin-wall extrapolated box target")


if __name__=="__main__":
    main()

