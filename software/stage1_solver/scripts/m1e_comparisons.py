"""Independent scalar BZ quadrature, matched smooth comparison and exterior-stencil sensitivity."""
import csv
from itertools import product
from math import pi,sqrt,cosh
import numpy as np
from scipy.integrate import quad_vec
from scipy.special import ive
from m1e_response import OUT,write_csv
from m1e_census import PRIMARY,EPS
from m1e_combine import selection,load_rows
from m1e_lattice_kernel import backgrounds
from m1e_spectra import REGULATORS,CUTOFFS,kinetic,spectral_weight


def csvrows(name):
    with (OUT/name).open() as f:
        return list(csv.DictReader(f))


def bessel(z,order):
    if z<1e6:
        return ive(order,z)
    u=4*order**2
    return (1-(u-1)/(8*z)+(u-1)*(u-9)/(128*z*z))/sqrt(2*pi*z)


def schwinger(slab,hom,s,mult):
    def function(t):
        dt=np.sum(np.expm1(-t*slab)-np.expm1(-t*hom)) if t<.1 else (
            np.exp(-t*slab).sum()-np.exp(-t*hom).sum())
        a,b=bessel(2*t,0),bessel(2*t,1)
        return mult*dt*np.array([-a**4/(2*t*s**4),
                (4*(a-b)*a**3-b**2*a**2/t)/(2*s**4),b**3*a/(12*s**2),-a**4/(2*s**2)])
    pairs=[quad_vec(function,x,y,epsabs=1e-11,epsrel=3e-12) for x,y in
           ((0,1),(1,32),(32,1024),(1024,np.inf))]
    return sum(x for x,y in pairs),sum(y for x,y in pairs)


def main():
    checks,matches,exterior,convergence=[],[],[],[]
    for family,length in PRIMARY.items():
        rows=load_rows(family,length)
        for s in (1,.5,.25):
            _,spectra=backgrounds(family,6,length,s)
            data=csvrows(f"lattice_{family}_H6_s{s:g}_IR0.csv")
            by=lambda n,method,sec:next(r for r in data if r["method"]==method
                 and int(r["N_par"])==n and r["sector"]==sec and r["reference"]=="excess")
            for sector in ("psi",*spectra):
                r=by(48,"Duffy",sector)
                for key in ("energy_a4","Pi0_a4","A_a2"):
                    value=float(r[key])
                    tol=1e-7+1e-5*abs(value)
                    diff=value-float(by(32,"Duffy",sector)[key])
                    tensor=value-float(by(48,"tensor",sector)[key])
                    convergence.append(dict(family=family,H=6,s=s,sector=sector,observable=key,
                        Duffy48=value,Duffy48_minus_32=diff,Duffy48_minus_tensor48=tensor,
                        target=tol,primary_refinement_pass=abs(diff)<=tol,tensor_agrees=abs(tensor)<=tol))
            for sector,(val,hom) in spectra.items():
                mult=1 if sector=="theta" else 2
                integ,err=schwinger(val,hom,s,mult)
                r=by(48,"Duffy",sector)
                for observable,ref in zip(("energy_a4","Pi0_a4","A_a2","A_coefficient_xi"),integ):
                    num=float(r[observable])
                    checks.append(dict(family=family,H=6,s=s,sector=sector,observable=observable,
                        Bessel=ref,Duffy48=num,difference=num-ref,Bessel_vector_error=err,
                        tolerance=1e-7+1e-5*abs(ref)))
            if family=="W-DSG-matched" and s==.25:
                for reg,cut,xi in product(REGULATORS,CUTOFFS,(0.,1/6,3/16)):
                    E=selection(rows,6,reg,cut)
                    smooth=float(E["F3",1.87,1,.25,None,None,round(length/s)]["A_ex"])
                    lat=float(by(48,"Duffy","psi")["A_a2"])
                    for sector,(val,hom) in spectra.items():
                        mult=1 if sector=="theta" else 2
                        smooth+=mult*(1/6-xi)*(spectral_weight(val/(s*cut)**2,reg).sum()
                                              -spectral_weight(hom/(s*cut)**2,reg).sum())
                        r=by(48,"Duffy",sector)
                        lat+=float(r["A_a2"])+xi*float(r["A_coefficient_xi"])
                    matches.append(dict(family=family,Lw=length,H=6,s=s,reg=reg,Lambda_a=cut,xi=xi,
                        mask="theta+z+psi",smooth_A_over_hLambda2=smooth,
                        lattice_A_over_hLambda2=lat*32*pi*pi/cut**2,lattice_A_a2=lat,
                        smooth_A_a2=smooth*cut**2/(32*pi*pi)))
    for L in (24,48,64,96,128):
        rows=load_rows("W-DSG-matched",L)
        _,k2=kinetic(L,L,False)
        for r in rows:
            if r["model"]!="Qfac":
                continue
            h,cut=float(r["H"]),float(r["Lambda_a"])
            kappa2=.25*(1+EPS[h]/4)
            stencil=2*(cosh(sqrt(kappa2))-1)
            shift=(spectral_weight((k2+kappa2)/cut**2,r["reg"]).sum()
                   -spectral_weight((k2+stencil)/cut**2,r["reg"]).sum())/6
            old=float(r["A_ex"])
            exterior.append(dict(H=h,Lw=L,reg=r["reg"],Lambda_a=cut,continuum_mass2=kappa2,
                        stencil_tail_mass2=stencil,A_ex_continuum_mass=old,A_ex_tail_mass=old+shift))
    write_csv("lattice_convergence.csv",convergence)
    write_csv("lattice_scalar_independent.csv",checks)
    write_csv("matched_three_sector.csv",matches)
    write_csv("theta_exterior_sensitivity.csv",exterior)
    if any(not r["primary_refinement_pass"] for r in convergence) or any(abs(r["difference"])>r["tolerance"] for r in checks):
        raise ArithmeticError("independent scalar integral or primary lattice refinement target")


if __name__=="__main__":
    main()

