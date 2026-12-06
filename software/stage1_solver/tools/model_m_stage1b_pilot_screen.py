"""Homogeneous one-loop screen. Finite-N CP thresholds are never replaced by the flat saddle."""
import csv
import functools
import json
import math
from pathlib import Path
import subprocess
import tempfile
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import ive

data=Path("research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data")
tools=Path(__file__).parent
def save_csv(name,rows):
    with (data/name).open("w") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def read_csv(name):
    with (data/name).open() as f: return list(csv.DictReader(f))
def integrate(fun,tol):
    parts=[quad(fun,lo,hi,epsabs=tol,epsrel=tol,limit=300)[0] for lo,hi in [(0,1),(1,32),(32,math.inf)]]
    return sum(parts)
def scaled_bessel(n,x):
    if x<1e5: return ive(n,x)
    a=4*n*n
    return (1-(a-1)/(8*x)+(a-1)*(a-9)/(2*(8*x)**2))/(math.sqrt(2*math.pi*x))
@functools.lru_cache(None)
def scalar(h,tol):
    def kernel(t):
        return math.exp(-h*t)*scaled_bessel(0,2*t)**5
    def logkernel(t):
        if t<1e-4:
            return -math.exp(-t)*math.expm1(-(h-1)*t+5*math.log(scaled_bessel(0,2*t)))/t
        return (math.exp(-t)-kernel(t))/t
    green=integrate(kernel,tol)
    beta=integrate(lambda t:t*math.exp(-h*t)*scaled_bessel(0,2*t)**3*scaled_bessel(1,2*t)**2/3,tol)
    return green,beta,integrate(logkernel,tol)
def homogeneous_b(frac,tc,tol):
    if frac==0: return dict(t=0,h=None,free=-1.,beta=0.,slope=5.)
    t=frac*tc
    mass=brentq(lambda h:2*scalar(h,tol)[0]-t,0,4/t,xtol=5e-14)
    _,beta,logarithm=scalar(mass,tol)
    return dict(t=t,h=mass,free=math.log(t/2)+logarithm-t*mass/2,beta=beta,slope=1/t-mass/2)
def main():
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/"bz"
        subprocess.run(["g++","-std=c++17","-O3",str(tools/"model_m_stage1b_pilot_bz.cpp"),"-o",str(exe)],check=True)
        with (data/"wilson_bz.csv").open("w") as f: subprocess.run([str(exe)],stdout=f,check=True)
    modes={(int(r["nodes"]),round(float(r["mass"]),6)):r for r in read_csv("wilson_bz.csv")}
    records=[];shifts=[];calibration=[];pressure=[]
    for tol in [3e-10,3e-12]:
        tc=2*scalar(0,tol)[0]
        for frac in [0,.01,.1,.5,.8,.95]:
            row=homogeneous_b(frac,tc,tol)
            calibration.append(dict(tol=tol,t_ratio=frac,tc_flat_infinite_N=tc,**row))
        for mass in [.1,.2,.5,1.,2.,5.,10.]:
            g,b,l=scalar(mass**2,tol)
            records.append(dict(tol=tol,m=mass,green=g,beta_one_complex=b,logdet=l))
    save_csv("scalar_bessel.csv",records);save_csv("cp_flat_saddle.csv",calibration)
    for m0,m1 in [(0,.1),(0,.2),(0,.4),(.05,.1)]:
        for grid in [12,24,40,56]:
            inn=modes[(grid,round(m0-m1,6))];out=modes[(grid,round(m0+m1,6))]
            diff=float(inn["free_energy"])-float(out["free_energy"])
            pressure.append(dict(nodes=grid,m0=m0,m1=m1,free_excess_in_minus_out=diff,
                 pressure_in_minus_out=-diff,beta_in=inn["beta"],beta_out=out["beta"],
                 curvature_at_zero=-m1/4*float(out["dF_dm"])))
    save_csv("wilson_pressure.csv",pressure)
    inputs=[]
    for mi in [.1,.2,.5]:
        for mo in [1.,2.,5.,10.]:
            si=scalar(mi*mi,3e-12);so=scalar(mo*mo,3e-12)
            for lam in [0,.1,1.]:
                inputs.append(("A_one_loop",mi,mo,lam,si[1],so[1],si[2]-so[2],(mi*mi-mo*mo)*so[0]/8))
    cp={r["t_ratio"]:r for r in calibration if r["tol"]==3e-12}
    for i in [.5,.8,.95]:
        for o in [0,.01,.1]:
            si=cp[i];so=cp[o];dt=si["t"]-so["t"]
            inputs.append(("B_flat_large_N_diff",i,o,"",si["beta"],so["beta"],si["free"]-so["free"],so["slope"]*dt/8))
    for name,inn,out,lam,bi,bo,dF,curv in inputs:
        for w in pressure:
            if w["nodes"]!=56: continue
            for n in [4,16,64,100,200,512]:
                for cutoff in [5,10]:
                    for gt in [1e-6,1e-3,1e-1]:
                        factor=gt*cutoff**5
                        de=factor*(n*dF+w["free_excess_in_minus_out"])/2
                        dk=factor*(n*curv+w["curvature_at_zero"])
                        shifts.append(dict(sector=name,in_parameter=inn,out_parameter=out,lambda_z=lam,N=n,
                            control=(n in [4,16]),cutoff=cutoff,gtheta=gt,N_gtheta_cutoff5=n*factor,
                            m0=w["m0"],m1=w["m1"],beta_z_in=n*bi,beta_z_out=n*bo,beta_psi_in=w["beta_in"],
                            beta_psi_out=w["beta_out"],delta_epsilon=de,delta_kappa2=dk,
                            bare_first_harmonic_shift=-dk+de/4,bare_half_harmonic_shift=-de,
                            minimum_tree_kappa2_for_positive_untuned_curvature=-dk))
    save_csv("homogeneous_screen.csv",shifts)
    print("conditional homogeneous rows",len(shifts),"Bessel refinements",len(records),"Wilson grid refinements",len(pressure))
if __name__=="__main__": main()
