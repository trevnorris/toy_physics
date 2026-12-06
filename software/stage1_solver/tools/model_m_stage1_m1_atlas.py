"""Classical wall and theta spectrum in the pure DSG sector, plus both scattering parities."""
import csv
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

data=Path("research/pde_ledger_v3/_measurements/model_m_stage1_m1_data")
tools=Path(__file__).parent
epsilons=["1e-6","1e-4","1e-2","0.1","0.5","3.5","3.9","4.5"]

def seed(e):
    k=math.sqrt(1+e/4)
    def mismatch(en):
        def ode(x,u):
            z=k*x
            well=-2/(math.cosh(z)**2*(1+e/(4+e)*math.sinh(z)**2))
            return [u[1],(k*k+well-en)*u[0]]
        y=solve_ivp(ode,(22/k,0),[1,-math.sqrt(max(0,k*k-en))],method="DOP853",
                    atol=2e-11,rtol=2e-10).y[:,-1]
        return y[1]
    return brentq(mismatch,0,k*k)

def geometry(e,tb):
    k=math.sqrt(1+e/4)
    edge=math.asinh(1/math.tan(tb/4)*math.sqrt((4+e)/e))/k
    # Positive angle distance from 2pi. This form avoids loss near the false vacuum.
    def vel(t):
        return 2*math.cos(t/4)*math.sqrt(e+4*math.sin(t/4)**2)
    tmax=2*math.pi-tb
    def integ(t):
        return quad(lambda u:vel(u)**-3,0,t,epsabs=1e-12,epsrel=4e-13)[0]
    ie=integ(tmax)
    metric_in=quad(lambda t:vel(t)*(integ(t)/ie)**2,0,tmax,epsabs=1e-11,epsrel=4e-12)[0]/2
    metric_out=quad(vel,tmax,2*math.pi,epsabs=1e-12)[0]/2
    return dict(epsilon=e,theta_b_over_pi=tb/math.pi,H_over_ell0=2*edge,
                tension_over_V0ell0=8*math.sqrt(4+e)+4*e*math.asinh(2/math.sqrt(e)),
                curvature_over_V0_by_ell0=1/(2*ie),K_H_over_V0ell0=metric_in+metric_out)

def phases(e,ks,R,rtol):
    # Evolve even/odd standing waves with identical k arrays. Project on free waves at R.
    k=np.asarray(ks)
    def pot(x):
        if e is None: return -2/math.cosh(x)**2
        kap=math.sqrt(1+e/4)
        t=2*math.pi+4*math.atan(math.sqrt(e/(4+e))*math.sinh(kap*x))
        return math.cos(t)-1+e/4*(math.cos(t/2)-1)
    def rhs(x,y):
        ev,de,od,do=y.reshape(4,-1)
        factor=pot(x)-k*k
        return np.concatenate((de,factor*ev,do,factor*od))
    init=np.array([np.ones_like(k),np.zeros_like(k),np.zeros_like(k),k])
    state=solve_ivp(rhs,(0,R),init.ravel(),method="DOP853",rtol=rtol,atol=rtol*0.015)
    if not state.success: raise RuntimeError(state.message)
    ev,de,od,do=state.y[:,-1].reshape(4,-1)
    def unwrap(angle):
        phase=(angle-k*R+np.pi/2)%np.pi-np.pi/2
        return np.unwrap(2*phase[::-1])[::-1]/2
    return np.array([unwrap(np.arctan2(-de/k,ev)),unwrap(np.arctan2(od,do/k))])

def main():
    table=[]; geometry_rows=[]; scattering=[]
    ks=np.unique(np.r_[np.geomspace(1.e-4,32,90),[0.001,0.01,0.1,1,5,10]])
    with tempfile.TemporaryDirectory() as temp:
        binary=Path(temp)/"spectrum"
        subprocess.run(["g++","-O2","-std=gnu++17",str(tools/"model_m_stage1_m1_spectrum.cpp"),
                        "-lquadmath","-o",str(binary)],check=True)
        for text in epsilons:
            e=float(text)
            lines=subprocess.check_output([str(binary),text,str(seed(e))],text=True)
            table.extend(line.split("\t") for line in lines.splitlines())
            geometry_rows.extend(geometry(e,angle) for angle in [math.pi/3,math.pi/2,2*math.pi/3])
    for e in [None]+list(map(float,epsilons)):
        coarse=phases(e,ks,32,4e-10); fine=phases(e,ks,42,2e-11)
        for n,k in enumerate(ks):
            scattering.append(dict(epsilon=e,k=float(k),even=fine[0,n],odd=fine[1,n],
                   even_spread=abs(fine[0,n]-coarse[0,n]),odd_spread=abs(fine[1,n]-coarse[1,n])))
    with (data/"collocation.tsv").open("w") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow("epsilon order cells kappa_R lambda omega shooting_residual wall_residual zero_mode_residual".split())
        w.writerows(table)
    (data/"classical_geometry.json").write_text(json.dumps(geometry_rows,indent=2)+"\n")
    (data/"scattering.json").write_text(json.dumps(scattering,indent=2)+"\n")
    print("collocation",len(table),"geometry",len(geometry_rows),"scattering",len(scattering))
if __name__=="__main__": main()
