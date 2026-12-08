"""Continuum half-line wall, normal modes, level-set metric and leading portal width."""
import csv
import json
from math import asinh, atan, pi, sqrt
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.integrate import quad, simpson, solve_bvp, solve_ivp
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[3]
MEAS = ROOT / "research/pde_ledger_v3/_measurements"
OUT = MEAS / "model_m_stage1d_data"
EPS = (1e-6, 1e-5, 1e-4, .001, .01, .1, .5, 1., 2., 3.5)


def write_csv(name, rows):
    with (OUT / name).open("w") as target:
        writer = csv.DictWriter(target, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def wall(e, tol, padding):
    k = sqrt(1 + e/4)
    a = sqrt(e/(4+e))
    face = asinh(1/a)/k
    end = face + padding
    x = np.linspace(0, end, 550)
    # Seed from a numerical first-integral IVP. The thin splitting makes
    # a shifted isolated-leaflet seed poorly conditioned near e=0.
    def descent(_, y):
        return -2*np.hypot(np.sin(y/2),np.sqrt(e)*np.sin(y/4))
    guess = solve_ivp(descent,(0,end),[2*pi],t_eval=x,rtol=1e-11,atol=1e-14).y[0]
    def eq(_, y):
        return np.vstack((y[1], np.sin(y[0]) + .5*e*np.sin(y[0]/2)))
    def bc(left, right):
        return [left[0]-2*pi, right[1]+k*right[0]]
    sol = solve_bvp(eq, bc, x, [guess, descent(x,guess)], tol=tol, max_nodes=30000)
    if not sol.success:
        raise RuntimeError(sol.message)
    def mode(odd):
        def ode(t, y, eig):
            th = sol.sol(t)[0]
            return np.vstack((y[1], (np.cos(th)+e/4*np.cos(th/2)-eig[0])*y[0]))
        # Logarithmic tail BC, using a decay exponent as the eigenparameter.
        def decaying(t,y,decay):
            return ode(t,y,[k*k-decay[0]**2])
        def boundary(left,right,decay):
            return [left[0] if odd else left[1], right[1]+decay[0]*right[0],
                    (left[1] if odd else left[0])-1]
        f = 1/np.cosh(x-face) + (-1 if odd else 1)/np.cosh(x+face)
        df = -np.tanh(x-face)/np.cosh(x-face) + (1 if odd else -1)*np.tanh(x+face)/np.cosh(x+face)
        scale = df[0] if odd else f[0]
        b = solve_bvp(decaying,boundary,x,[f/scale,df/scale],p=[k if not odd else sqrt(max(.25,k*k-e/(2+e)))],
                      tol=tol,max_nodes=40000)
        if not b.success or b.p[0]<=0:
            raise RuntimeError("bound-state collocation: "+b.message)
        return k*k-b.p[0]**2,b
    zero,_ = mode(False)
    eig,b = mode(True)
    sample = np.linspace(0,end,6001)
    y,dy = sol.sol(sample)
    f = b.sol(sample)[0]
    if np.min(f[1:]) < -1e-9 or eig<=0 or eig>=k*k:
        raise RuntimeError("odd ground-state selection")
    norm = sqrt(2*simpson(f*f,x=sample))
    f /= norm
    mass = sqrt(eig)
    # theta=4pi-y on the right. W' is odd, as is the normalized radion.
    source = -np.sin(y/2)*f/4
    def form(t):
        return 2*simpson(source*np.cos(t*mass*sample),x=sample)
    strength = quad(lambda t:(1-t*t)**2.5*form(t)**2,-1,1,epsabs=1e-13)[0]
    width = mass**4*strength/(2048*pi**2)
    h = 2*brentq(lambda t:sol.sol(t)[0]-pi,0,end)
    hface = 2*brentq(lambda t:sol.sol(t)[0]-pi/2,0,end)
    analytic = 4*np.arctan2(1,a*np.sinh(k*sample))
    profile_error = np.max(abs(y-analytic))
    # Exact normal-mode inertia for H defined by theta=pi,3pi.
    tmode = (sol.sol(h/2)[1]*norm/(2*b.sol(h/2)[0]))**2
    return dict(epsilon=e,H0=h,H_pi_over_2=hface,offset=hface-h,H_exact=2*face,
                energy_peak_separation=2*asinh(sqrt((4-e)/e))/k,
                profile_sup_error=profile_error,translation_eigenvalue=zero,breathing_eigenvalue=eig,
                m_b_over_m=mass,m_lH=1/mass,lH_over_H0=1/(mass*h),
                T_mode=tmode,K_mode=eig*tmode,width_coefficient=width,
                form_at_zero=form(0))


def constrained(e, angle):
    def speed(t):
        return sqrt(4*np.sin(t/2)**2+4*e*np.sin(t/4)**2)
    hi = 4*pi-angle
    def weight(t):
        return quad(lambda s: speed(s)**-3,2*pi,t,epsrel=2e-12)[0]
    total = weight(hi)
    inertia = (quad(lambda t:speed(t)*(weight(t)/total)**2,2*pi,hi,epsrel=2e-11)[0]
               +quad(speed,hi,4*pi)[0])/2
    return inertia,1/(2*total)


def pinning(e,spacing,tension):
    # Rigid continuum profile sampled in the nearest-neighbor lattice energy.
    # High precision is needed because the first harmonic can be far below double precision.
    with mp.workdps(70):
        e, step = mp.mpf(str(e)),mp.mpf(str(spacing))
        k = mp.sqrt(1+e/4)
        a = mp.sqrt(e/(4+e))
        def energy(shift):
            nmax = int(105/step)+1
            xs = [(i+shift)*step for i in range(-nmax,nmax+2)]
            th = [4*mp.atan(a*mp.sinh(k*x))+2*mp.pi for x in xs]
            return sum((b-c)**2/(2*step)+step*(2*mp.sin(c/2)**2+2*e*mp.sin(c/4)**2)
                       for b,c in zip(th[1:],th))
        barrier = abs(energy(0)-energy(mp.mpf(".5")))
        return float(barrier),float(2*mp.pi/step*mp.sqrt(barrier/(2*tension)))


def main():
    archive = json.loads((MEAS/"model_m_stage1_m1_data/classical_geometry.json").read_text())
    rows, lifts = [], []
    for e in EPS:
        coarse = wall(e,2e-8,25)
        fine = wall(e,6e-10,35)
        fine["mass_refinement"] = abs(fine["m_b_over_m"]-coarse["m_b_over_m"])
        fine["width_refinement"] = abs(fine["width_coefficient"]-coarse["width_coefficient"])
        sigma = 8*sqrt(4+e)+4*e*asinh(2/sqrt(e))
        fine.update(tension=sigma,T_separated=4.,H_asym=np.log(16/e),mass_asym=sqrt(e/2),
                    range_over_H_asym=sqrt(2/e)/np.log(16/e))
        for label,angle in (("half_window",pi),("M11_face",pi/2)):
            fine["T_"+label],fine["K_"+label]=constrained(e,angle)
        ref=next((r for r in archive if r["epsilon"]==e and r["theta_b_over_pi"]==.5),None)
        fine["M11_inertia_difference"] = fine["T_M11_face"]-ref["K_H_over_V0ell0"] if ref else None
        if (abs(fine["translation_eigenvalue"])>3e-9 or fine["profile_sup_error"]>1e-8
            or abs(fine["H0"]-fine["H_exact"])>1e-8 or fine["mass_refinement"]>1e-7
            or (ref and abs(fine["M11_inertia_difference"])>1e-7)):
            raise RuntimeError(f"continuum checks at {e}: {fine}")
        for ma in (.2,.5):
            barrier,gap=pinning(e,ma,sigma)
            lifts.append(dict(epsilon=e,ma=ma,barrier_over_Ktheta_m=barrier,PN_mass_over_m=gap))
        rows.append(fine)
    write_csv("wall.csv",rows)
    write_csv("pinning.csv",lifts)


if __name__=="__main__":
    main()
