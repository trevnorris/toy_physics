"""One-dimensional core energetics, matched lattice sums and physical scale examples."""
import csv
import json
from math import gamma, log, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import i0e, i1e
from m1d_wall import EPS, MEAS, OUT, write_csv

M1C=MEAS/"model_m_stage1c_data"
M1B=MEAS/"model_m_stage1b_pilot_data"
MPL=1.22089e19             # unreduced Planck mass in GeV
HBARC=1.973269804e-10      # GeV micron
FINE=1/137.035999206


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def core():
    # Uniform charged shell, fixed displacement; energy outside the shell only.
    def energy_density(x):
        return 1/(np.hypot(x*x,1)+x*x)
    integral=quad(energy_density,0,np.inf,epsabs=1e-13)[0]
    exact=gamma(.25)**2/(6*sqrt(pi))
    if abs(integral-exact)>1e-12:
        raise RuntimeError("BI quadrature")
    rows=[]
    for n,label in ((1,"tube"),(2,"surface"),(3,"bag")):
        # x=R/r0, E0=4pi T_BI r0^3, A/(E0 r0)=b_n r0^n/E0=1.
        def slope(x):
            return -1/x**2-energy_density(x)+n*x**(n-1)
        x=brentq(slope,.01,10)
        curvature=2/x**3+2*x*(1-x*x/np.hypot(x*x,1))+n*(n-1)*x**(n-2)
        rows.append(dict(term=label,n=n,R_over_r0=x,E_over_E0=1/x+quad(energy_density,x,np.inf)[0]+x**n,
                         stationarity=slope(x),curvature=curvature))
    write_csv("BI_equilibria.csv",rows)
    return dict(BI_integral=integral,BI_exact=exact,electron_ratio=sqrt(FINE)*MPL/.00051099895,
                alpha_recoil_inverse=137.035999206,alpha_moment_inverse=137.035999166,
                alpha_comparison_fraction=137.035999206/137.035999166-1,
                alpha_comparison_se=sqrt(11**2+15**2)*1e-9/137.035999206,
                mass_reference_50um_eV=1e9*HBARC/50,
                mass_limit_38_6um_eV=1e9*HBARC/38.6)


def topology():
    green=quad(lambda t:i0e(2*t)**4,0,np.inf,epsabs=1e-14)[0]
    cv=4*pi*pi*green
    rows=[]
    for H,b in [(h,1.27) for h in (2,3,4,6,8)]+[(6,1.60)]:
        # Native static Lw=16 where available; H=8 has a native Lw=24 probe.
        for Lw in (16,24):
            j=(np.arange(Lw)+Lw//2)%Lw-Lw//2
            arg=np.arcsinh(3)*np.tan(pi*j/Lw)/np.tan(pi*H/(2*Lw))
            shape=1/(1+(np.sinh(np.clip(arg,-60,60))/3)**2)
            beta=.45+(b-.45)*shape
            def mapped(a):
                return -1/(2*np.log(i1e(a)/i0e(a)))
            bulk=beta.sum()
            exc=(beta-.45).sum()
            old=next((r for r in read(M1C/"thickness.csv") if int(r["H"])==H and float(r["beta"])==b
                      and int(r["Lw"])==Lw and r["zero"]=="True"),None)
            if old and abs(float(old["excess"])-exc)>1e-12:
                raise RuntimeError("archived layer sum")
            exv=(mapped(beta)-mapped(.45)).sum()
            rows.append(dict(H=H,beta=b,Lw=Lw,G4=green,cV=cv,entropy=log(7),sum_beta=bulk,excess=exc,
                sum_over_critical=bulk/1.011128,excess_over_critical=exc/1.011128,
                prescribed_cost=cv*exc,margin=cv*exc-log(7),
                Villain_layer_excess=exv,Villain_sum=mapped(beta).sum(),mapped_excess_as_one=mapped(exc),
                mapped_cost=cv*exv,standard_unit_loop_cost=cv*exv/2,archived_sum=bool(old)))
    write_csv("monopoles.csv",rows)
    return dict(G4=green,cV=cv,entropy=log(7))


def bounds():
    # Selected |alpha|95 entries, J.G. Lee thesis (2020), pp. 134-137.
    lengths=np.array([5,6.3,7.9,10,13,16,20,25,32,35,40,50,63,79,100,130,180,250,400,710,1000,2000,8900])
    limits=np.array([8.45e6,3.9e5,3.01e4,3090,359,83,21,6.4,2.08,1.45,.877,.419,.218,.126,.0766,
                     .0487,.0339,.029,.0265,.0227,.0192,.014,.0116])
    write_csv("torsion_curve.csv",[dict(lambda_um=l,abs_alpha95=a) for l,a in zip(lengths,limits)])
    def limit(strength):
        if strength>limits[0]:
            return "<",lengths[0]
        if strength<limits[-1]:
            return ">",lengths[-1]
        return "~",np.exp(np.interp(log(strength),np.log(limits[::-1]),np.log(lengths[::-1])))
    slopes=read(M1C/"stiffness_scaling.csv")
    thick=read(M1C/"thickness.csv")
    wall=read(OUT/"wall.csv")
    # Independent inputs are absent. Evaluate explicit illustrative scaling laws at fixed normalization.
    srow=next(r for r in slopes if r["template"]=="H" and r["beta"]=="1.27")
    irow=next(r for r in thick if r["name"]=="static-12-12-16-H3-b127-r0-q0")
    dlog=float(srow["slope"])/float(irow["inverse_g2"])
    mf=json.loads((MEAS/"model_m_stage1c_ext_data/meanfield.json").read_text())
    def avg_log_gap(h):
        return np.mean([log(r["sigma_p0"][0]) for r in mf if r["H"]==h and r["m_in"]==-1.1 and r["beta_in"]==1.27])
    gap_slope=(avg_log_gap(8)-avg_log_gap(4))/4
    rows=[]
    for anchor in (1e3,1e16,MPL):
        for w in wall:
            T=float(w["T_mode"])  # Ktheta*m*a^4=1
            for source,dln in (("EM_only_H3",-dlog),("overlap_meanfield_H6",gap_slope)):
                strength=(MPL/anchor)**2*dln*dln/(4*pi*T)
                sign,bound=limit(strength)
                rows.append(dict(cutoff_GeV=anchor,epsilon=w["epsilon"],ma=.2,Ktheta_m_a4=1,
                    preparation=source,T_H_a4=T,a_dlnmass_dH=dln,alpha=strength,
                    range_um=HBARC/(anchor*.2*float(w["m_b_over_m"])),
                    bound_relation=sign,lambda_limit_um=bound))
    write_csv("radion_bounds.csv",rows)
    return dict(a_dlog_inverse_g2_dH=dlog,MF_gap_log_slope=gap_slope)


def bags():
    z={float(r["m"]):float(r["logdet"]) for r in read(M1B/"scalar_bessel.csv") if float(r["tol"])==3e-12}
    f=next(r for r in read(M1B/"wilson_pressure.csv") if r["nodes"]=="56" and float(r["m0"])==0 and float(r["m1"])==.1)
    inputs=(("one_complex_scalar_m0.1_to_1",z[.1]-z[1]),("one_Wilson_Dirac_pm0.1",float(f["free_excess_in_minus_out"])),
            ("unit_UV_contrast",1.))
    rows=[]
    for label,contrast in inputs:
        for e in EPS:
            for ma in (.2,.5):
                # V0=Ktheta*m^2, a^5 V0=(Ktheta*m*a^4)*ma.
                rows.append(dict(species=label,epsilon=e,ma=ma,a5_delta_rho=contrast,
                                 ratio_times_Ktheta_m_a4=abs(contrast)/(2*e*ma)))
    write_csv("UV_bag.csv",rows)


def main():
    values={**core(),**topology(),**bounds()}
    bags()
    # Measured static slope is a tension proxy for an assumed transverse tube.
    tau=1.50
    rows=[]
    for w in read(OUT/"wall.csv"):
        for label,g2 in (("unit_g2q2",1),("unit_electron_charge",4*pi*FINE)):
            base=tau*tau/(float(w["tension"])*g2)
            rows.append(dict(epsilon=w["epsilon"],normalization=label,a2_tau=tau,g2q2=g2,
                             BPS_Ktheta_m_a4=base,S1_min_Ktheta_m_a4=base*(1+1e-10)/1e-10,
                             S2_min_Ktheta_m_a4=base*FINE/1e-38))
    write_csv("endpoint_tension.csv",rows)
    (OUT/"scales.json").write_text(json.dumps(values,indent=2)+"\n")


if __name__=="__main__":
    main()
