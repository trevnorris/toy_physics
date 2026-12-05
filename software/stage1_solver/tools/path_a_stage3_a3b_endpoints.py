"""Independent terminal quadrature and same-age finite differences from stored checkpoints."""
import itertools
import math
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from path_a_stage3_a3b_common import Ledger,read
from path_a_stage3_a3b_flrw import MU,Q0,RI,MI,T0,OBS,RATES,SHIFTS,fluids,phase_speed,timeat,clock,exp

out=Ledger("endpoints")
def normalized_phase(N,H,psi,v,c1,beta,d):
    rad,dust=fluids(N);x=v*v/2;parts=[rad,dust,c1*x,3*x*x,d,-beta*Q0*psi,-beta*beta*psi*psi/2]
    return (H*H-math.fsum(parts))/(H*H+sum(abs(t) for t in parts))
for c1 in (0,1):
    for r in read("phase"+str(c1)):
        c=r["case"];beta=c["beta_ratio"]*MU;end=r["endpoint"]
        chk=max([p for p in r["trace"] if p["t"]<=.85*end["t"]],key=lambda p:p["t"])
        vi=chk["aux"];y0=[chk["t"],chk["N"],chk["field"],vi*(c1+vi*vi)]
        # Raychaudhuri is strictly decreasing for the prepared phase histories.
        def deriv(H,y):
            t,N,psi,j=y;rad,dust=fluids(N);v=phase_speed(j,c1)
            inv=-2/(4*rad+3*dust+3*(c1+v*v)*v*v)
            return np.array([1,H,v,beta*(Q0+beta*psi)-3*H*j])*inv
        check=solve_ivp(deriv,(chk["H"],0),y0,method="DOP853",rtol=6e-12,atol=2e-13)
        t,N,psi,j=check.y[:,-1];v=phase_speed(j,c1)
        residuals=[abs(normalized_phase(p["N"],p["H"],p["field"],p["aux"],c1,beta,c["delta"])) for p in r["trace"]]
        out.emit("phase_turn",case=c,saved_time=end["t"],independent_time=t,time_relative=abs(t/end["t"]-1),
                 start_time=chk["t"],proper_velocity_at_turn=v,independent_N=N,independent_psi=psi,
                 component_norm_max_saved_trace=max(residuals),component_norm_at_saved_turn=residuals[-1],
                 component_norm_at_independent_turn=normalized_phase(N,0,psi,v,c1,beta,c["delta"]),
                 raw_max_net_sector_normalization=r["max_normalized_constraint"],ok=check.success)
        if not check.success:raise ArithmeticError(check.message)
    for r in read("shift"+str(c1)):
        c=r["case"];d=sp.Rational(str(c["delta"]));kap=sp.Rational(str(c["kappa"]));xi=sp.Rational(str(c["Xi"]))
        b=c1+kap*sp.sqrt(3);e=1+kap**2/2;px=b+2*e*xi;kin=b+6*e*xi
        star=sp.simplify(-b/(2*e)) if b<0 and kin>0 else sp.Integer(0)
        energy=sp.simplify(d+b*star+3*e*star**2)
        Hinf=energy if energy>=0 and r["event"]=="Tobs" else None
        out.emit("shift_limit",case=c,attractor_if_unbounded=str(star),formal_energy=str(energy),H_inf2=None if Hinf is None else str(Hinf),
                 dH_inf2_dD=None if Hinf is None else 1.,slope_domain="expanding side only" if energy==0 else "interior" if Hinf is not None else None,
                 initial_kinetic_sign=int(sp.sign(kin)),initial_gradient_sign=int(sp.sign(px)),
                 initial_cs2=str(sp.simplify(px/kin)) if kin!=0 else None,event=r["event"],attractor_error=abs(r["endpoint"]["field"]-float(star)) if Hinf is not None else None)

def common(r,t):
    ep=r["endpoint"]
    if abs(ep["t"]-t)<1e-9*max(t,1):return ep["H2"],"saved endpoint"
    src=max((p for p in r["trace"] if p["t"]<=t),key=lambda p:p["t"]);c=r["case"];w,rate,D=c["w"],c["rate"],c["delta"];n=3*(1+w)
    ti=src["t"];init=[src["N"],(ti+T0)*src["H"]]
    def rhs(x,y):
        tau=T0*math.exp(x);rad,m=fluids(y[0]);vac=D*exp(-rate*timeat(x))
        return [y[1],y[1]-(n*y[1]**2+tau**2*((4-n)*rad+(3-n)*m-n*vac))/2]
    sol=solve_ivp(rhs,(clock(ti),clock(t)),init,method="DOP853",rtol=8e-12,atol=1e-13)
    if not sol.success:raise ArithmeticError(sol.message)
    return (sol.y[1,-1]/(T0+t))**2,"local propagation from saved trace"
for typ in ("rad","dust"):
    for j,eta in enumerate(RATES):
        group=read(f"f1_{typ}{j}")
        for f in sorted({r["case"]["f"] for r in group}):
            rows=[r for r in group if r["case"]["f"]==f]
            for a,b in itertools.combinations(sorted(rows,key=lambda r:r["case"]["delta"]),2):
                da,db=a["case"]["delta"],b["case"]["delta"]
                age=min(OBS,a["endpoint"]["t"],b["endpoint"]["t"]);val,sa=common(a,age);vb,sb=common(b,age)
                atobs=age>=OBS*(1-1e-12);turn=a["event"]=="turnaround" and abs(age-a["endpoint"]["t"])<1e-9
                out.emit("finite_secant",w=a["case"]["w"],eta=eta,f=f,deltas=[da,db],age=age,at_Tobs=atobs,
                         H2=[val,vb],secant=(vb-val)/(db-da),relative_change=vb/val-1 if val>0 and not turn else None,
                         relative_undefined_at_turn=turn,origin=[sa,sb])
