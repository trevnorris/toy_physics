"""Signed FLRW evolution in log proper time. The Hamiltonian constraint is a diagnostic."""
import math
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar

from path_a_stage3_a3b_common import Ledger

T0=1e-12
AI=1e-7
RI=1e24
MI=1e20
OBS=1e4
Q0=math.sqrt(3)
MU=Q0-1
SHIFTS=(0.,-.5,.1,1.,10.)
FRACTIONS=(0.,.01,.05,.1,.5,5.)
RATES=(1e-4,1.,1e4,1e8)
def exp(x):return math.exp(min(700.,x)) if x>-744. else 0.
def timeat(x):return T0*math.expm1(x)
def clock(t):return math.log1p(t/T0)
def fluids(N):return RI*exp(-4*N),MI*exp(-3*N)

def rootspeed(b,d,v0,N):
    # J=(b+d*v^2)*v = J_i exp(-3N). Follow the initial real root continuously.
    if v0==0:return 0.
    J=(b+d*v0*v0)*v0*exp(-3*N)
    if b==0:return math.cbrt(J/d)
    if b>0:
        return 2*math.sqrt(b/(3*d))*math.sinh(math.asinh(1.5*J/b*math.sqrt(3*d/b))/3)
    turn=math.sqrt(-b/(3*d))
    cosine=J/(2*d*turn**3)
    if cosine>1:return 2*turn*math.cosh(math.acosh(cosine)/3)
    angle=math.acos(max(-1.,cosine))/3
    if v0>turn:return 2*turn*math.cos(angle)
    if J==0:return 0.
    # Lower branch is small and negative J. Use the sine representation near the origin.
    return -2*turn*math.sin(math.asin(max(-1.,min(1.,cosine)))/3)
def phase_speed(j,c1):
    return math.cbrt(j) if c1==0 else 2/math.sqrt(3)*math.sinh(math.asinh(1.5*math.sqrt(3)*j)/3)
def f1_case(w,rate,f,d):return dict(model="F1",w=w,rate=rate,f=f,delta=d)
def run(c,threshold_only=False):
    model=c["model"];d=c["delta"];w=c.get("w",0.);rate=c.get("rate",1.);n=3*(1+w);base=RI if w else MI;f=c.get("f",0.)
    if model=="F1":
        r0=f*base+d
        init=[0.,T0*math.sqrt(RI+MI+r0),T0*T0*f*base,0.]
    elif model=="F2a1":
        b=c["c1"]+c["kappa"]*Q0;coef=1+c["kappa"]**2/2
        xi=c["Xi"];v0=math.sqrt(2*xi)
        r0=d+b*xi+3*coef*xi**2
        init=[0.,T0*math.sqrt(RI+MI+r0)]
    else:
        c1=c["c1"];beta=c["beta_ratio"]*MU;v0=c["vi"];xi=v0*v0/2
        r0=d+c1*xi+3*xi**2
        init=[0.,T0*math.sqrt(RI+MI+r0),0.,(c1+v0*v0)*v0]
    def state(x,y):
        N,h=y[:2];tau=T0*math.exp(x);t=timeat(x);rad,dust=fluids(N)
        if model=="F1":
            vac=d*exp(-rate*t);p=y[2]/tau**2
            return tau,rad,dust,vac+p,-vac+w*p,vac,p
        if model=="F2a1":
            v=rootspeed(b,coef,v0,N);X=v*v/2
            return tau,rad,dust,d+b*X+3*coef*X*X,-d+b*X+coef*X*X,X,v
        psi,j=y[2:];v=phase_speed(j,c1);X=v*v/2
        V=d-beta*Q0*psi-beta*beta*psi*psi/2
        return tau,rad,dust,V+c1*X+3*X*X,-V+c1*X+X*X,psi,v
    def rhs(x,y):
        N,h=y[:2];tau,rad,dust,sector,pressure,field,aux=state(x,y)
        if model=="F1":
            # Spatial equation with rho_p eliminated, in parallel with its independent conservation law.
            dh=h-(n*h*h+tau*tau*((4-n)*rad+(3-n)*dust-n*field))/2
            forcing=rate*tau**3*field
            exposure=rate*tau*exp(n*N-rate*timeat(x)-math.log(base)) if d<0 else 0.
            return [h,dh,(2-n*h)*y[2]+forcing,exposure]
        dh=h-1.5*(h*h+tau*tau*(rad/3+pressure))
        if model=="F2a1":return [h,dh]
        return [h,dh,tau*aux,tau*beta*(Q0+beta*field)-3*h*y[3]]
    def turn(x,y):return y[1]
    turn.terminal=True;turn.direction=-1
    last=max(OBS,75/rate) if model=="F1" and d<0 else OBS
    opts=dict(rtol=1.5e-10,atol=[3e-12,2e-12]+([1e-27,1e-26] if model=="F1" else ([1e-26,1e-28] if model=="F2a2" else [])),
              dense_output=True,events=turn)
    sol=solve_ivp(rhs,(0,clock(last)),init,method="LSODA",**opts)
    if not sol.success:raise ArithmeticError((c,sol.message,timeat(sol.t[-1])))
    xlast=sol.t[-1];tlast=timeat(xlast);turned=bool(len(sol.t_events[0]))
    xend=min(clock(OBS),xlast); tend=timeat(xend)
    def diagnostic(x):
        y=sol.sol(x);tau,rad,dust,sector,pressure,field,aux=state(x,y);H=y[1]/tau;hh=H**2
        budget=rad+dust+(abs(field)+abs(aux) if model=="F1" else abs(sector))
        res=(hh-(rad+dust+sector))/(hh+budget+1e-300)
        qsign=rad+dust+sector+3*(rad/3+pressure)
        return dict(t=timeat(x),N=float(y[0]),H=H,H2=hh,rad=rad,dust=dust,sector=sector,pressure=pressure,
                    field=field,aux=aux,residual=res,accelerating=qsign<0,
                    qdec=None if abs(y[1])<1e-12 else (rad+dust+sector+3*(rad/3+pressure))/(2*hh),
                    ordinary_radiation=rad/budget,ordinary_matter=dust/budget,total_dust=(dust+(aux if model=="F1" and w==0 else 0))/budget)
    stat=diagnostic(xend);tail=diagnostic(xlast)
    if model=="F1" and d<0:
        lost=-d*sol.y[3,-1];available=f-lost
        eta_minus=rate-n*max(tail["H"],0.)
        tailbound=(-d)*exp(n*tail["N"]-rate*tlast-math.log(base))*rate/eta_minus if eta_minus>0 else None
        # This bound uses decreasing H while the bath is nonnegative. At a turn the first expansion ends.
        threshold=dict(consumed_fraction=lost,remaining_fraction=available,
                       lower_f_minus_required=available if turned else (None if tailbound is None else available-tailbound),
                       upper_f_minus_required=available,remaining_tail_bound=0. if turned else tailbound,
                       sign="negative" if available<0 else ("nonnegative" if turned or (tailbound is not None and available>=tailbound) else "unresolved"),
                       domain="through first turnaround" if turned else "whole expanding branch with exponential tail",
                       t=tlast,turn=turned)
        if threshold_only:return threshold
    else:threshold=None
    if threshold_only:raise ValueError("Threshold is for negative shifts")
    if model=="F1":asym=0. if not turned else None
    elif model=="F2a1":
        upper=b<0 and v0>math.sqrt(-b/(3*coef))
        attractor=-b/(2*coef) if upper else 0.
        einf=d+b*attractor+3*coef*attractor**2
        asym=einf if not turned and einf>=0 else None
    else:asym=None
    mesh=np.unique(np.r_[sol.t[sol.t<xend],np.linspace(0,xend,385),xend])
    ds=[diagnostic(x) for x in mesh]
    peaks={k:max((v[k] for v in ds if not v["accelerating"]),default=0.) for k in ("ordinary_radiation","ordinary_matter","total_dust")}
    result=dict(case=c,initial_sector=r0,event="turnaround" if turned and xlast<=clock(OBS) else "Tobs",
                endpoint=stat,final_expansion_event="turnaround" if turned else "observation_or_tail",turn_time=tlast if turned else None,
                H_inf2=asym,max_normalized_constraint=max(abs(v["residual"]) for v in ds),
                peak_decelerating_budget=peaks,eras={k:bool(v>.9) for k,v in peaks.items()})
    if model=="F1":
        def ratep(x):
            st=diagnostic(x);return rate*st["field"]-n*st["H"]*st["aux"]
        grid=np.unique(np.r_[mesh,sol.t[sol.t>xend],xlast]);vals=[ratep(x) for x in grid]
        minima=[brentq(ratep,grid[i],grid[i+1]) for i in range(len(grid)-1) if vals[i]<0<vals[i+1]]
        def minimum(x):return min(diagnostic(t)["aux"] for t in [0.,x,*[v for v in minima if v<x]])
        result.update(min_rho_p_to_endpoint=minimum(xend),min_rho_p_to_last=minimum(xlast),positivity=threshold,
                      infimum_expanding=(min(0.,minimum(xlast)) if not turned else minimum(xlast)),tail=tail)
    elif model=="F2a1":
        x=stat["field"];result.update(b=b,quadratic=coef,Xinf_if_unbounded_expansion=attractor,
                                    P_X_initial=b+2*coef*xi,K_initial=b+6*coef*xi,P_X_end=b+2*coef*x,K_end=b+6*coef*x,
                                    formal_stationary_H2=einf,sensitivity=None if asym is None else 1.)
    else:
        v=stat["aux"];result.update(K_initial=c1+3*v0*v0,P_X_initial=c1+v0*v0,K_end=c1+3*v*v,
                                    P_X_end=c1+v*v,phase_force_initial=beta*Q0,sensitivity=None)
    result["trace"]=[ds[i] for i in np.unique(np.linspace(0,len(ds)-1,37).astype(int))]
    return result

if __name__=="__main__":
    tag=sys.argv[1];out=Ledger(tag)
    if tag.startswith("f1_"):
        w=1/3 if tag.startswith("f1_rad") else 0.;rate=RATES[int(tag[-1])]
        grid=(f1_case(w,rate,f,d) for f in FRACTIONS for d in SHIFTS)
    elif tag.startswith("shift"):
        c1=int(tag[-1]);grid=(dict(model="F2a1",c1=c1,kappa=k,Xi=x,delta=d) for k in (-1.,-.1,.1,1.) for x in (0.,.01,1.) for d in SHIFTS)
    elif tag.startswith("phase"):
        c1=int(tag[-1]);grid=(dict(model="F2a2",c1=c1,beta_ratio=k,vi=v,delta=d) for k in (.1,1.,10.) for v in (0.,1.) for d in SHIFTS)
    else:raise ValueError(tag)
    for c in grid:
        result=run(c);out.emit("trajectory",**result)
