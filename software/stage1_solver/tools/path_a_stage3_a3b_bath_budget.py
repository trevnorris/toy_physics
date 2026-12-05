"""Complete the negative-shift comoving-budget test, continuing saved turning points."""
import math
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from path_a_stage3_a3b_common import Ledger,read
from path_a_stage3_a3b_flrw import RI,MI,OBS,RATES,FRACTIONS,fluids,exp,run,f1_case

def after_turn(row):
    c=row["case"];w,eta,f,d=[c[k] for k in ("w","rate","f","delta")]
    n=3*(1+w);base=RI if w else MI;at=row["tail"];N0=at["N"]
    def fields(y):
        t,N,H,B=y;rad,m=fluids(N);vac=d*exp(-eta*t);p=base*B*exp(-n*N)
        return rad,m,vac,p
    def rhs(s,y):
        t,N,H,B=y;rad,m,v,p=fields(y)
        norm=math.sqrt(H*H+rad+m+abs(v)+abs(p)+1/(1+t)**2)
        return np.array([1,H,-(n*H*H+(4-n)*rad+(3-n)*m-n*v)/2,eta*v*exp(n*N)/base])/norm
    def small(s,y):return y[1]-N0+18
    def future(s,y):return y[0]-max(OBS,90/eta,at["t"]+30/eta)
    def bounce(s,y):return y[2]
    small.terminal=True;small.direction=-1;future.terminal=True;future.direction=1;bounce.direction=1
    initial=[at["t"],N0,0.,row["positivity"]["remaining_fraction"]]
    sol=solve_ivp(rhs,(0,np.inf),initial,method="DOP853",events=[small,future,bounce],rtol=2e-11,
                  atol=[1e-13,1e-12,2e-13,1e-30],dense_output=True,max_step=.25)
    if not sol.success:raise ArithmeticError(sol.message)
    end=sol.y[:,-1];t,N,H,B=end;rad,m,v,p=fields(end)
    # With contraction, future comoving loss <= |rho_v(t)| a(t)^n / (rho_ref a_i^n).
    # If the corresponding total radiation/dust coefficient stays positive, contraction cannot bounce.
    shrink=bool(len(sol.t_events[0]))
    lower=B-abs(v)*exp(n*N)/base
    certified_crunch=shrink and H<0 and (1+lower)>0 and (base*(1+lower)*exp(-n*N)>abs(v))
    if shrink and not certified_crunch:raise ArithmeticError("Unclassified small-scale endpoint")
    if not shrink:
        # Expanding tail. If bath is still positive use decreasing H until a hypothetical first crossing.
        tailrate=eta-n*max(0.,H)
        lower=B-abs(v)*exp(n*N)/base*eta/tailrate if tailrate>0 else -float("inf")
    extrema=[0.,sol.t[-1]]
    def deriv(s):
        y=sol.sol(s);_,_,v,p=fields(y);return eta*v-n*y[2]*p
    vals=[deriv(i) for i in sol.t]
    for i in range(len(vals)-1):
        if vals[i]<0<vals[i+1]:extrema.append(brentq(deriv,sol.t[i],sol.t[i+1]))
    mnp=min([row["min_rho_p_to_last"],*[fields(sol.sol(s))[3] for s in extrema]])
    return dict(f=f,remaining_lower=lower,remaining_upper=B,tail_error=B-lower,terminal_domain="big_crunch" if shrink else "reexpanded",
                lookahead_t=t,turn_time=at["t"],bounces=len(sol.t_events[2]),N_last=N,H_last=H,
                infimum_rho_p="-Infinity" if shrink and B<0 else (mnp if shrink else min(0.,mnp)),
                min_to_observation_or_first_turn=row["min_rho_p_to_endpoint"])
def full(row):
    pos=row["positivity"]; c=row["case"]
    if pos["turn"]:r=after_turn(row)
    else:r=dict(f=c["f"],remaining_lower=pos["lower_f_minus_required"],remaining_upper=pos["upper_f_minus_required"],
                tail_error=pos["remaining_tail_bound"],terminal_domain="unbounded_expansion",turn_time=None,bounces=0,
                infimum_rho_p=row["infimum_expanding"],min_to_observation_or_first_turn=row["min_rho_p_to_endpoint"])
    r["nonnegative_all_times"]=True if r["remaining_lower"] is not None and r["remaining_lower"]>=0 else (False if r["remaining_upper"]<0 else None)
    return r

if __name__=="__main__":
    typ=sys.argv[1];w=1/3 if typ=="rad" else 0.;out=Ledger("bath_budget_"+typ)
    for j,eta in enumerate(RATES):
        cache={}
        def evaluate(row,kind):
            f=row["case"]["f"];res=full(row);out.emit(kind,w=w,eta=eta,delta=-.5,**res);cache[f]=res
            if kind=="fixed_grid" and res["nonnegative_all_times"] is None:raise ArithmeticError("Unresolved exposure tail")
            return res
        def probe(f):
            if f not in cache:evaluate(run(f1_case(w,eta,f,-.5)),"boundary_probe")
            return cache[f]
        for row in read(f"f1_{typ}{j}"):
            if row["case"]["delta"]==-.5:evaluate(row,"fixed_grid")
        lo=0.;hi=next((f for f in FRACTIONS if cache[f]["nonnegative_all_times"]),None)
        if hi is None:
            lo=FRACTIONS[-1];hi=2*lo
            while not probe(hi)["nonnegative_all_times"]:lo=hi;hi*=2
        else:lo=max(f for f in FRACTIONS if f<hi)
        # Brent operates on the separately integrated comoving exposure; the final sign bracket
        # is reported at physical relative precision, not at floating-point machine precision.
        root=brentq(lambda f:probe(f)["remaining_upper"],lo,hi,xtol=1e-28,rtol=5e-9)
        width=max(2e-28,root*2e-5)
        left=max(0.,root-width);right=root+width
        leftval=probe(left);rightval=probe(right)
        out.emit("critical",w=w,eta=eta,delta=-.5,root=root,bracket=[left,right],signs=[leftval["nonnegative_all_times"],rightval["nonnegative_all_times"]],
                 final_domains=[leftval["terminal_domain"],rightval["terminal_domain"]],method="implicit critical expanding/contracting trajectory with zero final comoving bath; numerical sign bracket")
