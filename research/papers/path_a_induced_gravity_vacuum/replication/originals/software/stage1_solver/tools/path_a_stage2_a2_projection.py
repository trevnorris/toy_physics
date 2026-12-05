"""Total-stress evolution with the specified adiabatic bulk projection."""
from pathlib import Path
import itertools
import json
import math
import sys

import numpy as np
from scipy.integrate import solve_ivp

from path_a_stage2_a2_cosmology import AI, B, CLOCK, Q0, RM, RR, T_OBS, fluids


def main(raw,dest,config):
    cfg=json.loads(config.read_text())
    gb=cfg["gamma_b"]; gain=cfg["abs_feedback_gain"]
    dest.touch(exist_ok=False)
    def emit(name,val):
        line=json.dumps({"object":name,"value":val},allow_nan=False)
        with dest.open("a") as o:
            o.write(line+"\n")
        print(line,flush=True)

    def read(name):
        with (raw/(name+".jsonl")).open() as f:
            for line in f:
                yield json.loads(line)

    emit("preparation",cfg)
    emit("fluid_initial_data",dict(a=AI,rad=RR,dust=RM,rho_projection=0,q=Q0,qdot=0,phi=0,phidot=0))
    for item in read("invariant_flrw"):
        if item["object"]=="branch":
            row=item["value"]; p=row["profile"]; beta=row["beta"]
            emit("signed_V1b",dict(f2=row["f2"],beta=beta,m=row["m"],delta=row["delta"],
                coordinate="phi=(q-q0)/beta, xi=1",phi=(np.array(p["q_minus_q0"])/beta).tolist(),
                phidot=(np.array(p["dq_dt"])/beta).tolist(),time=p["time"]))
    fixed={}
    for item in read("common_flrw"):
        row=item["value"]
        if item["object"]=="branch" and row["model"].startswith(("V1a-chemical","V2a-")):
            fixed[(row["delta"],row["k_c"])]=row
            for w in cfg["w_projection"]:
                emit("zero_exchange_projection",{"delta":row["delta"],"k_c":row["k_c"],"w":w,
                      "source_history":row["model"],"projection":0,"Q":0,
                      "event":row["event"],"H_final":row["H_last"]})
    def finite(x):
        return [float(v) if np.isfinite(v) else None for v in x]
    def feedback_control(delta,rate,w,kc):
        row=fixed[(delta,kc)]
        p=row["profile"]; t=np.array(p["time"])
        # This basis avoids subtracting exponentially large opposite vacuum densities in Einstein's equation.
        log_amp=(np.log(abs(delta))-rate*t) if delta else np.full(len(t),-np.inf)
        rv=np.exp(np.minimum(log_amp,700))*np.sign(delta)
        rv[log_amp>700]=np.nan
        proj=np.zeros_like(t) if delta==0 else -delta*np.expm1(np.minimum(-rate*t,700))
        if delta: proj[-rate*t>700]=np.nan
        negative=delta*rate<0
        return dict(model="V2b",delta=delta,k_c=kc,w=w,rate=abs(rate)/gain,gain_sign=int(np.sign(rate)),
             event=row["event"],t_last=row["t_last"],H_last=row["H_last"],min_projection_sample=(
             None if negative and np.isnan(proj).any() else float(np.nanmin(proj))),ever_negative=bool(negative),
             source_history=row["model"],time=t.tolist(),log_abs_rho_vac=finite(log_amp),
             rho_vac=finite(rv),rho_proj=finite(proj),rho_total_vacuum=delta,
             units="log_abs_rho_vac is in benchmark density units; null amplitude with finite logarithm exceeds reporting range",
             w_eff=p["w_eff"],q_dec=p["q_dec"],constraint=row["max_normalized_constraint_residual"])
    def one(model,delta,w,kc,K=1.,lam=0.,rate=0.):
        wave=model=="V1a-wave"
        def values(t,y):
            N,bh,field,vel,proj=y
            rr,rm,curv=fluids(N,kc)
            if wave:
                excess=(field-Q0)*(field+Q0)
                pot=delta-excess/2+lam*excess*excess/4
                grad=field*(lam*excess-1)
                kin=K*vel*vel/2
                rv,pv=pot+kin,-pot+kin
            else:
                rv=delta*math.exp(-rate*t)
                pv=-rv
                grad=0.
            # The growing feedback case stops at exactly 24 amplification e-folds.
            scale=math.sqrt(rr+rm+curv+1)
            H=bh*scale
            flux=-3*gb*H*K*vel*vel if wave else -rate*rv
            return rr,rm,curv,scale,H,rv,pv,grad,flux
        def rhs(u,y):
            t=CLOCK*math.expm1(u)
            rr,rm,curv,scale,H,rv,pv,grad,Q=values(t,y)
            N,bh,field,vel,proj=y
            Hdot=-1.5*(H*H+rr/3+pv+w*proj)-curv/2
            ds=-H*(4*rr+3*rm+2*curv)/(2*scale*scale)
            return (t+CLOCK)*np.array([H,Hdot/scale-bh*ds,vel,
                    -3*(1+gb)*H*vel-grad/K if wave else 0.,-Q-3*H*(1+w)*proj])
        def turn(u,y): return y[1]
        turn.terminal=True;turn.direction=-1
        rr,rm,curv=fluids(0,kc)
        y0=[0.,math.sqrt((rr+rm+delta-curv)/(rr+rm+curv+1)),Q0 if wave else 0.,0.,0.]
        t_obs=T_OBS if wave else (max(T_OBS,50/rate) if rate>0 else 24/abs(rate))
        umax=math.log1p(t_obs/CLOCK)
        res=solve_ivp(rhs,(0,umax),y0,method="LSODA",events=turn,dense_output=True,
                rtol=2e-10,atol=[1e-11,1e-12,2e-12,2e-13,2e-13])
        us=np.linspace(0,res.t[-1],241)
        t=CLOCK*np.expm1(us); states=res.sol(us)
        rr,rm,curv,scale,H,rv,pv,grad,Q=np.array([values(ti,st) for ti,st in zip(t,states.T)]).T
        N,bh,field,vel,proj=states
        rho=rr+rm+rv+proj; pres=rr/3+pv+w*proj
        norm=rr+rm+np.abs(rv)+np.abs(proj)+curv+1e-100
        constraint=(H**2+curv-rho)/norm
        we=np.divide(pres,rho,out=np.full(len(t),np.nan),where=np.abs(rho)>1e-12*norm)
        dec=np.divide(rho+3*pres,2*H**2,out=np.full(len(t),np.nan),where=np.abs(H)>1e-10*scale)
        def era(fl):
            ok=(fl/norm>.9)&(dec>0)&(N>.1)
            return None if not ok.any() else {"median_H_times_age":float(np.median(H[ok]*(t[ok]+CLOCK))),
                  "median_w":float(np.median(we[ok])),"median_qdec":float(np.median(dec[ok]))}
        event="first_turnaround" if len(res.t_events[0]) else (
            "amplification_24_efolds" if not wave and rate<0 else "observer_endpoint")
        row=dict(model=model,delta=delta,k_c=kc,w=w,K=K if wave else None,lambda4=lam if wave else None,
                 rate=abs(rate)/gain if not wave else None,gain_sign=int(np.sign(rate)) if not wave else None,
                 event=event if res.success else "solver_failure",solver_message=res.message,
                 t_last=float(t[-1]),H_last=float(H[-1]),sample_min_projection=float(min(proj)),
                 sample_max_projection=float(max(proj)),ever_negative_analytic=bool(K<0 if wave else rate*delta<0),
                 constraint=float(max(abs(constraint))),radiation_epoch=era(rr),matter_epoch=era(rm),
                 profile=dict(t=t.tolist(),N=N.tolist(),H=H.tolist(),field=field.tolist(),velocity=vel.tolist(),
                              rho_vac=rv.tolist(),rho_proj=proj.tolist(),Q=Q.tolist(),w_eff=finite(we),q_dec=finite(dec)))
        emit("projection_branch",row)
        if not res.success:
            raise RuntimeError(res.message)

    for w,Kabs,sgn,lam,delta in itertools.product(cfg["w_projection"],B["K_abs"],B["kinetic_signs"],B["lambda4"],B["shifts"]):
        one("V1a-wave",delta,w,0.,K=sgn*Kabs,lam=lam)
    for w,kc,gamma,sgn,delta in itertools.product(cfg["w_projection"],[0.,1/16**2],B["Gamma_freeze"],[-1,1],B["shifts"]):
        rate=sgn*gamma*gain
        if w==-1 or delta==0:
            emit("invariant_feedback_control",feedback_control(delta,rate,w,kc))
        else:
            one("V2b",delta,w,kc,rate=rate)


if __name__=="__main__":
    main(Path(sys.argv[1]),Path(sys.argv[2]),Path(sys.argv[3]))
