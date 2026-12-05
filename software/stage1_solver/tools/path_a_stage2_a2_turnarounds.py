"""Continue ambiguous turning points from stored states, including the sign of H."""
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp

from path_a_stage2_a2_cosmology import Q0, T_OBS, fluids


def main(raw,dest):
    dest.touch(exist_ok=False)
    def emit(name,payload):
        line=json.dumps({"object":name,"value":payload},allow_nan=False)
        with dest.open("a") as out: out.write(line+"\n")
        print(line,flush=True)
    emit("continuation_surfaces",{"contracting_log_scale_change":-14,"expanding_field_magnitude":1e4,
         "final_proper_time":"max(1e4, t_turn + 1000)","initial_state":"last stored sample, no reinitialization"})
    for filename in ["common_flrw","projection"]:
        with (raw/(filename+".jsonl")).open() as f:
            for line in f:
                r=json.loads(line);v=r["value"]
                if r["object"] not in ["branch","projection_branch"] or v["event"]!="first_turnaround":continue
                model=v["model"]; wave=model in ["V1a-wave","V1a-cons"]
                if model=="V1a-cons" and v["K"]>0:continue
                if model not in ["V1a-wave","V1a-cons","V2b"]:continue
                w=v.get("w",0); gb=float(model=="V1a-wave"); K=v.get("K") or 1.
                lam=v.get("lambda4") or 0.; rate=(v.get("rate") or 0)*(v.get("gain_sign") or 0)
                d=v["delta"];kc=v["k_c"];p=v["profile"]; t0=v["t_last"];N0=p["N"][-1]
                y0=[0,N0,p["H"][-1],p["field"][-1],p["velocity"][-1],
                    p["rho_proj"][-1] if "rho_proj" in p else 0.,p["rho_vac"][-1] if not wave else 0.]
                def state(y):
                    elapsed,N,H,q,vel,proj,rv=y
                    rad,dust,curv=fluids(N,kc)
                    if wave:
                        off=(q-Q0)*(q+Q0)
                        pot=d-off/2+lam*off*off/4
                        kin=K*vel*vel/2
                        rv,pv=pot+kin,-pot+kin
                        grad=q*(lam*off-1)
                        Q=-3*gb*H*K*vel**2
                    else:
                        pv,grad,Q=-rv,0.,-rate*rv
                    tot=rad+dust+rv+proj
                    scale=math.sqrt(1+rad+dust+abs(rv)+abs(pv)+abs(proj)+curv+H*H)
                    return rv,pv,grad,Q,rad,dust,curv,tot,scale
                def rhs(s,y):
                    elapsed,N,H,q,vel,proj,rv0=y
                    rv,pv,grad,Q,rad,dust,curv,tot,scale=state(y)
                    dh=-1.5*(H*H+rad/3+pv+w*proj)-curv/2
                    return np.array([1,H,dh,vel,-3*(1+gb)*H*vel-grad/K if wave else 0.,
                                     -Q-3*H*(1+w)*proj,Q if not wave else 0.])/scale
                def contraction(s,y):return y[1]-N0+14
                def future(s,y):return max(T_OBS-t0,1000.)-y[0]
                def high_field(s,y):return 1e4-abs(y[3])
                def bounce(s,y):return y[2]
                for fn in [contraction,future,high_field]:
                    fn.terminal=True;fn.direction=-1
                bounce.terminal=False;bounce.direction=1
                run=solve_ivp(rhs,(0,np.inf),y0,method="DOP853",first_step=1e-4,
                    rtol=8e-10,atol=[1e-12,1e-12,1e-12,1e-12,1e-13,1e-13,1e-13],
                    events=[contraction,future,high_field,bounce])
                y=run.y[:,-1];rv,pv,grad,Q,rad,dust,curv,tot,scale=state(y)
                zone=["contraction_by_14_efolds","future_observation","field_magnitude_10000"]
                event=next((zone[i] for i in range(3) if len(run.t_events[i])),"solver_failure")
                keep=np.unique(np.linspace(0,len(run.t)-1,min(121,len(run.t)),dtype=int))
                emit("postturn",{"model":model,"K":K if wave else None,"lambda4":lam if wave else None,
                    "delta":d,"w":w,"k_c":kc,"rate_signed":rate,"event":event,"t_turn":t0,"t_final":t0+y[0],
                    "source_file":filename,"H_final":y[2],"state_final":y.tolist(),
                    "bounce_times":[t0+b[0] for b in run.y_events[3]],
                    "projection_minimum_sample":float(min(run.y[5])),
                    "constraint_normalized_at_endpoint":(y[2]**2+curv-tot)/(rad+dust+abs(rv)+abs(y[5])+curv+1e-99),
                    "trace":{"time":(t0+run.y[0,keep]).tolist(),"N":run.y[1,keep].tolist(),
                             "H":run.y[2,keep].tolist(),"rho_proj":run.y[5,keep].tolist()}})
                if not run.success:raise RuntimeError(run.message)


if __name__=="__main__":
    main(Path(sys.argv[1]),Path(sys.argv[2]))
