"""Record fixed-shift pairs, regularity and sign diagnostics for the projected fluids."""
from collections import Counter,defaultdict
from pathlib import Path
import json
import sys
import numpy as np


def main(inp,dest):
    dest.touch(exist_ok=False)
    def emit(name,x):
        line=json.dumps({"object":name,"value":x},allow_nan=False)
        with dest.open("a") as f: f.write(line+"\n")
        print(line,flush=True)
    tally=defaultdict(Counter); groups=defaultdict(list); largest=(0,None)
    for line in inp.open():
        row=json.loads(line);v=row["value"]
        if row["object"] not in ["invariant_feedback_control","projection_branch"]:
            continue
        w=v["w"];d=v["delta"]; name=v["model"];evt=v["event"]
        key=(name,w,v["k_c"],v.get("K"),v.get("lambda4"),v["rate"],v["gain_sign"])
        method="measured first turnaround"; h2=None
        if name=="V1a-wave" and evt=="observer_endpoint":
            offset=1.5+2.25*v["lambda4"] if v["K"]<0 else (-.25/v["lambda4"] if v["lambda4"] else None)
            if offset is not None:
                h2=d+offset/(2 if w==-1 else 1)
                method="stationary expanding solution, w=-1 invariant or redshifting projection"
        if name=="V2b":
            if evt=="observer_endpoint":
                h2=d if w==-1 else 0.
                method="exact vacuum sum" if w==-1 else "vanishing vacuum and redshifting fluids on unbounded expansion"
            if evt=="amplification_24_efolds":
                method="growing vacuum density, no finite stationary vacuum"
        q=dict(key=key,delta=d,event=evt,t_final=v["t_last"],H_final_squared=v["H_last"]**2,
               stationary_Hinf_squared_if_ever_expanding=h2,interpretation=method,
               negative_projection=v.get("ever_negative",v.get("ever_negative_analytic")),
               min_sample_projection=v.get("sample_min_projection",v.get("min_projection_sample")),
               constraint=v["constraint"])
        if "profile" in v:
            p=v["profile"];rv=np.array(p["rho_vac"]);rp=np.array(p["rho_proj"])
            if w==-1 and name=="V1a-wave":
                q["max_control_invariant_residual"]=float(np.max(abs(rp+.5*(rv-d))))
            q["radiation_deceleration"]=v["radiation_epoch"]
            q["matter_deceleration"]=v["matter_epoch"]
        emit("case",q);groups[key].append(q);count=tally[(name,w)];count[evt]+=1
        count["negative_projection"]+=int(q["negative_projection"])
        if v["constraint"]>largest[0]:largest=(v["constraint"],[key,d])
    for key,c in tally.items():
        emit("coverage",dict(model=key[0],w=key[1],counts=c))
    for key,rows in groups.items():
        avail=sorted([r for r in rows if r["stationary_Hinf_squared_if_ever_expanding"] is not None],key=lambda r:r["delta"])
        for l,r in zip(avail,avail[1:]):
            dd=r["delta"]-l["delta"]
            emit("sensitivity",dict(key=key,deltas=[l["delta"],r["delta"]],
                   stationary_secant=(r["stationary_Hinf_squared_if_ever_expanding"]-
                                      l["stationary_Hinf_squared_if_ever_expanding"])/dd,
                   finite_endpoint_secant=(r["H_final_squared"]-l["H_final_squared"])/dd,
                   endpoint_times=[l["t_final"],r["t_final"]]))
    emit("constraint_max",largest)


if __name__=="__main__":
    main(Path(sys.argv[1]),Path(sys.argv[2]))
