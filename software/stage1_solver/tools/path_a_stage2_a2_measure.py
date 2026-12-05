"""Reduce emitted trajectories, keeping finite-time differences distinct from limits."""
from collections import Counter, defaultdict
from pathlib import Path
import itertools
import json
import math
import sys

import numpy as np


def read(path):
    with path.open() as src:
        for line in src:
            yield json.loads(line)


def main(raw,dest):
    dest.touch(exist_ok=False)
    def emit(key,val):
        line=json.dumps({"object":key,"value":val},allow_nan=False)
        with dest.open("a") as out:
            out.write(line+"\n")
        print(line,flush=True)

    groups=defaultdict(list)
    counters=defaultdict(Counter)
    residuals=[]
    for filename in ["common_flrw","invariant_flrw"]:
        for rec in read(raw/(filename+".jsonl")):
            if rec["object"]!="branch":
                continue
            row=rec["value"]; p=row["profile"]; name=row["model"]
            key=tuple(row[k] for k in ("model","K","lambda4","f2","beta","m","k_c"))
            h2=row["H_last"]**2
            delta=row["delta"]
            end=row["event"]
            pred=None
            field_eq=None
            if name=="V1a-cons":
                kin=row["K"]; lam=row["lambda4"]
                if kin<0:
                    field_eq=0.
                    candidate=delta+1.5+9*lam/4
                elif lam>0:
                    field_eq=math.sqrt(3+1/lam)
                    candidate=delta-1/(4*lam)
                else:
                    candidate=None
            elif name=="V1b-invariant":
                curvature=row["f2"]*row["m"]**2/row["beta"]**2-1
                candidate=None
                if curvature>0:
                    field_eq=math.sqrt(3)/curvature
                    candidate=delta-1.5/curvature
            else:
                candidate=delta
            if end=="observer_endpoint" and candidate is not None and candidate>=0:
                pred=candidate
            fld=p.get("q_minus_q0",p.get("field"))
            record={"key":key,"delta":delta,"event":end,"t_final":row["t_last"],
                  "H_at_endpoint_squared":h2,"stationary_energy_candidate":candidate,
                  "Hinf2_on_ever_expanding_attractor":pred,
                  "stationary_field":field_eq,"field_at_endpoint":fld[-1],
                  "finite_minus_stationary_H2":None if pred is None else h2-pred,
                  "radiation_epoch":row["radiation_deceleration"],
                  "matter_epoch":row["matter_deceleration"],
                  "constraint":row["max_normalized_constraint_residual"]}
            emit("endpoint",record)
            groups[key].append(record)
            counters[name][end]+=1
            counters[name]["radiation_deceleration"]+=int(row["radiation_deceleration"] is not None)
            counters[name]["matter_deceleration"]+=int(row["matter_deceleration"] is not None)
            residuals.append((record["constraint"],key,delta))
    for key,rows in groups.items():
        available=sorted([r for r in rows if r["Hinf2_on_ever_expanding_attractor"] is not None],key=lambda r:r["delta"])
        for left,right in zip(available,available[1:]):
            dd=right["delta"]-left["delta"]
            emit("paired_shift",{"key":key,"deltas":[left["delta"],right["delta"]],
                "finite_H2_secant":(right["H_at_endpoint_squared"]-left["H_at_endpoint_squared"])/dd,
                "stationary_H2_secant":(right["Hinf2_on_ever_expanding_attractor"]-
                                       left["Hinf2_on_ever_expanding_attractor"])/dd})
    emit("coverage",{"models":counters,"branches":len(residuals),
         "largest_normalized_constraint":max(residuals,key=lambda row:row[0])})
    for rec in read(raw/"sources.jsonl"):
        if rec["object"]=="source_provenance":
            continue
        v=rec["value"]
        emit("compact_source",{k:v.get(k) for k in ("grid","E_scaled","spatial_trace_scaled","exterior_gamma_minus_one",
             "exterior_Geff_over_G","maximum_relative_analytic_error")}|{"source":rec["object"]})


if __name__=="__main__":
    main(Path(sys.argv[1]),Path(sys.argv[2]))
