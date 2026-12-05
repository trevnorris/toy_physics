"""Apply the derived projected field equations to the stored source and FLRW data."""
import json
from collections import Counter
from pathlib import Path
import sys
import numpy as np


def main(raw,dest):
    dest.touch(exist_ok=False)
    def emit(name,val):
        line=json.dumps({"object":name,"value":val},allow_nan=False)
        with dest.open("a") as o:o.write(line+"\n")
        print(line,flush=True)
    def read(name):
        with (raw/(name+".jsonl")).open() as f:
            for line in f:yield json.loads(line)
    summary={}
    for r in read("summary"):
        if r["object"]=="coverage":summary["common_coverage"]=r["value"]
    fixed={}
    for row in read("common_flrw"):
        v=row["value"]
        if row["object"]=="branch" and v["model"].startswith(("V1a-chemical","V2a-")):
            fixed[(v["delta"],v["k_c"])]=v["profile"]
    negative=Counter();ends=Counter();diff=[];stableprobes=[]
    for r in read("projection"):
        if r["object"] not in ["invariant_feedback_control","projection_branch"]:continue
        b=r["value"];m=b["model"];w=b["w"];k=b["k_c"]
        tag=f"{m}_w={w}"
        p=b.get("profile",b)
        geo=b.get("profile",fixed.get((b["delta"],k)))
        last_N=geo["N"][-1]
        log_stretch=3*last_N
        emit("thickness",{"model":m,"delta":b["delta"],"w_projection":w,"k_c":k,
             "K":b.get("K"),"lambda4":b.get("lambda4"),"Gamma":b["rate"],"sign":b["gain_sign"],
             "imposed_fixed_thickness_fractional_drift":0,
             "stretch_fractional_drift":float(np.expm1(log_stretch)) if log_stretch<700 else None,
             "stretch_log10_alpha_ratio":float(log_stretch/np.log(10)),"scale_factor_log_ratio":last_N,
             "curvature_fraction_final":(float(k*np.exp(-2*last_N)/(1e-14*b["H_last"]**2))
                 if k and b["event"]!="first_turnaround" and b["H_last"]!=0 else None)})
        finite_proj=[x for x in p["rho_proj"] if x is not None]
        negative[tag]+=int(min(finite_proj)<0)
        if m=="V1a-wave" and w==-1:
            err=np.array(p["rho_proj"])+.5*(np.array(p["rho_vac"])-b["delta"])
            diff.append(float(max(abs(err))))
        if m=="V2b" and b["event"]=="observer_endpoint" and k and w!=-1 and b["gain_sign"]==1:
            ends[tag]+=1
        if m=="V2b" and b["event"]=="observer_endpoint" and not k and b["rate"]==1 and b["gain_sign"]==1 and b["delta"] in [1,10]:
            stableprobes.append(dict(w=w,delta=b["delta"],t=b["t_last"],H=b["H_last"]))
    emit("projected_checks",{"negative_density_measured_by_family":negative,"vacuum_projection_wave_invariant_max_abs":max(diff),
         "closed_feedback_finite_endpoints_eventually_limited_by_curvature":ends,"unit_rate_flat_probes":stableprobes})
    for item in read("sources"):
        if item["object"]=="source_provenance" or item["value"]["grid"]!=513:continue
        a=item["value"];r=np.array(a["r"]);rho=np.array(a["T00"]);pr=np.array(a["P_radial"]);pt=np.array(a["P_tangent"])
        # The metric couples directly to the localized stress. At an empty homogeneous
        # projection, the first-order metric coefficient in its stress vanishes.
        for w in [1/3,0,-1]:
            phi=np.array(a["Phi"]);psi=np.array(a["Psi"])
            base=0.;h=(1+w)*base
            linear_time_source=-2*base*phi
            linear_force=h*np.gradient(phi,r)
            emit("static_projection_lift",dict(w=w,source=item["object"],
                 entity="regular empty projection, no independently prepared static dust perturbation",
                 max_metric_driven_force=float(max(abs(linear_force))),
                 max_abs_metric_delta_T00_contravariant=float(max(abs(linear_time_source))),
                 max_abs_radial_stress=float(max(abs(pr))),max_abs_tangential_stress=float(max(abs(pt))),
                 tangential_pressure_in_Phi_source=True,
                 gamma_minus_one=a["exterior_gamma_minus_one"],Geff_over_G=a["exterior_Geff_over_G"],
                 cassini_residual_over_benchmark=abs(a["exterior_gamma_minus_one"])/2.3e-5))
    for row in read("projection_summary"):
        if row["object"]!="case":continue
        v=row["value"];m,w,k,kin,quart,rate,sgn=v["key"]
        value=v["stationary_Hinf_squared_if_ever_expanding"]
        status=v["interpretation"]
        if m=="V2b" and k and w!=-1 and sgn==1:
            value=None;status="closed geometry: no unbounded expansion with exhausted vacuum and finite comoving inputs"
        if v["event"]=="first_turnaround":
            value=None;status="initial expansion terminates; see continuation where applicable"
        emit("late_domain",{"key":v["key"],"delta":v["delta"],"H2_if_unbounded_expansion":value,
             "finite_endpoint_H2":v["H_final_squared"],"domain":status})
    counts=Counter();bounces=Counter();minproj=Counter();last=[]
    for r in read("turnarounds"):
        if r["object"]!="postturn":continue
        v=r["value"];key=(v["model"],v["event"]);counts[str(key)]+=1
        bounces[str(key)]+=bool(v["bounce_times"])
        minproj[str(key)]+=int(v["projection_minimum_sample"]<0)
        last.append((abs(v["constraint_normalized_at_endpoint"]),[v[k] for k in ("model","delta","K","lambda4","w","rate_signed","k_c")]))
    emit("postturn_coverage",{"endpoints":counts,"histories_bouncing":bounces,
        "histories_with_negative_projection_on_continuation":minproj,
        "largest_postturn_endpoint_constraint_residual":max(last,key=lambda x:x[0])})
    for name in ["response_sympy","response_wolfram","parents_sympy","parents_wolfram","projected_sympy","projected_wolfram"]:
        emit("raw_object_index",{"file":name,"objects":[r["object"] for r in read(name)]})


if __name__=="__main__":
    main(Path(sys.argv[1]),Path(sys.argv[2]))
