"""Index each fixed preparation and aggregate numerical and cross-engine diagnostics."""
import collections
import itertools
import math
import re
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path
from path_a_stage3_a3b_common import Ledger,read
from path_a_stage3_a3b_flrw import FRACTIONS,RATES,SHIFTS
out=Ledger("measure")
def key(c):return tuple(sorted(c.items()))
def dec(x):return Decimal(re.sub(r"`[0-9.]*","",str(x)).replace("*^","e"))
success=True
def check(label,test,**details):
    global success
    out.emit("cross_check",label=label,agreement=bool(test),**details)
    success=success and bool(test)
def seq(tag):return [r["value"] for r in read(tag) if r["object"]!="kernel_messages"]
end=read("endpoints");phase={key(v["case"]):v for v in end if v["object"]=="phase_turn"};shift={key(v["case"]):v for v in end if v["object"]=="shift_limit"};sec=[v for v in end if v["object"]=="finite_secant"]
f1=[];bud={};bounds=[]
for typ in ("dust","rad"):
    rs=read("bath_budget_"+typ);bounds.extend(r for r in rs if r["object"]=="critical")
    for r in rs:
        if r["object"]=="fixed_grid":bud[(r["w"],r["eta"],r["f"])]=r
    for j in range(4):f1.extend(read(f"f1_{typ}{j}"))
scalars=[r for c1 in (0,1) for group in ("shift","phase") for r in read(group+str(c1))]
for r in f1:
    c=r["case"];idx=c["w"],c["rate"],c["f"];d=c["delta"]
    z=bud[idx] if d<0 else None
    ages=[s for s in sec if (s["w"],s["eta"],s["f"])==idx and d in s["deltas"]]
    out.emit("F1_case",case=c,event=r["event"],t_end=r["endpoint"]["t"],H2_end=r["endpoint"]["H2"],
             H_inf2=r["H_inf2"] if z is None or z["terminal_domain"]!="reexpanded" else 0.,
             max_abs_friedmann=r["max_normalized_constraint"],eras=r["eras"],peak_decelerating_budget=r["peak_decelerating_budget"],
             min_rho_p_to_endpoint=r["min_rho_p_to_endpoint"],infimum_lifetime=r["infimum_expanding"] if z is None else z["infimum_rho_p"],
             nonnegative_lifetime=True if z is None else z["nonnegative_all_times"],future="unbounded_expansion" if z is None else z["terminal_domain"],
             finite_secants=[{k:s[k] for k in ("deltas","age","at_Tobs","secant","relative_change")} for s in ages])
for r in scalars:
    c=r["case"];is_shift=c["model"]=="F2a1";detail=(shift if is_shift else phase)[key(c)]
    out.emit("scalar_case",case=c,event=r["event"],t_end=r["endpoint"]["t"],H2_end=r["endpoint"]["H2"],
             H_inf2=detail.get("H_inf2"),dH_inf2_dD=detail.get("dH_inf2_dD"),detail=detail,
             eras=r["eras"],raw_max_normalized_constraint=r["max_normalized_constraint"])
for r in bounds:out.emit("bath_threshold",**{k:v for k,v in r.items() if k!="object"})
# Whitelist exactly the fixed benchmark cross products.
ef1={(w,e,f,d) for w,e,f,d in itertools.product((0.,1/3),RATES,FRACTIONS,SHIFTS)}
actual={(r["case"]["w"],r["case"]["rate"],r["case"]["f"],r["case"]["delta"]) for r in f1}
check("F1 coverage",actual==ef1 and len(f1)==len(ef1)==240 and len(sec)==480 and len(bud)==48)
e1=set(itertools.product((0,1),(-1.,-.1,.1,1.),(0.,.01,1.),SHIFTS));e2=set(itertools.product((0,1),(.1,1.,10.),(0.,1.),SHIFTS))
for model,required,keys in [("F2a1",e1,("c1","kappa","Xi","delta")),("F2a2",e2,("c1","beta_ratio","vi","delta"))]:
    ss=[z["case"] for z in scalars if z["case"]["model"]==model]
    check(model+" coverage",{tuple(c[k] for k in keys) for c in ss}==required and len(ss)==len(required),count=len(ss))
check("proper-time endpoint or first expansion maximum",all(z["ok"] for z in phase.values()) and len(phase)==60 and len(shift)==120)
check("comoving budget signs",all(v["nonnegative_all_times"] is not None for v in bud.values()) and all(v["signs"]==[False,True] for v in bounds))
with localcontext() as ctx:
    ctx.prec=70
    for st in read("boundary_sympy"):
        if st["object"]!="FLRW_exact_clock_spot":continue
        wf=next(v["value"] for v in read("boundary_wolfram") if v["object"]==st["object"] and v["value"]["w"]==st["w"] and v["value"]["f"]==st["f"])
        absdiff=abs(dec(st["H2"])-dec(wf["H2"]));c=next(r for r in f1 if r["case"]==dict(model="F1",w=float(Fraction(st["w"])),f=float(Fraction(st["f"])),rate=1.,delta=0.))
        check("FLRW clock spot",absdiff<Decimal("1e-50"),w=st["w"],f=st["f"],absolute_CAS=absdiff,relative_H2_ODE=c["endpoint"]["H2"]/float(st["H2"])-1)
    for st in read("controls_sympy"):
        if st["object"]!="hydro_spot":continue
        wv=next(v["value"] for v in read("controls_wolfram") if v["object"]=="hydro_spot" and v["value"]["source"]==st["source"])
        diff=abs(dec(st["radiation_center_relative"])-dec(wv["radiationCenterRelative"]))
        check("hydrostatic spot",diff<Decimal("1e-33"),source=st["source"],absolute_CAS=diff,exterior=st["exterior"])
for engine in ("sympy","wolfram"):
    metrics=read("metric_"+engine)
    if engine=="sympy":
        m=metrics[0];c=metrics[1];res=m["constraint"]+[c["energy_residual"],c["momentum_residual"]]
        variations=[v for v in read("controls_sympy") if v["object"]=="variation"]
        fields=("stress_pressure_residual","stress_gradient_residual","flux_residual","field_EL","quadratic")
    else:
        m=metrics[0]["value"];c=metrics[1]["value"];res=m["constraint"]+[c["energyResidual"],c["momentumResidual"]]
        variations=[v["value"] for v in read("controls_wolfram") if v["object"]=="variation"]
        fields=("stressPressure","stressGradient","flux","EL","quadratic")
    res.extend(v[k] for v in variations for k in fields)
    check("metric and reduced variation residuals "+engine,all(str(x)=="0" for x in res),residuals=res)
for v in bounds:
    group=[r for r in f1 if r["case"]["delta"]==-.5 and r["case"]["w"]==v["w"] and r["case"]["rate"]==v["eta"]]
    out.emit("negative_shift_eras",w=v["w"],eta=v["eta"],nonnegative_fractions=[r["case"]["f"] for r in group if bud[v["w"],v["eta"],r["case"]["f"]]["nonnegative_all_times"]],
             simultaneous_ordinary_rad_and_matter_positive=[r["case"]["f"] for r in group if bud[v["w"],v["eta"],r["case"]["f"]]["nonnegative_all_times"] and r["eras"]["ordinary_matter"] and r["eras"]["ordinary_radiation"]])
summary=dict(counts={"F1":len(f1),"F2a1":len(shift),"F2a2":len(phase)},F1_turns=sum(r["event"]=="turnaround" for r in f1),
             F2a1_turns=sum(r["event"]=="turnaround" for r in shift.values()),F2a2_turns=sum(r["event"]=="turnaround" for r in scalars if r["case"]["model"]=="F2a2"),
             positive_negative_shift=sum(r["nonnegative_all_times"] for r in bud.values()),max_F1_constraint=max(r["max_normalized_constraint"] for r in f1),
             max_F2a1_constraint=max(r["max_normalized_constraint"] for r in scalars if r["case"]["model"]=="F2a1"),
             max_phase_component_trace_residual=max(r["component_norm_max_saved_trace"] for r in phase.values()),max_phase_turn_time_relative=max(r["time_relative"] for r in phase.values()),
             phase_turn_range=[min(r["independent_time"] for r in phase.values()),max(r["independent_time"] for r in phase.values())],
             secants=len(sec),all_checks=success)
out.emit("coverage",**summary)
if not success:raise ValueError("See individual evidence checks")
