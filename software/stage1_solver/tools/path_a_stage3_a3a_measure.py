"""Reduce the serialized certificates. Validate completeness after emitting measured rows."""
import json
from collections import Counter
from fractions import Fraction as F
from path_a_stage3_a3a_common import Ledger,PREFIX,DATA,cases,POPS
def rows(pattern):
    return [json.loads(line) for p in sorted(DATA.glob(PREFIX+"_"+pattern+".jsonl")) for line in p.open()]
def key(case):return tuple(sorted(case.items()))
def coord(x):
    return float(x.strip("[]").split(" +/-")[0])
def bounds(ch,field):
    return [[float(F(a)),float(F(b))] for a,b in ch[field]]
def certified_conformal_gaps():
    gaps={key(i["case"]):i for i in rows("conformal_gap")}
    source=rows("trace_bound")
    wolfram=rows("fem_winding_wolfram")
    origin=next(r for r in source if r["object"]=="origin")
    finite=next(r for r in source if r.get("case",{}).get("N")==20)
    other=next(r["value"] for r in wolfram if r["object"]=="conformal_trace_bound" and r["value"]["N"]==20)
    if not (F(origin["B0"])<0 and F(finite["upper_bound"])<0 and other["strictlyNegative"] and other["massesAboveOne"]):
        raise ValueError("Missing signed finite-mode trace certificate")
    gaps[key(finite["case"])]=dict(endpoint="4",B0=origin["B0"],poles=[],
        method="Exact Taylor coefficient bounds from both engines",upperBound=finite["upper_bound"],
        sources=[PREFIX+"_trace_bound.jsonl",PREFIX+"_fem_winding_wolfram.jsonl"])
    # With one zero mode, only the three regulator masses contribute at positive order l.
    # For l >= 1 their sum -3 + 3/2**l - 1/3**l is strictly less than -3/2.
    single=dict(group="heavy",m="0",n=3,xi="1/6")
    gaps[key(single)]=dict(endpoint="4",B0=origin["B0"],poles=[],
        method="R2b3 binomial specialization of the positive angular moment identity",
        coefficientFactor="-3 + 3*2^(-l) - 3^(-l) < -3/2 for integer l>=1",
        sources=[PREFIX+"_asymptotics.jsonl",PREFIX+"_asymptotics_wolfram.jsonl",PREFIX+"_trace_bound.jsonl"])
    if len(gaps)!=6:raise ValueError("Active conformal gap coverage")
    return gaps
def main():
    out=Ledger("measure");axis=rows("axis_*");raw=rows("census_*")
    axes={key(i["case"]):i["channels"] for i in axis}
    census={(key(i["case"]),i["box"][1]):i["K2_K0s"] for i in raw if i["object"]=="winding"}
    localized={(key(i["case"]),i["R"],i["ch"]):i["roots"] for i in raw if i["object"]=="roots"}
    zoom={key(i["case"]):i for i in raw if i["object"]=="zoom"}
    zroots={(key(i["case"]),i["ch"]):i["roots"] for i in raw if i["object"]=="zoom_roots"}
    gaps=certified_conformal_gaps()
    unresolved=[]
    for c in cases():
        k=key(c);axs=axes.get(k);wind=[census.get((k,str(R))) for R in (50,200)]
        out.emit("case",case=c,axis=axs,active_conformal_gap=gaps.get(k),R50=wind[0],R200=wind[1],dissolution_zoom=zoom.get(k))
        if axs is None or None in wind:
            unresolved.append([c,"axis/box"]);continue
        for R,ns in zip((50,200),wind):
            for ch,count in enumerate(ns):
                roots=localized.get((k,R,ch),[])
                if len(roots)!=count:unresolved.append([c,R,ch,"root count"])
                for j,a in enumerate(roots):
                    ab=list(map(F,a["box"]))
                    if any(not(ab[1]<bb[0] or bb[1]<ab[0] or ab[3]<bb[2] or bb[3]<ab[2]) for b in roots[:j] for bb in [list(map(F,b["box"]))]):
                        unresolved.append([c,R,ch,"root boxes overlap"])
        if c["group"]=="composite" and (k not in zoom or any(len(zroots.get((k,i),[]))!=v for i,v in enumerate(zoom[k]["K2_K0s"]))):
            unresolved.append([c,"zoom"])
    for i in rows("transition_*")+rows("onsets_*")+rows("gap_critical"):
        if i["object"] in ("bracket","integer_onset","continuous_onset","scalaron_threshold","no_grid_change"):
            out.emit("transition",measurement=i)
    for p in POPS:
        for n in (2,3):
            obs=rows("response_"+p+str(n));stat=[v for v in obs if v["object"]=="static"];ret=[v for v in obs if v["object"]=="retarded"]
            if len(stat)!=4 or len(ret)!=24:unresolved.append([p,n,"response"])
            out.emit("response",population=p,n=n,large_r=stat[-1] if stat else None,retarded_count=len(ret),maximum_absolute_cut_bromwich=max((abs(j["cut_minus_bromwich"]) for j in ret),default=None),maximum_cut_panel_change=max((abs(j["finite_panels"][1]-j["finite_panels"][0]) for j in ret),default=None))
    gw=rows("composite_global");out.emit("coverage",cases=len(list(cases())),axes=len(axes),boxes=len(census),zoom_boxes=len(zoom),global_composite=len(gw),box_root_enclosures=sum(len(i) for i in localized.values()),zoom_root_enclosures=sum(len(i) for i in zroots.values()),unresolved=unresolved,counts_by_group=dict(Counter(c["group"] for c in cases())))
    if unresolved:raise ArithmeticError("See incremental coverage record")
if __name__=="__main__":main()
