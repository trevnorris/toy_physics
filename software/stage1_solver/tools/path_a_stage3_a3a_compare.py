"""Cross-engine comparison of independently emitted objects; no determinant recomputation."""
import json
import re
from fractions import Fraction as F
import mpmath as mp
from path_a_stage3_a3a_common import Ledger
from path_a_stage3_a3a_measure import rows
from path_a_stage3_a3a_kernel import arb
mp.mp.dps=70
def parse(s):
    return mp.mpf(re.sub(r"`[0-9.]*","",str(s)).replace("*^","e"))
def pair(v):
    return mp.mpc(*map(parse,v))
def symcomplex(v):
    rr,ii=v.replace(" - "," + -").split(" + ")
    return mp.mpc(parse(rr),parse(ii.removesuffix("*I").removesuffix(" I")))
def wlcomplex(v):
    rr,ii=re.sub(r"`[0-9.]*","",v).replace(" - "," + -").split(" + ")
    return mp.mpc(parse(rr),parse(ii.removesuffix("*I").removesuffix(" I")))
def midpoint(a):
    return parse(arb(a).mid().str(65,radius=False))
out=Ledger("comparison");wp=rows("wolfram");sp=rows("sympy");an=rows("validation_wolfram")
for a in sp:
    if a["object"]!="complex_PT":continue
    b=next(x["value"] for x in wp if x["object"]=="complex_PT" and all(x["value"][k]==a[k] for k in ("nu","L","excess")))
    out.emit("PT_difference",case=[a["nu"],a["L"],a["excess"]],absolute=[mp.nstr(abs(pair(x)-pair(y)),15) for x,y in zip(a["C_B"],b["C_B"])])
for a in rows("checks_sympy"):
    if a["object"]!="independent_spot":continue
    c=a["case"];name=c.get("pop",c["group"])
    if c["group"]=="composite":
        val=next(r["value"] for r in an if r["object"]=="mixed_spot" and r["value"]["population"]==name)
        h=list(map(pair,val["H"]))
    else:
        val=next(r["value"] for r in rows("checks_wolfram") if r["object"]=="independent_spot" and r["value"]["case"]==name)
        h=list(map(wlcomplex,val["H"]))
    out.emit("finite_difference",case=c,absolute=[mp.nstr(abs(x-symcomplex(y)),15) for x,y in zip(h,a["H"])])
for r in rows("asymptotics"):
    if r["object"]=="above_continuum":
        vals=[(v["value"]["inverseStep"],v["value"]["C_B"]) for v in an if v["object"]=="excess_above_threshold" and v["value"]["nu"]==r["nu"]]
        direct=[mp.mpc(*map(midpoint,x)) for x in r["C_B"]]
        out.emit("above_threshold_difference",nu=r["nu"],L=r["L"],orders={str(n):[mp.nstr(abs(d-pair(x)),15) for x,d in zip(v,direct)] for n,v in vals})
for a in an:
    v=a["value"]
    if a["object"]=="retarded_spot" and v["order"]==48:
        obs=[d for d in rows("response_"+v["population"]+str(v["n"])) if d["object"]=="retarded" and d["k"]==.1 and d["t"]==1]
        out.emit("independent_time",pop=v["population"],n=v["n"],absolute=[mp.nstr(abs(parse(w)-parse(d["bromwich"][-1])),15) for w,d in zip(v["value"],obs)])
for r in rows("poles_wolfram"):
    v=r["value"]
    if r["object"]=="heavy_gap":
        c=next(x for x in rows("axis_heavy") if x["case"]==dict(group="heavy",n=2,m="1",xi="0"))
        a,b=map(F,c["channels"][1]["gap_z"][0])
        out.emit("independent_gap",wolfram=v,certified_bracket=list(map(str,(a,b))),inside=(a<=F(str(parse(v["z"])))<=b))
    if r["object"]=="mixed_nonreal":
        d=next(x for x in rows("census_composite2_PathB") if x["object"]=="roots" and x["case"]["r"]==".5" and x["R"]==50 and x["ch"]==0)
        l,h,b,t=map(F,d["roots"][0]["box"]);x,y=[F(str(parse(z))) for z in v["z"]]
        out.emit("independent_nonreal",wolfram=v,certified_box=d["roots"][0]["box"],inside=(l<x<h and b<y<t))
