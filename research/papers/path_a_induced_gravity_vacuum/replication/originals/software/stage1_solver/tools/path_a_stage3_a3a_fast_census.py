"""Remaining fixed-grid partitions with geometry-dependent Cauchy radii."""
import sys
from fractions import Fraction as F
from path_a_stage3_a3a_common import Ledger,cases
from path_a_stage3_a3a_bank import Adaptive as BoxModel

group,n,part=sys.argv[1:4]
out=Ledger("census_"+group+n+"_"+part)
selected=[c for c in cases() if c["group"]==group and c["n"]==int(n)]
def subset(case):
    if group=="heavy": return case["xi"].replace("/","d").replace("-","m")
    if group=="bilayer": return case["eps"].replace(".","p")
    if group=="composite": return case["pop"]
    return str(case["nu"])
for case in selected:
    if subset(case)!=part:continue
    model=BoxModel(case)
    for R in (50,200):
        bounds=(F(-R),F(R),F(1,1000),F(R))
        counts,mom,raw=model.box(bounds)
        out.emit("winding",case=case,box=list(map(str,bounds)),K2_K0s=counts,enclosures=list(map(str,raw)),pieces=model.pieces)
        for ch,count in enumerate(counts):
            if count:
                roots=model.isolate(bounds,counts,mom,ch)
                out.emit("roots",case=case,R=R,ch=ch,roots=roots)
    if group=="composite":
        scale=F(case["r"])**2
        bounds=(-16*scale,16*scale,F(1,10**8)*scale,16*scale)
        counts,mom,raw=model.box(bounds)
        out.emit("zoom",case=case,box=list(map(str,bounds)),K2_K0s=counts,enclosures=list(map(str,raw)))
        for ch,count in enumerate(counts):
            if count:out.emit("zoom_roots",case=case,ch=ch,roots=model.isolate(bounds,counts,mom,ch))
    model.at.cache_clear();model.arc.cache_clear()
