"""Complete only missing windings or coordinate inventories of the six authorized stops."""
import json
from fractions import Fraction as F
import sys
from path_a_stage3_a3a_common import Ledger,DATA,PREFIX,cases,sha
from path_a_stage3_a3a_bank import Adaptive

group,part=sys.argv[1:];base="census_"+group+"2_"+part
original=DATA/(PREFIX+"_"+base+".jsonl")
old=[json.loads(l) for l in original.open()]
out=Ledger(base+"_finish")
out.emit("resume_inputs",prior=str(original),sha256=sha(original),row_count=len(old))
def geometry(R):return (-F(R),F(R),F(1,1000),F(R))
def applicable(c):
    if c["group"]!=group or c["n"]!=2:return False
    return (c["eps"].replace(".","p") if group=="bilayer" else c["xi"].replace("/","d").replace("-","m"))==part
def inside(root,box):
    a,b,c,d=map(F,root["box"])
    return box[0]<a<b<box[1] and box[2]<c<d<box[3]
for case in filter(applicable,cases()):
    prior=[r for r in old if r.get("case")==case]
    wind={int(r["box"][1]):r["K2_K0s"] for r in prior if r["object"]=="winding"}
    roots={(r["R"],r["ch"]):r["roots"] for r in prior if r["object"]=="roots"}
    if all(R in wind and all(len(roots.get((R,ch),[]))==count for ch,count in enumerate(wind[R])) for R in (50,200)):
        continue
    model=Adaptive(case)
    for R in (50,200):
        box=geometry(R);means=[complex(R/4,R/4)]*2
        if R not in wind:
            wind[R],means,interval=model.box(box)
            out.emit("winding",case=case,box=list(map(str,box)),K2_K0s=wind[R],enclosures=list(map(str,interval)),pieces=model.pieces)
        for ch,count in enumerate(wind[R]):
            if count==0 or (R,ch) in roots:continue
            other=200 if R==50 else 50
            reused=[v for v in roots.get((other,ch),[]) if inside(v,box)]
            if len(reused)==count:
                coords=reused
            elif R==200 and 50 in wind and len(reused)==wind[50][ch]:
                coords=list(reused)
                for sub in [(-F(200),-F(50),F(1,1000),F(200)),(F(50),F(200),F(1,1000),F(200)),(-F(50),F(50),F(50),F(200))]:
                    subcounts,cm,_=model.box(sub)
                    coords+=model.isolate(sub,subcounts,cm,ch)
            else:
                coords=model.isolate(box,wind[R],means,ch)
            out.emit("roots",case=case,R=R,ch=ch,roots=coords,number_reused_from_other_radius=len(reused))
            if len(coords)!=count:raise ArithmeticError("Root count disagrees with preserved winding")
            roots[R,ch]=coords
    model.at.cache_clear();model.arc.cache_clear()
