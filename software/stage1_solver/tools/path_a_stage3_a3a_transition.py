"""Bisect changes of presence of Euclidean and nonreal physical poles separately."""
import json
import sys
from fractions import Fraction as F
from path_a_stage3_a3a_common import Ledger,DATA,PREFIX
from path_a_stage3_a3a_axis import axes
from path_a_stage3_a3a_bank import Adaptive

pop=sys.argv[1];n=int(sys.argv[2]);out=Ledger("transition_"+pop+str(n))
atlas=[json.loads(l) for l in (DATA/(PREFIX+"_composite_global.jsonl")).read_text().splitlines()]
cache={F(i["case"]["r"]):i["channels"] for i in atlas if i["case"]["pop"]==pop and i["case"]["n"]==n}
base=sorted(cache)
def get(r):
    if r not in cache:
        c=dict(group="composite",n=n,pop=pop,r=str(r))
        rows=axes(c)
        model=Adaptive(c)
        bank=model.global_counts([len(row["euclidean_Q2"]) for row in rows])
        out.emit("bisection_probe",case=c,channels=bank,axis=rows)
        cache[r]=bank
    return cache[r]
for ch in (0,1):
    for what in ("euclidean","upper"):
        original=[(a,b) for a,b in zip(base,base[1:]) if bool(cache[a][ch][what])!=bool(cache[b][ch][what])]
        if not original:out.emit("no_grid_change",pop=pop,n=n,ch=ch,observable=what,counts=[cache[r][ch][what] for r in base])
        for a,b in original:
            low=bool(get(a)[ch][what])
            while b-a>F(1,1000):
                mid=(a+b)/2
                if bool(get(mid)[ch][what])==low:a=mid
                else:b=mid
            out.emit("bracket",pop=pop,n=n,ch=ch,observable=what,lower=str(a),upper=str(b),counts=[get(a)[ch][what],get(b)[ch][what]],decimal=[float(a),float(b)])
