"""Global bank windings and first detected change of complex spin-two pole presence."""
from fractions import Fraction as F
from decimal import Decimal
import json
import sys
from common import ROOT,guard,rows,write
def main():
    guard()
    (ROOT/"results").mkdir(exist_ok=True)
    sys.path.insert(0,str(ROOT/"lib"))
    from bank import Adaptive
    from axis import axes
    result=[]
    with (ROOT/"results/species_probes.jsonl").open("w") as log:
        for ns in (4,5,10,20,50,100):
            for order in (2,3):
                if ns in (4,10):
                    pop={4:"Mix1",10:"Mix2"}[ns]
                    name="transition_"+pop+str(order)
                    bracket=next(r for r in rows(name) if r["object"]=="bracket" and r["ch"]==0 and r["observable"]=="upper" and r["counts"][0]==0)
                    result.append(dict(Ns=ns,n=order,lo=bracket["lower"],hi=bracket["upper"],source=name))
                    continue
                cache={}
                def count(r):
                    if r not in cache:
                        case=dict(Ns=ns,n=order,r=str(r),group="composite")
                        real=axes(case)
                        model=Adaptive(case)
                        bank=model.global_counts([len(v["euclidean_Q2"]) for v in real])
                        cache[r]=bank[0]["upper"]
                        print(json.dumps(dict(case=case,channels=bank,axis=real,segments=model.pieces)),file=log,flush=True)
                    return cache[r]
                grid=list(map(F,[".05",".2",".3",".4",".5",".6",".7",".8",".9","1"]))
                counts=[count(r) for r in grid]
                transitions=[(a,b) for a,b,x,y in zip(grid,grid[1:],counts,counts[1:]) if x==0 and y>0]
                entry=dict(Ns=ns,n=order,source="species_probes",grid=[str(r) for r in grid],counts=counts,lo=None,hi=None)
                if transitions:
                    a,b=transitions[0]
                    while b-a>F(1,1000):
                        mid=(a+b)/2
                        if count(mid)>0: b=mid
                        else: a=mid
                    entry.update(lo=str(a),hi=str(b))
                result.append(entry)
                write(ROOT/"results/species_scaling.json",result)
    write(ROOT/"results/species_scaling.json",result)
if __name__=="__main__":
    main()
