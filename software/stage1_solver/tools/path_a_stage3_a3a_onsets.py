"""Integer onset and coupling/mass brackets for changes of finite-box pole presence."""
import json
import sys
from fractions import Fraction as F
from path_a_stage3_a3a_common import DATA,PREFIX,Ledger,BILAYER_XI,MASS
from path_a_stage3_a3a_bank import Adaptive

group=sys.argv[1];out=Ledger("onsets_"+group)
data={}
for p in DATA.glob(PREFIX+"_census_"+group+"*.jsonl"):
    for line in p.open():
        row=json.loads(line)
        if row["object"]=="winding":
            c=row["case"]
            data[(tuple(sorted(c.items())),int(row["box"][1]))]=row["K2_K0s"]
def get(c,R):
    key=(tuple(sorted(c.items())),R)
    if key not in data:
        model=Adaptive(c);bounds=(-F(R),F(R),F(1,1000),F(R));counts,means,raw=model.box(bounds)
        out.emit("onset_probe",case=c,R=R,counts=counts,winding=list(map(str,raw)))
        data[key]=counts
    return data[key]
def scan(c,key,grid,R,ch):
    vals=[get({**c,key:i},R)[ch] for i in grid]
    transitions=[]
    for i in range(len(grid)-1):
        if bool(vals[i])==bool(vals[i+1]):continue
        a,b=F(grid[i]),F(grid[i+1]);present=bool(vals[i])
        while b-a>F(1,10**5):
            t=(a+b)/2
            if bool(get({**c,key:str(t)},R)[ch])==present:a=t
            else:b=t
        transitions.append([str(a),str(b)])
    out.emit("continuous_onset",base=c,parameter=key,R=R,ch=ch,grid=grid,counts=vals,first_positive=next((i for i,n in zip(grid,vals) if n),None),presence_transition_brackets=transitions)
if group=="bilayer":
    for n in (2,3):
        for eps in ("0.1","0.01"):
            for R in (50,200):
                c=dict(group=group,n=n,eps=eps,xi="0");prev=0;first=None
                for count in (1,2,3,5,10,20,50):
                    value=get({**c,"N":count},R)[1]
                    if value:
                        for N in range(prev+1,count+1):
                            if get({**c,"N":N},R)[1]:
                                first=N;break
                        break
                    prev=count
                out.emit("integer_onset",base=c,R=R,N_KK_crit=first)
    for N in (2,5,10,20):
        for R in (50,200):
            scan(dict(group=group,n=2,eps="0.1",N=N),"xi",BILAYER_XI,R,1)
else:
    for n in (2,3):
        for xi in ("0","-1/2","1/12","1/6"):
            for R in (50,200):
                for ch in range(2):scan(dict(group=group,n=n,xi=xi),"m",MASS,R,ch)
