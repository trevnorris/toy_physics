"""Summarize the exterior string increments and long-history core fits without repeating sampling."""
import csv
import json
from pathlib import Path
import numpy as np
from model_m_stage1b_pilot_transition import output,dump,wc
def main():
    with (output/"surface_increments.csv").open() as f:vals=list(csv.DictReader(f))
    rows=[];fits=[]
    for l,w in [(6,16),(8,24),(10,24)]:
        for zone in ["confined","exterior"]:
            sub=[r for r in vals if int(r["L"])==l and r["zone"]==zone]
            ds=[];ss=[]
            for R in range(1,l//2+1):
                part=[r for r in sub if int(r["area"])//l==R-1]
                d=np.mean([float(r["free_step"]) for r in part])
                statistical=np.mean([float(r["se"]) for r in part])
                forward=np.mean([float(r["forward"]) for r in part]);reverse=np.mean([float(r["reverse"]) for r in part])
                e=max(statistical,abs(forward-reverse)/2,np.finfo(float).eps)
                ds.append(d);ss.append(e)
                rows.append(dict(L=l,W=w,zone=zone,R=R,delta_V=d,SE_bound=statistical,
                                 forward=forward,reverse=reverse,comparison_scale=e))
            r=np.arange(2,l//2+1);y=np.array(ds[1:]);s=np.array(ss[1:])
            for name,x in [("string",np.ones_like(y)),("inverse_distance",1./(r*(r-1)))]:
                coef=np.sum(x*y/s**2)/np.sum(x*x/s**2)
                fits.append(dict(L=l,W=w,zone=zone,model=name,coefficient=coef,
                    weighted_distance=np.sum(((y-coef*x)/s)**2),dof=len(y)-1))
    wc(output/"surface_columns.csv",rows);wc(output/"surface_models.csv",fits)
    static=json.loads((output/"static_refinement.json").read_text())
    core=[]
    for l,w in [(6,16),(8,24),(10,24)]:
        rr=[r for r in static["long_core"] if r["L"]==l]
        pair=[]
        for r in rr:
            aa=[f for f in r["fits"] if f["first"]==(2 if l>=8 else 1)]
            by={a["model"]:a["chi2"] for a in aa}
            pair.append(dict(hot=r["hot"],V1=r["V"][0],Vlast=r["V"][-1],
                   se1=r["se"][0],selast=r["se"][-1],chi2=by,dof=(aa[0]["dof"] if aa else None)))
        core.append(dict(L=l,W=w,starts=pair))
    dump(output/"static_verdict.json",dict(core=core,exterior_fits=fits,columns=rows))
    print("exterior model comparisons",len(fits),"long paired volumes",len(core))
if __name__=="__main__":main()
