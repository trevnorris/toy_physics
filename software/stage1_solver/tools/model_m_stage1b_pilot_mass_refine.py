"""Resolve the first Coulomb-branch minimum and follow the confined gap down at the same masses on L=4,6."""
import concurrent.futures
import json
import os
import sys
import numpy as np
from model_m_stage1b_pilot_singular import solve
from model_m_stage1b_pilot_transition import output,dump,wc
from model_m_stage1b_pilot_spectra_summary import group_statistics

def main():
    jobs=[]
    for path in sorted((output/"scanboxes").glob("*.bin")):
        kind,ll,hot,n=path.stem.split("-");l=int(ll)
        if kind=="conf": masses=([-2.25,-2.4,-2.6] if l==4 else [-2.25,-2.4,-2.5,-2.6])
        else: masses=[-.3,-.35,-.45,-.5,-.55,-.65,-.7,-.75,-.85,-.9]
        jobs.append((kind,l,l,path,masses,"mass-refinement"))
    with concurrent.futures.ProcessPoolExecutor(max_workers=min(6,len(os.sched_getaffinity(0)))) as pool:
        list(pool.map(solve,jobs))
    summarize()

def summarize():
    rows=[];keys=set()
    for f in sorted((output/"singular").glob("scanboxes-*.json")):
        for r in json.loads(f.read_text()):
            key=(r["file"],r["m"])
            if key in keys:raise ValueError("calibration point replayed")
            keys.add(key);r["_start"]=int(r["file"].split("-")[-2]);rows.append(r)
    curves=[];results=[]
    for kind in ["conf","coul"]:
        for l in [4,6]:
            subset=[r for r in rows if r["kind"]==kind and r["L"]==l];seq=[]
            for m in sorted(set(r["m"] for r in subset)):
                rr=[r for r in subset if r["m"]==m];mu,se=group_statistics(rr,"sigma")
                row=dict(kind=kind,L=l,m=m,sigma=mu,se=se,table="new" if rr[0]["mode"]=="mass-refinement" else "initial")
                seq.append(row);curves.append(row)
            region=[r for r in seq if -.99<r["m"]<0]
            k=min(range(len(region)),key=lambda j:region[j]["sigma"])
            fit=None
            if kind=="coul" and 0<k<len(region)-1:
                x=np.array([r["m"] for r in region[k-1:k+2]])
                y=np.array([r["sigma"] for r in region[k-1:k+2]])
                p=np.polyfit(x,y*y,2);v=-p[1]/(2*p[0])
                if p[0]>0 and x[0]<=v<=x[-1]:fit=float(v)
            results.append(dict(kind=kind,L=l,local_vertex=fit,minimum_in_primary_branch=region[k] if kind=="coul" else None,
                  deepest_common_mass=next((r for r in seq if r["m"]==-2.6),None)))
    wc(output/"mass_scan_combined.csv",curves)
    dump(output/"mass_refinement.json",dict(additional=len([r for r in rows if r["mode"]=="mass-refinement"]),
       total=len(rows),cases=results,max_residual=max(r["residual"] for r in rows)))
    print("new calibration points",sum(r["mode"]=="mass-refinement" for r in rows))
if __name__=="__main__":
    if sys.argv[1:]==["--summary-only"]:summarize()
    elif not sys.argv[1:]:main()
    else:raise ValueError("unknown arguments")
