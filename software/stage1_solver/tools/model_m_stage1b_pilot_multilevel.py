"""Independent conditional static-potential measurement on the slab size grid."""
import concurrent.futures
import json
import os
from pathlib import Path
import subprocess
import numpy as np
from model_m_stage1b_pilot_transition import output,wc,dump
from model_m_stage1b_pilot_observables import potential,models

def main():
    t=json.loads((output/"transition.json").read_text())
    lo=t["hybrid_beta_out"];hi=t["hybrid_beta_in"]
    exe=Path("_scratch/s11c/model-m-stage1b-cont/multilevel-exe").resolve()
    src=Path(__file__).with_name("model_m_stage1b_pilot_multilevel.cpp")
    subprocess.run(["g++","-std=c++17","-O3","-march=native",str(src),"-o",str(exe)],check=True)
    configs=[]
    for l in [10,8,6]:
        for w in [24,16]:
            for h in [6,0,-1,4,8]:
                label=f"multilevel-{l}-{w}-{h}"
                low,high=(lo,hi) if h>0 else ((lo,lo) if h==0 else (hi,hi))
                configs.append(dict(tag=label,L=l,W=w,H=h,low=low,high=high,
                                    hot=int((l+w+abs(h))%3!=0),inner=16,outer=48))
    dump(output/"multilevel_chains.json",configs)
    def run(c):
        subprocess.run([str(exe),*[str(c[k]) for k in ["L","W","low","high"]],str(max(c["H"],0)),
                        *[str(c[k]) for k in ["hot","inner","outer"]],str(output/(c["tag"]+".bin"))],check=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=min(8,len(os.sched_getaffinity(0)))) as pool:
        list(pool.map(run,configs))
    points=[];fits=[]
    for c in configs:
        l,w=c["L"],c["W"];center=np.minimum(np.arange(w),w-np.arange(w))
        arr=np.fromfile(output/(c["tag"]+".bin")).reshape(c["outer"],w,l//2)
        for zone,mask in [("slab",center<=1),("exterior",abs(center-w/2)<=1)]+([("volume",np.ones(w,dtype=bool))] if c["H"]<=0 else []):
            rr=arr[:,mask,:].mean(axis=1);v,se,good,stats=potential(rr,l)
            for i,s in enumerate(stats):
                points.append(dict(tag=c["tag"],L=l,W=w,H=c["H"],zone=zone,R=i+1,**s,V=v[i] if good[i] else "",V_se=se[i] if good[i] else ""))
            for r in models(rr,l):
                fits.append(dict(tag=c["tag"],L=l,W=w,H=c["H"],zone=zone,**r))
    wc(output/"multilevel_potentials.csv",points);wc(output/"multilevel_fits.csv",fits)
    print("conditional plaquette ensembles",len(configs),"probes",len(points),"fits",len(fits))
if __name__=="__main__":main()
