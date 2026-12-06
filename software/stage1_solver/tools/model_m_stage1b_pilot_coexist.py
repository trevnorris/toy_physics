"""Restrained plaquette free energies and equal-height pseudocritical coupling."""
import concurrent.futures
import csv
import json
import math
import os
from pathlib import Path
import subprocess
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import brentq
from model_m_stage1b_pilot_transition import output,summary,candidates,wc,dump

def construction(t,p,mid,beta,k):
    # Delta beta tilts the restrained free energy linearly, up to translation in target.
    pot=cumulative_trapezoid(k*(t-p),t,initial=0)
    left=t<mid-.035;right=t>mid+.035
    def depth(v):return min((pot-v*t)[right])-min((pot-v*t)[left])
    db=brentq(depth,-.3,.3)
    tilted=pot-db*t
    a=np.where(left)[0][np.argmin(tilted[left])];b=np.where(right)[0][np.argmin(tilted[right])]
    interior=0<a<np.where(left)[0][-1] and np.where(right)[0][0]<b<len(t)-1
    return beta+db,float(t[a]),float(t[b]),bool(interior),float(max(tilted[a:b+1])-tilted[a])
def main():
    source=Path(__file__).with_name("model_m_stage1b_pilot_umbrella.cpp")
    exe=Path("_scratch/s11c/model-m-stage1b-cont/umbrella").resolve()
    subprocess.run(["g++","-std=c++17","-O3","-march=native",str(source),"-o",str(exe)],check=True)
    res=json.loads((output/"transition.json").read_text());beta=res["midpoint"]
    with (output/"homogeneous.csv").open() as f: rows=list(csv.DictReader(f))
    scans=[r for r in rows if int(r["L"])==8]
    hot=max((r for r in scans if int(r["hot"])==1 and float(r["beta"])<=beta),key=lambda r:float(r["beta"]))
    cold=min((r for r in scans if int(r["hot"])==0 and float(r["beta"])>=beta),key=lambda r:float(r["beta"]))
    lo=min(float(hot["mean"]),float(cold["mean"]))-.08;hi=max(float(hot["mean"]),float(cold["mean"]))+.08
    if hi-lo<.26:lo,hi=.32,.73
    mid=(lo+hi)/2; pars=[]
    for l in [8,6,4]:
        for h in [0,1]:pars.append((l,h))
    def run(pair):
        l,h=pair
        name=output/f"umbrella-{l}-{h}.bin"
        subprocess.run([str(exe),str(l),str(h),str(beta),str(lo),str(hi),str(150043+l*23+h),str(name)],check=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=min(6,len(os.sched_getaffinity(0)))) as pool:
        list(pool.map(run,pars))
    allrows=[];fits=[]
    for l,h in pars:
        arr=np.fromfile(output/f"umbrella-{l}-{h}.bin").reshape(-1,2)
        t=np.unique(arr[:,0]);vals=[];errs=[]
        for x in t:
            st=summary(arr[arr[:,0]==x,1]);vals.append(st["mean"]);errs.append(st["se"])
            allrows.append(dict(L=l,hot=h,target=x,**st))
        v=np.array(vals);pt=construction(t,v,mid,beta,6.)
        rng=np.random.default_rng(179+l+h)
        boot=[construction(t,v+rng.normal(size=len(t))*errs,mid,beta,6.)[0] for j in range(200)]
        half=construction(t[::2],v[::2],mid,beta,6.)[0]
        fits.append(dict(L=l,hot=h,beta=pt[0],phase_low=pt[1],phase_high=pt[2],minima_interior=pt[3],
                         barrier_per_plaquette=pt[4],conditional_se=float(np.std(boot,ddof=1)),mesh_spread=abs(half-pt[0])))
    wc(output/"restrained_windows.csv",allrows)
    valid=[r for r in fits if r["minima_interior"] and r["L"]>=6]
    ls={r["L"] for r in valid}
    if {6,8}<=ls and len(valid)==4:
        betac=np.mean([r["beta"] for r in valid if r["L"]==8])
        low=min(r["beta"]-2*r["conditional_se"]-r["mesh_spread"] for r in valid)
        hi=max(r["beta"]+2*r["conditional_se"]+r["mesh_spread"] for r in valid)
        method="restrained equal heights, larger-volume mean and finite-size/history envelope"
    else:
        betac=res["midpoint"];low,hi=res["envelope"];method="directional bracket; restrained minima unresolved"
    dump(output/"coexistence.json",dict(beta_ref=beta,k=6,window_lo=lo,window_hi=max(t),mid=mid,
         fits=fits,beta=betac,interval=[low,hi],method=method))
    dump(output/"candidate_final.json",candidates(dict(lower=low,center=betac,upper=hi)))
    print(method,betac,low,hi)
if __name__=="__main__":main()
