"""Extend the restrained equal-height measurement with finer windows and longer histories."""
import concurrent.futures
import json
import os
from pathlib import Path
import subprocess
import numpy as np
from model_m_stage1b_pilot_transition import output,summary,candidates,wc,dump
from model_m_stage1b_pilot_coexist import construction

def main():
    previous=json.loads((output/"coexistence.json").read_text());lo=previous["window_lo"];hi=previous["window_hi"]
    ref=previous["beta"];mid=previous["mid"]
    scratch=Path("_scratch/s11c/model-m-stage1b-cont").resolve();tools=Path(__file__).parent
    lib=scratch/"librestrained.so";exe=scratch/"refined"
    opts=["g++","-std=c++17","-O3","-march=native"]
    subprocess.run(opts+["-shared","-fPIC",str(tools/"model_m_stage1b_pilot_umbrella.cpp"),"-o",str(lib)],check=True)
    subprocess.run(opts+[str(tools/"model_m_stage1b_pilot_refine.cpp"),str(lib),"-o",str(exe)],check=True)
    params=[(l,h) for l in [8,6,4] for h in [0,1]]
    def run(args):
        l,h=args
        subprocess.run([str(exe),str(l),str(h),str(ref),str(lo),str(hi),str(514995+l*37+h),
                        str(output/f"long-{l}-{h}.bin")],check=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=min(6,len(os.sched_getaffinity(0)))) as pool:
        list(pool.map(run,params))
    rows=[];fits=[]
    for l,h in params:
        ar=np.fromfile(output/f"long-{l}-{h}.bin").reshape(-1,2);t=np.unique(ar[:,0]);p=[];errors=[]
        for target in t:
            s=summary(ar[ar[:,0]==target,1]);p.append(s["mean"]);errors.append(s["se"])
            rows.append(dict(L=l,hot=h,target=target,**s))
        p=np.asarray(p);fit=construction(t,p,mid,ref,6);rng=np.random.default_rng(754+l+h)
        samples=[construction(t,p+rng.normal(size=len(t))*errors,mid,ref,6)[0] for _ in range(400)]
        coarse=construction(t[::2],p[::2],mid,ref,6)[0]
        fits.append(dict(L=l,hot=h,beta=fit[0],minima_interior=fit[3],phase_low=fit[1],phase_high=fit[2],
          barrier_per_plaquette=fit[4],se=float(np.std(samples,ddof=1)),mesh=abs(coarse-fit[0])))
    keep=[r for r in fits if r["L"]>=6]
    if not all(r["minima_interior"] for r in keep):raise ValueError("refined phase minimum at edge")
    center=float(np.mean([r["beta"] for r in keep if r["L"]==8]))
    lo=min(r["beta"]-2*r["se"]-r["mesh"] for r in keep);hi=max(r["beta"]+2*r["se"]+r["mesh"] for r in keep)
    wc(output/"long_windows.csv",rows);dump(output/"coexistence_refined.json",dict(beta=center,interval=[lo,hi],fits=fits,
        beta_ref=ref,window_min=float(t[0]),window_max=float(t[-1]),early_to_long=abs(center-ref)))
    dump(output/"candidate_refined.json",candidates(dict(lower=lo,center=center,upper=hi)))
    print("refined coexistence",center,lo,hi)
if __name__=="__main__":main()
