"""Match core start histories and resolve suppressed exterior Polyakov correlators by surface free energies."""
import concurrent.futures
import json
import math
import os
from pathlib import Path
import subprocess
import numpy as np
from scipy.special import expit
from scipy.optimize import brentq
from model_m_stage1b_pilot_transition import output,summary,wc,dump
from model_m_stage1b_pilot_observables import potential,models

def main():
    scratch=Path("_scratch/s11c/model-m-stage1b-cont").resolve();tools=Path(__file__).parent
    surf=scratch/"dual-surface";mc=scratch/"mc-slab"
    subprocess.run(["g++","-O3","-march=native","-std=c++17",str(tools/"model_m_stage1b_pilot_surface.cpp"),"-o",str(surf)],check=True)
    tr=json.loads((output/"transition.json").read_text());lo=tr["hybrid_beta_out"];hi=tr["hybrid_beta_in"]
    configs=[];args=[]
    for l,w in [(10,24),(8,24),(6,16)]:
        for kind,H in [("exterior",6),("confined",0)]:
            for rev in [0,1]:
                name=f"surface-{l}-{w}-{kind}-{rev}";seed=215903+l*2003+w+rev+int(H)*47
                args.append([str(surf),str(l),str(w),str(lo),str(hi if H else lo),str(H),str(rev),str(seed),str(output/(name+".bin"))])
                configs.append(dict(name=name,L=l,W=w,kind=kind,reverse=rev,seed=seed))
        for hot in [0,1]:
            name=f"longprobe-{l}-{w}-{hot}";folder=output/name;folder.mkdir(exist_ok=False)
            seed=227783+l*263+w+hot
            args.append([str(mc),"slab",str(folder),str(l),str(w),str(hot),str(seed),"1600","160","4",str(lo),str(hi),"6","0"])
    dump(output/"surface_chains.json",configs)
    with concurrent.futures.ThreadPoolExecutor(max_workers=min(8,len(os.sched_getaffinity(0)))) as pool:
        list(pool.map(lambda v:subprocess.run(v,check=True).returncode,args))
    free=[];steps=[];sizes=[];cores=[]
    for l,w in [(6,16),(8,24),(10,24)]:
        for kind in ["confined","exterior"]:
            files=[output/f"surface-{l}-{w}-{kind}-{j}.bin" for j in [0,1]]
            row=[np.fromfile(f).reshape(-1,2) for f in files]; ds=[];es=[];df=[];dr=[]
            for k in range(l*(l//2)):
                up=row[0][row[0][:,0]==k,1];down=row[1][row[1][:,0]==k,1]
                def difference(d):return expit(up+d).mean()-expit(down-d).mean()
                d=brentq(difference,-12,12)
                pu=expit(up+d);pd=expit(down-d)
                derivative=np.mean(pu*(1-pu)+pd*(1-pd))
                se=math.hypot(summary(pu)["se"],summary(pd)["se"])/derivative
                forward=-np.log(np.exp(up).mean());reverse=np.log(np.exp(down).mean())
                ds.append(d);es.append(se);df.append(forward);dr.append(reverse)
                steps.append(dict(L=l,W=w,zone=kind,area=k,free_step=d,se=se,forward=forward,reverse=reverse))
                if (k+1)%l==0:
                    r=(k+1)//l
                    # Step estimates share one history. Sum SE provides a conservative covariance allowance.
                    free.append(dict(L=l,W=w,zone=kind,R=r,V=sum(ds)/l,conservative_se=sum(es)/l,
                                     forward_only=sum(df)/l,reverse_only=sum(dr)/l))
            if len(ds)==l*(l//2):
                last=np.asarray(ds)[l:];unc=np.asarray(es)[l:]
                sizes.append(dict(L=l,W=w,zone=kind,endpoint_slope=np.mean(last),se_bound=np.mean(unc),
                           forward_reverse_spread=abs(np.mean(df[l:])-np.mean(dr[l:]))))
        for hot in [0,1]:
            raw=np.fromfile(output/f"longprobe-{l}-{w}-{hot}"/"series.bin").reshape(160,w,2+4*(l//2))
            m=np.minimum(np.arange(w),w-np.arange(w))<=1;vals=raw[:,m,:].mean(axis=1)[:,2::4]
            v,se,good,stats=potential(vals,l)
            fit=models(vals,l)
            cores.append(dict(L=l,W=w,hot=hot,V=[float(vv) if ok else None for vv,ok in zip(v,good)],
                              se=[float(e) if ok else None for e,ok in zip(se,good)],fits=fit,
                              split_correlation=[s["split"] for s in stats],tau=[s["tau"] for s in stats]))
    wc(output/"surface_increments.csv",steps);wc(output/"exterior_string.csv",free)
    dump(output/"static_refinement.json",dict(surface_slopes=sizes,long_core=cores))
    print("strips",len(configs),"free energy increments",len(steps),"matched starts",len(cores))
if __name__=="__main__":main()
