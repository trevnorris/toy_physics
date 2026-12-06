"""Analyze ordered/disordered starts and match saved homogeneous candidate rows."""
import csv
import gzip
import json
import math
from pathlib import Path
import numpy as np

data=Path("research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data")
output=data/"continuation"
def summary(a):
    a=np.asarray(a,dtype=float);n=len(a);mean=float(np.mean(a))
    centered=a-mean; variance=float(centered@centered/n)
    tau=.5
    if variance>0:
        ac=np.correlate(centered,centered,mode="full")[n-1:]/(variance*n)
        for i in range(1,n//2-1,2):
            term=ac[i]+ac[i+1]
            if term<=0:break
            tau+=float(term)
    size=max(1,min(n//4,math.ceil(2*tau)))
    batches=a[:n//size*size].reshape(-1,size).mean(axis=1)
    se=max(float(np.std(batches,ddof=1)/math.sqrt(len(batches))),math.sqrt(2*tau*variance/n))
    return dict(mean=mean,se=se,tau=tau,block=size,n=n,split=float(np.mean(a[n//2:])-np.mean(a[:n//2])))
def dump(path,obj):path.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")
def wc(path,rows):
    with path.open("w") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def candidates(points):
    with (data/"homogeneous_screen.csv").open() as f:screen=list(csv.DictReader(f))
    with gzip.open(data/"matched_conditions.csv.gz","rt") as f: matched=list(csv.DictReader(f))
    out=[]
    for name,beta in points.items():
        for sector in ["A_one_loop","B_flat_large_N_diff"]:
            viable=[];ordered=[];margins=[];max_in=0
            for row in matched:
                s=screen[int(row["screen_row"])-1]
                if s["sector"]!=sector:continue
                inn=float(s["beta_z_in"])+float(s["beta_psi_in"])
                ext=float(s["beta_z_out"])+float(s["beta_psi_out"])
                if row["bare_first_positive"]=="True" and ext<beta:max_in=max(max_in,inn)
                if not ext<beta<inn:continue
                ordered.append(int(s["N"]))
                if row["bare_first_positive"]!="True":continue
                viable.append((int(s["N"]),s,row));margins.append(inn-beta)
            example=None
            if viable:
                n,s,m=min(viable,key=lambda a:(a[0],float(a[1]["m0"])!=0,
                    float(a[1]["m1"])==.4,float(a[1]["gtheta"]),float(a[2]["epsilon_target"])))
                example=dict(N=n,scalar_in=s["in_parameter"],scalar_out=s["out_parameter"],
                    m1=s["m1"],m0=s["m0"],gtheta=s["gtheta"],cutoff=s["cutoff"],
                    epsilon_target=m["epsilon_target"],first_bare=m["first_bare"],
                    beta_in=float(s["beta_z_in"])+float(s["beta_psi_in"]),
                    beta_out=float(s["beta_z_out"])+float(s["beta_psi_out"]))
            out.append(dict(estimate=name,beta=beta,sector=sector,N_min_cross=min(ordered,default=None),
               N_min_positive_A0=min((v[0] for v in viable),default=None),count_A0_positive=len(viable),
               maximum_in_positive_A0=max_in,example=example))
    return out
def main():
    rows=[];brackets=[]
    for c in json.loads((output/"hom-chains.json").read_text()):
        x=np.fromfile(output/c["tag"]/"series.bin").reshape(-1,2); branch=[]
        for beta in np.unique(x[:,0]):
            a=x[x[:,0]==beta,1];s=summary(a);k=s["block"];ns=len(a)//k
            parts=a[:ns*k].reshape(ns,k)
            jack=np.array([np.var(np.delete(parts,i,axis=0))*10*c["L"]**5 for i in range(ns)])
            row=dict(L=c["L"],hot=c["hot"],beta=beta,**s,chi=10*c["L"]**5*np.var(a),
                     chi_se=float(np.std(jack)*math.sqrt(ns-1)))
            rows.append(row);branch.append(row)
        # Largest absolute adjacent jump; no division by spacings in a nonuniform scan.
        jump=max(zip(branch,branch[1:]),key=lambda ab:ab[1]["mean"]-ab[0]["mean"])
        brackets.append(dict(L=c["L"],hot=c["hot"],low=jump[0]["beta"],high=jump[1]["beta"],
                 jump=jump[1]["mean"]-jump[0]["mean"],jump_se=math.hypot(jump[1]["se"],jump[0]["se"])))
    large=[r for r in brackets if r["L"]>=6]
    low=min(r["low"] for r in large);high=max(r["high"] for r in large)
    # Hybrid controls deliberately clear the whole measured hysteresis interval.
    result=dict(directional_jumps=brackets,envelope=[low,high],midpoint=(low+high)/2,
          hybrid_beta_out=round(low-.25,2),hybrid_beta_in=round(high+.45,2))
    wc(output/"homogeneous.csv",rows);dump(output/"transition.json",result)
    dump(output/"candidate_directional.json",candidates(dict(lower=low,midpoint=(low+high)/2,upper=high)))
    print(result)
if __name__=="__main__":main()
