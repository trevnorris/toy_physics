"""Group quenched estimates by independent history and retain all single-configuration diagnostics."""
import json
import math
from pathlib import Path
import numpy as np
from model_m_stage1b_pilot_transition import output,wc,dump

def group_statistics(records,key):
    by={}
    for row in records:by.setdefault(row["_start"],[]).append(np.asarray(row[key]))
    means=np.array([np.mean(rr,axis=0) for rr in by.values()])
    se=np.std(means,axis=0,ddof=1)/np.sqrt(len(means))
    return np.mean(means,axis=0),se
def main():
    rows=[];scans=[]
    for f in sorted((output/"singular").glob("*.json")):
        for row in json.loads(f.read_text()):
            cfg=Path(row["file"])
            start=int(cfg.parent.name.split("-")[-1]) if row["mode"]=="profile" else int(cfg.stem.split("-")[-2])
            row["_start"]=start
            (rows if row["mode"]=="profile" else scans).append(row)
    if len(rows)!=36:raise ValueError("incomplete profile grid")
    profile=[];summary=[];scan=[]
    metrics=["sigma","sigma_second","v_left_weight","v_right_weight","u_left_weight","u_right_weight",
             "v_left_chirality","v_right_chirality","u_left_chirality","u_right_chirality","mid_layer","peak_pair","exterior"]
    for r in rows:
        density=r["v_density"];r.update(mid_layer=density[0],peak_pair=(density[3]+density[-3])/2,
          exterior=density[8],sigma_second=r["singular_values"][1])
    for kind in ["slab","conf","coul"]:
        for m in [.1,.2,.4]:
            rr=[r for r in rows if r["kind"]==kind and r["m"]==m]
            if len(rr)!=4:raise ValueError("profile snapshots")
            rec=dict(kind=kind,m1=m,configs=len(rr),independent_starts=2)
            for key in metrics:
                mu,se=group_statistics(rr,key);rec[key]=float(mu);rec[key+"_se"]=float(se)
            summary.append(rec)
            for key in ["v_density","u_density"]:
                mu,se=group_statistics(rr,key)
                for w in range(len(mu)):profile.append(dict(kind=kind,m1=m,vector=key[0],w=w,mean=mu[w],se=se[w]))
    minimum=[]
    for kind in ["conf","coul"]:
        for l in [4,6]:
            vals=[]
            for m in sorted(set(r["m"] for r in scans if r["kind"]==kind and r["L"]==l),reverse=True):
                rr=[r for r in scans if r["kind"]==kind and r["L"]==l and r["m"]==m]
                if len(rr)!=4:raise ValueError("scan snapshots")
                mu,se=group_statistics(rr,"sigma")
                rec=dict(kind=kind,L=l,m=m,sigma=float(mu),se=float(se),max_residual=max(r["residual"] for r in rr))
                vals.append(rec);scan.append(rec)
            local=next((i for i in range(1,len(vals)-1) if vals[i-1]["sigma"]>vals[i]["sigma"]<vals[i+1]["sigma"]),None)
            best=min(vals,key=lambda r:r["sigma"])
            # 1-Lipschitz lower envelope on the [-.2,.2] interval from the observed endpoint samples.
            selected=[r for r in vals if abs(r["m"])<=.200001]
            primary=min(r["sigma"]-2*r["se"] for r in selected)-.1
            minimum.append(dict(kind=kind,L=l,lowest_sample=best,first_interior_minimum=vals[local] if local is not None else None,
                primary_empirical_lower_envelope=primary))
    wc(output/"quenched_profiles.csv",profile);wc(output/"quenched_metrics.csv",summary);wc(output/"mass_scan.csv",scan)
    dump(output/"fermion_summary.json",dict(profile_solves=len(rows),constant_mass_solves=len(scans),profiles=summary,
             minima=minimum,max_residual=max(r["residual"] for r in rows+scans),
             max_adjoint_defect=max(r["adjoint_error"] for r in rows+scans)))
    print("profile solves",len(rows),"mass scan solves",len(scans))
if __name__=="__main__":main()
