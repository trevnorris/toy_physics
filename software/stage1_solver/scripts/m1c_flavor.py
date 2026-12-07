"""Strict intersections of affine response and matching bounds from sealed homogeneous rows."""
import csv
from fractions import Fraction as F
import gzip
import itertools
from m1c_common import OLD,DATA,save
def main():
    with (OLD/"homogeneous_screen.csv").open() as f: rows=list(csv.DictReader(f))
    match={}
    with gzip.open(OLD/"matched_conditions.csv.gz","rt") as f:
        for r in csv.DictReader(f):
            match.setdefault(int(r["screen_row"]),[]).append((r["epsilon_target"],r["kappa2_target"],r["first_bare"]))
    groups={}
    for i,r in enumerate(rows,1):
        if F(r["m0"]) or F(r["m1"]) not in (F("0.1"),F("0.2")):continue
        key=tuple(r[k] for k in ("sector","m1","cutoff","gtheta","in_parameter","out_parameter","lambda_z"))
        groups.setdefault(key,{})[int(r["N"])]=(r,match[i])
    def affine(v,w,x,y):
        slope=(w-v)/(y-x)
        return v-x*slope,slope
    keys=("sector","u","cutoff","gtheta","inside","outside","lambda")
    allrows=[];best={}
    for key,grp in groups.items():
        x,y=min(grp),max(grp);a,matched=grp[x];b,_=grp[y]
        psi_i,psi_o=F(a["beta_psi_in"]),F(a["beta_psi_out"])
        zi,zo=F(a["beta_z_in"])/x,F(a["beta_z_out"])/x
        e0,e1=affine(F(a["delta_epsilon"]),F(b["delta_epsilon"]),x,y)
        k0,k1=affine(F(a["delta_kappa2"]),F(b["delta_kappa2"]),x,y)
        for eps,kappa,A in matched:
            # Targets kappa^2=1+eps/4 exactly; independently check the recorded floating-point match.
            c0=1-k0+e0/4;c1=-k1+e1/4
            if abs(float(c0+x*c1)-float(A))>1e-8:raise ValueError("archived matching")
            if abs(float(kappa)-1-float(eps)/4)>1e-12:raise ValueError("target")
        for base,critical in itertools.product(map(F,["0",".30",".45",".60"]),map(F,[".7455",".747",".7478"])):
            lo=F(0);hi=None;feasible=True
            for c,s in [(base+psi_i-critical,zi),(critical-base-psi_o,-zo),(c0,c1)]:
                if s>0:lo=max(lo,-c/s)
                elif s<0:hi=-c/s if hi is None else min(hi,-c/s)
                elif c<=0:feasible=False
            if hi is not None and hi<=lo:feasible=False
            n=int(lo//1+1) if feasible else None
            if n is not None and hi is not None and n>=hi:n=None
            allowed=lambda t:feasible and lo<t and (hi is None or t<hi)
            actual=next((t for t in sorted(grp) if allowed(t)),None)
            nominal=next((t for t in [4,16,64,100,256,512] if allowed(t)),None)
            row=dict(zip(keys,key));row.update(bare=float(base),critical=float(critical),infimum=float(lo) if feasible else None,
                upper=float(hi) if hi is not None else None,integer=n,saved_grid=actual,nominal_grid=nominal,
                integer_extrapolated=n is not None and n>y,delta_eps=float(e0+n*e1) if n else None,
                delta_kappa2=float(k0+n*k1) if n else None,A0=float(c0+n*c1) if n else None,
                beta_in=float(base+psi_i+n*zi) if n else None,beta_out=float(base+psi_o+n*zo) if n else None,
                delta_eps_at_infimum=float(e0+lo*e1) if feasible else None,
                delta_kappa_at_infimum=float(k0+lo*k1) if feasible else None)
            allrows.append(row)
            grpkey=(*key[:4],float(base),float(critical));best.setdefault(grpkey,[]).append(row)
    with (DATA/"flavor_all.csv").open("w") as f:
        w=csv.DictWriter(f,fieldnames=allrows[0]);w.writeheader();w.writerows(allrows)
    summaries=[]
    for group,subset in best.items():
        valid=[r for r in subset if r["integer"] is not None];feas=[r for r in subset if r["infimum"] is not None]
        if valid: record=min(valid,key=lambda r:(r["integer"],r["infimum"],-r["A0"])).copy()
        else:record=subset[0].copy()
        record["infimum"]=min((r["infimum"] for r in feas),default=None)
        for fld in ("saved_grid","nominal_grid"):record[fld]=min((r[fld] for r in subset if r[fld] is not None),default=None)
        summaries.append(record)
    save(DATA/"flavor.json",dict(rows=summaries,epsilon_targets=[float(v[0]) for v in matched],
        saved_grid=sorted(grp),original_rows=len(rows),filter_rows=len(allrows)))
if __name__=="__main__":main()
