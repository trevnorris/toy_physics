"""Independent cross-engine comparison, stencils, saved-table thresholds and finite-size diagnostics."""
import csv
import gzip
import numpy as np
from m1c_common import DATA,OLD,save,load
from m1c_static import write_csv
def main():
    with (DATA/"green_sympy.csv").open() as f:a=np.loadtxt(f,delimiter=",",skiprows=1)
    with (DATA/"green_wolfram.csv").open() as f:b=np.loadtxt(f,delimiter=",",skiprows=1)
    if a.shape!=b.shape or not np.array_equal(a[:,:5],b[:,:5]):raise RuntimeError("CAS geometry mismatch")
    diff=np.max(abs(a[:,5:]-b[:,5:]),axis=0)
    if max(diff)>1e-12:raise RuntimeError("dual CAS table disagreement")
    wl=load(DATA/"wolfram.json");sy=load(DATA/"sympy.json")
    if not wl["ok"] or wl["kernelMessages"] or not all(wl["geometricCharacterProof"]):raise RuntimeError("Wolfram")
    # Derive independent affine forms from the two ends of the archived matched grid.
    with (OLD/"homogeneous_screen.csv").open() as f:raw=list(csv.DictReader(f))
    with gzip.open(OLD/"matched_conditions.csv.gz","rt") as f:
        matches={}
        for r in csv.DictReader(f):matches.setdefault(int(r["screen_row"]),[]).append(r)
    grid={}
    for i,r in enumerate(raw,1):
        key=(r["sector"],r["m1"],r["cutoff"],r["gtheta"],r["in_parameter"],r["out_parameter"],r["lambda_z"])
        if float(r["m0"])!=0 or float(r["m1"]) not in (.1,.2):continue
        nr=int(r["N"]);mr=matches[i]
        grid.setdefault(key,{})[nr]=np.array([float(r["beta_z_in"])+float(r["beta_psi_in"]),
            float(r["beta_z_out"])+float(r["beta_psi_out"]),float(mr[0]["first_bare"]),
            float(r["delta_epsilon"]),float(r["delta_kappa2"])])
    result=load(DATA/"flavor.json");checks=0;expand=[];explain=[]
    for r in result["rows"]:
        if r["cutoff"]!="5" or float(r["gtheta"])!=.001:continue
        configs=[(k,g) for k,g in grid.items() if k[:4]==(r["sector"],r["u"],r["cutoff"],r["gtheta"])]
        bnd=0.;found=None
        for key,g in configs:
            lo,hi=min(g),max(g);slope=(g[hi]-g[lo])/(hi-lo);base=g[lo]-lo*slope
            for n,tab in g.items():
                if np.max(abs(base+n*slope-tab))>5e-9:raise RuntimeError("affine map disagrees with saved rows")
            # Strict OUT and A0 inequalities can cap N before the IN threshold.
            uppers=[]
            if slope[1]>0:uppers.append((r["critical"]-r["bare"]-base[1])/slope[1])
            if slope[2]<0:uppers.append(-base[2]/slope[2])
            upper=min(uppers,default=np.inf)
            upper_in=(r["bare"]+base[0]+upper*slope[0]) if np.isfinite(upper) else 1e100
            if upper>0:bnd=max(bnd,upper_in)
            # Directly verify all positive integers through the first crossing or the allowed ceiling.
            first=max(1,int(np.floor((r["critical"]-r["bare"]-base[0])/slope[0]))+1)
            if slope[2]>0:first=max(first,int(np.floor(-base[2]/slope[2]))+1)
            for n in (first-1,first,first+1):
                yy=base+n*slope
                if n>0 and yy[2]>0 and r["bare"]+yy[1]<r["critical"]<r["bare"]+yy[0]:
                    found=n if found is None else min(found,n)
        if found!=r["integer"]:raise RuntimeError("integer lookup disagreement")
        checks+=1
        if found:
            for eps in result["epsilon_targets"]:
                expand.append(dict(sector=r["sector"],u=r["u"],beta_bare=r["bare"],critical=r["critical"],
                     eps=eps,N=found,delta_epsilon=r["delta_eps"],delta_kappa2=r["delta_kappa2"],A0=r["A0"],
                     B0=eps-r["delta_eps"],matched_kappa2=r["A0"]+(eps-r["delta_eps"])/4+r["delta_kappa2"]))
        explain.append(dict(sector=r["sector"],u=r["u"],bare=r["bare"],critical=r["critical"],
                        feasible=found is not None,max_beta_in_under_other_constraints=None if bnd>=1e99 else bnd))
    write_csv(DATA/"matching_epsilon.csv",expand);write_csv(DATA/"flavor_ceiling.csv",explain)
    save(DATA/"cas_comparison.json",dict(rows=len(a),max_G3=float(diff[0]),max_G4=float(diff[1]),
                checked_flavor_summaries=checks,reference_sizes=[12,16],wolfram_messages=wl["kernelMessages"]))
if __name__=="__main__":main()
