"""Combine independent cold starts with explicit branch, mode, width and control comparisons."""
import numpy as np
from scipy.optimize import minimize_scalar
from m1c_common import DATA,ensembles,load,save
from m1c_static import write_csv
def meanse(y):
    y=np.asarray(y)
    return float(y.mean()),float(y.std(ddof=1)/np.sqrt(len(y)))
def main():
    cal=[];points=[];levels=[];metrics=[];profiles=[]
    for c in ensembles():
        p=DATA/c["name"]
        if c["kind"]=="static":continue
        z=load(p/"sector.json")["zero"]
        if not z:raise RuntimeError("primary fermion winding")
        a=load(p/f"links-{c['samples']}.audit.json")
        if c["kind"]=="cal":
            layers=np.asarray(a["layer"])
            u=(.6*layers[:,0].mean()+.4*layers[:,1].mean())**.25
            scan=[load(f) for f in sorted(p.glob("comp-m*.json"))]
            for row in scan:points.append(dict(name=c["name"],L=c["ls"],beta=c["hi"],rep=c["rep"],m=row["m"],**row["modes"][0]))
            for branch,left,right in [(1,-1.25,.21),(2,-2.81,-1.25)]:
                branchrows=sorted((r for r in scan if left<=r["m"]<=right),key=lambda r:r["m"])
                i=min(range(len(branchrows)),key=lambda j:branchrows[j]["modes"][0]["sigma"])
                v=branchrows[i];grid=None;fit=None
                if 0<i<len(branchrows)-1:
                    xs=np.array([r["m"] for r in branchrows[i-1:i+2]])
                    grid=float(np.max(np.diff(xs)))
                    ys=[r["modes"][0]["sigma"]**2 for r in branchrows[i-1:i+2]]
                    a2,b2,_=np.polyfit(xs,ys,2);vertex=-b2/(2*a2)
                    if a2>0 and xs[0]<=vertex<=xs[-1]:fit=float(vertex)
                cal.append(dict(name=c["name"],L=c["ls"],beta=c["hi"],rep=c["rep"],branch=branch,gridmin=v["m"],
                    sigma=v["modes"][0]["sigma"],spacing=grid,vertex=fit,tadpole=-5*(1-u)-2*u*(branch-1),u0=u))
        else:
            mf={r["m"]:r for r in load(p/"meanfield.json")}
            for m,control in mf.items():
                nums={}
                for kind in ("comp","raw"):
                    row=load(p/f"{kind}-m{m:.3f}.json")
                    for i,mode in enumerate(row["modes"]):
                        nums[f"{kind}{i}"]=mode["sigma"]
                        levels.append(dict(name=c["name"],beta=c["hi"],H=c["h"],rep=c["rep"],m=m,kind=kind,
                                    mode=i,sigma=mode["sigma"],residual=mode["residual"],adjoint=row["adjoint"]))
                        for vec in ("v","u"):
                            v=mode[vec]
                            profiles.append(dict(name=c["name"],H=c["h"],beta=c["hi"],m=m,rep=c["rep"],kind=kind,
                                             mode=i,vector=vec,**v))
                            if i==0 and kind=="comp":
                                for f in ("exterior","peak_over_center","window_over_center"):nums[vec+"_"+f]=v[f]
                                nums[vec+"_left"],nums[vec+"_right"]=v["chirality"]
                                nums[vec+"_center"]=v["p"][0]
                                idx=np.arange(c["lw"]);coord=(idx+c["lw"]//2)%c["lw"]-c["lw"]//2
                                for side,sgn in (("left",-1),("right",1)):
                                    window=abs(coord-sgn*c["h"]//2)<=1
                                    dens=np.asarray(v["p"])[window]
                                    nums[vec+"_"+side+"_peak_over_center"]=float(dens.max()/v["p"][0])
                                    nums[vec+"_"+side+"_window_weight"]=float(dens.sum())
                nums["ratio"]=nums["comp1"]/nums["comp0"]
                nums["MF_p0"]=control["p0"]["sigma"];nums["MF_min"]=control["minimum"]["sigma"]
                nums["MF_window"]=control["minimum"]["v"]["window_over_center"]
                metrics.append(dict(name=c["name"],H=c["h"],beta=c["hi"],m=m,rep=c["rep"],**nums))
    summary=[]
    for h,b,m in sorted(set((r["H"],r["beta"],r["m"]) for r in metrics)):
        ss=[r for r in metrics if (r["H"],r["beta"],r["m"])==(h,b,m)]
        rec=dict(H=h,beta=b,m=m,n=len(ss))
        for k in ss[0]:
            if k not in ("name","H","beta","m","rep"):rec[k],rec[k+"_se"]=meanse([r[k] for r in ss])
        summary.append(rec)
    width=[]
    for m in sorted({r["m"] for r in metrics}):
        rows=sorted((r for r in summary if r["m"]==m and r["beta"]==1.27),key=lambda r:r["H"])
        h=np.array([r["H"] for r in rows]);gap=np.array([r["comp0"] for r in rows])
        se=np.array([r["comp0_se"] for r in rows]);weight=se**-2
        def evaluate(inv):
            e=np.exp(-(h-h[0])*inv);amp=(weight*gap*e).sum()/(weight*e**2).sum()
            return float((weight*(gap-amp*e)**2).sum()),float(amp)
        f=minimize_scalar(lambda x:evaluate(x)[0],bounds=(0,5),method="bounded")
        inv=f.x if f.fun<evaluate(0)[0] else 0.
        ch,amp=evaluate(inv)
        width.append(dict(m=m,xi=1/inv if inv else None,A=amp*np.exp(h[0]*inv),chi2_exp=ch,dof_exp=1,
                       floor=evaluate(0)[1],chi2_floor=evaluate(0)[0],dof_floor=2,delta_chi2=evaluate(0)[0]-ch))
    write_csv(DATA/"mass_calibration.csv",cal);write_csv(DATA/"mass_points.csv",points)
    write_csv(DATA/"levels.csv",levels);write_csv(DATA/"wall_metrics.csv",metrics)
    write_csv(DATA/"wall_summary.csv",summary);write_csv(DATA/"width_fits.csv",width)
    save(DATA/"mode_profiles.json",profiles)
    grouped={}
    for r in profiles:
        key=tuple(r[k] for k in ("H","beta","m","kind","mode","vector"))
        grouped.setdefault(key,[]).append(r)
    bylayer=[]
    for key,rr in grouped.items():
        for w in range(len(rr[0]["p"])):
            prob,err=meanse([r["p"][w] for r in rr])
            chir,ce=meanse([r["chi_density"][w] for r in rr])
            bylayer.append(dict(zip(("H","beta","m","kind","mode","vector"),key),
                       w=w,p=prob,p_se=err,chi_density=chir,chi_density_se=ce,n=len(rr)))
    write_csv(DATA/"layer_modes.csv",bylayer)
if __name__=="__main__":main()
