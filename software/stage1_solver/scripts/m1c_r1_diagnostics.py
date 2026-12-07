"""Post-process frozen line histories, singular profiles and links. No sampling or spectral solves."""
import csv
from collections import defaultdict
import numpy as np
from scipy.special import ive
from m1c_common import DATA, ensembles, load, save, vectors
from m1c_static import correlations, correlated_fit, models, stat, write_csv

OUT = DATA / "round1_revision"
SIDES = ("left", "right")
GATE = 0.05

def records(name):
    with (DATA/name).open() as handle:
        return list(csv.DictReader(handle))

def static_analysis(saved):
    archive = {(r["name"], r["cut"], r["shrink"]):r["fits"] for r in saved}
    results = []
    for c in ensembles():
        H, L, beta = c["h"], c["ls"], c["hi"]
        if c["kind"]!="static" or c["lw"]!=16 or c["winding"] or H not in (0,2,3) or beta==.45 or (H==0 and beta!=1.27):
            continue
        n, lt = c["samples"], c["lt"]
        lines = np.memmap(DATA/c["name"]/"lines.bin", dtype="<c16", mode="r", shape=(n,2,L,L,L,2))
        history = correlations(lines[:,0],L)
        stats = [stat(x) for x in history.T]
        mean = history.mean(axis=0)
        se = np.array([x["se"] for x in stats])
        X, masses, radii = models(L,16)
        cuts = [(2,False,"R2"),(max(2,H),False,"RH")]
        if H:
            cuts.append((H,True,"strict"))
        if H in (0,3):
            cuts.extend([(3,True,None),(4,False,None)])
        if H==2 and beta==1.6:
            cuts.extend([(2.5,False,None),(3,False,None),(3.5,False,None),(4,False,None)])
        unique = {}
        for lower, strict, source in cuts:
            unique.setdefault((lower,strict),[])
            if source:
                unique[lower,strict].append(source)
        for (lower,strict), sources in unique.items():
            keep = (mean>3*se) & ((radii>lower) if strict else (radii>=lower))
            ix = np.flatnonzero(keep)
            block = min(n//8,max(2,max(stats[j]["block"] for j in ix)))
            blocks = history[:n//block*block,ix].reshape(-1,block,len(ix)).mean(axis=1)
            corr = np.corrcoef(blocks,rowvar=False)
            v = -np.log(mean[ix])/lt
            err = se[ix]/(lt*mean[ix])
            shape = np.corrcoef(X[0,ix],X[len(masses),ix])[0,1]
            for shrink in (.15,.35,.65):
                cov = ((1-shrink)*corr+shrink*np.eye(len(ix)))*np.outer(err,err)
                fits = correlated_fit(v,cov,X[:,ix],masses,True)
                for source in sources:
                    old = archive[c["name"],source,shrink]
                    for model,fit in fits.items():
                        if abs(fit["chi2"]-old[model]["chi2"])>1e-6:
                            raise RuntimeError("Saved fit disagreement")
                g,y = fits["G3"],fits["Yukawa"]
                pull = v-(g["offset"]+g["coefficient"]*X[0,ix])
                path = np.array([yj==0 or (xj==L//2 and zj==0) or (xj==yj==L//2)
                                 for xj,yj,zj in vectors(L)])[ix]
                results.append(dict(name=c["name"],L=L,H=H,beta=beta,lower=lower,strict=strict,shrink=shrink,
                    n=len(ix),block=block,shape_r=shape,median_block_corr=np.median(corr[np.triu_indices(len(ix),1)]),
                    mean_offset=pull.mean(),mean_offset_in_SE=np.mean(pull/err),offset_path=pull[path].mean(),
                    offset_off_path=pull[~path].mean(),fraction_above=np.mean(pull>0),
                    delta=fits["G4"]["chi2"]-g["chi2"],mass=y["mass"],lo=y["interval95"][0],hi=y["interval95"][1],
                    loo_min=y["loo_mass_range"][0],loo_max=y["loo_mass_range"][1],fits=fits))
    save(OUT/"static_models.json",results)
    write_csv(OUT/"cut_sensitivity.csv",[{k:v for k,v in r.items() if k!="fits"} for r in results])

def thickness(saved):
    out = []
    excess = {r["name"]:float(r["excess"]) for r in records("thickness.csv")}
    for beta in (1.27,1.60):
        for cut in ("R2","RH","strict"):
            for shrink in (.15,.35,.65):
                rows=sorted([r for r in saved if r["ls"]==12 and r["lw"]==16 and r["beta"]==beta and r["H"]>0
                      and r["name"].endswith("q0") and r["cut"]==cut and r["shrink"]==shrink],key=lambda r:r["H"])
                for omit in (0,2,3,4,6):
                    sub=[r for r in rows if r["H"]!=omit]
                    g=np.array([r["fits"]["G3"]["coefficient"] for r in sub])
                    err=np.array([r["fits"]["G3"]["se"] for r in sub])/g**2
                    h=np.array([r["H"] for r in sub])
                    for label,x in [("H",h),("excess",[excess[r["name"]] for r in sub])]:
                        A=np.column_stack([np.ones(len(sub)),x])/err[:,None]
                        slope=np.linalg.lstsq(A,1/(g*err),rcond=None)[0][1]
                        out.append(dict(beta=beta,cut=cut,shrink=shrink,omitted_H=omit,variable=label,slope=slope))
    write_csv(OUT/"thickness_sensitivity.csv",out)

def mode_analysis():
    profiles = load(DATA/"mode_profiles.json")
    levels = {(r["name"],float(r["m"]),r["kind"],int(r["mode"])):float(r["sigma"]) for r in records("levels.csv")}
    metrics = {(r["name"],float(r["m"])):r for r in records("wall_metrics.csv")}
    layers, faces, floors = [], [], []
    loopsets = {}
    for c in ensembles():
        if c["kind"]!="wall":continue
        name=c["name"]; folder=DATA/name
        full=np.memmap(folder/"links-64.bin","<c16",mode="r",shape=(24,8,8,8,8,5))
        twists=np.array(load(folder/"links-64.audit.json")["twist"][:4])
        # Transform full wrapping loops; this is identical to twisting each link.
        raw=np.stack([full[...,mu].prod(axis=4-mu).reshape(24,-1).mean(axis=1) for mu in range(4)],axis=1)
        comp=raw*np.exp(-1j*8*twists)
        core=2*np.minimum(np.arange(24),24-np.arange(24))<c["h"]
        if max(abs(np.angle(comp[core].mean(axis=0))))>1e-12:
            raise RuntimeError("Core phase mismatch")
        for kind,loops in (("raw",raw),("comp",comp)):
            loopsets[name,kind]=loops
            for w,wrapped in enumerate(loops):
                for mu,z in enumerate(wrapped):
                    layers.append(dict(name=name,kind=kind,w=w,mu=mu,real=z.real,imag=z.imag))
    positions=np.arange(-12,12)
    for rec in profiles:
        name,m,kind,k,vec=[rec[key] for key in ("name","m","kind","mode","vector")]
        base={key:rec[key] for key in ("name","H","beta","rep","m","kind","mode","vector")}
        p=np.array(rec["p"]); chi=np.array(rec["chi_density"])
        if abs(p.sum()-1)>1e-8:raise RuntimeError("Unnormalized mode")
        row=dict(base)
        for side,sign in zip(SIDES,(-1,1)):
            ix=positions[abs(positions-sign*rec["H"]//2)<=1]%24
            weight=p[ix].sum()
            row[side]=weight
            row[side+"_chi"]=chi[ix].sum()/weight if weight>=GATE else None
            if k==0 and kind=="comp" and abs(weight-float(metrics[name,m][vec+"_"+side+"_window_weight"]))>1e-11:
                raise RuntimeError("Disagreement with saved face occupation")
        row["dominant"]=max(SIDES,key=lambda s:row[s])
        row["single"]=min(row[s] for s in SIDES)<GATE<=max(row[s] for s in SIDES)
        faces.append(row)
        if k or vec!="v":continue
        # Own-field profile is primary. Cross-weighting gives the fixed-profile phase comparison.
        for gauge in ("raw","comp"):
            wrapped=p@loopsets[name,gauge]
            if min(abs(wrapped))<1e-12:raise RuntimeError("Undefined wrapped phase")
            angles=np.angle(wrapped)
            floor=np.linalg.norm(np.sin(angles/8))
            sigma=levels[name,m,gauge,0]
            floors.append(dict(**base,gauge=gauge,floor=floor,sigma=sigma,ratio=sigma/floor,
                               **{"phi_"+mu:angle for mu,angle in zip("txyz",angles)}))
    write_csv(OUT/"layer_holonomy.csv",layers)
    write_csv(OUT/"face_modes.csv",faces)
    write_csv(OUT/"leaflet_momenta.csv",floors)
    groups=defaultdict(list)
    for r in faces:
        for s in SIDES:
            key=(r["beta"],r["H"],r["m"],r["kind"],r["mode"],r["vector"],s)
            if r[s+"_chi"] is not None:groups[key].append(r[s+"_chi"])
            else:groups.setdefault(key,[])
    gated=[]
    for key,values in sorted(groups.items()):
        gated.append(dict(zip(("beta","H","m","kind","mode","vector","side"),key),
            n=len(values),mean=np.mean(values) if values else None,
            se=np.std(values,ddof=1)/np.sqrt(len(values)) if len(values)>1 else None))
    write_csv(OUT/"gated_chirality.csv",gated)
    pairs=defaultdict(dict)
    for r in faces:pairs[r["name"],r["m"],r["kind"]][r["mode"],r["vector"]]=r
    pairrows=[]
    for rr in pairs.values():
        a=rr[0,"v"];row={key:a[key] for key in ("name","H","beta","rep","m","kind")}
        for vec in ("v","u"):
            b,c=rr[0,vec],rr[1,vec]
            row.update({vec+"_single":b["single"],vec+"_wall0":b["dominant"],vec+"_wall1":c["dominant"],
                        vec+"_same":b["dominant"]==c["dominant"],vec+"_single1":c["single"]})
        pairrows.append(row)
    write_csv(OUT/"same_wall.csv",pairrows)
    summaries=[]
    for gauge in ("raw","comp"):
        for profile in ("comp","raw"):
            for m in sorted({r["m"] for r in floors}):
                for beta in (0,1.27,1.6):
                    sample=[r for r in floors if r["gauge"]==gauge and r["kind"]==profile and r["m"]==m and
                            (not beta or r["beta"]==beta)]
                    for H in (0,4,6,8):
                        sub=[r for r in sample if not H or r["H"]==H]
                        if not sub:continue
                        f=[r["floor"] for r in sub];sig=[r["sigma"] for r in sub]
                        summaries.append(dict(gauge=gauge,profile=profile,beta=beta,H=H,m=m,n=len(sub),
                            r=np.corrcoef(f,sig)[0,1],mean_floor=np.mean(f),mean_sigma=np.mean(sig),
                            mean_ratio=np.mean([r["ratio"] for r in sub]),ratio_of_means=np.mean(sig)/np.mean(f)))
    write_csv(OUT/"holonomy_summary.csv",summaries)

def disclosure():
    # Read integer witnesses already present in the frozen table; no new matching.
    grouped=defaultdict(list)
    for r in records("flavor_all.csv"):
        if float(r["critical"])!=.747:continue
        key=(r["sector"],float(r["u"]),int(r["cutoff"]),float(r["gtheta"]),float(r["bare"]))
        if r["integer"]:grouped[key].append(int(r["integer"]))
        else:grouped.setdefault(key,[])
    rows=[dict(zip(("candidate","u","cutoff","loop","bare"),key),N_min=min(vals) if vals else None)
          for key,vals in sorted(grouped.items())]
    write_csv(OUT/"saved_flavor_intervals.csv",rows)
    save(OUT/"strong_coupling_reference.json",{"beta":.45,"leading_slope":float(-np.log(ive(1,.45)/ive(0,.45)))})
if __name__=="__main__":
    saved=load(DATA/"static_fits.json")["rows"]
    static_analysis(saved)
    thickness(saved)
    mode_analysis()
    disclosure()
