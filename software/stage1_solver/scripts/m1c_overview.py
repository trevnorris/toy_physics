"""Assemble derived comparison and qualification tables from the guarded measurements."""
import csv
import numpy as np
from m1c_common import DATA,ensembles,load,save
from m1c_static import stat,write_csv
def csvrows(name):
    with (DATA/name).open() as f:return list(csv.DictReader(f))
def summarize():
    cases=ensembles();fits=load(DATA/"static_fits.json")["rows"]
    layers=csvrows("layer_plaquettes.csv");slopes=csvrows("exterior_potential.csv")
    table=[];phys=[];aud=[]
    for c in cases:
        p=DATA/c["name"];sector=load(p/"sector.json")
        for record in sector["checkpoints"]:
            a=load((p/record).with_suffix(".audit.json"))
            for plane,q in a["sectors"].items():
                aud.append(dict(name=c["name"],snapshot=record,plane=plane,n_planes=q["planes"],nonzero=q["nonzero"],
                       coherent_slices=len(q["coherent"]),persistent_candidate=bool(q["coherent"]),
                       max_plaquette_error=a["max_plaquette_change"],max_phase_error=a["max_phase"]))
        if c["kind"]!="static":continue
        rows=[r for r in layers if r["name"]==c["name"] and int(r["orientation"])==0]
        center=next(r for r in rows if int(r["w"])==0);ext=next(r for r in rows if int(r["w"])==c["lw"]//2)
        ff=[r for r in fits if r["name"]==c["name"] and r["shrink"]==.35]
        er=[r for r in slopes if r["name"]==c["name"] and int(r["R"])==3]
        phys.append(dict(name=c["name"],core=float(center["mean"]),core_se=float(center["se"]),ext=float(ext["mean"]),
                         ext_se=float(ext["se"]),core_split=float(center["split"]),core_tau=float(center["tau"]),
                         zero=sector["zero"],exterior_slope=float(er[0]["slope"]) if er else None,
                         slope_se=max(float(er[0]["slope_se_bound"]),float(er[0]["direction_spread"])/2,
                                      float(er[0]["layer_step_scatter"])) if er else None))
        for row in ff:
            f=row["fits"];others=[r["fits"] for r in fits if r["name"]==row["name"] and r["cut"]==row["cut"]]
            out=dict(name=c["name"],cut=row["cut"],primary=sector["zero"] and not c["winding"],n=f["G3"]["points"],
                     blocks=row["blocks"],block=row["block"],g3=f["G3"]["coefficient"],g3_se=f["G3"]["se"],
                     g4=f["G4"]["coefficient"],g4_se=f["G4"]["se"],sigma=f["string"]["coefficient"],
                     mass=f["Yukawa"]["mass"],lo68=f["Yukawa"]["interval68"][0],hi68=f["Yukawa"]["interval68"][1],
                     lo95=f["Yukawa"]["interval95"][0],hi95=f["Yukawa"]["interval95"][1])
            for model in f:
                for met in ["chi2","dof","chi2_dof","AIC","BIC","loo_conditional_pull_rms"]:out[model+"_"+met]=f[model][met]
            delta=[g["G4"]["chi2"]-g["G3"]["chi2"] for g in others]
            out["delta4minus3_low"],out["delta4minus3_high"]=min(delta),max(delta)
            table.append(out)
    write_csv(DATA/"fit_comparison.csv",table);write_csv(DATA/"static_diagnostics.csv",phys);write_csv(DATA/"flux_census.csv",aud)
    # Nested slope comparison in H using independent 12^4 x 16 histories.
    thickness=csvrows("thickness.csv");scales=[]
    for beta in (1.27,1.60):
        rows=[r for r in thickness if float(r["beta"])==beta and r["zero"]=="True" and int(r["Ls"])==12 and int(r["Lw"])==16 and int(r["H"])>0 and "q0" in r["name"] and r["inverse_g2"]]
        if len(rows)<3:continue
        y=np.array([float(r["inverse_g2"]) for r in rows]);e=np.array([float(r["se_inverse"]) for r in rows])
        for model in ("H","excess","weighted_excess"):
            x=np.array([float(r[model]) for r in rows]);design=np.column_stack([np.ones(len(x)),x])/e[:,None]
            par=np.linalg.lstsq(design,y/e,rcond=None)[0];cov=np.linalg.inv(design.T@design)
            scales.append(dict(beta=beta,template=model,slope=par[1],slope_se=np.sqrt(cov[1,1]),intercept=par[0],
                chi2=np.sum(((y-par[0]-par[1]*x)/e)**2),dof=len(x)-2,widths=",".join(r["H"] for r in rows)))
    write_csv(DATA/"stiffness_scaling.csv",scales)
if __name__=="__main__":summarize()
