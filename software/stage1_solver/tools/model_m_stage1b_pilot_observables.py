"""Autocorrelation-aware slab means, static fits, and correlated width reweighting."""
import csv
import json
import math
import numpy as np
from model_m_stage1b_pilot_transition import output,summary,wc,dump

def shape(w,h,eta,depth):
    z=np.arcsinh(3)*np.tan(np.pi*(w+eta)/depth)/np.tan(np.pi*h/(2*depth))
    z=np.clip(z,-60,60);y=np.sinh(z)/3;W=1/(1+y*y)
    coth=np.ones_like(z);np.divide(z,np.tanh(z),out=coth,where=np.abs(z)>1e-8)
    return W,2*W*(1-W)*coth*np.pi/(depth*np.sin(np.pi*h/depth))
def estimate(c,series,old,h):
    w=np.arange(c["W"]);L=c["L"];eta=c["eta"];delta=c["high"]-c["low"]
    shp=[shape(w+j/2,h,eta,c["W"]) for j in [0,1]]
    b=np.stack([s[0]*delta+c["low"] for s in shp],axis=1)
    db=np.stack([s[1]*delta for s in shp],axis=1)
    energies=(1-series[:,:,:2])*np.array([6,4])[None,None,:]
    ds=L**4*np.sum(energies*(b-old)[None,:,:],axis=(1,2))
    density=-np.sum(energies*db[None,:,:],axis=(1,2))
    weights=np.exp(np.min(ds)-ds);wn=weights/weights.mean();f=np.average(density,weights=weights)
    s=summary(wn*(density-f));ess=weights.sum()**2/(weights@weights)
    return f,s["se"],float(ess),s["tau"],wn*(density-f)
def potential(raw,L):
    rmax=raw.shape[1];stats=[summary(raw[:,r]) for r in range(rmax)]
    means=np.array([s["mean"] for s in stats]);ses=np.array([s["se"] for s in stats]);good=means>2*ses
    v=np.full(rmax,np.nan);err=v.copy()
    v[good]=-np.log(means[good])/L;err[good]=ses[good]/(L*means[good])
    return v,err,good,stats
def models(raw,L):
    v,se,good,stats=potential(raw,L)
    fits=[]
    for first in [1,2]:
        ii=np.flatnonzero(good&(np.arange(len(v))+1>=first))
        if len(ii)<3:continue
        block=max(stats[i]["block"] for i in ii)
        if len(raw)//block<=len(ii)+1: block=max(1,len(raw)//(len(ii)+3))
        blocks=raw[:len(raw)//block*block,ii].reshape(-1,block,len(ii)).mean(axis=1)
        base=blocks.mean(axis=0)
        # Delta-method covariance on the common, positive correlation estimates.
        covariance=np.atleast_2d(np.cov(blocks,rowvar=False))/len(blocks)/(L**2*np.outer(base,base))
        # Keep conservatively estimated marginal errors; regularize correlations toward diagonal.
        std=np.sqrt(np.diag(covariance));corr=covariance/np.outer(std,std)
        cov=(.9*corr+.1*np.eye(len(ii)))*np.outer(se[ii],se[ii]);inv=np.linalg.inv(cov)
        for name,x in [("Coulomb",-1/(ii+1)),("linear",ii+1)]:
            design=np.column_stack([np.ones(len(ii)),x])
            pc=np.linalg.inv(design.T@inv@design);coef=pc@design.T@inv@v[ii]
            resid=v[ii]-design@coef
            fits.append(dict(first=first,model=name,points=len(ii),distances=",".join(str(i+1) for i in ii),
                   chi2=float(resid@inv@resid),dof=len(ii)-2,slope=coef[1],slope_se=np.sqrt(pc[1,1])))
    return fits
def main():
    layers=[];obs=[];forces=[];fits=[];cross=[]
    configs=json.loads((output/"slab-chains.json").read_text())
    for c in configs:
        L,W=c["L"],c["W"];folder=output/c["tag"]
        arr=np.fromfile(folder/"series.bin").reshape(c["samples"],W,2+4*(L//2))
        lay=np.loadtxt(folder/"layout.txt");tag=c["tag"]
        core=(np.minimum(np.arange(W),W-np.arange(W))<=1)
        ext=abs(np.arange(W)-W/2)<=1
        for w in range(W):
            for j,typ in enumerate(["parallel","perpendicular"]):
                layers.append(dict(tag=tag,w=w,orientation=typ,beta=lay[w,j+1],**summary(arr[:,w,j])))
            for r in range(1,L//2+1):
                for j,typ in enumerate(["polyakov","F0i_transverse","Fiw_transverse","rectangle_T2"]):
                    s=summary(arr[:,w,2+(r-1)*4+j]);ok=s["mean"]>2*s["se"]
                    obs.append(dict(tag=tag,zone="layer",w=w,R=r,observable=typ,**s,
                         potential=-math.log(s["mean"])/L if typ=="polyakov" and ok else "",
                         potential_se=s["se"]/(L*s["mean"]) if typ=="polyakov" and ok else ""))
        for zone,mask in [("slab",core),("exterior",ext)]+([("volume",np.ones(W,dtype=bool))] if c["low"]==c["high"] else []):
            rs=arr[:,mask,:].mean(axis=1)[:,2::4];v,se,good,stats=potential(rs,L)
            for r,st in enumerate(stats):
                obs.append(dict(tag=tag,zone=zone,w=-1,R=r+1,observable="polyakov",**st,
                        potential=v[r] if good[r] else "",potential_se=se[r] if good[r] else ""))
            for f in models(rs,L):fits.append(dict(tag=tag,zone=zone,**f))
        if L!=6 or W!=16 or c["high"]==c["low"] or c["H"] not in [5.5,6,6.5]:continue
        old=lay[:,1:3];h0=c["H"];rhos={}
        targets=np.unique(np.r_[np.arange(5.5,6.501,.025).round(4),[5.99,5.999,6.,6.001,6.01]])
        for h in targets:
            if abs(h-h0)>.25001:continue
            f,se,ess,tau,infl=estimate(c,arr,old,h)
            forces.append(dict(tag=tag,L=L,W=W,eta=c["eta"],hot=c["hot"],anchor=h0,H=h,
                  force_per_L4=f,se_per_L4=se,total_force=f*L**4,total_se=se*L**4,
                  Kish_ess=ess,tau=tau,usable=ess>=20 and ess/(2*tau)>=4))
            rhos[round(h,4)]=(f,infl)
        if h0==6:
            for dh in [.001,.01]:
                a,ia=rhos[6-dh];b,ib=rhos[6+dh];st=summary(ib-ia)
                cross.append(dict(tag=tag,eta=c["eta"],hot=c["hot"],dh=dh,delta_force_density=b-a,
                            se=st["se"],slope=(b-a)/(2*dh),slope_se=st["se"]/(2*dh)))
    wc(output/"layer_plaquettes.csv",layers);wc(output/"layer_probes.csv",obs);wc(output/"potential_fits.csv",fits)
    wc(output/"pinning_forces.csv",forces);wc(output/"integer_crossings.csv",cross)
    # Hold selection fixed for comparisons. The layer and fit tables retain every preparation.
    examples=[]
    for c in configs:
        if not c["tag"].startswith("box-") or c["eta"]!=0:continue
        if not (c["H"]==6 or c["high"]==c["low"]):continue
        zone="volume" if c["high"]==c["low"] else "slab"
        picks=[f for f in fits if f["tag"]==c["tag"] and f["zone"]==zone and f["first"]==1]
        pair={f["model"]:f for f in picks}
        vt=[o for o in obs if o["tag"]==c["tag"] and o["zone"]==zone and o["observable"]=="polyakov"]
        ext=[o for o in obs if o["tag"]==c["tag"] and o["zone"]=="exterior" and o["observable"]=="polyakov"]
        examples.append(dict(tag=c["tag"],L=c["L"],W=c["W"],zone=zone,positive_R=[o["R"] for o in vt if o["potential"]!=""],
         resolved_ext_R=[o["R"] for o in ext if o["potential"]!=""],
         delta_chi2_linear_minus_coulomb=(pair["linear"]["chi2"]-pair["Coulomb"]["chi2"]) if len(pair)==2 else None,
         dof=(pair["linear"]["dof"] if pair else None)))
    direct=[r for r in forces if r["anchor"]==r["H"]==6]
    avg=[]
    for eta in sorted(set(r["eta"] for r in direct)):
        hot,cold=sorted([r for r in direct if r["eta"]==eta],key=lambda r:-r["hot"])
        avg.append(dict(eta=eta,hot=hot["force_per_L4"],cold=cold["force_per_L4"],
            hot_se=hot["se_per_L4"],cold_se=cold["se_per_L4"],difference=hot["force_per_L4"]-cold["force_per_L4"],
            diff_se=math.hypot(hot["se_per_L4"],cold["se_per_L4"])))
    out=dict(chains=len(configs),samples=sum(c["samples"] for c in configs),fits=examples,pinning=avg,
             min_slope=min(r["slope"] for r in cross if r["dh"]==.001),max_slope=max(r["slope"] for r in cross if r["dh"]==.001),
             min_ess_near_cross=min(r["Kish_ess"] for r in forces if r["anchor"]==6 and abs(r["H"]-6)<.011))
    dump(output/"slab_summary.json",out);print("chains",len(configs),"fits",len(fits),"forces",len(forces))
if __name__=="__main__":main()
