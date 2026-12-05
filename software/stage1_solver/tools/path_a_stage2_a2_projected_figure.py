"""Scientific figure for the confirmed three-reservoir comparison."""
import json
from pathlib import Path
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def items(path):
    with path.open() as f:
        for line in f:yield json.loads(line)


def main(raw,dest):
    common={}
    for row in items(raw/"common_flrw.jsonl"):
        v=row["value"]
        if row["object"]=="branch" and v["model"].startswith("V1a-chemical"):
            common[v["delta"]]=v["profile"]
    runs={}
    for row in items(raw/"projection.jsonl"):
        v=row["value"]
        if row["object"] in ["invariant_feedback_control","projection_branch"] and (
            v["model"]=="V2b" and v["k_c"]==0 and v["rate"]==1 and v["gain_sign"]==1 and v["delta"] in [1,-.5]):
            runs[(v["w"],v["delta"])]=v
    sources={i["object"]:i["value"] for i in items(raw/"sources.jsonl") if i["object"]!="source_provenance"}
    navy,teal,orange="#274f77","#007b78","#b54b25"
    plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False,
        "axes.titleweight":"bold","axes.titlelocation":"left","legend.frameon":False,
        "axes.labelcolor":"#203544","text.color":"#203544","axes.axisbelow":True})
    fig,ax=plt.subplots(2,2,figsize=(11.8,8.1),layout="constrained")
    p=common[1]; axis=ax[0,0];axis.plot(p["N"],p["w_eff"],color=navy,lw=2,label="Fixed chemical potential")
    p=runs[(1/3,1)]["profile"];axis.plot(p["N"],p["w_eff"],color=teal,lw=2,ls="--",label="Feedback, radiation projection")
    axis.axhline(0,color="#86949b",lw=.6);axis.set(xlim=(0,24),ylim=(-1.08,.45),
        xlabel=r"$\ln(a/a_i)$",ylabel=r"$w_{\rm eff}$",title="Radiation, matter and vacuum response")
    axis.legend(fontsize=9,loc="lower left")
    axis=ax[0,1]
    for w,col,ls,label in [(0,navy,"-","Dust"),(1/3,teal,"--","Radiation"),(-1,orange,"-.","Pure vacuum")]:
        rec=runs[(w,1)]
        p=common[1] if w==-1 else rec["profile"]
        t=np.array(p.get("t",p.get("time")));h=np.array(p["H"])
        ok=t>0;axis.loglog(t[ok],h[ok]**2,color=col,ls=ls,lw=2,label=label)
    axis.set(xlim=(.03,1e4),ylim=(1e-9,2e3),xlabel="Substrate time",ylabel=r"$H_L^2$",
             title="Same positive shift, three projections");axis.legend(fontsize=9)
    axis=ax[1,0]
    for d,col,ls in [(1,navy,"-"),(-.5,orange,"--")]:
        p=runs[(0,d)]["profile"];axis.plot(p["t"],p["rho_proj"],color=col,ls=ls,lw=2,label=fr"$\delta\Lambda={d:g}$")
    axis.axhline(0,color="#86949b",lw=.8);axis.set(xlim=(0,8),xlabel="Substrate time",
        ylabel=r"Projected density $\rho_p$",title="Sign of the transferred energy");axis.legend(fontsize=9)
    axis=ax[1,1];G=3/(8*np.pi)
    for name,col,label in [("bound_neutral",teal,"Defect"),("truncated_gaussian",navy,"Gaussian")]:
        r=np.array(sources[name]["r"]);M=sources[name]["E_scaled"]
        for channel,ls,symbol in [("Phi","-","\\Phi"),("Psi","--","\\Psi")]:
            pot=np.array(sources[name][channel])
            axis.plot(r,-r*pot/(G*M),color=col,ls=ls,lw=2,label=label+" $"+symbol+"$")
    axis.set(xlim=(0,13),ylim=(-.015,1.1),xlabel="Radius in source units",ylabel=r"$-r\,(\Phi,\Psi)/(GM)$",
             title="Local gravity of two compact sources");axis.legend(ncol=2,fontsize=8,loc="lower right")
    for axis in ax.flat:axis.grid(axis="y",alpha=.2)
    fig.suptitle("Vacuum feedback at fixed initial data",fontsize=18,fontweight="bold")
    fig.savefig(dest,dpi=160)
    print(json.dumps({"figure":str(dest),"bytes":dest.stat().st_size,"feedback_rate":1}),flush=True)


if __name__=="__main__":main(Path(sys.argv[1]),Path(sys.argv[2]))
