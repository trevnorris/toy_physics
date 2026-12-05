"""Render selected raw trajectories and radial source profiles for the A2 report."""
from pathlib import Path
import json
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main(raw,dest):
    def read(name):
        with (raw/(name+".jsonl")).open() as f:
            return [json.loads(line) for line in f]
    common=[r["value"] for r in read("common_flrw") if r["object"]=="branch"]
    endpoints=[r["value"] for r in read("summary") if r["object"]=="endpoint"]
    sources={r["object"]:r["value"] for r in read("sources") if r["object"]!="source_provenance"}
    plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False,
                         "axes.labelcolor":"#203544","text.color":"#203544",
                         "axes.titleweight":"bold","axes.titlelocation":"left","legend.frameon":False})
    fig,ax=plt.subplots(2,2,figsize=(11.3,7.8),layout="constrained")
    navy,teal,orange="#204f79","#007b75","#b84c25"
    for delta,color in [(0,navy),(.1,teal),(10,orange)]:
        row=next(r for r in common if r["model"].startswith("V1a-chemical") and r["delta"]==delta)
        p=row["profile"]
        ax[0,0].plot(p["N"],p["w_eff"],color=color,label=fr"$\delta\Lambda={delta:g}$")
    axis=ax[0,0];axis.set(xlim=(0,24),ylim=(-1.09,.44),xlabel=r"$\ln(a/a_i)$",ylabel=r"$w_{\rm eff}$")
    axis.set_title("Expansion at fixed chemical potential");axis.legend(loc="lower left")
    for select,label,col,marker in [
        (lambda k:k[0].startswith("V1a-chemical"),"Fixed chemical potential",navy,"o"),
        (lambda k:k[0]=="V1a-cons" and k[1:3]==[1,1],"Conservative q, K = 1, λ₄ = 1",teal,"s"),
        (lambda k:k[0]=="V1a-cons" and k[1:3]==[-1,1],"Ghost q, K = −1, λ₄ = 1",orange,"^")]:
        rows=sorted([r for r in endpoints if select(r["key"]) and r["event"]=="observer_endpoint"],key=lambda r:r["delta"])
        ax[0,1].plot([r["delta"] for r in rows],[r["H_at_endpoint_squared"] for r in rows],
               marker=marker,ms=4,lw=1.5,color=col,label=label)
    axis=ax[0,1];axis.set_title("Branches expanding to t = 10⁴")
    axis.set(xlabel=r"Injected energy density $\delta\Lambda$",ylabel=r"Measured $H_L^2(10^4)$")
    axis.legend(loc="upper left",fontsize=8)
    for axr,(name,row),title,color in zip(ax[1],sources.items(),
        ["Compact Gaussian","Bound neutral defect"],[navy,teal]):
        r=np.array(row["r"]); G=3/(8*np.pi)
        axr.plot(r,-r*np.array(row["Phi"])/(G*row["E_scaled"]),lw=2.5,color=color,label=r"$-r\Phi/(G M)$")
        axr.plot(r,-r*np.array(row["Psi"])/(G*row["E_scaled"]),lw=1.8,color=orange,ls="--",label=r"$-r\Psi/(G M)$")
        axr.set_title(title);axr.set(xlabel="Radius in source units",ylabel="Normalized potential",ylim=(-.02,1.12))
        axr.set_xlim(0,8 if name=="truncated_gaussian" else 16)
        axr.legend(loc="lower right")
    for item in ax.flat:
        item.grid(axis="y",alpha=.2)
    fig.suptitle("Vacuum shifts and local Einstein gravity",fontsize=18,fontweight="bold")
    fig.savefig(dest,dpi=160)
    plt.close(fig)
    print(json.dumps({"figure":str(dest),"size":dest.stat().st_size}),flush=True)


if __name__=="__main__":
    main(Path(sys.argv[1]),Path(sys.argv[2]))
