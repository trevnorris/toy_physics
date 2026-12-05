"""Annotate the four A2 panels and tabulate endpoint comparisons from the sealed rows."""
import json
from pathlib import Path
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from path_a_stage2_a2_projected_figure import items


def emit(out, key, data):
    line=json.dumps({"object":key,"value":data},allow_nan=False)
    print(line,file=out,flush=True)
    print(line,flush=True)


def load_series(raw):
    common=next(row["value"]["profile"] for row in items(raw/"common_flrw.jsonl")
                if row["object"]=="branch" and row["value"]["model"].startswith("V1a-chemical")
                and row["value"]["delta"]==1 and row["value"]["k_c"]==0)
    feedback={}
    for row in items(raw/"projection.jsonl"):
        v=row["value"]
        if row["object"]=="projection_branch" and v["model"]=="V2b" and v["k_c"]==0 and (
                v["rate"]==v["gain_sign"]==1 and v["delta"] in [-.5,1,10]):
            feedback[v["w"],v["delta"]]=v["profile"]
    sources={row["object"]:row["value"] for row in items(raw/"sources.jsonl")
             if row["object"]!="source_provenance" and row["value"]["grid"]==513}
    return common,feedback,sources


def caption(ax, pos, label):
    ax.text(*pos,label,transform=ax.transAxes,va="center",ha="left",fontsize=9,
            linespacing=1.35,bbox=dict(boxstyle="round,pad=.42",fc="#f2f5f7",ec="none"))


def plot(common,series,sources,dest):
    navy,teal,orange="#274f77","#007b78","#b54b25"
    plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False,
                         "axes.titleweight":"bold","axes.titlelocation":"left","legend.frameon":False,
                         "axes.labelcolor":"#203544","text.color":"#203544","axes.axisbelow":True})
    fig,axes=plt.subplots(2,2,figsize=(12,8.3),layout="constrained")
    a,b,c,d=axes.flat
    a.plot(common["N"],common["w_eff"],color=navy,lw=2,label="Fixed chemical potential")
    rad=series[1/3,1]
    a.plot(rad["N"],rad["w_eff"],color=teal,ls="--",lw=2,label="Feedback, radiation projection")
    a.set(xlim=(0,24),ylim=(-1.10,.45),xlabel=r"$\ln(a/a_i)$",ylabel=r"$w_{\rm eff}$",
          title="A   Radiation, matter and vacuum")
    a.legend(fontsize=9,loc="lower left")
    for w,col,ls,label in [(0,navy,"-","Dust"),(1/3,teal,"--","Radiation"),(-1,orange,"-.","Pure vacuum")]:
        p=common if w==-1 else series[w,1]
        t=np.asarray(p.get("t",p.get("time"))); keep=t>0
        b.loglog(t[keep],np.asarray(p["H"])[keep]**2,color=col,ls=ls,lw=2,label=label)
    b.set(xlim=(.03,1e4),ylim=(1e-9,2e3),xlabel="Substrate time",ylabel=r"$H_L^2$",
          title="B   Same shift, three projections")
    b.legend(fontsize=9,loc="upper right")
    for shift,col,ls in [(1,navy,"-"),(-.5,orange,"--")]:
        p=series[0,shift]
        c.plot(p["t"],p["rho_proj"],color=col,ls=ls,lw=2,label=fr"$\delta\Lambda={shift:g}$")
    c.axhline(0,color="#86949b",lw=.8)
    c.set(xlim=(0,8),xlabel="Substrate time",ylabel=r"Projected density $\rho_p$",
          title="C   Sign of the transferred energy")
    c.legend(fontsize=9,loc="upper right")
    for name,col,label in [("bound_neutral",teal,"Defect"),("truncated_gaussian",navy,"Gaussian")]:
        src=sources[name]; r=np.asarray(src["r"])
        for channel,ls,token in [("Phi","-","Φ"),("Psi","--","Ψ")]:
            d.plot(r,-r*np.asarray(src[channel])/(3/(8*np.pi)*src["E_scaled"]),
                   color=col,ls=ls,lw=2,label=f"{label} {token}")
    d.set(xlim=(0,13),ylim=(-.015,1.1),xlabel="Radius in source units",ylabel=r"$-r\,(\Phi,\Psi)/(GM)$",
          title="D   Local gravity of two compact sources")
    d.legend(ncol=2,fontsize=8,loc="lower right")
    ab=r"Flat ($k_c=0$)  ·  $\delta\Lambda=1$" + "\n" + r"Feedback: $\Gamma=1$, $g=+1$"
    caption(a,(.035,.47),ab);caption(b,(.035,.16),ab)
    caption(c,(.52,.46),r"Dust ($w_p=0$)  ·  flat" + "\n" + r"$\Gamma=1$, $g=+1$")
    for ax in axes.flat:ax.grid(axis="y",alpha=.2)
    fig.suptitle("Vacuum feedback at fixed initial data",fontsize=18,fontweight="bold")
    fig.savefig(dest,dpi=160)
    plt.close(fig)


def main(raw,dest,measurements):
    common,series,sources=load_series(raw)
    with measurements.open("x") as out:
        for w in [0,1/3]:
            probes=[]
            for shift in [1,10]:
                p=series[w,shift]; h=p["H"][-1]
                probes.append(dict(shift=shift,t=p["t"][-1],H=h,H_squared=h*h,
                                  w_eff=p["w_eff"][-1],rho_projection_fraction=p["rho_proj"][-1]/(h*h)))
            low,high=(p["H_squared"] for p in probes)
            emit(out,"finite_time_comparison",dict(w=w,probes=probes,secant=(high-low)/9,
                 fractional_change=(high-low)/low))
        maxima={}
        for filename,key,endpoint,stationary in [
            ("summary","endpoint","H_at_endpoint_squared","Hinf2_on_ever_expanding_attractor"),
            ("projection_summary","case","H_final_squared","stationary_Hinf_squared_if_ever_expanding")]:
            for rec in items(raw/(filename+".jsonl")):
                if rec["object"]!=key:continue
                v=rec["value"];pred=v[stationary]
                if pred is None:continue
                gap=abs(v[endpoint]-pred);name=v["key"][0]
                if name not in maxima or gap>maxima[name]["gap"]:
                    maxima[name]=dict(gap=gap,key=v["key"],delta=v["delta"],endpoint=v[endpoint],reference=pred)
        emit(out,"endpoint_gaps_by_family",maxima)
        plot(common,series,sources,dest)
        emit(out,"figure",dict(path=str(dest),bytes=dest.stat().st_size))


if __name__=="__main__":
    main(*(Path(a) for a in sys.argv[1:]))
