"""Stage summary figure from stored numeric payloads."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from m1e_response import ROOT,OUT
from m1e_comparisons import csvrows
from m1e_reports import matched_width_interval
from m1e_summary import match,pick

REPORT=ROOT/"software/stage1_solver/reports"
COLORS=("#006b68","#a64524","#345691","#67507f")


def main():
    fig,axs=plt.subplots(2,3,figsize=(14,8.2),layout="constrained")
    axes=axs.ravel()
    summary=json.loads((OUT/"summary.json").read_text())
    for reg,col in zip(("PV2","PV3","G","sharp"),COLORS):
        data=[r for r in csvrows("thin_continuum.csv") if r["reg"]==reg and int(r["M"]) in (1,2,4,10)]
        axes[0].semilogy([int(r["M"]) for r in data],[float(r["deficit"]) for r in data],"o-",label=reg,color=col)
    axes[0].set(title="Continuum thin-wall toy",xlabel="Exterior mass / cutoff",ylabel="Bound-state deficit")
    for mo,col in zip((.3,1.87),COLORS):
        rr=[r for r in csvrows("fermion_scaling.csv") if match(r,family="W-DSG-matched",H=6,
            m_out=mo,reg="PV3",Lambda_a=1)]
        axes[1].plot([0]+[float(r["s"]) for r in rr],[float(rr[0]["F1_960"])]+[float(r["F3"]) for r in rr],
                     "o-",label=f"mₒᵤₜ a = {mo:g}",color=col)
    axes[1].axhline(0,color=".4",lw=.8)
    axes[1].set(title="Fermion wall excess · PV3",xlabel="Wilson spacing / a   (0 = continuum)",
                ylabel="Aψ excess / (hΛ²)")
    sectors=csvrows("sector_W-DSG-matched_96.csv")
    for reg,col in zip(("PV2","PV3","G"),COLORS):
        rr=[r for r in summary["matter_census"]["anchor"] if r["reg"]==reg]
        rr.sort(key=lambda r:int(r["Nz"]))
        counts=np.array([int(r["Nz"]) for r in rr])
        z=pick(sectors,sector="z",H=6,reg=reg,Lambda_a=1)
        sz=float(z["A_ex"])
        s0=float(rr[0]["S"])-counts[0]*sz
        curve_n=np.geomspace(counts[0],counts[-1],256)
        first=int(np.floor((2*np.pi-s0)/sz))+1
        axes[2].loglog(curve_n,np.sqrt(2*np.pi/(s0+curve_n*sz)),color=col)
        axes[2].loglog(counts,[float(r["Lambda_over_MPl"]) for r in rr],
                      "o",label=f"{reg} · first at {first}",color=col)
    axes[2].axhline(1,color=".3",lw=.8)
    axes[2].set(title="Conditional Planck matching",xlabel="Number of complex Gaussian flavors",
                ylabel="Cutoff / Planck mass")
    for sec,col in zip(("theta","z","psi"),COLORS):
        rr=[r for r in csvrows("lattice_convergence.csv") if match(r,family="W-DSG-matched",sector=sec,observable="A_a2")]
        rr.sort(key=lambda r:float(r["s"]))
        axes[3].semilogy([float(r["s"]) for r in rr],[float(r["Duffy48"]) for r in rr],
                        "o-",label={"theta":"θ","z":"z","psi":"ψ"}[sec],color=col)
    axes[3].set(title="Hypercubic shear response",xlabel="Five-dimensional spacing / a",ylabel="Subtracted slope A a² / (ℏc)")
    data=csvrows("vacuum_force.csv")
    for reg,col in zip(("PV3","G","lattice"),COLORS):
        rr=[r for r in data if match(r,family="W-DSG-matched",reg=reg,gauge_model="none")
            and r["fermion"]==("Wilson" if reg=="lattice" else "F2")]
        rr.sort(key=lambda r:float(r["DeltaH"]))
        axes[4].semilogy([float(r["DeltaH"]) for r in rr],[float(r["ratio"]) for r in rr],
                         "o-",label=f"θ + z + ψ · {reg}",color=col)
    refined=pick(summary["force_anchor"],reg="PV3")
    axes[4].plot(float(refined["DeltaH"]),float(refined["ratio"]),"D",color=COLORS[3],
                 label=f"Four-sector PV3 (F1, G1) · {float(refined['ratio']):.8g}")
    axes[4].set(title="W-DSG-matched · matched-family slope",
                xlabel=f"Centered half-step ΔH / a\nAt ΔH/a={float(refined['DeltaH']):g}: "+matched_width_interval(refined),
                ylabel=r"$|\Delta E/(H_{\rm hi}-H_{\rm lo})|/(2\epsilon_6 V_0)$")
    for mask,col in zip(("slab","exterior"),COLORS):
        rr=[r for r in csvrows("quenched_TT.csv") if match(r,H_over_a=6,beta_in=1.27,group="Euclidean",mask=mask)]
        axes[5].errorbar([float(r["q_a"]) for r in rr],[float(r["C"]) for r in rr],
            yerr=[float(r["SE_jack"]) for r in rr],marker="o",linestyle="none",capsize=3,label=mask,color=col)
    axes[5].set(title="Exploratory quenched bare stress",xlabel="Parallel momentum qa",ylabel="C with replica jackknife SE")
    for ax in axes:
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y",alpha=.17)
        ax.legend(frameon=False,fontsize=8)
    fig.savefig(REPORT/"figures/model_m_stage1e.png",dpi=155)
    plt.close(fig)


if __name__=="__main__":
    main()

