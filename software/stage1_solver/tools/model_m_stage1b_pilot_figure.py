"""Plot the sealed pilot measurements and show the saved fermion configurations by flux sector."""
import csv
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from model_m_stage1b_pilot_transition import output

def read(name,base=output):
    with (base/name).open() as f:return list(csv.DictReader(f))
def js(n):return json.loads((output/n).read_text())
def main():
    colors=["#176789","#ab4c28","#277764","#78538a","#69582d","#344452"]
    blue,orange,green,purple=colors[:4]
    plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False,"legend.frameon":False,
                         "legend.fontsize":8,"axes.titleweight":"semibold","axes.titlesize":11})
    fig,grid=plt.subplots(3,3,figsize=(13,10.6),layout="constrained")
    a,b,c,d,e,f,g,h,i=grid.ravel()
    rows=[r for r in read("wilson_pressure.csv",output.parent) if r["nodes"]=="56" and r["m0"]=="0"]
    x=np.arange(3);Y=[float(r["free_excess_in_minus_out"]) for r in rows]
    a.bar(x-.15,Y,.29,color=green,label="free energy");a.bar(x+.15,-np.array(Y),.29,color=orange,label="pressure")
    a.axhline(0,lw=.8,color="gray");a.set(xticks=x,xticklabels=[r["m1"] for r in rows],xlabel="Wilson mass amplitude",ylabel=r"Interior excess / $(\hbar c\Lambda^5)$")
    a.legend(loc="upper left",ncol=1)
    hist=read("homogeneous.csv")
    for hot,col,lab in [(0,blue,"cold start"),(1,orange,"hot start")]:
        rr=sorted((r for r in hist if int(r["L"])==8 and int(r["hot"])==hot),key=lambda r:float(r["beta"]))
        b.errorbar([float(r["beta"]) for r in rr],[float(r["mean"]) for r in rr],yerr=[float(r["se"]) for r in rr],
                   color=col,marker="o",ms=3,lw=1,label=lab)
    co=js("coexistence_refined.json");b.axvspan(*co["interval"],color=green,alpha=.2)
    b.set(xlabel=r"Gauge coupling $\beta$",ylabel="Average plaquette");b.legend()
    screen=read("homogeneous_screen.csv",output.parent)
    for sector,col,lab in [("A_one_loop",blue,"A · one loop"),("B_flat_large_N_diff",orange,"B · large N")]:
        counts=[4,16,64,100,200,512];ys=[]
        for n in counts:
            subset=[r for r in screen if r["sector"]==sector and int(r["N"])==n]
            ys.append(max(float(r["beta_z_in"])+float(r["beta_psi_in"]) for r in subset))
        c.semilogx(counts,ys,"o-",color=col,ms=4,label=lab)
    c.axhspan(*co["interval"],color=green,alpha=.25);c.axhline(co["beta"],color=green,lw=.9)
    c.set(xlabel="Flavor count N",ylabel=r"Maximum interior $\beta$");c.legend()
    lr=read("layer_plaquettes.csv")
    for typ,col,lab in [("parallel",blue,"parallel"),("perpendicular",orange,"normal")]:
        rr=[r for r in lr if r["tag"].startswith("box-10-24-6-") and r["orientation"]==typ]
        s=sorted((((int(r["w"])+12)%24-12,float(r["mean"]),float(r["se"])) for r in rr))
        xx,yy,ue=zip(*s);d.errorbar(xx,yy,yerr=ue,color=col,marker=".",lw=1,label=lab)
    d.set(xlabel=r"Normal layer $w/a$",ylabel="Average plaquette");d.legend()
    static=js("static_refinement.json")
    for r in static["long_core"]:
        if r["L"]!=10 or r["W"]!=24:continue
        ii=[j for j,x in enumerate(r["V"]) if x is not None]
        e.errorbar([j+1 for j in ii],[r["V"][j] for j in ii],yerr=[r["se"][j] for j in ii],
                   color=blue if r["hot"]==0 else green,fmt="o" if r["hot"]==0 else "x",ms=4,
                   label="core, "+("hot" if r["hot"] else "cold"))
    for zone,col,mk,offset in [("exterior",orange,"o",-.065),("confined",purple,"s",.065)]:
        rr=[r for r in read("exterior_string.csv") if r["L"]=="10" and r["W"]=="24" and r["zone"]==zone]
        e.errorbar([int(r["R"])+offset for r in rr],[float(r["V"]) for r in rr],
                   yerr=[float(r["conservative_se"]) for r in rr],color=col,marker=mk,lw=1,ms=4,
                   mfc="white" if zone=="exterior" else col,label=zone)
    e.set(xlabel=r"Separation $R/a$",ylabel=r"Static energy $aV$",yscale="log");e.legend(loc="center right",fontsize=8)
    forces=read("pinning_forces.csv")
    for eta,col in [(0,blue),(.5,orange)]:
        for start,ls in [(0,"-"),(1,"--")]:
            rr=[r for r in forces if float(r["eta"])==eta and int(r["hot"])==start and r["usable"]=="True"]
            # Where windows overlap select the nearest actual chain at each target.
            nearest={}
            for r in rr:
                j=float(r["H"])
                if j not in nearest or abs(j-float(r["anchor"]))<abs(j-float(nearest[j]["anchor"])):nearest[j]=r
            xx=np.array(sorted(nearest));yy=np.array([float(nearest[j]["force_per_L4"]) for j in xx]);dy=np.array([float(nearest[j]["se_per_L4"]) for j in xx])
            pieces=np.split(np.arange(len(xx)),np.flatnonzero(np.diff(xx)>.026)+1)
            for j,ids in enumerate(pieces):
                f.plot(xx[ids],yy[ids],color=col,ls=ls,lw=1.5,marker=".",ms=2,
                       label=(f"η={eta:g} "+("hot" if start else "cold")) if j==0 else None)
                f.fill_between(xx[ids],(yy-dy)[ids],(yy+dy)[ids],color=col,alpha=.1)
    f.axvline(6,color="gray",lw=.8,ls=":");f.set(xlabel=r"Width $H/a$",ylabel=r"Width force / $L_\parallel^4$");f.legend(ncol=2,fontsize=7)
    scans=read("mass_scan_combined.csv")
    for kind,col in [("conf",orange),("coul",blue)]:
        for l,ls in [(4,":"),(6,"-")]:
            rr=sorted((r for r in scans if r["kind"]==kind and int(r["L"])==l),key=lambda r:float(r["m"]))
            g.plot([float(r["m"]) for r in rr],[float(r["sigma"]) for r in rr],
                       color=col,ls=ls,marker=".",ms=3,label=f"{kind}, L={l}")
    g.axvspan(-.2,.2,color=green,alpha=.1);g.set(xlabel="Constant bare mass",ylabel="Lowest singular value");g.legend(fontsize=7,ncol=2)
    flat = next(row for row in js("flat.json") if row["m1"] == .2)
    with (output.parent/"revision_r1"/"sector_modes.json").open() as stream:
        modes = [row for row in json.load(stream) if row["history"] == "long"]
    x = np.arange(-8,8)
    h.plot(x, [flat["v_density"][w%16] for w in x], "--", color=green, label="flat")
    for start, color, sector in [("cold",blue,"cold, 0"), ("hot",orange,"hot, −1")]:
        for number, snapshot in enumerate((79,159)):
            rows = sorted((row for row in modes if row["start"] == start and row["config"] == snapshot),
                          key=lambda row: row["mass"])
            row = next(row for row in rows if row["mass"] == .2)
            style = ":" if number == 0 else "-"
            h.plot(x, [row["v_density"][w%16] for w in x], linestyle=style, color=color,
                   label=sector if number == 1 else None, lw=1.3)
            for side, marker in [("left","o"),("right","s")]:
                i.plot([row["mass"] for row in rows], [row["v_"+side+"_chirality"] for row in rows],
                       color=color, linestyle=style, lw=1.1, marker=marker, ms=3.5,
                       markerfacecolor="white" if side=="left" else color,
                       label=(start+", "+side) if number == 1 else None)
    for w in (-3,3):
        h.axvline(w,ymax=.8,ls=":",color="gray",lw=.8)
    h.set(xlabel=r"Layer $w/a$", ylabel="Right-vector probability", ylim=(-.008,.30))
    h.legend(loc="upper center", ncol=3, fontsize=7)
    i.axhline(0,color="gray",lw=.8)
    i.set(xlabel="Wilson mass amplitude", ylabel=r"Conditional $\langle\gamma_w\rangle$",
          ylim=(-1.05,1.38),xticks=[.1,.2,.4])
    i.legend(loc="upper center",ncol=2,fontsize=7)
    titles=["A   Wilson compressive load","B   Homogeneous hysteresis","C   Candidate screen","D   Slab plaquettes",
        "E   Static sources","F   Registration and width","G   Homogeneous mass scan","H   Lowest mode at amplitude 0.2","I   Leaflet chirality by sector"]
    for ax,title in zip(grid.ravel(),titles):
        ax.set_title(title,loc="left",pad=7);ax.grid(axis="y",color="#e3e7e9",lw=.6);ax.set_axisbelow(True)
    path=Path("software/stage1_solver/reports/figures/model_m_stage1b_pilot.png")
    fig.savefig(path,dpi=200,bbox_inches="tight",pad_inches=.15);print(path)
if __name__=="__main__":main()
