"""Draw the revised six-panel figure from saved case, transition and response rows."""
from fractions import Fraction as F
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from path_a_stage3_a3a_common import ROOT,DATA,PREFIX,Ledger,sha
from path_a_stage3_a3a_measure import rows
out=Ledger("figure_clean")
data=rows("measure");allcases=[i for i in data if i["object"]=="case"];trans=[i["measurement"] for i in data if i["object"]=="transition"]
fig,axes=plt.subplots(2,3,figsize=(15.4,8.1),layout="constrained")
fig.set_constrained_layout_pads(w_pad=.10,h_pad=.12,wspace=.06,hspace=.13)
col=["#007480","#a64725","#745499"];lighter="#64717a"
plt.rcParams.update({"font.size":10})
ax=axes[0,0]
for n,ls in [(2,"-"),(3,"--")]:
    for i,x in enumerate(("0","-1/2","1/12")):
        sel=[r for r in allcases if r["case"]["group"]=="heavy" and r["case"]["n"]==n and r["case"]["xi"]==x and r["axis"][1]["gap_z"]]
        ax.plot([float(r["case"]["m"]) for r in sel],[float(F(r["axis"][1]["gap_z"][0][0]))/(4*float(r["case"]["m"])**2) for r in sel],color=col[i],ls=ls,marker="." if n==2 else "x",label="ξ = "+x if n==2 else None)
ax.plot([], [], color=lighter, ls="-", label="R2b2")
ax.plot([], [], color=lighter, ls="--", label="R2b3")
ax.set(xscale="log",xlabel="Scalar mass  m/κ",ylabel="Scalaron pole  z/(4m²)",title="A   Real poles below the mass threshold");ax.legend(fontsize=8,ncols=2)
ax=axes[0,1]
for i, eps in enumerate(("0.1", "0.01")):
    previous = None
    for order in (2, 3):
        retained = sorted((r for r in allcases if r["case"]["group"] == "bilayer"
                           and r["case"]["eps"] == eps and r["case"]["xi"] == "0"
                           and r["case"]["n"] == order), key=lambda r: r["case"]["N"])
        ns = [r["case"]["N"] for r in retained]
        counts = [r["R200"][1] for r in retained]
        if eps == "0.1" and order == 3:
            if previous != (ns, counts):
                raise ValueError("Coincidence legend disagrees with the saved rows")
            continue
        previous = (ns, counts)
        label = "ε = 0.1, R2b2 & R2b3 (coincident)" if eps == "0.1" else f"ε = 0.01, R2b{order}"
        ax.plot(ns, counts, color=col[i], ls="-" if order == 2 else "--",
                marker="o" if order == 2 else "s", ms=3.5, label=label)
ax.set(xscale="log", xlabel="Retained modes", ylabel="Upper-half-plane spin-0 poles", title="B   Finite bilayer, R = 200")
ax.legend(fontsize=8, loc="upper left")
ax=axes[0,2]
s=[i for i in allcases if i["case"]["group"]=="PT"]
arrays=np.asarray([[next(r["R200"][1] for r in s if r["case"]["nu"]==nu and r["case"]["L"]==L and r["case"]["excess"]==ex) for L in (1,2,5) for ex in (False,True)] for nu in (1,2,3)])
ax.imshow(arrays,aspect="auto",cmap="Blues",vmin=0,vmax=max(2,arrays.max()+1))
for ij,v in np.ndenumerate(arrays):ax.text(ij[1],ij[0],str(v),ha="center",va="center",color="white" if v>arrays.max()*.7 and v else "#18304b")
ax.set(xticks=range(6),xticklabels=["1 B","1 E","2 B","2 E","5 B","5 E"],yticks=range(3),yticklabels=["1","2","3"],ylabel="Well depth ν",xlabel="Λheal/κ   ·   B bound only, E full excess",title="C   Finite-well spin-0 poles, R = 200")
ax=axes[1,0];pops=["PathB","Mix1","Mix2"]
for i,p in enumerate(pops):
    for n,marker in ((2,"o"),(3,"s")):
        s=[r for r in trans if r["object"]=="bracket" and r["pop"]==p and r["n"]==n and r["observable"]=="upper" and r["ch"]==0 and r["counts"][0]==0]
        if s:ax.scatter([sum(s[0]["decimal"])/2],[i+(.10 if n==2 else -.10)],color=col[i],marker=marker,s=55)
ax.set(xlim=(0,1),ylim=(-.5,2.5),yticks=range(3),yticklabels=pops,xlabel="rcomp at first complex spin-2 pole",title="D   Loss of the low-r pole-free region")
ax.plot([],[],"o",color=lighter,label="R2b2");ax.plot([],[],"s",color=lighter,label="R2b3");ax.legend(fontsize=8)
ax=axes[1,1]
for i, pop in enumerate(pops):
    for order in (2, 3):
        static = [r for r in rows(f"response_{pop}{order}") if r["object"] == "static"]
        ax.loglog([r["r"] for r in static], [abs(r["gamma"]-1) for r in static],
                  color=col[i], linestyle="-" if order == 2 else "--",
                  marker="o" if order == 2 else "s", markerfacecolor=col[i] if order == 2 else "none",
                  ms=3.5, label=pop if order == 2 else None)
ax.plot([], [], color=lighter, ls="-", marker="o", ms=3, label="R2b2")
ax.plot([], [], color=lighter, ls="--", marker="s", ms=3, mfc="none", label="R2b3")
ax.set(xlabel=r"Radius  $r\Lambda_{\rm grav}$", ylabel="|γ(r) − 1|", title="E   Static gravity, rcomp = 0.05")
ax.legend(fontsize=8, ncols=2, loc="upper right")
ax=axes[1,2]
for ch,label in ((0,"Spin 2"),(1,"Spin 0")):
    s=[r for r in rows("response_PathB2") if r["object"]=="retarded" and r["t"]==1 and r["ch"]==ch]
    ax.semilogx([r["k"] for r in s],[float(r["bromwich"][-1]) for r in s],color=col[ch],label=label)
    ax.scatter([r["k"] for r in s],[r["cut"] for r in s],marker="o",s=30,facecolor="none",edgecolor=col[ch])
ax.plot([],[],"o",mfc="none",color=lighter,label="Cut integral")
ax.set(xlabel="Wavenumber  k/Λgrav",ylabel=r"Retarded kernel  [$c/(h\Lambda_{\rm grav}^{3})$]",title=r"F   PathB, R2b2, $r_{\rm comp}=0.05$, $tc\Lambda_{\rm grav}=1$");ax.legend(fontsize=8)
for i,ax in enumerate(axes.flat):
    ax.title.set_fontsize(11)
    if i!=2:ax.grid(alpha=.20)
path=ROOT/"software/stage1_solver/reports/figures"/(PREFIX+".png")
archived = DATA / (PREFIX+"_pre_r1") / path.relative_to(ROOT)
if sha(archived) != sha(path):
    raise ValueError("Original figure differs from its archive")
rendered = path.with_name(PREFIX+"_clean_render.png")
fig.savefig(rendered, dpi=175, facecolor="white")
rendered.replace(path)
out.emit("figure",path=str(path.relative_to(ROOT)),panels=6,bytes=path.stat().st_size)
