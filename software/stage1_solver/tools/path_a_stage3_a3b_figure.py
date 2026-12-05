"""Six-panel summary using only completed Stage A3b measurement rows."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np
import sympy as sp
from path_a_stage3_a3b_common import Ledger,read,REPORTS,P,sha
out=Ledger("figure")
rows=read("measure")
f1=[r for r in rows if r["object"]=="F1_case" and r["case"]["delta"]==-.5]
threshold=[r for r in rows if r["object"]=="bath_threshold"]
fig,axes=plt.subplots(2,3,figsize=(15,8.6),layout="constrained")
fig.set_constrained_layout_pads(w_pad=.09,h_pad=.10,wspace=.08,hspace=.10)
palette=["#ead7cf","#95c8c7","#185b61"]
rates=[1e-4,1.,1e4,1e8];fs=[0,.01,.05,.1,.5,5]
for ax,w,label in [(axes[0,0],1/3,"A   Radiation bath"),(axes[0,1],0,"B   Dust bath")]:
    cells=np.zeros((4,6),dtype=int)
    for r in f1:
        c=r["case"]
        if c["w"]!=w:continue
        cells[rates.index(c["rate"]),fs.index(c["f"])]=int(r["nonnegative_lifetime"])*(1+int(r["eras"]["ordinary_radiation"] and r["eras"]["ordinary_matter"]))
    ax.imshow(cells,cmap=ListedColormap(palette),vmin=0,vmax=2,aspect="auto")
    for (i,j),code in np.ndenumerate(cells):
        ax.text(j,i,["−","+","++"][code],ha="center",va="center",color="white" if code==2 else "#253438",weight="bold")
    ax.set(xticks=range(6),xticklabels=["0",".01",".05",".10",".50","5"],yticks=range(4),
           yticklabels=[r"$10^{-4}$","1",r"$10^4$",r"$10^8$"],xlabel="Initial bath fraction",ylabel=r"Transfer rate $\eta$",title=label+r", $\delta\Lambda=-0.5$")
    ax.set_xlabel("Initial bath fraction\n− negative    + nonnegative    ++ also both ordinary eras",fontsize=8.5)
ax=axes[0,2]
for w,col,marker,name in [(1/3,"#007780","o","Radiation"),(0,"#993e2b","s","Dust")]:
    selected=sorted([r for r in threshold if r["w"]==w],key=lambda r:r["eta"])
    ax.scatter([r["eta"]*(.77 if w else 1.29) for r in selected],[r["root"] for r in selected],color=col,marker=marker,label=name)
ax.set(xscale="log",yscale="log",xticks=rates,xticklabels=[r"$10^{-4}$","1",r"$10^4$",r"$10^8$"],
       xlabel=r"Transfer rate $\eta$ (symbols offset)",ylabel="Critical initial fraction",title="C   Lifetime bath-positivity thresholds")
ax.legend(fontsize=8)
ax=axes[1,0]
for x,col,mk in [(0.,"#993e2b","s"),(1.,"#007780","o")]:
    sel=sorted([r for r in rows if r["object"]=="scalar_case" and r["case"]["model"]=="F2a1" and r["case"]["c1"]==0 and r["case"]["kappa"]==-1 and r["case"]["Xi"]==x and r["H_inf2"] is not None],key=lambda r:r["case"]["delta"])
    ax.plot([r["case"]["delta"] for r in sel],[float(sp.sympify(r["H_inf2"])) for r in sel],color=col,label=f"Initial X = {int(x)}",marker=mk)
ax.set(xscale="symlog",yscale="symlog",xlabel=r"Vacuum shift $\delta\Lambda$",ylabel=r"Expanding limit $H_\infty^2$",
       title=r"D   Shift coupling, $c_1=0,\ \kappa_X=-1$");ax.legend(fontsize=8)
ax=axes[1,1]
for c,col,mk in [(0,"#007780","o"),(1,"#993e2b","s")]:
    sel=sorted([r for r in rows if r["object"]=="scalar_case" and r["case"]["model"]=="F2a2" and r["case"]["delta"]==1 and r["case"]["vi"]==0 and r["case"]["c1"]==c],key=lambda r:r["case"]["beta_ratio"])
    ax.loglog([r["case"]["beta_ratio"] for r in sel],[r["detail"]["independent_time"] for r in sel],color=col,label=f"c₁ = {c}",marker=mk)
ax.set(xlabel=r"$\beta_\psi/\mu_0$ (benchmark units)",ylabel="Time to maximum expansion",title=r"E   Phase coupling, $\delta\Lambda=1,\ \dot\psi_i=0$");ax.legend(fontsize=8)
ax=axes[1,2]
for r,col,label in zip(read("static")[1:],["#993e2b","#007780"],["Gaussian","Neutral defect"]):
    xs=np.array(r["r"])/r["R"];ys=np.array(r["delta_rho_over_edge"]);ax.plot(xs,ys,color=col,label=label)
ax.set(xlabel="Radius / outer matching radius",ylabel=r"$\rho_p(r)/\rho_p(R)-1$",title="F   Hydrostatic radiation response",
       yscale="symlog",ylim=(-1e-11,5e-7));ax.set_yscale("symlog",linthresh=1e-10);ax.legend(fontsize=8)
for i,ax in enumerate(axes.flat):
    ax.title.set_fontsize(11)
    if i>=2:ax.grid(alpha=.18)
path=REPORTS/"figures"/(P+".png")
if path.exists():raise FileExistsError(path)
fig.savefig(path,dpi=160,facecolor="white")
out.emit("figure",sha256=sha(path),panels=6,inputs=["measure","static"])
