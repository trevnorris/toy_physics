"""Draw the measured classical atlas and the finite-cutoff face diagnostic."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

data=Path("research/pde_ledger_v3/_measurements/model_m_stage1_m1_data")
figpath=Path("software/stage1_solver/reports/figures/model_m_stage1_m1.png")
geometry=json.loads((data/"classical_geometry.json").read_text())
phases=json.loads((data/"scattering.json").read_text())
with (data/"collocation.tsv").open() as f:
    spectra=[r for r in csv.DictReader(f,delimiter="\t") if r["order"]=="20"]
blue,orange,green="#245d83","#ab4e29","#28766c"
plt.rcParams.update({"font.size":10,"axes.spines.right":False,"axes.spines.top":False,
                     "axes.labelsize":10,"axes.titleweight":"semibold","legend.frameon":False})
fig,axs=plt.subplots(2,2,figsize=(9.8,6.8),layout="constrained")
ax,b,c,d=axs.ravel()
x=np.linspace(-13,13,640)
for e,color,label in [(1e-6,blue,r"$10^{-6}$"),(0.5,green,"0.5"),(4.5,orange,"4.5")]:
    k=np.sqrt(1+e/4); a=np.sqrt(e/(4+e))
    ax.plot(x,4*a*k*np.cosh(k*x)/(1+(a*np.sinh(k*x))**2),color=color,label=label)
ax.set(xlabel=r"Normal position $w/\ell_0$",ylabel=r"$d\theta/d\xi$",ylim=(0,None))
ax.legend(ncol=3,title=r"$\epsilon$",loc="upper left",fontsize=8,columnspacing=.9)
es=np.array([float(r["epsilon"]) for r in spectra])
b.loglog(es,np.sqrt(1+es/4),ls="--",color="#626971",label="continuum edge")
b.loglog(es,[float(r["omega"]) for r in spectra],color=blue,marker="o",ms=4,label="odd bound mode")
b.legend(loc="lower right")
b.set(xlabel=r"Bilayer pressure parameter $\epsilon$",ylabel=r"Frequency $\omega\ell_0/c$")
for key,style,col in [("even","-",blue),("odd","--",orange)]:
    subset=[r for r in phases if r["epsilon"]==0.5]
    c.semilogx([r["k"] for r in subset],[r[key]/np.pi for r in subset],ls=style,color=col,label=key)
c.set(xlabel=r"Transverse momentum $k\ell_0$",ylabel=r"Phase shift $\delta/\pi$",ylim=(-.02,1.06))
c.legend()
widths=np.linspace(22.52,27.48,330)
for offset,style,col,lab in [(0,"-",blue,"site-centered"),(.5,"--",orange,"link-centered")]:
    counts=(np.abs(np.arange(-22,22)[None,:]+offset)<widths[:,None]/2).sum(axis=1)
    d.step(widths,counts,where="mid",color=col,ls=style,label=lab)
test=json.loads((data/"face_cutoff.json").read_text())["example"]
d.axvline(test[2]["H"],color="#666",lw=1,ls=":")
d.set(xlabel=r"Prescribed face separation $H\Lambda$",ylabel="Admitted lattice layers",yticks=range(23,29))
d.legend(loc="upper left",fontsize=9)
for a,title in zip(axs.ravel(),["A   Classical wall profile","B   Classical wall spectrum",
                                  r"C   Scattering at $\epsilon=0.5$","D   Moving-face cutoff test"]):
    a.set_title(title,loc="left",pad=9)
    a.grid(axis="y",color="#e1e5e7",linewidth=.65);a.set_axisbelow(True)
fig.savefig(figpath,dpi=210,bbox_inches="tight",pad_inches=.14)
print(figpath)
