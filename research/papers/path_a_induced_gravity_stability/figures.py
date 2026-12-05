"""Draw vector figures from the evidence tables, new windings and exact IR coefficient."""
from datetime import datetime,timezone
from fractions import Fraction
import os
import tempfile
os.environ["MPLCONFIGDIR"]=tempfile.mkdtemp(prefix="stability-fonts-")
import matplotlib
matplotlib.use("pdf")
import matplotlib.pyplot as plt
from matplotlib.transforms import ScaledTranslation
import numpy as np
import sympy as S
from common import ROOT,guard,read,rows
def main():
    guard()
    (ROOT/"figures").mkdir(exist_ok=True)
    plt.rcParams.update({"font.size":8,"axes.spines.top":False,"axes.spines.right":False,"pdf.fonttype":42,"legend.fontsize":7})
    teal,red,purple="#006788","#af4826","#654b8b"
    def layout():
        fig,(a,b)=plt.subplots(1,2,figsize=(6.8,2.85),layout="constrained",gridspec_kw={"wspace":.13})
        for ax in (a,b):ax.grid(axis="y",alpha=.15)
        return fig,a,b
    def save(fig,name):
        fig.savefig(ROOT/"figures"/(name+".pdf"),metadata={"Creator":"Paper 6A","CreationDate":datetime(2026,12,5,tzinfo=timezone.utc)})
        plt.close(fig)
    fig,a,b=layout()
    for n,c,m in ((2,teal,"o"),(3,red,"s")):
        rr=[r for r in read(ROOT/"results/species_scaling.json") if r["n"]==n]
        hit=[r for r in rr if r["lo"]];miss=[r for r in rr if not r["lo"]]
        a.plot([r["Ns"] for r in hit],[float((Fraction(r["lo"])+Fraction(r["hi"]))/2) for r in hit],marker=m,color=c,label=f"$n={n}$",ms=4)
        for r in miss:
            count=r["Ns"]
            # The two orders at 100 share an abscissa; separate their ink in points.
            offset = (-2.7 if n==2 else 2.7) if count==100 else 0
            coords=a.transData+ScaledTranslation(offset/72,0,fig.dpi_scale_trans)
            # Incline the short-limit arrow at 50 away from the other order's square.
            base=coords+ScaledTranslation((5 if count==50 else 0)/72,0,fig.dpi_scale_trans)
            a.annotate("",xy=(count,1),xytext=(count,.92),
                       xycoords=coords,textcoords=base,annotation_clip=False,
                       arrowprops=dict(arrowstyle="-|>",color=c,lw=1.1,mutation_scale=8,
                                       shrinkA=0,shrinkB=0))
    a.set(xscale="log",xlim=(3.5,120),xticks=[4,10,20,50,100],xticklabels=["4","10","20","50","100"],ylim=(.20,1),xlabel=r"Fundamental scalar count $N_s$",ylabel=r"Complex-pole onset $r_{\rm comp}$")
    a.text(85,.87,r"none $\leq 1$",ha="center",va="top",fontsize=8)
    a.legend(frameon=False,loc="lower right")
    a.set_title("A   Changing the matter content",loc="left",weight="bold")
    rr=[r for r in rows("response_Mix13") if r["object"]=="static"]
    rad=np.array([r["r"] for r in rr]);slip=[abs(r["gamma"]-1) for r in rr]
    obj=read(ROOT/"results/sympy.json")
    const=float(S.sympify(obj["mix_weight"])*S.sympify(obj["gravity_4_3"])/(6*S.pi))
    b.loglog(rad,slip,"o",color=teal,ms=4,label="Spectral integral")
    fine=np.geomspace(10,1000,160)
    b.loglog(fine,const/fine**2,"--",color=red,lw=1.4,label=r"Leading $r^{-2}$ term")
    b.legend(frameon=False);b.set(xlabel=r"Radius $r\Lambda_{\rm grav}$",ylabel=r"Metric slip $|\Psi/\Phi-1|$")
    b.set_title("B   Long-distance slip",loc="left",weight="bold");save(fig,"stability")
    fig,a,b=layout();rr=rows("measure")
    for ep,n,c,m,ls in [("0.1",2,teal,"o","-"),("0.01",2,red,"s","-"),("0.01",3,purple,"^","--")]:
        q=sorted([v for v in rr if v.get("case",{}).get("group")=="bilayer" and v["case"]["xi"]=="0" and v["case"]["eps"]==ep and v["case"]["n"]==n and v["case"]["N"] in (1,2,3,5,10,20,50)],key=lambda v:v["case"]["N"])
        a.semilogx([v["case"]["N"] for v in q],[v["R200"][1] for v in q],ls,marker=m,color=c,ms=3,label=rf"$\epsilon={ep}$, "+("both" if ep=="0.1" else f"$n={n}$"))
    a.set(xlabel="Retained transverse modes",ylabel="Upper-box scalar poles");a.legend(frameon=False)
    a.set_title("A   Finite interval",loc="left",weight="bold")
    for nu,c,m in [(1,teal,"o"),(2,red,"s"),(3,purple,"^")]:
        q=sorted([v for v in rr if v.get("case",{}).get("nu")==nu and v["case"]["excess"]],key=lambda v:v["case"]["L"])
        b.plot([v["case"]["L"] for v in q],[v["R200"][1] for v in q],marker=m,color=c,label=rf"$\nu={nu}$",mfc="white")
    b.set(xlabel=r"Healing ratio $\Lambda_{\rm heal}/\kappa$",xticks=[1,2,5],yticks=[0,1,2],ylim=(-.13,2.25));b.legend(frameon=False)
    b.set_title("B   Reflectionless well",loc="left",weight="bold");save(fig,"bilayer")
if __name__=="__main__":main()
