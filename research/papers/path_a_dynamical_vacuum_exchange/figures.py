"""Draw the lifetime boundary and the analytic scalar phase diagram."""
from datetime import datetime,timezone
import os,tempfile
os.environ["MPLCONFIGDIR"]=tempfile.mkdtemp(prefix="vacuum-fonts-")
import matplotlib
matplotlib.use("pdf")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
import matplotlib.patheffects as pe
from common import ROOT,guard,read
from tables import rows, radiation_era_fraction
def save(fig,name):
    fig.savefig(ROOT/"figures"/(name+".pdf"),metadata={"Creator":"Vacuum exchange","CreationDate":datetime(2026,12,5,tzinfo=timezone.utc)})
    plt.close(fig)
def main():
    guard();(ROOT/"figures").mkdir(exist_ok=True)
    plt.rcParams.update({"font.size":8,"pdf.fonttype":42,"axes.spines.top":False,"axes.spines.right":False,"legend.fontsize":7})
    colors={4:"#00718a",3:"#a34224"};rates=rows("results/scan.jsonl");ridge=read(ROOT/"results/ridge.json")
    fig,(ax,bx)=plt.subplots(1,2,figsize=(6.7,3.25),gridspec_kw={"width_ratios":[1.25,1]},layout="constrained")
    for n,color in colors.items():
        rr=sorted((r for r in rates if r["n"]==n),key=lambda r:r["eta"])
        inverse=sorted([r for r in ridge if r["n"]==n],key=lambda r:r["f"])
        center=inverse[0]["limiting_rate"]
        for side in (-1,1):
            group=[r for r in rr if side*(r["eta"]-center)>0 and r["eta"]<=1e4]
            ax.loglog([r["eta"] for r in group],[r["root"] for r in group],color=color,lw=1)
            width=[abs(sum(r["left" if side<0 else "right"])/2-center) for r in inverse]
            bx.loglog([r["f"] for r in inverse],width,color=color,ls="-" if side>0 else ":",marker="o" if side>0 else "s",ms=5.5 if side<0 else 2.6,mfc="white" if side<0 else color)
        for r in rr:
            crunch=r["fine"]["crunch"]
            ax.plot(r["eta"],r["root"],"v" if crunch else "o",ms=3,mew=.55,mfc="white" if crunch else color,mec=color)
        fast=[r for r in rr if r["eta"] >= 1e4]
        ax.loglog([r["eta"] for r in fast],[radiation_era_fraction(r) for r in fast],
                  color="#202023",lw=1.2,dashes=(3.0,3.4),dash_capstyle="butt",zorder=10,
                  path_effects=[pe.withStroke(linewidth=2.3,foreground="white"),pe.Normal()])
    ax.set(xlabel=r"Transfer rate $\eta$",ylabel=r"Critical initial fraction $f_{\rm crit}$",title="A   Lifetime positivity")
    bx.set(xlabel=r"Prepared bath fraction $f$",ylabel=r"Distance from limiting rate $|\eta-\eta_*|$",title="B   Two flanks of the peak")
    handles=[Line2D([],[],color=c,label=l) for c,l in zip(colors.values(),["Radiation","Dust"])]
    ax.legend(handles=handles+[Line2D([],[],marker="v",mfc="white",color="#333",ls="",label="Crunch"),Line2D([],[],ls="--",color="#333",label="Radiation-era limit")],loc="lower left",frameon=False)
    bx.legend(handles=[Line2D([],[],marker="s",mfc="white",color="#333",ls=":",label="Lower rate"),Line2D([],[],marker="o",color="#333",label="Upper rate")],frameon=False,loc="upper right")
    for chart in (ax,bx):chart.grid(axis="y",alpha=.15,which="major")
    save(fig,"positivity")
    fig,ax=plt.subplots(figsize=(6.7,3.6),layout="constrained")
    ax.set_xlim(-1,1);ax.set_ylim(-1,1)
    for x,y,c in [(-1,0,"#dcebf1"),(0,0,"#e1efe5"),(-1,-1,"#f0e3de"),(0,-1,"#f2ecd9")]:
        ax.add_patch(Rectangle((x,y),1,1,fc=c,ec="none"))
    ax.axhline(0,color="#41474b",lw=1);ax.axvline(0,color="#41474b",lw=1)
    boxes=[(-.5,.5,"Condensate branch",r"$X_*=-b_X/(2d_X)>0$"+"\n"+r"$K_*=-2b_X>0,\quad c_s^2=0$"+"\nZero branch is a ghost."),
           (.5,.5,"Healthy zero branch",r"$K>0,\quad P_X>0$ for all $X\geq0$."+"\nFinite conserved charge redshifts."),
           (-.5,-.5,"Ghost throughout",r"$K<0$ for every $X\geq0$."+"\nNo positive kinetic root."),
           (.5,-.5,"Healthy near zero",r"$K=0$ at $X_f=-b_X/(6d_X)$."+"\n"+r"Beyond the fold $K<0$;"+"\nthe positive stationary root is a ghost.")]
    for x,y,title,body in boxes:
        ax.text(x,y+.24,title,ha="center",va="center",fontsize=10,weight="bold")
        ax.text(x,y-.07,body,ha="center",va="center",fontsize=8.5,linespacing=1.45)
    ax.set(xticks=[-.5,.5],xticklabels=[r"$b_X<0$",r"$b_X>0$"],yticks=[-.5,.5],yticklabels=[r"$d_X<0$",r"$d_X>0$"])
    ax.tick_params(length=0);ax.set_xlabel(r"Linear kinetic coefficient $b_X$");ax.set_ylabel(r"Quadratic coefficient $d_X$")
    save(fig,"phase")
if __name__=="__main__":main()
