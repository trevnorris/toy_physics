"""Vector figures, constructed exclusively from saved profiles and census rows."""
from datetime import datetime, timezone
import os
os.environ["MPLCONFIGDIR"]=str(__import__("tempfile").mkdtemp(prefix="paper6-mpl-"))
import matplotlib
matplotlib.use("pdf")
import matplotlib.pyplot as plt
from fractions import Fraction
from matplotlib.lines import Line2D
from common import ROOT, guard, item, rows, write

COLORS=["#006588","#b34b25","#6c5394"]
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.spines.top":False,
 "axes.spines.right":False,"pdf.fonttype":42,"axes.labelsize":8,"axes.titlesize":9,
 "legend.fontsize":7,"xtick.labelsize":7,"ytick.labelsize":7,"axes.linewidth":0.7})
def axes(left,right):
    fig,p=plt.subplots(1,2,figsize=(6.6,2.75),layout="constrained",gridspec_kw={"wspace":0.12})
    for i,(ax,title) in enumerate(zip(p,[left,right])):
        ax.set_title("AB"[i]+"   "+title,loc="left",fontweight="bold",pad=8)
        ax.grid(axis="y",alpha=.16)
    return fig,*p
def main():
    guard()
    out=ROOT/"figures";out.mkdir(exist_ok=True)
    meta=[]
    def save(fig,name,source):
        path=out/(name+".pdf")
        fig.savefig(path,metadata={"Creator":"Paper 6","CreationDate":datetime(2026,12,5,tzinfo=timezone.utc),"Title":name})
        plt.close(fig)
        meta.append(dict(**item(path),source_files=[item(ROOT/"evidence"/s) for s in source]))
    fig,a,b=axes("First nonreal spin-2 pole","Static potential slip")
    sources=[]
    for idx,pop in enumerate(["PathB","Mix1","Mix2"]):
        for n,m,ls,offset in [(2,"o","-",.13),(3,"s","--",-.13)]:
            tag=f"transition_{pop}{n}"
            q=next(q for q in rows("A3a",tag) if q["object"]=="bracket" and q["ch"]==0 and q["observable"]=="upper" and q["counts"][0]==0)
            x=sum(float(Fraction(q[k])) for k in ["lower","upper"])/2
            a.plot(x,2-idx+offset,m,color=COLORS[idx],markerfacecolor=COLORS[idx] if n==2 else "white",ms=5)
            values=[q for q in rows("A3a",f"response_{pop}{n}") if q["object"]=="static"]
            b.loglog([q["r"] for q in values],[abs(q["gamma"]-1) for q in values],ls,color=COLORS[idx],marker=m,ms=3,markerfacecolor=COLORS[idx] if n==2 else "white",label=pop if n==2 else None)
            sources+=["A3a/"+tag+".jsonl",f"A3a/response_{pop}{n}.jsonl"]
    a.set(yticks=[0,1,2],yticklabels=["Mix2","Mix1","PathB"],ylim=(-.45,2.45),xlim=(.19,.72),xlabel=r"$r_{\rm comp}$ at onset")
    a.legend(handles=[Line2D([],[],color="#343d40",marker=m,ls="",mfc=fill,label=l) for m,fill,l in [("o","#343d40","R2b2"),("s","white","R2b3")]],loc="upper right",ncol=1,frameon=False,fontsize=6.5)
    b.set(xlabel=r"$r\Lambda_{\rm grav}$",ylabel=r"$|\Psi/\Phi-1|$");b.legend(loc="upper right",frameon=False)
    save(fig,"dissolution",sources)
    allrows=rows("A3a","measure")
    fig,a,b=axes("Rigid bilayer","Reflectionless well")
    for eps,n,col,marker,sty,label in [("0.1",2,COLORS[0],"o","-","0.1, both windows"),("0.01",2,COLORS[1],"s","-","0.01, R2b2"),("0.01",3,COLORS[2],"^","--","0.01, R2b3")]:
        q=sorted([q for q in allrows if q.get("case",{}).get("group")=="bilayer" and q["case"]["eps"]==eps and q["case"]["n"]==n and q["case"]["xi"]=="0" and q["case"]["N"] in (1,2,3,5,10,20,50)],key=lambda q:q["case"]["N"])
        a.semilogx([r["case"]["N"] for r in q],[r["R200"][1] for r in q],sty,marker=marker,color=col,ms=3,label=label)
    a.set(xlabel=r"Retained modes $N_{\rm KK}$",ylabel="Upper-box spin-0 count");a.legend(frameon=False,loc="upper left",fontsize=6.5)
    for nu in (1,2,3):
        q=sorted([q for q in allrows if q.get("case",{}).get("nu")==nu and q["case"]["excess"]],key=lambda q:q["case"]["L"])
        b.plot([r["case"]["L"] for r in q],[r["R200"][1] for r in q],color=COLORS[nu-1],lw=1.2,marker=["o","s","^"][nu-1],mfc="white",ms=4,label=r"$\nu="+str(nu)+"$")
    b.set(xticks=[1,2,5],yticks=[0,1,2],xlabel=r"$\Lambda_{\rm heal}/\kappa$",ylim=(-.15,2.25));b.legend(frameon=False)
    save(fig,"bilayers",["A3a/measure.jsonl"])
    fig,a,b=axes("Bath required for positivity","Fixed-flux endpoints")
    ms=rows("A3b","measure")
    for w,col,mark in [(0,COLORS[0],"s"),(1/3,COLORS[1],"o")]:
        q=sorted([q for q in ms if q["object"]=="bath_threshold" and q["w"]==w],key=lambda q:q["eta"])
        a.loglog([r["eta"] for r in q],[r["root"] for r in q],marker=mark,color=col,label="Dust" if w==0 else "Radiation",ms=4)
    a.set(xlabel=r"Transfer rate $\eta$",ylabel=r"Critical bath fraction $f_{\rm crit}$");a.legend(frameon=False)
    q=[r for r in ms if r.get("case",{}).get("model")=="F2a1"]
    values=[sum(r["event"]=="Tobs" and r["detail"]["initial_kinetic_sign"]>0 and r["detail"]["attractor_if_unbounded"]=="0" for r in q),
      sum(r["event"]=="Tobs" and r["detail"]["attractor_if_unbounded"]!="0" for r in q),
      sum(r["event"]=="Tobs" and r["detail"]["initial_kinetic_sign"]<0 for r in q),sum(r["event"]=="turnaround" for r in q)]
    bars=b.barh([3,2,1,0],values,color=["#007665","#8b730e","#954040","#677381"],height=.57)
    b.bar_label(bars,padding=4,fontsize=8);b.set(xlim=(0,70),yticks=[3,2,1,0],yticklabels=["Healthy","Condensate","Ghost","Turnaround"],xlabel="Preparations")
    save(fig,"vacuum",["A3b/measure.jsonl"])
    write(out/"FIGURE_MANIFEST.json",meta)
if __name__=="__main__":
    main()

