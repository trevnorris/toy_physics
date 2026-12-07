"""Nine panels from the M1c measurements with finite-volume model curves at actual displacements."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from m1c_common import DATA,ROOT,RUN,ensembles,load,vectors
from m1c_static import models
from m1c_overview import csvrows
def render():
    plt.rcParams.update({"font.size":9,"axes.titlesize":11,"axes.titleweight":"bold","legend.fontsize":7.4,
        "legend.frameon":False,"axes.spines.top":False,"axes.spines.right":False})
    fig,axes=plt.subplots(3,3,figsize=(14.1,11.5),layout="constrained");a,b,c,d,e,f,g,h,i=axes.ravel()
    blue,orange,green,purple,gray="#17648a","#b14d21","#297651","#79548e","#526069"
    cases=ensembles();allfits=load(DATA/"round1_revision/static_models.json");pot=csvrows("static_potentials.csv")
    for ax,H,title in [(a,3,"A   Slab core, H/a = 3"),(b,0,"B   Homogeneous Coulomb control")]:
        cs=next(cc for cc in cases if cc["kind"]=="static" and cc["ls"]==16 and cc["h"]==H and cc["hi"]==1.27)
        tag=cs["name"]
        def included(radius):return radius>3
        rows=[r for r in pot if r["name"]==tag and r["zone"]=="center" and r["V"] and included(float(r["R"]))]
        fits=next(r["fits"] for r in allfits if r["name"]==tag and r["lower"]==3 and r["strict"] and r["shrink"]==.35)
        x=np.array([float(r["R"]) for r in rows]);y=np.array([float(r["V"]) for r in rows]);err=[float(r["Vse"]) for r in rows]
        # Center on the measured furthest diagonal; a common offset preserves model separations.
        ref=y[np.argmax(x)]
        ax.errorbar(x,1000*(y-ref),yerr=1000*np.array(err),ls="none",fmt=".",color="#82949c",alpha=.55,ms=3,lw=.55,zorder=0)
        X,mass,rr=models(16,16);vs=vectors(16)
        # Trace connected sets of finite-volume vectors (x,0,0), (8,y,0), (8,8,z).
        on=[j for j,(xj,yj,zj) in enumerate(vs) if included(rr[j]) and
            (yj==0 or (xj==8 and zj==0) or (xj==8 and yj==8))]
        for model,ix,col,ls in [("G3",0,blue,"-"),("G4",len(mass),orange,"--"),("Yukawa",np.argmin(abs(mass-fits["Yukawa"]["mass"])),green,":"),("string",len(mass)+1,purple,"-.")]:
            row=fits[model];line=row["offset"]+row["coefficient"]*X[ix,on]-ref
            ax.plot(rr[on],1000*line,ls=ls,color=col,label=model,lw=1.5)
        ax.set(xlabel="Separation R/a  (fit: R > 3a)",ylabel="1,000 a(V − Vref)",title=title);ax.legend(ncol=2)
    a.text(.97,.04,"Mean data − G₃ fit: +2.1 × 10⁻⁴\nMedian separation correlation: 0.95",
           transform=a.transAxes,ha="right",va="bottom",fontsize=7.5,bbox=dict(facecolor="white",edgecolor="none",alpha=.94))
    thick=csvrows("thickness.csv")
    for beta,col in [(1.27,blue),(1.60,orange)]:
        rr=sorted((r for r in thick if int(r["Ls"])==12 and int(r["Lw"])==16 and int(r["H"])>0 and float(r["beta"])==beta and r["name"].endswith("q0") and r["zero"]=="True" and r["inverse_g2"]),key=lambda r:int(r["H"]))
        x=[int(r["H"]) for r in rr];c.errorbar(x,[float(r["inverse_g2"]) for r in rr],yerr=[float(r["se_inverse"]) for r in rr],fmt="o-",ms=4,color=col,label=f"fit, β={beta:.2f}")
        c.plot(x,[float(r["excess"]) for r in rr],"--",color=col,label=f"excess, β={beta:.2f}")
        c.plot(x,[float(r["beta_sum"]) for r in rr],":",color=col,label=f"total, β={beta:.2f}")
    c.set(title="C   Thickness and fitted stiffness",xlabel="Slab width H/a",ylabel="Inverse coupling or summed stiffness");c.legend(ncol=2,loc="upper left")
    ss=csvrows("wall_summary.csv")
    def grid(H,beta=1.27):return sorted((r for r in ss if int(r["H"])==H and float(r["beta"])==beta),key=lambda r:float(r["m"]))
    for H,col in [(4,green),(6,blue),(8,orange)]:
        rows=grid(H);xx=[float(r["m"]) for r in rows]
        for ax,metric in [(d,"comp0"),(e,"ratio")]:
            ax.errorbar(xx,[float(r[metric]) for r in rows],yerr=[float(r[metric+"_se"]) for r in rows],fmt="o-",ms=3,lw=1.2,color=col,label=f"H/a = {H}")
        d.plot(xx,[float(r["MF_min"]) for r in rows],":",color=col,lw=1.3,label="mean field" if H==4 else None)
    d.set(title="D   Compensated and mean-field gaps",xlabel="Interior bare mass",ylabel="Lowest singular value");d.legend(ncol=2)
    same=csvrows("round1_revision/same_wall.csv")
    deep=[r for r in same if r["kind"]=="comp" and float(r["beta"])==1.27 and float(r["m"])<=-1.1]
    e.set(title="E   Single-wall spin-doublet splitting",xlabel="Interior bare mass",ylabel="σ₁ / σ₀")
    e.legend(loc="upper right",title=f"β = 1.27 · same wall: {sum(r['v_same']=='True' for r in deep)}/{len(deep)} deep pairs",title_fontsize=7.4)
    widths=csvrows("width_fits.csv")
    for m,col in [(-.7,green),(-1.1,blue),(-1.5,orange)]:
        rr=[next(r for r in grid(H) if float(r["m"])==m) for H in [4,6,8]]
        f.errorbar([4,6,8],[float(r["comp0"]) for r in rr],yerr=[float(r["comp0_se"]) for r in rr],color=col,marker="o",ls="none",label=f"m = {m}")
        curve=next(r for r in widths if float(r["m"])==m);x=np.linspace(4,8)
        inv=1/float(curve["xi"]) if curve["xi"] else 0.
        f.plot(x,float(curve["A"])*np.exp(-inv*x),color=col,lw=1.1)
    f.set(title="F   Gap versus leaflet separation",xlabel="Slab width H/a",ylabel="Compensated σ₀");f.legend()
    # Give each replica its own baseline so nearly coincident profiles remain legible.
    profiles=[r for r in load(DATA/"mode_profiles.json") if r["kind"]=="comp" and r["mode"]==0 and r["H"]==8 and r["m"]==-1.1]
    g.set_axis_off();g.set_title("G   Individual replicas, H/a = 8, m = −1.1")
    xx=np.arange(-12,12)
    for rep in range(4):
        sub=g.inset_axes([.09,.13+(3-rep)*.21,.88,.195])
        for vec,style in [("v","-"),("u",":")]:
            row=next(r for r in profiles if r["rep"]==rep and r["vector"]==vec)
            yy=np.asarray(row["p"])[xx%24]
            side="left" if xx[np.argmax(yy)]<0 else "right"
            sub.plot(xx,yy,style,color=blue if side=="left" else orange,lw=1.65 if vec=="v" else 1.1,
                     marker="o" if vec=="u" else None,mfc="white",ms=2.2,markevery=2)
        sub.text(.02,.65,f"r{rep} · {side}",transform=sub.transAxes,fontsize=7)
        sub.set(xlim=(-10,10),ylim=(-.03,.56),yticks=[0,.5],xticks=[-8,-4,0,4,8])
        sub.tick_params(labelsize=7,pad=1,length=2,labelbottom=rep==3)
        if rep==3:sub.set_xlabel("Layer w/a",fontsize=8,labelpad=1)
    g.text(.0,.55,"Probability per layer",rotation=90,va="center",fontsize=8)
    g.text(.97,.985,"v solid · u open circles",transform=g.transAxes,ha="right",va="top",fontsize=7)
    faces=[r for r in csvrows("round1_revision/face_modes.csv") if r["kind"]=="comp" and r["H"]=="8" and r["mode"]=="0"]
    for side,col in [("left",blue),("right",orange)]:
        for vec,mk in [("v","o"),("u","^")]:
            rows=[r for r in faces if r["vector"]==vec and r[side+"_chi"]]
            x=[float(r["m"])+.009*(int(r["rep"])-1.5)+(.016 if side=="right" else -.016) for r in rows]
            h.scatter(x,[float(r[side+"_chi"]) for r in rows],s=17,marker=mk,edgecolors=col,facecolors=col if vec=="v" else "none",label=f"{side}, {vec}",lw=.8)
    h.set(title="H   Chirality on occupied faces, H/a = 8",xlabel="Interior bare mass",ylabel="Conditional ⟨γw⟩  (weight ≥ 0.05)",ylim=(-1.15,1.15));h.legend(ncol=2,loc="center")
    ff=load(DATA/"flavor.json")["rows"]
    for mass,col,mk,shift in [(.1,blue,"o",-.004),(.2,orange,"s",.004)]:
        rows=sorted((r for r in ff if r["sector"]=="A_one_loop" and float(r["u"])==mass and r["cutoff"]=="5" and float(r["gtheta"])==.001 and r["critical"]==.747 and r["integer"] is not None),key=lambda r:r["bare"])
        i.plot([r["bare"]+shift for r in rows],[r["integer"] for r in rows],color=col,marker=mk,lw=1.2,ms=4,label=f"A, u={mass}")
    i.text(.03,.08,"B: no admissible N at gθ = 0.001, Λℓ₀ = 5",transform=i.transAxes,fontsize=8)
    i.set(title="I   Flavor threshold at positive A₀",xlabel="Bare bulk plaquette coupling",ylabel="Minimum integer N",xlim=(-.02,.63),xticks=[0,.3,.45,.6],ylim=(0,355));i.legend()
    for ax in axes.ravel():ax.grid(axis="y",lw=.55,color="#e2e7e8");ax.set_axisbelow(True)
    fig.savefig(ROOT/"software/stage1_solver/figures/model_m_stage1c.png",dpi=190,pad_inches=.12)
    fig.savefig(RUN/"r1-figure-preview.png",dpi=95,pad_inches=.12)
if __name__=="__main__":render()
