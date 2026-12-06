"""Independent action/gauge checks on one saved ensemble; summarize static and pinning evidence."""
import csv
import gzip
import json
import math
import numpy as np
from model_m_stage1b_pilot_transition import output,dump,wc
from model_m_stage1b_pilot_observables import shape,potential
from model_m_stage1b_pilot_singular import Wilson,profile

def read(name):
    with (output/name).open() as f:return list(csv.DictReader(f))
def check():
    l,w=6,16
    cfg=output/"box-6-16-6-0/config-63.bin"
    U=np.fromfile(cfg,np.complex128).reshape(w,l,l,l,l,5)
    tr=json.loads((output/"transition.json").read_text())
    lo,hi=tr["hybrid_beta_out"],tr["hybrid_beta_in"]
    def weights(h,e):
        wpos=np.arange(w);v=[shape(wpos+k/2,h,e,w) for k in (0,1)]
        return np.column_stack([lo+(hi-lo)*p[0] for p in v]),np.column_stack([(hi-lo)*p[1] for p in v])
    def sums(links):
        pp=np.zeros((w,2))
        for i in range(5):
            for j in range(i+1,5):
                p=links[...,i]*np.roll(links[...,j],-1,4-i)*np.conj(np.roll(links[...,i],-1,4-j)*links[...,j])
                pp[:,int(j==4)]+=(1-p.real).sum(axis=(1,2,3,4))
        return pp
    p=sums(U)
    b,db=weights(6,0)
    native=np.loadtxt(cfg.parent/"layout.txt")
    force=-np.sum(db*p)/l**4
    def action(h):return np.sum(weights(h,0)[0]*p)/l**4
    diff=[-(action(6+dx)-action(6-dx))/(2*dx) for dx in [.01,.001,.0001]]
    rng=np.random.default_rng(8031);g=np.exp(1j*rng.uniform(-np.pi,np.pi,U.shape[:-1]))
    ug=np.stack([np.roll(g,-1,4-i)*U[...,i]*g.conj() for i in range(5)],axis=-1)
    gauge_action=abs(np.sum(b*(sums(ug)-p)))/l**4
    mass=.2*profile(w)[1];v=rng.normal(size=l**4*w*4)+1j*rng.normal(size=l**4*w*4);v/=np.linalg.norm(v)
    phase=np.repeat(g.reshape(-1),4);d=Wilson(l,w,np.ascontiguousarray(U));d.set(mass);dv=d.apply(v,1);d.close()
    dg=Wilson(l,w,np.ascontiguousarray(ug));dg.set(mass)
    dw_cov=np.linalg.norm(dg.apply(phase*v,1)-phase*dv);dg.close()
    one=np.ones_like(U);d=Wilson(l,w,one);d.set(np.full(w,-.2))
    coord=np.indices(U.shape[:-1]);wave=np.exp(2j*np.pi*(coord[4]/l+coord[0]/w))
    spin=np.array([1,-.4j,.7,-.3j])
    state=(wave[...,None]*spin).ravel();state/=np.linalg.norm(state)
    k=np.array([2*np.pi/l,0,0,0,2*np.pi/w])
    lam=(-.2+sum(1-np.cos(k)))**2+sum(np.sin(k)**2)
    dispersion=np.linalg.norm(d.H(state)-lam*state);d.close()
    if max(abs(force-diff[-1]),np.max(abs(b-native[:,1:3])),dw_cov,dispersion,gauge_action)>1e-7:
        raise ValueError("independent action or Wilson check")
    return dict(gauge_action_per_L4=gauge_action,force_per_L4=force,finite_differences=diff,
        width_force_residual=abs(force-diff[-1]),native_profile_error=np.max(abs(b-native[:,1:3])),
        native_derivative_error=np.max(abs(db-native[:,3:5])),wilson_covariance_residual=dw_cov,
        free_plane_wave_squared_symbol_residual=dispersion)
def finite_volume_fits():
    # Diagnostic kernels include the measured torus images and the Laplacian dispersion.
    # Fits are comparisons of measured static-source shapes, with no change to the action.
    fits=[]
    for c in json.loads((output/"multilevel_chains.json").read_text()):
        l,w=c["L"],c["W"];rmax=l//2
        angle=2*np.pi*np.arange(l)/l
        k2=2-2*np.cos(angle);kw2=2-2*np.cos(2*np.pi*np.arange(w)/w)
        cubes=np.ix_(k2,k2,k2);den=sum(cubes)
        g3=np.zeros_like(den);np.divide(1,den,out=g3,where=den>0)
        four=den[...,None]+kw2;g4=np.zeros_like(four);np.divide(1,four,out=g4,where=four>0)
        rvec=np.arange(1,rmax+1)
        kernels=[("periodic_3_space",-np.array([np.mean(g3*np.cos(angle*r)[:,None,None]) for r in rvec])),
                 ("periodic_4_space",-np.array([np.mean(g4*np.cos(angle*r)[:,None,None,None]) for r in rvec])),
                 ("inverse_square",-1./rvec**2)]
        a=np.fromfile(output/(c["tag"]+".bin")).reshape(c["outer"],w,rmax)
        center=np.minimum(np.arange(w),w-np.arange(w))
        for zone,mask in [("slab",center<=1),("exterior",abs(center-w/2)<=1)]+([("volume",np.ones(w,dtype=bool))] if c["H"]<=0 else []):
            raw=a[:,mask].mean(axis=1);v,se,good,stats=potential(raw,l)
            for first in [1,2]:
                ids=np.where(good&(rvec>=first))[0]
                if len(ids)<3:continue
                block=max(stats[i]["block"] for i in ids)
                if len(raw)//block<=len(ids)+1:block=max(1,len(raw)//(len(ids)+3))
                batches=raw[:len(raw)//block*block,ids].reshape(-1,block,len(ids)).mean(axis=1)
                corr=np.corrcoef(batches,rowvar=False)
                inv=np.linalg.inv((.9*corr+.1*np.eye(len(ids)))*np.outer(se[ids],se[ids]))
                for name,kernel in kernels:
                    design=np.column_stack([np.ones(len(ids)),kernel[ids]])
                    par=np.linalg.solve(design.T@inv@design,design.T@inv@v[ids])
                    delta=v[ids]-design@par
                    fits.append(dict(tag=c["tag"],L=l,W=w,H=c["H"],zone=zone,first=first,
                                model=name,chi2=float(delta@inv@delta),dof=len(ids)-2,coefficient=par[1]))
    wc(output/"periodic_kernel_fits.csv",fits)
    return [r for r in fits if r["L"]==10 and r["W"]==24 and r["H"] in [6,-1] and
            ((r["H"]==6 and r["zone"]=="slab") or (r["H"]==-1 and r["zone"]=="volume"))]
def integer_flavors():
    with (output.parent/"homogeneous_screen.csv").open() as f:screen=list(csv.DictReader(f))
    with gzip.open(output.parent/"matched_conditions.csv.gz","rt") as f:matched=list(csv.DictReader(f))
    sample={}
    for row in matched:
        c=screen[int(row["screen_row"])-1];n=int(c["N"])
        if n not in [4,16]:continue
        fixed=tuple(c[k] for k in ["sector","in_parameter","out_parameter","lambda_z","gtheta","cutoff","m0","m1"])+(row["epsilon_target"],)
        sample.setdefault(fixed,{})[n]=(float(row["first_bare"]),c)
    target=json.loads((output/"coexistence_refined.json").read_text());rows=[]
    for name,b in [("lower",target["interval"][0]),("center",target["beta"]),("upper",target["interval"][1])]:
        for sector in ["A_one_loop","B_flat_large_N_diff"]:
            for mode in ["primary","distortion","all"]:
                best=None
                for fixed,states in sample.items():
                    if fixed[0]!=sector:continue
                    a4,c=states[4];a16=states[16][0];u=float(c["m1"])
                    if mode=="primary" and (u==.4 or float(c["m0"])!=0):continue
                    if mode=="distortion" and u!=.4:continue
                    si=float(c["beta_z_in"])/4;so=float(c["beta_z_out"])/4
                    psi_i=float(c["beta_psi_in"]);psi_o=float(c["beta_psi_out"]);slope=(a16-a4)/12
                    n=max(1,math.floor((b-psi_i)/si)+1)
                    if slope>0:n=max(n,math.floor(4-a4/slope)+1)
                    if n>512 or n*si+psi_i<=b or n*so+psi_o>=b or a4+(n-4)*slope<=0:continue
                    if best is None or n<best[0]:best=(n,u,c["in_parameter"],c["out_parameter"])
                rows.append(dict(estimate=name,beta=b,sector=sector,Wilson_grid=mode,
                     minimum_integer_through_512=best[0] if best else None,
                     witness=best[1:] if best else None))
    dump(output/"integer_thresholds.json",rows);return rows
def main():
    d=check()
    fits=read("multilevel_fits.csv");points=read("multilevel_potentials.csv");pin=read("pinning_forces.csv")
    ms=[]
    for l in [6,8,10]:
        for w in [16,24]:
            for h in [0,-1,4,6,8]:
                zones=["volume"] if h<=0 else ["slab","exterior"]
                for zone in zones:
                    sel=lambda r:int(r["L"])==l and int(r["W"])==w and int(r["H"])==h and r["zone"]==zone
                    full=[r for r in fits if sel(r) and r["first"]=="1"]
                    clean=[r for r in fits if sel(r) and r["first"]=="2"]
                    pts=[r for r in points if sel(r)]
                    def fitrec(pair):
                        if len(pair)!=2:return None
                        rr={r["model"]:r for r in pair}
                        return dict(dof=int(pair[0]["dof"]),chi_c=float(rr["Coulomb"]["chi2"]),
                             chi_l=float(rr["linear"]["chi2"]),
                             difference=float(rr["linear"]["chi2"])-float(rr["Coulomb"]["chi2"]),
                             linear_slope=float(rr["linear"]["slope"]),linear_se=float(rr["linear"]["slope_se"]))
                    ms.append(dict(L=l,W=w,H=h,zone=zone,resolved=[int(p["R"]) for p in pts if p["V"]],
                           all_points=fitrec(full),R_ge_2=fitrec(clean)))
    paired=[]
    for h in [5.5,6.,6.5]:
        for eta in [0,.1,.2,.3,.4,.5]:
            rr=[r for r in pin if float(r["eta"])==eta and float(r["H"])==float(r["anchor"])==h]
            if len(rr)!=2:raise ValueError("missing direct start pair")
            s=math.hypot(*[float(r["se_per_L4"]) for r in rr])
            val=float(rr[0]["force_per_L4"])-float(rr[1]["force_per_L4"])
            paired.append(dict(H=h,eta=eta,abs_difference=abs(val),se=s,z=abs(val)/s))
    jump=read("integer_crossings.csv")
    ld=read("layer_plaquettes.csv");cc=[r for r in ld if r["tag"].startswith("box-10-24-6-") and int(r["w"]) in [0,12]]
    dump(output/"final_diagnostics.json",dict(checks=d,static=ms,paired=paired,periodic_example=finite_volume_fits(),integer_thresholds=integer_flavors(),
        maximum_start_difference_z=max(r["z"] for r in paired),
        near_integer_delta_range=[min(float(r["delta_force_density"]) for r in jump if float(r["dh"])==.001),
                                 max(float(r["delta_force_density"]) for r in jump if float(r["dh"])==.001)],
        layer_example=cc))
    print("gauge checks",d,"hot/cold force z max",max(r["z"] for r in paired))
if __name__=="__main__":main()
