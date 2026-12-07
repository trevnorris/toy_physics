"""Central-layer Polyakov potentials with orbit averaging, blocked covariance and periodic model tests."""
import csv
from functools import lru_cache
import itertools
import math
import numpy as np
from scipy.linalg import cho_factor,cho_solve
from m1c_common import DATA,ensembles,load,save,vectors,wall
def stat(x):
    x=np.asarray(x,dtype=float);mean=x.mean();z=x-mean;n=len(x);ss=z@z
    tau=.5
    if ss>0:
        ac=np.correlate(z,z,"full")[n-1:]/ss
        for i in range(1,n//2-1,2):
            val=ac[i]+ac[i+1]
            if val<=0:break
            tau+=val
    block=max(1,min(n//4,math.ceil(2*tau)))
    bm=x[:n//block*block].reshape(-1,block).mean(axis=1)
    err=max(bm.std(ddof=1)/np.sqrt(len(bm)),np.sqrt(2*tau*ss)/n)
    return dict(mean=float(mean),se=float(err),tau=float(tau),block=block,split=float(x[n//2:].mean()-x[:n//2].mean()))
def write_csv(path,rows):
    if not rows:return
    with path.open("w") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
@lru_cache(None)
def orbit_map(l):
    unique=vectors(l);index={r:i for i,r in enumerate(unique)}
    groups=[[] for _ in unique]
    for p in itertools.product(range(l),repeat=3):
        r=tuple(sorted((min(v,l-v) for v in p),reverse=True))
        if r[0]:groups[index[r]].append(np.ravel_multi_index(p,(l,l,l)))
    return groups
def correlations(lines,l):
    fft=np.fft.fftn(lines,axes=(1,2,3))
    a,b=fft[...,0],fft[...,1]
    both=np.fft.ifftn(b*b.conj(),axes=(1,2,3)).real.reshape(len(lines),-1)/l**3
    one=np.fft.ifftn(b*a.conj(),axes=(1,2,3)).real.reshape(len(lines),-1)/l**3
    return np.stack([(one if r==(1,0,0) else both)[:,ix].mean(axis=1) for ix,r in zip(orbit_map(l),vectors(l))],axis=1)
@lru_cache(None)
def models(l,w):
    vs=vectors(l);idx=tuple(np.array(vs).T)
    om=4*np.sin(np.pi*np.arange(l)/l)**2
    base=np.add.outer(np.add.outer(om,om),om);base[0,0,0]=np.inf
    mass=np.r_[0.,np.geomspace(.004,6,180)]
    model=[-np.fft.ifftn(1/(base+m*m)).real[idx] for m in mass]
    with (DATA/"green_sympy.csv").open() as f:
        saved=[r for r in csv.DictReader(f) if int(r["Ls"])==l and int(r["Lw"])==w]
    g4=-np.array([float(r["G4"]) for r in saved]);r=np.linalg.norm(vs,axis=1)
    if max(abs(model[0]+[float(o["G3"]) for o in saved]))>1e-13:raise ValueError("Green grid")
    return np.vstack([model,g4,r]),mass,r
def profile_interval(m,chi,threshold):
    ok=chi<=min(chi)+threshold;indices=np.flatnonzero(ok);a,b=indices[0],indices[-1]
    def root(i,j):
        y=chi-min(chi)-threshold
        return float(m[i]+(m[j]-m[i])*y[i]/(y[i]-y[j]))
    return [0. if a==0 else root(a,a-1),None if b==len(m)-1 else root(b,b+1)]
def correlated_fit(y,cov,X,masses,leave):
    size=len(y);one=np.ones(size);P=cho_solve(cho_factor(cov),np.eye(size))
    # Center each template to keep large-mass limits well conditioned.
    xref=X.mean(axis=1);X=X-xref[:,None];yref=y.mean();y=y-yref
    p1=P@one;py=P@y;px=X@P
    t=p1.sum();a=py.sum();b=px.sum(axis=1);c=y@py;d=px@y;e=(px*X).sum(axis=1)
    def regress(t,a,b,c,d,e):
        info=np.maximum(e-b*b/t,1e-100)
        coef=np.maximum(0,(d-a*b/t)/info);offset=(a-b*coef)/t
        chi=np.maximum(0,c-a*a/t-2*coef*(d-a*b/t)+coef*coef*info)
        return coef,offset,chi,1/np.sqrt(info)
    fit,off,chi,err=regress(t,a,b,c,d,e)
    n=len(masses);domains={"G3":[0],"G4":[n],"string":[n+1],"Yukawa":list(range(n))}
    out={}
    for name,domain in domains.items():
        j=domain[np.argmin(chi[domain])];parameters=3 if name=="Yukawa" else 2
        row=dict(coefficient=float(fit[j]),se=float(err[j]),offset=float(yref+off[j]-fit[j]*xref[j]),
                 chi2=float(chi[j]),dof=size-parameters,chi2_dof=float(chi[j]/(size-parameters)),
                 AIC=float(chi[j]+2*parameters),BIC=float(chi[j]+parameters*np.log(size)),points=size)
        if name=="Yukawa":
            row.update(mass=float(masses[j]),interval68=profile_interval(masses,chi[:n],1),
                interval95=profile_interval(masses,chi[:n],3.84146),profile_chi2=chi[:n].tolist())
        out[name]=row
    if leave:
        pi=np.diag(P);T=t-p1*p1/pi;A=a-p1*py/pi;B=b[:,None]-px*(p1/pi)
        C=c-py*py/pi;D=d[:,None]-px*(py/pi);E=e[:,None]-px*px/pi
        f,o,ch,_=regress(T,A,B,C,D,E)
        for name,domain in domains.items():
            jj=np.asarray(domain)[np.argmin(ch[domain],axis=0)];ii=np.arange(size)
            pull=(py-o[jj,ii]*p1-f[jj,ii]*px[jj,ii])/np.sqrt(pi)
            out[name]["loo_conditional_pull_rms"]=float(np.sqrt(np.mean(pull**2)))
            out[name]["loo_coefficient_range"]=[float(f[jj,ii].min()),float(f[jj,ii].max())]
            if name=="Yukawa":out[name]["loo_mass_range"]=[float(masses[jj].min()),float(masses[jj].max())]
    return out
def main():
    allfits=[];rows=[];layers=[];scaling=[]
    for c in ensembles():
        if c["kind"]!="static":continue
        folder=DATA/c["name"];l=c["ls"];w=c["lw"];lt=c["lt"];n=c["samples"]
        sector=load(folder/"sector.json");name=c["name"]
        full=np.fromfile(folder/"layers.bin").reshape(-1,w,2);production=full[-n:]
        for j in range(w):
            for a in range(2):
                layers.append(dict(name=name,w=j,orientation=a,burn_last_quarter=float(full[c["burn"]//c["stride"]*3//4:c["burn"]//c["stride"],j,a].mean()),**stat(production[:,j,a])))
        lines=np.memmap(folder/"lines.bin",dtype="<c16",mode="r",shape=(n,2,l,l,l,2))
        X,mass,r=models(l,w)
        for which in range(2):
            raw=correlations(lines[:,which],l);summ=[stat(a) for a in raw.T]
            mu=raw.mean(axis=0);se=np.array([s["se"] for s in summ])
            good=mu>3*se;v=np.full(len(r),np.nan);err=v.copy()
            v[good]=-np.log(mu[good])/lt;err[good]=se[good]/(lt*mu[good])
            for idx,coord in enumerate(vectors(l)):
                rows.append(dict(name=name,zone=("exterior" if which else "center"),x=coord[0],y=coord[1],z=coord[2],
                     R=r[idx],V=float(v[idx]) if good[idx] else None,Vse=float(err[idx]) if good[idx] else None,**summ[idx]))
            if which:continue
            for cut,label in [(r>=2,"R2"),(r>=max(2,c["h"]),"RH"),(r>max(1,c["h"]),"strict")]:
                ix=np.flatnonzero(cut&good)
                if len(ix)<6:continue
                bl=min(n//8,max(2,max(summ[i]["block"] for i in ix)))
                samples=raw[:n//bl*bl,ix].reshape(-1,bl,len(ix)).mean(axis=1)
                corr=np.corrcoef(samples,rowvar=False)
                for shrink in [.15,.35,.65]:
                    cov=((1-shrink)*corr+shrink*np.eye(len(ix)))*np.outer(err[ix],err[ix])
                    fits=correlated_fit(v[ix],cov,X[:,ix],mass,shrink==.35)
                    meta=dict(name=name,lt=lt,ls=l,lw=w,H=c["h"],beta=c["hi"],zero=sector["zero"],cut=label,
                              shrink=shrink,block=bl,blocks=len(samples),fits=fits)
                    allfits.append(meta)
                    if label=="RH" and shrink==.35:
                        g=fits["G3"];b=c["lo"]+(c["hi"]-c["lo"])*wall(np.arange(w),c["h"],w)
                        scaling.append(dict(name=name,zero=sector["zero"],H=c["h"],Ls=l,Lw=w,beta=c["hi"],
                          inverse_g2=1/g["coefficient"] if g["coefficient"]>0 else None,
                          se_inverse=g["se"]/g["coefficient"]**2 if g["coefficient"]>0 else None,
                          beta_sum=float(b.sum()),excess=float((b-c["lo"]).sum()),weighted=float(b@production[:,:,0].mean(axis=0)),
                          weighted_excess=float((b-c["lo"])@production[:,:,0].mean(axis=0)),
                          core_P=float(production[:,0,0].mean()),ext_P=float(production[:,w//2,0].mean())))
    write_csv(DATA/"static_potentials.csv",rows);write_csv(DATA/"layer_plaquettes.csv",layers)
    save(DATA/"static_fits.json",dict(mass_grid=mass.tolist(),rows=allfits));write_csv(DATA/"thickness.csv",scaling)
if __name__=="__main__":main()
