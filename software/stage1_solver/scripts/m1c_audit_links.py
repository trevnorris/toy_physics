"""Independently quantize every plane and verify the global twist on saved link fields."""
import itertools
import sys
import numpy as np
from m1c_common import DATA,ensembles,save
def fields(path,c):
    return np.fromfile(path,"<c16").reshape(c["lw"],c["ls"],c["ls"],c["ls"],c["lt"],5)
def product(u,m,n):
    a,b=u[...,m],u[...,n]
    return a*np.roll(b,-1,axis=4-m)*np.conj(np.roll(a,-1,axis=4-n)*b)
def inspect(c,path):
    links=fields(path,c)
    dim=links.shape[:5][::-1]
    directions=range(5) if c["kind"]=="cal" else range(4)
    w=np.arange(c["lw"]);core=2*np.minimum(w,len(w)-w)<c["h"] if c["h"] else np.ones(len(w),bool)
    def loops(u):
        results=[]
        for m in directions:
            lines=u[...,m].prod(axis=4-m)
            results.append(lines.mean() if m==4 else lines[core].mean())
        return np.asarray(results)
    raw=loops(links)
    angles=np.zeros(5)
    for m,z in enumerate(raw):
        if abs(z)<1e-13:raise ValueError("indeterminate loop phase")
        angles[m]=np.angle(z)/dim[m]
    rotated=links*np.exp(-1j*angles)
    after=loops(rotated)
    err=0.;quant=0.;layer=np.zeros((c["lw"],2));sectors={};flux={};coherent=[]
    for m,n in itertools.combinations(range(5),2):
        p=product(links,m,n)
        err=max(err,float(np.max(abs(p-product(rotated,m,n)))))
        layer[:,int(n==4)]+=p.real.reshape(c["lw"],-1).mean(axis=1)/(4 if n==4 else 6)
        axes=4-m,4-n
        unit=np.angle(p).sum(axis=axes)/(2*np.pi)
        q=np.rint(unit).astype(np.int16);quant=max(quant,float(abs(q-unit).max()))
        key='txyzw'[m]+'txyzw'[n];flux[key]=q
        # Check each slice in each spectator direction, including individual w layers.
        spectator=[k for k in (4,3,2,1,0) if k not in (m,n)]
        modal=[]
        for axis,sp in enumerate(spectator):
            for j,row in enumerate(np.moveaxis(q,axis,0)):
                labels,counts=np.unique(row,return_counts=True);i=np.argmax(counts)
                if labels[i] and counts[i]>=.8*row.size:
                    modal.append([sp,j,int(labels[i]),int(counts[i]),row.size])
        if modal:coherent.append(key)
        sectors[key]=dict(nonzero=int(np.count_nonzero(q)),planes=q.size,coherent=modal)
    phase_err=float(np.max(abs(np.angle(after))))
    if err>=1e-13 or phase_err>=1e-12 or quant>1e-10:raise RuntimeError("flux or twist verification failed")
    np.savez_compressed(path.with_suffix(".flux.npz"),**flux)
    record=dict(config=path.name,twist=angles.tolist(),raw_phase=np.angle(raw).tolist(),raw_magnitude=abs(raw).tolist(),
        post_phase=np.angle(after).tolist(),max_plaquette_change=err,max_phase=phase_err,quantization_error=quant,
        sectors=sectors,coherent=coherent,layer=layer.tolist())
    save(path.with_suffix(".audit.json"),record)
    return record
def main(c):
    folder=DATA/c["name"]; rows=[inspect(c,p) for p in sorted(folder.glob("links-*.bin"),key=lambda p:int(p.stem.split("-")[1]))]
    if len(rows)!=(5 if c["kind"]=="static" else 2):raise RuntimeError("snapshot count")
    save(folder/"sector.json",dict(checkpoints=[r["config"] for r in rows],zero=all(not r["coherent"] for r in rows),
        peak_invariance_error=max(r["max_plaquette_change"] for r in rows),peak_phase=max(r["max_phase"] for r in rows)))
if __name__=="__main__":main(ensembles()[int(sys.argv[1])])
