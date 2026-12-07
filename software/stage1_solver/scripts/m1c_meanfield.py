"""Diagonalize all momentum classes of the smooth layer-wise tadpole operator."""
import itertools
import numpy as np
from m1c_common import DATA,ensembles,load,save,wall
def solve(c,layer,m):
    w=c["lw"];l=c["ls"];j=np.arange(w)
    if np.min(layer)<=0:raise ValueError("undefined real fourth root")
    parallel,normal=np.array(layer).T**.25
    onsite=.3-(.3-m)*wall(j,c["h"],w)
    def block(indices):
        p=2*np.pi*np.asarray(indices)/l
        a=np.zeros((2*w,2*w),np.complex128)
        diagonal=5+onsite-parallel*np.cos(p).sum()
        a[2*j,2*j]=a[2*j+1,2*j+1]=diagonal
        a[2*j,2*j+1]=a[2*j+1,2*j]=1j*parallel*np.linalg.norm(np.sin(p))
        a[2*j,2*((j-1)%w)]=-np.roll(normal,1)
        a[2*j+1,2*((j+1)%w)+1]=-normal
        return a
    spectrum=[]
    for k in itertools.combinations_with_replacement(range(l//2+1),4):
        sm=np.linalg.svd(block(k),compute_uv=False)
        spectrum.append((float(sm[-1]),k))
    def details(k):
        u,s,vt=np.linalg.svd(block(k))
        keep=np.abs(s-s[-1])<1e-11
        def profiles(vec):
            sq=np.mean(abs(vec.reshape(w,2,-1))**2,axis=2)
            dens=sq.sum(axis=1);ch=sq[:,0]-sq[:,1];x=(j+w//2)%w-w//2
            win=[abs(x-sgn*c["h"]//2)<=1 for sgn in [-1,1]]
            return dict(p=dens.tolist(),chirality=[float(ch[ix].sum()/dens[ix].sum()) for ix in win],
                      window_over_center=float(sum(dens[ix].sum() for ix in win)/(6*dens[0])),
                      peak_over_center=float(max(dens[ix].max() for ix in win)/dens[0]))
        return dict(k=list(k),sigma=float(s[-1]),spin_multiplicity=2*int(keep.sum()),
                    v=profiles(vt.conj().T[:,keep]),u=profiles(u[:,keep]))
    kmin=min(spectrum)[1]
    return dict(m=m,p0=details((0,0,0,0)),minimum=details(kmin),momentum_classes=len(spectrum),bz_sites=l**4)
def main():
    for c in ensembles():
        if c["kind"]!="wall":continue
        p=DATA/c["name"]
        a=load(p/f"links-{c['samples']}.audit.json")
        rows=[solve(c,np.array(a["layer"]),m) for m in [-.5,-.7,-.9,-1.1,-1.3,-1.5,-1.8]]
        save(p/"meanfield.json",rows)
if __name__=="__main__":main()
