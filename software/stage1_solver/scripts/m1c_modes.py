"""Hermitian two-sided Wilson singular-mode measurements on newly generated fields."""
import ctypes as ct
import sys
import numpy as np
from scipy.sparse.linalg import LinearOperator,eigsh
from m1c_common import DATA,RUN,ensembles,load,save,wall
from m1c_audit_links import fields

class Wilson:
    def __init__(self,c,links):
        self.n=4*c["lt"]**4*c["lw"]
        self.lib=ct.CDLL(str(RUN/"dirac.so"))
        ptr=ct.c_void_p
        self.lib.construct.argtypes=[ct.c_int,ct.c_int,ptr];self.lib.construct.restype=ptr
        self.lib.setmass.argtypes=[ptr,ptr];self.lib.multiply.argtypes=[ptr,ptr,ptr,ct.c_int]
        self.lib.release.argtypes=[ptr]
        self.h=self.lib.construct(c["lt"],c["lw"],np.ascontiguousarray(links).ctypes.data)
    def apply(self,v,sign):
        a=np.ascontiguousarray(v,np.complex128);b=np.empty_like(a)
        self.lib.multiply(self.h,a.ctypes.data,b.ctypes.data,sign)
        return b
    def mass(self,values):
        self.lib.setmass(self.h,np.ascontiguousarray(values,dtype=float).ctypes.data)
    def close(self):self.lib.release(self.h)
def density(vec,c):
    spin=abs(vec.reshape(c["lw"],-1,4))**2
    density=spin.sum(axis=(1,2));chir=spin[:,:,:2].sum(axis=(1,2))-spin[:,:,2:].sum(axis=(1,2))
    w=np.arange(c["lw"]);w=(w+c["lw"]//2)%c["lw"]-c["lw"]//2
    windows=[abs(w-sign*c["h"]//2)<=1 for sign in (-1,1)]
    p0=float(density[0])
    return dict(p=density.tolist(),chi_density=chir.tolist(),exterior=float(density[c["lw"]//2]),
        peak_over_center=float(max(density[ix].max() for ix in windows)/p0),
        window_over_center=float(sum(density[ix].sum() for ix in windows)/(6*p0)),
        chirality=[float(chir[ix].sum()/density[ix].sum()) for ix in windows])
def main(c,kind):
    folder=DATA/c["name"]; audit=load(folder/f"links-{c['samples']}.audit.json")
    if not load(folder/"sector.json")["zero"]:raise RuntimeError("coherent winding in primary fermion chain")
    links=fields(folder/audit["config"],c)
    if kind=="comp":links=links*np.exp(-1j*np.array(audit["twist"]))
    d=Wilson(c,links);n=d.n;del links
    rng=np.random.default_rng(c["seed"]+int(kind=="raw"));v0=rng.normal(size=n)+1j*rng.normal(size=n)
    v0/=np.linalg.norm(v0)
    witness=rng.normal(size=n)+1j*rng.normal(size=n);witness/=np.linalg.norm(witness)
    op=LinearOperator((n,n),matvec=lambda v:d.apply(d.apply(v,1),-1),dtype=np.complex128)
    eigencount=1 if c["kind"]=="cal" else 2
    def run(m):
        nonlocal v0
        m=round(float(m),5)
        dst=folder/f"{kind}-m{m:.3f}.json"
        if dst.exists():return load(dst)
        wf=wall(np.arange(c["lw"]),c["h"],c["lw"])
        d.mass(np.full(c["lw"],m) if c["kind"]=="cal" else .3-(.3-m)*wf)
        adj=abs(np.vdot(witness,d.apply(v0,1))-np.vdot(d.apply(witness,-1),v0))
        if adj>1e-10:raise ArithmeticError("adjoint identity")
        # A common row-major vector is required for the native stencil.
        ev,vs=eigsh(op,k=eigencount,which="SA",v0=v0,ncv=28,tol=3e-6)
        modes=[]
        for j in np.argsort(ev):
            v=vs[:,j];dv=d.apply(v,1);sigma=np.linalg.norm(dv);u=dv/sigma
            residual=np.linalg.norm(d.apply(u,-1)-sigma*v)
            if residual>8e-5 or not np.isfinite(residual):raise ArithmeticError("singular residual")
            row=dict(sigma=float(sigma),residual=float(residual))
            if c["kind"]=="wall":row.update(v=density(v,c),u=density(u,c))
            modes.append(row)
        v0=vs[:,np.argmin(ev)]+.1*witness
        v0/=np.linalg.norm(v0)
        rec=dict(m=m,kind=kind,adjoint=float(adj),modes=modes)
        save(dst,rec);return rec
    if c["kind"]=="cal":
        masses=np.linspace(.2,-2.8,16)
        rows=[run(m) for m in masses]
        for low,high in [(-1.25,.21),(-2.81,-1.25)]:
            best=min((r for r in rows if low<=r["m"]<=high),key=lambda r:r["modes"][0]["sigma"])["m"]
            for step in range(-4,5):
                m=round(best+.05*step,3)
                if -2.8<=m<=.2:run(m)
    else:
        for m in [-.5,-.7,-.9,-1.1,-1.3,-1.5,-1.8]:run(m)
    d.close()
if __name__=="__main__":main(ensembles()[int(sys.argv[1])],sys.argv[2])
