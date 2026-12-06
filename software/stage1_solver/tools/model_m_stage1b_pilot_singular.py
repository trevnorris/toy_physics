"""Unquenched dynamics are excluded. Solve the squared Wilson operator on saved links."""
import concurrent.futures
import ctypes as ct
import itertools
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import numpy as np
from scipy.sparse.linalg import LinearOperator,eigsh

data=Path("research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation")
scratch=Path("_scratch/s11c/model-m-stage1b-cont")
tools=Path(__file__).parent
def jsonfile(path,obj):path.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")
def profile(w):
    x=(np.arange(w)+w/2)%w-w/2
    z=np.arcsinh(3.)*np.tan(np.pi*x/w)/np.tan(np.pi*3/w)
    f=1/(1+(np.sinh(np.clip(z,-50,50))/3)**2)
    return x,1-2*f
def flat(l,w,u):
    x,coeff=profile(w)
    s=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1]),1j*np.eye(2)]
    g=[np.block([[np.zeros((2,2)),a],[a.conj().T,np.zeros((2,2))]]) for a in s]
    gw=np.diag([1,1,-1,-1]);eye=np.eye(4)
    forward=np.roll(np.eye(w),1,axis=1);back=forward.T
    base=np.kron(np.diag(1+u*coeff),eye)-np.kron(forward,(eye-gw)/2)-np.kron(back,(eye+gw)/2)
    # Hypercubic permutations and sign flips are unitary equivalences preserving the gap.
    best=math.inf;winning=None
    for tup in itertools.combinations_with_replacement(range(l//2+1),4):
        p=2*np.pi*np.array(tup)/l
        matrix=base+np.kron(np.eye(w),eye*np.sum(1-np.cos(p))+1j*sum(np.sin(v)*a for v,a in zip(p,g)))
        lam=np.linalg.eigvalsh(matrix.conj().T@matrix)[0]
        if lam<best:best=lam;winning=tup;winner=matrix.copy()
    ev,vec=np.linalg.eigh(winner.conj().T@winner)
    mask=ev<ev[0]+1e-10
    v=vec[:,mask];left=winner@v/np.sqrt(ev[mask])
    def subprofiles(vectors):
        weights=np.mean(np.abs(vectors.reshape(w,4,-1))**2,axis=2)
        return weights.sum(axis=1),weights[:,:2].sum(axis=1)-weights[:,2:].sum(axis=1)
    vw,vc=subprofiles(v);uw,uc=subprofiles(left)
    return dict(kind="flat",m1=u,sigma=float(np.sqrt(ev[0])),multiplicity=int(mask.sum()),
        momentum=list(winning),v_density=vw.tolist(),u_density=uw.tolist(),**contrast(x,vw,vc,uw,uc))
def contrast(x,vw,vc,uw,uc):
    out={}
    for label,r in [("left",abs(x+3)<=1.01),("right",abs(x-3)<=1.01)]:
        for who,weight,chir in [("v",vw,vc),("u",uw,uc)]:
            prob=float(weight[r].sum());out[who+"_"+label+"_weight"]=prob
            out[who+"_"+label+"_chirality"]=float(chir[r].sum()/prob)
    return out
class Wilson:
    def __init__(self,l,w,links):
        self.lib=ct.CDLL(str((scratch/"dirac.so").resolve()));lib=self.lib
        lib.construct.argtypes=[ct.c_int,ct.c_int,ct.c_void_p];lib.construct.restype=ct.c_void_p
        lib.setmass.argtypes=[ct.c_void_p,ct.c_void_p];lib.multiply.argtypes=[ct.c_void_p,ct.c_void_p,ct.c_void_p,ct.c_int]
        lib.release.argtypes=[ct.c_void_p]
        self.h=lib.construct(l,w,links.ctypes.data);self.n=4*l**4*w;self.w=w
    def set(self,m):
        vals=np.ascontiguousarray(m,dtype=np.float64);self.lib.setmass(self.h,vals.ctypes.data)
    def apply(self,x,sign):
        a=np.ascontiguousarray(x,dtype=np.complex128);b=np.empty_like(a)
        self.lib.multiply(self.h,a.ctypes.data,b.ctypes.data,sign);return b
    def H(self,x):return self.apply(self.apply(x,1),-1)
    def close(self):self.lib.release(self.h)
def solve(job):
    kind,l,w,cfg,masses,which=job;links=np.fromfile(cfg,np.complex128)
    if links.size!=l**4*w*5:raise ValueError(str(cfg))
    d=Wilson(l,w,links);x,wall=profile(w);n=d.n
    rng=np.random.default_rng(20261206)
    v0=rng.normal(size=n)+1j*rng.normal(size=n);v0/=np.linalg.norm(v0)
    op=LinearOperator((n,n),dtype=np.complex128,matvec=d.H)
    adj=None; rows=[]
    for num,m in enumerate(masses):
        d.set(m*wall if which=="profile" else np.full(w,m))
        if adj is None:
            r=rng.normal(size=n)+1j*rng.normal(size=n);r/=np.linalg.norm(r)
            adj=float(abs(np.vdot(r,d.apply(v0,1))-np.vdot(d.apply(r,-1),v0)))
            if adj>1e-11:raise ValueError("adjoint identity")
        ne=2 if which=="profile" else 1
        ev,vec=eigsh(op,k=ne,which="SA",v0=v0,ncv=24,tol=2e-6)
        order=np.argsort(ev);ev=ev[order];v=vec[:,order[0]]
        dv=d.apply(v,1);sigma=np.linalg.norm(dv);left=dv/sigma
        err=float(np.linalg.norm(d.apply(left,-1)-sigma*v))
        if not np.isfinite(err) or err>1e-4:raise ArithmeticError("singular residual")
        rec=dict(kind=kind,L=l,W=w,file=str(cfg.relative_to(data)),mode=which,m=m,
                 sigma=float(sigma),singular_values=np.sqrt(np.maximum(0,ev)).tolist(),
                 residual=err,adjoint_error=adj)
        if which=="profile":
            def prof(q):
                weight=(abs(q.reshape(w,-1,4))**2).sum(axis=1)
                return weight.sum(axis=1),weight[:,:2].sum(axis=1)-weight[:,2:].sum(axis=1)
            vw,vc=prof(v);uw,uc=prof(left)
            rec.update(v_density=vw.tolist(),u_density=uw.tolist(),**contrast(x,vw,vc,uw,uc))
        rows.append(rec)
        v0=v+.08*(rng.normal(size=n)+1j*rng.normal(size=n))/math.sqrt(2*n)
        # Store each converged point so a genuine solver failure leaves its evidence.
        jsonfile(data/"singular"/(cfg.parent.name+"-"+cfg.stem+"-"+which+".json"),rows)
    d.close()
def main():
    stage=sys.argv[1]
    tr=json.loads((data/"transition.json").read_text())
    if stage=="prepare":
        (data/"singular").mkdir(exist_ok=False);(data/"scanboxes").mkdir(exist_ok=False)
        subprocess.run(["g++","-O3","-march=native","-std=c++17","-shared","-fPIC",str(tools/"model_m_stage1b_pilot_dirac.cpp"),"-o",str(scratch/"dirac.so")],check=True)
        exe=(scratch/"scanbox").resolve()
        subprocess.run(["g++","-O3","-march=native","-std=c++17",str(tools/"model_m_stage1b_pilot_scanbox.cpp"),"-o",str(exe)],check=True)
        def generate(arg):
            l,h,kind,bet=arg
            name=data/"scanboxes"/f"{kind}-{l}-{h}"
            subprocess.run([str(exe),str(l),str(h),str(bet),str(17823+l*17+h+int(bet*100)),str(name)],check=True)
        with concurrent.futures.ThreadPoolExecutor(max_workers=min(8,len(os.sched_getaffinity(0)))) as pool:
            list(pool.map(generate,[(l,h,k,tr["hybrid_beta_"+s]) for l in [4,6] for h in [0,1]
                            for k,s in [("conf","out"),("coul","in")]]))
        jsonfile(data/"flat.json",[flat(6,16,u) for u in [.1,.2,.4]])
        return
    jobs=[]
    if stage=="profile":
        for folder in sorted(data.glob("box-6-16-*")):
            for path in sorted(folder.glob("config-*.bin")):
                kind="conf" if "-0-" in folder.name else ("coul" if "--1-" in folder.name else "slab")
                jobs.append((kind,6,16,path,[.1,.2,.4],"profile"))
    elif stage=="scan":
        for path in sorted((data/"scanboxes").glob("*.bin")):
            kind,ll,hot,index=path.stem.split("-"); l=int(ll)
            # Coarse scan and a denser physical interval. Large volume checks masses spanning
            # the near-wall interval and the first candidate minimum.
            if l==4: masses=[.2,0.,-.2,-.4,-.6,-.8,-1.,-1.25,-1.5,-1.75,-2.,-2.5,-3.]
            else: masses=[.2,0.,-.2,-.4,-.6,-.8,-1.,-1.5,-2.]
            jobs.append((kind,l,l,path,masses,"scan"))
    else:raise ValueError(stage)
    with concurrent.futures.ProcessPoolExecutor(max_workers=min(6,len(os.sched_getaffinity(0)))) as pool:
        list(pool.map(solve,jobs))
    print(stage,"configurations",len(jobs),flush=True)
if __name__=="__main__":main()
