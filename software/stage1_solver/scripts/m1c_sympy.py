"""Fourier eigenfunctions, twist cancellation, Wilson zeros and affine matching in SymPy."""
import csv
import itertools
import sympy as s
import numpy as np
from m1c_common import DATA,save,vectors

def main():
    ans={}
    z=s.symbols("z",nonzero=True)
    for size in [12,16,24]:
        geometric=sum(z**j for j in range(size))
        if s.cancel((z**size-1)/(z-1)-geometric)!=0 or geometric.subs(z,1)!=size:raise ValueError("character sum")
    for d in (3,4):
        zs=s.symbols(f"z:{d}",nonzero=True)
        symbol=sum(2-v-1/v for v in zs)
        multiplier=sum((1-v)*(1-1/v) for v in zs)
        if s.cancel(symbol/multiplier)!=1:raise ValueError("circulant inverse")
        ans[f"laplacian_{d}"]=str(symbol)
    a,b,A,B,u,v=s.symbols("a b A B u v", nonzero=True)
    plaq=lambda a,b,A,B:a*B/(A*b)
    ans["plaquette_ratio"]=str(s.cancel(plaq(a*u,b*v,A*u,B*v)/plaq(a,b,A,B)))
    n=s.symbols("L",integer=True,positive=True)
    ans["closed_line_ratio"]=str(s.product(u,(s.Symbol("j"),1,n)))
    m,r,t=s.symbols("m r t")
    for count in (0,1):
        corner=m+r*sum(1-t*s.cos(p) for p in [s.pi]*count+[0]*(5-count))
        ans["mass_"+str(count)]=str(s.solve(corner,m)[0].expand())
    N,bare,psi,sl,crit,E,K,e,k,eps=s.symbols("N bare psi sl crit E K e k eps")
    ans["boundary"]=str(s.solve(s.Eq(bare+psi+sl*N,crit),N)[0])
    first,half=s.symbols("first half")
    ans["match"]=[str(x) for x in s.linsolve([half+E+e*N-eps,
        first+half/4+K+k*N-(1+eps/4)],(first,half))]
    data=[]
    for l in (12,16):
        for w in (16,24):
            vals=[float(s.N(4*s.sin(s.pi*j/l)**2,40)) for j in range(l)]
            base=np.add.outer(np.add.outer(vals,vals),vals);spec3=np.zeros_like(base)
            np.divide(1,base,out=spec3,where=base>0)
            g3=np.fft.ifftn(spec3).real
            elem=np.array([float(s.N(4*s.sin(s.pi*j/w)**2,40)) for j in range(w)])
            full=base[...,None]+elem;inv=np.zeros_like(full);np.divide(1,full,out=inv,where=full>0)
            g4=np.fft.ifftn(inv).real
            for arr in (g3,g4):
                delta=2*arr.ndim*arr-sum(np.roll(arr,step,axis=ax) for ax in range(arr.ndim) for step in [-1,1])
                delta.flat[0]-=1
                if abs(delta+1/arr.size).max()>1e-13:raise ValueError("numerical Poisson")
            for xyz in vectors(l):data.append((l,w,*xyz,g3[xyz],g4[xyz+(0,)]))
    with (DATA/"green_sympy.csv").open("w") as f:
        wr=csv.writer(f);wr.writerow(["Ls","Lw","x","y","z","G3","G4"]);wr.writerows(data)
    save(DATA/"sympy.json",ans)
if __name__=="__main__":main()
