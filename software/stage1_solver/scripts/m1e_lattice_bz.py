"""Analytic TT second variations integrated over the four-dimensional Brillouin zone.

Interpolation accelerates the two invariants b=sum(1-cos p), d=sum(sin^2 p).
No polarization or layer is removed from the Wilson determinant.
"""
import argparse
from itertools import combinations, combinations_with_replacement
from math import pi
import numpy as np
from numpy.polynomial.chebyshev import chebval2d
from numpy.polynomial.legendre import leggauss
from scipy.fft import dct
from scipy.linalg import cholesky_banded
from m1e_response import write_csv
from m1e_lattice_kernel import Wilson, backgrounds
from m1e_census import PRIMARY

EDGES = (1e-8,1e-6,1e-4,.001,.01,.05,.2,.5,1,1.5,2,3,4,5,6,7,8)
POW = np.array([0,1,1,2,2,2,2,4,4,4])
NAMES = ("energy_a4","Pi0_a4","A_a2")


def bounds(b):
    residual=b%2
    low=residual*(2-residual)
    return low,np.maximum(0,2*b-b*b/4-low)


def scalar_functions(spec,b,ir):
    slab,hom=spec
    def evals(v):
        x=2*b+v+ir**2
        return np.array([np.log(x).sum(),(1/x).sum(),(1/x**2).sum(),(1/x**4).sum()])
    ref=evals(hom)
    return np.r_[evals(slab)-ref,ref]


class Table:
    def __init__(self,mass,spectra,spacing,ir,only_energy):
        self.w=Wilson(mass)
        self.mass=mass
        self.spec=spectra
        self.ir=ir*spacing
        self.hom=1.87*spacing
        self.only_energy=only_energy
        self.powers=np.r_[POW,POW,*[np.tile([0,1,2,4],2) for s in spectra]]
        self.coeffs=[]
        self.errors=[]
        nx,ny=18,12
        xx,yy=(np.cos((np.arange(n)+.5)*pi/n) for n in (nx,ny))
        for lo,hi in zip(EDGES,EDGES[1:]):
            b=self.bnodes(lo,hi,xx)
            data=np.empty((nx,ny,len(self.powers)))
            for i,bi in enumerate(b):
                low,span=bounds(bi)
                for j,y in enumerate(yy):
                    d=low+.5*(1+y)*span
                    data[i,j]=self.raw(bi,d)*self.scale(bi,d)
            coeff=dct(dct(data,type=2,axis=0),type=2,axis=1)/(nx*ny)
            coeff[0,:,:]/=2
            coeff[:,0,:]/=2
            self.coeffs.append(coeff)
            for tx,ty in ((.17,.39),(-.69,.77)):
                bi=self.bnodes(lo,hi,tx)
                low,span=bounds(bi)
                d=low+(1+ty)*span/2
                true=self.raw(bi,d)*self.scale(bi,d)
                approx=chebval2d(tx,ty,coeff)
                self.errors.append(np.max(abs(true-approx)/(1+abs(true))))

    def bnodes(self,lo,hi,x):
        if hi<=.2:
            return np.exp(np.log(lo)+(1+x)*np.log(hi/lo)/2)
        return lo+(1+x)*(hi-lo)/2

    def scale(self,b,d):
        # Scalar propagators depend on the parallel lattice Laplacian 2b alone.
        return np.r_[np.tile((b*b+d+self.ir**2)**POW,2),
            np.tile((2*b+self.ir**2)**np.array([0,1,2,4]),2*len(self.spec))]

    def raw(self,b,d):
        q=d+self.ir**2
        if self.only_energy:
            x=1+b+self.mass
            band=np.zeros((3,len(x)))
            band[0]=(1+x*x+q)[self.w.order]
            band[self.w.offset,self.w.column]=-x
            a=np.zeros(10)
            a[0]=2*np.log(cholesky_banded(band,lower=True,check_finite=False)[0]).sum()
        else:
            a=self.w.invariants(b,q)
        h=self.w.hom(b,q,self.hom)
        if self.only_energy:
            h[1:]=0.
        return np.r_[a-h,h,*[scalar_functions(spec,b,self.ir) for spec in self.spec.values()]]

    def __call__(self,b,d):
        res=np.empty((len(b),len(self.powers)))
        if b.min()<EDGES[0] or b.max()>EDGES[-1]:
            raise ValueError("outside interpolation range")
        for lo,hi,coeff in zip(EDGES,EDGES[1:],self.coeffs):
            idx=(b>=lo)&(b<hi)
            if not idx.any():
                continue
            bi,di=b[idx],d[idx]
            xx=2*np.log(bi/lo)/np.log(hi/lo)-1 if hi<=.2 else 2*(bi-lo)/(hi-lo)-1
            low,span=bounds(bi)
            yy=2*(di-low)/span-1
            # At b near 0 or 8 the y interval shrinks quadratically.
            yy=np.clip(yy,-1.,1.)
            vals=chebval2d(xx,yy,coeff).T
            vals[:,:20]/=(bi**2+di+self.ir**2)[:,None]**np.tile(POW,2)
            vals[:,20:]/=(2*bi+self.ir**2)[:,None]**np.tile([0,1,2,4],2*len(self.spec))
            res[idx]=vals
        return res


def responses(p,table,spacing):
    c=np.cos(p)
    sn2=np.sin(p)**2
    b=(2*np.sin(p/2)**2).sum(axis=1)
    I=table(b,sn2.sum(axis=1))
    pair2=sn2.sum(axis=1)/2
    prod=(sn2.sum(axis=1)**2-(sn2**2).sum(axis=1))/12
    third=np.zeros(len(b))
    orbital=np.zeros((len(b),4))
    spin=np.zeros((len(b),2))
    for d in range(4):
        others=[i for i in range(4) if i!=d]
        pair=sum(sn2[:,i]*sn2[:,j] for i,j in combinations(others,2))/3
        v=sn2[:,others].sum(axis=1)/6
        u=sn2[:,d]
        k=c[:,d]
        third+=pair*u/4
        orbital[:,0]+=pair*k/4
        orbital[:,1]+=pair*u/4
        orbital[:,2]+=pair*u*k/4
        orbital[:,3]+=pair*u*k*k/4
        spin[:,0]+=v*k*k/4
        spin[:,1]+=(v*u+pair*k*k)/4
    vals=[]
    for off in (0,10):
        e,g,gl,gm2,g2m,g2,cross,x11,x10,x00=I[:,off:off+10].T
        p0=-2*(b/2*gl+(pair2+2*prod)*g-prod*gm2)
        A=2*(orbital[:,0]*g2m+(orbital[:,1]+spin[:,0])*g2+spin[:,1]*cross
             -.5*(orbital[:,1]*x11+4*orbital[:,2]*x10+4*orbital[:,3]*x00))
        vals.extend((-2*e/spacing**4,p0/spacing**4,A/spacing**2))
    for i,sec in enumerate(table.spec):
        mult=2 if sec=="z" else 1
        for off in (20+8*i,24+8*i):
            e,g,g2,g4=I[:,off:off+4].T
            vals.extend((mult*e/(2*spacing**4),mult*(b*g-4*prod*g2)/(2*spacing**4),
                         mult*4*third*g4/spacing**2,-mult*g/(2*spacing**2)))
    return np.array(vals).T


def integrate(table,spacing,n,duffy):
    x,w=leggauss(n)
    u=(x+1)/2
    w=w/2
    # Choose the maximum coordinate, symmetrize the other three axes.
    tuples=np.array(list(combinations_with_replacement(range(n),3)))
    v=u[tuples]
    perm=np.where(tuples[:,0]==tuples[:,2],1,
                  np.where((tuples[:,0]==tuples[:,1])|(tuples[:,1]==tuples[:,2]),3,6))
    weight=w[tuples].prod(axis=1)*perm
    total=0.
    for j,r in enumerate(u):
        if duffy:
            p=np.column_stack((pi*r*v,np.full(len(v),pi*r)))
            weights=4*r**3*w[j]*weight
        else:
            mask=tuples[:,2]<=j
            p=np.column_stack((pi*v[mask],np.full(mask.sum(),pi*r)))
            count=1+(tuples[mask]==j).sum(axis=1)
            weights=4*w[j]*weight[mask]/count
        total=total+weights@responses(p,table,spacing)
    return total


def main():
    p=argparse.ArgumentParser()
    p.add_argument("family",choices=PRIMARY)
    p.add_argument("width",type=float)
    p.add_argument("spacing",type=float)
    p.add_argument("--ir",type=float,default=0.)
    args=p.parse_args()
    family,width,s,ir=args.family,args.width,args.spacing,args.ir
    mass,spec=backgrounds(family,width,PRIMARY[family],s)
    energy_only=width!=6
    table=Table(mass,spec,s,ir,energy_only)
    rows=[]
    for n in (16,24,32,48):
        for name in ("tensor","Duffy"):
            vec=integrate(table,s,n,name=="Duffy")
            start=0
            for sector in ("psi",*spec.keys()):
                for ref in ("excess","hom"):
                    size=3 if sector=="psi" else 4
                    data=vec[start:start+size]
                    rows.append(dict(family=family,H=width,Lw=PRIMARY[family],s=s,mu_IR=ir,
                        method=name,N_par=n,sector=sector,reference=ref,energy_a4=data[0],
                        Pi0_a4=data[1] if not energy_only else "",
                        A_a2=data[2] if not energy_only else "",
                        A_coefficient_xi=data[3] if size==4 and not energy_only else "",
                        probe_scaled_interp_error=max(table.errors)))
                    start+=size
    write_csv(f"lattice_{family}_H{width:g}_s{s:g}_IR{ir:g}.csv",rows)


if __name__=="__main__":
    main()

