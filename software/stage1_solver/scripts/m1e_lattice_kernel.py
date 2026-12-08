"""Full-spin Wilson normal resolvent traces reduced only after Clifford contraction."""
import numpy as np
from scipy.linalg import cholesky_banded, cho_solve_banded, eigh
from m1e_census import EPS, wall
from m1e_spectra import kinetic, factored_potential


def backgrounds(family,width,length,spacing):
    n=round(length/spacing)
    W,_,prof=wall(family,width,length,n)
    K,k2=kinetic(n,n,False)
    spectra={"z":(eigh(K+np.diag(spacing**2*(1-.99*W)),eigvals_only=True),
                  k2+spacing**2)}
    if prof is not None:
        val=eigh(K+np.diag(factored_potential(prof,1)),eigvals_only=True)
        val[0]=0.
        spectra["theta"]=(val,k2+spacing**2*.25*(1+EPS[width]/4))
    return spacing*(1.87-2.97*W),spectra


def apply_right(X,diag):
    return X*diag-np.roll(X,1,axis=1)-np.roll(X,-1,axis=1)


def trace2(X,Y):
    return np.einsum("ij,ji->",X,Y)


class Wilson:
    """Bandwidth-two permutation of cyclic H+; H- follows by spatial reflection."""
    def __init__(self,mass):
        self.mass=mass
        n=len(mass)
        self.order=np.r_[0,np.column_stack((np.arange(1,n//2),np.arange(n-1,n//2,-1))).ravel(),n//2]
        ix=np.argsort(self.order)
        i,j=ix, np.roll(ix,-1)
        self.offset=np.abs(i-j)
        self.column=np.minimum(i,j)
        self.eye=np.eye(n)
        self.undo=ix
        self.mirror=(-np.arange(n))%n
        self.k=2*np.pi*np.fft.fftfreq(n)

    def invariants(self,b,d):
        x=1+b+self.mass
        n=len(x)
        band=np.zeros((3,n))
        band[0]=(1+x*x+d)[self.order]
        band[self.offset,self.column]=-x
        ch=cholesky_banded(band,lower=True,check_finite=False)
        def solve(rhs):
            return cho_solve_banded((ch,True),rhs[self.order],check_finite=False)[self.undo]
        G=solve(self.eye)
        GM=apply_right(G,2*x+2)
        GL=GM-2*G
        G2=solve(G)
        X0=apply_right(G2,2*x+2)
        X1=apply_right(solve(GL.T),2*x+2)
        return np.array([2*np.log(ch[0]).sum(),G.trace(),GL.trace(),trace2(GM,GM),X0.trace(),
            G2.trace(),np.einsum("ij,ij->",G,G[np.ix_(self.mirror,self.mirror)]),
            trace2(X1,X1),trace2(X1,X0),trace2(X0,X0)])

    def hom(self,b,d,mass):
        x=1+b+mass
        c=np.cos(self.k)
        H=(x-1)**2+2*x*(1-c)+d
        L=2*(x-c)
        g=1/H
        m=L+2
        y=g*g*m
        return np.array([np.log(H).sum(),g.sum(),(g*L).sum(),((g*m)**2).sum(),y.sum(),
            (g*g).sum(),(g*g).sum(),((L*y)**2).sum(),(L*y*y).sum(),(y*y).sum()])


def contract(I,p):
    """One oriented (12|3) shear; pole-free for nonzero external IR mass."""
    sn=np.sin(p)
    c=np.cos(p)
    prod=(sn[...,1]*sn[...,2])**2
    pair=sn[...,1]**2+sn[...,2]**2
    e,g,gl,gm2,g2m,g2,cross,x11,x10,x00=np.moveaxis(I,-1,0)
    p0=-2*((2-c[...,1]-c[...,2])*gl+(pair+2*prod)*g-prod*gm2)
    sn3=sn[...,3]**2
    c3=c[...,3]
    orbital=prod*(-.5*sn3*(x11+4*c3*x10+4*c3*c3*x00)+c3*g2m+sn3*g2)
    spin=pair/4*c3**2*g2+(pair/4*sn3+prod*c3**2)*cross
    return np.stack((-2*e,p0,2*(orbital+spin)),axis=-1)

