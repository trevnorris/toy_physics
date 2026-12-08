"""Direct full-spin, off-diagonal momentum-transfer determinant test, also finite-q BZ."""
from itertools import product
from math import pi
import numpy as np
from scipy.linalg import block_diag, cho_factor, cho_solve
from m1c_ext_controls import reduced
from m1e_response import write_csv
from m1e_lattice_kernel import Wilson,backgrounds,apply_right

I2=np.eye(2)
Z2=np.zeros((2,2))
P=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1.,-1.])]
GAM=[np.block([[Z2,I2],[I2,Z2]])]+[np.block([[Z2,1j*s],[-1j*s,Z2]]) for s in P]


def matrices(p,m):
    n=len(m)
    S=np.roll(np.eye(n),1,axis=1)
    x=(1+sum(1-np.cos(p)))*np.eye(n)+np.diag(m)
    Y=block_diag(np.kron(I2,x-S.T),np.kron(I2,x-S))
    k=np.sin(p)
    gamma=lambda v:np.kron(sum(w*g for w,g in zip(v,GAM)),np.eye(n))
    eye=np.eye(4*n)
    D=Y+1j*gamma(k)
    V=-k[1]*k[2]*eye-.5j*gamma([0,k[2],k[1],0])
    V2=(2-np.cos(p[1])-np.cos(p[2]))*eye+.25j*gamma([0,k[1],k[2],0])
    return D,V,V2


def reduction_error(p,m,D):
    n=len(m)
    # The same spin rotation puts the two identical pinned 2N symbols on the diagonal.
    U=sum(np.sin(p[i])*GAM[i][:2,2:] for i in range(4))/np.linalg.norm(np.sin(p))
    V=block_diag(np.kron(I2,np.eye(n)),np.kron(U.conj().T,np.eye(n)))
    order=np.arange(4*n).reshape(2,2,n).transpose(1,2,0).ravel()
    transformed=(V.conj().T@D@V)[np.ix_(order,order)]
    old=reduced(p,m,np.ones(n),np.ones(n))
    return np.max(abs(transformed-block_diag(old,old)))


def pair_direct(p,q,m):
    D,V,V2=matrices(p,m)
    pp=p.copy()
    pp[3]+=q
    Dp,_,_=matrices(pp,m)
    G=lambda A:cho_solve(cho_factor(A.conj().T@A,lower=True),np.eye(len(A)))
    g,gp=G(D),G(Dp)
    U=Dp.conj().T@V+V.conj().T@D
    sg=D.conj().T@V2+V2.conj().T@D+2*V.conj().T@V
    return -.5*(np.trace(g@sg)-np.trace(gp@U@g@U.conj().T)).real,D


def pair_reduced(p,q,m):
    n=len(m)
    pp=p.copy()
    pp[3]+=q
    def one(v):
        k=np.sin(v)
        b=sum(1-np.cos(v))
        x=1+b+m
        S=np.roll(np.eye(n),1,axis=1)
        A=np.diag(x)-S
        h=A.T@A+(k@k)*np.eye(n)
        return cho_solve(cho_factor(h),np.eye(n)),x,b,k
    g,x,b,k=one(p)
    gp,_,bp,kp=one(pp)
    db=bp-b
    dk=kp[3]-k[3]
    prod=(k[1]*k[2])**2
    pair=k[1]**2+k[2]**2
    Lg=apply_right(g,2*x)
    scalar=np.einsum("ij,ji->",Lg+(2+db)*g,apply_right(gp,2*x+2+db))
    mir=(-np.arange(n))%n
    spin=(pair/4*db**2+prod*dk**2)*np.sum(gp*g[np.ix_(mir,mir)])
    spin+=pair/4*dk**2*np.sum(gp*g)
    return -2*((2-np.cos(p[1])-np.cos(p[2]))*Lg.trace()
               +(pair+2*prod)*g.trace()-prod*scalar-spin)


def main():
    rows=[]
    for family,length in (("W-M1c",24),("W-DSG-matched",96)):
        mass,_=backgrounds(family,6,length,1.)
        for src,m in (("slab",mass),("hom",np.full(length,1.87))):
            for p in (np.array([.6,-.39,.23,1.2]),np.array([.13,.05,-.07,.2])):
                for q in (0.,-.31,.31):
                    direct,D=pair_direct(p,q,m)
                    orbit=pair_reduced(p,q,m)
                    flat=reduction_error(p,m,D) if length==24 else ""
                    rows.append(dict(family=family,source=src,Lw=length,p=" ".join(map(str,p)),
                                     q=q,Pi_direct=direct,Pi_contracted=orbit,delta=direct-orbit,
                                     M1d_flat_max=flat))
    write_csv("wilson_vertices.csv",rows)
    if max(abs(r["delta"])/(1+abs(r["Pi_direct"])) for r in rows)>1e-11 or max(
            r["M1d_flat_max"] for r in rows if r["M1d_flat_max"]!="")>=1e-13:
        raise ArithmeticError("full-spin normal symbol or off-diagonal bubble mismatch")
    # Finite external momentum demonstrator on the native W-M1c geometry.
    # Positive octant for transverse directions, both signs for transferred direction.
    mass,_=backgrounds("W-M1c",6,24,1.)
    rows=[]
    for n in (4,8,12):
        x,w=np.polynomial.legendre.leggauss(n)
        v=pi*(x+1)/2
        w/=2
        sums=np.zeros(2)
        for i,j,k,l in product(range(n),repeat=4):
            p=np.array([v[i],v[j],v[k],v[l]])
            weight=w[i]*w[j]*w[k]*w[l]
            for a,m in enumerate((mass,np.full(24,1.87))):
                sums[a]+=weight*(pair_reduced(p,.31,m)+pair_reduced(p,-.31,m))/2
        rows.append(dict(family="W-M1c",H=6,Lw=24,q=.31,N_positive=n,Pi_slab=sums[0],
                         Pi_hom=sums[1],Pi_ex=sums[0]-sums[1],Gamma_eps2_per_V4_ex=(sums[0]-sums[1])/2))
    write_csv("wilson_finite_q.csv",rows)


if __name__=="__main__":
    main()

