"""Independent direct differentiation of a finite-q transfer bubble at fixed momentum."""
import numpy as np
from scipy.linalg import cho_factor,cho_solve
from m1e_census import PRIMARY
from m1e_lattice_kernel import Wilson,backgrounds,contract
from m1e_vertices import pair_reduced,pair_direct
from m1e_response import write_csv


def orbital(p,m):
    n=len(m)
    b=sum(1-np.cos(p))
    k=np.sin(p)
    k3,c3=k[3],np.cos(p[3])
    x=1+b+m
    S=np.roll(np.eye(n),1,axis=1)
    A=np.diag(x)-S
    H=A.T@A+sum(k*k)*np.eye(n)
    G=cho_solve(cho_factor(H),np.eye(n))
    L=2*np.diag(x)-S-S.T
    M=L+2*np.eye(n)
    H1=k3*(L+2*c3*np.eye(n))
    H2=c3*L+2*c3*c3*np.eye(n)
    G1=-G@H1@G
    G2=-2*G1@H1@G-G@H2@G
    t2=(k[1]*k[2])**2
    v2=(k[1]**2+k[2]**2)/4
    rev=(-np.arange(n))%n
    spin=(v2*k3*k3+t2*c3*c3)*np.sum(G*G[np.ix_(rev,rev)])+v2*c3*c3*np.sum(G*G)
    raw=t2*(np.trace(G2@M@G@M)/2+2*k3*np.trace(G1@M@G)+c3*np.trace(G@G@M)+k3*k3*np.sum(G*G))
    return 2*(raw+spin),t2*np.trace(G1@M@G@M)


def main():
    rows=[]
    p=np.array([.31,-.48,.55,.72])
    d=np.array([0.,0.,0.,.0003])
    for fam,L in PRIMARY.items():
        for spacing in (1.,.5,.25):
            m,_=backgrounds(fam,6,L,spacing)
            exact,_=orbital(p,m)
            witness=pair_direct if spacing==1 else None
            def ker(q):
                return witness(p,q,m)[0] if witness else pair_reduced(p,q,m)
            v=ker(0.)
            estimates=[]
            for step in (.002,.001):
                estimates.append((ker(step)+ker(-step)-2*v)/(2*step**2))
            diff=(4*estimates[1]-estimates[0])/3
            invariant=Wilson(m).invariants(sum(1-np.cos(p)),sum(np.sin(p)**2))
            integrated=contract(invariant,p)[-1]
            primitive=lambda u:orbital(p+u*d,m)[1]
            boundary=(primitive(-2)-8*primitive(-1)+8*primitive(1)-primitive(2))/(12*d[-1])
            rows.append(dict(family=fam,Lw=L,H=6,s=spacing,actual_pair="full-spin" if witness else "exact contraction",
                p=" ".join(map(str,p)),A_point_direct=exact,A_finite_q=diff,transfer_difference=diff-exact,
                A_periodic_IBP_integrand=integrated,total_derivative=boundary,
                IBP_difference=exact-integrated-boundary))
    write_csv("wilson_slope_checks.csv",rows)
    if any(abs(r["transfer_difference"])>3e-7 or abs(r["IBP_difference"])>3e-8 for r in rows):
        raise ArithmeticError("pointwise q differentiation")


if __name__=="__main__":
    main()

