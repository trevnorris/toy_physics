"""Complex-contour q² extraction avoiding real finite-difference cancellation."""
import numpy as np
from scipy.linalg import solve_banded
from m1e_lattice_kernel import Wilson,backgrounds,apply_right
from m1e_census import PRIMARY
from m1e_comparisons import csvrows
from m1e_response import write_csv


def kernel(m,p):
    helper=Wilson(m)
    n=len(m)
    def green(q):
        k=np.sin(p).astype(complex)
        k[3]=np.sin(p[3]+q)
        b=sum(1-np.cos(p[:3]))+1-np.cos(p[3]+q)
        x=1+b+m
        band=np.zeros((5,n),complex)
        band[2]=(1+x*x+k@k)[helper.order]
        band[2+helper.offset,helper.column]=-x
        band[2-helper.offset,helper.column+helper.offset]=-x
        G=solve_banded((2,2),band,np.eye(n)[helper.order],check_finite=False)[helper.undo]
        return G,k,b,x
    G,k,b,x=green(0.)
    GL=apply_right(G,2*x)
    R=(-np.arange(n))%n
    mirror=G[np.ix_(R,R)]
    t2=(k[1]*k[2])**2
    pair=k[1]**2+k[2]**2
    sg=(2-np.cos(p[1])-np.cos(p[2]))*GL.trace()+(pair+2*t2)*G.trace()
    def pair_kernel(q):
        GP,kp,bp,_=green(q)
        db,dk=bp-b,kp[3]-k[3]
        bm=np.einsum("ij,ji->",GL+(2+db)*G,apply_right(GP,2*x+2+db))
        odd=(pair/4*db**2+t2*dk**2)*np.sum(GP*mirror)
        even=pair/4*dk**2*np.sum(GP*G)
        return -2*(sg-t2*bm-odd-even)
    return pair_kernel


def main():
    rows=[]
    for r in csvrows("wilson_slope_checks.csv"):
        family=r["family"]
        s=float(r["s"])
        m,_=backgrounds(family,6,PRIMARY[family],s)
        p=np.fromstring(r["p"],sep=" ")
        f=kernel(m,p)
        expected=float(r["A_point_direct"])
        for n,radius in ((12,.075),(16,.05)):
            phase=np.exp(2j*np.pi*np.arange(n)/n)
            coefficient=np.mean(np.array([f(radius*z) for z in phase])/phase**2)/radius**2
            rows.append(dict(family=family,s=s,nodes=n,radius=radius,analytic=expected,
                cauchy_real=coefficient.real,cauchy_imag=coefficient.imag,
                abs_error=abs(coefficient-expected)))
    write_csv("wilson_slope_cauchy.csv",rows)
    if max(r["abs_error"] for r in rows)>=3e-7:
        raise ArithmeticError("Cauchy slope accuracy")


if __name__=="__main__":
    main()

