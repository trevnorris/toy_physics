"""Weighted periodic Hodge decomposition and normalized gauge-parameter test."""
import math
import numpy as np
from scipy.linalg import block_diag, eigh
from scipy.special import k0
from m1c_ext_controls import window
from m1e_response import write_csv


def finite_trace(values,reg):
    v=values[values>1e-11]
    if reg=="G":
        return -2*k0(2*np.sqrt(v)).sum()
    n=int(reg[-1])
    return sum((-1)**j*math.comb(n,j)*np.log(v+j).sum() for j in range(n+1))


def main():
    n=24
    beta=.45+.82*window(6)
    face=(beta+np.roll(beta,-1))/2
    B=np.diag(np.sqrt(face))@(np.roll(np.eye(n),1,axis=1)-np.eye(n))@np.diag(1/np.sqrt(beta))
    rows=[]
    for k in (0.,.43):
        H0=B.T@B+k*k*np.eye(n)
        h0,S=eigh(H0)
        H1=block_diag(*([H0]*4),B@B.T+k*k*np.eye(n))
        grad=np.vstack([1j*k*np.eye(n),np.zeros((3*n,n)),B])
        keep=h0>1e-11
        longitudinal=(grad@S[:,keep])/np.sqrt(h0[keep])
        proj=longitudinal@longitudinal.conj().T
        minspec=eigh(H1,eigvals_only=True)
        for xi in (.2,1.,3.):
            Hxi=H1+(1/xi-1)*(grad@grad.conj().T)
            scale=np.eye(5*n)+(np.sqrt(xi)-1)*proj
            normalized=scale@Hxi@scale
            spec=eigh(normalized,eigvals_only=True)
            for reg in ("PV2","PV3","G"):
                full=finite_trace(spec,reg)/2-finite_trace(h0,reg)
                transverse=finite_trace(minspec,reg)-finite_trace(h0,reg)
                residual=full-(transverse-finite_trace(h0,reg))/2
                matrix_error=np.max(abs(normalized-H1))
                if abs(residual)>1e-10 or matrix_error>2e-13:
                    raise ArithmeticError("gauge quartet")
                rows.append(dict(k=k,xi_gf=xi,regulator=reg,positive_scalar_rank=sum(keep),
                                 removed_scalar_zero=n-sum(keep),vector_harmonics=sum(minspec<=1e-11),
                                 normalized_determinant=full,residual=residual,matrix_error=matrix_error))
    write_csv("gauge_normalization.csv",rows)


if __name__=="__main__":
    main()
