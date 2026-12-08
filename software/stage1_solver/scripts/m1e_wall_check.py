"""Verify the specified native-grid raw and factorized translation eigenvalues."""
import json
from math import ceil, log, pi, sqrt

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.linalg import eigh
from m1e_response import OUT, write_csv

PREPARATIONS=((4,"2.406822211831577"),(5.5,"1.013942052958411"),
              (6,"0.777552582864496"),(6.5,"0.600103364688852"),(8,"0.282029203549194"))
MA=.5


def symbols():
    y,e,h,w=sp.symbols("y e h w",positive=True)
    theta=2*sp.pi+4*sp.atan(y)
    speed=sp.sqrt((1+e/4)*y*y+e/4)
    def dw(f):
        return sp.diff(f,y)*speed
    f=dw(theta)
    potential=sp.cos(theta)+e*sp.cos(theta/2)/4
    g=sp.Function("g")
    a,b=sp.symbols("a b",positive=True)
    expr={
        "DSG_translation":sp.trigsimp(sp.expand_trig(dw(dw(f))/f-potential)),
        "raw_modified_equation":((2*g(w)-g(w+h)-g(w-h))/h**2).series(h,0,3).coeff(h,2)+sp.diff(g(w),w,4)/12,
        "factorized_zero_bond":sp.sqrt(a/b)*b-sp.sqrt(b/a)*a,
    }
    result={k:str(sp.factor(sp.simplify(v))) for k,v in expr.items()}
    if set(result.values())!={"0"}:
        raise ArithmeticError(result)
    (OUT/"wall_sympy.json").write_text(json.dumps(result,indent=2)+"\n")


def matrices(e,box):
    w=np.arange(box)-box//2
    amp=sqrt(e/(4+e))
    rate=MA*sqrt(1+e/4)
    def derivative(w):
        sech=1/np.cosh(rate*w)
        return 4*amp*rate*sech/(sech**2+amp**2*np.tanh(rate*w)**2)
    images=ceil(-log(1e-20)/(rate*box))
    f=sum(derivative(w+j*box) for j in range(-images,images+1))
    theta=2*pi+4*np.arctan(amp*np.sinh(rate*w))
    potential=MA**2*(np.cos(theta)+e/4*np.cos(theta/2))
    plus=np.roll(np.eye(box),1,axis=1)
    raw=2*np.eye(box)-plus-plus.T+np.diag(potential)
    q=np.sqrt(f/np.roll(f,-1))
    L=q[:,None]*plus-np.diag(1/q)
    vals,vec=eigh(raw,subset_by_index=[0,1])
    fact=eigh(L.T@L,subset_by_index=[0,1],eigvals_only=True)
    return dict(raw_e0=vals[0],raw_e1=vals[1],raw_translation_overlap=abs(vec[:,0]@f)/np.linalg.norm(f),
                raw_eigenpair_residual=np.linalg.norm(raw@vec[:,0]-vals[0]*vec[:,0]),
                fac_e0=fact[0],fac_e1=fact[1],L_translation_residual=np.linalg.norm(L@f)/np.linalg.norm(f),
                normal_spacing_over_a=1,periodized_images_each_side=images)


def variational_bound(bias,box):
    # Independent of the matrix construction and its trigonometric potential.
    # Sampling the infinite-line positive translation is a legitimate periodic trial vector.
    with mp.workdps(65):
        e=mp.mpf(bias)
        rate=mp.sqrt(1+e/4)/2
        amp=mp.sqrt(e/(4+e))
        ys=[amp*mp.sinh(rate*i) for i in range(-box//2,box//2)]
        f=[4*amp*rate*mp.cosh(rate*i)/(1+y*y) for i,y in zip(range(-box//2,box//2),ys)]
        v=[(1-8*y*y/(1+y*y)**2+e/4*(y*y-1)/(1+y*y))/4 for y in ys]
        kinetic=mp.fsum((f[(i+1)%box]-fi)**2 for i,fi in enumerate(f))
        potential=mp.fsum(vi*fi**2 for vi,fi in zip(v,f))
        return mp.nstr((kinetic+potential)/mp.fsum(fi*fi for fi in f),45)


def main():
    symbols()
    rows=[]
    for h,bias in PREPARATIONS:
        for box in (24,48,64,96,128):
            r=matrices(float(bias),box)
            bound=variational_bound(bias,box)
            for cutoff in (.5,1.,2.):
                raw=r["raw_e0"]/cutoff**2
                upper=float(bound)/cutoff**2
                if raw>upper+1e-13 or r["raw_eigenpair_residual"]>1e-13 or r["L_translation_residual"]>1e-13:
                    raise ArithmeticError("inconsistent spectrum")
                rows.append(dict(H_over_a=h,eps=bias,Lw_over_a=box,Lambda_a=cutoff,**r,
                                 native_Rayleigh_upper_a2=bound,Rayleigh_upper_over_Lambda2=upper,
                                 raw_e0_over_Lambda2=raw,abs_raw_pass=abs(raw)<1e-8,
                                 bound_excludes_threshold=upper < -1e-8))
    write_csv("translation_check.csv",rows)


if __name__=="__main__":
    main()
