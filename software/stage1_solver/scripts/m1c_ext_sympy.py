"""Symbolic twist and free dispersion; construct the finite Wilson slab without fitting."""
import itertools
from math import sqrt
import numpy as np
import sympy as s
from m1c_ext_controls import write, spectra, window

def main():
    th=s.symbols("t:4",real=True)+(s.Integer(0),)
    drift=[]
    for m,n in itertools.combinations(range(5),2):
        link=s.symbols("a:4",real=True)
        angles=[link[j]-th[k] for j,k in enumerate((m,n,m,n))]
        signs=(1,1,-1,-1)
        drift.append(str(s.expand(sum(v*(x-y) for x,y,v in zip(angles,link,signs)))))
    v,p,mu=s.symbols("v p mu",positive=True,real=True)
    Q=s.Matrix([[mu,v*s.sin(p)],[v*s.sin(p),-mu]])
    e2=s.simplify((Q.H*Q)[0,0])
    recovered=s.simplify((e2-e2.subs(p,0))/s.sin(p)**2)
    if any(x!="0" for x in drift) or recovered!=v**2:raise RuntimeError("symbolic identities")
    rows=[]
    for h,out in itertools.product((4,6,8),(.3,1.87)):
        result=spectra(np.ones(24),np.ones(24),out-(out+1.1)*window(h))
        rows.append(dict(H=h,m_out=out,sigma=result["sigma"],class_of_fifth=result["momentum_class"][4],
                         difference_from_sine=result["sigma"][4]-sqrt(.5)))
    write("sympy.json",dict(twist_phase_changes=drift,weyl_symbol=str(e2),velocity_squared=str(recovered),free=rows))
if __name__=="__main__":main()
