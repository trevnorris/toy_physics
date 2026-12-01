"""Declared 1PN canonical models; no production dependencies.
L_pair=V*[1+(a(v1^2+v2^2)+b v1.v2+c (n.v1)(n.v2))/c_ref^2]
       +d*G^2*m1*m2*(m1+m2)/(r^2*c_ref^2).
H_1PN=-L_1PN evaluated at Newtonian velocities, including free kinetic term.
"""
import sympy as s
import numpy as np

def coefficients(kind,kappa=-1,f=0,cs_over_c=1):
    if kind in ('S1','S2'):
        k=-1 if kind=='S1' else kappa
        return (k/2,.5/cs_over_c**2,-.5/cs_over_c**2,0.)
    if kind=='T2_EH':return (1.5,-3.5,-.5,-.5)
    if kind=='T2_lin_beta0':return (1.5,-3.5,-.5,.5)
    if kind=='T3b':return (1.5-2*f,-3.5+4*f,-.5,-.5*(1-f*f))
    raise ValueError(kind)

def canonical_functions():
    r=s.Matrix(s.symbols('rx ry rz',real=True));p=s.Matrix(s.symbols('px py pz',real=True));P=s.Matrix(s.symbols('Px Py Pz',real=True))
    m1,m2,G,cr=s.symbols('m1 m2 G c_ref',positive=True);aa,bb,cc,dd=s.symbols('a b c d',real=True)
    rad=s.sqrt(r.dot(r));v1=p/m1;v2=(P-p)/m2
    V=G*m1*m2/rad
    H=p.dot(p)/(2*m1)+(P-p).dot(P-p)/(2*m2)-V
    H-=(p.dot(p)**2/(8*m1**3)+(P-p).dot(P-p)**2/(8*m2**3)+V*(aa*v1.dot(v1)+aa*v2.dot(v2)+bb*v1.dot(v2)+cc*r.dot(v1)*r.dot(v2)/rad**2)+dd*G**2*m1*m2*(m1+m2)/rad**2)/cr**2
    yy=list(r)+list(p);pars=list(P)+[m1,m2,G,cr,aa,bb,cc,dd]
    rhs=s.Matrix([s.diff(H,q) for q in p]+[-s.diff(H,q) for q in r]+[s.diff(H,q) for q in P])
    acc=rhs[:3,0].jacobian(yy)*rhs[:6,0]
    return s.lambdify((yy,pars),H,'numpy',cse=True),s.lambdify((yy,pars),rhs,'numpy',cse=True),s.lambdify((yy,pars),acc,'numpy',cse=True)
