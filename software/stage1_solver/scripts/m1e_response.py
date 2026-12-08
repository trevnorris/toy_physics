"""Metric/contact algebra and independent integrated TT determinant validation."""
import csv
import json
import math
from pathlib import Path

import mpmath as mp
import sympy as sp

ROOT=Path(__file__).resolve().parents[3]
OUT=ROOT/"research/pde_ledger_v3/_measurements/model_m_stage1e_data"


def write_csv(name, rows):
    with (OUT/name).open("x") as f:
        writer=csv.DictWriter(f,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def algebra():
    s,q,a,p,b,xi=sp.symbols("s q a p b xi",real=True)
    t,z=sp.symbols("t z",real=True)
    shear=sp.Matrix([[sp.cosh(t),sp.sinh(t)],[sp.sinh(t),sp.cosh(t)]])
    inverse_frame=shear.subs(t,-t/2)
    results={}
    def check(key,lhs,rhs):
        delta=sp.simplify(sp.trigsimp(lhs-rhs))
        if delta!=0:
            raise ArithmeticError(f"{key}: {delta}")
        results[key]={"computed":str(lhs),"expected":str(rhs),"difference":str(delta)}
    check("unit_measure",shear.det(),1)
    check("inverse_frame",sum(map(lambda x:sp.trigsimp(x)**2,inverse_frame*shear*inverse_frame-sp.eye(2))),0)
    # Intrinsic slices are flat. The mixed second fundamental form is g^-1 g'/2.
    u,v=sp.symbols("t1 t2",real=True)
    shape=sp.simplify(shear.inv()*shear.diff(t)*u/2)
    R=-2*sp.diff(sp.trace(shape),u)*v-sp.trace(shape)**2-sp.trace(shape*shape)
    check("R5_equals_R4",R,-u**2/2)
    # In diagonalized transverse axes the only nonzero connection forms are
    # omega_(i 3) = k_i e^i. Contract actual Clifford matrices.
    X=sp.Matrix([[0,1],[1,0]])
    Y=sp.Matrix([[0,-sp.I],[sp.I,0]])
    Z=sp.diag(1,-1)
    gam=[sp.kronecker_product(X,X),sp.kronecker_product(X,Y),sp.kronecker_product(X,Z),sp.kronecker_product(Y,sp.eye(2))]
    connection=sum((k*gam[i]*(gam[i]*gam[3]-gam[3]*gam[i])/4 for i,k in ((1,u/2),(2,-u/2))),sp.zeros(4))
    check("spin_connection",sum(abs(x)**2 for x in connection),0)
    check("stress_vertex",(shear.inv().diff(t).subs(t,0)*sp.Matrix([p,b])).dot(sp.Matrix([p,b]))/2,-p*b)
    A=sp.symbols("A",positive=True)
    check("EH_normalization",sp.diff(2*(-A*R).subs(u,q),q,2)/2,A)
    # Rotate parallel coordinates by 45 degrees, so the shear has principal
    # axes ± and flat scalar H' = p_minus² - p_plus².
    hp=b*b-p*p
    hpp=p*p+b*b
    def moment(poly):
        answer=0
        for (i,j),coef in sp.Poly(poly,p,b).terms():
            if i%2==0 and j%2==0:
                answer+=coef*sp.factorial2(i-1)*sp.factorial2(j-1)/(2*s)**((i+j)//2)
        return sp.factor(answer)
    shift=1-s*a*(1-a)*q*q
    def combine(seagull,bubble):
        return sp.expand(seagull-s*sp.integrate(shift*bubble,(a,0,1)))
    def check_response(name,sg,bub,eta,expected):
        expr=eta*combine(sg,bub)
        check(name+"_Pi0",expr.subs(q,0),0)
        check(name+"_A",expr.coeff(q,2),expected)
    check_response("scalar",moment(hpp)-xi*q*q,moment(hp**2),1,sp.Rational(1,6)-xi)
    db=(-gam[1]*p+gam[2]*b)/2
    dd=(gam[1]*p+gam[2]*b)/4
    kinetic=gam[1]*p+gam[2]*b
    d1=hp*sp.eye(4)+q*gam[3]*db
    d2=kinetic*dd+dd*kinetic+2*db*db
    check_response("Dirac",moment(sp.trace(d2)),moment(sp.trace(d1.H*d1)),-1,sp.Rational(1,3))
    def rotation(i):
        J=sp.zeros(4)
        J[i,3],J[3,i]=1,-1
        return J
    j1,j2=rotation(1),rotation(2)
    om=p*j1-b*j2
    ric=sp.diag(0,1,-1,0)/2
    v1=hp*sp.eye(4)+q*om+q*q*ric
    # The connection-squared seagull and trace Ricci both enter the frame operator.
    vsg=4*moment(hpp)+q*q*(-sp.trace(j1*j1+j2*j2)/2-1)
    vbu=moment(sp.trace(v1.T*v1))
    check_response("Maxwell",vsg-2*moment(hpp),vbu-2*moment(hp**2),1,-sp.Rational(2,3))
    check_response("Proca",vsg-moment(hpp),vbu-moment(hp**2),1,-sp.Rational(1,2))
    # Hodge exact spectrum normalized on each exact 1-form d f/sqrt(lambda).
    lam,gf=sp.symbols("lambda gf",positive=True)
    check("longitudinal",sp.log(lam/gf)/2+sp.log(gf)/2-sp.log(lam),-sp.log(lam)/2)
    d,mu,rho=sp.symbols("d mu rho",positive=True)
    check("TT_spectral_weight",-sp.diff(rho/(d+mu),d).subs(d,0)/2,rho/(2*mu**2))
    check("AZ_spectral_weight",8*sp.diff(rho/(d+mu),d).subs(d,0)/96,-rho/(12*mu**2))
    y=sp.symbols("y",positive=True)
    trace=(y+(1-6*xi)/2)**2*sp.sqrt(1-4*y)
    check("massless_improved_trace",trace.subs({xi:sp.Rational(1,6),y:0}),0)
    az=sp.factor(sp.diff(trace,y).subs(y,0)/3)
    check("AZ_scalar_log",az,(1-36*xi**2)/6)
    check("contact_difference",sp.Rational(1,6)-xi-az,xi*(6*xi-1))
    check("contact_3_over_16",(xi*(6*xi-1)).subs(xi,sp.Rational(3,16)),sp.Rational(3,128))
    check("AZ_Dirac_log",sp.diff(y*(1-4*y)**sp.Rational(3,2),y).subs(y,0)/3,sp.Rational(1,3))
    for n,target in ((2,4),(3,sp.Rational(64,27))):
        check(f"PV{n}_moment",sum((-1)**j*sp.binomial(n,j)*j*sp.log(j) for j in range(1,n+1)),sp.log(target))
    zeta=sp.symbols("zeta",positive=True)
    # Change x=1/y and use the integral representation of K_1.
    yp=sp.sqrt(zeta)*sp.exp(u)
    ym=sp.sqrt(zeta)*sp.exp(-u)
    integrand=sp.exp(-y-zeta/y)
    folded=integrand.subs(y,yp)*yp+integrand.subs(y,ym)*ym
    check("G_moment",folded,(2*sp.sqrt(zeta)*sp.cosh(u)*sp.exp(-2*sp.sqrt(zeta)*sp.cosh(u))).rewrite(sp.exp))
    check("G_massless",sp.integrate(sp.exp(-y),(y,0,sp.oo)),1)
    return results


def route_one(window,m,sector,xi):
    d=m*m
    if window=="G":
        F=2*m*mp.besselk(1,2*m) if m else 1
    else:
        n=int(window[-1])
        F=sum((-1)**j*math.comb(n,j)*(d+j)*mp.log(d+j) for j in range(n+1) if d+j)
    weights={"scalar":mp.mpf(1)/6-xi,"Dirac":mp.mpf(1)/3,"Maxwell":-mp.mpf(2)/3}
    return weights[sector]*F


def route_two(window,m,sector,xi):
    # Keep proper time and Feynman fraction in the seagull/bubble calculation.
    # Remove the common zero-momentum integrand before integrating PV2.
    def at_fraction(u):
        if sector=="scalar":
            return u*(1-u)-xi
        if sector=="Dirac":
            return -(4*u*(1-u)-1)
        return 1-2+(4-2)*u*(1-u)
    angular=mp.quad(at_fraction,[0,1])
    # y=1/s removes the infinite massless proper-time tail exactly.
    def integrand(y):
        if not y:
            return mp.mpf(0) if m else angular
        window_value=mp.exp(-y) if window=="G" else (-mp.expm1(-1/y))**int(window[-1])
        return angular*window_value*mp.exp(-m*m/y)
    return mp.quad(integrand,[0,mp.mpf(".01"),1,mp.inf])


def validation():
    rows=[]
    for regulator in ("PV2","PV3","G"):
        for sector,xis,masses in (("scalar",("0","1/6","3/16"),("0",".1",".5","1","2")),
                                  ("Dirac",("0",),("0",".1",".5","1","2")),
                                  ("Maxwell",("0",),("0",))):
            for text in xis:
                for mass in masses:
                    values=[]
                    for precision in (24,43):
                        with mp.workdps(precision):
                            xi=mp.mpf(text)
                            m=mp.mpf(mass)
                            a1=route_one(regulator,m,sector,xi)
                            a2=route_two(regulator,m,sector,xi)
                            residual=abs(a2-a1)
                            values.append(a2)
                    with mp.workdps(43):
                        error=abs(values[0]-values[1])
                        if residual>mp.mpf("1e-11")+mp.mpf("1e-10")*abs(a1):
                            raise ArithmeticError("determinant closure")
                        rows.append(dict(regulator=regulator,sector=sector,xi=text,m_over_Lambda=mass,
                            A_R1=mp.nstr(a1,36),A_R2=mp.nstr(a2,36),absolute_difference=mp.nstr(residual,10),
                            precision_spread=mp.nstr(error,10),Pi0=0))
    return rows


if __name__=="__main__":
    out=algebra()
    rows=validation()
    write_csv("continuum_response.csv",rows)
    (OUT/"response_sympy.json").write_text(json.dumps(out,indent=2)+"\n")
