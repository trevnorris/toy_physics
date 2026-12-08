"""Exact continuation identities without re-executing the preserved continuum calculation."""
import json
import sympy as s
from m1e_response import OUT


def main():
    res={}
    def check(key,left,right):
        err=s.simplify(s.expand_func(left-right))
        if err!=0:
            raise ArithmeticError((key,err))
        res[key]=str(err)
    M,u,x,m,L=s.symbols("M u x m L",positive=True)
    D=(1+2*M**2)*s.erfc(M)-2*M/s.sqrt(s.pi)*s.exp(-M**2)
    # Integrate by parts in x. The remaining Gaussian tail is Gamma(-1/2,M^2).
    check("sharp_deficit",s.erfc(M)-M*M/s.sqrt(s.pi)*s.uppergamma(-s.Rational(1,2),M*M),D)
    check("Gaussian_deficit_derivative",-2/s.sqrt(s.pi)*2*M**s.Rational(1,2)
          *s.sqrt(s.pi/(4*M))*s.exp(-2*M),s.diff(s.exp(-2*M),M))
    for n,ans in ((2,s.Rational(1,2)),(3,s.Rational(3,8))):
        check("PV"+str(n)+"_leading",s.gamma(n-s.Rational(1,2))/((n-1)*s.sqrt(s.pi)),ans)
    inv=s.symbols("v",positive=True)
    asym=s.expand((1+2/inv**2)*inv*(1-inv**2/2+3*inv**4/4)-2/inv)
    check("sharp_leading",asym.coeff(inv,3),1)
    check("PT_bound_state",-s.diff(s.sech(x),x,2)+(1-2*s.sech(x)**2)*s.sech(x),0)
    check("PT_heat_trace",1-s.exp(-x)*(s.exp(x)*s.erfc(s.sqrt(x))),s.erf(s.sqrt(x)))
    j=s.symbols("j",integer=True,nonnegative=True)
    for n in (2,3):
        check("PVmoment"+str(n),sum((-1)**j*s.binomial(n,j)*j for j in range(n+1)),0)
    y=s.symbols("y",positive=True)
    weights=(1,-3,3,-1)
    F=sum(b*(y+j)*s.log(y+j) for j,b in enumerate(weights))
    V=-sum(b*(y+j)**2*s.log(y+j) for j,b in enumerate(weights))/2
    check("V3_mass_derivative",s.diff(V,y),-F)
    check("VG_mass_derivative",s.simplify(s.expand_func(s.diff(2*y*s.besselk(2,2*s.sqrt(y)),y))
                                          +2*s.sqrt(y)*s.besselk(1,2*s.sqrt(y))),0)
    q,r,a,om=s.symbols("q r a om",real=True)
    check("Wilson_homogeneous_symbol",s.expand_complex(abs(1+r*(1-s.cos(q))-s.I*s.sin(q))**2),
          (1+r*(1-s.cos(q)))**2+s.sin(q)**2)
    l,b,d,c=s.symbols("l b d c",real=True)
    check("scalar_inverse_derivative",s.diff(1/(l+2*(1-s.cos(q))),q),
          -2*s.sin(q)/(l+2*(1-s.cos(q)))**2)
    check("Planck_match",s.simplify((s.sqrt(2*s.pi/x)**2)*x/(32*s.pi**2)),1/(16*s.pi))
    with (OUT/"continuation_sympy.json").open("x") as f:
        json.dump(res,f,indent=2)
        f.write("\n")


if __name__=="__main__":
    main()

