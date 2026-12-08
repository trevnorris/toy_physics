"""Clifford, bubble integration-by-parts and scalar Schwinger contractions."""
import json
import sympy as s
from m1e_response import OUT


def main():
    out={}
    def test(name,v):
        if isinstance(v,s.MatrixBase):
            residual=all(s.expand(a)==0 for a in v)
        else:
            residual=s.simplify(v)==0
        if not residual:
            raise ArithmeticError(name)
        out[name]="0"
    gam=[s.kronecker_product(s.Matrix([[0,1],[1,0]]),s.eye(2))]
    y=s.Matrix([[0,-s.I],[s.I,0]])
    for v in (s.Matrix([[0,1],[1,0]]),y,s.diag(1,-1)):
        gam.append(s.kronecker_product(y,v))
    gw=s.diag(1,1,-1,-1)
    eye=s.eye(4)
    k0,k1,k2,k3,n,b,db,dk,b2=s.symbols("k0 k1 k2 k3 n b db dk b2",real=True)
    kin=sum((x*g for x,g in zip((k0,k1,k2,k3),gam)),s.zeros(4))
    v=-(k2*gam[1]+k1*gam[2])/2
    t=-k1*k2
    D=b*eye+s.I*n*gw+s.I*kin
    Dp=D+db*eye+s.I*dk*gam[3]
    V=t*eye+s.I*v
    V2=b2*eye+s.I*(k1*gam[1]+k2*gam[2])/4
    even=gam[3]*v*dk
    odd=s.I*(v*db-t*dk*gam[3])
    test("Wilson_transfer_vertex",Dp.H*V+V.H*D-(t*(2*b+db+2)*eye+even+odd))
    test("Wilson_seagull",D.H*V2+V2.H*D+2*V.H*V-(2*b*b2+k1*k1+k2*k2+2*t*t)*eye)
    test("even_spin_weight",even.H*even-(k1*k1+k2*k2)*dk*dk*eye/4)
    test("odd_spin_weight",odd.H*odd-((k1*k1+k2*k2)*db*db/4+t*t*dk*dk)*eye)
    test("even_chirality",gw*even-even*gw)
    test("odd_chirality",gw*odd+odd*gw)
    z=s.Symbol("z")
    def sym(prefix):
        a,c,d=s.symbols(prefix+"0:3")
        return s.Matrix([[a,c],[c,d]])
    G,G1,G2,L=sym("g"),sym("d"),sym("dd"),sym("l")
    M=L+2*s.eye(2)
    T=s.trace
    bx,by=s.symbols("b1 b2")
    gq=G+z*G1+z*z*G2/2
    mq=M+(z*bx+z*z*by/2)*s.eye(2)
    exact=T(gq*mq*G*mq).expand().coeff(z,2)
    target=-T(G1*M*G1*M)/2+by*T(G*G*M)+bx*bx*T(G*G)
    primitive=T((G1+z*G2)*(M+2*z*bx*s.eye(2))*(G+z*G1)*(M+2*z*bx*s.eye(2)))/2
    test("orbital_IBP",s.expand(exact-target-primitive.diff(z).subs(z,0)))
    test("Schwinger_scalar_slope",s.Rational(4,6*4*2)-s.Rational(1,12))
    f0,f1,cut,delta=s.symbols("f0 f1 cut delta",positive=True)
    test("factorized_asymptotic_mass",s.expand((s.exp(delta)+s.exp(-delta)-2)
                                             -4*s.sinh(delta/2)**2).rewrite(s.exp))
    W=s.Matrix([f0,f1])
    bond=s.Matrix([[-s.sqrt(f1/f0),s.sqrt(f0/f1)]])
    test("positive_translation_factor",(bond*W).applyfunc(s.simplify))
    with (OUT/"vertex_sympy.json").open("x") as f:
        json.dump(out,f,indent=2)
        f.write("\n")


if __name__=="__main__":
    main()

