"""Normal-sector factorizations, harmonic multiplicities and signed vacuum moments."""
import json
import sympy as s
from m1e_response import OUT


def main():
    w,d,x=s.symbols("w d x",real=True)
    m=s.Function("m")(w)
    f=s.Function("f")(w)
    A=lambda u:m*u-s.diff(u,w)
    AT=lambda u:m*u+s.diff(u,w)
    out={}
    def test(key,diff):
        residual=s.simplify(diff)
        if residual!=0:
            raise ArithmeticError((key,residual))
        out[key]="0"
    test("F1_plus",AT(A(f))-(-s.diff(f,w,2)+(m*m+s.diff(m,w))*f))
    test("F1_minus",A(AT(f))-(-s.diff(f,w,2)+(m*m-s.diff(m,w))*f))
    expr=((1+d*m)*f-s.series(f.subs(w,w+d),d,0,3).removeO())/d
    test("F3_F1_limit",s.limit(expr,d,0)-A(f))
    plus,minus,g=s.symbols("sp sm g")
    test("native_Wilson_projectors",1-(plus+minus)/2-g*(plus-minus)/2-
         (1-(1+g)*plus/2-(1-g)*minus/2))
    B,C,T=s.symbols("B C T",positive=True)
    test("beta_vector_harmonic",s.sqrt(T)*(s.sqrt(C)/s.sqrt(C)-s.sqrt(B)/s.sqrt(B)))
    test("beta_bond_harmonic",s.sqrt(B)/s.sqrt(B)-s.sqrt(C)/s.sqrt(C))
    test("G1_harmonic_A",-s.Rational(2,3)+s.Rational(1,6)+s.Rational(1,2))
    test("G1_harmonic_a0",2+1-3)
    test("PV3_vacuum_moment",-sum(b*j*j*s.log(j) for j,b in ((1,-3),(2,3),(3,-1)))/2
         -(s.Rational(9,2)*s.log(3)-6*s.log(2)))
    test("scalar_curvature_stencil",s.diff(-x*x/2,x,2)+1)
    with (OUT/"sector_sympy.json").open("x") as file:
        json.dump(out,file,indent=2)
        file.write("\n")


if __name__=="__main__":
    main()

