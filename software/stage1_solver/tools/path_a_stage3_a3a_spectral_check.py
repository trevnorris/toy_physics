"""Independent SymPy boundary values for the Wolfram spectral spot in both windows."""
import json
from fractions import Fraction as F
import re
import sympy as s
from path_a_stage3_a3a_common import Ledger,DATA,PREFIX,terms
out=Ledger("spectral_check")
w=[json.loads(line)["value"] for line in (DATA/(PREFIX+"_validation_wolfram.jsonl")).open() if '"object":"spectral_spot"' in line]
def scalar(v):
    return s.Float(re.sub(r"`[0-9.]*","",v).replace("*^","e"),55)
for row in w:
    c=dict(group="composite",n=row["n"],pop=row["population"],r=".05")
    v=s.Integer(row["s"]);A=s.S.Zero;h=[s.S.Zero,s.S.Zero]
    for d,x in terms(c).items():
        d=s.Rational(d.numerator,d.denominator)
        lg=s.log(v)-s.I*s.pi
        if d:
            b=s.sqrt(1-4*d/v)
            lr=lg-s.log(d)+2*s.log((1+b)/2)
            A+=x[0]*d*s.log(d)
            js=[(s.log(d)+b**(2*l+1)*lr-2*sum(b**(2*j)/s.Integer(2*(l-j)+1) for j in range(l+1)))/(2*l+1) for l in range(3)]
        else:
            js=[(lg-2*sum(1/s.Integer(2*j+1) for j in range(l+1)))/(2*l+1) for l in range(3)]
        for ch in range(2):
            h[ch]-=v*(1 if ch==0 else 6)*sum(p*j for p,j in zip(x[1+3*ch:4+3*ch],js))
    h=[s.N(A/2+h[0],65),s.N(-A+h[1],65)]
    rho=[s.N(s.im(z)/(s.pi*v*abs(z)**2),52) for z in h]
    out.emit("boundary_value",case=c,s=str(v),sympy=rho,wolfram=row["density"],absolute=[s.N(abs(a-scalar(b)),12) for a,b in zip(rho,row["density"])])
