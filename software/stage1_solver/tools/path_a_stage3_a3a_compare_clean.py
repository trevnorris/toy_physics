"""Compare the new Wolfram objects only with the already sealed SymPy evidence."""
import json
import re
from decimal import Decimal, localcontext

import sympy as sp
from sympy.parsing.mathematica import parse_mathematica

from path_a_stage3_a3a_common import DATA, PREFIX, Ledger, sha


def read(suffix):
    path = DATA / f"{PREFIX}_{suffix}.jsonl"
    return path, [json.loads(line) for line in path.read_text().splitlines()]


def decimal(value):
    return Decimal(re.sub(r"`[0-9.]*", "", str(value)).replace("*^", "e"))


def distance(wolfram, sympy):
    real, imag = sympy.replace(" - ", " + -").removesuffix("*I").split(" + ")
    return ((decimal(wolfram[0]) - Decimal(real))**2
            + (decimal(wolfram[1]) - Decimal(imag))**2).sqrt()


out = Ledger("comparison_clean")
sym_path, sym = read("checks_sympy")
wl_path, wl = read("checks_clean_wolfram")
out.emit("sources", sympy=sym_path.name, wolfram=wl_path.name,
         sympySHA256=sha(sym_path), wolframSHA256=sha(wl_path))
s = {r["object"]: r for r in sym}
w = {r["object"]: r["value"] for r in wl}
bv = [int(a) - int(b) for a,b in zip(w["BV_residuals"]["six"], s["BV_residuals"]["six"], strict=True)]
out.emit("BV_residuals", order=w["BV_residuals"]["order"], wolfram=w["BV_residuals"]["six"],
         sympy=s["BV_residuals"]["six"], difference=bv)
diffs = []
for obj, fields in (("scalaron", (("minimizer","minimizer"),("minimum","minimum"),("squareRemainder","square_completion"))),
                    ("continuum_log", (("derivative","derivative"),("residual","residual")))):
    differences = {a: sp.factor(parse_mathematica(str(w[obj][a]))-sp.sympify(s[obj][b])) for a,b in fields}
    out.emit(obj, difference=differences)
    diffs.extend(differences.values())

spots = {r["value"]["case"]:r["value"] for r in wl if r["object"]=="independent_spot"}
errors = []
with localcontext() as ctx:
    ctx.prec = 76
    for r in sym:
        if r["object"]!="independent_spot" or r["case"]["group"] not in spots:
            continue
        case=r["case"]
        v=spots[case["group"]]
        if list(map(int,r["z"]))!=v["z"] or v["n"]!=case["n"] or v["xi"]!=case["xi"]:
            raise ValueError("Spot preparations differ")
        a=abs(decimal(v["A"])-Decimal(r["A"]))
        hs=[distance(p,q) for p,q in zip(v["H"],r["H"],strict=True)]
        out.emit("independent_spot", case=case, z=v["z"], abs_A=a, abs_H2=hs[0], abs_H0s=hs[1])
        errors.extend([a,*hs])
if (len(bv)!=6 or any(bv) or any(diffs) or any(w["BV_residuals"]["six"])
        or w["scalaron"]["squareRemainder"] or w["continuum_log"]["primitiveResidual"] or w["continuum_log"]["residual"]
        or len(errors)!=6 or max(errors)>Decimal("1e-50") or w["kernel_messages"]["count"]):
    raise ValueError("See incremental clean comparison")
out.emit("verification", symbolicAgreement=True, spotCount=2, maximumAbsoluteDifference=max(errors),
         absoluteTolerance="1e-50", wolframKernelMessages=w["kernel_messages"]["count"])
