"""Reconcile the independent symbolic controls and sign evidence with the case index."""
from decimal import Decimal,localcontext
from fractions import Fraction
import json
import re
import sympy as s
from path_a_stage3_a3b_common import Ledger,read
out=Ledger("verification")
def rational(v):return Fraction(str(v))
def wval(v):return Decimal(re.sub(r"`[0-9.]*","",str(v)).replace("*^","e"))
def records(tag):return {r["object"]:r.get("value",r) for r in read(tag)}
def term(value):return list(map(int,value))
a=records("audit_sympy");b=records("audit_wolfram")
dims={k:term(v) for k,v in a["dimensional_closure"]["terms"].items()}
sames=all(v==b["dimensional_closure"]["terms"][k] and not any(v) for k,v in dims.items())
out.emit("dimensions",terms=dims,agreement=sames,orientation=[int(a["four_form"]["contraction"]),b["four_form"]["contraction"]])
ws=read("sign_controls_wolfram");proofs=read("signs");measure=read("measure")
numerical={(c["case"]["w"],c["case"]["rate"],c["case"]["f"]):c["nonnegative_lifetime"] for c in measure if c["object"]=="F1_case" and c["case"]["delta"]<0}
wc={(v["n"],rational(v["eta"]),rational(v["f"])):v["nonnegative"] for r in ws if r["object"]=="fixed_sign" for v in [r["value"]]}
all_signs=[]
for r in proofs:
    n,eta,f=r["n"],r["eta"],r["f"]
    flags=[r["nonnegative"],wc[n,rational(eta),rational(f)],numerical[1/3 if n==4 else 0.,eta,f]]
    agree=len(set(flags))==1;all_signs.append(agree)
    out.emit("bath_sign",n=n,eta=eta,f=f,proof=r["proof"],arb=flags[0],wolfram=flags[1],numerical=flags[2],agreement=agree)
branch={(v["c1"],rational(v["kappa"]),rational(v["Xi"]),rational(v["delta"])):v for r in ws if r["object"]=="shift_limit" for v in [r["value"]]}
maxdiff=Decimal(0);matches=[]
with localcontext() as ctx:
    ctx.prec=60
    for r in read("endpoints"):
        if r["object"]!="shift_limit":continue
        c=r["case"];v=branch[c["c1"],rational(c["kappa"]),rational(c["Xi"]),rational(c["delta"])]
        diff=max(abs(wval(v[k])-Decimal(str(s.N(s.sympify(r[p]),55)))) for k,p in (("energy","formal_energy"),("attractor","attractor_if_unbounded")))
        match=v["kineticSign"]==r["initial_kinetic_sign"] and v["gradientSign"]==r["initial_gradient_sign"];matches.append(match);maxdiff=max(maxdiff,diff)
out.emit("branch_limits",count=len(matches),signs_agree=all(matches),max_absolute_difference=maxdiff)
sym=records("sympy");wl=records("identities_wolfram")
local=records("controls_sympy");localw=records("controls_wolfram")
res=[*sym["projector"]["gradient_residual"],*wl["projector"]["gradient_residual"],sym["newtonian_gauge"]["weighted_momentum_residual"],
     wl["newtonian_gauge"]["momentum_conservation_residual"],wl["longitudinal"]["momentumFactorResidual"],
     local["PDE_helmholtz"]["skew_odd_det"],localw["PDE_helmholtz"]["skew5Det"],
     local["local_scalar"]["unexcited"],localw["local_scalar"]["unexcited"],a["conditional_two_variable_control"]["ward"],
     b["conditional_two_variable_control"]["matterWardResidual"],a["conditional_two_variable_control"]["sigma_ward"],
     b["conditional_two_variable_control"]["sigmaWardResidual"]]
ok=all(str(v)=="0" for v in res)
symbar=records("sign_controls_sympy")["barrier"];wbar=records("sign_controls_wolfram")["barrier"]
barriers=[symbar[k] for k in ("rad","dust","H_integral","dust_lower")]+[wbar[k] for k in ("radiation","dust","betaIntegral","dustLower")]
ok=ok and all(str(v)=="0" for v in barriers)
out.emit("residuals",projected_metric_control_residuals=res,comparison_lemma_residuals=barriers)
verified=sames and ok and len(all_signs)==48 and all(all_signs) and len(matches)==120 and all(matches) and maxdiff<Decimal("1e-38")
out.emit("verification",complete=verified,stage_equation_conflicts=["F1 projected vacuum sign","time-varying enthalpy in velocity variables","E2 unimodular trace sign and fixed-data slopes","missing scale variation in the one-variable volume action","direct Helmholtz obstruction does not imply uniqueness of a doubled completion"])
if not verified:raise ValueError("See cross-engine audit")
