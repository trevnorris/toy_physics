"""Write the single-page summary from the guarded evidence reduction."""
from path_a_stage3_a3a_common import ROOT,PREFIX,Ledger
from path_a_stage3_a3a_measure import rows
log=Ledger("report");m=rows("measure");cs=[r for r in m if r["object"]=="case"];crit=[r["measurement"] for r in m if r["object"]=="transition"]
resp=[r for r in m if r["object"]=="response"]
def bracket(r):
    la,hi=r["decimal"]
    return f"{la:.7f}–{hi:.7f}"
def comp(pop,n,key):
    row=next((r for r in crit if r["object"]=="bracket" and r["pop"]==pop and r["n"]==n and r["ch"]==0 and r["observable"]==key and r["counts"][0]==0),None)
    return bracket(row) if row else "none on grid"
def table(c):
    return [[r["R200"][1] for r in cs if r["case"]["group"]=="PT" and r["case"]["nu"]==c and r["case"]["excess"]==exc] for exc in (False,True)]
def ons(n,e):
    return next(r["N_KK_crit"] for r in crit if r["object"]=="integer_onset" and r["base"]["n"]==n and r["base"]["eps"]==e and r["R"]==200)
out=["# Path A Stage A3a · Finite modes and composite dissolution","",
"**All three massless composite populations have a pole-free physical sheet at the tested scale ratio 0.05 under both windows**, excluding the Einstein origin. The global upper-bank winding and Euclidean-axis certificates cover the dissolution scale and the exterior of the two finite boxes. Raising the ratio first introduces a complex spin-2 pole at the brackets below. The Euclidean threshold is a separate measurement.","",
"| Population | First complex pole, R2b2 | First complex pole, R2b3 | First Euclidean pole, R2b2 | First Euclidean pole, R2b3 |","|---|---:|---:|---:|---:|"]
for pop in ("PathB","Mix1","Mix2"):
    out.append("| "+pop+" | "+" | ".join([comp(pop,2,"upper"),comp(pop,3,"upper"),comp(pop,2,"euclidean"),comp(pop,3,"euclidean")])+" |")
gaps=[r for r in crit if r["object"]=="scalaron_threshold"]
def xgap(n):
    r=next(r for r in gaps if r["xi"]=="0" and r["n"]==n);return "{:.6f}".format(sum(r["decimal"])/2)
out+=["",f"For one heavy minimal scalar the subthreshold scalaron first appears at m/κ ≈ {xgap(2)} (R2b2) and {xgap(3)} (R2b3). Its residue in the spin-0 propagator is positive. The axis table gives the nonzero Euclidean poles and distinguishes the degenerate conformal origin.","",
f"**Finite bilayers.** In the R = 200 box, the first minimal-scalar spin-0 pole occurs at retained mode counts {ons(2,'0.1')} and {ons(2,'0.01')} for R2b2, and {ons(3,'0.1')} and {ons(3,'0.01')} for R2b3, in order of ε = 0.1, 0.01. At ε = 0.1 in R2b2, a complex spin-0 pole is already present at ξ = 0 for each of N = 2, 5, 10 and 20. In the depth-three reflectionless well the spin-0 counts at healing ratios 1, 2 and 5 are {table(3)[0]} with bound states only and {table(3)[1]} with continuum excess. The excess trace makes both curvature terms UV finite at nonzero momentum. The Einstein coefficient still grows linearly with healing scale.","",
f"At the shared representative ratio, γ and the effective Newton coupling in units of G tend to one. At rΛgrav = 1000, the largest measured |γ−1| is {max(abs(r['large_r']['gamma']-1) for r in resp):.3g}. The maximum absolute cut–Bromwich difference across the six population/window pairs is {max(r['maximum_absolute_cut_bromwich'] for r in resp):.3g} at the requested wavenumbers and two positive times. The retarded response vanishes for negative time.","",
"**Evidence qualification.** One preserved Wolfram check emitted four kernel messages. The replacement used analytic angular primitives. The manifest retains both histories. The checkpoint for this calculation is `c7ed4d062c31494af4524557bdb432f7d8ecc9ad`. [Methods and uncertainties](path_a_stage3_a3a_methods.md) · [Figure](figures/path_a_stage3_a3a.png) · [Manifest](../../../research/pde_ledger_v3/_measurements/path_a_stage3_a3a.json)"]
p=ROOT/"software/stage1_solver/reports"/(PREFIX+".md")
with p.open("x") as f:f.write("\n".join(out)+"\n")
log.emit("report",path=str(p.relative_to(ROOT)),words=len(" ".join(out).split()))
