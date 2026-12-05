"""Index the fixed numerical preparations alongside the measured macro ledger."""
from common import ROOT, guard, read, rows, write
from fractions import Fraction
def main():
    guard()
    config=read(ROOT/"evidence/A1/path_a_stage1_a1_parent_config.json")
    stage=read(ROOT/"evidence/A3b/manifest.json")
    measure=rows("A3a","measure")
    c=[r["case"] for r in measure if r["object"]=="case"]
    fluid=rows("A2","stationary_sympy")
    rank=next(r["value"]["unit_gain_rate_over_Planck"] for r in fluid if r["object"]=="open_bare_transport")
    root=rows("A3a","response_PathB2")
    dims=read(ROOT/"evidence/A1/parent_audit_sympy.json")["dimensions"]["checks"]
    table=dict(
      units_and_poles=dict(source="evidence/A1/path_a_stage1_a1_parent_config.json",values={n:config[n] for n in ["units","metric","metric_PV","populations","portals"]}),
      fv_preparations=dict(source="evidence/A3a/measure.jsonl",grid=c,box_domain="symmetric rectangles at radii 50 and 200, height floor 1e-3 in kappa-squared units"),
      static_radii=dict(source="evidence/A3a/response_PathB2.jsonl",values=sorted({r["r"] for r in root if r["object"]=="static"})),
      causal_samples=dict(source="evidence/A3a/response_PathB2.jsonl",
         positive_time_values=sorted({r["t"] for r in root if r["object"]=="retarded"}),
         wavenumbers=sorted({r["k"] for r in root if r["object"]=="retarded"}),negative_times="analytic support"),
      scalar_and_four_form=dict(source="evidence/A2/path_a_stage2_a2_config.json",values=read(ROOT/"evidence/A2/path_a_stage2_a2_config.json")["benchmark"]),
      open_benchmark=dict(source="evidence/A3b/manifest.json",initial=stage["conventions"],grid=stage["grid"]),
      rate_comparison=dict(source="evidence/A2/stationary_sympy.jsonl",row="open_bare_transport",ratio=str(Fraction(rank)),gain=1),
      dimensional_inventory=dict(source="evidence/A1/parent_audit_sympy.json",named_checks=sorted(dims),expanded_count=len(dims),
         historical_prose_count=38,historical_prose_source="evidence/A1/report.md"),
      continuum_dimensions=dict(source="evidence/A3a/asymptotics.jsonl",rows=[r for r in rows("A3a","asymptotics") if r["object"]!="spot"][:2]),
      labels_and_formulas="Section, equation, channel and spin numbers identify objects. Rational coefficients, powers, eigenvalues at a stationary point and constant sign tests belong to the displayed formulas. See EQUATIONS.json and calculations/paired.json.",
      cosmological_scale_units="Hubble and Planck rate orders are stipulated dimensional reference scales. The saved unit-gain ratio is the result of dividing them.")
    write(ROOT/"BENCHMARKS.json",table)
if __name__=="__main__":
    main()

