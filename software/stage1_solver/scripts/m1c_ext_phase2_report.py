"""Author the finite-volume report from validated shard records and the seven CSVs."""
import argparse
import csv
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean, median, stdev

from m1c_ext_worker import CONTROLS, ROOT, implementation, manifest_rows, read_json, require, validate

DATA = ROOT / CONTROLS
TABLES = DATA / "phase2"
REPORTS = ROOT / "software/stage1_solver/reports"
LINK = "../../../" + CONTROLS
SIDES = ("left", "right")


def csv_rows(name):
    with (TABLES / (name + ".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def estimate(values):
    values = list(values)
    return dict(n=len(values), mean=mean(values) if values else None,
                se=stdev(values) / math.sqrt(len(values)) if len(values) > 1 else None)


def fmt(avg, se):
    if avg is None:
        return "—"
    if se is None:
        return f"{avg:.4g} (n=1)"
    if se == 0:
        return f"{avg:.5g} ± 0"
    power = math.floor(math.log10(se))
    places = max(0, 1 - power)
    return f"{avg:.{places}f} ± {se:.{places}f}"


def show(record):
    return fmt(record["mean"], record["se"])


def table(headers, rows):
    return "\n".join("| " + " | ".join(map(str, row)) + " |" for row in
                     [headers, ["---"] * len(headers), *rows])


def tier_stats():
    return dict(queries=0, levels=0, normal_floor_only=0, max_left=0, max_relative=0,
                max_normal=0, max_floor_only_normal=0, max_plaquette=0, max_adjoint=0)


def count_query(q, acc):
    acc["queries"] += 1
    acc["max_plaquette"] = max(acc["max_plaquette"], q["plaquette_drift"])
    acc["max_adjoint"] = max(acc["max_adjoint"], q["adjoint_error"])
    columns = ("sigma", "left_residual", "rel_residual", "normal_residual")
    if "modes" in q:
        levels = ([mode[key] for key in columns] for mode in q["modes"])
    else:
        levels = zip(*(q[key] for key in columns), strict=True)
    for sigma, left, relative, normal in levels:
        acc["levels"] += 1
        for key, value in [("max_left", left), ("max_relative", relative), ("max_normal", normal)]:
            acc[key] = max(acc[key], value)
        if left > q["tol"] * max(sigma, 1e-4):
            require(normal <= q["normal_floor"], "normal residual exceeds floor")
            acc["normal_floor_only"] += 1
            acc["max_floor_only_normal"] = max(acc["max_floor_only_normal"], normal)


def measurements(shards):
    groups = defaultdict(list)
    directional = defaultdict(list)
    tiers = {key: tier_stats() for key in ("full", "Brent")}
    sources = implementation()
    binaries = defaultdict(set)
    for row in manifest_rows(DATA / "shards.json"):
        idx = row["shard_id"]
        record = read_json(shards / f"shard_{idx:03d}.json")
        validate(record, row, sources)
        binaries["000–053" if idx < 54 else "054–159"].add(record["binary_sha256"])
        key = (row["beta_in"], row["H"], row["m_in"], row["side"])
        solves = {"leaf": record["leaf"]}
        if record["minimum"]:
            solves["minimum"] = record["minimum"]["solve"]
            for step in record["minimum"]["steps"]:
                for q in step["evaluations"]:
                    if not q["reused_start"]:
                        count_query(q, tiers["Brent"])
        for stage, solve in solves.items():
            count_query(solve, tiers["full"])
            for k, mode in enumerate(solve["modes"]):
                groups[key + (stage, k)].append(mode)
        if record["dispersion"]:
            for probe in record["dispersion"]:
                for sign in ("plus", "minus"):
                    count_query(probe[sign], tiers["full"])
                a, b = (probe[sign]["sigma"][0] for sign in ("plus", "minus"))
                require(math.isclose(probe["asymmetry"], abs(a-b), abs_tol=1e-15)
                        and math.isclose(probe["radicand"], (a*a+b*b)/2-solves["minimum"]["modes"][0]["sigma"]**2,
                                         abs_tol=1e-15), "dispersion witnesses")
            directional[key].append(mean(p["velocity"] for p in record["dispersion"]))
    summaries = []
    for (beta, h, m, side, stage, k), modes in sorted(groups.items()):
        require(len(modes) == 4, "four replicas per side")
        out = dict(beta=beta, H=h, m=m, side=side, stage=stage, k=k,
                   sigma=estimate(mode["sigma"] for mode in modes))
        for vec in ("v", "u"):
            vecs = [mode[vec] for mode in modes]
            out[vec] = dict(labels=dict(Counter(v["dominant_wall"] for v in vecs)),
                            center=estimate(v["center"] for v in vecs),
                            exterior=estimate(v["exterior"] for v in vecs))
            for i, face in enumerate(SIDES):
                out[vec][face] = dict(weight=estimate(v["window_weights"][i] for v in vecs),
                                      chirality=estimate(v["chirality"][i] for v in vecs
                                                         if v["chirality"][i] is not None))
        summaries.append(out)
    require(all(len(digests) == 1 for digests in binaries.values()), "ambiguous binary by machine")
    return dict(source_sha256=sources, binary_sha256={k: sorted(v)[0] for k,v in binaries.items()},
                residuals=tiers, levels=summaries, direction_averages=[
                    dict(beta=b, H=h, m=m, side=s, velocity=estimate(xs))
                    for (b,h,m,s),xs in sorted(directional.items())])


def plot(reps, levels, velocities, raw_modes):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), layout="constrained")
    a,b,c,d = axes.flat
    for i,(side,color) in enumerate(zip(SIDES, ("#226485", "#a4492a"))):
        offset = (-.075, .075)[i]
        for stage, style in (("leaf","o--"), ("minimum","s-")):
            rows = [r for r in reps if r["beta"]=="1.27" and r["m"]=="-1.1"
                    and r["side"]==side and r["stage"]==stage]
            rows.sort(key=lambda r:int(r["H"]))
            a.errorbar([int(r["H"])+offset for r in rows], [float(r["sigma0"]) for r in rows],
                       yerr=[float(r["sigma0_se"]) for r in rows], fmt=style, color=color,
                       capsize=2, label=f"{side}, {stage}")
        rows=[r for r in levels if r["side"]==side]
        b.errorbar([r["k"]+offset for r in rows], [r["sigma"]["mean"] for r in rows],
                   yerr=[r["sigma"]["se"] for r in rows], fmt="o",color=color,capsize=2,label=side)
        vals=[r for r in velocities if r["H"]=="8" and r["beta"]=="1.27" and r["side"]==side]
        c.errorbar([int(r["mu"])+offset for r in vals],[float(r["velocity"]) for r in vals],
                   yerr=[float(r["se"]) for r in vals],fmt="o",color=color,capsize=2,label=side)
        row=next(r for r in raw_modes if r["H"]=="8" and r["beta"]=="1.27" and r["rep"]=="0"
                 and r["k"]=="0" and r["side"]==side and r["m"]=="-1.1" and r["stage"]=="minimum")
        density=json.loads(row["p_v"])
        d.plot(range(-12,12),[density[j%24] for j in range(-12,12)],color=color,label=side)
    a.set_yscale("log"); b.set_yscale("log")
    a.set_xticks([4,6,8]); b.set_xticks(range(6)); c.set_xticks(range(4), list("txyz"))
    c.axhline(float(vals[0]["mf"]), linestyle=":",color="#53585e",label="Smooth mean field")
    for center in [-4,4]:
        d.axvspan(center-1.5,center+1.5,color="#eeeeee",zorder=0)
    for ax,title,x,y in zip(axes.flat,
        ["A   Lowest singular value","B   Six levels after the twist search",
         "C   Symmetric dispersion probes","D   Lowest mode on replica 0"],
        ["Slab width H/a","Mode index","Parallel direction","Layer w/a"],
        ["σ₀","Singular value","Velocity in lattice units","Right singular vector probability"]):
        ax.set(xlabel=x,ylabel=y); ax.set_title(title,loc="left")
        ax.spines[["right","top"]].set_visible(False)
    a.legend(fontsize=8,loc="center",ncols=2)
    b.legend(fontsize=8,loc="lower right")
    c.legend(fontsize=8,loc="center right")
    d.legend(fontsize=8,loc="upper right")
    fig.savefig(REPORTS/"figures/model_m_stage1c_ext.png", dpi=190)
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    source=parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--shards",type=Path)
    source.add_argument("--text-only",action="store_true",
                        help="Write only the two reports from the saved tables and diagnostics.")
    args=parser.parse_args()
    diag=read_json(TABLES/"diagnostics.json") if args.text_only else measurements(args.shards)
    reps=csv_rows("replicas"); fits=csv_rows("width_fits"); vel=csv_rows("velocity_summary")
    bench=[r for r in diag["levels"] if r["m"]==-1.1 and r["H"]==8 and r["stage"]=="minimum"]
    if not args.text_only:
        plot(reps,bench,vel,csv_rows("modes"))
        (TABLES/"diagnostics.json").write_text(json.dumps(diag,indent=1,allow_nan=False)+"\n")
    write_reports(diag,reps,fits,vel,bench)


def second_sweep_reductions():
    """Ratio of best σ₀ on the final coordinate of each sweep, per node-regime search."""
    ends=defaultdict(dict)
    for row in csv_rows("coordinate_evaluations"):
        if (int(row["H"]),float(row["m"]))==(4,-0.9):
            continue
        step=int(row["step"])
        if step in (3,7):
            values=ends[int(row["id"])]
            values[step]=min(values.get(step,math.inf),float(row["sigma0"]))
    require(len(ends)==88 and all(set(v)=={3,7} for v in ends.values()), "incomplete sweep endpoints")
    return [v[3]/v[7] for v in ends.values()]


def write_reports(diag, reps, fits, vel, bench):
    def pair(r, field):
        return fmt(float(r[field]),float(r[field+"_se"]))
    def selected(r):
        return r["m"]=="-1.1"
    rowmap={(r["beta"],r["H"],r["side"],r["stage"]):r for r in reps if selected(r)}
    widths=[]
    for beta,h in (("1.27","4"),("1.27","6"),("1.27","8"),("1.6","6")):
        for side in SIDES:
            leaf=rowmap[beta,h,side,"leaf"]; opt=rowmap[beta,h,side,"minimum"]
            widths.append([beta,h,side,pair(leaf,"sigma0"),pair(opt,"sigma0"),pair(opt,"sigma4_minus_3")])
    width_table=table(["βᵢₙ","H/a","Twisted face","Leaflet σ₀","Optimized σ₀","Optimized σ₄ − σ₃"],widths)
    level_table=table(["k","Left σₖ","Right σₖ"],
        [[k,*[show(next(r["sigma"] for r in bench if r["k"]==k and r["side"]==s)) for s in SIDES]]
         for k in range(6)])
    vel_table=table(["βᵢₙ","H/a","Face","t","x","y","z","Mean field"],
        [[b,h,s,*[fmt(float(r["velocity"]),float(r["se"])) for r in vel
                   if (r["beta"],r["H"],r["side"])==(b,h,s)],
          f"{float(next(r['mf'] for r in vel if (r['beta'],r['H'])==(b,h))):.5f}"]
         for b,h in (("1.27","4"),("1.27","6"),("1.27","8"),("1.6","6")) for s in SIDES])
    factors=second_sweep_reductions()
    search_bound=(
        "[DERIVED] At mᵢₙ = −1.1 and −1.3, the four-replica means of the optimized σ₀ range from "
        "about 1.7 × 10⁻⁵ to 5.5 × 10⁻⁵. Each endpoint gives an **upper bound** on the minimum "
        "over twists for that field. The two-sweep search budget sets the reported scale. "
        f"Across the {len(factors)} searches outside H/a = 4, mᵢₙ = −0.9, the second sweep reduced "
        f"σ₀ by a median factor of {median(factors):.2f}. The reduction exceeded a factor of 1.5 "
        f"in {sum(v>1.5 for v in factors)/len(factors):.0%} of those searches. "
        f"[Coordinate evaluations]({LINK}/phase2/coordinate_evaluations.csv)")
    regimes=(
        "[DERIVED] The axial-holonomy hypothesis predicts that a difference Δθ between the two face "
        "holonomies splits the coupled Weyl modes into two nodes when |Δθ| exceeds about 2m/v, "
        "where m is the interleaflet tunneling mass and v the Weyl velocity. In that regime the "
        "hypothesis predicts minθ σ₀(θ) = 0 even at finite m, so the twist minimum cannot measure a "
        "tunneling length. The observed pattern agrees with the threshold classification for **48/48 "
        "snapshot–mass pairs**. On the four H/a = 4, mᵢₙ = −0.9 fields, both starts converge to a "
        "common gapped minimum (σ₀ = 0.0216–0.0253), giving identical left and right minimum rows at "
        "the reported precision. On the other 44 pairs, the starts reach distinct twists with upper "
        "bounds of order 10⁻⁵. These finite searches support node splitting and leave the exact zeros "
        "as a prediction. [Round 1 audit](model_m_stage1c_ext_opus_review_r1.md)")
    coupling=(
        "[DERIVED] At H/a = 6, increasing βᵢₙ from 1.27 to 1.60 lowers the left leaflet-only central "
        "value from 0.0073 ± 0.0015 to 0.00242 ± 0.00098. The right-side central value changes from "
        "0.0052 ± 0.0020 to 0.0040 ± 0.0013, a reduction within one SE.")
    report=[
        "# Model M Stage M1c-ext · Leaflet twists and the finite-volume fermion spectrum",
        "[DERIVED] The boundary-twist searches resolve two regimes. Both starts find a common positive gap on the four H/a = 4 fields at interior mass −0.9. On every other optimized snapshot–mass pair, two distinct endpoints give small upper bounds on the lowest singular value. On the thickest slab at mass −1.1, four low levels remain separated from the fifth.",
        "[4+1D SUBSTRATE INPUT] The sixteen saved quenched gauge fields have four replicas per geometry, periodic spinors on 8⁴ × 24 sites and exterior coupling 0.45. The two leaflet twists on each field are paired interventions. Errors below are replica standard errors at fixed side, width, mass and coupling.",
        "## Lowest level and gap at interior mass −1.1",width_table,
        search_bound,regimes,
        "[DERIVED] At βᵢₙ = 1.27 the core-compensated M1c means increased from 0.01133 to 0.03327 between H/a = 4 and 8. Leaflet compensation removes that systematic rise. Width fits to the optimized upper bounds describe the residuals of this search procedure.",
        coupling,
        "## Six levels and propagation at H/a = 8",level_table,
        "[DERIVED] On all four replicas at βᵢₙ = 1.27 and mass −1.1, the lowest pair occupies the selected face and the next pair occupies the opposite face. For the left twist, v₀ carries 0.84765 ± 0.00078 probability in the left window with γw = −0.94038 ± 0.00059. For the right twist these quantities are 0.84549 ± 0.00043 and +0.93918 ± 0.00041 on the right. The corresponding u₀ chiralities reverse sign. The gap σ₄ − σ₃ separates these four low levels from the next resolved pair.",
        "[DERIVED] At H/a = 8 the four directional velocity means span 0.772–0.790 on the left and 0.779–0.806 on the right, below the smooth mean-field value 0.9163. The splitting between σ₀ and σ₁ biases the lowest-branch velocity estimate downward relative to a symmetric two-level estimate. Possible branch exchange, directional and sign differences, and the single probe step size also limit a common-velocity interpretation.",
        "![Width dependence, six optimized levels, directional velocities and a single-replica profile](figures/model_m_stage1c_ext.png)",
        "[DERIVED] Panel A shows four-replica means with one standard error. Panels B–D use H/a = 8 and βᵢₙ = 1.27. Panel D shows the same field under two different twists. Shading marks the three-layer leaflet windows. All panels use mass −1.1.",
        f"[Full methods and tables](model_m_stage1c_ext_methods.md) · [Replica estimates]({LINK}/phase2/replicas.csv) · [Full-precision level and chirality estimates]({LINK}/phase2/diagnostics.json)"]
    methods=[
        "# Stage M1c-ext methods and measurements",
        "## Ensemble and twist construction",
        "[4+1D SUBSTRATE INPUT] Sixteen archived zero-persistent-flux 8⁴ × 24 fields have βₒᵤₜ = 0.45, four replicas each at (βᵢₙ, H/a) = (1.27, 4), (1.27, 6), (1.27, 8) and (1.60, 6). The periodic DSG profile uses ε = 0.5, A = 1/3 and zero registration offset. The mass is 0.3 − (0.3 − mᵢₙ)W(w). The Wilson operator uses r = 1, conjugated forward transport, periodic spinors and γw = diag(1,1,−1,−1).",
        "[4+1D SUBSTRATE INPUT] For each side, the per-link twist is arg Σw pMF(w)Pμ(w) divided by 8. The sum uses w/a from −11 to −1 or +1 to +11. The deterministic profile is the normalized projector density of the lowest p = 0 mean-field multiplet, built from the fourth roots of the saved layer plaquettes. This prescription is independent of the quenched eigenvectors. Every link in each of the four parallel directions receives the same direction-specific phase exp(−iθμ) across all 24 w-layers, including the exterior.",
        "[DERIVED] Each of 160 leaflet twists yields six singular pairs of D, computed from D†D with u = Dv/σ. Masses −0.9, −1.1 and −1.3 give 96 searches starting from those twists. The two bounded Brent sweeps visit t, x, y, z in order, with ±0.08 rad/link per coordinate, bracket width ≤0.0005 and warm two-mode evaluations. Each endpoint receives a six-mode solve. Two sweeps certify only the sampled coordinate search. Dispersion uses eight two-mode probes per endpoint for the 32 mass −1.1 starts.",
        "## Independent replicas and width fits",
        "[DERIVED] Each mean uses four gauge fields. SE is the sample standard deviation divided by two. Sides, directions, levels and masses from one field share gauge noise. Paired perturbations are kept separate. The raw, core and smooth mean-field comparisons come from the same snapshot and mass. The table gives means and SEs rounded together. The linked CSVs and JSON retain full numerical precision.",
        width_table,
        search_bound,
        "[DERIVED] For each retained search, the reduction factor divides the best value on the last coordinate of sweep 1 (step 3) by the corresponding value on sweep 2 (step 7). Replica SEs measure field-to-field variation at that budget. They do not quantify the remaining twist-search error.",
        regimes,
        "[DERIVED] The regime test uses the norm of the left–right leaflet twist difference, with each component wrapped modulo 2π/8, and compares vMF |Δθ|/2 with the smooth p = 0 mean-field gap. The two endpoints are 0.0002–0.0013 rad/link apart on the four gapped fields and 0.027–0.121 rad/link apart on the remaining 44 pairs. The mean-field estimate of the positive gap is about 0.005–0.018, below the measured 0.0216–0.0253. Agreement is limited to the regime classification.",
        coupling,
        "[DERIVED] At βᵢₙ = 1.27 we fitted σ₀(H) = A exp[−k(H/a−4)] at H/a = 4, 6, 8 with inverse replica-variance weights (1/SE²), 0 ≤ k ≤ 10. The constant is k = 0. Nominal degrees of freedom are 1 and 2 respectively. With three widths, four fields per width and a boundary at k = 0, these χ² differences describe fit quality and supply no calibrated detection significance.",
        table(["Mass","Face","Twist","A at H/a=4","k","χ² decay (1 dof)","χ² constant (2 dof)"],
              [[r["m"],r["side"],r["stage"],f"{float(r['amplitude_at_H4']):.4g}",f"{float(r['inverse_length']):.4g}",f"{float(r['chi2_decay']):.3g}",f"{float(r['chi2_constant']):.3g}"] for r in fits]),
        "[DERIVED] The −0.7 leaflet-only gaps show strong width dependence on both sides. Every minimum-stage row in the width-fit table fits two-sweep search residuals and has no intrinsic tunneling-length interpretation. At −0.9 the drop after H/a = 4 coincides with the change from the gapped to the proposed node regime.",
        "## Six singular pairs, wall occupancy and chirality",level_table,
        "[DERIVED] The following counts and conditional means use H/a = 8, βᵢₙ = 1.27, mass −1.1 and the final twist. A mode label is exclusive when one three-layer window has weight ≥0.05 and the other is below 0.05. Other profiles are labeled mixed in this table. The probabilities are normalized over all 24 layers. At each occupied face γw is the window chirality density divided by the window probability. Each populated replica has equal statistical weight. A dash denotes zero populated replicas.",
        table(["Twist","k","Vector","Exclusive L/R/mixed (of 4)","Weight L ± SE","Weight R ± SE","γw left ± SE (n)","γw right ± SE (n)"],
              [[r["side"],r["k"],v,"/".join(str(r[v]["labels"].get(s,0)) for s in (*SIDES,"delocalized")),
                *[show(r[v][s]["weight"]) for s in SIDES],
                *[show(r[v][s]["chirality"])+f" ({r[v][s]['chirality']['n']})" for s in SIDES]]
               for r in bench for v in ("v","u")]),
        f"[DERIVED] The separation σ₄ − σ₃ uses the paired difference on each field before averaging. Mode indices order singular values at one twist and do not track states through crossings. All masses, widths, stages and levels have machine-readable replica means, SEs and occupancy counts. [Six-level estimates]({LINK}/phase2/diagnostics.json) · [Individual layer densities, windows and residuals]({LINK}/phase2/modes.csv)",
        "## Dispersion at mass −1.1",
        "[4+1D SUBSTRATE INPUT] Each directional estimate is √max(0, [σ₊² + σ₋²]/2 − σmin²) / sin(0.05) for per-link twists ±0.05 about the search endpoint. The sign-asymmetry observable is |σ₊ − σ₋|.",
        vel_table,
        "[DERIVED] No radicands were clipped. A free isolated Weyl branch with σ²(p) = σ²(0) + v² sin²p gives exactly v under the stencil. At H/a = 4 and control exterior mass +1.87, the finite-width transverse Wilson correction gives |σ₄ − sin(π/4)| = 5.916 × 10⁻⁴. Phase 1 failed its literal 10⁻⁶ free-sine threshold (`requested_sine_pass: false`), while all six levels agreed with the independent finite-slab SVD to 4.67 × 10⁻¹⁵. Orchestrator review resolved this discrepancy before the cloud burst.",
        "[DERIVED] The mean-field column gives the deterministic smooth-control stencil. In the quenched fields the σ₀/σ₁ splitting biases the lowest-branch estimate downward, and branch identity can change at a probe twist. The independent audit’s symmetric two-level sensitivity at H/a = 8 gives about 0.80–0.83, still below the mean-field value 0.9163. A pole speed, continuum limit and exact rotational symmetry remain unresolved. [Round 1 velocity check](model_m_stage1c_ext_opus_review_r1.md)",
        table(["βᵢₙ","H/a","Face","Mean absolute sign asymmetry for t, x, y, z","Clipped / 16"],
              [[b,h,s,", ".join(f"{float(r['mean_asymmetry']):.4g}" for r in vel if (r["beta"],r["H"],r["side"])==(b,h,s)),
                sum(int(r["clipped"]) for r in vel if (r["beta"],r["H"],r["side"])==(b,h,s))]
               for b,h in (("1.27","4"),("1.27","6"),("1.27","8"),("1.6","6")) for s in SIDES]),
        "## Numerical tolerances and provenance",
        "[4+1D SUBSTRATE INPUT] A single-threaded C++17 thick-restart block Krylov method uses a degree-eight Chebyshev filter and Rayleigh–Ritz on D†D. For e = ‖D†u − σv‖, acceptance requires e ≤ tol max(σ, 10⁻⁴) or σe ≤ the normal-equation floor. Leaflet endpoints, optimized endpoints and both signs of each dispersion probe use tol = 2.95 × 10⁻⁶ and floor 10⁻¹². Intermediate Brent evaluations use tol = 10⁻⁴ and floor 10⁻¹¹. The floor is needed near small singular values in float64. Matvecs count applications of D†D. Each solve checks all plaquettes (drift <10⁻¹³) and the adjoint identity on random unit vectors (absolute discrepancy |⟨Dx,y⟩ − ⟨x,D†y⟩| < 10⁻¹²).",
        table(["Tier","Distinct solves","Levels","Floor only","Max e","Max e/σ","Max σe, floor-only","Max plaquette drift","Max adjoint discrepancy"],
              [[k,r["queries"],r["levels"],r["normal_floor_only"],*[f"{r[s]:.4g}" for s in ("max_left","max_relative","max_floor_only_normal","max_plaquette","max_adjoint")]] for k,r in diag["residuals"].items()]),
        "[DERIVED] The counts exclude reused line starts. The floor test bounds a normal residual. At very small σ the relative singular-pair residual can be larger than the nominal tolerance. Residuals certify approximate pairs locally, without establishing branch identity or a global minimum.",
        "[4+1D SUBSTRATE INPUT] The orchestrator reports GCP c2d-highcpu-32 for shards 000–053 and n2-custom-64-81920 for 054–159, both using g++ 12.2.0 with -O3 -std=c++17 -march=native -fcx-limited-range. Host and compiler version are handoff metadata. Per-shard source and executable hashes are independently readable from the archived outputs. Local guard receipts cover the local portions of Phases 1 and 2. Cloud swap telemetry was not supplied.",
        table(["Shard IDs","Executable SHA-256"],[[k,f"`{v}`"] for k,v in diag["binary_sha256"].items()]),
        "[DERIVED] All 160 internal payload digests, manifest-row bindings and source digests passed. Solver source SHA-256 is `"+diag["source_sha256"]["m1c_ext_solve.cpp"]+"` and worker SHA-256 is `"+diag["source_sha256"]["m1c_ext_worker.py"]+"`. The sixteen gauge inputs are bound to the frozen M1c manifest `53076de1efbbb1049286c567bab8c8193c3617e86765eae401a91cdeaa0c7843`.",
        "## Data and reproduction",
        f"Extract the [shard archive]({LINK}/shard_results.tar.zst) into a scratch directory. Its root contains the 160 JSON files and their unified checksum list. The guarded postprocessor takes that directory via `--shards`. Then run `m1c_ext_phase2_report.py --shards` with the same argument for these reports and the final figure. [Phase 1 controls]({LINK}/phase1.md) · [Shard design]({LINK}/shards.json)",
        " · ".join(f"[{label}]({LINK}/phase2/{name}.csv)" for name,label in [
             ("comparisons","Per-snapshot comparisons"),("replicas","Four-replica estimates"),
             ("modes","Six-mode profiles"),("width_fits","Width fits"),("velocities","Paired dispersion probes"),
             ("velocity_summary","Directional means"),("coordinate_evaluations","Coordinate evaluations")]),
        "## All gap estimates",
        table(["βᵢₙ","H/a","Mass","Face","Twist","Raw σ₀","Core σ₀","Mean-field σ₀","Measured σ₀","σ₄ − σ₃"],
              [[r["beta"],r["H"],r["m"],r["side"],r["stage"],*[pair(r,k) for k in ("raw","core","mf","sigma0","sigma4_minus_3")]] for r in reps])]
    (REPORTS/"model_m_stage1c_ext.md").write_text("\n\n".join(report)+"\n")
    (REPORTS/"model_m_stage1c_ext_methods.md").write_text("\n\n".join(methods)+"\n")


if __name__ == "__main__":
    main()
