"""Publish the interpretation alongside the detailed, independently reusable measurement tables."""
from pathlib import Path
import numpy as np
from m1c_common import DATA,ROOT,load,ensembles
from m1c_overview import csvrows
from m1c_static import write_csv
REPORTS=ROOT/"software/stage1_solver/reports"
short="[DERIVED]"
inp="[4+1D SUBSTRATE INPUT]"
def tbl(cols,rows):
    return "\n|"+" | ".join(cols)+"|\n|"+"|".join("---" for _ in cols)+"|\n"+"".join("|"+" | ".join(map(str,row))+"|\n" for row in rows)+"\n"
def link(name,label):
    return f"[{label}](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/{name})"
def val(x,n=3):
    return f"{float(x):.{n}g}" if x is not None and x!="" else "unresolved"
def pm(x,e):
    if x=="" or e=="":return "unresolved"
    x,e=float(x),float(e)
    if e<=0:return val(x)
    dec=max(0,min(10,1-int(np.floor(np.log10(e)))))
    return f"{x:.{dec}f} ± {e:.{dec}f}"
def ci(r):
    hi=r["hi95"]
    return f"{val(r['mass'])} [{val(r['lo95'])}, {val(hi) if hi else 'open'}]"
def make():
    comp=csvrows("fit_comparison.csv");phys=csvrows("static_diagnostics.csv");modes=csvrows("wall_summary.csv")
    thick=csvrows("thickness.csv");scale=csvrows("stiffness_scaling.csv");wf=csvrows("width_fits.csv");cal=csvrows("mass_calibration.csv")
    fdata=load(DATA/"flavor.json");flavor=fdata["rows"];cas=load(DATA/"cas_comparison.json")
    cases={c["name"]:c for c in ensembles()}
    def case(ls,H,beta=1.27,w=16,winding=0):
        return next(v for v in cases.values() if v["kind"]=="static" and v["ls"]==ls and v["h"]==H and v["hi"]==beta and v["lw"]==w and v["winding"]==winding)
    def fit(cs,cut):
        return next((r for r in comp if r["name"]==cs["name"] and r["cut"]==cut),None)
    def tag(c):return f"{c['lt']}×{c['ls']}³×{c['lw']}"
    def fr(sector,u,beta):
        return next(r for r in flavor if r["u"]==str(u) and r["sector"]==sector and r["critical"]==.747 and r["bare"]==beta and r["cutoff"]=="5" and float(r["gtheta"])==.001)
    def met(h,m,b=1.27):return next(r for r in modes if int(r["H"])==h and float(r["m"])==m and float(r["beta"])==b)
    def modelrow(cs):
        r=fit(cs,"strict" if cs["h"] else "R2")
        if not r:return [tag(cs),cs["h"],"unresolved"]+["—"]*5
        return [tag(cs),cs["h"],r["n"],*[val(r[k+"_chi2"],4) for k in ("G3","G4","string","Yukawa")],ci(r)]
    scales=", ".join(f"βᵢₙ = {r['beta']} gives {pm(r['slope'],r['slope_se'])}" for r in scale if r["template"]=="H")
    cut=fit(case(16,3),"strict");hom=fit(case(16,0),"R2")
    branch=lambda r: "3D" if float(r["G3_chi2"])<float(r["G4_chi2"]) else "4D"
    def delta(r):return float(r["G4_chi2"])-float(r["G3_chi2"])
    calmeans={}
    for b in [1.27,1.60]:
        for j in [1,2]:
            subs=[r for r in cal if float(r["beta"])==b and int(r["L"])==8 and int(r["branch"])==j]
            calmeans[b,j]=np.mean([float(r["vertex"] or r["gridmin"]) for r in subs])
    example=met(8,-1.1)
    wfit=next(r for r in wf if float(r["m"])==-1.1)
    loc=[]
    for r in modes:
        if int(r["H"])!=8:continue
        p=float(r["v_window_over_center"]);se=float(r["v_window_over_center_se"])
        both=all(float(r[v+"_window_over_center"])-2*float(r[v+"_window_over_center_se"])>1 for v in ("v","u"))
        chir=all(float(r[v+"_left"])*float(r[v+"_right"])<0 for v in ("u","v"))
        chir=chir and all(float(r["v_"+side])*float(r["u_"+side])<0 for side in ("left","right"))
        if both and chir:loc.append(float(r["m"]))
    main=f"""# Model M · Stage M1c

{inp} The periodic five-dimensional compact-U(1) gauge action uses βₒᵤₜ = 0.45 and βᵢₙ = 1.27 or 1.60. The input widths and mass profiles are fixed. Each compensating twist is determined from its measured wrapping phase. The scalar flavor calculation uses the saved M1b matter response and independently varies the bare plaquette coefficient. The blind lock is `6854983b548be4da9a61a7725cde686ccd43ae23`.

**{short} M1c.1 · Long-distance static response.** At H/a = 3 on 8 × 16³ × 16, {cut['n']} inequivalent displacements lie strictly beyond the width. The {branch(cut)}D periodic kernel has the smaller correlated residual of the two massless templates (Δχ² = χ²₄−χ²₃ = {delta(cut):.1f}). On the same-volume homogeneous Coulomb control the preferred kernel is {branch(hom)}D (Δχ² = {delta(hom):.1f}). The table gives conditional fit statistics at shrinkage 0.35. The very small slab χ² per nominal degree of freedom reflects the strong dependence among spatial separations and the covariance regularization; these statistics do not give calibrated significance levels. Slab cuts are R > H, and homogeneous controls use R ≥ 2a. Model identification also depends on the absolute fit quality, both volumes and the inferred screening interval.
""".replace("3DD","3D").replace("4DD","4D")
    main+=tbl(["Volume","H/a","R vectors","χ² 3D","χ² 4D","χ² string","χ² Yukawa","mγa [95%]"],
              [modelrow(case(l,h)) for l in (12,16) for h in (3,0)])
    main+=f"{short} The thinner H/a = 2 slab shows screening. At βᵢₙ = 1.27 the conditional R ≥ 2a Yukawa mass intervals exclude zero on both spatial volumes. A massless 3D interpretation therefore depends on thickness.\n\n"
    main+=f"""{short} The fitted inverse-coupling slopes per lattice width on 12⁴ × 16 are {scales}. These are conditional on the 3D template. At βᵢₙ = 1.27 the H/a = 3 preference survives the increase to Lᵥ = 24. The largest slab-volume 95% Yukawa interval at this width includes zero and extends to 0.136. At H/a = 4 and 6 the strict long-distance comparison is less discriminating. The core already has high plaquette order at H/a = 2, and its potential flattens relative to the confining exterior. These widths do not locate a thermodynamic minimum thickness. The 12⁴ × 16, H/a = 3 exterior increment at βᵢₙ = 1.27 is approximately 1.50 ± 0.02 in lattice units.

**{short} M1c.2 · Shifted Wilson masses.** The compensated 8⁵ calibration at β = 1.27 places the first and second gap minima near {calmeans[1.27,1]:.2f} and {calmeans[1.27,2]:.2f}. At interior mass −1.1 the four-start means are
"""
    main+=tbl(["H/a","σ₀ compensated","σ₀ raw","σ₀ smooth mean field","σ₁/σ₀","v leaflet-window / center"],
        [[H,*[pm(met(H,-1.1)[k],met(H,-1.1)[k+"_se"]) for k in ("comp0","raw0","MF_min","ratio","v_window_over_center")]] for H in [4,6,8]])
    main+=f"""{short} At H/a = 8 and mᵢₙ = −1.1 the conditional left/right chiralities of v are {pm(example['v_left'],example['v_left_se'])} and {pm(example['v_right'],example['v_right_se'])}. The corresponding u values are {pm(example['u_left'],example['u_left_se'])} and {pm(example['u_right'],example['u_right_se'])}. An exponential width fit at this mass gives χ² = {val(wfit['chi2_exp'])} (1 degree of freedom), versus {val(wfit['chi2_floor'])} for a constant (2 degrees of freedom). Across the H/a = 8 scan, both vectors have enhanced three-layer leaflet windows above a two-standard-error margin and opposite mean chiralities at the two faces for these masses: {', '.join(map(str,sorted(loc))) or 'none'}. This finite-volume statement concerns quenched modes.

{short} The shifted masses recover localized, oppositely chiral leaflet modes. Their gap has a separate width dependence. At mᵢₙ = −0.7 it falls over H/a = 4, 6, 8, with a fitted decay length ξw/a ≈ 1.6. At −1.1 it rises over those widths even as both profiles concentrate on the leaflets. The smooth mean-field control misses this rise. The three widths and four independent backgrounds per width leave asymptotic tunneling open.

**{short} M1c.3 · Positive-A₀ flavor thresholds.** At Λℓ₀ = 5, gθ = 0.001 and β𝚌 = 0.747, the smallest integer thresholds on the saved affine response curves are
"""
    main+=tbl(["βbare","A, u = 0.1","A, u = 0.2","B, u = 0.1","B, u = 0.2"],
              [[b,*[fr(sec,u,b)["integer"] or "no interval" for sec in ("A_one_loop","B_flat_large_N_diff") for u in (.1,.2)]] for b in (0,.3,.45,.6)])
    main+=f"""{short} At zero bare coupling the interior, exterior and A₀ constraints have no common solution at this matching scale. The original M1b flavor grid contains 200. The methods distinguish its actual rows from the nominal 256 interpolation.

[Methods and measurement tables](model_m_stage1c_methods.md) · [Figure](../figures/model_m_stage1c.png) · [Manifest](../../../research/pde_ledger_v3/_measurements/model_m_stage1c.json)
"""
    (REPORTS/"model_m_stage1c.md").write_text(main)
    methods=f"""# Model M · Stage M1c methods and measurements

## Substrate and preparations

{inp} Sites have ordering (w,z,y,x,t), with t fastest. All five U(1) links are integrated with Haar measure. The action is Σₚ βₚ(1−Re Uₚ). The centered DSG profile has z = asinh(3) tan(πw/Lᵥ)/tan(πH/2Lᵥ) and W = 1/[1+sinh²(z)/9]. Parallel plaquettes sample βₒᵤₜ + (βᵢₙ−βₒᵤₜ)W on site layers and normal plaquettes on forward half-layers. Widths and lattice extents in these tables are in spacing units. Homogeneous controls use constant β. There are no dynamical Wilson determinants in these quenched measurements.

{inp} The link sampler uses the M1b Wilson staple and Metropolis trial followed by a staple reflection, adapted to independent temporal, spatial and normal extents. All M1c gauge fields are new. Static cold chains discard 240 sweeps and record 192 observations at three-sweep intervals. Snapshots are taken at burn completion and after each 48 observations. A separate 12⁴ × 16, H/a = 3 start carries one prescribed (t,x) winding. Its flux history and observables stay separate. Both requested volumes were run for the thin βᵢₙ = 1.60 controls, and 12⁴ × 16 also has H/a = 4, 6 to test thickness scaling at this coupling. The depth controls use 12⁴ × 24. Each input record includes its seed. The homogeneous calibration uses two independent cold chains per β and volume. The fermion slabs use four independent cold chains per β and width. Each discards 192 sweeps and runs 128 more before its spectral snapshot. Independently seeded end configurations supply the four wall replicates. [{short} Ensemble inputs and raw measurements](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data)

## Winding and holonomy

{short} The oriented plaquette is Uμ(x) Uν(x+μ) Uμ(x+ν)* Uν(x)*. Summing its principal angles on each complete wrapped μν torus gives 2π times an integer because the product of the plaquettes telescopes. Every saved configuration retains the integer arrays for all ten orientations, indexed by the three spectator coordinates. An entire slice with at least 80% identical nonzero integer winding flags coherent flux. This test uses every choice of spectator coordinate and is applied at each snapshot. A primary chain entry marked zero throughout has no such nonzero slice on any saved field. Individual nonzero local plane fluxes in a disordered exterior remain in the census. Sparse snapshots cannot exclude excursions between saves. The winding control carries its own label even if its winding relaxes. {link("flux_census.csv","Plane counts and flux flags")}

{short} For each direction, the core twist removes arg ⟨∏Uμ⟩/Lμ from every link phase in that direction. The core is exactly W > 1/2 (the nominal endpoints are excluded). In a homogeneous calibration the mean is over the entire volume and all five directions are twisted. Closed plaquettes have one positively and one negatively oriented occurrence of each twist, so their factors cancel. A winding loop acquires exp(−i Lμ θ̄μ). Its wrapping phase vanishes after compensation if the initial complex mean is nonzero. Each saved audit records the loop phases and magnitudes, integer census, direct maximum plaquette difference, and residual core-loop phase. This is a change in fermion holonomy on a torus that preserves gauge action.

## Static sources and finite periodic models

{short} Each measured wrapping line is stored both raw and conditionally integrated. For local staple s the single-link conditional expectation is (s/|s|) I₁(|s|)/I₀(|s|), evaluated by linear interpolation on the sampler’s 1/256 staple grid. Temporal links of one straight line share no plaquette. For nearest-neighbor lines, integrating one side and averaging over orientations avoids the shared-plaquette dependence. More distant pairs permit both integrations. A spatial FFT computes all translations and the full cubic reflection/permutation orbit average at each inequivalent displacement. The primary layer is w=0 even for H/a=2. The exterior readout uses w=Lᵥ/2. From the real pair mean C, aV = −ln C/Lₜ is reported where C exceeds three within-chain standard errors. Exterior sign-indefinite estimates remain recorded. {link("static_potentials.csv","All source separations and autocorrelations")}

{short} On a periodic Fourier mode, −Δ has eigenvalue λ = Σ(2−zⱼ−zⱼ⁻¹) = Σ4 sin²(kⱼ/2). The Fourier coefficients of its zero-mean inverse are 1/λ except at the origin, where they vanish. For each of L = 12, 16, 24 the finite geometric sum of powers of a nontrivial Lth root vanishes and the sum at unity is L. Taking the product for the three or four coordinates proves −ΔG = δ − 1/volume on each specified torus. The 4D table evaluates at normal separation zero. SymPy formed the symbolic shift multiplier and exact trigonometric eigenvalues, then evaluated the finite inverse by multidimensional FFT. Wolfram independently inverted the normal spectrum before taking its 3D Fourier transform. Across {cas['rows']} vector/geometry rows, the largest differences are {cas['max_G3']:.1e} for G₃ and {cas['max_G4']:.1e} for G₄. Numerical tables carry floating-point rounding. {link("green_sympy.csv","SymPy/FFT values")} · {link("green_wolfram.csv","Wolfram values")} · {link("cas_comparison.json","Cross-engine check")}

{short} Errors take the larger of the initial-positive-pair autocorrelation estimate and the contiguous block-mean error. For a distance cut, the shared covariance block length is the largest selected marginal block length, capped at 24 observations to retain at least eight blocks. Diagonal variances use the autocorrelation-aware delta-method errors of V. Off-diagonals use correlations of the common block means with diagonal shrinkage 0.15, 0.35 and 0.65. At the primary 0.35 value a leave-one-distance-out refit uses the Schur complement of the inverse covariance, profiles the mass again, and retains the conditional prediction residual and coefficient range. Cross-distance pulls, χ², AIC and BIC are conditional diagnostics with an estimated covariance. Split-half differences measure drift separately. {link("layer_plaquettes.csv","Orientation-by-layer records and drift")} · {link("static_diagnostics.csv","Core/exterior summary")}

{short} The templates have an additive self energy and a nonnegative coefficient multiplying −G₃, −G₄, −G₃(m) or Rper. The minimum-image Euclidean norm gives Rper. The Yukawa sum uses 1/(λ+m²) with the zero mode omitted. Its profiled nonnegative mass grid includes zero and 180 log-spaced positive values from 0.004 to 6. The quoted nominal 68% and 95% intervals interpolate Δχ² = 1 and 3.84146. An open upper endpoint means that the scan fails to bound it. AIC = χ²+2k and BIC = χ²+k ln n use k=2 or 3. The full table supplies each model’s coefficient, uncertainty, χ², dof, χ²/dof, AIC/BIC, mass intervals and leave-one-out diagnostics, including R≥2, R≥max(2,H) and R>max(a,H). The reported homogeneous comparison uses R≥2a. {link("static_fits.json","All fits, mass profiles and shrinkage variants")} · {link("fit_comparison.csv","Model comparison table")}
"""
    selected=[r for r in comp if r["cut"]=="RH"]
    methods+=tbl(["[DERIVED] geometry","H","βin","start","R vectors","χ²₃/dof","χ²₄/dof","χ² string/dof","χ² Yukawa/dof","mγa [95%]"],
                [[tag(cases[r["name"]]),cases[r["name"]]["h"],cases[r["name"]]["hi"],"wound" if cases[r["name"]]["winding"] else "cold",r["n"],
                  *[val(r[k+"_chi2_dof"]) for k in ("G3","G4","string","Yukawa")],ci(r)] for r in selected])
    methods+=f"""
{short} Strong-coupling exterior pair means can be smaller than their direct errors. For each cold slab and both confined controls a separate exact character expansion of the same periodic action writes exp(β cos θ) as Σₙ Iₙ(β)exp(inθ). Link integration enforces integer closed surfaces away from the static source. Cube moves and all ten torus winding-sheet proposals preserve the target. A source strip grows or shrinks by one plaquette, with weight ratio Iₙ₊₁/Iₙ or Iₙ₋₁/Iₙ. At areas Lₜ, 2Lₜ, 3Lₜ it wraps time. Equal-sample Bennett ratios give the forward/reverse log partition ratios. Each path starts with 24 full sweeps. Each step takes another full sweep, 12 local sweeps and 72 measurements including three more full sweeps. Local cube sweeps near the source are independent of the occupation and preserve the same measure. The dual ratio sums gauge sectors of the full action. It serves as an independent exterior check alongside the central-ensemble direct measurements. The quoted R=2→3 slope uncertainty is the largest of the summed per-step standard errors divided by Lₜ, half the forward/reverse spread and the slice-to-slice scatter of the mean. {link("exterior_potential.csv","Exterior energies, increments and spreads")} · {link("exterior_steps.csv","Elementary insertion free energies")}
"""
    methods+=tbl(["[DERIVED] geometry","H","βin","Q flag","core P∥","exterior P∥","exterior slope from 2→3"],
        [[tag(cases[r["name"]]),cases[r["name"]]["h"],cases[r["name"]]["hi"],"zero" if r["zero"]=="True" else "coherent",
          pm(r["core"],r["core_se"]),pm(r["ext"],r["ext_se"]),pm(r["exterior_slope"],r["slope_se"])] for r in phys])
    methods+=f"""
{short} At each deconfined-width candidate the fitted coefficient of −G₃ is g₄². Inverting the coefficient and propagating its conditional error gives the table below for R≥max(2,H). For comparison the measured plaquette-weighted stiffness is Σβ⟨P∥⟩; its excess version uses β−βout. Four-width scaling fits use independent equal-geometry ensembles with free intercepts. The sums describe the imposed gauge profile. Their normalization and quantum renormalization are tested by the measurement. {link("thickness.csv","All thickness estimators")} · {link("stiffness_scaling.csv","Slopes and fit quality")}
"""
    methods+=tbl(["[DERIVED] geometry","βin","H","1/g₄²","Σβ","Σ(β−βout)","Σβ⟨P∥⟩"],
        [[tag(cases[r["name"]]),r["beta"],r["H"],pm(r["inverse_g2"],r["se_inverse"]),val(r["beta_sum"]),val(r["excess"]),val(r["weighted"])] for r in thick if int(r["H"]) and r["zero"]=="True" and cases[r["name"]]["winding"]==0])
    methods+=f"""
## Wilson masses and chiral profiles

{inp} The five-dimensional r=1 Wilson stencil has four-component Euclidean spinors, γw = diag(1,1,−1,−1), conjugated forward transport, and periodic boundaries. It is built from the pinned M1b stencil, acting exclusively on new M1c inputs. The interior scan uses m(w)=0.3−(0.3−mᵢₙ)W(w). The two lowest Ritz pairs of D†D give right singular vectors v. Their singular values are ‖Dv‖ and u = Dv/σ. The explicit left residual ‖D†u−σv‖ is independently recorded for both modes; every mass also has a randomized adjoint check. Complex Hermitian iteration uses a 28-vector Krylov space and relative tolerance 3 × 10⁻⁶. The solve records the complete probability and chirality densities of each vector. Four-start standard errors describe this small quenched sample.

{short} With constant mean-field links u₀ = ⟨P⟩¹⁄⁴ the Wilson scalar term is m + rΣ(1−u₀ cos p). The sine term vanishes at each corner. Solving for zero gives m₁ = −5r(1−u₀), m₂ = −2ru₀−5r(1−u₀), with five choices of one π component. The interacting calibration scans both branches from +0.2 to −2.8 in increments of 0.2 and refines each coarse minimum within ±0.2 at increments of 0.05. The local parabola uses σ² and three adjacent masses. A positive finite-volume singular minimum does not by itself prove a thermodynamic gap closing or its multiplicity. The table lists the two independent fitted vertices, and the individual raw spectra and tadpole estimates are retained. {link("mass_points.csv","All calibration points")} · {link("mass_calibration.csv","Mass calibration by configuration")}
"""
    methods+=tbl(["[DERIVED] β","L","branch","m minimum, run 1 / 2","minimum gap, run 1 / 2","mean field, run 1 / 2"],
        [[b,l,j,*[" / ".join(val(r[k] or r["gridmin"],4) for r in cal if float(r["beta"])==b and int(r["L"])==l and int(r["branch"])==j) for k in ("vertex","sigma","tadpole")]] for b in (1.27,1.6) for l in (6,8) for j in (1,2)])
    methods+=f"""
{short} The smooth control uses each saved field’s layer plaquettes, with site brane hops P∥(w)¹⁄⁴ and forward normal hops P⊥(w+1/2)¹⁄⁴. In a parallel momentum block the diagonal Wilson scalar is 5+m(w)−u∥(w)Σcos p. The parallel spin term is i u∥(w)γ·sin p. A fixed Spin(4) rotation aligns this vector with one gamma matrix and commutes with γw, leaving two identical spin blocks. The lower spin component hops forward with −uᵥ(w+1/2) and the upper component hops back with −uᵥ(w−1/2). Direct SVD of the 2Lᵥ block for each of 70 permutation/reflection classes covers all 8⁴ momenta. Each snapshot’s meanfield.json gives p=0 and the global minimum, winning momentum, degeneracy and both profiles averaged over the degenerate lowest subspace.

{short} pᵥ and pᵤ sum squared spinor components over the four parallel coordinates. The leaflet windows each contain three layers centered at ±H/2; even at H=4 both exclude the center. Window/center divides their total weight by 6p(0). Separate left and right peak/center ratios, the largest peak, window weights, exterior probability and conditional γw polarizations are retained. The two vectors are analyzed independently. The label “peak/center” is the largest value in the two windows divided by the center probability. The width fit minimizes the four-start-mean χ² for A exp(−H/ξw) vs a constant for each interior mass. With three widths the fits have only one and two residual degrees of freedom. The error bars omit finite-volume and topology-selection systematics. {link("levels.csv","All raw and compensated singular values and residuals")} · {link("wall_metrics.csv","Per-snapshot wall and mean-field observables")} · {link("wall_summary.csv","All ensemble mean values and errors")} · {link("mode_profiles.json","Individual layer profiles and polarizations")} · {link("layer_modes.csv","Ensemble layer profiles")} · {link("width_fits.csv","Exponential and floor comparisons")}
"""
    methods+=tbl(["[DERIVED] β","H","mᵢₙ","σ₀ comp","σ₁ comp","σ₀ raw","MF minimum","v window/center","v left / right γw"],
        [[r["beta"],r["H"],r["m"],*[pm(r[k],r[k+"_se"]) for k in ("comp0","comp1","raw0","MF_min","v_window_over_center")],
            val(r["v_left"])+" / "+val(r["v_right"])] for r in modes])
    methods+=f"""
## Matter-flavor lookup

{inp} The bare plaquette variation is 0, 0.30, 0.45, 0.60. The matching anchor is Λℓ₀=5, gθ=0.001, with ε and κ²=1+ε/4 as in M1b. β𝚌=0.747 is tested again at 0.7455 and 0.7478. The complete lookup also covers the other saved cutoff and loop-coupling values. Candidate B uses the fixed-length difference convention and the homogeneous large-N saddle. No finite-N Higgs boundary was measured.

{short} At fixed matter inputs each stiffness is βbare+βψ+Nβz,1. Write Δε=E+eN and Δκ²=K+kN. Homogeneous matching gives B₀=ε−E−eN and A₀=1−K+E/4+N(e/4−k). Both CAS programs independently solve the two matching equations and the stiffness boundary. Intersect the three strict affine inequalities for interior, exterior and A₀ with N>0. A lower endpoint is an infimum; an integer exactly on it is excluded. The program uses rational arithmetic on the stored decimal data and checks the original matched A₀ rows. A separate calculation interpolates the full responses and matched first harmonic, checks the available flavor grid for linearity and verifies the minimum integer at all 48 anchor settings. Numerical decisions inherit the original integration precision and transition uncertainty. No M1b integral or measurement was replayed. {link("flavor_all.csv","All homogeneous feasible intervals and limits")} · {link("flavor.json","Optimized flavor thresholds and witnesses")} · {link("matching_epsilon.csv","Shifts and B₀ at all eight reference ε")} · {link("flavor_ceiling.csv","Maximum stiffness allowed by exterior and A₀")}
"""
    frows=[]
    for sec in ("A_one_loop","B_flat_large_N_diff"):
        for u in (.1,.2):
            for b in (0,.3,.45,.6):
                rr=fr(sec,u,b);end=[r["integer"] for r in flavor if r["sector"]==sec and float(r["u"])==u and r["bare"]==b and r["cutoff"]=="5" and float(r["gtheta"])==.001 and r["critical"]!=.747]
                frows.append([sec[0],u,b,val(rr["infimum"],5) if rr["infimum"] is not None else "∅",rr["integer"] or "∅",
                             " / ".join(str(n) if n else "∅" for n in end),rr["saved_grid"] or "∅",rr["nominal_grid"] or "∅",
                             val(rr["delta_eps"]) if rr["integer"] else "—",val(rr["delta_kappa2"]) if rr["integer"] else "—"])
    methods+=tbl(["[DERIVED] candidate","u","βbare","strict lower endpoint","integer","integer at low / high β𝚌",
                 "saved grid","nominal grid","Δε at integer","Δκ² at integer"],frows)
    methods+=f"""
{short} The saved N grid is 4, 16, 64, 100, 200, 512. The nominal grid listed in the task substitutes 256 for 200. Its column uses interpolation at 256. A missing discrete-grid solution can coexist with a feasible continuous interval and integer solution between grid points. At the reference κ² target, the first-harmonic condition is independent of ε, while B₀ varies with ε. The sealed inventory includes referenced sources and raw guard evidence. [Figure](../figures/model_m_stage1c.png) · [Manifest](../../../research/pde_ledger_v3/_measurements/model_m_stage1c.json)
"""
    methods+=f"""
## Reading the figure and seal

{short} Panels A and B show all resolved source vectors on the larger spatial lattice. The curves pass through the exact predictions along (x,0,0), then (8,y,0), then (8,8,z). Panel A uses R > H and panel B uses R ≥ 2a. Coincident dotted and solid curves indicate the Yukawa fit selected zero mass. Panel C compares the inverse fitted coupling with both the total and the excess integrated input stiffness. The table above includes the plaquette-weighted sum.

{short} Panel F shows exponential fits constrained to a nonnegative inverse decay length. A horizontal fitted curve means the minimum reached zero inverse decay length. At mᵢₙ = −1.1 the measured gap rises with width and neither the horizontal nor the decreasing fit describes it well. At −0.7 the fitted decay length is about 1.6 lattice spacings and the three-layer localization and chirality criteria also hold at H/a = 8.

The manifest indexes the scientific payload and guard records. The detached checksum file also authenticates the final publication guard’s terminal records, which become available after that guard exits.
"""
    (REPORTS/"model_m_stage1c_methods.md").write_text(methods)
if __name__=="__main__":make()
