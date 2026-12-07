**VERDICT: REVISE**

## 1. Executive summary

The pipeline is sound. Every one of the 2,611 manifest hashes matches the files on disk, and the M1b inputs are hashed and unmodified. I re-ran the correlated fits from the saved `lines.bin` using the authors' own functions and they reproduce exactly. The thickness slopes and the H/a = 3 three-dimensional Coulomb preference on 8×16³×16 hold up under every shrinkage value, distance cut and leave-one-width-out variant. Three presentation problems change what may be claimed:

- **H/a = 2 screening.** The "screening" claim at βᵢₙ = 1.27 depends on a single displacement (R = 2a).
- **Homogeneous control.** The control's discriminating power is quoted at a different distance cut from the slab result it is compared against.
- **Fermion gap.** The rising gap at deep masses is neither tunneling nor an unexplained effect. It comes from the leaflet's own holonomy, which the twist leaves in place because it removes only the core-average phase. Panels E and G and the "two-face" chirality wording misdescribe what the modes are.

## 2. Blocking issues

**B1. The H/a = 2, βᵢₙ = 1.27 screening claim does not survive the report's own robustness variants.**
- At R ≥ 2a and shrinkage 0.35, the 95% intervals are [0.082, 0.31] and [0.134, 0.252].
- Removing only the R = 2 vector (the strict R > H cut) gives 0 [0, 0.212] on 12⁴×16 and 0.134 [0, 0.214] on 8×16³×16.
- On 12⁴×16 at shrinkage 0.65, even the R ≥ 2a cut gives [0, 0.255].
- The leave-one-out mass range is already [0, 0.219].
- The saved fits themselves show this Yukawa mass picks up the short-distance crossover from 4D to 3D behaviour:
  - Fits that include R < H give "masses" of 0.30, 0.46 and 0.50 at H/a = 3, 4 and 6, which disappear at R ≥ H.
  - The homogeneous 5D control gives m ≈ 0.6 purely from template mismatch.
- βᵢₙ = 1.60 at H/a = 2 is the robust case: it excludes zero under every cut and shrinkage. Yet the main report highlights the fragile β = 1.27 case.
- The 1.60 case also fails under stricter cuts I ran: on 8×16³×16 the interval includes zero from R ≥ 2.5, and on 12⁴×16 from R ≥ 3.5. On 8×16³×16 the point estimate drifts down steadily (0.172 → 0.093 as R_min rises).
- Two more features point to geometry, not screening:
  - The apparent mass is larger at the more ordered β = 1.60 than at 1.27.
  - It is larger at temporal extent 12 than at 8, the reverse of thermal screening.
- Both fit a finite-thickness crossover: at β = 1.60 the region with β(w) above the transition reaches past |w| = H/2.
- **Required:** replace "shows screening" with a statement about a crossover-sensitive, cut-dependent apparent mass, and label the distance cut on the methods table.
- The methods-table entry m_γa = 0.179 [0.0511, 0.257] (H/a = 3, β = 1.60) uses R ≥ max(2, H), which includes R = 3a. Under strict R > H it is 0.152 [0, 0.251] at all three shrinkages, so that one is an R = H crossover effect.

**B2. The homogeneous control is quoted at a different distance cut from the slab claim.**
- Δχ² = −757.7 is the control at R ≥ 2a. At the slab's own cut (R > 3) the same control gives:
  - −30.9 on 8×16³×16;
  - only −2.8 on 12⁴×16, reversing sign to +2.6 at R ≥ 4.
- The shape correlation between the G₃ and G₄ templates is 0.988–0.991 for R > 3, because the w-periodic G₄ becomes three-dimensional for R ≳ L_w/2π ≈ 2.5.
- The slab result still stands on 8×16³×16 (+40.0 against −30.9 at the same cut). On 12⁴×16 it is weak: +14.2 against −2.8.
- **Required:** report the control at the same cut as the slab.

**B3. The M1c.2 mode identity and figures misdescribe the modes.**
- **(a) Single-wall modes.** At deep masses each mode-0 vector sits on one wall. At H/a = 8 the window weights are about 0.85–0.99 on one face and 10⁻⁶–10⁻⁵ on the other.
- **(b) Panel G is a replica average.** Its two unequal peaks average four single-wall modes: three on the left and one on the right at H/a = 8, m = −1.1.
- **(c) Chirality on empty faces.** The "opposite chiralities at the two faces" criterion includes conditional γw values computed on faces holding ~10⁻⁶ of the weight. At H/a = 8, m = −1.8 these are 0.44, 0.65 and −0.67 and feed the table's 0.734.
- **(d) What σ₁ is.** In 43 of 48 deep-mass cases, mode 1 sits on the same wall as mode 0, so σ₁/σ₀ (1.08 at H/a = 8) is the spin-doublet splitting of one wall's Weyl mode. It is neither an excited state nor the other wall. Panel E ("Separation of the two modes") needs relabelling.
- **(e) Origin of the rising gap** (diagnosed in section 3). The report should say that this gap measures uncompensated holonomy at the leaflet, so it cannot test chiral survival or tunneling.

## 3. Non-blocking notes and physics diagnosis

**Rising-gap plateau: hypothesis (i), confirmed.**
- The twist rotates all links by the mean wrapping phase over the core layers, |w| < H/2. The leaflet layers at ±H/2 are excluded from that mean and keep their own residual holonomy.
- Test: weight each layer's complex wrapping-loop mean (from the saved compensated fields) by the mode's own layer profile. Then compare the free-Weyl floor |p| = √Σ sin²(φ_μ/L) with the measured σ₀ for each configuration. Correlations:

| Mass | Compensated | Raw |
|---|---|---|
| −1.8 | 0.915 | 0.994 |
| −1.5 | 0.909 | 0.995 |
| −1.1 | 0.957 | 0.996 |
| −0.7 | 0.078 | 0.989 |

- The ratio σ₀/|p| is about 0.76–0.82, consistent with a link-renormalization factor.
- At m = −1.5, the predicted floor (0.023 → 0.031 → 0.044 for H/a = 4 → 6 → 8) tracks the measured σ₀ (0.015 → 0.021 → 0.036).
- This explains:
  - the plateau being independent of mass (it is a property of the gauge background at the wall);
  - the falling gap at m = −0.7 (ξ_w ≈ 1.6): the broad mode averages over the compensated core;
  - the mean-field control missing the rise (it has no holonomy).
- The other candidates are ruled out or secondary:
  - (iii) Krylov convergence: the largest relative residual is 3×10⁻⁶ and the adjoint check passes at 3×10⁻¹⁴.
  - (ii) and (iv), a gauge-disorder floor, can only account for what holonomy does not (r ≈ 0.91 rather than 0.99 after compensation).
- **Caveat:** this is my read-only cross-check. To adopt it in the record, the authors' instrument should reproduce it.
- **Suggested control:** compensate using the leaflet layer's own holonomy, or scan twisted boundary conditions.

**Panel A offset is not a bug.** The G₃ curve sits below 99% of the points, with a mean residual of +2.1×10⁻⁴ (about 0.6σ). That residual is the same on the plotted path (+2.36×10⁻⁴) as off it (+2.09×10⁻⁴), so the (x,0,0) → (8,y,0) → (8,8,z) path is not the cause. With a median correlation of 0.95 between separations, a uniform shift is almost free in the correlated fit, which puts the offset below all the data. The panel should say so, or the display could refit the offset on the diagonal.

**Thickness slopes are robust.** Slope against H at β = 1.27 ranges 0.72–0.80 across cuts and shrinkages, with leave-one-width-out values of 0.63–1.02. At β = 1.60 the range is 1.04–1.19. Against excess stiffness the slopes are 0.89–1.05. The slope near 1 is largely built in, since d Σ(β − β_out)/dH ≈ βᵢₙ − β_out. The H/a = 4 and 6 points are conditional on the 3D template (the report says so), and at β = 1.60 the fitted 1/g² drifts upward as R_min increases.

**Exterior dual check.** The 2 → 3 slopes of about 1.50 match the leading strong-coupling value at β = 0.45 (≈1.515). The source sits at w = L_w/2, so this confirms bulk confinement only, not confinement next to the wall.

**M1c.3.** The arithmetic is exact rational arithmetic, there is no M1b replay, and both input hashes are sealed. Candidate B has no interval at gθ = 0.001 and 0.1, but it **is feasible at gθ = 10⁻⁶** (N = 1009–1011 at β_bare = 0, down to 184 at 0.6) for both Λℓ₀ = 5 and 10. The report scopes its statement to the anchor but should disclose this. Candidate A's thresholds (304/199/94) are the same at gθ = 10⁻⁶ and 10⁻³: they come from the interior stiffness boundary, and A₀ > 0 only becomes binding at β_bare = 0.

**CAS.** The "circulant inverse" and plaquette identities are trivial rewrites. The real checks are the numeric Poisson residual and the cross-engine agreement at the 10⁻¹⁷ level, and the two engines share the zero-mode convention by construction.

**Overall χ² scale.** χ²/dof of about 0.04 means none of the Δχ² values, including the Δχ² = 3.84 mass intervals, are calibrated. The report acknowledges this for model comparison, but it also undercuts the "intervals exclude zero" statement in B1.

## 4. Verification checklist

| Item | Status |
|---|---|
| Manifest sha256 `e4a85d5e…` and 2,611 payload hashes (scripts, reports, figure, M1b inputs) | ✅ all match |
| Main-report fit table (155/74 vectors, χ² 5.803/45.8/730.8, 1.829/16.02, Δχ² 40.0 and −757.7) | ✅ |
| Main table vs methods table distance cuts (strict vs R ≥ max(2, H)) | ⚠ methods-table cut unlabelled |
| Correlated fits reproduced from raw `lines.bin` | ✅ exact |
| H/a = 2 and H/a = 3 (β = 1.60) mass intervals under cut and shrinkage variation | ❌ not robust (B1) |
| Homogeneous control at the matched cut | ❌ (B2) |
| Slopes 0.786 ± 0.084, 1.18 ± 0.11, 0.97 ± 0.10, 1.04 ± 0.09 | ✅ reproduced and robust |
| L_w = 24 stability (2.82 ± 0.11 vs 2.72 ± 0.10) | ✅ |
| Flux census: 43/43 primary chains zero, wound control coherent, twist invariance 8×10⁻¹⁶ | ✅ |
| Calibration minima −0.28 and −2.16, and mean-field values (−0.235 / −2.141) | ✅ |
| Fermion table numbers (σ₀, σ₁/σ₀, window/centre, chiralities, width fits) | ✅ match CSVs; interpretation ❌ (B3) |
| Krylov and adjoint residuals | ✅ |
| Flavor table and exact-integer cross-check (48 summaries) | ✅; B feasibility at gθ = 10⁻⁶ undisclosed |
| SymPy–Wolfram Green-function agreement (2.8×10⁻¹⁷), no kernel messages | ✅ |
| Figure panels A, E and G | ⚠ A needs a caption; E and G mislabelled (B3) |
| Pre-registration files | Not opened |

All my checks were read-only inline Python, with scratch output only in `/tmp`; no repository file was modified.
