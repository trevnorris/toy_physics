# Path A Stage A1 (`P4-Path-A-form-factor`): independent referee report

**Verdict: REVISE.** The computational core holds up. Every quantity I recomputed independently agrees with the saved data, often to 15–20 digits. Two headline claims, though, are framed in a way that changes what a reader may conclude, and the data contradict that framing. Both fixes are prose-only; no recomputation is needed.

## Scope and method

Baseline `73289231ef96`, branch `ledger-v3-rebuild`. I did not open the three excluded preregistration documents, and I modified no repository file (git status stayed at 345 entries; the manifest hash is unchanged). My own scripts live in `/tmp/a1rev/` (`bv.py`, `sharp.py`, `rouche.py`, `count.py`, `r2.py`, `r2mpw.py`, `r3s0.py`, `r3pole.py`, `r3k2.py`, `r3dirac.py`, `portal4.py`, `p2final.py`, `static3.py`). The kernels are built from my own heat-kernel derivation, not from the authors' code.

Three of my runs failed and were discarded, not used:
- A first double-precision R2 winding count hit the 10-minute background limit and was stopped. Its replacement produced π-sized phase jumps: Gauss quadrature is unreliable near the cut.
- One high-precision R2 kernel without singular-point breakpoints was inaccurate near the real axis.
- A first portal run lost its precision.

The counts below come from replacement scripts (a breakpoint kernel and higher-precision portal integration), and I checked their accuracy before relying on them.

## A. Independent recomputation

**A1. Barvinsky–Vilkovisky form factors (Route A): confirmed.**
- I derived F_W and F_R for the scalar (general ξ), Dirac and Maxwell+ghost bundles from the general nonlocal heat-kernel structure. The symbolic difference from the reported expressions is exactly 0 in all six cases.
- Small-u limits recover A₁ = {1/6−ξ, 1/3, −2/3}, b_W = {1/120, 1/20, 1/10} and b_R = {(ξ−1/6)²/2, 0, 0}.
- The β-polynomial weights used in the kernels reproduce F_W and F_R to about 1e-31, including at u = 3+4i.
- Route B spot check: the stored spin-2 tensor components match my Route A combination u·A₁/2 − u²F_W in all three bundles, up to the common factor −1/2. Examples: scalar ∝ f+uξ−1; Dirac ∝ fu+4f−4; Maxwell ∝ (u+2)(fu+2f−2).
- I did not rebuild the full 300-component Route B tensor or the 38-row dimensional audit.

**A2. R1 massless minimal scalar, spin 2: confirmed, and the Rouché proof is sound.**
- I represented J₃ as ∫₀¹ E₃(qα(1−α))dα, independent of the authors' ₂F₂ form. The root is z/Λ² = 8.529255641636004131342766403 + 21.828761596343159991761956492i, and h·Res = 15.18305623759514839605828922 − 2.734011199045883482625845650i. Both match to all digits shown.
- I also checked the J₁ closed form and the recurrence to about 1e-41.
- Argument-principle counts on Re z ∈ [−10,40], Im z ∈ [1,H] give 1, 3 and 6 for H = 40, 80, 160, as reported.
- Rouché proof: I checked each step analytically and numerically.
  - The contour rotation and the bound |1+4t/Z| ≥ 1/√2.
  - Both remainder bounds, including the constant 2^{7/4}/6.
  - The contraction of T_n (displacement 0.308 at n=20, falling with n).
  - On the circles: y·min|L| ≥ 11.92 against the stated 11.64; my evaluation of the stated R bound gives y·R-bound = 6.30, and the actual y·|R| ≈ 3.5, both against the stated 6.657.
  - The true zeros sit at 0.25r from the disk centres.
- Im ω ~ √(4πn) follows, and so does the non-existence of a finite-exponential-order Bromwich inverse. No loophole found.

**A3. R2 physical-sheet poles: confirmed.**
- My own kernel (BV weights plus physical-sheet principal logs) reproduces the catalogued poles and residues:

| Regulator | Preparation / channel | Pole z/Λ² | h·Res |
|---|---|---|---|
| R2a | S0 m=0.5, F_R | 0.820545119315001372 | +2.5302565351486 |
| R2b2 | S0 m=0.5, F_R | 0.81689433128543597 | +2.75771403 |
| R2b3 | S0 m=0.5, F_R | 0.62303762779420373 | +7.24526810 |
| R2a | Pop-D, F_W (Euclidean tachyon) | −11.2202560413858836 | −21.185399970041 |
| R2b2 | Pop-D m=0.1 | −18.68147 | −50.50541 |
| R2a | PathB, dual Euclidean zeros | −0.452812591967547 and −254.117705418663 | −11.787 and +257.234 |
| R2b2 | PathB | −19338.0036271 | +39253.281 |
| R2a | Mix2 complex pair | 1.66364405916813375 + 17.9947338188410915i | 4.3257398307 + 1.4136380671i |
| R2b2 | Mix2 | 9.633015641778653 + 6.071464889582076i | — |
| R2b3 | Mix2 | 0.831822 + 8.997367i | — |
| R2a | ξ = −½, F_R | 29.84596577 + 13.74475623i | — |

- Independent winding counts on [−100,100] × (0,100], excluding |z| < 10⁻³:
  - R2a Mix2 spin 2: exactly 1 (the catalogued pole); spin 0: 0.
  - R2a and R2b2 Pop-S0 m=0: 0 in both channels.
  - R2b3 Pop-S0 m=0: 0 in both channels, by the exact identity in N1.
- These counts do not cover the exterior beyond |z| = 100; the authors' exterior certificates were not re-derived.

**A4. Static potential (R2a, Pop-S0 m=0.5, rΛ = 0.1): confirmed.**
- My Fourier transform gives Φ/(−GM/r) = 2.3931304 against 2.3931308, and Ψ/(−GM/r) = 0.5833316 against 0.5833310. The residual (≤1e-6) comes from my fitted asymptotic tail.
- The contact term G(∞) = 0.855764118146 matches the authors' 0.855764118112.

**A5. R3-smooth.**
- **Stieltjes / positive-resolvent proof for scalar spin 2: no loophole found.** I verified the key reduction K₂_E = q[−ξ e₁/2 + ¼∫β² I₁(m² + q(1−β²)/4)dβ] against my independent kernel to about 1e-21 (massless, massive and ξ = 1/12, at complex q). The positive measure needs λₙ ≥ 0 and the n=2 window; my own finite-difference spectrum confirms λ₀ ≈ 0 and λ₁ = 1.703158, inside the authors' Sturm brackets. Adding the local ξ term (a real constant) cannot create nonreal zeros.
- **ε = 0.1, Pop-S0 m=0, spin-0 complex pole: confirmed.** My independent spectrum and kernel put it at z/κ² = 91.8452 + 10.9797i, 0.023 from the authors' centre (radius 0.732). Im ω at k = 0.01 is 0.5718, inside [0.52764, 0.61715]. My residue estimate is −0.184 − 0.064i (not certified; theirs is too broad to fix a sign).
- **Time-domain inputs:** my K₂(−1+i) = −0.1843525 + 0.1574163i against their −0.1843528 + 0.1574166i. My origin residue 2/A is 5.102007 against 5.102000. I did not recompute G_ret(t,k) itself.
- **Dirac spin-2 Euclidean axis:** I assumed the tower is one massless Dirac plus two Dirac per scalar level λₙ, which is consistent with their reference modes. My values are 0.61217, 3.55379 and 5.98338 at their centre q values, against 0.61210, 3.55395 and 5.98538. All positive, consistent with their claim of no Euclidean pole.

**A6. Portals: both are reproduced exactly; P2 is not regulator-convergent.**
- P1: I derived the frequency integral in closed form; it reduces exactly to the authors' r(E−r)/(6π²E(E+r)²). Results:
  - M_bulk = 0, PV(20,40): d = 0.0036915207935860179437.
  - M_bulk = 0, PV(160,320): d = 0.0041370968213046676, giving |g| < 4.916456008728304×10⁻⁷.
  - M_bulk = 0.1: 0.003598547 and 0.004044121.
  - All match to about 20 digits.
- P2: I built my own vacuum polarisation from the (D_iD_i)² operator (my integrand differs pointwise from theirs but integrates to the same value). Results:
  - M_bulk = 0: d = 0.0078550604217, 0.0132480757450, 0.0210959514904 and 0.0323546550119 for the four PV pairs.
  - M_bulk = 0.1, PV(160,320): d = 0.032375014020416, giving |g| < 1.7574987201×10⁻⁷.
  - All exact matches.
- P2 proper-time sign: Tr ln P = −∫ds/s Tr e^{−sP} is the correct physical sign. After the authorised negation, the proper-time results agree in sign with PV at large cutoff.

## B. Provenance, guard and hygiene audit

- **Baseline:** `git diff --diff-filter=MD` against the baseline is empty, both staged and unstaged. No commits.
- **Manifest:** SHA-256 is `610a27a2…3af2`, and both sidecars agree. I re-hashed all 16,594 listed artifacts (2.25 GB): 0 mismatches, 0 missing. All 1,512 Stage A1 data, tool and report files are enumerated.
- **Guard accounting:**
  - 942 attempts: 892 exit 0, 35 nonzero, 12 refused, 2 terminal-child-without-launcher, 1 without receipt.
  - `limitsVerified`: 927 true, 0 false, 15 unavailable (the 12 refused + 3 missing-receipt runs).
  - Maximum swap 0; zero wall/inactivity deadlines requested.
  - The 3 missing launcher records are `r3_finite_mass_enclosed_eps0p01_s0_fr` (the authorised stop), `r3_scalar_time_pilot` and `roots_adjacent_r2a_pop05`.
- **Wolfram:** 203 runs, 191 clean. I independently scanned the guard stdout/stderr of all 191 clean runs and found zero `::` lines. The 12 failed runs are preserved and identified.
- **Scripts:** no `Quiet`/`Off`, no `assert`, no warning filters, no i·ε / Yukawa prescriptions. The `expected` variables found are internal count reconciliations, not physics targets.
- **Prose counts that I confirmed against the data:** 44/776, 128 families, 30 preparations / 6 poles / 18 certificates (7 reused + 11 new), 10 cases / 30 roots / 0 certified, R50 = 3 and R100 = 6, r0–r12, pop00–pop06 annuli, 16 R1 inner catalogs.

## Blocking findings

**B1. The capped ε=0.1 complex search is framed in a misleading way.**
- Every one of the 30 comparison roots (across Pop-D m=0 and m=0.1, PathB, Mix1 and Mix2) has `full_H_uncertainty = "+inf"` and `finite_H_error = "+inf"` in `capped_complex_*_ch*.json`. Every attempted enclosure failed with "Continuum uncertainty reaches the comparison value."
- So certification was impossible by construction, and "0 locally certified upper-half-plane poles" (bolded in the main report) carries no information.
- The methods sentence "the complete reference tail and separate continuum uncertainty remain present" hides that this uncertainty is infinite. Figure panel E's subtitle "certificates cataloged separately" implies certificates exist.
- The substantive result is the reverse: 30 unresolved upper-half-plane reference roots, i.e. candidate growing modes, in the spin-2 channels of Pop-D, PathB, Mix1 and Mix2, and in the spin-0 channels of PathB, Mix1 and Mix2.
- Required: state the infinite bound explicitly, reframe the summary, and fix the panel E subtitle.

**B2. The tightest P2 bound is an artifact of the largest PV mass scanned.**
- d grows by a factor of about 1.5 per doubling of the PV mass. My extension of the scan gives d = 0.0712 at PV(640,1280) and 0.149 at PV(2560,5120), roughly ∝ √M_PV.
- The proper-time scan grows too (after the sign negation: −7.9e-5, 2.5e-4, 1.17e-3, 2.94e-3 for Λ_pt/Λ = 1, 2, 4, 8).
- P1, by contrast, converges: increments 2.3e-4, 1.4e-4, 7.6e-5, heading to about 0.0042.
- Presenting "1.757×10⁻⁷ (P2)" with only "regulator dependence is retained" lets a reader treat it as a bound. It has no regulator-independent value: the one-loop P2 speed shift is power-UV-sensitive.
- Required: disclose the non-convergence and either drop the P2 headline number or tie it explicitly to the chosen regulator scale.

## Non-blocking findings

- **N1.** For massless fields, R2a and R2b3 are the same regulator up to Λ² → 2Λ² (masses 0,2,4,6 versus 0,1,2,3, both with weights 1,−3,3,−1). This is visible in the catalogs: PathB −254.1177 vs −127.0589, Pop-D −11.2203 vs −5.6101, Mix2 1.6636 vs 0.8318. The R2a/R2b3 comparison is therefore not independent for the 9 massless preparations, and the 44-pole total counts such duplicates and conjugate pairs. This should be disclosed.
- **N2.** Figure panel B shows static Φ and Ψ for the R3-smooth massless minimal scalar, but the same preparation has a certified spin-0 growing pole at ε = 0.1 and 3 or 6 upper-half-plane spin-0 zeros at ε = 0.01. The main report quotes the ε = 0.01 counts without saying they are physical-sheet growing modes. Both need a caveat.
- **N3.** Stale statements in the subsidiary notes:
  - `continuum_pole.md` says contour-endpoint verification is "queued"; it completed cleanly (`r3_local_contour_verify8192…`, 0 messages).
  - `retarded_domain.md` says the Wolfram constant check "must be checked"; `r3_wolfram_sturm.json` holds the constants from a clean run.
  - Both understate rather than overclaim.
- **N4.** `r3_scalar_stieltjes.json` lists ξ = 1/12, m = 0 as "missing_local_coordinate_records" at all three thicknesses. The certificates do exist, under `reused_certificates`; this is a bookkeeping error only.
- **N5.** The git index holds older versions of the 6 `AM` files (report, methods, figure and three scripts). The manifest, the 1.3 GB data directory and `seal_sidecars.py` are untracked. A naive commit would record reports that do not match the sealed manifest. Before committing, decide how to handle the 1.3 GB of `.raw.jsonl` data under the transcript policy.
- **N6.** The headline counts are hard-coded in the f-strings of `capped_reports.py`, not read from the data. All match today, but they can drift.
- **N7.** The clean `r3_wolfram_sturm` run reuses the ε = 0.1 N = 64/128 cases from `r3_wolfram`, which exited 1 with "No more memory available". The reuse is disclosed and the reused cases have no `::` lines; it is noted here for completeness.
- **N8.** The massless "0 physical poles" statements are explicitly conditional on the IR-dominance argument (`global_scope`). My finite box count agrees, but I did not audit the IR proof or the exterior certificates.

## Not independently verified by me

The full Route B tensor and its spin-0 parts; the 38-row dimensional audit; the 128 sharp families beyond the R1 massless spin-2 case; the adjacent-sheet catalogs; the G_ret time samples and cut/Abel controls; the R3-sharp results; the residue intervals.

## Verdict

**`REVISE`**

The mathematical and numerical results within the user-authorised cap are reproduced and sound: Route A, the R1 obstruction and Rouché proof, the R2 poles, residues, counts and static potential, the R3-smooth scalar spin-2 Stieltjes classification, the ε = 0.1 spin-0 pole, the Dirac Euclidean axis, and the P1 and P2 coefficients. Provenance and guard accounting are intact.

Clearance needs prose-only fixes:
- B1: reframe the capped complex search as uncertainty-infinite and unresolved, with 30 candidate growing-mode roots.
- B2: disclose that the P2 coefficient diverges with the regulator and drop or qualify the "tightest P2 boundary".
- N1–N5 should be addressed in the same revision.
