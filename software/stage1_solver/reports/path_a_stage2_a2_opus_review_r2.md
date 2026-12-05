I modified, staged and committed nothing. My scratch files are outside the repo, in `/var/projects/_review_scratch/a2-r2-claude/`: `rerun_and_freeze_check.py`, its `.out` and figure crops. One disclosure: a `grep` for the α–thickness relation printed one line of the pre-registration note without my opening the file. My α check below relies only on `docs/notes/brane_mechanics_gravity_and_path_a_bridge_2026-12-03.md:51`.

## Round 2 audit: Path A Stage A2

### 1. Zero replay, manifest and guards: all pass
- **Git:** `HEAD` is `276c43ad0232…`. The `--diff-filter=MD` diff and `git diff --cached` are both empty.
- **Manifest seal:** the sha256 is `685b6def…838907` and matches the `.sha256` file.
- **Re-hash:** all 97 artifacts match on sha256 and size, with none missing. All 270 guard receipts match.
- **Zero replay:** the 25 original run records are identical, as JSON, to those in the archived seal `b0243dc9…`, whose hash I re-checked. All 22 prior data files are unchanged. Exactly three artifacts changed (`.md`, `_methods.md`, `.png`). The added files are the Round 1 scripts, outputs, the preserved first pass and the seal archives.
- **All 30 runs:**
  - `limitsVerified` is true and `memory.swap.max` is `"0"`.
  - `sampledSwapHWMBytes` is 0, and every resource sample shows `memory.swap.current = 0`.
  - `RuntimeMaxUSec` is `infinity`. The wall and inactivity deadlines and `cpuDeadlineRequested` are all null.
- **Wolfram runs (7):**
  - All have `pids.max`/`tasksMax` 64. The 23 Python runs have 32.
  - The `wolframSampleWindows` match the first and last resource samples exactly, and the windows are disjoint and serial.
  - There are zero `::` lines in stdout, stderr or the jsonl output, and every run emits `kernel_messages` with count 0.
- **Overlaps:** the only wall-time overlap among all 30 runs is `turnarounds`/`projected_figure`, which is disclosed (N6).
- **Asserts:** there are zero `assert` statements across all 23 A2 `.py` scripts and the preserved first-pass source.

### 2. B1 (finite-time radiation secant): closed
I recomputed the values directly from `projection.jsonl` (V2b, flat, Γ=g=1, t=10⁴), and they agree with `round1_figure_endpoints.jsonl`:

| Quantity | Value | Quoted |
|---|---|---|
| Radiation H, δΛ=1 → 10 | 6.196166e−5 → 5.002466e−5 | ✓ |
| Radiation H² | 3.839247e−9 → 2.502467e−9 | ✓ |
| Fractional change in H² (radiation / dust) | −0.348188 / +0.000458 | −34.8% / +0.05% ✓ |
| Projected fraction | 0.131475 → 0.999946 | 0.1315 → 0.99995 ✓ |
| w_eff | 0.0438260 → 0.3333165 | 0.04383 → 0.33332 ✓ |
| Largest endpoint gap | 7.5579e−5 | 7.6e−5 ✓ |

- The largest endpoint gap is for key `[V1a-wave, w=0, k_c=0, K=−100, λ=0]`, which is the "flat dust-projected" case as stated.
- The figure size of 259838 bytes matches the PNG.
- The prose now reports the relative change first, attributes it to composition (radiation domination gives H = 1/(2t)), and says the secant "do[es] not isolate a residual cosmological constant" (`_methods.md:73`).

### 3. B2 (V2b geodesic lock): closed
**Correctness of the derivations:**
- **Lock:** u_pμ = ∂_μρ_v/Q follows from metric-proportional vacuum plus exchange parallel to u_p.
- **SymPy `curved_gradient`:**
  - The Christoffel symbols are correct: Γ^l_ij = ½s_l(∂_i g_lj + ∂_j g_li − ∂_l g_ij).
  - It uses ∂g⁻¹ = −g⁻¹(∂g)g⁻¹, all 40 first metric derivatives, and a symmetric Hessian.
  - Acceleration minus ½∇(u·u) returns `[0,0,0,0]`.
- **Wolfram:** this is a different construction route. It uses a general inverse metric and a torsion-free connection, with metric compatibility imposed through `dInv`. It returns `{0,0,0,0}`.
- **Sign of the projected Euler equation in (+,−,−,−):**
  - From T^μ_ν = (1+w)ρu^μu_ν − wρδ at rest, ∂_μT^μ_j = −(1+w)ρ∂_tv_j − w∂_jρ, and a_j = −∂_tv_j.
  - This gives (ρ+P)a_ν = h_ν^μ∂_μP, and the exchange −Qu projects to zero.
  - The corrected SymPy run gives the geodesic residual −w∂ρ_p. It is −∂ρ_p/3 for radiation and 0 for dust.
  - The Wolfram boosted-frame result `{w sinh b(…), −w cosh b(…), −w r3, −w r4}` is −w h_ν^μ∂_μρ_p, which I checked by hand.
- **First-pass defect:** confirmed. In the first pass, `subs(rest)` zeroed ∂_t v in the momentum but not in the acceleration. The preserved output shows the spurious `(w+1)ρ ∂_t v` term. This is disclosed at `_methods.md:141`.
- **Frozen-coefficient minors:** `−iQk(s+η)/3` and `k²s/3` have no common root. Wolfram's `Reduce` returns `False`. The dust nullspace is `[0,1,0]`, and the equation at Q=0 is `i k δρ_v`, which leaves the velocity free.
- **`evolving_supply`:**
  - The two engines agree under C = −ηDτ: SymPy gives −Ch k²/(Dη) and Wolfram gives h k²τ.
  - The C=0 solution now appears because C was declared real.
  - The boost term w·ρ̇_p·v (from h_i^0 = −u_i) has the correct sign. It is an improvement on R1's own sketch, which omitted it; the conclusion is the same.
- **Splice reproducibility:** the corrected SymPy file copies two rows from the first pass. The `curved_gradient`/`modes` functions are byte-identical between the two versions. I re-ran the current script fresh, with no splice, and all 4 rows are identical to the sealed file (`rerun_and_freeze_check.out`).

**Prose:**
- The sentence "A pressure gradient can still accelerate the fluid" is gone from both reports.
- Radiation dilution is scoped to homogeneous FLRW in `.md:3`, `.md:13`, `_methods.md:71,98` and the Weinberg V2b row.
- Both overconstraints, the damped-wave one and V2b's, are stated in `.md:13`, `_methods.md:59,98,100` and Weinberg rows 122–123.

### 4. N1–N6: all closed
- **N1:** the encoded stationary references and the 7.6e−5 gap are disclosed at `_methods.md:77`.
- **N2:** `.md:11` states H∞² = ρ_v0/(6A) = 0, sensitivity 1, and that there is no reservoir Hamiltonian.
- **N3:** `_methods.md:63` and `.md:17` now say:
  - thickness is "imposed";
  - stretching gives e^{3N}−1 ≈ e^60, which is excluded;
  - α ∝ 1/(Z₀H_thick).

  The last is consistent with 1/μ₀ = Z₀H.
- **N4:** I inspected the figure directly.
  - Panels A, B and C now carry parameter captions, and the text is legible with no clipping.
  - Panel A's radiation curve ends near 0.044, which matches w_eff = 0.0438.
  - Panel B's pure-vacuum curve plateaus at H² = 1.
  - The log-u grid note is accurate: Δu is about 0.156, which is uniform in ln t, with only 18 samples in 0.5 < t < 8. That explains the visible kinks.
- **N5:** q₀ = √3 is defined at line 23, and "Indeed" replaces "For instance" at line 71.
- **N6:** the overlap is disclosed at line 133.
- **Links:** every relative link in both reports resolves.

### Blocking findings
None.

### Non-blocking notes
- **R2-N1 (freeze artifact in the frozen mode test)** — `_methods.md:93-98`, `v2b_geodesic_lock.py:61-75`.
  - The lock rows plus `sv=0`, without the pressure row, already force δρ_v = v = 0 at s = −η for every w. For dust, the frozen system at s = −η has an empty nullspace.
  - The evolving check, which keeps Q live, shows dust does carry a δρ_v = Qτ, v = −ikτ mode, with δρ_p = C₁ + Dητe^{−ηt} − h k² t τ (`rerun_and_freeze_check.out`).
  - So the frozen test excludes δρ_v because Q is frozen, not because of the pressure physics. It is the evolving check together with the exact identity h∂P = 0 that carries the radiation claim.
  - The text "in this fixed-metric test" is literally true. It should add a sentence saying the frozen δρ_v exclusion is not discriminating, and that the τ mode is not tested once metric perturbations are allowed. The report's wording "independent radiation longitudinal mode" remains accurate.
- **R2-N2 (shared hand-typed linear system)** — `.py:67-68` and `.wl:30` type the same five linearized rows, and `.wl:25` hand-assembles the Euler decomposition.
  - Cross-engine agreement on `modes`/`evolving_supply` therefore checks that both engines solve the same system the same way; it is not independent construction.
  - I checked each row by hand, so this verification was by reading, not a script.
  - The geodesic identity is independently derived in both engines and carries the claim.
- **R2-N3 (figure)** — Panel C caption box.
  - It hides the zero reference line for t ≈ 4.2–6.2.
  - Its top-right corner grazes the δΛ=1 curve near t ≈ 6 (`cropC.png`). This is cosmetic.
- **R2-N4 (wording)** — `.md:11`: "the small fraction of the added shift seen in total H²". For radiation this fraction is negative, so "signed" would be clearer. The table already shows the sign.
- **R2-N5 (provenance)** — manifest `runs[25]`:
  - The `v2b_geodesic_lock_sympy` command names the current script (`dd3ceb…`), but the code that actually ran was `c2e256…`.
  - The only binding to the code that ran is `round1Evidence.initialSymPySource` and `geodesic_lock.prelaunch.sha256`, which hold only that path and its hash; the bytes are preserved in untracked `_scratch/` (and the first-pass output is likewise there).
  - At commit time, the manifest will cite `_scratch` paths that the tree does not hold. This is the same pattern R1 accepted for guard receipts. My fresh re-run shows the committed script reproduces the sealed output.

**Scope of clearance:**
- **V2b:** dH∞²/dδΛ = 0 holds only for positive shifts in stable, flat, ever-expanding, homogeneous FLRW with a redshifting projection. Tuning moves to ρ_v0, with sensitivity 1.
- **Finite-time response:** this is composition-dependent, at −34.8% for radiation and +0.05% for dust.
- **V2b radiation projection at Q≠0:** it has no independent longitudinal mode, from the exact geodesic lock plus the local, fixed-metric mode checks. Dust and the Q=0 static source test are unaffected.
- **Damped wave:** overconstrained during transfer.
- **Local gravity:** γ−1 = 9.0e−12 is cleared only at the empty stationary equilibrium. There is no Cassini claim for rolling backgrounds.
- **Not cleared:** the review covers no perturbation claim with dynamical metric perturbations for V2b, and no claim beyond homogeneous FLRW for the radiation projection.

VERDICT: SCOPED CLEAR
