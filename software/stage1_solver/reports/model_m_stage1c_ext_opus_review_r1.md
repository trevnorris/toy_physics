# Model M Stage M1c-ext: independent Round 1 audit

**Auditor:** m1c-ext-auditor. Fresh, non-author, read-only. No `*_preregistration_*.md` file was opened.
**Object:** `master` at lock `d550d3236d1befef690f2ca882091246cc8ac8d0` plus the uncommitted Phase 1 and Phase 2 outputs (39 untracked files).
**Audit scripts:** `_scratch/m1c_ext_gcp/audit_scripts/` (`recompute.py`, `regime.py`, `toy_nodes.py`). All of them read the shard archive extracted to `_scratch/m1c_ext_audit_check/`. That directory was deleted after the audit. To rerun the scripts, extract the archive again.

## Verdict: **REVISE**

There is one blocking finding (B1). It concerns how the reports interpret the optimized lowest singular value, and the fix is a text change. Every number in both reports reproduces exactly from the raw shards, and every integrity check passes. If B1 is resolved as described, I expect to return **SCOPED CLEAR** for the tables, taken as measurements of the stated leaflet-twist and two-sweep coordinate-search procedure on these 16 fields.

---

## 1. Integrity and hygiene (all independently verified)

| Check | Result |
|---|---|
| 36 manifest SHA-256 entries in `model_m_stage1c_ext.json` | 36/36 match, 0 mismatches |
| Detached `model_m_stage1c_ext.sha256` (manifest and `seal_receipt.json`) | both match (`25ca4e1d…`, `3eca8777…`) |
| Parent M1c manifest | `53076de1efbbb1049286c567bab8c8193c3617e86765eae401a91cdeaa0c7843` matches. `model_m_stage1c.sha256` passes `sha256sum -c`. All 3457 M1c manifest entries re-hash correctly, so the M1c baseline is untouched |
| Gauge inputs | 16 distinct `links-64.bin` files. Each hash equals both the shard row's `links_sha256` and the M1c manifest entry |
| Lock commit | `d550d3236` adds exactly one file (the pre-registration, not opened) |
| Gitignored files among the deliverables | 0 (`git check-ignore` is empty for all 36 manifest paths, the manifest and the `.sha256`) |
| AST `assert` statements, `m1c_ext*.py` | 0 in all 13 files (12 `m1c_ext_*` plus the M1c-era `m1c_exterior.py`) |
| Wolfram | `kernelMessages: []`. `::` count is 0 in guard `wolfram/stdout` and `stderr`. No `Off`/`Quiet`/`Check` in the `.wl` |
| Local guard swap | 19 guard directories, 2930 resource samples, 0 with non-zero swap |
| Local links | main report 4/4 and methods 12/12 resolve, 0 broken |
| Archive | `zstd -t` OK. 161 members. `sha256sums.txt` = `be95ca40…` (equals `archive.unified_sha256`). 160/160 member hashes pass. `m1c_ext_worker.validate()` returns True for 160/160 against `shards.json` and the current source hashes |
| Source binding | Current `m1c_ext_solve.cpp` = `0a4cfa87…` and `m1c_ext_worker.py` = `37762642…`. These match the single `source_sha256` set present in all 160 shards |
| Cloud split | `binary_sha256` `741b7f47…` covers exactly shards 000–053 (54), and `a0722aef…` covers exactly 054–159 (106). Both ranges are contiguous and match the methods table |
| Cross-host reproduction | Cloud shard 004 (VM-A binary) reproduces the local Phase 1 smoke shard. Leaf and optimized σ₀…σ₅ agree to ≤ 7×10⁻¹⁵ (relative ~10⁻¹²). The final θ agrees to 5×10⁻¹⁷. All four velocities agree to ≤ 1.4×10⁻¹⁵ |

## 2. Numerical verification (recomputed from raw shards)

- **Replica table and all-gap table:** All 64 rows of `replicas.csv` (σ₀, raw, core, MF, σ₁/σ₀, σ₄−σ₃, with SE = sd/2) match my recomputation from the shards, the M1c `wall_metrics.csv` and `meanfield.json` to relative difference 0. Every entry of both report tables agrees after rounding. The M1c core means 0.011327 (H/a=4) and 0.033266 (H/a=8) are confirmed.
- **Width fits:** An independent weighted fit (dense scan plus golden refinement, 0 ≤ k ≤ 10) reproduces all 16 rows. Examples: left −1.1 minimum k = 0.2881, A = 5.892×10⁻⁵, χ² 0.102 versus 4.16; right −1.1 minimum k = 0, χ² 2.41/2.41; −0.9 minimum χ² 13.4 and 7.67.
- **Six levels, H/a=8:** all 12 means and SEs match.
- **Occupancy and chirality table:** All 24 rows match, including the 4/0/0 and 0/4/0 counts, the weights and the γw values. The right-twist k=4,5 rows show 3/1 split labels.
- **Velocities:** All 32 directional means and SEs match, as do all 32 mean asymmetries. Clipped radicands: 0/128. Each velocity recomputes from σ± and σ_min to 10⁻¹². MF column: 0.91862, 0.91676, 0.91633, 0.92891 (means of per-snapshot `v_F_MF`).
- **Residual tiers:** Full tier: 512 solves, 2048 levels, 89 floor-only, max e 1.79×10⁻⁶, max e/σ 0.01373, max σe (floor-only) 9.685×10⁻¹³. Brent tier: 6302 solves, 12604 levels, 776 floor-only, max e 6.949×10⁻⁶, max e/σ 0.3071, max σe 9.998×10⁻¹². Every floor-only acceptance satisfies its floor. Plaquette drift ≤ 8.95×10⁻¹⁶ and adjoint ≤ 4.50×10⁻¹⁶. All values match the methods table.
- **Search sanity:** None of the 768 line searches selected a ±0.08 edge. The final 6-mode σ₀ equals the best 2-mode Brent σ₀ to a maximum relative difference of 9.8×10⁻¹². Because σ = ‖Dv‖ is a Rayleigh-quotient estimate with normal residual ≤ 10⁻¹¹, solver tolerance does **not** limit the ~10⁻⁵ optimized values.
- **Code:** I checked `m1c_ext_solve.cpp` line by line. It has the r = 1 Wilson stencil with diagonal 5 + m(w) and (1 ∓ γ_d) hops, γ_d = (0,A;A†,0) and A = (σ₁,σ₂,σ₃,iI). The w-hop uses P± projectors. The adjoint flips the γ sign with conjugate-consistent coefficients. The twist is `U_μ → e^{−iθ_μ}U_μ` for μ = 0..3 on every site of all 24 layers; the sign convention is consistent with θ_leaf = arg(Σ p_MF P_μ)/8. The stopping rule is exactly `err ≤ tol·max(σ,1e-4) || σ·err ≤ floor`, with floor 10⁻¹¹ iff tol = 10⁻⁴. The Polyakov-loop axis mapping in `m1c_ext_controls.py` (`prod(axis=4-mu)`) matches the C++ site ordering. The free-slab CAS (SymPy and Wolfram) agrees with the solver to 4.66×10⁻¹⁵.
- **Figure:** It is legible. Axes and titles are present, and the error bars are one SE. Panels A–C match the CSV and recomputed values point by point. Panel D's shading marks w = −5…−3 and 3…5, the H/a = 8 windows. Nothing overlaps or obscures the data.

## 3. Blocking finding

### B1. The optimized σ₀ is a search-budget residual, not a candidate tunneling observable (main report ¶1 and ¶3; methods width-fit paragraphs)

The main report states that the left and right searches give different width trends, "leaving the intrinsic tunneling length unresolved". It then quotes the optimized-σ₀ fit "inverse length 0.288 on the left (χ² 0.10 versus 4.16)". Both statements present the minimized σ₀ as a quantity that could resolve a tunneling length with more data. The shard data contradict that reading.

1. **The search had not converged.** Excluding the H/a=4, −0.9 cases, the second sweep still lowered σ₀ by a median factor of 3.45 over 88 searches (quartiles 1.2 and 7.42, maximum 121). In 72% of searches the factor exceeded 1.5. Typical values were 1×10⁻⁴ to 3.5×10⁻⁴ after sweep 1 and 2×10⁻⁵ to 5×10⁻⁵ after sweep 2. The plateau therefore reflects the two-sweep budget.
2. **The optimized σ₀ does not track the tunneling mass.** The smooth mean-field p = 0 gap, which has no holonomy, spans 8.8×10⁻⁸ (H/a=8, −1.3) to 2.9×10⁻³ (H/a=4, −1.1). The ratio of optimized σ₀ to this gap spans 0.0046 to 368 by group median, while the optimized σ₀ stays at 10⁻⁵–10⁻⁴ throughout.
3. **The data follow a two-regime pattern that a simple mechanism predicts.** For each snapshot, take the difference of the left and right leaflet twists as the face holonomy difference Δθ, and compare v_MF·|Δθ|/2 with the MF gap m_MF.
   - The gapped regime (v|Δθ|/2 < m_MF) occurs in exactly the four H/a=4, −0.9 snapshots. There the left and right searches converge to the **same** twist, 0.0002–0.0013 rad/link apart, with a positive σ₀ of 0.0216–0.0253. This is why the two −0.9 H/a=4 "minimum" rows in the all-gap table are identical.
   - All other 44 snapshot-mass pairs are in the node regime. There σ₀ collapses to ~10⁻⁵, and the two searches end at **different** twists separated by 0.027–0.121 rad/link, close to |Δθ|.
   - This is the known axial-holonomy splitting of a Dirac fermion into two Weyl nodes. Its left- and right-face components see holonomies differing by Δ, with tunneling mass m between them. When v|Δ| > 2m, the effective operator has exact zeros at two separated twists, one near each face. Otherwise its minimum m − v|Δ|/2 is positive and unique.
   - In a 4×4 effective model, `toy_nodes.py` finds minima of 4×10⁻¹⁶ or lower at two points separated by ≈|Δ| when |Δ| = 0.07 and m = 0.003 or 10⁻⁵, with or without generic complex disorder. It finds a unique positive minimum (separation ~10⁻¹⁰) when |Δ| = 0.02 and m = 0.028.
   - More generally, σ₀ = 0 requires the complex equation det D(θ) = 0. With four real twist parameters this has codimension 2, so zeros are generic unless a symmetry keeps det D real and positive. No such symmetry is present for a U(1) 5D Wilson operator on a disordered field.
   - Scope of this point: the regime classification is 48/48. The naive model does **not** reproduce the gapped magnitude quantitatively (observed 0.0216–0.0253 versus m_MF − v|Δθ|/2 ≈ 0.005–0.018), so only the regime statement is offered.

**Consequence.** In the node regime, which covers 44/48 snapshot-mass pairs and every H/a ≥ 6 case, the global minimum of σ₀ over the twist torus is expected to be zero. The reported optimized σ₀ values are upper bounds set by the two-sweep coordinate search. Fitting them against H/a measures the optimizer, not a tunneling length, and the left/right "width trend" difference is search noise. The −0.9 "drop after H/a = 4" is the gapped-to-node regime change, not an exponential decay. The phrase "roughly two orders of magnitude below leaflet compensation" also depends on the budget, because more sweeps would lower σ₀ further.

**Required revision (text only, no new computation):**
- (a) State that the optimized σ₀ values are upper bounds set by the two-sweep search, and cite the sweep-2 reduction factors.
- (b) Remove the optimized-σ₀ inverse length (0.288 / 0) from the summary paragraph. Alternatively, label it explicitly as a fit to search residuals with no tunneling interpretation.
- (c) Replace "leaving the intrinsic tunneling length unresolved" with a statement that min σ₀ is not a tunneling observable when the face holonomies differ by more than about 2m/v. The node-splitting mechanism may be given as a hypothesis with the 48/48 regime test as evidence.
- (d) Note that the identical H/a=4, −0.9 left and right minimum rows come from convergence to a single twist.

The tables themselves need no change.

## 4. Non-blocking notes

- **N1. Lowest-branch velocity bias.** At each endpoint, σ₁ is about 3–5×10⁻³ while σ₀ is about 10⁻⁵, so the two face levels are split. At δ = 0.05 the lowest branch is lowered by roughly this splitting. A symmetric two-level estimate, √(¼Σ±(σ₀²+σ₁²) − ½(σ₀²+σ₁²)_min)/sin 0.05, gives 0.828, 0.831, 0.812 and 0.825 (left, t/x/y/z) and 0.829, 0.828, 0.804 and 0.825 (right) at H/a = 8. The lowest-branch values are 0.772–0.806. Both remain below MF 0.9163. I suggest naming this splitting bias alongside "possible branch exchange".
- **N2. Probe branch identity is unrecorded,** because `compact()` drops the profiles. In a rough estimate (v = 0.8 times the distance to the opposite search's endpoint), 12 of 256 probes have the opposite-face branch at or below the measured probe σ₀: 5 at H/a=4, 7 at H/a=6, none at H/a=8. The report's restriction of the velocity statement to H/a = 8 is therefore appropriate.
- **N3. Brent resolution is not the floor.** v·THETA_TOL/2 ≈ 2×10⁻⁴, and the final σ₀ values sit 4–40× below it. On the last line, the three-point parabola places the line minimum a median 2.4×10⁻⁵ rad/link (maximum 1.46×10⁻⁴) from the best point, and its predicted value is a median 0.71× the best σ₀. Line resolution therefore contributes a factor of about 1.4. The dominant limit is coordinate descent on a codimension-2 zero set (B1). The reports make no THETA_TOL claim, so this is for the record only.
- **N4. Free-sine gate disclosure.** Phase 1 records "The literal free-sine gate failed": |σ₄ − sin π/4| = 5.916×10⁻⁴ against the coded threshold 10⁻⁶ (`requested_sine_pass: false`), and calls it "an open gate for orchestrator review". The Phase 2 methods give both numbers and the finite-slab explanation but never say the gate failed or how it was resolved. Add one sentence. *Scope:* I could not check whether the pre-registration made this gate a stop condition. If it did, this note becomes blocking and the orchestrator should confirm.
- **N5. Adjoint wording.** The code checks |⟨Dx,y⟩ − ⟨x,D†y⟩| < 10⁻¹² on unit random vectors, which is an absolute discrepancy. The methods call it a "relative discrepancy".
- **N6. "Each brane link receives exp(−iθμ)".** The phase is applied to every link in the four parallel directions on all 24 layers, including the exterior. "Brane link" could be read as wall links only.
- **N7. β = 1.6 comparison.** "The stiffer coupling lowers both leaflet-only means" holds for the central values. The right-side change (0.0052 ± 0.0020 to 0.0040 ± 0.0013) is within one SE.
- **N8. Cloud provenance.** It is disclosed honestly. Machine types and compiler are handoff metadata, the binary and source split is independently verified (§1), and cloud swap telemetry is stated as unavailable. Only the VM-A binary has a local cross-check (shard 004). The VM-B binary, which produced shards 054–159, has none.
- **N9. Process records in the proposed commit set.** `phase2/seal_receipt.json` is a guard receipt bound as the terminal file, and the manifest embeds `local_guard_records`. AGENTS.md forbids committing receipts. M1c committed 1512 receipt files as precedent, so this is the orchestrator's call.
- **N10. Prose is hard-coded.** The report prose and its numbers are literals in `m1c_ext_phase2_report.py` (e.g. lines 208–251), so rerunning it on different shards would not update the text. All numbers were verified for these shards.

## 5. Files read

`model_m_stage1c_ext.md`, `model_m_stage1c_ext_methods.md`, `figures/model_m_stage1c_ext.png`, `model_m_stage1c_ext.json`/`.sha256`, `phase2/*.csv`, `diagnostics.json`, `seal_receipt.json`, `phase1.json`/`.md`, `shards.json`, `meanfield.json`, `flat_unit(_v2).json`, `sympy.json`, `wolfram.json`, `design_checks.json`, all 160 extracted shards, `m1c_ext_solve.cpp`, `m1c_ext_worker.py`, `m1c_ext_controls.py`, `m1c_ext_phase1.py`, `m1c_ext_postprocess.py`, `m1c_ext_flat.py`, `m1c_ext_sympy.py`, `m1c_ext_wolfram.wl`, and the M1c parent manifest. No tracked file was modified and no heavy computation was run.
