# Path A Stage A3b (Fork B) audit: VERDICT SCOPED CLEAR

I found no blocking issues and seven non-blocking notes. I changed nothing in the repo. My scripts are in `/var/projects/_review_scratch/a3b-claude/` (`integrity.py`, `f1crit.py`, `f1secant.py`, `scan.py`, `slow005.py`, `phase3.py`, `algebra.py`, `routhian.py`); their output is quoted below.

## 1. Git, manifest, guards and Wolfram integrity — passed
- **Git:** HEAD is `6fd552fb86eb…`. The `--diff-filter=MD` diff and `git diff --cached` are both empty. All three of the last commits are unsigned (`%G?`=N), which matches the "unsigned A3a checkpoint" wording.
- **Manifest:** sha256 is `b33a83f8…897f2b`, matching the `.sha256` file. I re-hashed 460 indexed artifacts and 315 guard receipts: 0 mismatches, 0 missing. All files in the data directory, the tools, both reports and the figure are indexed.
- **Immutable inputs:** `sources.jsonl` is `3013e05b…` and `neutral_up.json.gz` is `3ae4007f…`. Neither has changed since `5e27d1d20`.
- **Guarded runs (35):**
  - Every run has `limitsVerified`, `memory.swap.max="0"`, `sampledSwapHWMBytes=0`, `RuntimeMaxUSec=infinity`, and no wall, inactivity or CPU deadline.
  - `bath_dust` and `bath_rad` exited 1 with a `TypeError: Ledger.emit() got multiple values for argument 'kind'`. Their files are empty and their receipts are indexed and disclosed.
  - All 6 Wolfram runs used `tasksMax=pids.max=64` and their sample windows do not overlap. Their stderr is empty, and stdout plus jsonl contain 0 `::` lines. No `Off[` appears.
- **Asserts:** there are 0 `assert` statements in the Stage A3b `.py` files.

## 2. F1 — all claims reproduced
- **Projection and Euler sign (hand-derived):** `b a_ν = h_ν^μ∂_μ(P_p−ρ_v)` is correct. The vacuum's pressure is −ρ_v, so the total pressure is P_p−ρ_v; P_p+ρ_v is wrong.
- **Determinants:** `algebra.py` gives `detMj-claim 0` and `detMv-claim 0`, for (s+η)(s²+w k²) and (s+η)[b(s²+w k²)+ḃs].
- **Newtonian-gauge equations (methods.md:27–37):** I derived the vacuum, bath-energy and θ-Euler equations by hand and they match the text, including the δρ_v Φρ̄̇_v term, the η(δρ_v+Φρ̄_v) term and the (wρ̄̇_p−ρ̄̇_v)θ term. The constraints and the pressure equation match standard Newtonian gauge. This part was by hand, not CAS; it agrees with both engines' records.
- **Boundary equation:** eliminating the bath gives Ÿ=(nY/4)[…] exactly as written. The constant-H integral η/(η−nH) is also correct.
- **Critical fractions:** my own solver (`f1crit.py`) reproduces all 8 table entries.

  | Rate | Radiation | Dust |
  |---:|---:|---:|
  | 10⁻⁴ | 0.0773708 | 1.48314e-4 |
  | 1 | 72515.1 | 40.9031 |
  | 10⁴ | 1.16194e-7 | 3.94441e-8 |
  | 10⁸ | 4.06304e-16 | 1.90008e-14 |

- **Unit rate is a true threshold:** a 161-point scan (`scan.py`) finds exactly one sign change in each case, at 76448 and 43.08 (the first scan points above 72515 and 40.90). So the reported roots are infima, even though the bounce histories between 5120 and 71891 complicate that region.
- **28/48:** the grid records give 28 nonnegative cases. The certificate and grid classifications agree on all 48 cases.
- **Slow-rate radiation, f=0.05:** the comoving bath is +1.13e-2 at turnaround (t=1.47913) and −2.7367e-2 at the crunch (t=2.958), matching the record's −0.0273667.
- **++ era flags:** they match `negative_shift_eras`. A hand estimate explains the one non-obvious case: slow-rate dust at f=0.10 fails because the matter window needs 1e4/x+5e-21x³ < 0.0111, while its minimum is about 0.0147.
- **Finite-shift changes:** `f1secant.py` gives −0.348154 (radiation) and +0.000458019 (dust), matching −34.8% and +0.0458% to 10 digits.
- **Cassini and hydrostatic checks:**
  - γ−1 values from `sources.jsonl` are 0.0 and 9.014344826141496e-12.
  - At 40-digit precision, [N(R)/N(r)]⁴−1 gives 3.21278712815654e-9 and 3.23844750118787e-7, exactly as reported.
  - The hydrostatic law dP=−(ρ+P)dlnN follows from a_i=−∂_i lnN. Static dust would need ρ∇lnN=0, which is impossible here.

## 3. F2a — all claims reproduced
- **Reduction (`algebra.py`):** q*−(q0+S/ξ)=0. The leftover constant is μ0²/(2ξ)+μ0q_m−ε0, which is 0 at the benchmark. The form of ρ, K(X*)=−2b, the fold at −b/(6d), the Noether current J=bv+dv³, ρ(X*)=D+b²/(4d), and the exact cancellation are all confirmed.
- **Routhian sign:** dropping the Routhian (naive substitution) gives P_X − true = −κμ0/ξ; with the Routhian it gives 0. So the +μ0 q Routhian is required, as the methods say.
- **Branch values:** I checked the exact records by hand, e.g. −33/67, 1/6−√3/3, c_s²=(4−√3)/13 and X*=10√3/201. The split is 97 Tobs vs 23 turnarounds; the only D=−0.5 history that does not turn around is the exact cancellation.
- **Phase conversion:** my independent integrator (with constraint damping) reproduces all 60 turnaround times. The worst relative difference is 5.9e-9, the range is 0.3996090–1418.5723, and the Friedmann constraint residual at each turnaround is ≤1.7e-13. Since c1≥0, P_X≥0 and Ḣ<0 throughout. V′(0)=−βq0. δρ_aligned=−2b²Φ/d=−2X*KΦ.

## 4. F2b and F2c controls — correct as stated
- **Unimodular gravity:** ∂(R−T/(2A))=0, and G+Λ_int g=−T/(2A). In `algebra.py`, dH²/dD is 1/(6A) at fixed Λ, and fixing H_i forces dΛ/dD=−1/(2A), so the slope is 0.
- **Sequestering:** ℓ∂_ℓL^ℓ=−T under T=2∂L/∂g^{μν}−gL, which gives 4Λ=−⟨T⟩ and cancels D g exactly. The single-variable action only fixes V4. The scope caveats are accurate.
- **Helmholtz:** the determinant of a generic 5×5 skew matrix is 0, and det diag(1,1,b,b,b)=b³. The argument via the skew first-order Euler–Lagrange time symbol is sound. The counterexample's Euler–Lagrange equations are ẋ=−ηx and ẏ=ηx, through the skew multiplier [[0,1/x],[−1/x,0]]. "Degenerate" and "singular at equilibrium" are accurate descriptions.

## 5. Figure
All six panels match the data:
- **A/B:** the signs and ++ flags match the grid records.
- **C:** all 8 thresholds are plotted at the right values.
- **D:** the limits for initial X=1 are 0/0.5/0.6/1.5/10.5, and for X=0 they equal D (D≥0).
- **E:** c1=0 gives 18.68/1.746/0.423 and c1=1 gives 104.7/2.689/0.490.
- **F:** the central values are 3.21e-9 and 3.24e-7.

Nothing is clipped. The kink in panel F's Gaussian curve near 0.85 comes from the symlog axis's linear threshold, not the data.

## Non-blocking notes
- **N1** — `methods.md:103` rounds two quoted values up: 7.35e-7 should be 7.34e-7 (record `max_F2a1_constraint`=7.340775611297014e-07), and 1.583e-6 should be 1.582e-6 (record 1.5820998216432721e-06). Both errors overstate the residual, so no conclusion changes.
- **N2** — `path_a_stage3_a3b.md:3` says "A positive initial bath survives … in 28 of 48 preparations", but 8 of those 48 start with f=0. It should read "28 of the 40 positive-initial-bath preparations" or "28 of 48 keep a nonnegative bath".
- **N3** — `methods.md:95`: the Helmholtz obstruction does not depend on η.
  - The time symbol diag(1,1,b,b,b) contains no η, so the same argument rules out an Eulerian (ρ,v) action for the conservative η=0 fluid. That fluid is known to be variational only in Clebsch, Lin or Lagrangian variables.
  - The 2×2 "opposite principal derivative" remark likewise rules out only the identity multiplier.
  - The claim is true as worded, but one sentence should say so, so readers don't take it as an obstruction caused by the exchange.
- **N4** — The momentum determinant cannot detect the Euler vacuum sign, because the vacuum row is block-triangular. Replacing the row with the P_p+ρ_v version gives `det-claim 0`. Only the projection identity (the `projected_lower` records) and the Newtonian-gauge Euler equation establish the sign. The text does not claim otherwise, but line 25 could note this.
- **N5** — The 97 expanding F2a-1 histories break down as 24 on ghost branches (initial K<0 and P_X<0), 60 healthy with X→0, and 13 on the X* branch. The one-page "unit sensitivity on its expanding branches" should give this split.
- **N6** — In `bath_budget_rad.jsonl`, the boundary probe at η=1e8, f=4.063035057912123e-16 has `nonnegative_all_times=true` but `infimum_rho_p=−6.5e-13`. The negative value is numerical noise; the classification uses the final comoving coefficient, which decreases monotonically for D<0. The root itself is unaffected (I get 4.06304e-16 independently).
- **N7** — The manifest hashes 39 pins, 44 runtime libraries and 315 guard receipts under the gitignored `_scratch/` directory. This follows the accepted A3a convention, which has 838 such citations. Once scratch is cleaned up, those hashes can no longer be checked from the tree. This is informational only.

**Not verified:** anything that depends on the pre-registration, which I was told not to read. That covers the stipulated qS orientation, the "suggested P_p+ρ_v", and the "proposed plus sign". For these I checked internal consistency only. I did not re-run the Arb certificates one by one. Instead, my independent thresholds and the unit-rate scan reproduce all 48 signs.

**Scope:** This clears the A3b results as numerical and symbolic statements at the stated flat benchmark (c=6A=1, ρ_v0=0, gain 1, D=−0.5 for the thresholds):
- The thresholds are numerical brackets. The grid signs have separate certificates.
- The F2a conclusions hold for the classical background, and the 97 expanding branches include 24 ghost histories.
- The hydrostatic result is a test-fluid, weak-field calculation.
- The Helmholtz result rules out only a direct first-order single-copy action in the five Eulerian fields with a zeroth-order multiplier, and it does not depend on η.
- The sequestering result is conditional on a second global variable that the stipulated action does not contain.

N1 and N2 should be fixed before commit.

VERDICT: SCOPED CLEAR
