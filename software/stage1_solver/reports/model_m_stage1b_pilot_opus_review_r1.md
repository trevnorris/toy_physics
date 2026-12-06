# Model M Stage M1b Pilot: Round 1 independent audit

**Verdict: REVISE.** The numbers and the code hold up. Every figure I recomputed matches, and I found no bugs in the C++ or the statistics. The revision is needed because three things are framed in ways the evidence does not support: the fermion "failure", the error bars from two histories that are in different flux sectors, and the unexplained change to the M1b.1 sign gate.

I worked read-only against `b41113d…` and never opened any `*_preregistration_*` file. All my scripts and outputs are in `/var/projects/_review_scratch/model-m-m1b-r1-claude/`. HEAD is unchanged and the tracked and cached diffs are empty.

## 1. Git, manifest, guards, Wolfram, asserts and links

- **Hashes:** all 732 payload hashes in the full manifest re-hash correctly. All 99 hashes in the M1b.1 manifest are accounted for:
  - 96 files are byte-identical.
  - The 3 publication files (report, methods, figure) have changed, but their archived copies in `m1b1_archive/` match the original hashes exactly.
  - Both manifest hashes are confirmed: `36d04669…` and `43c3838c…`.
- **Guard receipts:** 30 of 30 have `limitsVerified=true`. Every one has `memory.swap.max=0`, and every resource sample shows `memory.swap.current=0` with no OOM events. All have `RuntimeMaxUSec=infinity` and no wall or inactivity deadline. The Wolfram run has `pids.max=64`; the rest have 32.
- **The two failed runs:** 28 runs exited 0 and two exited 1.
  - The first multilevel build failed at link time (`ld: … Is a directory`) before any sampling, and its original source is retained as `multilevel_first_source.py.txt`.
  - The mass-refinement driver crashed in its summary step (`StopIteration` on the −2.6 lookup) after saving its checkpoints.
  - Both are disclosed honestly. Only the summary step was re-run, not the measurements, so nothing was silently replayed.
- **Wolfram and Python hygiene:** the Wolfram stdout and stderr contain 0 `::` lines, and the `.wl` file has no `Off[`, `Quiet[` or `Check[`. There are 0 `assert` statements across the 21 `.py` files.
- **Links:** 0 of 53 report links are broken.

## 2. Independent reproduction (my own code)

**M1b.1** (`m1b1_check.py`, `scal.py`, `stiff.py`, `matching2.py`)

- **Wilson free-energy contrast:** I integrated the fifth angle exactly (K = A − B cos p₅, so ⟨ln K⟩ has a closed form) and did the remaining 4D midpoint sum at 64, 96 and 128 nodes. Results: **+0.1541673855732** and **+0.3083298901105**, both matching.
- **Scalar stiffness β_s(h=0.01):** the Bessel integral gives 0.00143187499, and a direct 5D midpoint sum at 56 nodes gives 0.001431885. Both match.
- **Wilson stiffness β_ψ:** I traced the integrand with my own gamma matrices. Results:

  | u | inside | outside | Reported |
  |---|---|---|---|
  | 0.1 | 0.0124273 | 0.0087425 | 0.01243 / 0.00874 |
  | 0.2 | 0.0137292 | 0.0070477 | same |
  | 0.4 | 0.01648268 | 0.00486910 | same |

- **Flat-link large-N threshold:** t_c,∞ = 0.231261624968 and h(0.95 t_c) = 0.349359, both matching.
- **Matching formulas:** I re-derived δε, δκ², A₀ and B₀ (W″(0) = 1/8) and the B bond identity (5N(t_in − t_out)). I reproduced the illustrative A and B columns exactly: −57.235 / −11.742 / −2.567, and +136.051 / +35.701 / −1.688.
- **N = 512 lookup:** 512·β_s + β_ψ(u=0.4) = **0.74960**, which clears 0.7478.
  - u = 0.2 gives 0.746849. That is just below the central 0.746937 (a 9×10⁻⁵ margin).
  - u = 0.1 clears the lower end of the envelope by only 8×10⁻⁵.
  - So the report's claims about which rows cross are correct, but they depend on margins of about 10⁻⁴.

**M1b.2: code review**

I read `mc`, `umbrella`, `refine`, `multilevel` and `surface` line by line:
- **Monte Carlo update:** staple orientation, couplings on the forward and backward transverse plaquettes, symmetric proposals, Metropolis, and the reflection step that preserves the action are all correct.
- **Restraint:** the exact quadratic Δ in the restrained runs is correct.
- **Multilevel:** the conditional independence between the two time slices and the R = 1 symmetrization are correct.
- **Dual surfaces:** the oriented cube boundaries, the I_{k±1}/I_k ratios including negative k, the ten winding sheets and the sign of the Bennett ratio are correct.
- **Statistics:** autocorrelation, block and jackknife errors, the ratio-estimator influence series and Kish ESS are all correct.

**M1b.2: my own Monte Carlo** (`mymc.cpp`, multi-hit Metropolis without reflection steps)

- **Plaquettes on 4⁵:** ⟨P⟩ = 0.2221 at β = 0.45 and 0.8249 at β = 1.27. These agree with the reported exterior (0.2221) and core (0.8244).
- **Transition (mixed hot/cold starts):**
  - On 6⁴×12, β = 0.736 and 0.742 go to the hot phase, while 0.748 and 0.754 go to the cold phase.
  - On 8⁴×16, 0.742 goes hot and 0.752 goes cold.
  - Unfinished 8⁴×16 runs at 0.745 and 0.749 were drifting hot and cold respectively when I stopped them.
  - This is consistent with **β_c ≈ 0.747**.
- **String tension:** the strong-coupling oracle −ln(I₁/I₀) − 6u⁴ at β = 0.45 gives **1.5025**, against the measured 1.497–1.512.
- **Width force** on 6⁴×16 with H = 6: **−3.344** at η = 0 and **−3.200** at η = 0.5, against the reported −3.353/−3.341 and −3.193/−3.184. The sign and size of the force are confirmed.

**M1b.3** (`mydirac.py`, my own sparse operator, gamma representation and indexing)

- **Their stencil:** the Clifford algebra is correct. Forward hops use U* and backward hops use U, and this is gauge-covariant. The Wilson sign is r = +1, D† is the correct adjoint, and γ_w is diag(1,1,−1,−1).
- **Free control:** σ = 0.02946, fourfold degenerate, matching.
- **Saved configurations:** using `longprobe-6-16-{0,1}/config-159` at u = 0.2, I get σ = **0.37013** and **0.70237**, center probability 0.2156 and 0.2330, and leaflet chirality −0.748/+0.632 and −0.181/+0.786. The left vector has the opposite handedness. All of this matches their saved records.

## Blocking findings

**B1. The M1b.3 "two-leaflet failure" is a predictable artifact of the setup, not a test of the mechanism.**

I built a **free** Wilson operator with only two ingredients:
- link magnitudes u₀(w) = P(w)^{1/4} taken from each configuration's own layer plaquettes (core 0.95, wall 0.91, exterior 0.685);
- the measured Polyakov-loop holonomy of the core.

This free operator reproduces the interacting results (`tadpole.py`):

| | u = 0.1 | u = 0.2 | u = 0.4 | Center probability |
|---|---|---|---|---|
| Interacting (cold long history) | 0.430 | 0.370 | 0.270 | ≈0.22 |
| Free + mean-field links + holonomy | 0.421 | 0.366 | 0.276 | ≈0.20 |

The chirality signs also match. Two effects drive this:
- **The holonomy alone lifts the gap.** It takes σ from 0.029 to 0.23 on the cold configuration and to 0.69 on the hot one (the interacting value there is 0.70).
- **The mass shift removes the sign change.** The additive mass shift depends on w: it is about −0.4 in the core (the 6⁵ Coulomb pseudocritical point) and about −2.6 in the exterior. So for u ≤ 0.4 the interior bare mass −u sits at or above the core's critical mass. The imposed profile is therefore never a renormalized sign-changing wall.

The free baseline is also only weakly double-peaked: 0.072 at the center against 0.087 at the leaflets, with about 0.03 per layer in the far exterior.

*Required change:* reword "The free light two-leaflet mode fails this quenched test" in both reports to say the test is non-diagnostic (untuned additive mass plus finite-torus holonomy), and say so explicitly.

**B2. The 6⁴×16 hot/cold disagreement is a trapped 2π flux sector, and the fermion error bars mix two sectors.**

Integer plane fluxes measured on the saved configurations (`flux.py`):
- the hot long history has a uniform **−1** flux in the (t,z) plane in every core layer, in both saved configurations;
- the short hot slab has **+1** in the (t,y) plane;
- every cold core has zero flux.

The hot-minus-cold core potentials are 0.0306, 0.1161 and 0.1839. The formula −ln[(2 + cos(2πR/6))/3]/6 predicts 0.0304, 0.1155 and 0.1831.

Consequences:
- σ = 0.57 ± 0.12 and 0.51 ± 0.12, and the chirality uncertainty of about ±0.31, are spreads between sectors, not sampling errors. Per configuration, σ is 0.43–0.46 in the cold history against 0.62–0.76 in the hot one.
- The "long-history" table differs from the short-history table mainly because of this sector.
- The hot 6⁴×16 static-potential fit preferences are artifacts of the flux sector.

*Required change:* state the sector, and either separate the two histories or relabel these errors.

**B3. The provenance of the M1b.1 sign gate is not disclosed.**

- The archived M1b.1 disposition is "partial; signed Wilson pressure gate failed", meaning the requested positive P_in − P_out failed.
- The new headline says both amplitudes "pass the clarified sign convention", and methods line 120 calls a positive compressive load "the requested sign".
- Nothing in the tree records who issued the clarification, when, or that it came after the result was seen, and the lock is unchanged.

I cannot judge from the pre-registration which reading is correct, because I am blind to it. Either way, the headline must state that the gate failed as originally applied and where the clarification came from.

## Non-blocking notes

- Methods line 102 says the B exterior scalar β is "about 3 × 10⁻¹⁰". The computed value is 3.58 × 10⁻¹⁰, so it should read about 4 × 10⁻¹⁰.
- The registration effect is larger away from H = 6. The η = 0 to 0.5 spread is 0.27 at H = 5.5 and 0.24 at H = 6.5, against the 0.16 quoted at H = 6.
- The two restrained 8⁵ estimates differ by 0.00096, about 8 conditional σ. The quoted envelope covers this, and the report already says conditional errors understate the uncertainty.
- The hot Coulomb-control history also shows partial flux structures in its saved configurations. Its σ = 0.51 ± 0.15 shares the B2 caveat.
- In figure panel E, the exterior markers sit hidden under the confined markers. This is cosmetic.
- All other figure panels match the JSON/CSV data.

## Scope of clearance

**Cleared:**
- Git state, preservation of the M1b.1 files, all 732 manifest hashes, the 30 guard receipts, the Wolfram and assert hygiene, the links, and the disclosure of the two failed runs.
- All M1b.1 numerics.
- The compact transition (β_c ≈ 0.747, with the 0.7455–0.7478 envelope), the plaquette profiles, the size and sign of the width force, and the exterior a²σ ≈ 1.50.
- The Monte Carlo, dual-surface, multilevel, Dirac and statistics code.
- The singular values and profiles as computed.

**Not cleared:** the interpretation of M1b.3 (B1), the error bars and core-fit claims for 6⁴×16 (B2), and the M1b.1 pass statement (B3).

VERDICT: REVISE
