# S25N / N2 — Blind physics audit, Round 1

**CRITICAL: 0 | HIGH: 4 | MEDIUM: 6 | LOW: 2**

**Both permanent audit gates fail.** The saved JSON is internally consistent with the implemented scoring rules. All **24/24** predicates pass when independently reevaluated from the saved values. Several predicates establish less than their advertised physical conclusions.

This was a read-only source, mathematical and saved-results audit. I did not rerun the evolutions or inspect `_scratch/`.

Source references below use **P** for `s25n_4p1d_two_body_gh_infall.py` and **J** for `results/s25n_4p1d_two_body_gh_infall.json`. Both files are untracked at HEAD `cf331085ef87aa4e70131b31a14d35c9e5bb13c3`.

## HIGH — 4

### H1. Frozen Q-ball curvature uses the live Einstein RHS

**P:395–425, 699–701, 792–810, 2252 · J:477–492**

The frozen evolution sets metric time derivatives to zero. Nevertheless, `record_diag()` calls `gh_point()`, which evaluates the live, matter-sourced metric acceleration and inserts `out[3]` into \(R_{0101}\).

Consequently, the reported frozen curvature is not the curvature of the frozen metric.

- `A_start = 16.030386552327467`
- `A_end_run = 16.030708114448917`
- `S = -0.00010768858066988955`

A genuinely static metric must give constant midpoint curvature. The control passes despite evaluating an inconsistent observable. Use the actual frozen metric derivatives in its curvature calculation.

### H2. The claimed first-principles 1PN closure contains an independently unverified matching assumption

**P:1372–1431, 1451–1477, 1846–1852 · J:62–73, 83–86, 240–245**

The exchange arithmetic, Euler–Lagrange differentiation and supplied harmonic metric expansion are internally consistent. However, the script explicitly inserts

\[
\mu'=\mu(1+\epsilon/16)
\]

and independently constructs the early-time trajectory expansion at P:1423–1424. SymPy does not derive this mass matching from the initialized scalar configurations.

There is a concrete distinction at release. Neglecting Gaussian tails, the time-symmetric conformal initial data give

\[
E(0)=-\frac{6\mu}{a_0^4\psi^3},\qquad
\psi=1+\frac{\epsilon}{2},
\]

so \(A(0)/a_0^2=1+3\epsilon/4+O(\epsilon^2)\). The claimed harmonic prediction has coefficient \(19/32\).

The saved finest-grid initial value gives `A_start/16 - 1 = 0.001871391724417082`, consistent with the former, while the latter predicts `0.001484375`.

This need not invalidate a relaxed, post-transient 1PN comparison. It does require independent mass matching and a demonstrated transient-insensitive fitting window before claiming first-principles closure.

### H3. The mass sweep changes the physical scalar potential normalization

**P:141–147, 364–387, 656–660, 929, 2049–2059**

The implementation identifies

\[
\kappa_5 A_f^2=\frac{\mu_f}{3R_f^2}.
\]

With canonical physical field \(\Phi_f=A_f\chi_f\), the corresponding potential is

\[
V_f=\frac{A_f^2}{R_f^2}
\widehat U(|\Phi_f|^2/A_f^2).
\]

At fixed \(\kappa_5\), varying \(\mu\) while retaining the same dimensionless Gaussian changes the physical logarithmic potential's field scale. The unequal-mass test additionally changes \(R\).

The sweep therefore establishes scaling across the specified normalized matter models. It does not establish mass scaling within one fixed canonical scalar theory. No hidden numerical refit was found, but the bare-theory qualification is missing.

### H4. The gauge gate omits a materially gauge-sensitive Ricci measurement

**P:2133–2169, 2484–2509, 2535–2576 · J:599–614, 631–662, 680–681**

At the same dust resolution \(N=24\):

| Observable | Standard initial lapse | Unit initial lapse |
|---|---:|---:|
| \(L''(0)\) estimate | -2.7364597997292517e-05 | -2.7364420559752548e-05 |
| \(\Delta R_{uu}/\Delta R_{\rm pred}\) | 1.1517360835093677 | 1.2450370999222728 |
| Density-response ratio | 1.0001270431698972 | 1.0001274972179741 |

The Ricci ratios differ by **0.09330101641290511**. Only the length difference is gated. The finest standard-lapse Ricci ratio `1.0140834596094506` is encouraging, but no corresponding refined alternate-lapse result establishes convergence of that difference.

The continuum observable is geometrically meaningful. Its numerical gauge independence remains unestablished.

## MEDIUM — 6

| ID | Evidence | Finding |
|---|---|---|
| M1 | P:1876–1886, 2105–2124, 2223–2249 · J:376–404, 536–548 | **Force-power inference is conditional.** The measured exponent is `2.021798407619798`. Adding one assumes the tidal proxy behaves as \(a^2\). The fabricated inverse-square control also inserts \(A=a^2\), bypassing the alternative theory's tidal-curvature relation. It tests trajectory scoring, not the complete alternative observable. |
| M2 | P:1913–1933, 2126–2131, 2158–2162 · J:405–426 | **WEP overclaim.** The extrapolated share `0.3332131065820336` supports reciprocal acceleration sharing. Momentum conservation under a common internal force also produces inverse-inertial-mass sharing. This alone cannot distinguish universal passive gravitational coupling. The harmonic-centroid coordinate qualification is appropriate. |
| M3 | P:26–28, 1945–1953, 1987–2015 · J:108–125, 224–239 | **Deep-infall claim exceeds its gate.** The actual run ends at `185.0`, the linearity fit ends at `150.0` with `A_end_window = 9.03333348373686`, and the terminal `5.573719290629971` passes a `<7.0` threshold. The advertised \(T=165,\ A<6\) is unverified. Late-time constraint quality and convergence are ungated. |
| M4 | P:10–14, 1777–1845 · J:35–61 | **On-axis verification is overstated.** The compiled point checks use \(\rho=0.73,0.05\). The axis test checks four Python Laplacian identities. The FD convergence ratio `15.993299965497217` compares Python Cartesian FD against Python analytic derivatives. Neither exercises the compiled on-axis GH/ADM implementation. |
| M5 | P:1214, 1233, 2403–2414, 2463–2476, 2512–2521 · J:582–687 | **Registry invariance is untested.** Every dust preparation uses `off=0`. The source centers remain grid-aligned through refinement. The half/full Q-ball symmetry comparison likewise preserves the coordinate registry. These tests cannot exclude alignment-dependent errors. |
| M6 | P:2496–2499, 2571–2576 · J:637–675 | **Hardcoded frozen target.** The `1.16 ± 0.02` acceptance band is inserted directly. It is physically plausible and independently recoverable from the static-lapse length formula, which gives approximately `1.160041142209535`. The saved value is `1.1600408500195973`. Derive the target from the preparation. The Ricci prediction also needs explicit qualification as a leading proper-time expansion. |

## LOW — 2

**L1 — Dust differentiability.** P:47–49, 1243–1249. The compact density is proportional to \((1-r^2)_+^6\), which is \(C^5\), not \(C^6\). The sixth derivative jumps at the support boundary. This does not invalidate fourth-order differencing.

**L2 — Boundary qualification.** P:913–918, 930–949, 2199–2200. The flat shared-field controls use `XI=24`, giving nominal physical extent `54.66229213676094` for `T=60`. They lack the advertised causal exclusion. Gaussian suppression makes substantial contamination unlikely. The primary padding comparison is substantially stronger, with `padding_dS = 2.7624458276420683e-11` (J:251–259).

## Mathematical and numerical checks that survive

- **GH RHS, P:212–425.** The block-diagonal \(q_2\) contraction, transverse multiplicities, hidden first derivatives, vector and tensor angular corrections, scalar wave signs and general trace reversal check out. The latter reduces correctly to \(2D_a\chi\cdot D_b\chi+\tfrac23g_{ab}U\) at \(q_T=1/3\).
- **ADM, P:428–688.** Spatial curvature contraction, extrinsic-curvature convention, lapse gradient, covariant momentum derivative and matter-source signs are consistent. `M_rel` uses the Hamiltonian source normalization, which should be understood when interpreting its magnitude.
- **1PN algebra, P:1374–1419.** The supplied assumptions give \(11/2=2+3+1/2\), \(c_u=5/4\), \(c_v=2\). I found no independent sign or factor error in those reductions. H2 concerns matching and verification scope.
- **Dust evolution, P:1071–1295.** Clock gradient, velocity, densitized conservation, angular limits and four-cell-per-RK-stage shrinking domain are consistent. The shrinking domain excludes outer-boundary input.
- **Dust geometry, P:2312–2400, 2431–2455, 2465–2482.** The axial Riemann reconstruction, proper-time length integral, release formula, extrapolation weights and spherical \(Y^2=Y_0^2+E_0\tau^2\) relation check out. The saved release convergence order is `4.114153781764004`, with finest relative error `0.004655043160009244`.
- **JSON consistency.** Richardson intercepts, constraint-drop ratios, separation regressions, WEP extrapolation, dust convergence order and power-ratio inversions agree with the saved values to floating-point precision.
- **Static inspection.** Exactly **0 AST `Assert` statements** and **0 `_scratch` reads**. The only `_scratch` string occurrence is the module docstring at P:8.

## Permanent audit gates

| Gate | Verdict | Basis |
|---|---|---|
| Bare-parameter consistency | **FAIL** | H3 and M6. The standard Q-ball defaults are internally coherent, including \(q_T=q_d=1/3,\ L_c=10,\ \mathrm{KO}=0.1,\ \mathrm{CFL}=0.4,\ \text{floor}=10^{-12}\). Control differences are mostly explicit. The physical potential normalization changes across mass preparations, and the frozen target is hardcoded. |
| Coordinate, slicing, gauge, topology and registry invariance | **FAIL** | H1, H2, H4 and M1–M5. Midpoint symmetry, proper-time clocks, tagged dust length and spherical areal radius provide sound geometric constructions within their stated symmetry sectors. Full numerical invariance is unestablished. The Q-ball fits also select coordinate-time windows, and unit lapse is an initial condition rather than a maintained slicing condition. |

**Disposition.** The evidence supports substantial numerical validation of the SO(3)-reduced 4+1D engine, weak-field inverse-cube behavior and independent dust release. The stronger claims of fixed-theory, invariant, first-principles 1PN and WEP verification require correction or narrower scope.

No files changed. No commits created.

VERDICT: NEEDS FIX