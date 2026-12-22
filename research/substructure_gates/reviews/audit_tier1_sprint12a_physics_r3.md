# Round-3 blind physics audit — Tier-1 Sprint 12A

**Both Round-2 defects are resolved. Both requested qualifications are present. No substantive physics or mathematical regression was identified across Gates 1–3.**

Audited the [script](research/substructure_gates/tier1/s12a_active_bulk_bracket.py), [saved results](research/substructure_gates/results/s12a_active_bulk_bracket.json), and [Round-2 report](research/substructure_gates/reviews/audit_tier1_sprint12a_physics_r2.md) against working-tree base `0d4ca28e9`. The audited files remain uncommitted.

## 1. Round-2 remediations

| Finding | Assessment |
|---|---|
| Gate 1C zero-\(\epsilon\) crossover | **PASS** — [Script lines 446–447](research/substructure_gates/tier1/s12a_active_bulk_bracket.py#L446) and [JSON lines 317–318](research/substructure_gates/results/s12a_active_bulk_bracket.json#L317) correctly record `None`/`null` and the limiting interpretation. |
| Gate 3D pressure inequality | **PASS** — [Lines 1757–1758](research/substructure_gates/tier1/s12a_active_bulk_bracket.py#L1757) have the correct inequality direction and consequent necessary floor. |
| Gate 3C finite-cutoff qualification | **PASS** — [JSON line 829](research/substructure_gates/results/s12a_active_bulk_bracket.json#L829) explicitly limits the result to numerical ED without infinite-rotor tail certification. |
| Gate 3D slab qualification | **PASS** — [JSON line 953](research/substructure_gates/results/s12a_active_bulk_bracket.json#L953) explicitly distinguishes the sampled endpoint from exterior activation. |

For Gate 1C, the positive-floor root is

\[
x_c=\frac{\epsilon}{\beta^2-1+\epsilon}.
\]

At \(\epsilon=0\), \(\beta_{\rm eff}=1.6\) for every \(x>0\), while its defining ratio is undefined at zero. The corrected interpretation is exact.

For Gate 3D,

\[
-J_{\rm cap}<e_0\le
\Delta+e_g^{\rm upper}+e_f^{\rm upper}
\]

implies a strict lower constraint on \(\Delta\). Its reported non-strict relaxation is conservative.

The slab endpoint independently follows from the triple-angle identity for \(\cosh\),

\[
x(12)=\frac{2}{245}
\simeq0.008163265306122449,
\]

consistent with the saved `0.008163265306122445`, well above the estimated `1.4222500294702733e-06` exterior activation.

## 2. Regression audit

| Gate | Physics and mathematics assessment |
|---|---|
| 1A–1B | Rational rotor enclosure, tail Schur correction, polar square completion and conditional 12/12 archived core rejection survive. |
| 1C–1E | Co-scaling, Gauss-law flux shifts, affine chord bounds and baseline pressure arithmetic survive. |
| 2A | Polar-harmonic covariance, overlap exponent and odd-flux correction survive. The \(29^3\) enumeration remains a truncated numerical check. |
| 2B | Induced-matching orthogonality, hopping selection rules, blocked-edge counts 106/107 and binomial comparison survive. The tiled-square fixed-trial slope remains negative. |
| 3A | Fourth moments 7344 at \(L=4\) and 7336 at \(L\ge5\), corrected quadrature nodes and Hermite minorant survive. |
| 3B | Bent-hop variance identity, \(6t^4\) correction, KM extremizer and conservative interval denominator enclosure survive. |
| 3C | Shared-link allocation, cluster normalization and zero-offset argument survive within the stated numerical qualification. |
| 3D | Corrected pressure inequality, finite-volume arithmetic, exterior perturbative coefficient and harmonic slab diagnostic survive. |

The two substantive Round-1 repairs remain intact. In particular, the induced-matching construction avoids the non-induced square overlap, and the universal four-moment lower bound remains `1.380145012756547`.

## 3. Numerical agreement

- Rendering every script output statement from the saved JSON reproduces the successful [guarded run 7 stdout](_scratch/s11c/s12a_run7/stdout) exactly.
- Guarded runs 6 and 7 have identical scientific stdout.
- All 15 charged-square total energies and all 12 corresponding interior chord values agree exactly with the independent saved reference calculations.
- Both rational rotor brackets, all 12 archived rows at reference precision, loop-floor measurements and baseline pressure endpoints agree.
- All four induced-matching pressure windows agree exactly with Round 2.

**Verification limitation.** Automatic approval rejected the fresh guarded comparison with “approval request failed.” Consequently, independent regeneration of every full-precision JSON field remains unverified. The numerical clearance covers the saved measurements, existing guarded execution and independent reference comparisons described above.

## 4. Surviving necessary pressure windows

| Scope | \(\Delta_{\min}\) | \(\Delta_{\max}\) |
|---|---:|---:|
| All even \(L\ge4\), \(Q_4\) induced | 5.911580664322637 | 7.397208704764665 |
| All even \(L\ge4\), full induced | 5.929185231550459 | 7.397208704764665 |
| Finite \(L=4\) | 5.96958728650743 | 7.381482700404039 |
| Finite \(L=24\) | 5.966520529283179 | 7.379091720822053 |

These remain necessary conditions under the stated low-mass P1 clamped-core and equilibrium-exterior assumptions. Existence, interacting exterior confinement and equilibrium wall dynamics remain open.

No files were modified.

**PHYSICS SCOPED CLEAR — Tier-1 Sprint 12A Gates 1–3, both Round-2 remediations, retained Round-1 repairs, and saved numerical consistency, subject to the finite-cutoff ED, diagnostic slab, conditional pressure-window and independent-reproduction qualifications above.**