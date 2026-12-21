# Sprint 9 S9A — Blind Round-2 physics and mathematics audit

**Verdict — PHYSICS BLOCKED.** R1 H1 is resolved. R1 H2’s principal normalization distinction is resolved, but Theorem 3 retains two mathematical verification defects.

Audited the revised [script](research/substructure_gates/tier1/s9a_active_closure_verification.py), [saved JSON](research/substructure_gates/results/s9a_active_closure_verification.json) and [Round-1 findings](research/substructure_gates/reviews/audit_tier1_sprint9a_physics.md) against the underlying operators at `6411a44fb`. Both S9A artifacts remain uncommitted. Guarded run `s9a_run3` confirms `exitCode=0`, `stderrBytes=0`. Automatic approval rejected the independent guarded numerical cross-check. The findings below rely on analytical verification and saved measurements.

## Blocking findings

### H1 — Theorem 3 overstates its simultaneous four-point certificate

[Script lines 29–37](research/substructure_gates/tier1/s9a_active_closure_verification.py#L29) · [JSON lines 323–359](research/substructure_gates/results/s9a_active_closure_verification.json#L323)

The implemented sufficient condition is

\[
10\log I_0(\beta z^4)>\mathrm{tail}(z)+2Jz.
\]

Each trial point has its own threshold.

| \(z\) | \(J=0.0046\) | \(J=0.00092\) |
|---|---:|---:|
| 0.70 | 0.5178699452782864 | 0.48205483578574665 |
| 0.74 | 0.5339901745410147 | 0.5107282458015555 |
| 0.78 | 0.5721868147506538 | 0.557266811302615 |
| 0.80 | 0.6031027649993932 | 0.5912614641686291 |

The introductory claim uses the **minimum** thresholds to describe certification at all four points. Simultaneous certification using the implemented bound requires the **maximum** thresholds.

At \(z=0.80,\ \beta=0.52,\ J=0.0046\), using \(\log I_0(x)\le x^2/4\), the implemented upper bound on \(U+J\) remains above \(0.0385\). It therefore cannot certify overshoot there.

The obstruction at **at least one trial point** survives, and all four points pass at the archived flagship \(\beta=0.7749751616064766\).

### H2 — The linear-only control does not verify its claimed sign

[Script lines 392–429](research/substructure_gates/tier1/s9a_active_closure_verification.py#L392)

The full normalization prescription is physically consistent when the fermionic weight \(a^4\) is multiplied by the four Gaussian bosons’ weight \(a^{-4}\).

The revised residual is correct:

\[
\Delta(0.70)=0.15021202791346222.
\]

However, the script checks only `Delta > 0.14`. It never evaluates the competing hopping and gauge contributions at \(\beta=0.52\). A positive residual alone does not establish \(U+J>0\).

The claimed contrast is independently defensible. With \(h=z/[c+(4.15-c)z]\) and \(r=4(1-3^{-5})\),

\[
U_{\rm lin}+J\ge
\Delta+2Jz-10h^4-\mathrm{tail}
-r\log I_0(10\beta z^4/r)>0.022
\]

at the R1 counterexample parameters. The saved control needs this complete inequality to support its stated verification.

## Round-1 disposition

| Finding | Round-2 assessment |
|---|---|
| Laurent ensemble restriction | **Resolved.** Unrestricted normalized product Haar scope is explicit. Three constant-\(K\) exclusions. |
| Independent monotone-arc floor | **Resolved.** Under the requisite monotonicity assumption, \(J(RD)^2/24\ge426.666\ldots>392.6195866140589\). All ten exclusions survive. |
| Full on-site normalization | **Resolved in substance.** The determinant and compensating bosonic factors should be identified separately. |
| Four discrete trials | Continuous-interval overreach removed. Simultaneous threshold defect remains. |
| Rotor checks | **Resolved.** Two-site equality error `2.220446049250313e-16`. Triangle strict gap `0.18616754083791043`. |
| Archived S8A loading | **Resolved.** All ten qualifying PQ rows and conditional flagship \(M=25288.529743687843\) agree with the archive. |
| Sparse-ring helicity | **Resolved.** z14 action discrepancy `1.4210854715202004e-14` satisfies the revised tolerance. Integer reconstruction and projected ranks \(572\to582,\ 860\to870\) support the stated algebraic scope. |
| Diagnostic 5 | **Resolved.** Calibration and sufficient stability wording are correct, including the boundary assumptions. |

One lesser reporting discrepancy remains. The rotor lower-bound range reaches `1.3394303730477188`, exceeding the introductory `1.063` endpoint. The positivity conclusion survives.

The remaining Theorem 3 defects concern what the revised calculation actually certifies. Neither overturns the flagship overshoot result. No files were modified.

**PHYSICS BLOCKED**