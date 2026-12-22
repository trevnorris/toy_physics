# Round-2 blind physics audit — Sprint 12A

**Both substantive Round-1 defects are resolved.** The induced-matching variational construction and corrected four-moment certificate survive independent analytic scrutiny. I found one additional physical edge-case error and one reversed inequality in the written derivation. Neither changes the reported squeezed pressure windows.

Audited the [script](research/substructure_gates/tier1/s12a_active_bulk_bracket.py), [saved results](research/substructure_gates/results/s12a_active_bulk_bracket.json), and [Round-1 findings](research/substructure_gates/reviews/audit_tier1_sprint12a_physics.md) against working-tree base `0d4ca28e9`. The Sprint 12A files are uncommitted.

## 1. Gate 2B — Critical remediation passes

[Lines 884–1135](research/substructure_gates/tier1/s12a_active_bulk_bracket.py#L884)

**Orthogonality.** An induced matching satisfies \(G[V(M)]=M\). Consequently, \(V(M)=V(N)\) implies \(M=N\). Every occupied endpoint carries charge \(Q_x=\pm1\), while every other site carries zero charge. Distinct matchings therefore occupy orthogonal fermionic charge sectors. Since \(H_g\) preserves every \(Q_x\),

\[
\langle M|N\rangle=\delta_{MN},\qquad
\langle M|H_g|N\rangle=0\quad(M\ne N).
\]

This holds independently of the normalized gauge wavefunction.

**Hopping.** Each size-\(k\) matching has exactly \(k\) charged vertices on each sublattice. A single hop changes the parity of the charged-site count on both sublattices, excluding same-\(k\) transitions. An allowed \(k\to k+1\) transition must create a pair on two previously neutral sites. The induced property fixes the resulting matching uniquely. Disjoint even fermion bilinears commute, and the normalized single-link creation amplitude gives exactly \(t_f\).

**Blocked-edge count.** The closed neighborhood contains 16 vertices. Its internal edges comprise 15 incident on the original endpoints and six transverse parallel edges. At \(L=4\), one additional axial wraparound edge appears. Hence

\[
|E_{\rm blocked}|=8(16)-21-\mathbf1_{L=4}
=\begin{cases}106&L=4,\\107&L\ge5.\end{cases}
\]

Double-counting extensions proves the stated recurrence. With \(N=\lfloor4V/107\rfloor\), the comparison-chain hopping is bounded below by \(t_f\sqrt{107(k+1)(N-k)}\). The alternating-sign binomial trial therefore gives

\[
e_f\le-\frac NV
\frac{214t_f^2}{z+\sqrt{z^2+428t_f^2}}.
\]

The floor correction is conservative for every even \(L\ge4\).

| Check | Saved result | Assessment |
|---|---:|---|
| \(Q_4\) induced counts | `[1,32,160,32,8]` | Correct, 233 total |
| \(Q_4\) gain per site | 0.2512882847648299 | Consistent |
| Universal full-lattice gain | 0.26889285199265295 | Valid |
| Non-induced square fermion overlap magnitude | 0.25 | Correct |
| Fixed-trial closing-link expectation | −0.2795515496308359 | Correct sign |

The two alternating square charge sectors each contribute \(+1/8\), recovering \(\eta_p/4\). The tiled-square substitution follows directly from the negative fixed-trial slope.

## 2. Gate 3A — High remediation passes

[Lines 1140–1251](research/substructure_gates/tier1/s12a_active_bulk_bracket.py#L1140)

For \(X=u-8\), the exact fourth central moment is 168 for \(L\ge5\) and 176 for \(L=4\). Therefore

\[
E[u^4]=4096+6(64)(8)+E[X^4]
=\begin{cases}7344&L=4,\\7336&L\ge5.\end{cases}
\]

The saved \(L=4,5,6,8\) sums agree within floating-point precision.

The corrected moment equations give

\[
s=\frac{125}{7},\qquad p=\frac{509}{7},\qquad
u_{1,2}=\frac{125\mp\sqrt{1373}}{14}.
\]

The zero-node weight is \(13/509>0\). The Hermite interpolation remainder has sign determined by

\[
f^{(5)}(\xi)\,u(u-u_1)^2(u-u_2)^2\ge0.
\]

Continuity at zero establishes the minorant over the entire interval. Moment exactness then establishes the expectation identity independently of the dense-grid check.

**The corrected universal lower bound `1.380145012756547` is supported.**

## 3. Remaining findings

| Gate | Assessment |
|---|---|
| 1A–1B | Rational rotor certificate, polar completion and conditional archived core rejection survive. |
| 1C | **Edge-case error** at \(\epsilon=0\), detailed below. |
| 1D–1E | Gauss shifts, affine chord argument and baseline arithmetic survive. |
| 2A | Polar-harmonic covariance and odd-flux correction survive. The \(29^3\) enumeration is correctly identified locally as truncated. |
| 3B | Bent-hop variance, \(6a^4\) correction, KM extremizer and interval denominator enclosure survive. |
| 3C | Cluster normalization and diamagnetic argument survive. Finite-cutoff ED remains numerical evidence only. |
| 3D | The \(1/d\) correction and finite-\(L=24\) calculation are correct. Exterior confinement remains diagnostic. |

### Bug 1 — Zero-\(\epsilon\) crossover

[Script line 446](research/substructure_gates/tier1/s12a_active_bulk_bracket.py#L446) and [JSON line 313](research/substructure_gates/results/s12a_active_bulk_bracket.json#L313) report `x_at_beta_eff_1 = 0.0` when \(\epsilon=0\).

But

\[
\beta_{\rm eff}=\beta\sqrt{\frac{x}{x+\epsilon(1-x)}}
\]

equals \(1.6\) for every \(x>0\) at \(\epsilon=0\), and is undefined at \(x=0\). No solution to \(\beta_{\rm eff}=1\) exists. Zero is only the limiting crossover position as \(\epsilon\to0^+\).

### Bug 2 — Reversed pressure inequality

[Line 1754](research/substructure_gates/tier1/s12a_active_bulk_bracket.py#L1754) reverses the pressure-admissibility inequality. The necessary chain is

\[
-J_{\rm cap}<e_0\le
\Delta+e_g^{\rm upper}+e_f^{\rm upper}.
\]

The executable lower-bound arithmetic uses the correct direction.

The remaining wording should also distinguish finite-cutoff ED from infinite-rotor certification and acknowledge that the sampled slab ends at \(x(12)=0.008163265306122445\), above the estimated exterior activation.

## 4. Surviving pressure windows

Under the stated low-mass P1 clamped-core assumptions, the following saved necessary windows survive the analytic audit.

| Scope | \(\Delta_{\min}\) | \(\Delta_{\max}\) |
|---|---:|---:|
| All even \(L\ge4\), \(Q_4\) induced | 5.911580664322637 | 7.397208704764665 |
| All even \(L\ge4\), full induced | 5.929185231550459 | 7.397208704764665 |
| Finite \(L=4\) | 5.96958728650743 | 7.381482700404039 |
| Finite \(L=24\) | 5.966520529283179 | 7.379091720822053 |

These are necessary conditions. They establish neither existence nor interacting exterior confinement.

**Numerical verification limitation.** I checked the saved measurements against the successful guarded-run stdout and independently derived the principal identities. The sandbox denied systemd access, and automatic approval failed for the independent guarded calculation. Fresh eigensolver and interval-scan reproduction remains outstanding. No files were modified.

**PHYSICS BUG FOUND — Gate 1C reports a nonexistent crossover at \(\epsilon=0\). Gate 3D reverses the pressure-admissibility inequality in its proof comment. Both major Round-1 remediations pass, and neither remaining defect invalidates the squeezed pressure windows.**