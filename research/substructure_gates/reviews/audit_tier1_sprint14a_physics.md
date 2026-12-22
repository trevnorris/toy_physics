# Sprint 14A — Independent physics audit

**Three substantive defects remain.** The finite-cluster Gauss-invariant ED is internally consistent, but the active-bulk variational bound is invalid, the 4D rotor spatial response uses incorrect form factors, and the connected subtraction has a residual second-order contribution.

Reviewed the uncommitted [script](research/substructure_gates/tier1/s14a_active_closeout_and_pair_plaquette.py), [saved JSON](research/substructure_gates/tier1/results/s14a_active_closeout_and_pair_plaquette.json), and [run4 stdout](_scratch/s11c/s14a_run4/stdout) against baseline `f026b3e83` and the original Sprint 14 derivations.

## Findings by severity

### High — H1. Invalid active-bulk variational lower bound

[Lines 1665–1709 and 1758–1765](research/substructure_gates/tier1/s14a_active_closeout_and_pair_plaquette.py#L1665)

The two open channels, 14 external bonds, and \(15/4\) reduction in \(\sum s_i\) are correct.

The energy argument fails twice.

- Homogeneous concavity does not establish the stated lower bound for an inhomogeneous dimer defect. Translation averaging a defect profile gives the opposite Jensen inequality.
- Even granting the proposed excitation-energy **lower** bound, a variational lower bound on the magnitude of the energy gain requires an **upper** bound on the trial excitation cost.

More explicitly, freeze the translation-invariant active medium ground state and write \(e_0=\langle\mathcal H(0)\rangle_{\rm act}/V\). At coexistence, the diagonal trial cost is

\[
D_{\rm trial}=3.9375+\frac{15}{4}e_0,
\qquad e_0\ge0 .
\]

The script omits the second term. Relaxing the medium also requires accounting for transition overlaps and the excitation spectrum.

Consequently, `0.000976839169559203` is **not established as a lower bound**. The claimed approximately \(2.8\times\) faster active deepening and necessary retuning remain unproved. The printed `>=0.000977` additionally rounds the purported lower bound upward.

### High — H2. Incorrect 4D electric-link form factors

[Lines 671–710](research/substructure_gates/tier1/s14a_active_closeout_and_pair_plaquette.py#L671)

Four of the six plaquettes incident on a transverse link lie entirely within its slice. The other two contribute adjacent-slice averages. Therefore, writing \(s=\sin^2(k/2)\) and \(c_k=\cos(k/2)\), the correct electric factors are

\[
F_T=1-\frac{s}{3},\qquad
F_L=\frac{c_k}{2}(1+F_T).
\]

The script uses \(1-2s/3\) and \((c_k+1-2s/3)/2\). The longitudinal expression also misses the relative slice phase of the two transverse links.

An independent analytic check follows from the rotor eigenvalue equation. With \(r=.98x/a(x)\), the corrected induced curvature is

\[
G_s^{\rm ind}=1.2c'(x)(1-2r).
\]

The implemented curvature instead approaches \(1.2c'(x)(1-2.5r)\).

**The sign at \(x=.02\) changes.** The corrected zero occurs at \(x=.02/.98\), while the negative sign at \(x=.06\) survives. The finite-\(x\) rotor ratios, effective retention factors and integrated induced/total tensions require recalculation.

### Medium — M1. Bond subtraction does not cancel all \(O(u^2)\) terms

[Lines 1628–1633](research/substructure_gates/tier1/s14a_active_closeout_and_pair_plaquette.py#L1628)

The \(14K\) diagonal matching is correct. However, the square's activated bond couples to additional magnetic and charged states absent from the isolated two-site graph, even with internal swaps disabled. Its second-order resolvent therefore differs.

The saved no-swap residual divided by \(u^2\) is approximately \(-2.394\times10^{-4}\) at \(u=.010\) and \(-2.290\times10^{-4}\) at \(u=.022\).

The reported subtraction is a valid cluster comparison. Its interpretation as an isolated irreducible four-site response requires an embedded single-bond reference with the same gauge and fermion environment.

### Medium — M2. Integrated tension and convergence are overstated

[Lines 746–772 and 1008–1028](research/substructure_gates/tier1/s14a_active_closeout_and_pair_plaquette.py#L746)

The two-face normalization and \(G_s^{\rm orb}=K/[2x(1-x)]\) are correct. Clipping negative induced stiffness to zero and using a lower-envelope barrier produces a diagnostic integral. It does not establish an actual microscopic wall tension. The interacting ladder measures a finite-momentum secant at \(k=\pi/2\), with no long-wavelength extrapolation.

### Low — L1. Exact certificate qualification

Gate 1 omits several checks present in the original mathematical companions, particularly Hermiticity and integer-range checks before the fermion certificate's `int64` products, positivity of the rounded polar diagonal, and explicit polygon containment. The fixed polygon does contain the unit circle. Its minimum inradius is \(501(16)/(500\sqrt{257})>1\). I found no inverted directed-rounding inequality in the inspected fixed cases.

## Checks that survived

| Gate | Audit result |
|---|---|
| 1 | Schur tails, square-root directions, angular/radial rectangles, magnetic bounds, Clock normalization, six-moment inputs, length-180 walk remainder and 107-edge induced-matching bound agree with the companion derivations. The magnetic exclusion remains conditional on the spatial hypothesis. |
| 2 | Ladder rung and rail derivatives, projected resolvent signs, cosine normalization and double-commutator Cauchy inequality are correct. At \(x=.06\), saved linear response is `-0.08418500152555651` versus direct FD `-0.08418465438642109`. The M3–M4 relative spatial difference is `1.7661517847828206e-05`. |
| 3 | Orbital costs, swaps, unlike penalty, pair transitions, electric weights, Gauss solution and all four oriented Peierls shifts are consistent. The covariance `7.294754174158025e-08`, odd gap `1.7500632346511176`, and fixed droplet energy `13.050310597397631` have the stated finite-cluster interpretation. |
| 4 | Particle-hole transpose and minus sign, complex hopping phases and parity control are correct. The three fixed-flux projected matrices report zero discrepancy. Full-Fock differences of `0.0020824549095231487`–`0.002520321215428084` remain a separate truncation limitation. |

## Saved-results verification

All 29 stdout lines reconstruct from the JSON and script formatting, apart from the three independently printed gate durations. Run4 records exit code `0`, zero stderr, verified 4 GiB memory containment and zero swap. The saved arithmetic identities and Sprint 13 moment inputs were checked independently.

The automatic approval review rejected access to the systemd bus and the additional guarded numerical audit launch. Consequently, I could not independently rerun the eigensolvers or corrected quadrature. No unguarded computation was substituted. No repository files were changed.

**Scope:** H1 and H2 invalidate the endpoint and finite-\(x\) rotor conclusions respectively. M1 and M2 limit the connected-response and tension interpretations. L1 limits the standalone exact-certificate claim. The saved finite-cluster measurements remain useful within their specified truncations.

PHYSICS BUG FOUND