# S23A — Independent blind R3 physics audit

**Disposition — Cleared, with minor reporting corrections.**

I inspected exclusively the five authorized files, without executing Python or modifying files. Verification consisted of independent mathematical derivation, algorithm inspection and reconciliation against the saved numerical results.

Citations use **S** for the revised S23A script, **J** for its JSON, **S21** and **S22** for the dependencies, and **R2** for the prior audit. All references are line numbers.

| Severity | Remaining findings |
|---|---:|
| CRITICAL | 0 |
| HIGH | 0 |
| MEDIUM | 0 |
| LOW | 3 |

## S23A-G1 — Strings and noncompact London

**R2 MEDIUM resolved.** The exact onset equation reduces to

\[
2\sinh H_*=\cosh 9+\cosh H_*,
\qquad
H_*=\log\!\left(\cosh9+\sqrt{\cosh^29+3}\right).
\]

This gives \(H_*\approx9.000000060919915\), consistent with every saved scan position.

Along the revised path \(H=H_*-2\sqrt{m_0/m_e}\), the vanishing profile factor scales as \(\sqrt{m_0/m_e}\). Consequently, the transition-site squared mass scales as \(m_0^2\), while its logarithmic derivative scales as \(m_0^{-1/2}\). The harmonic bond inherits this singular derivative. The positive, momentum-restricted inertia consequently grows as \(1/m_0\), without the previous profile floor.

The saved products \(m_0 I_{\rm ind}\) approach approximately \(0.024727\).

S:410–430, 510–527, 544–550. J:276–325. R2:27–33.

**R2 LOW resolved.** The atomic-relative convention is consistently \(e_{\rm raw}+2d\). The Wilson endpoint correction is \(2(d_1-d_0)=-3.5\), as implemented.

S:239–255, 384, 634–635, 819, 878. J:7, 343. S21:496–503.

The fourth-moment bound, cubic penalty \(28x^3\), pressure lower bound `0.26976537652442467` and outward-rounded recentering interval survive review. S:247–255, 337–381. J:25–60, 89–102.

**LOW-1 — Stale harmonic inertia summary.** The revised final inertia is `247268.68173129094`, whereas the summary retains `247,289`. The intermediate value `2472.495559692377` also rounds to `2,472`. Neither discrepancy changes the divergence conclusion.

S:33–35, 643–644. J:305, 325, 343.

## S23A-G2 — Nonlocal vacuum and scale separation

**R2 MEDIUM resolved.** The solver copies the complete previous three-field configuration into the next Newton solve. All six continuation points retain identical discretization and registry, converge successfully, and record their field displacement.

| \(b\) | \(D\) | Field RMS step | Minimum \(\omega^2\) |
|---:|---:|---:|---:|
| 1.0 | 8.34724 | Initial | 0.434312 |
| 1.5 | 8.44786 | 0.0313844 | 0.146552 |
| 2.0 | 8.48162 | 0.0251971 | 0.0309131 |
| 2.5 | 8.42741 | 0.0226665 | 0.00864363 |
| 3.0 | 8.54996 | 0.0204689 | 0.00423653 |
| 3.5 | 8.93956 | 0.0240850 | −0.000414053 |

The reduction factor is `101.87055939399224`. The final unstable stationary point is accurately qualified. The exact bifurcation threshold remains open.

S:760–767, 839–882, 930–947, 1079–1085. J:695–850, 1117–1138. R2:43–47.

**R2 LOW resolved.** All three requested reproduction values agree with the saved results.

| Quantity | Saved value | Revised summary |
|---|---:|---:|
| Averaged Wilson, \(m_e=0.30\) | 1.1873401345835346 | 1.187 |
| Matched \(j=1\) | 1023.9276691344012 | 1023.9 |
| Bulk correction | 312.5643683959523 | 312.6 |

The scalar-only \(m_e=0.30\) atomic delta `-0.05083404435703898` is present.

S:1052–1059, 1073–1077. J:428, 471, 639, 687, 1187–1194.

The scalar and Wilson divided-difference Hessians, contact terms, registry normalization and susceptibility construction remain mathematically consistent. S:669–734, 783–837, 849–855. J:346–380. S21:91–98, 117–143.

**LOW-2 — Additional summary rounding discrepancies.** The \(m_e=0.18\) bond result `2.9345326498542734` rounds to `2.93`. The Wilson atomic deltas at \(m_e=0.25,0.30\) round to `-0.3453` and `-0.3608`, respectively. The numerical ledger itself is correct.

S:57, 1087, 1092. J:1037, 1191–1192, 1211.

## S23A-G3 — Villain magnetic sheets

**R2 MEDIUM-1 resolved.** Both cochain products vanish identically. Writing \(f=a-b\) and \(m=m_a-m_b\), analytic integration over the continuous gauge difference gives

\[
\sqrt{\frac{\pi}{\beta}}
\exp\left[-\frac{\beta}{4}
(\Delta f+2\pi m)^2\right].
\]

The temporal cube differences are \(\Delta n_1-m\) and \(\Delta n_2+m\). The spatial action consistently uses fluxes \(f+2\pi n_1,-f+2\pi n_2\) and charge \(n_1+n_2\).

The common integer shift is redundant, making \(m_b=0\) a valid representative. For the sampled states, the first omitted terms satisfy

\[
-\log w_m\ge
\beta\pi^2(9-1.5)^2+
\frac{\tau_1+\tau_2}{2}(9-2)^2>211
\]

for both parameter sets, before the Gaussian prefactor. The claimed tail below \(10^{-50}\) is conservative.

The projected minimum eigenvalues are `-7.090498278380394e-15` and `-9.902012605494605e-15`, consistent with numerical roundoff.

S:1147–1167, 1198–1242. J:1260–1290. R2:78–88.

**R2 MEDIUM-2 resolved.** The exhaustive grid selection retains the optimizing parameters independently of the free-energy sign. At \((0.30,0.60)\), the saved result is

\[
(f_{\rm PB},m_R,\kappa_C)=
(0.5502139701324831,\,
4.5632361583690155,\,
13.146897770242598).
\]

The zero-parameter reference remains `15.422054329927091`. The Jensen dilute-gas argument and heuristic-only phase qualification remain valid.

S:1294–1303, 1336–1374, 1454–1463. J:1360–1362, 1662–1670.

**R2 LOW resolved.** The harmonic oscillator limit gives \(I_{\tau\tau}\sim1/(32\tau^{3/2})\). Large-\(\tau\) perturbation through the two \(n=\pm1\) states gives \(8e^{-\tau}\). Both limits agree with the saved results, and the collective-gap and wall-conversion qualifications are explicit.

S:1245–1292, 1444–1451. J:1292–1307, 1345–1357.

## S23A-G4 — Free-field speed and localization

**R2 MEDIUM resolved.** Substituting \(q=p\) and \(a=p^{-2}\) into the imported Green function independently gives

\[
W_L=\frac{\sinh(pH)}p+2Y\cosh(pH)+pY^2\sinh(pH),
\]

\[
G_{LL}=\frac{\cosh(pH)+pY\sinh(pH)}{W_L}.
\]

The implementation records both denominators separately. At \(p=10^{-3}\), they are `18.49282366921108` and `18.49145586827741`. The maximum saved identity residual is `6.938893903907228e-18`.

S:1573–1609, 1732–1738. J:1784–1825. S22:893–918. R2:111–118.

**R2 LOW resolved.** The residual mass `0.00027956034915890224` correctly rounds to \(2.80\times10^{-4}\). The tilted operator scales the Dirac kinetic blocks while leaving the Wilson Laplacian unscaled. The face-localization measurements, detuning slopes and decreasing anisotropy remain supported within the stated free-field scope.

S:1545–1571, 1649–1694, 1783–1807. J:1835–1853, 1969–2006.

**LOW-3 — Residual notation in the summaries.** The expressions `G_LL = G_RR < 1e-14` and `G_LL = (...) / W_L < 1e-13` literally constrain Green-function values near `0.054`. The tolerances apply to absolute differences. The implemented checks correctly evaluate those differences.

S:1433–1434, 1500, 1599, 1734, 1796. J:1761–1764, 1781, 1793–1822, 2015.

## Final assessment

All five R2 MEDIUM findings and all four R2 LOW findings are resolved. The three additional LOW findings concern reporting accuracy and leave the mathematical conclusions unchanged.

Clearance applies to the stated deterministic calculations and their qualified physical interpretations. Collective Villain screening, the precise stability boundary and interacting speed protection remain open.

VERDICT: CLEARED