# Tier-1 Sprint 18A — R2 blind physics re-review

**All material R1 objections are resolved within the revised diagnostic scope.** The updated calculations support scoped clearance. Mechanical breathing, autonomous step relaxation and unrestricted bulk stability remain open.

I reviewed the [implementation](research/substructure_gates/tier1/s18a_two_face_breathing_and_vacancy_excess.py), [saved JSON](research/substructure_gates/tier1/results/s18a_two_face_breathing_and_vacancy_excess.json), [R1 report](research/substructure_gates/reviews/audit_tier1_sprint18a_physics.md), companion derivations and S17A at `b224671e3`. Both Sprint 18A artifacts remain untracked. Guarded run `s18a_r4` completed with exit code `0`, verified resource limits and zero stderr bytes. Automatic approval rejected an additional independent guarded numerical calculation without supplying a reason. This review therefore relies on analytical verification, source inspection and comparison with saved numerical evidence.

## Gate 1 — Companion verification

| Gate | Assessment | Finding |
|---|---|---|
| 1A Registry | Clear | Fourier normalization, exterior-sign reversal and static registry costs remain consistent. Maximum discrepancy `4.1523117850193487e-14`. |
| 1B Stair | Scoped clear | Projected winding, hopping-boson overlaps and corrected frozen \(H_*\) shifts are consistent. |
| 1C Corner | Clear | Alternating-height excess `0.24463305728954615` and rebate shift `-0.1160419869057733` remain supported within the composite approximation. |
| 1D Crystal | Clear within frozen assumptions | Eight all-link exclusions survive at \(\Delta=6.4576\). Maximum arbitrary-link Bloch discrepancy `2.942091015256665e-14`. |
| 1E Endpoint | Clear within trial assumptions | Rational endpoint certificate `6.467933067025263` agrees with the companion calculation for the fully active, zero-mixing sector on compatible even lattices of size at least twelve. |

### 1B — Corrected projector audit

Lines 429–495 implement the missing frozen diagonal-energy calculation.

For either two-dimensional crystal, the eligible sites occupy one quarter of the lattice. Each has four eligible in-plane diagonal neighbors. Counting unordered pairs gives

\[
\frac{N_{\rm pairs}}{V}
=\frac14\frac42=\frac12,
\qquad
\frac{\langle H_*\rangle}{V}=\frac{\lambda}{2}.
\]

The saved results agree exactly.

| Preparation | Frozen shift per site |
|---|---:|
| `pure_A` | `0.0` |
| `flat_D8` | `0.0` |
| `planes_2d` | `0.005` |
| `hole_2d` | `0.005` |

The perfect `(111)` degree changes from `0` to `54`, with all `2437` representatives winding and gcd `2`.

Two minor qualifications remain. The comment at line 431 incorrectly says \(\lambda/2\) per eligible pair. The executable expression correctly assigns \(\lambda\) per unordered pair. The helper also combines positive- and negative-sign eligibility, which is sufficient for these four preparations but does not implement the general common-sign projector for arbitrary mixed-sign configurations.

## Gate 2 — Overlaps and breathing response

### 2.1–2.3 — Relay dynamics, step geometry and occupation response

**R1 objections resolved.** Lines 1290–1435 separately construct the outward bump, inward pit and corner-step advance. The inward pit receives the appropriate negative exterior sign.

With \(G=(\mu^2+L_4)^{-1}\), both overlap expressions are correct for their respective oscillator hypotheses. The occupation Hamiltonian consistently uses the hopping-boson overlap.

| Measurement | Outward bump | Inward pit | Corner advance |
|---|---:|---:|---:|
| \(\Delta E_{\rm orb}\) | `0.625` | `0.625` | `0.0` |
| \(\Delta E_W\) | `0.24559106064721803` | `0.7400267129530853` | `0.07255976845428336` |
| \(\Delta E_{\rm rel}\) | `0.054889755696274634` | `0.0561332649034294` | `-0.01227589824577846` |
| \(O_W\) | `0.9756906120155704` | `0.918649629101406` | `0.9242724072345255` |
| \(O_{R,\rm hop}\) | `0.9835304120505867` | `0.9835304120505869` | `0.9835304120505869` |
| \(O_{R,\rm canonical}\) | `0.9941095785546996` | `0.9941095785546996` | `0.9941095785546996` |

The corrected domino has ten external tangential bonds, five initially active. Consequently \(\Delta n_{\rm bad}=10-2(5)=0\). The normal bond contributions cancel. The remaining Wilson and Relay rearrangement energies demonstrate why zero broken-area cost does not imply energetic degeneracy.

The loaded Hamiltonian correctly assigns \(+2\Pi_8\) to thickening and \(-2\Pi_8\) to thinning. Its spectral normalization and orientation multiplicity are consistent with the independent-face approximation.

- Occupation gap `0.9263064319708417`.
- Width susceptibility `0.00692787715556064`.
- COM susceptibility `0.00173196928889016`.
- Cross susceptibility `0.0`.

The factor-four relation and zero cross response follow structurally from the ansatz. The Wilson-dressed Stair bands remain sensitivity estimates. Local gauge-state overlaps and transition-specific helical Wilson dressing remain unmeasured.

### 2.4–2.5 — Infinite-volume polarization and static comparison

The infinite-chain expression

\[
\chi_\phi^{\rm breath}
=\frac{1-e^{-9\kappa}}{\sinh\kappa},
\qquad
\cosh\kappa=1+\mu^2/2
\]

is correct. Both padded solves reproduce `1.2467423372756088`, with spectral-sum discrepancy `2.220446049250313e-16`.

The uniform positive Laplacian establishes the absence of a subgap localized mode. The quoted continuum threshold `0.75` applies to canonical unit-mass dynamics. The original S17 hopping boson instead has threshold \(\mu^2/4=0.140625\). The static susceptibility is compatible with both realizations under the stated field normalization.

The equal-volume excess `0.635230611693278` supports energetic preference for the tested flat configuration. The revised JSON correctly avoids claiming a relaxation trajectory.

**Scope limitation:** No stress-calibrated mechanical width susceptibility, autonomous breathing pole or spontaneous faceting measurement has been established.

## Gate 3 — Defect crystals and vacancy binding

### 3A–3B — Matched charged excesses

The Bloch construction, electric weights, Gaussian SCHA normalization and nonwrapping fourth-order traces remain consistent. Uniform SCHA calibration error is `2.6645352591003757e-15`.

| \(L=6\) pattern | \(U=1+\mathrm{SCHA}\) excess | Truncated one-hop excess |
|---|---:|---:|
| `point_hole` | `0.052224447084899595` | `0.02864130090983874` |
| `hole_1d` | `0.08020644762759144` | `0.04320933224136425` |

Both sizes favor the uniform reference in these diagnostics.

The corrected qualification of the electric derivative cost resolves R1. The omitted negative quartic commutator contribution makes the retained quadratic expression conservative relative to that contribution. The mass-weighted fermion trace and plaquette correction are consistent. Higher-order remainders remain uncontrolled. Some older inline comments at lines 1706–1722 still overstate exactness, although the implemented polynomial and saved scope note are appropriately qualified.

These comparisons supply evidence against the tested frozen patterns. A difference between variational estimates cannot establish a rigorous exclusion. The two remaining all-link lower bounds are still inconclusive.

### 3C — Vacancy geometry

The new axial displacement and corrected antipodal label are geometrically correct. The saved binding energies agree with the prescribed uniform-reference subtraction.

| Minimum-image distance | Binding energy |
|---|---:|
| \(1\) | `-0.3081059360527223` |
| \(\sqrt2\) | `-0.031134048111110424` |
| \(2\), axial | `-0.03523010975268637` |
| \(4\), antipodal | `-0.00042136824813177043` |

All are finite-volume, gauge-omitted diagnostics. The negative values do not establish a mobile bound state or a monotonic infinite-volume interaction.

## Gate 4 — Controls and final disposition

All eight saved controls pass. Lines 1992–2004 now inspect the evaluated frozen shifts, zero-area move and infinite-box agreement. The crystal assertions require positivity rather than exact equality to `0.005`, but the saved magnitudes independently agree with the analytical pair count.

**No remaining blocking physics or mathematical discrepancy was identified within the revised scope.**

Clearance covers the implemented companion calculations, frozen-sector certificates, finite-volume Wilson and Relay overlaps, independent-face occupation approximation, canonical polarization diagnostic, static equal-volume comparison, matched SCHA estimates, truncated one-hop polynomial and gauge-omitted vacancy measurements. It excludes unrestricted thermodynamic stability, interacting mechanical breathing, autonomous roughening, dynamical tilt release and rigorous closure of the final two crystals.

VERDICT: SCOPED CLEAR