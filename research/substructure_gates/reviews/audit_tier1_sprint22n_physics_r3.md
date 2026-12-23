# S22N — Independent blind physics R3 audit

**Findings: 0 CRITICAL, 0 HIGH, 0 MEDIUM, 3 LOW.**

All three R2 MEDIUM objections are resolved within the revised scope. The remaining findings concern numerical and mathematical qualifications. None overturns the reported physical conclusions.

I inspected exclusively the three authorized files. This was an independent mathematical and saved-results audit without executing the imported dependency chain.

## G2 — Kasner vacuum and tidal decomposition

### R2 G2.1 — Resolved

The corrected transposition `(1, 0, 2)` exchanges axes 2 and 3. The shear functional belongs to precisely the selected odd-doublet subspace (S22N:762–795).

The factor-of-two discrepancy is eliminated.

| Final fractional shear | Full space | Aligned odd doublet |
|---|---:|---:|
| Proper, \(q=\pi\) | 0.9346715915365692 | 0.9346715479440374 |
| Frozen, \(q=\pi\) | 0.8313935376615211 | 0.8313936309162715 |

Both agree within \(10^{-6}\). The revised boundedness thresholds accommodate the corrected normalization (S22N:983–994).

### LOW — Numerical equality at \(q=\pi/2\)

The analytic projector alignment is exact. The saved numerical agreement has a small momentum-dependent qualification.

| Maximum absolute fractional shear discrepancy | Proper | Frozen |
|---|---:|---:|
| \(q=\pi\) | \(4.3593\times10^{-8}\) | \(9.3255\times10^{-8}\) |
| \(q=\pi/2\) | \(2.5502\times10^{-6}\) | \(3.5784\times10^{-6}\) |

The explicit \(10^{-6}\) acceptance check covers only the proper final \(q=\pi\) measurement. The larger discrepancies at half momentum are consistent with the severe conditioning.

Qualify “matching full_46 shear identically” as an analytic symmetry statement, with numerical agreement at the measured precision (S22N:1023–1025, JSON:663–780, 1055–1172).

### R2 G2.2 — Resolved

The frozen crossing-deficit values now agree with the saved measurements.

| Measurement | Frozen |
|---|---:|
| Full operator | 7838.9391840683475 |
| MP50 trajectory | 7839.082120362578 |
| Singlet operator | 7838.925363793493 |

The displayed values `7838.94`, `7839.08` and `7838.93` are correctly rounded.

The \(\delta(XY)\) examples are also correctly distinguished.

- Proper: \(-0.7648646110122435\rightarrow-28.16017420618573\), approximately \(36.82\times\).
- Frozen: \(0.741317321432016\rightarrow66.81737490516934\), approximately \(90.13\times\).

The approximate \(35\times\) statement is now confined to the proper clock.

## G3 — Two-slab stationary blocking

### R2 G3.1 — Resolved

Writing the raw spatial boundary matrix as \(A=Q_{\rm sp}R_{\rm sp}\), the fine extension has boundary restriction

\[
A R_{\rm sp}^{-1}=Q_{\rm sp}.
\]

The harmonic extension uses that same \(Q_{\rm sp}\) directly. Both contractions therefore have identical boundary coordinates, eliminating the previous unitary mismatch (S22N:1196–1216).

### R2 G3.2 and G3.3 — Resolved within the stated representative scope

Both periods contain genuine direct two-slab calculations.

| Measurement | \(N=16\) | \(N=32\) |
|---|---:|---:|
| Unified 7D compatibility | 0.01791676666 | 0.00597376181 |
| Interior 5D projection | 0.00035529534 | 0.00001557244 |
| Boundary-time 2D projection | 0.00718291929 | 0.00181002621 |
| Harmonic spatial-four | 0.01483174680 | 0.00615526226 |
| Matched fine spatial-four | 0.00026031095 | 0.00001871267 |
| Basis-matched difference | 0.01494902684 | 0.00616415861 |

I independently recalculated the three reported refinement factors from the saved measurements.

| Quantity | Reduction factor |
|---|---:|
| Fine obstruction | 13.095222360879573 |
| Interior five-vertex compatibility | 22.81565359201557 |
| Genuine three-leg harmonic contraction | 2.4096043618174807 |

All agree. The revised calculation correctly distinguishes these observables.

The unified and separate orthonormalizations are mathematically appropriate. The complementary singular-value ratios `0.019066825195929994` and `0.019119175542539443` support the explicitly qualified two-point \(q^2\) observation.

### LOW — Representative sensitivity has limited sampling

At \(N=16\), the measured changes in the unified projection are

- Interior-five shift: \(3.2794410914670756\times10^{-13}\).
- Boundary-time shift: \(2.3503565227949034\times10^{-13}\).

These are convincing numerical controls. However, the implementation samples one complex direction in each subspace at norm \(0.25\). It does not establish invariance for arbitrary combinations or amplitudes, and the corresponding \(N=32\) entry is `null` (S22N:1160–1179, JSON:1210–1216, 1239).

The revised principal conclusion explicitly concerns the tested complementary representative \(Lv\), satisfying R2's requested restriction. The introductory description should likewise specify that representative sensitivity was sampled at \(N=16\) only.

## G4 — Canonical ADM and Einstein cubic control

### R2 G4.1 — Resolved

The header correctly identifies the nonzero probes as **off-shell third-leg vertex components**.

For the pivot triad, \(p_3^2=-0.8\), confirming the off-shell designation. The spectral Ward contraction remains at machine precision, with the nonzero \(00\) and mixed-polarization \(13\) components preserved.

### LOW — Symplectic-step terminology

The oscillator matrix at S22N:1363–1370 is symplectic and preserves the positive quadratic energy. Its eigenvalues have unit modulus. For \(k\ne1\), it is generally not unitary in the ordinary Euclidean norm.

The header's “unitary symplectic step” should specify the energy-normalized variables or state that the symplectic step has unit-modulus eigenvalues. The physical TT stability conclusion is unaffected.

## Overall judgment

The corrected shear projector, shared QR basis, direct two-period blocking calculation, nonlinear compatibility projections, refinement distinctions and off-shell interpretation withstand verification.

The remaining LOW qualifications do not invalidate the fixed-pitch obstruction, finite-segment shear result, representative-specific stationary incompatibility or continuum Einstein positive control.

VERDICT: CLEARED