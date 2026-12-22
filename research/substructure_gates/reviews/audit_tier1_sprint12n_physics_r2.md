# Sprint 12N — Round 2 blind physics audit

**Both Round 1 numerical defects are fixed.** I found no physics or mathematical regression across Gates 1–3.

## 1. Gate 2C — Normalization verified

The corrected real-cosine coefficients are consistent with second-order perturbation theory.

- **Boson:** \(8(1/4)(1/2)=1\).
- **Fermion:** \(2(2)(1/2)=2\), with \(\operatorname{Tr}_4[P_+(k')P_-(k)]=1-u'\cdot u\).
- **Broken control:** coefficient 1, with the corrected squared-mismatch weight.

The direct eight-site AP-box verification reports the following absolute errors.

| Sector | Absolute error | Required |
|---|---:|---:|
| Boson | 1.4462950986577489e−10 | <1e−8 |
| Fermion | 5.033137063457363e−10 | <1e−8 |

All ten entries at \(q=\pi/64\) agree exactly with Round 1 at its reported precision.

| Quantity | D=4 | D=5 |
|---|---:|---:|
| \(H_{pp,B}\) | 2.07397422e−7 | 4.93256562e−8 |
| \(H_{pp,F}\) | 1.05697005e−7 | 2.60878230e−8 |
| Total | 3.13094427e−7 | 7.54134792e−8 |
| Total divided by \(q^2\) | 0.000129937809 | 0.0000312974663 |
| Broken control | 0.161942549 | 0.143158080 |

The symmetric \(O(q^2)\) response and finite broken-control limit survive.

## 2. Gate 2B — Spatial momentum verified

The corrected D=5 control uses \(q_x=2\pi/4=\pi/2\), retaining \(q_t=\pi/3\) for temporal tests.

The saved longitudinal stiffness is **−0.008273528632850781**, exactly matching the archived Wilson_Direct analytic result.

## 3. Regression and qualification checks

| Gate | Finding |
|---|---|
| 1A–1D | Heat-kernel, matched-PV, Wilson transfer, stress, threading, tilt and corner-cancellation results remain consistent. |
| 2A | Mehler normalization and row-permuted QR determinant factorization are correct. |
| 2B | Amplitude 0.06, grid artifact and periodic/AP qualifications are present. Mehler polarization splitting and finite-slice chart residuals survive. |
| 3A | Component cutoffs correctly read `K_max_18` and `K_max_11`. Four-mass PV sign and moment cancellations are correct. |
| 3B | Signed half-copy Hessian normalization is correct. The explicit sign distinction from Gate 2C is present. |

The seven shared S11N three-mass temporal and spatial totals agree within 1.3877787807814457e−17 and 6.661338147750939e−16 respectively. The six shared linear-lapse totals agree within 1.926583892419842e−14.

The continuum component splits remain truncated. The three-harmonic mesh experiment remains finite-momentum evidence. Gate 2C's direct FD verification covers D=4 at one transverse momentum.

## 4. Numerical verification boundary

I reproduced **all 23 lines of guarded run 9 stdout byte-for-byte** from the saved JSON using the script's formatting expressions. All 3,956 bytes matched. Run 9 exited successfully with empty stderr. Relative to run 8, only the two corrected physics lines and elapsed time changed.

Automatic approval rejected the separate guarded numerical check and report-file write with `approval request failed`. Consequently, independent recomputation of every unprinted numerical value remains unverified. No files were changed or committed.

**Scope of clearance:** The current Sprint 12N working-tree implementation, its saved measurements, archived numerical comparisons, analytic identities and run 9 printed results, subject to the qualifications above.

PHYSICS SCOPED CLEAR