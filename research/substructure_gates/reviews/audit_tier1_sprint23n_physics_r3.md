# S23N — Independent blind R3 physics audit

**Result — cleared, with three LOW reporting findings.** All four R2 findings have received their requested computational corrections. I found no remaining mathematical or algorithmic defect requiring another revision round.

| Severity | Remaining findings |
|---|---:|
| CRITICAL | 0 |
| HIGH | 0 |
| MEDIUM | 0 |
| LOW | 3 |

I inspected only the five authorized files. No Python was executed and no files were modified. Numerical verification consisted of independent arithmetic checks against the saved JSON.

Citations use **P** for S23N Python, **J** for S23N JSON, **D21** and **D22** for the respective dependencies, and **R2** for the prior audit.

## 1. Verification of R2 revisions

### MEDIUM-1 — Resolved

**R2 18–36. P 1140–1156, 1310–1324, 1563–1600, 1637–1644, 1735–1753, 1766. J 675–1003, 1095–1122, 1123–1172, 1334.**

Both GMRES implementations compute explicit relative residuals. The revised `rev_checks` takes separate maxima over `rp`, `rm`, and `r_half_dt` for both discretizations. The acceptance gate requires successful termination and both residuals strictly below \(10^{-10}\).

I independently checked the recorded maxima.

| Preparation | Maximum York relative residual | Maximum shift relative residual |
|---|---:|---:|
| Regular | 1.0623728539335731e-13 | 1.4691677108629557e-11 |
| Reversal and halving, Fourier | 1.0987620068971272e-14 | 3.787540882786644e-12 |
| Reversal and halving, FD2 | 1.0623728539335731e-13 | 6.557517141390023e-12 |
| Perturbed UV | 1.0735485425475209e-13 | 1.4696933469678168e-11 |

All corresponding GMRES statuses are zero. The R2 verification gap is closed.

### LOW-1 — Computational correction resolved

**R2 38–47. P 1232–1237, 1404–1409, 1424–1435. J 696–707, 802–813, 1016–1027.**

The implementation correctly distinguishes

\[
\Delta_{\mathrm{mag}}=|\hat f_f|-|\hat f_i|,
\qquad
|\Delta_{\mathbb C}|=|\hat f_f-\hat f_i|.
\]

The distinction is substantive. For Fourier \(N=16\), the \(K_{03}\) magnitude change is `-0.0004939527339120788`, whereas the magnitude of the complex difference is `0.0023213022724449446`.

All 27 stored amplitude-magnitude changes across the seven regular runs and two controls reproduce exactly from the saved endpoints. A minor wording qualification remains below.

### LOW-2 — Resolved

**R2 49–55. P 1028–1048, 1441–1444, 1556–1558, 1843–1845. J 819–822, 1033–1036, 1090–1092, 1342.**

The two reported averages are correctly distinguished:

\[
\langle E^2\rangle_{\rm coord}
=\frac1{N^2}\sum E_{ij}E^{ij},
\qquad
\langle E^2\rangle_{\rm vol}
=\frac{\sum\sqrt{\det g}\,E_{ij}E^{ij}}
{\sum\sqrt{\det g}}.
\]

The normal-frame qualification is explicit. The volume weighting is correct for the symmetry-reduced spatial integration.

### LOW-3 — Resolved

**R2 57–61. P 1662–1733, 1803–1805. J 1279–1322.**

The three alternating patterns are mutually orthogonal on the even \(12\times12\) grid. Division by 12 gives unit Euclidean norm. Combining each with four coordinate polarizations yields an orthonormal 12-column input basis.

The implementation computes the singular values of the complete \(576\times12\) image matrix.

| Background | New York minimum singular value | Old composed minimum singular value |
|---|---:|---:|
| Flat FD2 | 14.590250444496641 | 0.0 |
| Curved FD2 | 14.590613158224462 | 1.7782793081127028e-17 |

The flat minimum independently follows from \(4/h^2=144/\pi^2\). The curved result establishes injectivity throughout the tested 12-dimensional subspace, including arbitrary linear combinations.

## 2. Independent physics verification

### G1 — Regge projection and relational shape

**P 122–235, 241–415. D21 324–371, 420–439, 468–521, 599–604, 627–633. D22 134–230, 611–684, 687–745, 812–856. J 6–222.**

The actual dependencies resolve the R2 import-scope limitation at the S21N/S22N level.

- S21N's periodic edge ordering, canonicalization, clock-dependent action gradient, complex-step Hessian and slab projection agree with S23N's use.
- S22N's 31-displacement Bloch representation, gauge complement, branch-4 mode extraction, Kasner preparation and singlet propagation agree with the reconstructed operators.
- The doubled spatial Bloch phase, coherent endpoint phase \(e^{4i\omega}\), cubic-source factor \(1/2\), and five-versus-seven-dimensional projections are consistent.

The shared-slope minimization follows by setting \(w=p+2x\) and \(\tau=(2+\kappa)^{-1}\), giving

\[
Q=\sqrt6(\tau w-x),\qquad
\tau_*=\frac{\operatorname{Re}(w^\dagger x)}{w^\dagger w}.
\]

Dividing the minimized joint norm by \(\sqrt2\) correctly bounds the larger individual operator norm from below.

The saved evidence supports the stated clock-only exclusion within the tested model. Earlier transitive dependencies referenced at D21 95–97 remain outside the authorized scope.

### G2 — Gowdy matrix chain

**P 464–625, 643–677, 679–789. J 225–511, 526–650.**

Both link forces satisfy the required variational identity. Periodic summation by parts gives the semidiscrete dissipation law

\[
\dot E=-\frac{\langle\operatorname{tr}(V^2)\rangle}{t}.
\]

The geodesic drift, damping factor, Bessel reconstruction, spatial constraint measurement, curved tangent projection and Gram whitening are mathematically consistent.

The analytic shape-error reduction factors from \(N=32\) to \(256\) are approximately 64.03 and 64.05. The corresponding mixed-wave spatial constraint reductions are approximately 56.81 and 56.85. The broken-clock control retains its large residual.

The curved Nyquist measurements support the explicitly restricted finite-time stability claim.

### G3 — Constraint solution, evolution and observables

**P 828–1207, 1247–1396, 1474–1561, 1602–1646. J 653–1172.**

Independent inspection confirms the corrected FD2 derivative orientation, Ricci and DeTurck contractions, vector York expansion, conformal powers, CMC lapse equation, harmonic shift equation, ADM evolution signs and proper-time transport.

The electric Weyl diagnostic obeys

\[
E_{ij}=R_{ij}+KK_{ij}-K_{im}K^m{}_j,
\qquad \operatorname{tr}E=H.
\]

Across all seven regular rows and both physical controls, the maximum absolute discrepancy between the saved electric trace RMS and Hamiltonian RMS is `2.2659825404947043e-17`.

Further independent checks establish that:

- All 40 saved FD2-versus-Fourier comparison errors reproduce exactly.
- All four final constraint residuals decrease monotonically under refinement in both schemes.
- The volume-weighted Weyl error reduction from FD2 \(N=12\) to \(24\) is approximately 3.863.
- The Kasner RK4 ratio is `16.310369575405716`. Its electric-norm error is `6.501073054887563e-09`.
- Both reversal preparations have zero recorded even \(g_{03}\) and \(E_{03}\) components.
- All saved UV peak and final energy gains reproduce from their recorded norms. The maximum peak gain is `1.160156674358604`.

The finite-grid evidence supports the restricted two-axis benchmark.

## 3. Remaining findings

### LOW-1 — Complex Fourier delta wording

**P 70–71, 1426–1435, 1551, 1842–1843. J 802–813, 1057–1059, 1342.**

The JSON keys correctly identify the **absolute value** of the complex Fourier difference. The prose says “complex Fourier delta,” which can imply preservation of its real and imaginary components.

The saved scalar does not retain that information. Qualify the prose as “magnitude of the complex Fourier difference.” The existing arithmetic is correct.

### LOW-2 — Constraint verification scope is overstated

**P 1573–1600, 1625–1645, 1767–1782, 1847–1849. J 1095–1172, 1342.**

The scope note can be read as claiming verification of all four unprojected constraints across regular, reversal, Courant-halving and UV preparations.

Complete four-constraint convergence evidence is retained for the regular families. The additional preparations retain selected Hamiltonian diagnostics and complete requested GMRES verification.

Narrow the scope sentence to distinguish these two levels of evidence. This does not affect the corrected GMRES gate or demonstrated regular-family convergence.

### LOW-3 — Mixed-wave energy ratio is quoted as a continuum value

**P 814, J 404–420, 462–478, 650.**

The two finest-grid energy ratios are `0.3725944089842298` and `0.3725914058437969`. Both round to `0.37259`.

Under the stated second-order convergence assumption, Richardson extrapolation from \(N=128,256\) gives approximately `0.37260332` and `0.37260333`, respectively.

Label `0.37259` as the finest-grid measurement. The discrepancy is consistent with truncation error and reinforces the agreement between discretizations.

## Final judgment

The R2 MEDIUM finding is fully resolved. All three requested LOW computational corrections are present and mathematically consistent. The newly identified issues concern reporting precision and scope. None changes the demonstrated physics results or crosses the requested revision threshold.

VERDICT: CLEARED