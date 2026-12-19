# Overall — PHYSICS BUG FOUND

| Revision | Verdict |
|---|---|
| S3A-r2 | **PHYSICS BUG FOUND** |
| S3B-r3 | **PHYSICS BUG FOUND** |
| S3C-r2 | **PHYSICS BUG FOUND** |

### S3A-r2 — PHYSICS BUG FOUND

- **DFGK correction passes.** \(V=r^2-r'-q=S^2-S'-2A''\) is correct. Since \(A''\leq0\), the factorization establishes nonnegativity. Maximum identity discrepancy is \(2.22\times10^{-16}\). The wrong-sign control fails correctly.
- **Resonance interpretation is plausible.** \(m_0^2\) changes from 0.01763256 to 0.01725975 across \(W=18\to40\), retaining 92.17% core probability. The gapless asymptotic continuum excludes the previous discrete-bound-state interpretation.
- **Remaining WKB bug** (lines 248–264). The stated integral and turning-point formula are mathematically correct for a single exponential tail. The implementation takes independent minima of \(V_{\rm tail}\) and \(k\). For asymmetric tails, compute \(S_L,S_R\) separately, including the asymptotic warp offsets. Escape is dominated by the **smaller action**, whereas selecting \(k_{\min}\) favors larger action. The reported \(w_{\rm turn}=5755.0,\ S=562.52,\ \log_{10}\) suppression \(=-488.6\) therefore does not establish the physical decay suppression.
- Widened spin scan passes within its sampled domain. All 73 valid shots have positive mismatch, 0.118453–0.24889. No closure observed.

### S3B-r3 — PHYSICS BUG FOUND

- The palindrome, staple signs, flux insertion geometry and helicity normalization are correct. The six flux kernels commute because each changes only its own plaquette orientation.
- **Strict detailed balance still fails** (line 70). Acceptance uses \(\exp[-\min(\Delta S,50)]\). For \(\Delta S>50\), this violates the exact forward/reverse probability ratio. A cold \(6^4\times14\) slab flux insertion costs approximately 345. The numerical bias is negligible here, but the exact-reversibility claim is false. Remove the cap.
- Hot/cold agreement passes the stated tests. Plaquette difference \(0.00008\), helicity difference \(0.01385\), both \(Q_{\max}=0\), consistent unsubtracted estimates. Padding ratios 0.9996 and 1.4284 support localized helicity. Zero accepted thermalization flux moves in both slab runs leaves sector mixing un demonstrated. When flux proposals all reject, the forward and backward overrelaxations cancel exactly.
- **Dispersion remains problematic.** The periodic cosh benchmark is correct, but padded \(L=6\) gives \(0.44852\pm0.09548\) against 0.84730, a \(4.18\sigma\) discrepancy using the reported conditional jackknife errors. Fixed-\(v_1\) errors omit eigenvector-selection uncertainty.
- Wetting verdict **WETTING_UNRESOLVED** is correct. Both 1D starts reach 8.4363 under the fitted local free-energy approximation. Live widths 10.6508 and 8.257 remain separated, with wide-start residual 0.9307.

### S3C-r2 — PHYSICS BUG FOUND

- The nested two-parameter root solve is correct. All three AP5 spline coexistence residuals are below \(5\times10^{-16}\). However, the 41-point \(\Delta\phi=0.25\) spline has no refinement or direct off-grid spectral verification. Machine-precision coexistence applies only to that interpolant.
- Zero-tilt plateau passes at \(c_2=0.25\) with four consecutive sites and slope ratio 0.0399. Both larger stiffnesses fail.
- **The common-ensemble phase conclusion remains unsupported.** Lines 384–396 evaluate eight-twist energies at AP5 extrema without re-minimizing. Near coexistence, \(\Delta_M\) reverses sign from \(+0.0008213000\) to \(-0.0014200805\), with \(V_L-V_R=1.05183\times10^{-5}\). The AP5 plateau and eight-twist EM contrast have not been established in the same equilibrium preparation.
- EM signs, normalization and Ward controls pass. Pure gauge gives \(-2.1973\times10^{-13}\), broken diamagnetism gives \(-0.00867237\). The 32-twist bosonic averages are positive at L and M. R was never tested.

**Bottom line:** The no-tachyon result, localized helicity evidence, unresolved live wetting verdict and Ward controls survive. The two-sided tunneling estimate, strict detailed balance and common-ensemble equilibrium claim still require correction.