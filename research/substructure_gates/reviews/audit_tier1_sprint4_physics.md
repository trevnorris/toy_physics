# Overall verdict — PHYSICS BUG FOUND

| Sprint | Verdict | Decisive finding |
|---|---|---|
| S4A | **PHYSICS BUG FOUND** | Incorrect chirality structure in the inter-face Dirac mixing test. |
| S4B | **PHYSICS SCOPED CLEAR** | Reversible sweep and ordered EM normalization are sound. Thresholds and wetting interpretations require narrower scope. |
| S4C | **PHYSICS BUG FOUND** | Exact microscopic induced-gravity claim is unjustified, and the Einstein-frame vacuum cancellation calculation uses unshifted extrema. |

## S4A — PHYSICS BUG FOUND

**Genuine physics bug — lines 286–298.** For scalar flavor mixing, the fixed-chirality operator must be

\[
H_\chi=
\begin{pmatrix}
\chi D_w+W_+ & M_{\rm mix}\\
M_{\rm mix}&\chi D_w+W_-
\end{pmatrix}.
\]

The implemented block reverses the derivative sign on the second flavor. This places both physical wall modes in the right null space of the combined operator. The physical first-order Dirac overlap instead connects a right singular vector of one flavor to a left singular vector of the other.

Consequently, the reported suppression factors **0.0019751647972185904** and **0.00016688120330960121** do not establish inter-face Dirac mass protection. Furthermore, only one mixed width per model was tested.

**Checks that pass**

- Both trace normalizations are correct. The momentum-space fermion weights sum to \(-2\). The Voronoi coefficients \(-f_{\rm ch}/4\) per chiral branch and \(-(1-f_{\rm ch})/2\) for the bulk trace are correct.
- The 16-corner multiplicities, alternating chirality signs, unmixed SVD blocks, and \(+1,-1\) index changes are correct for the tested masses.
- Open-boundary compensators and periodic seam modes are supported by the saved localization weights.
- The universal P59A mass floor and light R1 modes are supported.

**Scope.** The 0/144 result is a legitimate finite-grid null result at fixed \(g_{\rm odd}=0\). Its description as a proven commuting obstruction is excessive. The scan uses \(\Delta\phi=0.1\) and establishes no general impossibility theorem. The final verdict also omits the obstruction and mixing results from its acceptance condition.

## S4B — PHYSICS SCOPED CLEAR

**Detailed balance passes.** At fixed \(\beta(w)\) on the even periodic lattices used, the backward passes are adjoints of the forward passes. The six flux kernels commute because each changes only its targeted plaquette orientation. The intervening Metropolis passes eliminate systematic overrelaxation cancellation within and between sweeps.

The numerical verification is weaker than advertised. `U_b` and `p_b` are unused. Movement relative to the initial configuration does not independently demonstrate non-cancellation.

**Ordered EM passes.** The Peierls signs, bosonic divided difference, spin reduction, fermion trace weight, \(\sqrt2\) cosine normalization and lattice-sine conversion are correct. The fermion curvature uses a central difference with \(h=10^{-3}\), so numerical exactness remains unverified.

**Thresholds require qualification.** The first passing sampled points are 180 ordered and 420 disordered. These are operational finite-volume cuts. Ordered \(N=120\) already has \(Z_{\rm flux}=2.8703\pm0.0431\) and fails the monopole cut. Forty thermalization and 48 measurement sweeps cannot establish critical thresholds.

The S3C disordered couplings are finite-wave measurements at \(c_{\rm sat}=20.8039\). The \(q\to0\) comment is incorrect, and their reuse at \(48.05422\) is a fixed surrogate.

**Wetting verdict passes.** The saved `PARTIAL_WETTING_LOCK_CONVERGENCE` is honest. The final separations are 3.7218 and 6.6468 pitches. Peierls pinning is plausible but unproven. The disordered no-gauge control ends at 8.779, failing the intended strong-wetting control. The script header's convergence claims contradict the outputs.

## S4C — PHYSICS BUG FOUND

**Induced gravity.** The \(2/3\) and \(1/3\) coefficients are correct for minimally coupled continuum Laplace-type fields with the stated Einstein normalization. The Jordan-to-Einstein exponents and \(4/3\) kinetic coefficient also pass.

However, inserting flat-space lattice dispersions containing the squared Wilson Laplacian into the continuum heat-kernel expression does not derive the exact lattice curvature response. The \(K_{3/2}\) check verifies the continuum integral only. The resulting \(F(\phi)\) is a defensible surrogate.

**Vacuum cancellation — lines 388–396.** The reported `C_cancel_exact_equal_U_E = 0.0060097` equates energies at the original Jordan-frame extrema. Einstein-frame extrema generally shift because

\[
U_E'=\hat F^{-5/3}
\left[V'-\frac53(V+C)\frac{F'}F\right].
\]

Thus this is a fixed-field cancellation estimate. The subsequent reshaped ceiling scan correctly re-minimizes.

**Shooting and stability pass within scope.** The endpoint expansion, shooting signs, tension identity and corrected DFGK factorization are sound. The \(N_g=4\) closures are supported for the assumed Wilson vacuum zero, fixed Gaussian coupling and additive independent gauge sectors. All saved closed branches have positive finite-box DFGK eigenvalues. The gauge free-energy spline comes from finite-statistics \(4^5\) thermodynamic integration. Its systematic uncertainty is unquantified.

**All four S3C closures pass.** The HF derivative

\[
Q_F'=\alpha_f(H_p+H_p^\dagger)+2y_f^2\phi I
\]

is exact. Maximum saved stationarity residual is \(7.806255641895632\times10^{-18}\), with positive finite-difference curvatures throughout. The rounded saved field coordinates cannot reproduce that precision directly.

**Additional corrections**

- The saved near-central \(F_{\rm ind,1}=0.0096462\) contradicts the stated approximate scale \(0.06\).
- The shooting grid spans **2–1500**, despite the comment claiming 1–2000.
- The unboosted hierarchy exclusion is untested.
- The final S4C acceptance condition ignores `any_gauge_closed` and DFGK stability, although both succeed in the saved results.

**Audit scope.** Independent read-only examination of the six supplied artifacts and their directly invoked physics routines. No simulations replayed or files modified. Workspace HEAD `a295f9dc1`; all six audited artifacts are untracked.