# Independent physics audit — Sprint 16A

**Two substantive mathematical issues require revision.** The delocalized hole Hamiltonians contain an incorrect boundary energy, and the SCHA implementation does not support its unrestricted variational upper-bound claim. The remaining calculations are largely sound within their stated approximations.

I reviewed the [script](research/substructure_gates/tier1/s16a_pair_mobile_film_and_budget_screen.py) and [JSON artifact](research/substructure_gates/tier1/results/s16a_pair_mobile_film_and_budget_screen.json) read-only, using analytical reconstruction and consistency checks. I did not rerun the numerical jobs.

## 1. Required corrections

### High — Gate 3C has an incorrect opposite-sign boundary energy

[Script lines 1166–1177 and 1191–1202](research/substructure_gates/tier1/s16a_pair_mobile_film_and_budget_screen.py#L1166)

Write \(t=K+\delta/8=9/32\). For a hole at the far face with the opposite exterior sign, the two affected normal bonds change as follows.

| Contribution | Energy change |
|---|---:|
| Interior \(AA\rightarrow A+\) | \(+t\) |
| Exterior \(A-\rightarrow +-\) | \(K+\nu-t\) |
| **Total** | **\(K+\nu=1.25\)** |

Both delocalized routines instead use \(t+\nu=1.28125\). This overcounts the broken-bond energy by \(1/32\). The embedded ED Hamiltonian implements the correct accounting.

Replace the mismatched-face contribution with `K_v + nu_v` in both routines and regenerate the affected transmission and shortfall tables.

### High — Gate 1D's arbitrary-profile SCHA upper-bound claim fails

[Script lines 211–271](research/substructure_gates/tier1/s16a_pair_mobile_film_and_budget_screen.py#L211)

The harmonic derivation is correct. The numerical treatment of collapsed stiffnesses is not generally variational.

An analytical counterexample is \(L=4,\ s=(0,10^{-8},0)\). The initial variances drive both stiffnesses below the cutoff. Once the tangential stiffness vanishes, the code discards its zero modes, obtains zero tangential variance, and restores \(c_t=1\). The mixed stiffness remains zero. This produces a two-cycle.

At iteration 200 the returned electric energy is zero while the magnetic term uses the restored stiffness, yielding \(-3.072\times10^{-6}\) for the whole transverse box. Yet the electric gap is at least \(0.00625\), and the magnetic perturbation norm is at most \(6.144\times10^{-6}\). The vacuum expectation of that perturbation vanishes, giving the rigorous lower bound

\[
E_0\geq-\frac{\|V\|^2}{0.00625-\|V\|}
>-6.1\times10^{-9}.
\]

The returned result therefore lies below the exact ground energy.

This does **not** invalidate the reported converged sharp-film diagnostic. It invalidates the unrestricted arbitrary-profile claim. Collapsed modes need physically consistent treatment, and unconverged iterates must be excluded from the variational results.

### Medium — Gate 3C overstates the exactness of the two-hole calculation

The coherent source is correct,

\[
V_{\rm tot}(q)=V_{\rm norm}-\sqrt2\,u\,c_q I_D,
\qquad
\left\langle\|V_{\rm tot}\|_F^2\right\rangle=(4D-1)u^2
\]

per sign species. The relative sign and the normal-bond \(1/\sqrt2\) normalization check out.

However, the denominator uses a free two-particle resolvent. It permits coincident holes and omits the same-sign nearest-neighbor attraction \(-2t=-9/16\). Both effects enter the actual Pair-model \(O(u^2)\) coefficient. The calculation is exact for the independent-hole approximation only.

The one-hole contact omission likewise does not automatically establish an upper bound on the **second difference** \(C_h\). The \(0.875\) face-barrier prescription is an assumption. The measured bulk two-hole defect energy also demonstrates nonadditivity.

## 2. Findings by gate

| Gate | Assessment |
|---|---|
| **1A — Depth** | The rational shell solve, rounded rational trial, matching moments, path-exclusion arithmetic, Q3 enumeration and fixed-trial slope argument are consistent. Shifted exclusions remain conditional on the assumed coexistence envelope. |
| **1B — Budget** | Stress-budget algebra and load-interval controls check out. The \(u=0.014\) illustrative corridor is \([0.27485525725952004,0.31807085163710885]\). |
| **1C — Cluster** | Correct multinomial weighting, exchange coefficients \(9,-8\), cluster sharing, integer Bareiss elimination and positive-pivot test. The \(0.215627\) and \(0.221708\) certificates apply to the specified orbital operator. |
| **1D — Profile** | Correct sharp-film subtraction, polarization decomposition and reported curvature signs. The exterior-padding invariance follows algebraically once the exterior zero layer is present. SCHA qualification above applies. |
| **1E — Film** | Transfer, curl, Clifford, projector and seam controls are internally consistent. The four nonuniform examples provide numerical reflection-positivity checks. |
| **2 — Softening** | Correct product-state swap, broken-bond and pair-flip factors. The sampled barrier and optimized sharp endpoints support the restricted screen. The composite floor qualification is honest. |
| **3A — Wilson defects** | Correct four-component normalization, antiperiodic wraps, activation weights and bulk subtraction. The recorded excesses are \(0.8456931560422163\) and \(1.5113745301611345\). |
| **3B — Mobile ED** | Correct full \(3^N\) basis, frozen-neighbor diagonal terms, swaps, pair flips and reference subtraction. Exact Hilbert-space coverage with numerical eigenvalue precision. |
| **4 — Controls** | The recorded controls behave as intended, but they do not detect the two substantive errors above. |

## 3. Specific scope and numerical qualifications

**SCHA normalization.** Each physical oscillator contributes \(\omega/4\) to the electric expectation. Two transverse polarizations give \(\omega/2\), and the remaining longitudinal block gives \(\omega/4\). The \(2/3\) and \(1/3\) plaquette weights are correct. A consistent Gaussian energy can bound the compact ground energy from above through periodic wrapping of the trial probability density and the kinetic-energy Cauchy–Schwarz inequality. Subtracting two upper bounds does not provide a one-sided surface-tension bound.

**Gate 2.** The effective mass \(1+1.5s-3s\) and normal hopping are correct. The \(D=8\) near-zero magnitude is \(0.0012960607899978839\), with first bulk level \(0.5647406914623964\). The spectrum supports asymptotic \(2^{-D}\) splitting. Localization and chirality are not independently measured. The advertised one-kink roughening estimate and separate bulk-barrier calculation are absent from Gate 2's implementation and JSON. The one-layer swap energy stays constant, and the pair-flip term lowers the energy.

**Numerical precision.** Several large-\(D\) ED differences are at floating-point noise level. The nominally zero control itself gives \(7.381486724176848\times10^{-15}\). The Wilson-barrier two-hole \(D=10\) differences even change sign between the two positive \(u\) values despite exact \(u^2\) scaling in this approximation. These entries require unresolved-precision qualifications. The reported shortfalls should be recomputed after correcting the boundary term.

**Literal bounds.** The docstring rounds certified upper bounds downward. Retain `5.996250` and `4.564161`, or use outward rounding. The same issue applies to the stated \(H=8\) budget caps.

**VERDICT: REVISE — Gates 1A–1C, 1E, 3A and the embedded-column Hamiltonian are scoped clear. Correct Gate 3C's boundary energy, repair the arbitrary-profile SCHA variational failure, and qualify the independent-hole approximation, unresolved numerical differences and unsupported Gate 2 claims before clearing the complete artifact.**