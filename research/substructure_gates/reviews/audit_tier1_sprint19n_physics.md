VERDICT: ISSUES FOUND

**Scope:** Blind physics-only audit of the supplied [S19N script](research/substructure_gates/tier1/s19n_ir_torus_scaling_and_lorentzian_fan.py), its [JSON results](research/substructure_gates/tier1/results/s19n_ir_torus_scaling_and_lorentzian_fan.json), and the relevant imported S16N/S18N mathematics. Both S19N files are new, untracked files at HEAD `969d10f56`. This is an analytical audit of the implementation and saved measurements, without rerunning or modifying them.

**The principal defects are a factor-of-two error in the Lorentzian Fan Hessian, a sign discrepancy in the stated second stress realization, and an inconsistent Euclidean conformal control.** The periodic IR calculation retains substantial positive evidence within a narrower scope.

## Major

### 1. G3 — The Lorentzian Fan Hessian is doubled

**S19N lines 1026–1029, 1102–1103.**

The implemented action per cut and side is

\[
S_f=\frac{A_2}{2k}\,2\sin^2\frac{d_f}{2}
=\frac{A_2}{2k}(1-\cos d_f).
\]

At flatness, \(d_f=0\), hence its exact Hessian is

\[
\boxed{H_F=J_f^\dagger
\operatorname{diag}\left(\frac{A_2}{2k}\right)J_f.}
\]

The code instead uses \(A_2/k\). Both sides and all cyclic cuts are already enumerated by [S16N lines 215–230](research/substructure_gates/tier1/s16n_linear_regge_fan_mirror_and_response.py#L215). The original S16N Bloch construction explicitly uses \(A_2/(2k)\) at line 648.

Consequently, the reported Lorentzian dispersion at \(\kappa=+0.5\) actually evaluates the written action at **effective \(\kappa=+1.0\)**. The corresponding negative control evaluates effective \(-1.0\).

The curved vertex calculation uses the action itself and therefore has a different normalization from the dispersion calculation. The claimed common-\(\kappa\) result requires recomputation.

The Regge Hessian \(H_R=(dV_3/ds)^T(dD/du)\) is correct at flatness by Schläfli, with the stated Lorentzian action sign.

### 2. G2 — Realization 2 has the opposite sign from the stated action

**S19N lines 187–216.**

Writing \(N=FG^{-1}F^T\), the correct differential is

\[
d\theta_{pq}=
\frac{dN_{pq}-\frac12N_{pq}
(dN_{pp}/N_{pp}+dN_{qq}/N_{qq})}
{\sqrt{N_{pp}N_{qq}}\sin\theta_{pq}}.
\]

The tensor `term` correctly implements its numerator through \(dG\), and contraction with `T` correctly pulls it back to squared lengths.

However, with \(D_h=2\pi-\sum_\sigma\theta_{\sigma h}\), the stated action gives, on flat geometry,

\[
dI^{(2)}=+\frac1{k^2}
\sum_{\sigma,h}\Phi_hV_h\,d\theta_{\sigma h}.
\]

Line 207 implements the negative of this expression.

The implemented sign is consistent with matching the positive transverse scalar stress of Realization 1 under the usual metric-variation convention. The written action needs its sign reversed, or an explicit opposite source convention must be established.

This discrepancy is invisible to the reported same-realization quadratic exchanges. A mixed \(C_{12}\) measurement would expose the relative sign.

The **flat-orbit Ward identity itself is sound**. Each deficit remains identically zero under sufficiently small flat embedding displacements. Barycentric weighting preserves this argument. The two discretizations are genuinely distinct, although the second is a momentum-normalized curvature improvement rather than an independently dynamical matter species.

### 3. G3 — The Euclidean conformal control evaluates inconsistent geometry

**S19N lines 1196–1216; S16N lines 319–331.**

`mesh.freeze(s_flat_e)` caches exterior simplex quantities at flatness. `actions_and_grad(s_c)` subsequently recomputes only simplices containing vertex zero.

The prescribed conformal wave changes **all** edge lengths, including edges shared with those cached exterior simplices. The resulting action combines deformed interior geometry with stale exterior geometry.

The reported \(S_{\rm tot}=-0.12771877715056995\) therefore does not establish the action of the specified smooth conformal wave.

Moreover, a lower Gram-eigenvalue floor alone supplies neither a bounded integration domain nor a demonstration of reflection positivity. The anchored Gram condition also requires checking reflection invariance under simplex reordering. No reflected measure or positive-kernel calculation is supplied.

The JSON conclusion `SITE_RP_PRESERVED_BUT_GHP_NEGATIVE_CONFORMAL_MODE_INTACT` is unsupported by this control.

### 4. G3 — The graviton and constraint conclusions exceed the measurements

The saved eigenvalues at the nominal null momentum \((0.2,0.2,0,0,0)\) include two negative and three positive small eigenvalues. Their largest magnitude is \(6.047774709705769\times10^{-5}\).

The measured drop factor \(16.002478100526144\) is persuasive evidence for an \(O(k^4)\) residual along that direction. It does not locate five dispersion roots, establish their polarizations, or establish exact unit speed across directions and causal stretches.

Likewise, the curved Weyl calculation gives convincing **bare** quadratic lifting. The lapse ratio is \(4.006963808457674\), and all five eigenvalues approximately quadruple. The spatial curvature assignment is Ricci-free at the prescribed linearized order.

Holding the other edge degrees of freedom fixed leaves the hard-relaxed Schur complement undetermined. Fixed multipliers and broken physical constraints do not follow from this test alone. The JSON's local scope note recognizes this limitation, while its final physics verdict overstates the result.

## Minor

### 5. G2 — The envelope mathematics passes, with an important preparation restriction

**S19N lines 244–430.**

For \(Hu=J\) and \(r_\mu=J_{,\mu}-H_{,\mu}u\), the implemented formulas correctly reproduce

\[
B_{,\mu}=J_{a,\mu}^{T}u_b+
u_a^TJ_{b,\mu}-u_a^TH_{,\mu}u_b,
\]

\[
A_{,\mu\nu}=
2J_{,\mu\nu}^Tu-u^TH_{,\mu\nu}u+
2r_\mu^TH^+r_\nu.
\]

Differentiated flat Ward identities ensure invariance under \(u\rightarrow u+D_0c\). The indirect term, polarization factor, momentum collection and Nyquist merging are correct.

For the specified incoherent equal-weight cosine/sine background, translation invariance eliminates \(A'(0)\) at nonzero momentum and cancels the \(2q_\ell\) background terms. The zero-harmonic second derivative averaging is consequently appropriate for the tested \(N\ge4\) momenta.

The \(\sqrt{\mathrm{bg\_wt}}\) factor is correct **for a probe coupled to the cosine member of that two-channel preparation**.

A physical single-cosine background generally retains the \(2q_\ell\) orbit forcing and couples the two mixed channels. Despite the introductory claim, the script performs its single-cosine calculation only at \(N=2\). There is no corresponding continuum single-cosine comparison.

### 6. G2 — Convergence is promising but incomplete

The saved \(N=32\rightarrow64\) scalar \(q_+\) exponents are internally consistent.

| Quantity | Measured power |
|---|---:|
| \(C_0\) versus \(N\) | 1.9997599347635422 |
| \(\lVert b_{\rm lat}\rVert\) versus \(a\) | 0.9411070866379901 |
| \(\lVert W_{\rm lat}\rVert_2\) versus \(a\) | 1.9761846260741318 |
| \(R_{\rm abs}\) versus \(a\) | 2.0263084142332155 |

These support \(2p-r=+2\) in that channel.

However:

- The scalar \(q_-\) smallest relevant eigenvalue changes from \(+1.1695873835490143\times10^{-5}\) to \(-3.4908616160929204\times10^{-6}\). Its absolute exchange decreases by approximately \(2.04\), versus the expected asymptotic factor of four.
- The hinge \(q_+\) exchange decreases by \(9.186629901923107\), consistent with recovery from a near-singular eigenvalue.
- Step halving covers only scalar \(q_+\) at \(N=64\). It changes \(R_{\rm abs}\) by \(0.03213912124714612\) relatively. The first-derivative step remains unchanged because of the cap at line 245.
- The differentiated Ward residual reaches \(2.727805898165321\times10^{-7}\), despite excellent zeroth-order Ward identities.

The largest eigenvalue scaling alone cannot bound \(W^{-1}\). Universal quadratic suppression across both realizations and channels remains an extrapolation.

## Scope notes

### G1 — Benchmarks

- **Torus:** Correct four-site normalization, Nyquist harmonic treatment, and \(-2b^TW^{-1}b\) factor. The saved \(A_0=-0.06297044738061734\), \(C_0=0.0059901765207321656\), gap \(0.25626507666766235\), five reported \(W\) eigenvalues and correction \(-0.29784782442375884\) are mutually consistent. This is numerical calibration using finite derivatives, without an independent exact Torus calculation in the permitted sources.
- **Packets:** The slab assembly and determinant powers are sound for the sampled cases. Fixed and smeared cases cover \(n=1,2,3\), periodic covers \(n=2\), and the additional width checks cover \(n=2\). The advertised \(n=4\) cases are absent.
- **Residue:** The determinant-cleared Laurent construction, support \([-1,2]\), annular contour subtraction and transfer relation are mathematically appropriate. The lag ratio agrees with \(z_*=0.011774135636268099\) to relative error \(1.2384523478958798\times10^{-6}\). Strong evidence for the isolated contribution, with no independent enumeration of every pole in the annulus.
- **Face:** The stress derivatives and relaxed wall response are consistent. The quoted static and finite-frequency fractions are supported for all four supplied \(c\) values. The S19A parameter conversion cannot be independently validated within the permitted files. Geometry is solved before applying the wall source, so support-matter backreaction remains open.

### G3 — Geometry

The causal counts \(288/576\) are consistent with the skew lattice geometry. For \(ct>\sqrt2\), every interslice edge is timelike since its maximum squared interval is \(1-ct^2/2<0\). Purely spatial faces are positive definite. This gives a stronger geometric justification than the script's explicit three- and five-dimensional scan.

The signed `acos`/`acosh`/`asinh` branches are locally consistent with the Lorentzian Schläfli identity. The saved maximum residual is \(1.592611459377835\times10^{-10}\) over 720 simplices for one random perturbation. The real boost composition preserves the \(SO(2,1)\) quadratic form.

Flat deficit and Fan closure pass. Individual one-sided boosts are not separately reported. The raw Bloch Ward and Hermiticity residuals are small numerical residuals, with Fan Hermiticity reaching \(5.739258137986691\times10^{-8}\).

### G4 — Controls

| Control | Assessment |
|---|---|
| Pin masking | Correct stationary Schur formula and order of limits. Algebraic calibration using the same reduced model. |
| \(ct=1\) singularity | Genuine geometric negative control. |
| \(\kappa=0,-0.5\) | Meaningful inertia comparison, affected by the Fan normalization error. Negative inertia alone does not establish propagating ghosts. |
| Flat stationarity and Torus | Useful calibration, partly duplicating G1. It is not an independent must-fail experiment. |

**Bottom line:** Retain the N=2 calibration, sampled packet and residue results, prescribed Face response, quadrature-background IR evidence, causal geometry, and bare Weyl lifting. Withhold the common-\(\kappa\) Lorentzian spectrum, general continuum EP conclusion, fixed-multiplier conclusion, and bounded site-RP claim pending the identified corrections and tests.