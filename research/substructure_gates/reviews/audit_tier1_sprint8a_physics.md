# PHYSICS BLOCKED

The Einstein equations and pure-gauge bounds are substantially sound. **The claimed equilibrium binding budget and joint Voronoi upper bounds are not established.** Four substantive corrections are required before clearance.

Audited the [script](research/substructure_gates/tier1/s8a_orbital_binding_gravity_budget.py) and [saved JSON](research/substructure_gates/results/s8a_orbital_binding_gravity_budget.json) at workspace HEAD `d2e93ec2b`. Both files are uncommitted. Automatic approval rejected the independent guarded numerical launches, so this audit uses analytical derivations, source inspection and arithmetic checks of the saved measurements. I cannot certify an independent numerical reproduction of the mesh or pump.

## 1. Einstein shoot — equations correct, accuracy claim fails

Lines 127–227 implement the correct symmetric flat-sliced equations. With \(Q=2W\),

\[
T=2I_\infty,\quad M=\frac{T^2}{6J},\quad
H_{\rm grad}=\frac{2}{T}\int |w|Q\,dw,
\]

which give exactly \(M=(R/3)\int |w|Q\,dw\). The positive-potential floor and \(RD^2u/6\) follow correctly.

I checked **all 15 converged shoots**.

| Shoot | Count | Saved first-moment relative error |
|---|---:|---:|
| Clock_Wall | 1 | \(1.034917586269089\times10^{-10}\) |
| Binding | 14 | \(1.883047338655541\times10^{-8}\) to \(2.382350425927747\times10^{-8}\) |

**Defect 1.** The cumulative Simpson coefficients are correct, but \(x=\pi/2-t\) gives \(W\sim cx^2\), \(dw/dt\sim C/x\), and \(w\sim-C\log x\). Setting the final distance derivative to zero contaminates the penultimate Simpson node. The direct moment has an endpoint \(x\log x\) singularity.

The leading relative discrepancy is

\[
\epsilon \sim \frac{8\log 2\,K_{\rm end}h^2}{9TH_{\rm grad}}.
\]

This independently predicts \(1.0349503889260005\times10^{-10}\) for Clock_Wall and accounts for all 14 binding residuals. The advertised \(10^{-12}\) accuracy fails. Regularize the endpoint and demonstrate refinement. The discrepancy is too small to explain the gravity-budget shortfall.

## 2. Gate 1 — baseline substantially supported

- Clock_Wall gives \(R=460.0373220589919\), \(D=11.763538453972476\), \(M=115328045.91478221\).
- The classical vacuum inequalities have the correct signs and normalization. The lower bounds are \(4.530548569039227\) and \(2.2230279949467047\) at \(P=512,2048\). The upper bound is \(-6.84416883739685\) at \(8192\).
- The discrete gradient and Hessian differentiate the stated energy correctly. All three autonomous starts recover \(D\simeq10.664187245405\). The four pinned widths have positive minimum Hessian eigenvalues. These establish local minima, without proving global uniqueness.
- The Hadamard argument is valid using spin-block RMS norms and AM–GM. The actual maximum bound is **3.1328926727990627**, not the comment’s 3.65. The inverted-arc determinant and gauge floors are \(1.2288583206102874\) and \(9.804941614512197\), yielding \(M\ge47077.54638985593\) under the stated potential assumptions.
- The Cayley polynomial and orientation convention are consistent. Saved windings are \((-1,+1,0,0,0,0)\), including the \(-0.65\) and positive-mass controls.

## 3. Gate 2 — equilibrium interpretation blocked

The three-color update is valid across periodic wraps. Each color kernel satisfies detailed balance. Their deterministic composition preserves the target measure, although an entire sweep need not be reversible.

The staples, Metropolis sign, and \(f_g=-10\int\langle\cos\Phi\rangle\,db\) are correct. Both TI arrays reproduce their trapezoidal sums within \(4.440892098500626\times10^{-16}\). The 10-orientation Hölder construction and \(973/243\) tree-Jensen coefficient are valid. Every saved TI value satisfies those loose bounds.

**Defect 2. The hysteresis curves do not bracket equilibrium.** Positive U(1) character coefficients imply

\[
Z_g\ge I_0(b)^{10V},\qquad f_g\le-10\log I_0(b).
\]

Already at \(b=0.15\), truncating the positive Bessel series gives \(f_g\le-0.056171095602331945\). Both saved endpoints, \(-0.0561153274987116\) and \(-0.05553343862699576\), exceed this upper bound. This is compatible with sampling error but decisively invalidates a rigorous bracket. The \(0.23134666953241378\) maximum hysteresis gap and finite volume also preclude an established first-order transition at \(0.65\).

**Defect 3. The binding shoots use a factorized surrogate.** The correct phase-quenched homogeneous potential contains

\[
f_g-\frac1V\log\left\langle|\det H(z,U)|\right\rangle_g .
\]

Lines 768–805 substitute the flat \(8^5\) determinant into the \(3^5\) pure-gauge TI. The two live endpoint configurations do not validate that replacement. At \(c_0=5\), the Haar determinant differs from the flat result by approximately \(0.0764\), exceeding both tuned core targets. Additionally, the reported coexistence roots omit the \(2J\) core–exterior bias.

The four-component momentum determinant formula is correct, with saved matrix mismatch \(1.7763568394002505\times10^{-15}\). Cubic \(c_0=4.15\) gives row bound \(4.714074670600796\) and flat action \(-0.07528441299174299\), while Voronoi gives \(+1.6897960356234678\).

All five flat-top failures are genuine for the surrogate because the saved \(U_{\min}<-J\). Twelve of fourteen converged binding shoots satisfy \(R\ge400\). The smallest qualifying \(M\) is \(7612.236637606165\). The neutral conversions are correct **conditional on** \(M_{\rm avail}=Nr_{\rm sub}^3/(64\pi^2)\). For \(N=31,r_{\rm sub}=50\), this supplies only \(6134.68104084467\).

## 4. Gate 3 — pure-gauge bounds valid, joint upper bound invalid

| Mesh | Links | Triangles | Covered sites | Fundamental / transverse rank |
|---|---:|---:|---:|---:|
| FULL | 5,293 | 38,136 | 144 | 5,150 / 5,145 |
| z14 | 1,008 | 527 | 144 | 865 / 860 |
| z10 | 720 | 148 | 135 | 577 / 572 |

The lifted closure condition, greedy GF(2) independence argument and Hölder signs are correct. The z10 budget sums to \(135B\), giving \(0.9375B\) per mesh site. Equal nominal budgets therefore have unequal total coupling.

**Defect 4.** Lines 464–475 add the flat determinant to the tree-Jensen gauge upper bound without establishing a determinant upper bound over the restricted gauge ensemble. Consequently, `joint_core_hi_with_det` is uncertified on all three meshes. The Hadamard-based joint lower bounds survive. The scan also does not determine exact Voronoi coexistence couplings or binding gravity floors.

**Required rerun:** regularize the shoot endpoint, establish equilibrium TI with propagated uncertainty, evaluate the joint determinant contribution, and replace or withdraw the unsupported joint upper bounds. The saved results support a conditional gravity-budget warning, without establishing a physical exclusion of binding exchange.

PHYSICS BLOCKED