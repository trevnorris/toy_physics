# S23N — Independent blind R1 physics audit

**Result — revisions required.** The principal defect is a reversed first-derivative sign in the FD2 elliptic scalar operator. It affects both initial-data construction and subsequent CMC evolution. The Gowdy variational formulation passes algebraic inspection.

This was a static mathematical audit of the four authorized files only. No Python was executed and no files were changed.

Citations use **P** for the S23N Python file, **J** for its JSON, and **S21** and **S22** for the authorized dependencies. Numbers denote file lines.

## Findings

| Severity | Count |
|---|---:|
| CRITICAL | 0 |
| HIGH | 1 |
| MEDIUM | 5 |
| LOW | 3 |

### HIGH-1 — FD2 scalar Laplacian has the wrong connection-term sign

**P 851–862, 880–884, 936–943, 1025–1034, 1098–1100, 1171–1178. J 745–853.**

The direct FD2 derivative implements
\[
(D_cf)_i=\frac{f_{i+1}-f_{i-1}}{2h}.
\]

However, rolling the identity matrix along **axis 1** at P 861 constructs its negative. Consequently, `Dx2` and `Dy2` have the opposite sign from `dx` and `dy`.

Writing \(V^k=g^{ij}\Gamma^k_{ij}\), the assembled scalar operator therefore approximates
\[
g^{ij}\partial_i\partial_j f+V^k\partial_k f,
\]
whereas the required Laplace–Beltrami operator has **minus** \(V^k\partial_k f\).

The pure second derivatives and mixed derivative retain their correct signs. The lapse Hessian in the evolution uses the correct direct first derivatives, making the elliptic solve internally inconsistent with evolution.

This discrepancy survives formal refinement whenever the connection contraction and scalar gradient couple. The small measured elliptic residuals certify the assembled equation only.

**Required revision:** correct the matrix derivative orientation, verify matrix/direct operator equality on nonconstant scalar fields and curved metrics, and regenerate all affected G3 measurements. The current FD2 universality claim cannot be accepted.

### MEDIUM-1 — The claimed tidal observable already exists in the initial metric

**P 63–66, 953–961, 1036–1040, 1210–1215, 1298–1311, 1423–1425. J 737–740, 854–867, 945.**

The prescribed exponential metric contains
\[
(e^h)_{03}=\tfrac12\epsilon_1\epsilon_2\cos x\cos y+O(\epsilon^4).
\]

Its initial \((1,1)\) Fourier coefficient is already \(\epsilon_1\epsilon_2/8=0.00225\) at leading order, before conformal correction.

Amplitude reversal establishes odd parity. It cannot isolate dynamically generated nonlinear tidal response from this initial contribution. Moreover, \(g_{03}\) is a gauge-dependent spatial metric component. The additional `ric2_mean` measures spatial Ricci squared, not spacetime Kretschmann or an observer-frame tidal tensor.

**Required revision:** identify these as coordinate and spatial-curvature diagnostics. Record the initial cross coefficient and its evolution, or supply an independently defined tidal observable.

### MEDIUM-2 — The reported proper clock lacks shift transport

**P 1194–1206, 1229, 1283–1294. J 681–684, 737–740, 831–853.**

The program integrates \(N(t,x)\) at fixed grid labels. Proper time accumulated along the normal congruence obeys
\[
(\partial_t-\beta^i\partial_i)\tau=N.
\]

A fixed-coordinate observer instead accumulates \(\sqrt{N^2-\gamma_{ij}\beta^i\beta^j}\). Neither definition is generally implemented by the stored `proper_tau_mean`.

**Required revision:** relabel it as a coordinate-grid mean integrated lapse or implement the intended physical clock. The spatial volume diagnostic is correctly defined.

### MEDIUM-3 — The spectral scheme is incompletely de-aliased

**P 61–62, 829–842, 888–933, 1190–1191, 1422. J 945.**

The spectral implementation filters completed evolution right-hand sides. Nonlinear inversions, products, elliptic coefficients and curvature calculations operate on the original grid without padded convolution or equivalent protection. Initial high-frequency coefficients can also remain frozen because only time derivatives are filtered.

At \(N=12\), retaining \(|k|\le4\) additionally permits the quadratic alias \(4+4=8\equiv-4\).

**Required revision:** describe this as filtered Fourier collocation, or implement and verify the claimed de-aliasing. The observed spectral convergence remains useful evidence.

### MEDIUM-4 — Free ADM control demonstrates gauge departure, not blowup

**P 69–70, 1093–1094, 1351–1354, 1393–1398. J 703–708, 894–921.**

The free ADM control intentionally abandons CMCSH gauge. Its final Hamiltonian and momentum residuals are respectively `4.099188949651467e-07` and `1.1380456532607926e-08`, both smaller than the corresponding constrained \(N=12\) values.

The metric remains positive definite, with minimum eigenvalue `0.5481193450665047`.

The control successfully detects departure from CMC and spatial-harmonic gauge. It provides no evidence of free ADM blowup or physical constraint failure.

**Required revision:** narrow the stated MUST-FAIL interpretation accordingly.

### MEDIUM-5 — Checkerboard protection does not extend to the York vector solve

**P 971–1021, 1355–1366, 1393–1398. J 753–758, 809–814, 922–927.**

The scalar checkerboard control correctly distinguishes nullities one and four. However, the York vector operator explicitly composes centered first derivatives through `div_U(L_op_W(...))`.

On a flat even grid, every alternating vector field with both centered derivatives zero lies in this operator's kernel. Mean removal eliminates the constant mode alone. Curvature can lift these additional degeneracies without establishing uniform ellipticity.

The GMRES convergence codes are also discarded for both vector solves. Small recorded momentum residuals support the sampled smooth preparations but do not establish checkerboard safety.

**Required revision:** qualify the checkerboard claim, test the actual York operator on alternating modes, and verify solver convergence and residuals, including perturbed preparations.

### LOW findings

- **LOW-1 — G1 numerical precision wording.** P 16–23, 409–425, 435–443. J 8–45. The numerical rank separation is convincing. The quoted N=32 backward-error range omits the measured `3.226393147940712e-16`. Conditioning explains plausible sensitivity, without independently establishing a specific cross-BLAS discrepancy.
- **LOW-2 — Kasner accuracy is misstated.** P 63, 1266–1271, 1370–1372. J 653–658. The measured RK4 metric errors are `7.710423493012541e-07` and `4.727313784869125e-08`, with ratio `16.310369575405716`. Fourth-order convergence is supported. The docstring's `< 1e-13` claim is incorrect.
- **LOW-3 — UV scope needs explicit qualification.** P 47–49, 667–745, 1313–1349, 1425–1429. J 570–632, 868–893, 945. Chiral Nyquist gains cover \(N=64,128\) only. G3 samples one alternating metric polarization and final-time gain only. Neither experiment establishes general UV stability or long-time boundedness.

## Independent mathematical verification

### S23N-G1 — Projection and relational shape

**Pass within its stated raw-input interpretation.**

The two-slab assembly correctly identifies 30 boundary and 47 interior coordinates, projects out seven displacement directions and solves the 40-dimensional complement. The cubic source uses the appropriate doubled Bloch phase and second-order factor of two. The hook-free construction agrees structurally with the dependency implementations.

**P 111–210. S21 345–372, 468–521, 627–633. S22 134–230, 1058–1115.**

| Period | Fixed residual | Free residual | Five-vertex residual |
|---|---:|---:|---:|
| 16 | 0.017916766658637878 | 0.0003552953376816087 | 0.00035529533768162224 |
| 32 | 0.005973761813199894 | 1.557243741659103e-05 | 1.5572437416649738e-05 |

**J 8–45.** Both spectra resolve numerical rank two. The N=32 condition number `52336.88704816133` and small normwise backward errors are consistent with the measured forward error.

The three orbit reconstructions correctly recover the affine seed \(X=t,\ P=(t+t^{-1})/4\). On \(XY=1\),
\[
\delta(XY)=(X^2+1)\delta\ln P-(X^2-1)\delta\ln X,
\]
which gives precisely
\[
Q=\frac{\sqrt6}{3X^2+1}\delta(XY).
\]

The shift \((\delta\ln X,\delta\ln P)\mapsto(\delta\ln X+s,\delta\ln P+\kappa s)\) cancels identically.

With \(\tau=(2+\kappa)^{-1}\), the joint real least-squares minimization of \(\|\tau(p+2x)-x\|\) is correct. Dividing its concatenated norm by \(\sqrt2\) lower-bounds the **maximum** of the two individual row norms. It does not separately lower-bound each momentum.

The final proper bounds span `4.301901292301405` to `4.600695155462265`, and frozen bounds span `46.237931532054` to `48.025910470231054`.

**P 238–394. S22 611–625, 799–810, 835–852. J 48–212.**

This closes the shared-clock-slope escape for the tested raw perturbation space. A general physical TT instability theorem would require additional evidence.

### S23N-G2 — Gowdy matrix chain

**Pass for the tested reduced Einstein sector.**

Let \(M_i=G_i^{-1}G_{i+1}\) and \(V_i=G_i^{-1}\dot G_i\). Then
\[
\dot M_i=-V_iM_i+M_iV_{i+1}.
\]
Cyclicity of the trace gives
\[
\frac12\dot U_i
=\frac{\operatorname{tr}[(M_i-M_i^{-1})(V_{i+1}-V_i)]}{2a^2}.
\]

Since \(V_i\) is traceless, the implemented force
\[
F_i=\frac{\operatorname{tf}(M_i-M_i^{-1})}{2a}
\]
is exactly variational. It is self-adjoint relative to both endpoint metrics. The logarithmic link satisfies the corresponding identity by differentiating \(\operatorname{tr}(\log M_i)^2\).

For either force,
\[
\dot V_i=\frac{F_i-F_{i-1}}a-\frac{V_i}{t}.
\]
Periodic summation cancels the link work exactly, yielding
\[
\boxed{\dot E=-\frac{\langle\operatorname{tr}V_i^2\rangle}{t}\le0}.
\]

This is an exact **semidiscrete** law. The splitting and trapezoidal diagnostics retain finite time-discretization errors.

**P 509–545, 567–596. J 369–484.**

The singlet Bessel equation, initial coefficients, reconstructed clock and five-dimensional orthonormal polarization basis are consistent. Both schemes exhibit second-order analytic convergence. The noncommuting mixed-wave constraint decreases toward zero without being overwritten. Mutual log-metric, velocity and clock differences approach fourfold reduction per halving.

**P 452–469, 547–565, 619–643. J 225–511.**

The broken-clock residual stalls at `0.03560647351211418` for \(N=256\). The linear CFL=1.01 control reaches `6835878914215246.0`. The ten-dimensional whitened tangent Gram construction is appropriate for the selected Nyquist data. Recorded peak gains remain below 1.04.

**P 645–745. J 526–632.**

### S23N-G3 — Continuum equations and numerical evidence

The continuum tensor algebra is consistent, subject to HIGH-1 and the discretization findings above.

| Equation or operator | Audit | Citation |
|---|---|---|
| Christoffel symbols, inverse derivative, Ricci contractions | Correct signs and indices | P 888–919 |
| DeTurck subtraction \(R_{ij}-\nabla_{(i}W_{j)}\) | Correct reference derivative and principal part | P 921–933, 1243–1264 |
| York trace removal and conformal Killing operator | Correct \(1/4\) and \(1/2\) factors | P 964–989 |
| Lichnerowicz equation | Correct powers and Newton derivative | P 1023–1040 |
| Hamiltonian and momentum constraints | Correct contractions | P 1044–1064 |
| CMC lapse | Correct continuum RHS \(1/t^2\), defective FD2 scalar implementation | P 1095–1104 |
| Spatial-harmonic shift | Correct continuum vector Laplacian, Ricci and connection-difference signs | P 1105–1158 |
| ADM evolution and Lie derivatives | Correct signs and index placement | P 1160–1192 |

In particular, the implemented conformal powers give
\[
-6\widetilde\Delta\psi+\widetilde R\psi
-|\widetilde U|^2\psi^{-5}+\tfrac34K^2\psi^3=0.
\]

The shift equation agrees with differentiating \(W^k=0\) using the vacuum momentum and CMC conditions. Its mean-mode treatment should remain restricted to compatible symmetric preparations.

The saved DeTurck comparison error is `2.6720500811983072e-12`. Both schemes show monotonically decreasing **final** \(H,M,K+1/t,W\) residuals. Reversal produces zero recorded even component, and Courant halving changes the cross coefficient by less than \(3\times10^{-10}\). The forward-gradient UV norm correctly detects alternating modes.

**J 653–744, 745–893.** These are encouraging measurements. HIGH-1 prevents interpreting them as verified convergence of two correct implementations of the same CMCSH equations.

## Scope judgment

The ledgers correctly disclose zero additional fitting parameters, the built-in Einstein targets and the nonlocal elliptic CMCSH solves. **P 790–805, 1411–1429. J 633–650, 928–945.**

G1's restricted clock conclusion and G2's reduced-sector benchmark are supported. G3 requires correction and renewed numerical evidence. Its present scope note overstates tidal identification, spectral de-aliasing, clock interpretation and UV coverage.

VERDICT: REVISIONS REQUIRED