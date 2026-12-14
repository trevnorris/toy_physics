# Probe 50 — Blind R2 audit

## 1. Verdict — NOT CLEAR

The pinned `probe50_v2` artifacts establish a reproducible, positive, two-momentum Euclidean TT response on the specified finite RGG ensemble. **The critical R1 flat-operator mismatch is closed.** However, the claimed exact second-order geodesic Dirac implementation fails two independent checks. The crystal omits a contribution to its quadratic response, and the RGG endpoint quadrature introduces errors below the claimed perturbative order.

The saved gate matrix remains reproducible. The stronger geometric and continuum claims require revision.

**Evidence references** — [S — Script](research/substructure_gates/utils/probe_3d_stage3_stageB_finite_grain_graphs.py), [J — Results](research/substructure_gates/results/probe50_3d_stage3_stageB_finite_grain_graphs_results.json), [O — Stdout](research/substructure_gates/results/probe50_3d_stage3_stageB_finite_grain_graphs_stdout.txt), [R1 — Prior audit](research/substructure_gates/reviews/audit_probe50_r1.md).

## 2. R1 finding closure table

| R1 | Severity | Status | Independent assessment |
|---|---|---|---|
| #1 | Critical | **CLOSED** | Shared flat matrices and normalization across all seven models. A separate diagonal-image defect remains. S1399–1626, 1698–1709, 2100–2112. |
| #2 | High | **CLOSED** | Correct paramagnetic positivity and determinant Hessian decomposition. Lorentzian positivity explicitly remains open. S24–30, 255–277. |
| #3 | High | **PARTIALLY CLOSED** | Orientation and analytical deflection corrected. Endpoint quadrature and crystal kinetic hopping remain defective. |
| #4 | High | **PARTIALLY CLOSED** | Two positive TT modes and meaningful spin-off discrimination established. Exact geometric implementation and infrared interpretation remain unresolved. |
| #5 | High | **CLOSED** | Independently assembled gauge-shifted matrices discriminate exact Peierls integration from midpoint integration. S1754–1763, 1995–2002. |
| #6 | Medium | **PARTIALLY CLOSED** | Primary graph operators consistently normalized. P3 corrected. Continuum benchmark exactness remains overstated. |
| #7 | Medium | **PARTIALLY CLOSED** | All six RGG realizations enter all four sectors. Per-realization CW tuning disclosed. Individual measurements remain unavailable for independent reconstruction. |
| #8 | Low | **PARTIALLY CLOSED** | Byte reproduction and species labels pass. Several literal counts, misleading ratio labels and contradictory certificate descriptions remain. |

## 3. Remaining findings

### Critical

**None identified.** The original cross-sector flat-background discrepancy is resolved.

### High

**H1. Four-point quadrature invalidates exact \(O(\epsilon^2)\) endpoint velocities.**  
S125–128, 1003–1019, 1513–1529, 1573–1583, 1629–1667.

Let \(f=\cos(qx_0)\), \(d=\Delta x_0\), and \(D=\Delta x_1^2-\Delta x_2^2\). Exact first-order endpoint velocities require

\[
u_{0i}-u_{0j}
=\frac{\epsilon D}{2}\frac{f_i-f_j}{d}+O(\epsilon^2).
\]

The implementation substitutes four-point Gauss–Legendre quadrature for the integral of \(f'\). This is already inexact at **first order in \(\epsilon\)**.

An explicit counterexample from the deterministic seed-0 coordinates, vertices \(i=3,j=7\), minimum-image lift, \(q=q_2=\pi\), gives

\[
d=1.7562033782852478,\qquad
D=-1.6504830468696072.
\]

The exact sinc factor is `0.13545196019015251`. The quadrature gives `0.13505240977954552`. Consequently the Spin(5) intertwining residual has a nonzero linear coefficient approximately `0.00186742`, corresponding to approximately \(1.87\times10^{-5}\) at \(\epsilon=10^{-2}\) from this term alone.

The reported `5.965546523827646e-08` uses a separate, comparatively short benchmark link with \(q=1.3\). G3 never checks the actual RGG link ensemble. The quoted residual therefore cannot establish cubic scaling throughout the assembled operator.

**H2. Crystal Dirac hopping omits a quadratic geodesic contribution.**  
S2053–2069, 2092–2099, 2175. J518–548.

For a unit link along axis 1 with \(\Delta x_0=0\),

\[
u_{0i}=-u_{0j}=\frac{h'}4+O(\epsilon^2),
\qquad a_1=-\frac{h'}4+O(\epsilon^2).
\]

The symmetrized kinetic link requires the coefficient

\[
u_1\cos a_1-u_{0i}\sin a_1
=u_1\cos a_1+\frac{h'^2}{16}+O(\epsilon^3).
\]

Axis 2 gives the same missing positive correction. S2094–2095 retain only the cosine term. Antisymmetric endpoint velocities cancel in the identity component of the transporter, but their commutator with the spin generator survives.

The crystal’s reported \(q_1\) fermion Hessian `0.22646022017625` consequently belongs to an incomplete link prescription. The correction vanishes at \(q_0\) and at the crystal’s Nyquist \(q_2\).

**Gate consequence:** the crystal remains killed. G1 and G2 are unaffected, and G3 already fails through the negative scalar responses `-0.08290389406084842` and `-0.1611072640805844`.

### Medium

**M1. The factorized periodic-image sum is asymmetric on diagonal entries.**  
S1415–1437, 1552–1557.

All 243 images are represented correctly for distinct vertices. For \(i=j\), zeroing `wm012` before multiplying by `F34` removes nine images together, including eight nonzero windings confined to axes 3 and 4. Windings along axes 0–2 remain.

For \(L=4,\ell=0.60\), the omitted dimensionless weight is

\[
4e^{-L^2/(2\ell^2)}+4e^{-L^2/\ell^2}
\simeq8.93453\times10^{-10}.
\]

This is numerically small and shared by EM and gravity. It invalidates literal five-axis symmetry without reopening the original flat-equality failure.

**M2. The continuum references are truncated numerical approximations.**  
S647–688, 906–944, 1179–1189. J250–266.

The 2D reference uses a \(32^2\) grid with truncated transverse displacements. The 3D reference uses finite Fourier ranges and a spectral function of the continuum Dirac operator, a distinct curved-background construction from the geodesic graph kernel.

The 5D Casimir value `-0.0004074604681436611` truncates every Fourier index at five. Expanding the logarithm in Gaussian powers, the omitted \(|n|=6\) contribution from the leading power alone gives an estimated curvature correction of approximately \(-2.71\times10^{-5}\). This is material relative to the reported RGG SE `5.755858290981387e-05`.

Agreement remains plausible. The quoted `0.24756198439489066` SE comparison is against the truncated reference.

**M3. Ensemble evidence and geometric discrimination have narrower scope than the gate names.**  
S1737–1845, 1880–1929, 2304–2324.

G2 and G3 evaluate ensemble statistics. G1 explicitly tests every seed’s EM sign, and G4 certifies separately retuned potentials. Only aggregate measurements and seed-0 CW details survive in JSON.

The \(\xi=0\) control correctly fails the transport requirement, but G3 obtains that result from a separate benchmark function. The control establishes the necessity of nontrivial transport for the specified intertwining identity. Its positive TT Hessian remains physically unsurprising because the contracted continuum spin connection cancels for this diagonal unimodular wave. The finite Wilson contribution remains a separate coupling.

### Low

**L1. Remaining labeling errors.**

- S2407–2408 and 2433 print `q2/q1` for \(\Pi(q_2)/\Pi(q_1)\). The momentum ratio itself is exactly two.
- S2417 and 2443 retain literal gate and row counts. S1251–1252 hardcode the benchmark sizes in the payload.
- S1919 claims all seeds are certified independently even for failed CW controls reporting `0/6` certificates, J865–874 and 969–978.
- S465 says strictly monotone. The P6 derivative can vanish identically when its constant numerator is zero. The lower-bound argument remains valid.

## 4. Verification checklist

| Check | R2 result |
|---|---|
| Artifact integrity | **PASS.** All four supplied SHA-256 pins independently match. |
| Output reproducibility | **PASS.** All **2,427 bytes**, all 28 gate entries and `RUN_VALID=True` reproduced from JSON. Zero AST assertions, RNG imports or stray exclamation marks. |
| Common flat operator | **PASS.** All six RGG rows give `0.0` on their direct seed-0 comparisons. Crystal gives `1.7763568394002505e-15`. No hidden cross-sector matrix discrepancy identified. |
| P1 / P2 | **PASS.** The regulated block identity and \( (\log\det H)''=\operatorname{Tr}(GH'')-\operatorname{Tr}(GH'GH') \) hold. Squared-current positivity remains distinct from the full response. |
| P3 | **PASS.** The disk and ball coefficients are respectively \(-\pi r_c^4/(8\ell^2)\) and \(-|S^4|r_c^7/(70\ell^2)\), each multiplied by \(e^{-r_c^2/(2\ell^2)}\). These are kernel-integral results. |
| P4 / P5 | **PARTIAL.** Correct Ricci scalar, orientation and analytical deflection integral \(I_{\rm def}=-D[(f_i-A_1)^2-(f_j-A_1)^2]/(4d^3)\). Frame covariance follows algebraically given the endpoint transformation laws. H1–H2 prevent implementation clearance. |
| Spin and determinant checks | **PASS within benchmark scope.** Saved Spin(3) residual `4.218278392584432e-08`, Spin(5) residual `5.965546523827646e-08`, spin-off residual `0.008005820849911718`. Correct lower-triangle \(M^\dagger M\) Cholesky construction. Seed-0 SVD discrepancy `3.410605131648481e-13`. |
| Independent gauge test | **PASS.** Exact scalar/fermion errors `1.7901808365247203e-15`, `4.47545209131181e-16`. Midpoint errors `0.05290666407926583`, `0.03324537644889619`. |
| P6 / CW | **PASS in exact arithmetic for individually tuned spectra.** Constant-sign derivative and interval bounds hold. Six certificates, minimum margin `6.647872323057165e-07`. Floating-point enclosures remain open. |
| Six-seed coverage | **PASS for execution scope.** Viable \(Z_{\rm EM,1Di}=0.00044045293119579124\pm0.00005393602837163701\). Even the six-sample bound \(\min Z\ge\bar Z-5\,SE\) confirms positivity. |

### TT measurements and physical scope

The saved values and conversions independently agree with \(M_5^3=4\Pi_{\rm TT}/q^2\).

| Mode | \(M_5^3\) | Mean / SE | Both species positive |
|---|---:|---:|---|
| \(q_1\) | \(0.0212758794\pm0.0022158358\) | 9.6017 | Yes |
| \(q_2\) | \(0.0170622213\pm0.0005886622\) | 28.9847 | Yes |

The measured Hessian ratio is `3.2078056021960117`, compared with `3.241961393662857` for the 3D Fourier reference and `3.4457230727991304` for the 3D RGG. This supports sub-quartic growth between the sampled modes. The six-realization mean/SE ratios are descriptive statistics.

The parameter choice is admissible for a finite-graph experiment. Its \(q_1\ell=0.94248\), \(q_2\ell=1.88496\), and \(a/\ell\simeq2.32942\) leave substantial scale-separation questions.

**Open beyond Stage B:** five-dimensional refinement, \(q\ell\ll1\) dispersion, independent spin-2 polarizations, Lorentzian photon positivity, Stage A’s continuum cut, dynamical metric propagation and E06 two-mouth Newtonian free fall. Probe 50 supplies no independent two-body force law.

**Audit provenance:** read-only source, artifact, algebraic and counterexample review at workspace HEAD `8457e494a151828fc0d8f67dc0cad11cec0df21d`. The pinned files are untracked in this checkout. No eigensolver workloads were replayed, no files modified and no audit commit created.