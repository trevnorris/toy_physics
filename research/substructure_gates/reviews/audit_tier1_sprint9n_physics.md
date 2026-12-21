# Sprint 9 Tier-1 — Blind physics and mathematics audit

**The numerical results contain useful evidence, but several advertised physical tests are incomplete or incorrectly characterized.** The most consequential defects concern Gate 1A, Gate 2B and Gate 3B.

I independently examined the [S9N script](research/substructure_gates/tier1/s9n_edge_closed_p1_and_polar_gravity.py), [saved JSON](research/substructure_gates/results/s9n_edge_closed_p1_and_polar_gravity.json), and the imported geometry, transport and continuum formulas. I checked the algebraic consistency of all 36 saved Newtonian Hessians. I did not replay the completed guarded computation.

## Gate 1A — Frame covariance

**Partial pass. Non-Abelian rotation coverage is overstated.**

The edge closure has the correct orientation. Under exact spin transport,

\[
F_{ij}\mapsto S_iF_{ij}S_j^\dagger,\qquad
U_{j\leftarrow i}\mapsto S_jU_{j\leftarrow i}S_i^\dagger,
\]

so \(\operatorname{tr}(F_{ij}U_{j\leftarrow i})/4\) is invariant. The corresponding unclosed trace lacks this property.

| Spectral discrepancy | \(n_{\rm sub}=2\) | \(n_{\rm sub}=4\) |
|---|---:|---:|
| \(X_{\rm P1}\) | 2.686860109513134e-06 | 1.5725730317939224e-07 |
| \(Y^{edge}\) | 3.0517059244061784e-06 | 1.8865839379600402e-07 |
| \(Y^{unclosed}\) | 0.34317049005800015 | 0.3432193786859905 |

The convergence supports fourth-order transport accuracy. The MUST-FAIL control succeeds.

**Defect:** Lines 223–257 use \(R_{12}(\alpha)R_{34}(\beta)\), with \([J_{12},J_{34}]=0\). The rotation field lies in an Abelian subgroup. Although the background connection need not commute with it, this does not exercise genuinely noncommuting local rotation generators. The analytic covariance argument survives.

## Gate 1B — Positivity and Cartan geometry

**Pass for the eleven sampled Euclidean backgrounds, with a geometry qualification.**

The whitened constant vector, orthogonal projection, generalized eigenproblem and Cartan antisymmetrization are correct.

| Background family | Lowest sampled generalized eigenvalue |
|---|---:|
| Flat | 0.9999999999999942 |
| TT+ | 0.9924779415606682 |
| CONF | 0.8749235489538371 |
| Periodic warp | 0.6559773329326616 |

Every sampled complementary and twisted minimum is positive. The largest sampled Gate 1B Cartan residual is 2.33513437752908e-10.

**Defect:** The advertised AdS metric uses \(A=A_0\cos(qx_0)\). Its scalar curvature is

\[
R=-8A''-20(A')^2,
\]

which varies and changes sign. This is a periodic warped geometry, not genuine constant-negative-curvature AdS\(_5\). The zero-valued curvature callback is also mathematically incorrect for these curved diagonal backgrounds, although unused here.

The results establish sampled scalar positivity. They do not establish general Lorentzian ghost freedom.

## Gate 1C — DIFF Ward tests

**Pass as finite-discretization cancellation tests.**

The symmetric polar coframe, determinant, connection sign and coupled Newton update are correct:

\[
\tan\phi=\frac{v-u}{2},\qquad
\omega_{\mu01}=-\partial_\mu\phi .
\]

The connection is genuinely \(O(\epsilon)\), with identically zero continuum Riemann curvature. At \(\epsilon=0.02\), the measured maximum connection is 0.022439223034055482 and the Cartan residual is 2.9210984731065353e-10.

At \(a=1.4,m=0.8\), the comoving 2D edge response changes from 6.474372393976113e-10 to 6.474134602186619e-10 when the amplitude halves. Both broken controls remain much larger.

The residual persists after amplitude reduction. This supports strong approximate cancellation, without establishing an exact discrete Ward identity. The 1D test is less discriminating because \(Y^{edge}=Y_{\rm orig}\) when transport is trivial.

## Gate 2A — Refinement and controls

**The measured sign improvement is credible. The universality and benchmark coverage require qualification.**

For \(a=1.4,m=0.8\), seed designation s0:

| N | Original q1 TT+ | Original q2 TT+ | Switched q2 TT+ |
|---:|---:|---:|---:|
| 144 | 0.7894364040701325 | 0.22439768329841037 | -0.02392952438217025 |
| 240 | 0.8593264218339677 | 0.3633560201657202 | 0.1633599422346299 |
| 320 | 0.8472314418126898 | 0.422460426100485 | 0.24018835757201426 |

The switched q2 sign reverses favorably for all three regulator preparations. The original P1 switched q2 TT+ remains negative throughout.

Three limitations matter:

- **Unmatched switched reference.** Lines 832–836 and 896–899 divide both twist ensembles by the original-twist continuum benchmark. The switched numbers are valid common-reference ratios. They cannot establish recovery of their own finite-torus continuum amplitudes.
- **Incomplete polarization ladder.** TT_34 and TT_23 run only at N144_s0 q1. Their refinement is untested. The switched boundary conditions also explicitly break transverse permutation symmetry.
- **Controls.** Unclosed transport fails covariance and DIFF. Trace-all produces the wrong conformal sign, rather than an identically vanishing Hessian. This is consistent with convexity of the spectral function under normalized partial trace. Both controls also exhibit near-unity TT×/TT+, so that ratio alone is insufficient evidence for the proposed mechanism.

The finest q2 point still has \(q\ell=2.1546924659860447\). Continuum convergence remains open.

## Gate 2B — Newtonian Hessian and elastic relaxation

**Hessian algebra passes. The advertised dynamical relaxation fails its stated physical interpretation.**

I independently obtain

\[
Q=\frac38 T(\phi+\psi)^2-\frac38 C(\phi-3\psi)^2.
\]

Consequently,

\[
H=\frac38
\begin{pmatrix}
T-C&T+3C\\
T+3C&T-9C
\end{pmatrix},
\quad
H_{ss}=3H_{pp}-2H_{ps},
\quad
\gamma_5=-\frac{H_{ps}}{H_{ss}}.
\]

The mixed finite-difference divisor of four is correct. The Einstein limit gives \(H_{pp}=0,\ H_{ps}=1.5M,\ H_{ss}=-3M,\ \gamma_5=1/2\).

All 36 saved Hessians have negative determinant. The reported inversions, consistency errors and gamma ratios agree with their saved entries.

At \(a=1.4,m=0.8\):

| Preparation | N144 edge \(\gamma_5\) | N240 edge \(\gamma_5\) |
|---|---:|---:|
| Frozen | 0.38028841379177086 | 0.38235382066012674 |
| Elastic | 0.4191216513462535 | 0.4203649523405369 |
| Compensated | 0.4946629531631724 | 0.5035580651057058 |
| Matched continuum | 0.42454227327674127 | 0.42454227327674127 |

The elastic result is interesting. However, lines 935–964 actually solve

\[
P_\perp\left[
\frac{f_i(g,x)}{w_i(g,x)}
-\frac{f_i(0,x_{\rm initial})}{w_i(0,x_{\rm initial})}
\right]=0.
\]

This differs from the stated centroid equilibrium \(f_i(g,x)=0\). Six initial smoothing iterations do not guarantee flat equilibrium. Subtracting its residual introduces an implicit reference force. Removing the mean further changes the equation.

No energy functional is derived whose gradient equals the implemented update. No minimum or stability test is performed. The reported residual measures convergence of the modified iteration, and the individual Newtonian relaxation residuals are discarded.

**Therefore the elastic gamma is a result for a prescribed incremental mesh-response law. Its interpretation as an independently derived dynamical energy minimum is unsupported.**

## Gate 3A — Square obstructions

**Pass within the applicable operator classes.**

The flat scalar minimum eigenvalue gap is 0.007531075129055154. For a normal square satisfying \(F^\dagger F=Y\otimes I\), normality implies commutation with \(Y\otimes I\). A simple scalar spectrum restricts \(F\) to independent spin blocks in its scalar eigenbasis. This obstructs the intended antisymmetric first-order derivative structure.

The unique-path calculation correctly uses

\[
|g_u\wedge g_v|^2
=|g_u|^2|g_v|^2-(g_u\cdot g_v)^2.
\]

It finds 44314 above-threshold noncollinear ordered lifted paths among 48464 unique two-hop paths, with RMS floor 0.007924629582909735.

That floor applies to the specified lifted-path coefficients and operator ansatz. At a single fixed twist, distinct winding contributions can interfere. A universal fixed-twist lower bound would require additional justification.

## Gate 3B — Polar slice

**The temporal perturbation calculation is substantially correct. The advertised discriminant is incomplete.**

The polar factor, square identity, Hermitian dilation and static cancellation are sound. The off-neighbor Frobenius fractions decrease from 0.01751508924336742 through 0.012911088160933523 to 0.009221154024152115 with increasing mass. The graph reaches only distance three. These measurements support finite-mesh concentration, without establishing asymptotic locality.

The temporal sideband weight is correctly

\[
\frac14\left[(E_a+E_b)^2+q^2\right]|H'_{ab}|^2.
\]

The three-harmonic direct and analytic results are 0.006501360810817758 and 0.006501406938906559, with relative error 7.095093298171928e-06.

| Construction | TT+/T∞ | TT×/T∞ | ×/+ |
|---|---:|---:|---:|
| Polar P | 0.13822483818988665 | 0.30577552239673134 | 2.212160465521194 |
| Frozen Wilson | 0.13707126577748807 | 0.37098201072836146 | 2.7064900044812292 |
| Identity P | 0.013768500142525132 | 0.25466469387415336 | 18.496182680610268 |
| Spatial P1 edge | 1.254752822065209 | 1.2547655016636927 | 1.000010105256 |

Four qualifications are substantive:

1. **Spatial operator mismatch.** Lines 1604–1619 evaluate the spatial P1 Gram operator and edge scalar. They do not construct a spatially varying curved Polar_Slice Hamiltonian. A common curved completion must be specified or derived before attributing the entire discrepancy to temporal versus spatial propagation of one operator.
2. **Unmatched kinematics.** The two wavevectors are \(2\pi/6\) and \(2\pi/8\), with different directional boundary ensembles. Infinite-volume normalization does not remove finite-torus effects.
3. **Factor-of-two errors in the stated checks.** The second-order \(\sin(2q\tau)\) coefficient in line 1256 is too small by two. It drops out of the quadratic trace. The q=0 audit also retains the nonzero-wave cosine averaging factor, returning half the constant-perturbation Hessian. The saved residuals exceed the advertised \(10^{-12}\) accuracy.
4. **Cross-check independence.** The three-harmonic matrix reuses the same finite-difference derivatives and perturbative couplings. It validates the trace expansion against diagonalization of that truncation. It cannot independently validate the underlying time-dependent operator or the omitted harmonics.

The measured temporal polarization splitting remains a serious negative result for the tested preparation.

## Final assessment

I found no hardcoded measured target, incorrect edge-closure orientation, Newtonian mixed-derivative factor error, or sign error in the implemented finite-frequency temporal Hessian. The numerical evidence supports retaining the edge-closed construction for further investigation. It supplies no independent derivation of two-mouth 0PN free fall.

**Blocking defects** are the commuting rotation test advertised as non-Abelian, incorrect AdS identification, unmatched switched-twist normalization and incomplete polarization refinement, unsupported energy-minimization interpretation, insufficiently qualified square bounds, and the unmatched Polar_Slice comparison with its subsidiary normalization and cross-check limitations.

**Files reviewed:** [Script](research/substructure_gates/tier1/s9n_edge_closed_p1_and_polar_gravity.py) · [Results](research/substructure_gates/results/s9n_edge_closed_p1_and_polar_gravity.json). Both are untracked at HEAD `6411a44fbe5957b24785d58858406a30b1fcb431`. No files changed or commits created.

**PHYSICS BLOCKED**