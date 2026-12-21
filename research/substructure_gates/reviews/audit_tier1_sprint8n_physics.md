# S8N — Independent physics and mathematics audit

**No substantive error was found in the continuum formulas, P1 assembly, response normalizations, or saved numerical arithmetic.** The polarization splitting is real in the saved measurements and remains physically unresolved. The results establish a finite-mesh improvement, with substantial distance remaining to continuum recovery.

I inspected the [S8N script](research/substructure_gates/tier1/s8n_matched_5d_p1_gravity_screen.py), [saved JSON](research/substructure_gates/results/s8n_matched_5d_p1_gravity_screen.json), guarded-run output, and imported S7N and S6B implementations. I independently checked 383 saved normalization and ratio relationships across all 35 parameter rows, with zero discrepancies.

The independent guarded numerical verification could not launch because execution approval failed. Consequently, the numerical residuals below are verified against the saved evidence and mathematical implementation, without an independent eigensolver or mesh reconstruction.

## 1. Continuum benchmarks — PASS

[Lines 106–268](research/substructure_gates/tier1/s8n_matched_5d_p1_gravity_screen.py#L106) implement the correct spectral derivatives of \(f(z)=4K_0(2a\sqrt z)\), including the coincident-eigenvalue divided difference.

Writing \(z=q^2\), \(u=t(1-t)\), and \(J(M^2)=M_{\rm EH}(M)\), the infinite-volume TT response is

\[
T(z)=\int_0^1 J(m^2+uz)\,dt.
\]

Differentiating the Bessel representation and integrating by parts in \(t\) gives exactly

\[
\boxed{C(z)=T(z)-\frac{2(d-1)}{d-2}zT'(z)}.
\]

Since \(J'<0\), this establishes \(C>T>0\) for nonzero Euclidean momentum.

The finite-torus momentum counting is correct. The two longitudinal twists combine into spacing \(\pi/L_0\) with weight \(1/2\). Transverse sign multiplicities and the identity \((2j+1)^2=1+8j(j+1)/2\) give the implemented shell weights.

| Saved check | Result |
|---|---:|
| 4D direct curved Fourier matrix | \(2.2402316449523044\times10^{-8}\) |
| 5D direct curved Fourier matrix | \(3.4333339418689186\times10^{-8}\) |
| Torus truncation, 38 versus 52 | \(5.165220419580739\times10^{-16}\) |

The direct matrix construction correctly uses the densitized conformal Dirac and scalar operators. It tests one transverse momentum preparation. The truncation comparison covers two reference benchmarks and does not constitute a rigorous uniform tail bound.

## 2. Elongated 5D mesh and displacement — PASS with qualifications

The [periodic Delaunay construction](research/substructure_gates/tier1/s6b_disordered_isospectral_gravity.py#L135) correctly uses periodic images, Voronoi half-space completion, translation-equivalent simplex identification, positive volumes and barycentric gradient checks.

The raw preparation matches [S7N](research/substructure_gates/results/s7n_neutral_first_order_ir_density.json#L393), including 44,331 simplices and 132 repeated-site simplices. Six relaxation iterations produce 35,707 simplices and zero repeated-site simplices.

Two qualifications matter physically.

- The relaxation is damped, volume-weighted **Delaunay-star centroid smoothing**. Classical Lloyd iteration would move each generator toward its Voronoi-cell centroid.
- Repeated site IDs represent distinct periodic lifts. Their disappearance accompanies several changes in mesh geometry, so the experiment does not isolate their causal contribution.

The [displacement implementation](research/substructure_gates/tier1/s8n_matched_5d_p1_gravity_screen.py#L303) has the correct sign. For conformal amplitude \(r\),

\[
x'=x-bdr\frac{\sin(qx)}q,\qquad
\frac{\delta n_{\rm proper}}{n}=d(b-1)r\cos(qx)+O(r^2).
\]

The expected normalized density moments are therefore \(1,0,2\) for frozen, compensated and reversed displacement. The relaxed measurements are \(0.995437,-0.009126,2.000001\), consistent with finite sampling.

The minimum reported remapping Jacobians are \(0.9948668934166072\) raw and \(0.9968753509905024\) relaxed. The volume check preserves total **coordinate** volume. Conformal proper volume itself varies at second order.

At \(a=0.60,\ m_s=1.20\), the [saved comparison](research/substructure_gates/results/s8n_matched_5d_p1_gravity_screen.json#L157) gives

| Preparation | Frozen CONF/C | Compensated CONF/C | Reversed CONF/C |
|---|---:|---:|---:|
| Raw | −1.3715% | +0.05925% | −2.8023% |
| Relaxed | −0.06126% | +7.07611% | −7.1986% |

The enhancement is **119.4253×**. Halving the relaxed amplitude changes the compensated result by only \(1.315\times10^{-6}\) relatively. The small raw denominator lacks its own half-amplitude check.

## 3. P1 refinement and polarization — PASS for finite preparations

The [imported S7N assembly](research/substructure_gates/tier1/s7n_neutral_first_order_ir_density.py#L307) correctly constructs \(D^\dagger D\), including frame gradients, spin transport, twist phases and lumped volume weights. Only S6B receives the explicit \(R/4\) insertion.

The TT polarizations both satisfy \(\operatorname{tr}E^2=2\). The extraction factors \(4/q^2\) for TT and \(-1/(6q^2)\) for five-dimensional CONF are correct.

At \(q_1,\ a=1.40,\ m_s=0.80\), the measured refinement is

| \(N\) | TT+/T | TT×/T | Frozen CONF/C | Compensated CONF/C |
|---|---:|---:|---:|---:|
| 144, s0 | 34.93% | 47.39% | 10.18% | 7.46% |
| 144, s1 | 42.07% | 56.07% | 9.96% | 7.69% |
| 240, s0 | 42.62% | 57.12% | 17.45% | 12.35% |
| 240, s1 | 43.44% | 57.39% | 16.81% | 13.92% |
| 320, s0 | 44.03% | 58.69% | 21.74% | 17.18% |

The maximum compensated response at \(N=320\) is **20.3038%**, at \(a=1.00,\ m_s=1.60\). The 21.7444% result belongs to the frozen preparation.

### Polarization split

The continuum benchmark itself cannot explain the splitting. The spin-dependent TT contribution is proportional to

\[
|E k_\perp|^2.
\]

Since

\[
E_+^2=E_\times^2=\operatorname{diag}(0,1,1,0,0),
\]

the two continuum responses agree **mode by mode**, even on this finite torus.

The discrete P1 assembly retains additional mesh-dependent tensor contractions. The transverse torus has only discrete rotational symmetry, permitting distinct diagonal-traceless and off-diagonal responses. For example, its lowest antiperiodic shell has \(k_1^2=k_2^2\), so \(k^TE_+k=0\), whereas \(k^TE_\times k=2k_1k_2\neq0\). Incomplete cancellation of such discrete contributions is a plausible mechanism.

I found no polarization normalization, Clifford-contraction or spin-connection sign error. The specific UV explanation remains unverified.

Three observations constrain interpretation.

- Across the five \(q_1\) preparations, TT×/TT+ ranges approximately **1.321–1.470**.
- At \(a=1.40,\ m_s=0.80\), the s0 absolute normalized polarization gap actually grows from 0.12460 through 0.14496 to 0.14660.
- At \(q_2,\ a=0.60,\ m_s=0.80\), TT+/T is negative at both sampled resolutions, [−0.009837](research/substructure_gates/results/s8n_matched_5d_p1_gravity_screen.json#L671) and [−0.003367](research/substructure_gates/results/s8n_matched_5d_p1_gravity_screen.json#L1274).

The ladder supports improvement at \(q_1\). It establishes neither polarization restoration nor continuum convergence. The finest mesh still has \(q_1\ell=1.0773462329930223\), and only the s0 preparations at 144 and 240 have \(q_2\) measurements. The different resolutions use independent random seeds.

## 4. Mandatory controls — PASS with qualifications

| Control | Audit finding |
|---|---|
| Homogeneous shear | Correct unnormalized P1 curvatures \(+2.4083\times10^{-14}\) and \(-1.2042\times10^{-14}\). |
| Pure-gauge DIFF | Correct inverse map and signs. Frozen and comoving \(M_{\rm P1}\) are \(3.4141\times10^{-8}\) and \(3.4139\times10^{-8}\). |
| Elastic solid | Correct \(+2\mu/q^2\), giving \(0.0182378130556208\) and \(0.0045594532639051995\), ratio \(4.000000000000001\). |
| Square lift | Correct dimension-enforced nullity \(4(35966-240)=142904\). |

The [DIFF implementation](research/substructure_gates/tier1/s8n_matched_5d_p1_gravity_screen.py#L574) solves \(y(x_{\rm new})=x_{\rm old}\) with the correct Newton denominator \(1-\epsilon\sin(qx)\). The actual cancellation ratios against \(M_B\) at \(a=0.60\) are \(4.7007\times10^{-7}\) frozen and \(7.5901\times10^{-7}\) comoving. The \(3.4\times10^{-8}\) figures are absolute responses. This control uses one twist, and the comoving branch does not separately report its simplex Jacobian minimum.

The elastic derivation is sound. Minimization gives \(K_b/(K_b+2\mu(d-1)/d)=0.8620689655\), while transverse traceless strain remains unrelaxable. The implementation evaluates the analytically minimized Fourier solution. Its TT check is not an independent numerical Schur-complement calculation.

The square-lift count is a guaranteed lower bound, with equality conditional on full column rank of \(D\).

## Verdict

The audited S8N artifacts are uncommitted in the inspected checkout. The imported S7N source matches commit `d2e93ec2b`, and S6B matches `c0bd8abcf`. No files were modified.

The remaining questions concern polarization splitting, displacement dependence, numerical convergence, and continuum recovery. None of the inspected evidence supplies an independent dynamical derivation of two-mouth 0PN free fall.

**PHYSICS SCOPED CLEAR**

Scope limited to the analytic benchmarks, inspected finite-mesh Euclidean operators, saved response arithmetic, prescribed displacement diagnostics and stated controls. Independent numerical reproduction, classical Lloyd relaxation, polarization universality, and continuum Einstein recovery remain unestablished.