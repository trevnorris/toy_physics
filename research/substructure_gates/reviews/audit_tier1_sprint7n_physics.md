# Blind adversarial physics review — S7N-IR

**The first-order construction is mathematically sound. The proposed interpretation of the refinement evidence needs significant qualification.** I found no fundamental Clifford, curvature-sign, or Einstein-normalization error. I found one consequential comparison problem and several limitations on the physical conclusions.

Reviewed the supplied [S7N script](research/substructure_gates/tier1/s7n_neutral_first_order_ir_density.py), [saved JSON](research/substructure_gates/results/s7n_neutral_first_order_ir_density.json), and [S6B reference](research/substructure_gates/tier1/s6b_disordered_isospectral_gravity.py) against checkout `c0bd8abcf`. This was an independent mathematical and saved-data audit without rerunning the completed calculation.

## 1. Operator and covariance — PASS, with qualifications

- The five Hermitian gamma matrices satisfy the Euclidean Clifford algebra. Restricting to the first four gives a valid four-component Spin(4) representation.
- The transport generator \(-\frac12\sum_{a<b}\omega_{ab}\gamma^a\gamma^b\) has the correct sign and factor for the implemented Levi-Civita convention. The Magnus commutator sign and transport direction are correct.
- The inverse-transposed edge matrix supplies the correct barycentric gradients. The inverse vielbein contraction, twist conjugation, lumped-volume normalization, and block assembly correctly implement \(D^\dagger D\).
- Flat cancellation follows from cancellation of the antisymmetric Clifford contribution under global periodic P1 integration by parts. The common twists preserve this argument. The random-twist residual is \(9.868649107779165\times10^{-17}\).
- The curved first-moment identity follows from \((\gamma\cdot v)^2=|v|^2I\) and unitary transport. Repeated global vertex IDs introduce genuine off-diagonal contributions into the global trace. The 71 and 132 duplicate-vertex simplices explain the respective \(2.0573814937478947\times10^{-7}\) and \(4.615428398813787\times10^{-8}\) exceptions.

**Covariance qualification.** The intertwining test verifies the representation convention. It does not independently test arbitrary position-dependent frame rotations through the complete numerical assembler. The sixth-order polynomial exponential also preserves unitarity only approximately.

**DIFF qualification.** The reported cancellation ratios are \(5.240795050042894\times10^{-6}\) and \(1.0287030012658876\times10^{-5}\). This is strong suppression, but the Ward residual is genuinely nonzero. The selected diagonal pure-gauge metric has analytically vanishing spin connection. Centroid quadrature and fixed coordinate simplices can leave a residual even here. Exact discrete diffeomorphism invariance remains unestablished.

## 2. Metric and continuum normalization — PASS

The TT polarizations satisfy \(\operatorname{tr}E=0\), \(\operatorname{tr}E^2=2\), and \(Eq=0\) for the actual wave direction. Both TT inverse vielbeins, determinants, spin connections and \(R=-\epsilon^2q^2\sin^2(qx)/2\) are correct. The conformal expressions also agree with the exact Weyl transformation.

For \(\Gamma_{\rm EH}=-M\int\sqrt gR/2\), all three extraction factors are correct.

| Channel | Multiplier of \(\Gamma''/V\) |
|---|---:|
| TT, either dimension | \(4/q^2\) |
| CONF, 5D | \(-1/(6q^2)\) |
| CONF, 4D | \(-1/(3q^2)\) |

The regulated continuum multiplet gives

\[
M_5=\frac{(1+2am)e^{-2am}}{64\pi^2a^3},
\qquad
M_4=\frac{mK_1(2am)}{8\pi^2a}.
\]

Both implementations are correct for \(c_s^2=1\). These are continuum Einstein coefficients, with finite-momentum and finite-volume corrections excluded.

## 3. Refinement interpretation — HIGH concern

**The saved results do not establish a simultaneous TT and CONF sign flip caused by refinement.**

### 5D fixed box

At \(a=0.30,\ m=0.40\), the P1 results are

| N | Twists | TT+ | TT× | CONF |
|---:|---:|---:|---:|---:|
| 144 | 4 | −0.00409717 | −0.00394332 | +0.00936109 |
| 288 | 2 | +0.00055502 | +0.00118208 | +0.00348967 |

Values rounded from JSON.

The script changes the twist ensemble between resolutions ([lines 751–753](research/substructure_gates/tier1/s7n_neutral_first_order_ir_density.py#L751)). In particular, the periodic sector containing the flat zero mode disappears. This materially changes the infrared spectral weighting. The mesh preparation also changes.

Both TT polarizations change sign in the reported averages. CONF was already positive. Attribution of the TT reversal to refinement requires matched twists.

Moreover, the refined cube still has \(q\ell=2.024423503469773\). Its best P1 TT+/continuum ratio is only \(0.060313310105695364\). The elongated low-\(q\) 5D control retains **negative CONF at every tested parameter pair**, including \(q/m=0.5235987755982989\).

### 4D fixed box

At \(a=0.90,\ m=0.80\), the matched-twist ladder gives

| N | TT+/continuum | CONF/TT+ |
|---:|---:|---:|
| 96 | 0.361751 | 0.381978 |
| 192 | 0.546070 | 0.493482 |
| 320 | 0.638553 | 0.608760 |

This is encouraging refinement evidence. Both channels were already positive at \(N=96\). At \(a=0.45,\ m=0.80\), CONF remains negative at all three resolutions.

The finest \(a=0.90,\ m=0.80\) result also retains substantial polarization splitting, with TT+ \(0.0021750503150975735\) and TT× \(0.0028363509632906535\). Isotropic Einstein recovery is unresolved.

## 4. Density response — MEDIUM concern

For \(f(z)=4K_0(2a\sqrt z)\), the implemented derivatives are correct. Uniform dilation gives exactly

\[
\frac{M_R'}{M_R}
=-d-2\frac{\sum_i\lambda_i f''(m^2+\lambda_i)}
{\sum_i f'(m^2+\lambda_i)}.
\]

Integration by parts gives \(1+2(M_R'/M_R)/(d-2)\), confirming both stated slopes.

Two qualifications matter.

- The scalar spectral derivative measures the explicit curvature-insertion coefficient. Identifying it with the effective P1 curvature response requires an additional physical assumption.
- Averaging logarithmic derivatives across twists differs from taking the logarithmic derivative of the averaged coefficient. The latter requires weighting by each twist's \(M_R\).

At 4D \(N=320,\ a=0.90,\ m=0.80\), the prediction is \(2.1433116777416066\), versus measured P1 CONF/TT \(0.6087604295371193\). The density explanation is quantitatively unconfirmed.

## 5. Numerical accuracy and physical scope

No demonstrated catastrophic numerical instability appears in the saved data. Three numerical limitations remain.

- `smooth_k0` silently floors nonpositive spectral arguments at \(10^{-14}\), unlike S6B's positivity check. This could conceal an invalid S6B curvature-shifted eigenvalue. P1 itself has the positive Gram-matrix mass bound.
- No amplitude-halving or transport-subdivision convergence comparison establishes the accuracy of the smallest signed responses.
- One mesh realization per resolution leaves disorder uncertainty unresolved.

The rectangular \(4N_T\times4N_i\) factor defines a legitimate positive Euclidean spectral kernel. Its rectangularity leaves a unitary square first-order fermion realization open. It does not itself prove physical nonunitarity.

**Accepted conclusion:** P1 generates positive gravitational responses without an explicitly inserted \(+R/4\) in several finite preparations, with encouraging 4D refinement trends. The evidence leaves continuum Einstein recovery, density independence, polarization universality, and the causal interpretation of the 5D sign change open. No independent two-mouth 0PN result follows.

**PHYSICS SCOPED CLEAR — finite-mesh Euclidean operator construction, analytic normalizations, and reported finite-preparation responses only. Refinement-induced sign reversal and continuum Einstein recovery are not cleared.**