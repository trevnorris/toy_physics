# Tier-1 Sprint 11N — Independent physics audit

**Two substantive physics defects were found, both in Gate 2C.** The principal continuum obstruction in Gate 1A survives the audit.

Audited against repository HEAD `f9cf578a715f14d4dcb01f0d475866d8f0bca019`. The supplied [script](research/substructure_gates/tier1/s11n_uv_stress_and_slicing.py) and [saved results](research/substructure_gates/results/s11n_uv_stress_and_slicing.json) are uncommitted working-tree artifacts.

## 1. Gate 2C — Defects requiring correction

### Major — Reflection positivity is tested on a different correlator

[Script lines 785–835](research/substructure_gates/tier1/s11n_uv_stress_and_slicing.py#L785)

The loop uses finite antiperiodic Euclidean time. The reflection test constructs a vacuum sum of positive exponentials. These have different spectral representations.

For the actual AP propagator, with transfer energy \(E\), the time dependence is proportional to

\[
G_{\rm AP}(t)=
\frac{e^{-Et}-e^{-E(\beta-t)}}{1+e^{-\beta E}}.
\]

The inverse temporal transform of the pure propagator-product loop therefore contains \(G_{\rm AP}(t)^2\), including a negative constant contribution.

There is an explicit counterexample. At \(N_\tau=20\), choose positive times \(5\Delta\tau\) and \(6\Delta\tau\). The first reflection diagonal vanishes because \(G_{\rm AP}(\beta/2)=0\), while the off-diagonal is nonzero. Consequently,

\[
\det K=-K_{12}^{\,2}<0.
\]

This disproves reflection positivity of the **finite-AP pure-loop kernel**. A physical stress correlator obtained with appropriate external momentum factors may remove that constant. Its positivity requires a separate derivation.

The isotropic equality \(T_\tau/S_x=1\) is correct by axis exchange. The saved continuous-time approach reaches `0.9893183558426739` at \(\Delta\tau/\ell=0.0625\). It supplies no evidence for the advertised collapse or for recovery of the full metric-contact response.

**Fix:** Separate the vacuum transfer control, finite-AP loop, and physical metric Hessian. Restrict each positivity claim to its actual kernel.

### Major — The Sakharov–Visser cancellation claim is too broad

[Script lines 837–859](research/substructure_gates/tier1/s11n_uv_stress_and_slicing.py#L837) and [JSON line 977](research/substructure_gates/results/s11n_uv_stress_and_slicing.json#L977)

The displayed Einstein-term algebra is correct:

\[
a_1=(1/4,-1/2,1/4),\qquad
\sum a_1=\sum m_i^2a_{1i}=0.
\]

The finite coefficient `0.13482454330356286` is positive.

However, five-dimensional heat-kernel divergences also include \(\Lambda a_2\), containing curvature-squared invariants. The proposed families do not cancel these. On a Ricci-flat background, the spin-connection curvature contribution alone distinguishes the Dirac and scalar \(a_2\) coefficients independently of \(\xi\).

**Fix:** Restrict the certificate to the matched vacuum-energy and Einstein–Hilbert sectors. Retain the microscopic covariance caveat. Remove “all power-law UV divergences.”

## 2. Remaining gates

| Gate | Independent assessment |
|---|---|
| **1A** | Clifford weights, radial normalization, heat/spectral representations, negative reflection determinant, \(J_2\) band and moment threshold agree analytically. |
| **1B** | Lehmann weights, AP/vacuum formulas, spatial decomposition and mass-envelope inequalities are consistent. Complement bound is conditional on the prescribed complement coupling. |
| **2A** | Both closed forms, leading \(1/d\), subleading \(3/4\), finite IR equality, heavy-mass limit and cancellation-free \(d=4\) identity check out. |
| **2B** | Subtraction algebra checks out. Finite-mesh measurements do not establish IR Lorentz restoration. |
| **3A** | Two-lapse Clifford curl, compressed-lapse construction and 1D locality distinction are consistent. |
| **3B/3C** | General-D torus Hessian, Rodrigues construction, static-lapse reduction, tilt decomposition and bare tadpole formulas are consistent within their stated discretizations. Continuum closure remains unresolved. |

### Gate 1A

Independently obtaining

\[
W_F=|Ep|^2-\frac{(p^TEp)^2}{\omega_p^2},
\qquad
W_B=\frac{(p^TEp)^2}{\omega_p^2}
\]

confirms the combined weight. The regulated correlator behaves as \(C_a(t)\propto t\) near zero, giving the normalized determinant limit \(-1/9\).

The moment ratio reduces to

\[
\frac79\frac{x^2+3x+3}{(x+1)^2},
\qquad x=2am,
\]

with critical value \((3+\sqrt{105})/4\), matching `3.3117376914898995`. The saved reflection obstruction is physically decisive for this SmoothK0 stress prescription.

### Gates 1B and 2B

All seven saved Lehmann comparisons agree with the compact vacuum expression to reported relative error at most `4.440892098500626e-16`.

The largest saved uniform mass-envelope bounds are `0.17418233539963435` in three spatial dimensions and `0.07035817345165085` in four. The endpoint enclosure follows by introducing \(u=\lambda_{\min}/(\lambda_{\min}+m^2)\) and bounding positive and negative spatial contributions separately.

At \(m_0=0.8\), the finest three-mass PV ratios remain `0.7797361571911277` in 3+1D and `0.3764810884149091` / `0.3795077845588841` in 4+1D. These compare finite-volume, nonzero-\(q\) measurements against a zero-momentum continuum reference.

### Gate 3

The independently reduced transverse Hessian reproduces the specified general-D expression and

\[
H_{ss}-(D-2)H_{pp}+(D-3)H_{ps}=0.
\]

The saved full-\(8n\) endpoint and centroid differences are respectively `1.4320840264758772e-06` and `1.6323070699542086e-06` at 4D \(N=48\), and `2.420180634787883e-07` and `2.1666155436417256e-07` at 3D \(N=64\).

At 3D \(N=512,\ a=1.4\), endpoint and centroid identity residuals remain `0.1257091082687863` and `0.29898226680112905`. Tilt refinement is nonmonotonic, and the bare tadpole changes sign across refinement. No continuum slicing or Newtonian closure follows yet.

**Verification limitation:** I completed independent analytical checks, source inspection and saved-result comparisons. Automatic approval rejected the separate guarded numerical audit launch without providing a substantive reason. I therefore cannot certify an independent numerical regeneration of the matrices or quadratures. Neither identified defect depends on that regeneration. No repository files were changed.

**PHYSICS BUG FOUND — Gate 2C finite-AP reflection-positivity misidentification and overclaimed five-dimensional UV cancellation.**