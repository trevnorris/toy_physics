# S21A Round-3 independent physics audit

**All three substantive R2 findings and both minor reporting items are resolved.** I found no new physics, mathematical or interpretation defects in the revised results within their stated scope.

Reviewed [script](research/substructure_gates/tier1/s21a_smooth_conversion_live_vacuum_and_tilted_cones.py) (PY), [results](research/substructure_gates/tier1/results/s21a_smooth_conversion_live_vacuum_and_tilted_cones.json) (JSON) and [R2 audit](research/substructure_gates/reviews/audit_tier1_sprint21a_physics_r2.md). The artifacts are untracked at HEAD `1de787156`. I independently checked the spectral identities and percentage arithmetic against the saved measurements without rerunning the eigensolver.

## 1. Full-spectrum width compliance — resolved

PY 834–874 correctly diagonalizes the mass-normalized Hessian and identifies the mode maximizing

\[
\chi_j=\frac{|d_W^{T}M^{-1/2}u_j|^2}{\omega_j^2}
\]

over all eigenvalues exceeding \(10^{-10}\). The reported residue, frequency, mode index and compliance share consistently refer to that same mode.

| Preparation | Mode index | \(\omega_b\) | Compliance share |
|---|---:|---:|---:|
| Bond, \(a=1\) | 31 | 5.933226 | 19.9006% |
| Bond, \(a=0.5\) | 64 | 5.896236 | 23.7158% |
| Bond, \(a=0.25\) | 60 | 5.465563 | 77.0464% |
| Bond, \(a=0.1\) | 19 | 1.999084 | 78.6324% |
| Bond, \(a=0.05\) | 1 | 0.151638 | 99.7552% |
| \(35t_f,\ b=1\) | 1 | 0.083333 | 99.9928% |
| \(35t_f,\ b=2\) | 1 | 0.006628 | 99.99996% |

All seven stable preparations satisfy the independent consistency identity

\[
f_b=\frac{Z_bK_D(K_{\rm free}/K_D)}{\omega_b^2}
\]

to within \(1.12\times10^{-16}\) absolute error.

The coarse-grid response is distributed across multiple poles. The revised identification correctly reports the largest individual contribution without implying single-pole saturation.

The site-centered saddle retains both negative eigenvalues near \(-64.66012\), with all four pole quantities and static stiffness null. (JSON 732–885.)

## 2. Dressed-photon percentage — resolved

The bare Wilson and prescribed local-SCHA photon calculations use the identical tanh profile at pitch \(0.125\). (PY 287–294, 941–953.)

From JSON 892 and 920–922,

\[
100\left(1-\frac{0.8641336725184258}
{0.9993031917151698}\right)
=13.526377211379026\%,
\]

\[
100\left(\frac{0.9993031917151698}
{0.8641336725184258}-1\right)
=15.642200216872325\%.
\]

Both revised percentages are correct. The separate directional anisotropy \(c_t/c_y=0.999529161078474\) remains supported.

## 3. Physical attribution and final scope — resolved

PY 1095–1100 and JSON 957–962 correctly distinguish the three calculations.

- **G2** establishes prescribed-profile Gaussian-SCHA gauge excess tensions of \(+7.413484585070638\) and \(+6.742262620815655\) at \(b=1\). It explicitly disclaims a conversion Hessian or width susceptibility.
- **G3** establishes the conditional tension–mobility conflict under the independent-rotor plus fixed-cutoff Wilson local-density closure.
- **The dressed-photon calculation** establishes residual speed mismatch against the bare Wilson reference under the prescribed local-SCHA approximation.

The final scope appropriately excludes a general nonperturbative compact-U(1) obstruction and a self-consistent dressed photon–fermion cone.

## 4. Minor reporting corrections — resolved

The Wilson chord excesses in PY 35 correctly round the saved values \(0.04293450734153481\) and \(0.02081538766026725\) (JSON 711, 716).

PY 480–487, 655, 682 and 718 correctly describe the antiperiodic midpoint grid and removal of the finite-volume zero-momentum cusp. No obsolete cusp interpretation remains.

**Round-3 conclusion.** The R2 objections are closed. The revised physical conclusions are supported with the qualifications explicitly stated in the artifacts.

VERDICT: CLEARED