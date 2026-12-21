# S10N blind physics audit

**The implementation is mathematically consistent within its finite-mesh Euclidean screening scope.** The evidence supports approximate rotational recovery and a finite-mesh explanation for the conformal gap, subject to the qualifications below.

I inspected the four specified files read-only. The guarded run completed with `exitCode=0`, `limitsVerified=true`, and `stderrBytes=0`. The upstream S9N reference is at `c0ffa54b9`. The two S10N files are uncommitted.

## Gate 1 — Moving-Image P1

| Gate | Finding |
|---|---|
| **1A** | Pass. Polar overlap, square identity, static cancellation and polarization equality are consistent. Halving the amplitude reduces the TT+ and TT× errors by factors of 3.9887231870476643 and 3.9987310265092924. |
| **1B** | Pass as a rotation screen. The 4+1D \(N=320\) mean Time/Space increases from 0.45803261701407516 to 0.7561239507207559 across the fixed-mass sweep. The unprojected control fails decisively. |
| **1C** | Pass. The orthogonal leakage formula and Frobenius-norm accounting are correct. The results establish finite-mesh locality profiles only. |
| **1D** | Pass as refinement evidence. The reported 0.9903 endpoint is genuine, with important scope restrictions below. |
| **1E** | Pass. The connection sign, oblique normalization and both analytic limiting cases are consistent. |

### Continuum and Matsubara mathematics

For \(f(z)=4K_0(2a\sqrt z)\), the implemented derivatives are correct,

\[
f'(z)=-\frac{4a}{\sqrt z}K_1(2a\sqrt z),\qquad
f''(z)=\frac{4a^2}{z}K_2(2a\sqrt z).
\]

The transverse torus target

\[
T(Q)=\frac{1}{2V}\sum_k
f'^{[1]}(z_k,z_{k+Q})(k_i^2+k_j^2)
\]

has the correct normalization, signed momentum treatment, twist multiplicities and coincident-eigenvalue limit. The Matsubara projection weight includes the required static subtraction and correctly accounts for the orthogonal zero-singular-value sector.

The leakage identity follows directly from the image projector,

\[
\|(1-\Pi)D'_j\|^2=b_j-\sum_i\frac{c_{ij}}{\lambda_i}.
\]

At \(N=192\), the off-neighbor pair fraction is 0.8299153645833334, while the corresponding \(\sqrt Y\) Frobenius-norm fraction is 0.011831304688946363. The distinction between squared weight and norm is handled correctly.

**Coverage qualification.** The second-plane reported comparison and Wilson-Free Polar control use the first seed at each size. The second-plane output reports TT+ only. The weighted leakage is a regulator-envelope diagnostic, distinct from the full temporal response weight.

### Gate 1D — Joint refinement

At \(a=3.2,\ m=0.8\), the saved results give

| N | Mean Time/Space | Lowest-ten-mode leakage |
|---:|---:|---:|
| 64 | 0.9644923797117575 | 0.18869514527536563, 0.20312484328532313 |
| 216 | 0.9860912388229031 | 0.09623363746422156, 0.09242950666216897 |
| 512 | 0.9902950243135793 | 0.05703706297963214 |

Both \(\ell/a\) and \(q\ell\) halve over the ladder. The finest mesh has one seed. Its individual temporal and spatial coefficients remain 1.0406502929391888 and 1.0508487545522234 times their continuum target.

The 4D large-box versus infinite-volume relative difference is 0.000640042189041474.

**Interpretation:** convincing evidence of improving Euclidean rotational agreement. Continuum equality, Lorentzian reflection positivity and general dynamical gravity remain open.

### Gate 1E — Oblique wave

For \(e=\exp(hE/2)\), Cartan's equation gives

\[
\omega^{a0}=\tfrac12 h'(eE)_{a\mu}\,dx^\mu,
\qquad \omega^{0a}=-\omega^{a0}.
\]

The implemented sign is correct. The measured Cartan residual is \(1.5837865268802888\times10^{-10}\).

With \(\operatorname{tr}E^2=2\), the quadratic Einstein-Hilbert action is \(\frac14\int(\partial h)^2\). The single-wave and oblique extraction factors are therefore exactly

\[
\frac4{Vq^2},\qquad
\frac8{V(q_\tau^2+q_x^2)}.
\]

Both pure limits agree with their analytic calculations to relative error below \(8\times10^{-6}\). The oblique TT+ ratio is 1.0489649291225258, with cross/plus 1.0000033929200867.

## Gate 2 — Comoving and material alternatives

**2A — Pass as a finite-resolution discrimination test.** Both twist preparations use the appropriate matched references. I checked the continuum Newtonian identity

\[
\gamma_5=\frac{3C+T}{9C-T}
\]

against all nine saved regulator combinations. The archived overlapping torus targets agree to floating-point precision.

The 5D sweep does **not** establish pure-comoving continuum recovery. At \(N=320,\ a=3.5,\ m=0.8\), compensated CONF/C is 0.4487950500324311 for original twists and 0.4337860679966179 for swapped twists. Here \(q\ell=1.0773462329930223\). Increasing \(a\) alone leaves the geometric resolution unchanged.

**2B — Pass within the specified material hypotheses.**

- The centroid Jacobian correctly includes the normalized star-volume derivative. Its complex eigenpairs exclude ordinary positive-mobility gradient flow at the reference equilibrium. The approximately 48% longitudinal coordinate-wave errors are genuine.
- The archived fluid reconstruction, stationary backreaction and opposite barotropic lapse sign check out. The \(N=240\) incremental \(H_{ss}\) identity residual at \((1.4,0.8)\) is 0.02733671355542.
- The Gaussian mixed-force differentiation and stiffness Schur complement are consistent. The directional finite-difference errors are \(2.802261770298526\times10^{-9}\) and \(7.057527020143409\times10^{-9}\). Fixed \(\kappa=0.02967863823449965\) produces CONF/C of 6.715954924239652 and 6.037861923667195 at \(a=0.6\).
- The spatial-only zero-lapse result follows analytically from the stress-free moment condition. Its reported zero is assigned analytically, rather than independently measured by finite differences.

**2C — Pass as conditional scaling evidence.** The 3D conformal EH extraction coefficient is exactly \(-1\). The Spin(3) generator sign, Magnus commutator ordering and Rodrigues exponential are correct. The measured unitarity error is \(3.3306690738754696\times10^{-16}\).

The normalized gap divided by \(\ell^2\) behaves as follows, rounded for comparison.

| \(a\) | N=64 | N=216 | N=512 |
|---:|---:|---:|---:|
| 1.4 | 0.2733 | 0.6140 | 0.6376 |
| 2.4 | 0.2946 | 0.3039 | 0.2709 |
| 3.2 | 0.2536 | 0.2154 | 0.2062 |

The \(a=2.4,3.2\) ladders support an approximately \(O(\ell^2)\) finite-mesh gap. The \(a=1.4\) coarse interval shows substantial pre-asymptotic behavior. Three single-seed resolutions cannot establish an asymptotic theorem or transfer the scaling conclusion to 5D.

## Audit boundary

The verdict covers the supplied implementation, its mathematical identities, archived cross-checks and recorded measurements. Automatic approval rejected my additional guarded independent continuum quadrature, so I could not independently regenerate every numerical benchmark. I did not rerun the production calculation or inspect imported helper implementations outside the four-file scope. No files were modified.

**Exact clearance scope:** Tier-1 neutral Euclidean finite-mesh physics screen, including the stated conditional refinement evidence. Excludes proven Lorentzian recovery, universal quadratic convergence, 5D Einstein continuum recovery and two-mouth 0PN free fall.

PHYSICS SCOPED CLEAR