# Sprint 2 blind physics audit

| Sprint | Verdict | Decisive finding |
|---|---|---|
| S2A | **PHYSICS BUG FOUND** | Invalid slab-survival and EM-window conclusions despite sound underlying determinant algebra. |
| S2B | **PHYSICS BUG FOUND** | Wrong sign in the Sturm–Liouville potential invalidates the reported stability spectrum. |
| S2C | **PHYSICS BUG FOUND** | The helicity observable vanishes identically at equilibrium. Dynamical slab survival is overclaimed. |

## S2A — Disordered slab and EM

- **Cubic control is insufficient.** The AP5 mesh is correct, but \(M=2\) has only one minimum, and \(M=4\) gives \(\Delta_M=-0.0030901902\). Neither matches the disordered \(L=2.70\) box. The control establishes that the sampled ordered lattices lack the large positive enhancement. Disorder-dependent finite-volume effects remain unresolved.
- **1D solver algebra passes.** The linear subtraction has the correct sign and equalizes endpoint energies, although it shifts the actual stationary minima. Width between half-height crossings and two sites near \(\phi_M\) cannot establish a plateau. The approximate \(\sqrt{c_2}\) width scaling is consistent with ordinary kink broadening.
- **5D slab unsupported.** Both runs hit the imposed 14-iteration ceiling. For \(c_2=0.25\), the central bins progress through \(-1.1877,-0.4809,+0.3958,+1.3196\). This is a smooth crossing with no resolved plateau. The free interval is only \(9.1174\) pitches, for which even a linear ramp gives \(D=4.5587\), essentially the measured **4.556**.
- **EM operator passes.** Peierls phases, VR2 Wilson term, \(H^\dagger H\), determinant multiplicities, Richardson differentiation and \(Z=2\Gamma''\) are consistent. The pure-gauge null is convincing. The broken control injects arbitrary non-gradient contamination rather than testing midpoint quadrature specifically.
- **EM interpretation fails.** Probe 58H supports the coarse-AP5 explanation, but different masses and box parameters prevent exclusive attribution. Negative bulk stiffness cannot establish a conventional confining Wilson coupling. The cubic plaquette conversion is also uncalibrated on Voronoi geometry.

**Fatal verdict logic:** `s2a:347–350` declares the combined EM/slab window open solely from any passing 1D width test, regardless of the EM results or 5D relaxation.

## S2B — Vacuum offset and gravitational stability

**Critical algebraic error at `s2b:226–233`.**

Writing \(s=\phi''/\phi'\), \(r=s-A'\), the implemented parent equation is correct,

\[
\psi''-2r\psi'+q\psi=-m^2e^{-2A}\psi,
\qquad q=4A''-4A's.
\]

Substitution of \(\psi=e^{\int r}u\) gives

\[
\boxed{V_{\rm correct}=r^2-r'-q}
\]

The script uses **\(r^2+r'-q\)**. The mixed Einstein constraint in line 125 is also incorrect. In these conventions it is
\[
\psi'+2A'\psi=-\frac{K}{3M}\phi'\delta\phi .
\]

See [Csáki, Graesser and Kribs, equations 3.12 and 3.17](https://arxiv.org/pdf/hep-th/0008151#page=8), with their opposite warp-exponent convention.

- The zero-mode identity acquires an erroneous \(2r'u_0\) term. Its residual **0.005681573107503699** cannot be dismissed as interpolation noise. The separate background EOM residual **0.0030738414891392533** could arise from reconstruction and differencing.
- **Withdraw \(m_0^2=0.00015170469493881467\)** and the breathing-mode identification. The formal zero solution is nonnormalizable, and finite-box Dirichlet eigenvalues alone cannot establish a physical bound state.
- **Independent encouraging result.** Setting \(S=s+A'\), the corrected operator factorizes as
  \[
  \mathcal L=(-\partial_w+S)(\partial_w+S)-2A''.
  \]
  Since \(A''=-K\phi'^2/(3M)\le0\), this supports nonnegative scalar spectrum under appropriate boundary conditions. The numerical mass remains invalid.
- **Both centerings pass.** The reported \(\ell_s/H_{\rm grad}\) values are **582.2017918824527** and **694.6712213840864**, respectively. The latter follows the earlier V2B scalar-centered convention.
- **Spin imbalance did not close.** The saved result says `solved: null`. At \(\delta_s=0.50\), a barrier becomes positive, which is insufficient for shooting closure. The scan never enters its mismatch search because `ds_hi` remains null.
- **Spectator mechanism passes as a fitted offset.** \(M_{\rm spec}=0.36433729043484114\) reproduces \(C_*\) by construction. It remains an independently unspecified mass parameter. No predictive vacuum-energy selection has been demonstrated.

## S2C — Gauge localization and backreaction

**The helicity test has a fundamental observable error** (`s2c:65–80,123–124`).

The connected free-energy derivative and factor \(2/V_4\) are correct for the specified cosine source. However, that source is an exact periodic lattice curl. Choose periodic \(a(t)\) satisfying

\[
a(t+1)-a(t)=\alpha\cos(2\pi t/L).
\]

Changing integration variables \(U_1(t)\rightarrow e^{ia(t)}U_1(t)\) absorbs the entire source while preserving Haar measure. Consequently,

\[
\boxed{\langle S''\rangle-\operatorname{Var}(S')=0}
\]

in **every equilibrium phase**, including uniform Coulomb.

- The observed **−4.4107** and **+29.2069** are sampling/cancellation errors around an identically zero observable. The expected \(20/14\) ratio is invalid. A nontrivial global flux twist is required.
- **Equilibration fails.** Hot/cold monopole densities \(0.0252025/0\) and plaquettes \(0.86514/0.91752\) demonstrate substantial preparation dependence.
- **Localization unresolved.** Unweighted \(\sin\theta_{12}\) bulk fluctuations plausibly dominate the padded correlator. The leading eigenvalues \(0.152615,0.110723\) show weak separation. Independently diagonalizing both time slices also invalidates a clean single-mode energy interpretation.
- **Dynamical survival fails.** All three preparations give the identical core-count history `[6,6,4,4]`, including the supposed cubic must-fail. The disordered \(N=385\) central profile is \(-0.559,-0.168,+0.168,+0.559\). Its discrete gradient force alone at the negative central site is approximately \(+5.29\), confirming substantial remaining motion.
- **Additional model errors:** the imposed polynomial has \(V''(0)=0\), its barrier maximum occurs at \(u=1/2-3\Delta_M/(2A)\), and the disordered barrier input \(0.0150\) disagrees with S2A's \(0.004702\). Both models reuse cubic EM couplings. Positive gauge free energy and positive \(\Delta_M\) both penalize the middle phase.

**Bottom line:** retain the disordered homogeneous potential measurements, finite-field EM responses, background hierarchy estimates and fitted spectator offset. Withdraw all three affirmative slab, stability-spectrum and photon-localization claims pending corrected tests.

Read-only audit of the six supplied files and their relevant operator dependencies at HEAD `60035cd1b`. The Sprint 2 files are untracked. No simulations rerun, files modified or commits created.