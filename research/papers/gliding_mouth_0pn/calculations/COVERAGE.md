# Scope of the hardened CAS supplement

These are two implementations by the same author, not independent review legs, Lean proofs, or proofs that the constitutive laws describe a physical medium. Inputs remain the manuscript's stipulated action kernels and support laws. The previous 19-check versions and their results are preserved at commit `304224b6`; the hardened scripts address the verification shortcuts identified in the user-supplied Gemini adversarial audit. Its verdict, “Mathematical & physical correctness: PASS (0 errors found),” describes that audit's reported scope, not formal two-leg clearance of this revised version.

| Check group | Starting object and computation | Boundary of the check |
|---|---|---|
| Carrier and rim inertia/stress | Exact Appendix A angular integrands with live longitudinal shape; differentiate before rest substitution and angular integration | Differentiation under the integral is used in the regular positive-shape, subsonic neighborhood. No hand-expanded integrands. |
| Contracted profile | Substitute `u^2=c^2(1-h^2)` into each exact kernel; verify the carrier antiderivative and its endpoints | `h` denotes the manuscript's `s`, with `0<h<=1`. This is the pulled-back action, not fixed-shape canonical momentum. |
| Confined mode | Verify the radial Laplacian, Dirichlet boundary, removable origin, and boundary terms for `sin(pi*r)/r`; evaluate the full norm and gradient integrals by integration by parts and angular integration | Ground-mode identification uses the stated spherical Dirichlet problem. This does not establish the entire deformed spectrum or full shape stability. |
| Arbitrary eigenvalue response | Differentiate the action containing an unspecified `lambda(b)`; then insert the computed Hellmann–Feynman quotient | Local differentiability and a simple eigenmode branch are assumptions. The mass is explicitly independent of `lambda''(1)`. |
| Family closure | Radial stationarity/Hessian, virial cancellation of shape derivatives, equal-speed inertia, compactness, and four unequal-speed mass deviations | Common constitutive laws remain imposed; this is not arbitrary-composition equivalence. |
| Two-body potential | Invert the live monopole-mutual capacity matrix; differentiate with respect to each radius and inverse separation | The exponentially small Gaussian mutual tail is omitted, as in the manuscript's radial reduction. Capacity denominators must be nonzero. |
| Envelope relation | Solve radial stationarity through second order in `x=1/d`; independently form the total and partial force derivatives; compare every term through `x^4` | Formal local expansion near positive isolated radii, not an all-separation or full PDE stability theorem. The isolated radial Hessian is nonsingular. |
| Binding, shielding, monopole | Derive the leading binding/source ratio, relaxed and held-width shielding, and signed `dQ/dd` before squaring it for radiation | No new second-order binding-source claim is added to the manuscript. |
| Exact zero-rim branch | Substitute the proposed radii into both stationarity equations before checking individual intakes | Physical branch requires `(p+q)*x<1`, positive isolated radii and positive drop. |
| Collinear retarded force | Implicitly differentiate retardation and the scalar retarded potential for each observer side; solve the current/retarded separation map to second order | Constant source strength, subsonic velocity, locally quadratic trajectory, and small acceleration parameter. No finite-width, time-varying-intake, jerk, or general-orbit claim. |
| Static rank-one shift | Invert `J-xi*ell*11^T/(4*pi)` and differentiate the resulting force ratio at `ell=1/L=0` | The continuum Green-function shift is supplied as an asymptotic premise. Neither its derivation, the numerical Madelung constant, nor a cutoff error bound is certified here. |
| Outgoing self mass | Evaluate the zero-frequency Gaussian integral | No claim of a complete radiative sector or full causal numerical limit. |

For the retarded-force checks, `beta=v(now)/c_s`, `eps=a*R_ret/c_s^2`, and `enow=a*d_now/c_s^2` use signed acceleration and positive current separation. The observer side is `n=+1` or `-1`. The derived current-separation expansion is

`F/F_static = 1 - 3*enow^2/[4*(1-n*beta)^4] + O(enow^3)`.

The absence of a constant-velocity correction is checked exactly; the acceleration expansion is only local and does not apply unchanged to the observed-intake PDE comparator. All evolution continues to use substrate time.

Every equality emits its computed operand, comparison operand and residual before the zero-residual guard. `verification.json` records the actual execution outcomes and matching check-name inventories; a count alone is not evidence of scientific completeness. No FORM mutation testing or new independent review is claimed.

## Speed and membrane sensitivity extension

The sensitivity revision added 19 checks to the preceding 62 (81 total). The completed 62-check source is preserved under history/cas62/, with its original hashes and results marked superseded in verification.json.

- Speed response is differentiated from the derived sector mass at fixed rest-energy coefficients. Checks cover the general linear combination, zeta=1/2 coefficients, a common fractional shift, the internal fraction for that common shift, and exact radius-independence with common speeds.
- Membrane geometry is computed from the cofactor of diag(h,1,1) acting on the undeformed normal. The resulting area element times the Nambu–Goto normal-velocity factor yields the live-shape kernel before any expansion. Four checks cover this kernel, mass, stress and contracted action.
- Added-area radial support, positive radial Hessian, virial stress cancellation, total inertia and equal-speed Laue closure are checked directly.
- Three checks establish general, no-rim and zeta=1/2 D/M degradation. Two further checks solve radius shifts at fixed support and verify that those shifts leave the leading coefficient unchanged.

This is an explicitly added constitutive sensitivity sector, not a new microscopic derivation or an alteration of the frozen three-sector simulations. The conserved-support expansion treats Q as the unperturbed radius ratio. Its domain requires eta*max(1,Q)/(1+zeta) much less than one. The observed 0.274% historical spread remains from the earlier energy/mass ansatz, not a numerical test of the membrane kernel.

The supplementary periodic_allocation_scaling output is exact grid-size arithmetic followed by decimal display, not an additional physics check or a measured scaling benchmark. The input grid configuration is bundled and hashed. No proposed N=2561 trajectory is run.


## Earlier structural constraint revision (86 equality checks, f41aa494)

Five checks derive G from the common source-to-inertia ratio at arbitrary positive sector speeds, obtain compactness both as the inverse speed-weighted denominator and as 2 E_f/(M c^2), take separate slow-carrier and slow-confined-mode limits with other speeds finite, and obtain the isolated carrier inertia fraction 2/9 at zeta=1/2. These are exact isolated-family identities. The 81-check source/results are pinned to commit 8771b331; the 86-check records are now archived, while active records cover the extended 96-check sources.

The leading binding ratio and monopole formula retain their **equal-speed**, large-separation domain. The manuscript's large-zeta discussion imposes the induced restriction on v_K/c instead of extrapolating the formula outside that domain. No new strong-equivalence or composite-body theorem is claimed.

The separate static_collapse.py target performs deterministic reductions of six frozen endpoint records and conditional SI scale arithmetic; its source, results, input hashes and one guarded execution are bundled. It does not claim independence from the paper authors or produce a new trajectory. The manuscript radius ratio is chi; computational qzero/Q symbols used for the earlier area-sensitivity check still mean the unperturbed radius ratio, not volume intake.

## Option B revision (96 paired equalities)

Ten additions cover rest-energy compactness, exact local monopole-mutual N-body stationarity, the local weak-shielding solution and arbitrary-edge-sum binding identity, conditional Nordtvedt coefficient, uniform-background Gauss law/force factor, and the Gaussian self-response. The response is integrated on the convergent positive imaginary-frequency axis, continued to the outgoing boundary, and split into Dawson real part and damping imaginary part.

The arbitrary-N argument solves a generic local row with arbitrary incident potential, then sums unordered edge weights W and isolated radii S. This is first-order algebra, not empirical generalization from a finite-N sample. The bound-cluster inertia law is an added hypothesis. These checks do not prove capacity monotonicity or microscopic laws.

Ten single-mouth PDE experiments and signal reduction have separate execution manifests. PROBE_METHOD.md specifies constraint Jacobians, external-work accounting, exact Fourier multiplicities and extraction conventions. These are author checks, not independent review legs.


## Uniform-background diagnostic (101 paired equalities)

Five new checks solve for the isotropic quadratic potential coefficient from the uniform-return Poisson source, differentiate its axial force, and obtain the raw inferred-mass shift. The harmonic specialization uses a=-omega^2 X and therefore has a positive apparent-mass shift, +4*pi*R*cs^2/(omega^2*L^3). The quadratic field is the leading local term around the initialized source at X(0)=0. It is not the complete evolving periodic self field. Using D(t)^2 for D(t)D(0) is the leading small-amplitude approximation; the diagnostic retains measured intake. The actual residual after this subtraction is measured from saved trajectories, not forced to vanish by a guard.

The preceding 96-check sources, uncorrected signal summary and renderer are archived byte-for-byte under history/pre_background/. Their successful execution records remain superseded provenance. This revision runs no PDE evolution.

## Cluster tensor refinement (111 paired equalities)

Ten checks derive the local self-energy shifts from the solved radial/drop perturbation, verify each mouth's integrated self stress, and sum self inertia using the arbitrary unordered-edge sum W. The regulated Coulomb convolution -|d|/(8*pi) is verified against its Poisson equation and differentiated twice to obtain every component of the convergent cross-gradient integral. Cross momentum, cross stress, total inertia and their anisotropic equality are checked as full tensors: both operands are printed and the sum of squared real component residuals is guarded. This is the leading monopole-mutual, common-translation result at equal speeds; no full finite-separation, moving-Gaussian covariance or balancing-matter model is supplied.

Stress cancellation is conditional on the energy–stress boost law of a completion. A balancing sector's energy adds E_bal/c^2 unless already included in the stated rest-energy budget. The original 101-check sources and their successful records are preserved under history/pre_refinement/. These are paired author checks, not independent review legs or a formal theorem prover.
