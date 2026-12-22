# Sprint 16N — Independent physics audit

**The principal calculations are mathematically sound within their tested scope. However, several conclusions in the docstrings and JSON scope notes exceed what the calculations establish.** I recommend revision before acceptance.

I reviewed the [Python script](research/substructure_gates/tier1/s16n_linear_regge_fan_mirror_and_response.py) and [generated JSON](research/substructure_gates/tier1/results/s16n_linear_regge_fan_mirror_and_response.json) read-only, independently checking the algebra, geometry, numerical results and pass criteria. I did not rerun the computation or modify either file.

| Gate | Assessment |
|---|---|
| 1A — Fold | Scoped clear |
| 1B — Mirror | Algebra clear. RP qualification requires revision |
| 1C — Glue | Clear within the specified gluing model |
| 1D — Weyl | Scoped clear, with numerical qualification |
| 2 — BZ and amplitude | Speed normalization clear. Coverage and positivity claims require revision |
| 3A — EH and Newtonian response | Extraction sound. Exactness and scalar-residue claims require revision |
| 3B — Conformal | Numerical result clear. Physical interpretation requires qualification |
| 4 — Controls | Reported controls triggered correctly. Coverage overstated |

## Gate 1A and 1B — Bloch geometry, folding and reflection

The periodic builder at lines 417–659 correctly implements the flat-background Hessian of the specified action.

- The squared-length Gram derivatives, dihedral derivatives and Regge hinge-volume derivatives have the correct signs and normalization.
- The Schläfli identity justifies the Regge Hessian contribution \(dV\,d\theta\).
- At zero Fan closure defect, the Fan Hessian reduces to the weighted outer product of closure derivatives. The factor \(A_f/(2k)\) correctly accounts for both sides and all cyclic cuts.
- The separate-side bending derivatives are propagated with the correct sign.

The spatial phase convention is also consistent. For the specified \(A_5^*\) Gram matrix,

\[
B_0\cdot q_{\rm sp}=-\frac12\sum_i k_i,
\qquad B_{00}=\frac1{\sqrt2}.
\]

Consequently, the Ward-vector endpoint phase in line 681 and the temporal phase correction in line 694 agree. The glide-cell transformation \(c_2=k_2+k_1\) is correct.

The folded sector acquires \(-i\) because shifting \(k_1\) by \(\pi\) shifts the temporal phase by \(-\pi/2\). The independent covariance calculation corroborates the folded-pencil results. At \(k=0.05,\hat\kappa=0.50\), the two calculations give maximum imaginary parts `0.012994158824627823` and `0.012994158824628786`.

**Qualification required.** Lines 715–722 explicitly retain the positive equal-time covariance eigenspace. The resulting reflection diagnostics therefore concern the selected, gauge-reduced Gaussian sector. The script does not establish positivity of the complete indefinite Euclidean gravitational functional integral.

The mirror identities themselves are convincing. At \(\hat\kappa=0.50\), the JSON reports

\[
\begin{aligned}
\|RJ-XX^\dagger\|_F&=1.7324453994486881\times10^{-13},\\
\|D-X^\dagger JX\|_F&=2.2154283591151565\times10^{-11},\\
\|D_4-D^\dagger D\|_F&=1.6825974558101616\times10^{-11}.
\end{aligned}
\]

The negative inertia of \(D\) is consistent with the indefinite involution \(J\).

## Gate 1C — Exact cubic obstruction

**Clear.** The symbolic proof is correct.

The three orbit classes give

\[
48\frac{\sqrt2}{12}
 \left(-\frac{\sqrt3}{2}\right)^3
+48\frac{\sqrt6}{18}(0)^3
+24\frac{\sqrt6}{18}(1)^3
=-\frac{\sqrt6}{6}.
\]

For a planar reference with \(\psi(0)=0\),

\[
\sin(2\psi)-2\sin\psi=-\psi^3+O(\psi^5).
\]

Hence the two-state logarithmic determinant ratio satisfies

\[
L(t)=\frac{\sqrt6}{6}t^3+O(t^4).
\]

Negative sufficiently small \(t\) violates the required positivity inequality. The numerical data corroborate the sign on both preparations.

Linear Regge gives an identically vanishing logarithmic ratio because the mirror hinge contribution is additive in the two half-deficits. Separate-side Fan contributions cancel in this comparison.

This proves the stated obstruction for unconstrained mirror gluing with compatible factorized weights. The exact coefficient is established at the planar reference. The corrugated preparation supplies numerical confirmation.

## Gate 1D — Weyl form

**Scoped clear.** I found no missing curvature contraction, Bianchi constraint, Fan derivative or required mixed Schur term.

The construction correctly reduces the 55-dimensional symmetric bivector form to 35 algebraic Weyl dimensions and isolates the 19-dimensional time-even subspace.

The restricted Regge derivative accumulation at lines 1101–1104 is defensible. Contributions from exterior simplices are independent of the central displacement and have no interior-edge derivatives. Their curvature-only contribution cancels in the centered displacement difference.

The Richardson normalization is consistent with taking the normal curvature of the reduced quadratic action.

| \(\hat\kappa\) | Negative / 35 | Negative / 19 | Pure spatial Weyl value |
|---:|---:|---:|---:|
| 0 | 8 | 5 | −0.0015543916644536076 |
| 0.05 | 13 | 10 | −0.007261320623286792 |
| 0.25 | 11 | 11 | −0.034430568906416936 |
| 0.50 | 11 | 11 | −0.07470375283392322 |
| 1.0 | 11 | 11 | −0.17572718479167554 |

The explicit negative spatial counterexample is particularly persuasive.

One numerical qualification remains. The final Richardson entrywise change is `5.297683009983234e-08`, while eigenvalues are classified using `1e-7`. An entrywise convergence measure does not certify every eigenvalue classification. Reporting the smallest absolute eigenvalue and a spectral-norm convergence estimate would strengthen the inertia claims. The substantial negative counterexample is well separated from this concern.

## Gate 2 — Dispersion, amplitude and reflection positivity

**The factor of two is correct.** \(D\) advances two elementary normal layers. Accordingly,

\[
v_{\rm eff}
=\frac{-\log|\lambda_D|}
{2B_{00}|q_{\rm sp}|}.
\]

The result measures Euclidean decay energy divided by momentum magnitude. It is a phase-speed diagnostic. A group velocity would require differentiation of the dispersion relation.

The four IR samples support five approximately luminal modes and a substantial separation from the sixth mode.

Three qualifications are necessary.

1. **Numerical positivity.** The `axis1_IR` result has `D4_min = -5.886312463921492e-10` and `D4_gram_err = 1.6896648329622597e-09`. This is compatible with positivity within numerical error. The JSON should explicitly state that tolerance.
2. **Sampling coverage.** The scan contains eight momentum points and four discrete amplitudes. It does not establish positivity throughout the BZ or continuously over \(A_0\in[0,0.08]\). The amplitude sweep occurs at one momentum.
3. **Dispersion interpretation.** The five largest-magnitude eigenvalues are selected independently at each point. Their graviton identity is strongly supported in the IR. The calculation does not track polarization branches through possible UV crossings or establish a uniform UV gap. The `zone_edge` point is a high-momentum sample without a demonstrated exact BZ-boundary condition.

## Gate 3A — Conserved-source EH and Newtonian response

The metric edge integral, diffeomorphism columns, orthogonal complement, cell-volume normalization and Schur complement are correctly constructed for the two tested `diff=0` geometries.

The continuum target is correct. On the four-dimensional transverse tensor space,

\[
K_{\rm EH}h=h-P\,\mathrm{tr}(h).
\]

Its trace eigenvalue is \(-3\), with nine traceless eigenvalues \(+1\). Inversion against a static \(T_{00}=1\) gives

\[
h_{00}=\frac23,\qquad
h_\perp=-\frac13,\qquad
\gamma_5=\frac12.
\]

The measured agreement at \(\hat\kappa=0.50\) is strong.

| Preparation | Momentum | Measured \(\gamma_5\) |
|---|---|---:|
| Planar | Static axis | 0.5000000364674897 |
| Planar | Static diagonal | 0.500003058319661 |
| Mirror | Static axis | 0.5000006309733565 |
| Mirror | Static diagonal | 0.5000033200534911 |

**The principal overclaim occurs here.** Lines 35–38 and 1736–1738 assert exact EH agreement and zero extra scalar residue. The calculation establishes finite-momentum numerical agreement. It performs neither an infrared residue extrapolation nor a pole decomposition capable of proving an exactly vanishing additional scalar residue.

The pure Regge comparison also deserves explicit acknowledgment. The planar \(\hat\kappa=0\) control yields

- `min_abs_Hmass = 5.208222655372907e-07`
- `rel_EH = 6.192633744666808`
- `gamma_5 = 0.3145063672194764`

This comparison lies outside the passing response criteria. It demonstrates that the successful response cannot simply be attributed to every tested Regge preparation.

Two smaller mathematical qualifications apply.

- Line 1401 solves with `K_cons.real`. Inversion symmetry supports this reduction for the tested backgrounds. Reporting the imaginary residual or solving the full Hermitian system would establish it numerically.
- The macroscopic helper would require the additional skew supercell translation \(B_2+B_1\) for `diff=1`. Neither reported Gate 3 geometry exercises that case.

## Gate 3B — Conformal rescaling

The finite-amplitude action calculation and reported signs are consistent.

All eight tested nonzero amplitudes give negative combined actions at \(\hat\kappa=0.50\). At \(\hat\kappa=1\), the positive-\(\lambda\) Regge-plus-Fan action changes sign between `0.05` and `0.10`.

The deformation is a legitimate discrete vertex-conformal probe. It supplies evidence consistent with the Euclidean conformal-factor problem. It does not establish global unboundedness or prove that the conformal instability is harmless to the interacting quantum theory.

The JSON claim that this sign “does not affect the physical conserved-source graviton propagator” should be restricted to coexistence with the measured linearized EH response. The negative trace component actually participates in producing the correct conserved-source tensor structure.

The regulator scaling is **correct**:

\[
\boxed{\kappa_{\rm phys}=a\hat\kappa}.
\]

Fixed lattice coupling therefore sends the corresponding physical coefficient to zero as \(a\to0\).

## Gate 4 — Controls and pass criteria

All four reported MUST-FAIL controls trigger with the stated signs. The two independent star-versus-Bloch comparisons are excellent, with relative errors `2.5677759842795132e-15` and `1.3989352759797624e-15`.

The pass criteria nevertheless under-enforce several advertised conclusions.

- Gate 1B does not require the reported \(D\) Hermiticity, \(J\) inertia, or all three intermediate reflection-factorization residuals.
- Gate 2's amplitude criteria omit explicit \(RJ\) Hermiticity and \(D_4\) minimum-eigenvalue checks.
- Gate 4 does not independently test the exact Ward identity advertised in its header.
- The planar folding MUST-FAIL control reuses the analytically imposed \(-i\) phase. The separate Gate 1B covariance calculation provides the meaningful independent corroboration.
- The Gaussian covariance calculation uses finite Fourier quadrature. Its description as “exact Fourier-projected” should be qualified.

These discrepancies do not invalidate the successful numerical observations.

---

**Review disposition:** Retain the geometric builder, cubic proof, Weyl counterexample, transfer normalization, finite-momentum EH measurements and conformal scan. Revise the RP, exactness, scalar-residue and sampling claims, and align the physics pass criteria with the advertised conclusions.

No files changed. No commits created.

**VERDICT: REVISE — The core algebra and reported scoped numerical results are credible. Exact Gaussian RP, exact EH recovery, zero additional scalar residue, continuous BZ/amplitude coverage and conformal-sector harmlessness are insufficiently established as currently stated.**