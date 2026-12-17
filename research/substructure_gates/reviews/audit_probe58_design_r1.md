# Probe 58 — Blind adversarial design audit R1

**Overall Design Verdict: `REVISE_BEFORE_GPT_PRO`**

**Severity counts: Critical: 5 | High: 13 | Medium: 6 | Low: 2**

**GCP disposition: HOLD — no expenditure recommended.**  
**P57B disposition: DEFERRED.**

Audited `probe58_v1` against the Probe 57 plan, the R3 referee report, and the scientific record of §§134–135. The baseline under review is `88da1c878`, as identified in the supplied documents.

No repository files were modified, no production computations were launched, no Git history was inspected, and no GCP resources were used. The numerical checks below were small, in-memory Python arithmetic and algebraic counterexamples using `python3 -B -W error`.

One evidence-handling disclosure: the command extracting §135 inadvertently displayed the beginning of the subsequent, differently formatted heading before output truncation. I excluded that material from the audit. I also checked public GCP, SciPy and LAPACK documentation for the infrastructure claims.

---

## 1. Executive assessment

The scientific direction is worth retaining. Several of its proposed mathematical foundations are sound. The locked design, however, cannot establish all the conclusions it promises.

| Component | R1 assessment |
|---|---|
| Periodic optical wave and continuum moment reconstruction | **PASS**, with finite-graph qualifications |
| Bosonic twist-ordering theorem | **PASS** for exact derivatives |
| Separable continuum Dirac benchmark | **REPAIR** spin convention, Fourier projection and regulator treatment |
| Optical winding and convergence experiment | **FAIL** as an identification experiment |
| Fermion geodesic inequality | **PASS** under additional positivity hypotheses |
| Neumann enclosure | **CONDITIONAL PASS** for the log resolvent formulation |
| Disordered topological phase determination | **FAIL** |
| E1 responsive neutral | **VIABLE IN PRINCIPLE**, underspecified |
| E2 range modulation | **VIABLE IN PRINCIPLE**, action and Hessian incomplete |
| Joint-contact evaluator | **FAIL** as a certificate of global feasibility or exclusion |
| Complete R3 closure | **FAIL** |
| GCP capacity and cost model | **FAIL** as a conservative execution guarantee |

The five most consequential findings are:

1. The largest polarization-control geometry has **2,304 sites**, although the plan prices 1,728.
2. The proposed optical averages do not eliminate winding, and the experiment lacks the dense nonlocal reference needed to distinguish sparsity from the material kernel.
3. The proposed real-pole and wall scan cannot determine the claimed topological boundary.
4. The E2 action is insufficiently specified to define its kinetic response. An explicit positive-mass two-site example gives **negative** \(K_J\).
5. Exact derivatives and Brent roots alone cannot certify the continuous joint-contact feasibility problem.

I would retain the research program, revise the mathematical contracts, and submit the resulting `probe58_v2` for verification.

---

# 2. Critical findings

## D1-C1. `A4_Wave8P8` has the wrong number of sites, matrix dimension, memory and cost

**References:** P58 lines 28, 85, 166, 181–186.

The frozen density is

\[
\rho_0=\frac{144}{4^5}=\frac9{64}.
\]

For the proposed geometry,

\[
\mathcal V=8^4\cdot4=16384,
\]

so

\[
\boxed{N=2304,\qquad 4N=9216.}
\]

The listed \(N=1728\) corresponds to density \(0.75\rho_0\), or to a different geometry such as \((8,8,8,6,4)\).

This is simultaneously a scientific confounder and a resource error. Running the listed \(N\) would introduce density variation into the polarization-volume control.

Using the plan's own cubic extrapolation,

\[
t(2304)=17.366(2304/900)^3
       =291.353133056\ {\rm s}.
\]

| Quantity | Locked plan | Corrected |
|---|---:|---:|
| Sites | 1,728 | **2,304** |
| Spin dimension | 6,912 | **9,216** |
| One solve | 123.0 s | **291.35 s** |
| Eleven solves | 1,353 s | **3,204.88 s** |
| Two dense complex arrays | 1.42 GiB | **2.53125 GiB** |
| 32 primary tasks | 12.03 thread-hours | **28.49 thread-hours** |
| Including one-seed second step size | — | **35.61 thread-hours** |

The corrected task exceeds `Wave10` in both memory and time per solve.

**Required repair:** Generate every geometry, site count, density, matrix dimension and resource estimate from one canonical preparation manifest. Reject inconsistent rows before execution. Reprice the corrected geometry or explicitly redesign this control.

---

## D1-C2. The optical experiment cannot identify winding-free dense-kernel physics

**References:** P58 lines 14–18, 31–34, 74–96. Log §135.1.

### The exact winding projector

Write a linear optical coefficient as a Fourier series over boundary holonomies,

\[
C(\tau)=\sum_{w\in\mathbb Z^5}c_w e^{i w\cdot\tau}.
\]

The proposed four-sign average is exactly

\[
\overline C_4=
\sum_{\substack{w_1,w_3\ {\rm even}}}
(-1)^{w_0+w_2+w_4}c_w.
\]

The 32-sign average is

\[
\overline C_{32}=
\sum_{w\in(2\mathbb Z)^5}c_w.
\]

Consequently:

- Four signs retain arbitrary winding in \(x_0,x_2,x_4\).
- Four signs retain double polarization winding.
- Thirty-two signs retain every all-even winding vector.
- Agreement between AP5 and four signs does not bound the remaining contamination.

A direct counterexample is a contribution \(c_{(0,0,0,0,1)}=A\). It contributes \(-A\) to both AP5 and four-sign measurements, yielding an exactly zero primary winding diagnostic.

The existing evidence already demonstrates that this matters. §135 reports, on the same original preparation,

\[
r_{\rm 4sign}=+1.008\pm0.030,\qquad
r_{\rm 32twist}=+1.426\pm0.039.
\]

Those are mean seed ratios. Their discrepancy cannot be dismissed by the apparent stability of the four-sign ratio between polarization sizes four and six.

### The dense limit is itself a different theory

At fixed \(\ell\), increasing density converges toward a finite-range integral operator. It does not produce the local differential operator of T4.

In infinite flat volume, the normalized Gaussian gives the free symbols

\[
w(p)=e^{-\ell^2p^2/2},
\]

\[
L(p)=\frac{2}{\ell^2}(1-w),\qquad
D(p)=i\gamma\cdot p\,w,
\]

\[
R_j(p)=\frac{r_W}{\ell}(1-w)^j.
\]

Thus

\[
Q_j(p)=p^2e^{-\ell^2p^2}
 +\left[m+\frac{r_W}{\ell}(1-w)^j\right]^2,
\]

and

\[
Q_{50}(p)=p^2e^{-\ell^2p^2}
 +\frac{r_W^2}{\ell^2}(1-w)^2+m^2.
\]

These differ from \(p^2+m^2\) even at infinite density. At high momentum the Dirac kinetic symbol decays to zero.

The actual optical calculation must gauge the Gaussian kernel with its straight-link phase. Simply substituting a covariant momentum into the free dispersion is insufficient because covariant derivatives do not commute.

The exact infinite-volume gauged convolution is

\[
(W_A\psi)(x)=
\int d^5z\,P_\ell(z)
e^{i\int_0^1z\cdot A(x+tz)\,dt}\psi(x+z).
\]

For the two waves, define the link amplitudes

\[
u(z,x)=\frac{z_1}{q}
 \operatorname{sinc}\left(\frac{qz_0}{2}\right)
 \sin\left(qx_0+\frac{qz_0}{2}\right)
\]

and \(v\) by \(0,1\mapsto2,3\). Its exact Taylor vertices are

\[
[ f^a g^b ]W_A
=\int P_\ell(z)\,
\frac{i^{a+b}u^av^b}{a!b!}\,
\psi(x+z)\,d^5z.
\]

The Dirac vertices include the additional \(\gamma\cdot z/\ell^2\) factor. These expressions give a direct deterministic momentum-space benchmark through fourth order, including all seagull and Wilson terms.

**There is no algebraic reason for its full quartic ratio to be \(-2\) or \(+1\).** Neither §135 nor P58 supplies its evaluated value at \(q\ell=1.021\to0.408\). I have not performed the additional continuum integral computation in this read-only audit, so I cannot honestly assign a numerical full-determinant curve.

I can establish a specific nonlocal correction even in the simpler dense Gaussian contractible triangle sector. For a Gaussian triangle with projected oriented area \(A\), let \(\Phi(q)\) be its normalized area form factor. Then

\[
r_{\triangle}(q)=
6\frac{\langle A^2|\Phi|^2\rangle^2}
        {\langle A^4|\Phi|^4\rangle}.
\]

Expanding the area form factor and using the Gaussian triangle's centered vertex distribution gives

\[
\boxed{
r_{\triangle}(q)=1+\frac{(q\ell)^2}{9}
+O((q\ell)^4).
}
\]

The leading corrections are approximately \(+0.116\) and \(+0.0185\) at the two proposed extremes. These are leading-order triangle corrections, not estimates of the complete determinant.

The result demonstrates why the uniform triangle ratio cannot serve as the exact finite-wave reference.

**Required repair:**

1. Add eight signs varying \(x_1,x_3,x_4\).
2. Add the matched fifth-axis volume controls \((4,6,4,6,6)\) and \((6,6,6,6,6)\).
3. Compare four-, eight- and 32-sign linear coefficients on paired seeds.
4. Include a finer holonomy quadrature or an explicit bound on surviving even winding.
5. Add a dense Gaussian Peierls benchmark, separate from local T4.
6. Treat residual finite-volume, finite-density, finite-\(q\) and kernel errors as potentially simultaneous.

The four explanations O1–O4 are not mutually exclusive.

---

## D1-C3. P58B.2 cannot determine the actual disordered topological phase boundary

**References:** P58 lines 58, 108, 112–118, 127–128, 200.

The T6 homotopy argument is sound. Its converse is absent.

\[
m>0
\quad\text{or}\quad
m<-2^jr_W/\ell
\]

certifies a trivial homogeneous family. A mass in the intervening range is merely eligible for a nontrivial phase.

### Real poles

For fixed twist,

\[
H(m)=D+R_j+mI
\]

is generally nonnormal. A real eigenvalue of \(D+R_j\) identifies a possible exact singular mass at that twist, subject to numerical verification.

The following inference is invalid:

\[
\text{no resolved real poles at 48 twists}
\Longrightarrow
\text{gapped throughout the twist torus}.
\]

A closing may occur between sampled twists. Moreover, a nearly real eigenvalue is not a certified real eigenvalue; nonnormal conditioning matters.

The R2 scan also stops at \(-3\), while T6's guaranteed deep trivial boundary is

\[
-4r_W/\ell=-4.615384615\ldots.
\]

The proposed range cannot bracket the complete potentially nontrivial R2 interval.

### A clean continuum counterexample to the wall protocol

For an ideal localized massless wall fermion,

\[
s_{\rm wall}^2\simeq
\sum_{\mu=0}^3 k_\mu^2+\Delta_{\rm hybrid}^2.
\]

Under the proposed tangential AP4 condition on lengths four,

\[
|k_\mu|_{\min}=\frac{\pi}{4},
\]

giving

\[
\boxed{s_{\min}\gtrsim\frac{\pi}{2}=1.570796\ldots}
\]

in the local continuum with unit velocity, even when the two faces are perfectly separated.

Changing \(L_4\) cannot remove this tangential momentum floor.

The proposed experiment can therefore miss precisely the ideal wall zero mode it is intended to identify.

### What would establish topology

For a gapped finite twist family one possible diagnostic is the polar unitary

\[
V(\tau)=H(\tau)[H^\dagger(\tau)H(\tau)]^{-1/2}.
\]

A properly normalized five-dimensional winding, where symmetry and regularity permit it, can distinguish connected gapped phases. An appropriate real-space or spectral-flow invariant could serve instead. Its applicability and convergence need a separate mathematical contract.

For a continuous gap certificate, bound the variation within each twist cell,

\[
\sigma_{\min}(H(\tau,m))
\ge
\sigma_{\min}(H(\tau_0,m_0))
-|m-m_0|-\sum_\mu B_\mu|\tau_\mu-\tau_{0\mu}|,
\]

with verified \(B_\mu\ge\sup\|\partial_{\tau_\mu}H\|_2\). Adaptively subdivide unresolved cells.

**Required repair:** Distinguish sampled gap minima, certified finite-torus gaps, detected wall branches, and invariant changes. Feed only a justified boundary bracket into the geodesic analysis. Add periodic tangential twists and small continuous tangential flux sweeps.

Until then, the result must be named a **candidate transition region**, with `m_crit` unresolved.

---

## D1-C4. E2 has no uniquely defined microscopic inhomogeneous action, and positivity fails

**References:** P58 lines 30–39, 59, 128, 202. P57 lines 84–88.

The proposed symmetric pair range is a valid starting point,

\[
\ell_{ij}=\ell_0 e^{\alpha(s_i+s_j)/2}.
\]

But it determines only the Gaussian weights. The original operators also contain explicit powers \(\ell^{-1}\) and \(\ell^{-2}\).

Naively replacing them by sitewise factors on the left generally breaks Hermiticity. Replacing the off-diagonal factors alone can destroy the positive Laplacian structure.

### One mathematically consistent formulation

Define \(d_i=\sum_jK_{ij}\), and use

\[
\langle\psi,L\psi\rangle
=\sum_{i<j}\frac{2K_{ij}}{\ell_{ij}^2}
\left|
\frac{\psi_i}{\sqrt{d_i}}
-U_{ij}\frac{\psi_j}{\sqrt{d_j}}
\right|^2.
\]

Use the corresponding spin-transported expression with coefficient \(r_WK_{ij}/\ell_{ij}\) for \(R_1\). Define

\[
D_{ij}=\frac{K_{ij}}{\ell_{ij}^2\sqrt{d_i d_j}}
U_{h1,ij}(\gamma\cdot e_{ij})U_{h2,ij}.
\]

With reversal-consistent transport, this yields

\[
L^\dagger=L\succeq0,\quad
R_1^\dagger=R_1\succeq0,\quad D^\dagger=-D.
\]

Gauge covariance follows by conjugation at the endpoints.

### The diagonal-cancelling identity survives exactly

For the complete Hessian \(G_{,ij}\),

\[
D_c^2G+D_s^2G-D_1^2G
=\sum_{ij}G_{,ij}
[\cos(q\cdot(x_i-x_j))-1].
\]

This is an elementary quadratic-form identity. It holds for **any twice differentiable action**, including E2.

However,

\[
\partial_i\partial_jW_{ij}\ne0
\]

in general. Off-diagonal second variations survive. The old simplification that the direct second-variation contribution is onsite is unavailable.

For

\[
u_{ij}=\frac{d_g^2(i,j)}{2\ell_{ij}^2},
\]

the geometric-mean rule gives

\[
\partial_{s_i}\ln K_{ij}=\alpha u_{ij},
\]

\[
\partial_{s_i}\partial_{s_j}K_{ij}
=\alpha^2K_{ij}(u_{ij}^2-u_{ij}).
\]

Degree normalization introduces additional derivatives through every incident link.

### Explicit negative-\(K_J\) counterexample

Take the consistent two-site version above with periodic transport, constant

\[
m=1.5,\quad x_B=2.25,\quad
r_W=0.75,\quad\ell=0.65,\quad d=0.01.
\]

The homogeneous log determinant, up to constants, is

\[
L(u)=
2\ln[x_B(x_B+4e^{-2u})]
-4\ln[m^2+2r_Wme^{-u}+d^2e^{-4u}],
\]

where \(u=\ln\ell\).

Direct differentiation gives

\[
L_{uu}=0.2817632713670344>0.
\]

Since \(u=u_0+\alpha(s_1+s_2)/2\),

\[
G_{,12}=\frac{\alpha^2}{4\mathcal V}L_{uu}>0.
\]

Therefore

\[
\Pi(q)-\Pi(0)
=2G_{,12}[\cos(q\cdot d)-1]<0
\]

for a nontrivial wave.

This is a counterexample to universal kinetic positivity, with positive mass, positive scalar operator and exact gauge covariance.

**Required repair:** Freeze the full inhomogeneous action, including diagonal terms, normalization and all prefactors. Implement complete analytic first and second variations. Make independent central-difference and step-halving checks mandatory for both regulators. Measure \(K_J\) and \(K_E\) independently.

---

## D1-C5. The proposed exact joint-contact evaluator cannot certify its stated global conclusions

**References:** P58 lines 60, 138–147. R3-H1–H4.

The stationary equation is correct:

\[
U'=F^{-5/3}s
\left[
\left(2-\frac53s(\ln F)'\right)(c-h)-sh'
\right].
\]

The depth condition is also correct for global minima of specified depth, provided the suprema are attained within the allowed physical domains.

The proposed numerical certification does not follow.

### Missing logical steps

1. Brent's method requires a bracket. It does not establish that every stationary branch has been found.
2. Different contacts can produce different numbers of vacuum pairs.
3. Vacua can appear or disappear at folds where \(U'=U''=0\).
4. Exact values at selected nodes do not certify positivity between them.
5. Failure to locate a witness does not prove emptiness.
6. Equality \(c_-^*=c_+^*\) requires numerical enclosures or justified uncertainties.
7. The barrier \(B_*\) must be the maximum over the physical itinerary of the selected pair.

The plan also omits an explicit requirement that the central extremum satisfy

\[
L'(0)=0.
\]

If \(L'(0)\ne0\),

\[
h(s)=-\frac{L'(0)}s-\frac12L''(0)+O(s),
\]

so the continuous Eq. 4 scan has a one-sided singularity. The R3-M2 out-of-sample tadpole residual makes this a live concern.

**Required repair:** Define the admissible domain, distinguish local from global vacuum requirements, and use verified branch continuation or interval subdivision for contact and itinerary coverage. Permit constructive witnesses directly, but require exclusion certificates for negative conclusions.

Use three outcomes:

- `WITNESS_CERTIFIED`
- `INFEASIBILITY_CERTIFIED`
- `UNRESOLVED`

Retain the stipulated nulls whenever the admissible set is proven empty. Add distinct null reasons for incomplete searches and failed uncertainty replicates.

---

# 3. High-severity findings

## D1-H1. T4 misstates the Clifford spectrum and leaves Fourier aliasing unresolved

**References:** P58 lines 52–54.

For Hermitian Euclidean gamma matrices,

\[
(\gamma_0\gamma_1)^\dagger=-\gamma_0\gamma_1,
\qquad
(\gamma_0\gamma_1)^2=-I.
\]

The eigenvalues are \(\pm i\), not \(\pm1\).

With \(\nabla=\partial-iA\),

\[
H^\dagger H=-\nabla^2+
i\gamma_0\gamma_1F_{01}
+i\gamma_2\gamma_3F_{23}+m^2.
\]

Define

\[
\Sigma_{01}=-i\gamma_0\gamma_1,\qquad
\Sigma_{23}=-i\gamma_2\gamma_3.
\]

These are commuting Hermitian involutions. The proposed term \(-\sigma_{01}F_{01}\) is then correct.

The separable decomposition is valid.

The finite representation requires a further correction:

\[
P_MH^\dagger HP_M
\ne
(P_MHP_M)^\dagger(P_MHP_M).
\]

The discrepancy is the excluded-mode contribution

\[
P_MH^\dagger(I-P_M)HP_M.
\]

A cyclic Fourier implementation additionally wraps the highest mode into the lowest.

**Repair:** Use a noncyclic Galerkin projection or padded Fourier construction. Compare equivalent projected operators. Specify the Bloch integration, transverse momenta, volume normalization and UV-safe log subtraction. Establish convergence of the extracted quartics, including integration and truncation errors.

A fixed odd \(M\) alone resolves none of these issues.

---

## D1-H2. `A2_Mass` confounds dispersion, cutoff and Wilson physics

**References:** P58 lines 15, 72, 81, 199.

At fixed \(q,\ell,a,r_W\), the proposed mass sweep changes

\[
q/m,\quad am,\quad m\ell,\quad mr_W\ell.
\]

For 3A,

\[
Q_1(p)=m^2+(1+mr_W\ell)p^2+O(p^4).
\]

The kinetic coefficient changes from \(1.4875\) to \(2.4625\) across the sweep.

Meanwhile \(am\) changes from \(0.6\) to \(1.8\). The K0 proper-time weight changes substantially. High-momentum Wilson contributions and the boson–fermion balance also change.

**Repair:** Keep the proposed fixed-\(a\) sweep and add a matched-\(am\) column,

\[
a(m)=0.9/m.
\]

This reuses the same eigenvalues. Measure dispersion and spin response at each mass and density instead of borrowing the baseline values. Compare both regulators with their own continuum and nonlocal references.

---

## D1-H3. The optical design lacks an identifiable joint low-wave/high-density regime

**References:** P58 lines 78–96.

The lowest \(q\ell\) measurement is at baseline density. The highest density measurement is at the largest primary momentum.

These measurements do not identify a joint limit.

For example, a response containing

\[
r(q,\rho)=r_\infty+Aq^2+B/\rho+Cq^2/\rho
\]

cannot generally be reduced to independent mass, density and wavelength effects from the proposed one-dimensional cuts.

Also, `Q_50` is absent from `Wave8P8` and `Wave10`, although the classification explicitly demands the latter across operators.

There is a further problem: increasing density at fixed \(\ell\) increases weighted coordination. It does not remove kernel nonlocality. Baseline expected weighted degree is approximately

\[
\rho_0(2\pi)^{5/2}\ell^5=1.6146522.
\]

Even at \(3\rho_0\) this is only approximately \(4.84\).

**Repair:** Introduce at least a small crossed design with two shared momenta and two shared densities, and require a common operator set for any cross-operator conclusion. Rename `STUCK_POSITIVE_MIXED` a finite-design result unless the missing limit is independently controlled.

---

## D1-H4. The optical gates permit false equivalence and selected significance

**References:** P58 lines 67–70, 88–96.

The statement

> within 2 SE or below 5%

permits arbitrarily uncertain measurements to pass equivalence.

For example, a \(40\%\) shift with \(30\%\) SE satisfies the first alternative.

The same problem affects plane isotropy. A simple plane relabeling on the same graph can also amount to exchanging \(f\) and \(g\), providing no independent isotropy evidence.

There are additional gaps:

- `G_A0` is absent from the classification predicates.
- The `G_A1` shift test omits \(C_{04}\).
- Selecting the “best” regime creates post-selection inference.
- `SINGLE_CONE_CONSISTENT` is a subset of the opposite-sign result.
- Some results satisfy no classification.
- The confidence level of the jackknife ratio interval is unspecified.

At \(n=4\), the two-sided 95% Student critical value is approximately \(3.182\), substantially larger than two.

**Repair:** Freeze primary contrasts and one primary preparation per claim. Require simultaneous equivalence intervals inside predefined margins, with multiplicity control for the relevant family. Use a fixed classification hierarchy and a catch-all unresolved outcome.

---

## D1-H5. The 11-point stencil does not yet define an auditable measurement of both SD channels

**References:** P58 lines 47–50, 67–70, 89–93.

On a single disordered graph, simultaneous field reversal permits

\[
S_4=C_{40}f^4+C_{31}f^3g+C_{22}f^2g^2+
C_{13}fg^3+C_{04}g^4.
\]

Hence both ray coefficients are necessary:

\[
SD_\pm=C_{40}+C_{04}+C_{22}
\pm(C_{31}+C_{13})
\]

when expressed in the same coefficient convention.

The raw difference \(S(h,h)-S(h,-h)\) also contains the allowed quadratic cross term \(2C_{11}h^2\).

The exact 11 nodes, their weights, their Richardson orders, and the mapping of odd mixed coefficients through wave reconstruction are absent.

The synthetic controls contain no odd mixed terms, so they cannot reveal this defect.

**Repair:** Publish the stencil matrix, rank and truncation order. Inject independent \(fg\), \(f^3g\), \(fg^3\), sixth- and eighth-order polynomials. Verify both SD channels separately. Distinguish raw wave-ray observables from reconstructed uniform-field ray coefficients.

Require a step-size comparison on a prespecified seed subset in every decision-critical regime, with absolute tolerances near zero.

---

## D1-H6. Ratio-of-means jackknife intervals remain vulnerable at four seeds

**References:** P58 lines 69–70, 92–95.

Let

\[
X=C_{22},\qquad Y=(C_{40}+C_{04})/2.
\]

The primary ratio \(\bar X/\bar Y\) is preferable to averaging unstable individual ratios for this estimand, but it can still become singular.

Instead of relying exclusively on jackknife standard errors, use the paired Fieller confidence set

\[
(\bar X-r\bar Y)^2
\le
\frac{t_{\nu}^2}{n}
(s_X^2-2rs_{XY}+r^2s_Y^2).
\]

When the denominator is insufficiently resolved the confidence set may be unbounded. That is a legitimate unresolved result.

The most stable optical tests are linear:

\[
D_{\rm cone}=X+2Y,\qquad
D_{\rm area}=X-Y.
\]

**Repair:** Require a denominator confidence gate and report Fieller sets alongside jackknife estimates. Apply paired inference to both linear residuals, SD channels and pure imbalance. Four-seed results should remain exploratory unless the resulting simultaneous intervals are decisive.

---

## D1-H7. The Neumann enclosure has an unproved regulator extension and may fail near the proposed endpoint

**References:** P58 lines 55–57, 107–108. Log §135.2.

For the log action, let \(G=H(t)^{-1}\). Then

\[
H(t+\delta)^{-1}
=\sum_{n\ge0}(-\delta)^nG^{n+1},
\]

and

\[
\|G\|_2\le\|G\|_{S_4}
=\left(\sum_i\sigma_i(G)^4\right)^{1/4}.
\]

The two-resolvent product has \(n+1\) terms at order \(n\), giving

\[
\sum_{n=p+1}^\infty(n+1)z^n
=\frac{z^{p+1}[(p+2)-(p+1)z]}{(1-z)^2}.
\]

At \(p=4\), the stated rational factor is correct:

\[
\frac{z^5(6-5z)}{(1-z)^2}.
\]

The prefactor \(2\|G\|_F^2/(\mathcal Vq^2)\) is justified for the log difference when the paired sine/cosine insertion is combined using its unitary phase representation.

However:

- This does not prove the same enclosure for the K0 Hessian.
- A fixed 16-cell subdivision cannot guarantee \(z<1\).
- A cell reaching a genuine singular endpoint cannot satisfy the ordinary convergent resolvent expansion through that endpoint.
- A finite set of complex-step comparisons cannot prove a remainder bound.
- The Poincaré argument requires nonnegative fermion slot cost on the traversed interval.

**Repair:** Derive the K0 enclosure separately. Use adaptive mass cells, verified lower bounds and one-sided truncated intervals before a singular endpoint. Report unresolved coverage explicitly. Recompute the entire enclosure and integral inside each coupled uncertainty replicate.

---

## D1-H8. P58B.1 does not isolate the infrared kinetic or metric limits

**References:** P58 lines 103–110. R3-M1.

The same-graph harmonic experiment is a useful improvement. But two momenta determine a two-parameter fit

\[
\frac{\Pi(q)-\Pi(0)}{q^2}=K_J+cq^2
\]

with zero residual degrees of freedom.

It cannot test the neglected \(q^4\) correction to this quotient. In addition, the four-sign average varies an arbitrary pair of tangential axes while the scalar wave propagates along \(x_4\). The choice needs justification and a normal-axis boundary control.

The three-density ladder does not by itself demonstrate stabilization. Two consecutive drift estimates must be tested against a predefined acceptable physical error.

**Repair:** Use the overlapping \(q=\pi/2\) and \(q=\pi/3\) harmonics across the compatible volumes, including the third harmonic on `BoxL12`. Add multiple directions, a predefined drift equivalence test, and candidate-specific IR eligibility.

---

## D1-H9. The measured two-slot metric threshold is correct, but its proposed test cannot certify exclusion

**References:** P58 lines 59, 109–110.

For a positive-definite metric,

\[
|d\ln Z|\le
\sqrt{\nabla\ln Z^TG^{-1}\nabla\ln Z}\,ds_G.
\]

The proposed numerical threshold checks:

\[
d_{\max}=\sqrt{6/394.835}
=0.12327295407479572,
\]

\[
\boxed{\frac{2\ln2}{d_{\max}}
=11.245730026707708.}
\]

The problem is supremum estimation.

A grid maximum is a lower bound on the continuous supremum. A measured maximum below 11.2457 cannot exclude a larger value between nodes. Near a small eigenvalue of \(G\), the inverse can generate arbitrarily sharp peaks.

Furthermore, a point above threshold supplies only a necessary opportunity. It does not construct the required path.

**Repair:** Specify the grid, useful physical region, exact derivatives of both \(T\) and \(Z\), lower eigenvalue margins, interpolation error and adaptive upper bounds. Distinguish fixed-\(q\) metric results from the IR metric. Rebuild the metric for E2, which introduces additional derivative and cross terms.

---

## D1-H10. The wall width, localization and chirality tests cannot establish a chiral phase

**References:** P58 lines 115–118, 200.

The nominal \(\delta_w=0.65\) equals the Gaussian range. At baseline density,

\[
\rho_0^{-1/5}\simeq1.48,
\]

so the wall is thinner than a typical five-dimensional grain spacing.

The tanh profile's values match at the periodic seam, but its derivatives generally do not. Use a genuinely smooth periodic profile or periodic image construction.

The hybridization estimate also overlooks the smaller interior gap and the actual localization velocity. A bound based exclusively on \(m_{\rm out}=1.5\) does not control tunneling through an interior with \(|m_{\rm in}|=0.1\).

The chirality criterion requires care:

- \(\gamma_4\) is appropriate as four-dimensional tangential chirality up to the Clifford orientation convention.
- Finite-width hybridized modes need not have expectation \(\pm1\).
- Singular vectors in a nearly degenerate subspace can mix arbitrarily.
- Right and left singular vectors must be identified separately.

A bulk-extended state scales approximately as \(1/N\), while a wall-localized but tangentially extended state scales as the inverse tangential area. With fixed tangential box and increasing \(L_4\), the latter can look like an \(O(1)\) localized state.

**Repair:** Use face projectors, projected chirality matrices within the low-mode subspace, tangential participation, flux-dependent dispersion, a wider-wall control, and independent bulk comparisons. Two normal lengths do not establish exponential scaling.

---

## D1-H11. E1 is not killed by positive neutral mass, but its advertised linear feasibility is incomplete

**References:** P58 lines 127, 201. P57 lines 53–57.

The earlier Wilson obstruction requires

\[
-m_{n0}\le m_n(s)\le m_{n0},
\qquad x_{Bn}(s)\ge x_{Bn}(0).
\]

Strict positivity \(m_n(s)>0\) does not imply the upper bound.

### Explicit positive-mass counterexample

Take two sites separated by one, with normalized \(W_{12}=1\), constant scalar mass slot, \(\ell=0.65\), \(r_W=0.75\), and

\[
m_n(s)=0.6+0.1s^2.
\]

For the log determinant, define

\[
P(m)=m^2+2(r_W/\ell)m+\ell^{-4}.
\]

The fermion action is \(-4\ln P(m)\) up to constants. Then

\[
h_{0n}
=\frac{0.8(0.6+r_W/\ell)}{P(0.6)}
=0.1909816022612049,
\]

while

\[
h_n(1)=4\ln\frac{P(0.7)}{P(0.6)}
=0.19175563944284943.
\]

Thus

\[
\boxed{h_n(1)>h_{0n}>0.}
\]

The map remains positive and the boson mass slot is constant. This disproves the stronger proposed neutral no-go.

It does not prove that E1 survives the complete wall criteria.

### Actual feasibility restriction

For fixed neutral maps,

\[
L'_c(0)+\lambda L'_n(0)=0
\]

normally determines a unique \(\lambda\), unless both derivatives vanish. The same \(\lambda\) must satisfy both exterior inequalities.

At fixed exterior trial points those inequalities are linear. Optimizing the exterior locations, Einstein-frame minima, \(T\), kinetic excursion and joint contact is not a linear feasibility problem.

**Repair:** Freeze explicit charged and neutral mass maps, scalar maps, domain, tadpole calibration and multiplicity normalization. Include one rising quadratic positive-neutral map. A strictly linear positive mass map requires a bounded itinerary. Test continuous \(\lambda\) feasibility separately from allowed microscopic multiplicities.

---

## D1-H12. The proposed primitive archive cannot independently reconstruct all scientific claims

**References:** P58 lines 145–149. R3-C1, H5, M1–M4.

The listed primitives omit measurements needed for the claimed independent validation, including:

- Raw stencil actions and step sizes.
- Individual twist gaps and singular-vector observables.
- Calibration measurements and fitted parameter reconstruction.
- Exact \(T'\), \(T''\), \(Z'\) or data sufficient to reconstruct them.
- Neumann polynomial coefficients, mass cells, norms and remainders.
- The stationary branch search and continuous positivity coverage.
- Separate kinetic contributions and directional measurements.
- Reference solver statuses and discretization diagnostics.
- Independent multiplicity and contact scaling.

There is also an error in the example shared-preparation identity. Equal `(box, seed, op, mass, reg)` does not imply equal \(K_J\).

For local mass maps,

\[
K_J=(x'_B)^2\kappa_B+(m')^2\kappa_F.
\]

Two preparations with identical masses but different slopes can correctly have different \(K_J\).

**Repair:** Define a canonical preparation identity incorporating all background parameters, derivative directions, maps, slopes, geometry, twists, momentum, normalization and species. Reconstruct derived quantities from the lowest retained measurement level.

A rehashed, internally consistent set of invented primitives cannot establish its own authenticity. Independent replay or externally anchored provenance is necessary for that stronger claim.

---

## D1-H13. The resource model does not justify the claimed wall time or RAM ceiling

**References:** P58 lines 155–192.

The detailed recalculation appears in §6 below.

The headline defects are:

- Worker caps are ignored when converting thread-hours to wall time.
- The second optical step size is inconsistently counted.
- `A3_Dens` is undercounted.
- `Wave8P8` is incorrectly dimensioned.
- The B-stage measurement inventories are unspecified.
- Peak matrix storage is treated as complete process RSS.
- Measured local throughput is assumed to be a conservative cloud rate without a simultaneous-worker benchmark.

The proposed \$50 allocation may still be sufficient for a redesigned suite. The stated \$11.34 estimate is unsupported.

---

# 4. Medium-severity findings

## D1-M1. T3's exact theorem requires an estimator-error qualification

For positive \(x_B\), the proposed positive proper-time expansion establishes the boson ordering for exact quartic derivatives. Each even quartic loop weight has a common sign and the real twist multiplies it by \(\pm1\).

The same reasoning extends to the field-dependent log contribution.

Richardson extrapolation uses signed weights. It does not inherit the loopwise positivity theorem exactly.

**Repair:** Apply T3 with a quantified derivative error allowance. Near equality, distinguish an inconclusive numerical comparison from a theorem violation.

---

## D1-M2. T5 and T7 need explicit positivity and normalization hypotheses

The scalar positivity argument is sound for local mass insertions. For both regulators, \(\phi''''\le0\) gives the required concavity of \(\phi''\). Doubly stochastic eigenbasis overlap weights establish the relative Hessian inequality.

The hyperbolic distance calibration is also correct:

\[
\left|\nabla\operatorname{asinh}
\frac{X_*-X}{Y}\right|=\frac1Y.
\]

Using §135's log inputs independently gives

\[
\frac8{\sqrt3}\operatorname{asinh}
\left(\frac{\sqrt3(0.0350522)}
{4\sqrt{0.01910287}}\right)
=0.5062055441380261.
\]

For the responsive-neutral tilt,

\[
\frac6{394.835}
-\frac43\ln^2(1.0833)
=0.0066603409161711535.
\]

Its square root is

\[
0.0816109117469665.
\]

The latter bounds \(\sqrt{A_c^2+A_n^2}\), not the squared sum.

**Repair:** Define \(A_c,A_n\), including multiplicities and total \(T\). Require nonnegative separate costs before using this decomposition. A positive total \(K_E\) alone does not establish the sectorwise lower bound.

---

## D1-M3. The must-fail controls are insufficiently frozen

**References:** P58 lines 124–126.

`E0b` gives the fermion mass map but does not fully specify the original \(x_B\), calibration, reference seeds and normalizations.

`E0c` leaves \(b\) unspecified. The prior reported engineered central stationary point was approximately \(+0.0014\), so exact central stationarity must be independently established.

The quoted geodesic numbers in §135 were established for a particular pooled four-seed preparation. They cannot automatically be required from a six-seed replacement, a different momentum or both regulators.

**Repair:** Separate exact historical replay fixtures from new generalization experiments. Freeze every parameter and distinguish analytic inequalities from numerical regression targets.

---

## D1-M4. Safe JSON parsing needs a complete failure contract

**References:** P58 lines 145–148. R3-H5.

Rejecting NaN, duplicate keys and oversized integers is necessary. Additional negative tests should include:

- `1e999` and nonfinite derived arithmetic.
- Boolean values in numeric fields.
- Invalid array dimensions and missing seeds.
- Duplicate physical preparations with distinct textual keys.
- Missing or extra jackknife replicates.
- Negative uncertainties and negative singular values.
- Degenerate denominators and zero reference scales.
- Invalid Unicode, malformed JSON and excessive structural nesting.
- Contradictory embedded scope or verdict claims.

**Repair:** Validate structure and scalar domains before any scientific arithmetic. Enclose parsing and reconstruction in the same controlled failure path. Require a nonzero error exit for every rejected archive.

---

## D1-M5. Checking `.success` does not complete R3-M5

**References:** P58 lines 35, 60. R3-M5 and §4.1.

The previous contraction argument used specific link displacements, wavevectors and amplitude bounds. It must be checked against the actual new TT preparations.

The first-order Magnus approximation has an observed \(O(\epsilon^2)\) Hessian residual. Solver success alone supplies no error ceiling.

**Repair:** Require BVP/IVP success, residual bounds, mesh convergence, transport reversal, Clifford consistency and amplitude extrapolation against independent reference measurements. Preserve the distinction between exact algebra and finite-order transport.

---

## D1-M6. The operational cost safeguard conflicts with the standing no-deadline instruction

**References:** P58 line 191.

The design proposes a ten-hour forced deletion. The standing project rule excludes deadlines unless specifically authorized for that run.

There is also no protection here against aggregate spending from multiple instances or repeated launches. The quoted \$21 covers ten hours of compute at the assumed rate for one VM. Disk and other charges require separate accounting.

**Repair:** Resolve the billing safeguard explicitly before launch. Use a single-instance execution ledger, completion-triggered shutdown, durable progress and project-wide spend accounting. Any hard duration limit requires the user's specific authorization.

---

# 5. Low-severity findings

## D1-L1. Broken theorem cross-references and inconsistent precision

T4 refers to T7's exact single-cone limit, but P58's T7 addresses range modulation and metric bounds.

Also, \((6,6,6,6,6)\) at the frozen density has

\[
N=1093.5.
\]

Choosing 1,094 is reasonable only with the actual realized density recorded.

**Repair:** Correct theorem identifiers and freeze the noninteger site-count rounding policy.

## D1-L2. Several labels overstate what the measurements establish

Examples include `Exact Real Poles`, `All-Twist Gaps`, `Winding-Kill`, `True m_crit` and `Tamper-Proof`.

**Repair:** Reserve these descriptions for certified results. Use sampled, bounded, conditional and reconstructed terminology as appropriate.

---

# 6. Detailed GCP arithmetic and capacity audit

## 6.1 Single-worker timing table

The first five rows are treated as supplied measurements. I cannot independently verify their provenance from the authorized evidence.

Multiplication by eleven gives:

| \(N\) | Seconds per solve | Seconds per stencil | Two complex arrays, MiB |
|---:|---:|---:|---:|
| 144 | 0.071 | 0.781 | 10.125 |
| 324 | 0.844 | 9.284 | 51.258 |
| 486 | 2.735* | 30.080 | 115.330 |
| 576 | 5.098 | 56.078 | 162.000 |
| 648 | 6.482* | 71.300 | 205.031 |
| 729 | 9.024 | 99.264 | 259.493 |
| 900 | 17.366 | 191.026 | 395.508 |
| 972 | 21.876* | 240.638 | 461.320 |
| 1,296 | 51.9 | 570.9 | 820.125 |
| 1,458 | 73.832* | 812.152 | 1,037.971 |
| 1,728 | 123.0 | 1,353.0 | 1,458.000 |
| 2,025 | 197.8 | 2,175.8 | 2,002.258 |
| **2,304** | **291.353*** | **3,204.884** | **2,592.000** |

\* Cubic extrapolation from the 900-site timing.

The original cubic extrapolation is broadly consistent. Its application to the wrong geometry is the larger problem.

## 6.2 Optical shard reconstruction

I used one shard per seed, twist, operator, harmonic, mass and step-size combination, with eleven solves per shard. The second step-size column assumes one complete seed per preparation. Shared identical calculations could reduce the totals, but must be explicitly deduplicated in the manifest.

| Work package | Primary fermion shards | Additional \(h=0.08\) shards | Primary thread-hours | Including cross-check |
|---|---:|---:|---:|---:|
| A1 Pol4 + Pol6 | 990 | 192 | 1.193 | 1.461 |
| A1 Pol8, full second orientation | 180 | 30 | 2.804 | 3.271 |
| A2 Mass | 384 | 96 | 5.789 | 7.237 |
| A3 Dens, including baseline | 312 | 60 | 16.250 | 20.129 |
| A4 Wave6 + Wave8 | 288 | 48 | 26.807 | 31.274 |
| A4 Wave8P8, corrected | 32 | 8 | 28.488 | 35.610 |
| A4 Wave10 | 64 | 16 | 38.681 | 48.351 |
| **Total** | **2,250** | **450** | **120.012** | **147.333** |

These totals exclude bosonic solves, triangle controls, additional dispersion measurements and the new required controls.

### Row-by-row disposition

**P58_0:** `0.05` thread-hours on one serial shard is three minutes. The stated `<1 min` requires parallelism or a smaller measurement. The continuum quadrature workload is unspecified.

**A1 Pol4/6:**

\[
6(32)(3)+(4\cdot32+2\cdot5)(3)=990.
\]

The nominal 1,000 is reasonable for primary fermion tasks. The remaining work must be itemized.

**A1 Pol8:** The basic count is \(6\cdot5\cdot3=90\). A complete rotated comparison doubles it. The claimed 120 tasks cannot cover both complete orientations and the step-size check.

**A2:** The primary count 384 is correct.

**A3:** Excluding the 324-site baseline,

\[
(6+6+4+4)\cdot4\cdot3=240,
\]

rather than 216. The primary cost is already **16.065 thread-hours** without that baseline.

**Wave6/8:** The count 288 is correct. The stopwatch-based arithmetic gives 26.807 primary thread-hours.

**Wave8P8/Wave10:** The count 96 is correct for primary tasks. The geometry correction raises the combined primary cost to **67.169 thread-hours**. Including step-size checks gives approximately **83.961 thread-hours**.

## 6.3 Part B cannot currently be priced

| Work package | Quoted | Audit disposition |
|---|---:|---|
| B.1 | 160 shards / 14 h | Unverifiable. Missing mass and metric grid cardinalities, derivative cost and adaptive cell inventory. |
| B.2 | 140 shards / 12 h | Incompatible with the stated seed × twist × operator task definition. |
| B.3 | 120 shards / 16 h | Unverifiable. Missing map grids, calibration and root-search evaluation counts. |

For B.2 alone, assuming the B.1 seed counts,

\[
(6+6+4)\cdot48\cdot2=1536
\]

bulk seed–twist–operator preparations.

The interval \([-2,0.2]\) at spacing 0.05 contains 45 masses. This gives

\[
\boxed{69120}
\]

bulk mass-gap evaluations before the coarser exterior scan, pole verification, additional twists and wall calculations.

For illustration, pricing each of these at one cubic-extrapolated dense eigensolve gives approximately **13.83 thread-hours**. This is only a workload proxy. A general non-Hermitian eigensolve, SVD and singular-vector extraction have different costs.

Batching may reduce overhead and exploit reuse. The required algorithm and actual timings are missing.

## 6.4 RAM audit

The exact cost of one dense complex128 spin matrix is

\[
16(4N)^2\ {\rm bytes}.
\]

| Dimension | One matrix | Two | Three | Four |
|---:|---:|---:|---:|---:|
| 5,184 | 0.400 GiB | 0.801 | 1.201 | 1.602 |
| 5,832 | 0.507 GiB | 1.014 | 1.520 | 2.027 |
| 8,100 | 0.978 GiB | 1.955 | 2.933 | 3.911 |
| 9,216 | 1.266 GiB | 2.531 | 3.797 | 5.063 |

The eigenvalues-only LAPACK `ZHEEVD` workspace does not inherently require another quadratic-sized complex workspace. The eigenvector path does, and the actual Python workflow can retain additional full matrices. [Netlib ZHEEVD specification](https://netlib.org/lapack/complex16/zheevd.f)

SciPy's `eigvalsh` defaults include `overwrite_a=False`, so input retention and copies need explicit treatment. [SciPy eigvalsh documentation](https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.eigvalsh.html)

At \(N=2025\), 24 workers holding three complex matrices require **70.39 GiB** before graph storage, BLAS buffers, process memory and temporary arrays.

At \(N=2304\), 24 workers holding four matrices require **121.5 GiB**.

The machine is listed with 56 logical vCPUs and 112 GB memory. [Google Compute Engine C2D specifications](https://cloud.google.com/compute/docs/compute-optimized-machines)

For resource admission, use the measured guest memory and per-worker peak, including:

- \(D,R,H,Q\) lifetimes.
- Geometry and phase arrays.
- R2 matrix products.
- Complex conjugation and ordering copies.
- LAPACK workspaces and singular vectors.
- Multiprocessing and retained allocator memory.

The claimed 70 GiB peak is unsubstantiated.

## 6.5 Wall time and dollars

The original table does sum correctly:

\[
2525\ {\rm shards},\qquad143.95\ {\rm thread\ hours}.
\]

And

\[
5.4\cdot2.10=\$11.34.
\]

The conversion from workload to 5.4 hours is the defective step.

Even the original total with a universal 48-worker limit requires

\[
2(143.95)/48=5.998\ {\rm hours}
\]

under ideal utilization.

`Wave10` alone requires

\[
38.681/24=1.612\ {\rm hours}
\]

per primary pass. Including its second step-size check raises this to approximately 2.015 hours.

As an illustrative corrected scenario, retain the quoted B costs, use the reconstructed A costs, limit both largest geometries to 24 workers, and use 48 elsewhere:

\[
2\left[
\frac{83.961}{24}+
\frac{147.333-83.961+42.05}{48}
\right]
\simeq11.39\ {\rm hours}.
\]

At the supplied \$2.10/hour rate, this is approximately **\$23.92**, before additional controls or throughput penalties. This scenario assumes separately scheduled stages and no deduplication. It is not a guaranteed lower bound or a cloud quotation.

The exact supplied hourly rate was not independently confirmed. The assumed AMD speedup should receive no budget credit until measured with concurrent workers.

**Conclusion:** The proposed ten-hour deletion could interrupt a plausible two-pass execution of the existing design. Rebuild the manifest and resource estimate before spending.

---

# 7. Explicit R3 and GPT Pro closure matrix

| Prior finding | P58 repair | R1 disposition |
|---|---|---|
| R3-C1 fabricated promotion | Primitive reconstruction and self-test | **Partial.** Missing primitive levels, complete model identity and provenance. |
| R3-H1 omitted response structure | Reflected mass partners | **Partial.** Correct symmetry repair, insufficient continuous coverage. |
| R3-H2 stationary and joint contact | Exact derivatives and common witness | **Partial.** Missing branch completeness and global exclusion. |
| R3-H3 nominal excursion | Empty-set null and itinerary | **Substantially addressed.** Require certified emptiness and physical-domain scope. |
| R3-H4 unsupported verdicts | Listed edge-case tests | **Partial.** No complete decision truth table or candidate-specific IR rule. |
| R3-H5 contradictions/exceptions | Safe loader and reconstruction | **Partial.** Require all prior mutations and complete semantic validation. |
| R3-M1 covariance | Paired same-seed reconstruction | **Design addressed.** Require actual replicate reconstruction. |
| R3-M2 calibration/jackknife | Seed primitives | **Partial.** Calibration uncertainty remains unspecified. |
| R3-M3 twist gaps | 32+16 scan | **Open.** Sampling cannot certify continuous all-twist gaps. |
| R3-M4 multiplicity and neutral response | E1 | **Partial.** Explicit total-action pricing and frozen maps remain missing. |
| R3-M5 solver success | `.success` flags | **Partial.** Require controlled reference error and independent replay. |
| R3-L1 small-gap formatting | Scientific notation | **Addressed as designed.** |
| GPT §5 PCHIP removal | Analytic derivatives | **Addressed for \(L\).** Require consistent \(T,K_E\) handling. |
| GPT §5 common contact | Joint predicate | **Correct logic.** Numerical certification incomplete. |
| GPT §5 depth matching | Supremum expression | **Correct conditional formula.** Attainment and common-depth feasibility remain open. |
| GPT §5 empty-set null | Explicit nulls | **Addressed conditionally.** |
| GPT §5 seed reconstruction | Archive primitives | **Incomplete.** |

### Additional mandatory validator tests

Before accepting the claimed closure, require:

1. All ten original R2-H2 mutation tests.
2. All twenty additional R3-H5 mutations.
3. The re-signed fabricated C1 promotion.
4. A synthetic witness where Eq. 1 and Eq. 2 pass only at different contacts.
5. A genuine successful synthetic joint witness.
6. A narrow negative-\(K_E\) interval between positive sampled nodes.
7. A disappearing stationary branch and a degenerate fold.
8. A positive but uncertified continuous-twist gap.
9. A failed or missing calibration replicate.
10. A correct equal-mass preparation with different derivative directions.

The positive synthetic witness matters because R3 found no archived physical row with a finite successful Eq. 2 margin. A validator that rejects everything can otherwise appear to pass every negative regression.

---

# 8. Recommended experiment redesign before GPT Pro

## Priority 1 — Resolve the inexpensive mathematical questions

Complete the design contracts for:

- Correct T4 spin and projected Fourier construction.
- Dense Gaussian Peierls quartic reference.
- Exact stencil and odd-channel reconstruction.
- Separate log and K0 mass enclosures.
- Explicit E1 maps and multiplicity pricing.
- Explicit E2 action and full second variation.
- Joint-contact witness, exclusion and unresolved semantics.

## Priority 2 — Buy the most discriminating geometries first

| Geometry | Sites at baseline | Principal value |
|---|---:|---|
| \((4,6,4,6,4)\) | 324 | Existing polarization anchor |
| \((4,6,4,6,6)\) | 486 | Cheap isolated fifth-axis test |
| \((4,8,4,8,4)\) | 576 | Polarization convergence |
| \((6,6,6,6,4)\) | 729 | Shared wavelength and density anchor |
| \((6,6,6,6,6)\) | 1,094 rounded | Isotropic fifth-axis cross-check |
| \((8,6,8,6,4)\) | 1,296 | Matched-\(q\) volume and wavelength |
| \((8,8,8,6,4)\) | 1,728 | Optional single-polarization extension |
| \((10,6,10,6,4)\) | 2,025 | Conditional low-\(q\) extension |
| \((8,8,8,8,4)\) | 2,304 | Expensive final polarization confirmation |

The fifth-axis control at \(N=486\) is particularly attractive. Its estimated solve time is approximately 2.735 seconds, compared with 197.8 seconds for `Wave10`.

**I recommend deferring `Wave10` until the smaller controls establish that its result will distinguish competing hypotheses.** Its second harmonic has no specified exact matched-\(q\) partner elsewhere in the current matrix. The additional low-\(q\) reach is valuable only after the remaining systematic uncertainties are bounded.

## Priority 3 — Reframe the topology experiment

Measure:

- Spectral gaps with certified or explicitly sampled twist coverage.
- Periodic tangential wall modes.
- Small-flux wall dispersion.
- Face-resolved projected chirality.
- Normal and tangential participation.
- Bulk phase indicators independent of the wall ansatz.

Do not require a single numerically exact `m_crit` from this initial finite-size ladder.

## Priority 4 — Freeze a complete cost model

Require one generated shard inventory, measured maximum worker RSS for each operator family, permitted concurrent-worker counts, explicit reuse rules, separate B-stage timings and a total two-pass spend calculation.

---

# 9. Final referee disposition

**`REVISE_BEFORE_GPT_PRO` — 5 Critical / 13 High / 6 Medium / 2 Low.**

Three useful conclusions survive the hostile audit:

- The fermion-only hyperbolic obstruction remains mathematically valuable under its verified positivity and preparation assumptions.
- **E1 remains a legitimate escape candidate.** Positive neutral mass alone does not impose the proposed stronger no-go.
- **E2 preserves the exact diagonal-cancelling estimator identity**, provided the complete inhomogeneous Hessian is retained. Its kinetic positivity is an independent physical test.

The principal unresolved scientific question is whether the dense gauged Gaussian determinant itself approaches the desired optical structure. Obtaining that reference would substantially improve the interpretation and purchasing priority of the expensive graph calculations.

The current design supplies no independent dynamical input for `E06-2` Newtonian free fall.

**Repository changes: none. Commit IDs created: none. GCP spend: \$0.**