# Probe 58 — Blind adversarial design audit R2

**Overall Design Verdict: `REVISE_BEFORE_GPT_PRO`**

**Severity counts: Critical: 4 | High: 12 | Medium: 5 | Low: 2**

**GCP disposition: HOLD. No expenditure recommended.**  
**P57B disposition: DEFERRED.**

The revised design is substantially better than `probe58_v1`. The assertion on line 3 that all 26 R1 findings are closed is false.

The most consequential discoveries are:

1. The periodic wall profile never reaches negative mass at \(m_{\rm in}=-0.35\) in **any** of the four proposed wall preparations.
2. The published Richardson truncation coefficient is wrong by a factor of three.
3. The local continuum benchmark has an incomplete momentum integral and an insufficient UV subtraction.
4. The frozen E1 and E2 escape experiments still lack enough information to define unique physical predictions.
5. The proposed certified joint-contact evaluator can accept a nonstationary point.
6. The GCP fail-fast sequence requires a result from a package that it explicitly postpones.

The arithmetic behind most individual optical resource estimates is surprisingly good. The scientific inventory and execution guarantees remain incomplete.

I inspected only the four authorized sources, restricting the brainstorm log to §§134–135. I independently checked the numerical arithmetic using `python3 -B -W error`, including exact rational arithmetic where applicable. No tracked files were modified, no Git history or `_scratch/` was inspected, and no production or GCP computation was launched.

References below use line numbers in `PROBE58_OPTICAL_AND_S02_PLAN.md` unless otherwise specified.

---

# 1. Disposition of every R1 finding

| R1 finding | Disposition | R2 determination |
|---|---|---|
| **D1-C1** | `RESOLVED` | Correct \(N=2304\), spin dimension 9216, rounding policy and Stage 2 deferral. |
| **D1-C2** | `PARTIALLY_RESOLVED` | Correct additional holonomy projector, crossed design and dense reference concept. Residual winding remains unidentified and both reference calculations need completion. |
| **D1-C3** | `PARTIALLY_RESOLVED` | Correctly retreats from claiming a true topological boundary. The wall experiment and candidate-bracket construction remain defective. |
| **D1-C4** | `PARTIALLY_RESOLVED` | The E2 graph operators and full-Hessian principle are substantially repaired. The complete escape action, scalar map and calibration remain unspecified. |
| **D1-C5** | `PARTIALLY_RESOLVED` | Three-state logic and interval subdivision are appropriate. The affirmative witness and admissible-domain contracts remain insufficient. |
| **D1-H1** | `PARTIALLY_RESOLVED` | Clifford spectrum and padding corrected. Bloch integration, UV treatment and convergence certification incomplete. |
| **D1-H2** | `PARTIALLY_RESOLVED` | Matched-\(am\) measurements added. Dispersion estimators and separation of the remaining mass-dependent effects are underspecified. |
| **D1-H3** | `RESOLVED` | Genuine crossed \(2\times2\) design, common operators and finite-design classification supplied. |
| **D1-H4** | `PARTIALLY_RESOLVED` | Hierarchy, catch-all and primary preparation improved. Equivalence tests and rotation controls remain statistically defective. |
| **D1-H5** | `PARTIALLY_RESOLVED` | Nodes, rays, odd channel and wave/uniform separation supplied. Published eighth-order coefficient and rank qualification require correction. |
| **D1-H6** | `PARTIALLY_RESOLVED` | Fieller formula and denominator gate are correct. The other normalized statistics and simultaneous decisions lack valid confidence constructions. |
| **D1-H7** | `PARTIALLY_RESOLVED` | Separate K0 route is mathematically viable. No complete normalized K0 remainder inequality or demonstrated useful enclosure is specified. |
| **D1-H8** | `PARTIALLY_RESOLVED` | Third harmonic and normal boundary control added. Drift, covariance and candidate-specific IR eligibility remain incomplete. |
| **D1-H9** | `PARTIALLY_RESOLVED` | Adaptive upper bounds required. Physical coverage and the E2 metric remain insufficiently specified. |
| **D1-H10** | `PARTIALLY_RESOLVED` | Periodic tangential twists, chirality and participation improvements are real. The new wall formula defeats the intended experiment. |
| **D1-H11** | `PARTIALLY_RESOLVED` | Neutral mass functions supplied. Scalar maps, calibration, multiplicity normalization and the claimed R1 implication remain defective. |
| **D1-H12** | `PARTIALLY_RESOLVED` | Much larger primitive inventory and mutation suite. Preparation identity, continuous certificates and seed-level reconstruction remain incomplete. |
| **D1-H13** | `PARTIALLY_RESOLVED` | Optical cubic arithmetic largely repaired. B-stage inventory, batching, additional work and execution order prevent a complete cost claim. |
| **D1-M1** | `PARTIALLY_RESOLVED` | A Richardson discrepancy is supplied, but it is not an error bound. |
| **D1-M2** | `PARTIALLY_RESOLVED` | Sectorwise positivity and square-root convention corrected. \(A_c,A_n\) and total-action normalization still need explicit definitions. |
| **D1-M3** | `PARTIALLY_RESOLVED` | Historical and fresh preparations are distinguished more clearly. Exact replay and mandatory numerical targets are still conflated. |
| **D1-M4** | `PARTIALLY_RESOLVED` | Controlled parsing and regression tests are much stronger. Complete dimensional, semantic and derived-arithmetic validation remains unspecified. |
| **D1-M5** | `PARTIALLY_RESOLVED` | Actual geometries, success flags and residual checks added. Independent measurement-level transport error limits remain missing. |
| **D1-M6** | `RESOLVED` | Forced duration removed, completion shutdown and single-instance accounting supplied. Further operational safeguards are advisable. |
| **D1-L1** | `RESOLVED` | Cross-reference and geometry-rounding defects corrected. |
| **D1-L2** | `PARTIALLY_RESOLVED` | Several important overclaims removed. “Exact,” “certified,” “resolved” and “machine-verified” remain overstated elsewhere. |

**R1 closure tally: 4 resolved, 22 partially resolved, 0 wholly unresolved.**

Partial resolution here means the revision contains a substantive repair while leaving at least one material element of the original finding open.

---

# 2. Critical findings

## D2-C1. The smooth periodic wall does not generate the specified mass plateaus or zero crossings

**References:** 21, 141–144.

Write

\[
A=\frac{L_4}{2\pi\delta_w},\qquad
p(x)=\frac{1}{1+\exp[A\cos(2\pi x/L_4)]}.
\]

The proposed profile is

\[
m(x)=1.5+(m_{\rm in}-1.5)p(x).
\]

### What passes

The function is genuinely periodic and \(C^\infty\).

The two half-height locations are exactly

\[
w_L=L_4/4,\qquad w_R=3L_4/4.
\]

At those locations,

\[
p=\frac12,\qquad |p'|=\frac{1}{4\delta_w}.
\]

Thus \(\delta_w\) is a valid **local logistic slope parameter**.

There is no exponential overflow or underflow risk in the prescribed parameter range. The largest absolute exponent is only

\[
A_{\max}=1.2732395447351628.
\]

### What fails

The same small exponent prevents either mass plateau from being reached.

The actual extrema are

\[
p_{\max}=\frac{1}{1+e^{-A}},\qquad
p_{\min}=1-p_{\max}.
\]

Consequently,

\[
m_{\min}=\frac{1.5e^{-A}+m_{\rm in}}{1+e^{-A}},
\]

and a negative-mass interior exists only when

\[
\boxed{m_{\rm in}<-1.5e^{-A}.}
\]

Independent numerical evaluation gives:

| \(L_4\) | \(\delta_w\) | \(p_{\max}\) | Required \(m_{\rm in}\) for negative interior | Actual \(m_{\min}\) at \(m_{\rm in}=-0.35\) |
|---:|---:|---:|---:|---:|
| 8 | 1.5 | 0.700321 | \(<-0.641875\) | **+0.204406** |
| 8 | 2.5 | 0.624641 | \(<-0.901378\) | **+0.344413** |
| 12 | 1.5 | 0.781297 | \(<-0.419885\) | **+0.054601** |
| 12 | 2.5 | 0.682209 | \(<-0.698739\) | **+0.237913** |

**Every proposed preparation misses the intended negative core at \(-0.35\).**

At the most negative scan point, \(m_{\rm in}=-2\), the \(L_4=8,\delta_w=2.5\) preparation actually spans only

\[
[-0.686245,\,+0.186245].
\]

Comparing its spectrum against homogeneous masses \(-2\) and \(+1.5\) is physically misleading.

### Half-height faces are generally not mass-zero faces

For negative \(m_{\rm in}\), the zero crossings satisfy

\[
\cos(2\pi x/L_4)
=\frac{1}{A}\ln\!\left(\frac{-m_{\rm in}}{1.5}\right).
\]

They occur at the stipulated quarter-period locations only for \(m_{\rm in}=-1.5\).

Even when a negative region exists, its geometric width may be negligible. At \(L_4=12,\delta_w=2.5,m_{\rm in}=-0.7\), the first zero occurs at approximately \(5.86873\), so the negative region has width approximately \(0.26253\), far below the quoted grain spacing.

The nominal logistic 10–90% transition width is \(2\delta_w\ln9\), approximately \(6.59\) or \(10.99\). None of these profiles even attains both 10% and 90%.

**Required repair:** Freeze a profile with controlled realized extrema, face locations and transition widths. Specify a minimum resolved interior and exterior plateau, record actual sitewise mass values, and compare against the realized bulk preparations. Redesign the normal lengths if necessary.

This is a decisive failure of P58B.2 as presently specified.

---

## D2-C2. T4a and T4b do not yet define certified infinite-volume optical benchmarks

**References:** 15, 69–71.

### T4a — Missing two Bloch integrations

The periodic wave breaks continuous translation invariance along \(x_0,x_2\). The infinite-volume trace density requires

\[
\frac{\operatorname{Tr}\phi(Q)}{\mathcal V}
=
\int_{-q/2}^{q/2}\frac{dk_0}{2\pi}
\int_{-q/2}^{q/2}\frac{dk_2}{2\pi}
\int_{\mathbb R^3}
\frac{dk_1\,dk_3\,dk_4}{(2\pi)^3}
\operatorname{tr}_{n_0,n_2,\mathrm{spin}}\phi(Q_k).
\]

Line 70 specifies integration over \(k_1,k_3,k_4\) only.

These are the three continuous transverse momenta. The two Bloch quasimomenta are missing from the stated quadrature.

A zero-Bloch-sector evaluation is a different observable.

### T4a — Free subtraction does not make the 5D determinant UV safe

The proposed subtraction is \(\ln(Q/Q_0)\).

In five dimensions, the field-dependent heat-kernel expansion contains a term proportional to

\[
(4\pi t)^{-5/2}t^2 F^2.
\]

The corresponding log proper-time integral behaves as

\[
\int_0^\epsilon t^{-3/2}\,dt,
\]

which diverges.

Free subtraction removes the field-independent contribution. The \(F^2\) divergence remains.

The physical fourth-order coefficient can be UV finite because its small-\(t\) behavior instead contains

\[
\int_0^\epsilon t^{1/2}\,dt.
\]

That distinction must be implemented explicitly, with a gauge-consistent subtraction or direct quartic derivative construction. Subtracting numerically large full actions and hoping that the stencil removes the divergence is insufficient.

### T4a — Scope of the single-cone limit

The corrected Clifford algebra passes:

\[
(\gamma_0\gamma_1)^2=-I,\qquad
\Sigma_{01}=-i\gamma_0\gamma_1,\qquad
\Sigma_{01}^2=I.
\]

For the matched local scalar–Dirac combination, the constant-field heat-kernel difference contains

\[
2\left[
(x\coth x)(y\coth y)
-\frac{x}{\sinh x}\frac{y}{\sinh y}
\right].
\]

Its quartic term is

\[
-\frac1{12}(x^4+y^4)+\frac16x^2y^2.
\]

Hence \(r=-2\) and the even self-dual coefficient vanishes, conditional on the matched masses, regulator weighting and multiplicities.

This does not establish that each finite-\(\ell\) Wilson or \(Q_{50}\) operator has the same limit merely by taking \(q\to0\).

### T4b — Correct microscopic idea, incomplete numerical contract

The Peierls convolution and straight-link phases are correct. The implementation still requires:

- All five momentum integrations and trace-density normalization.
- A specified \(M_F\) ladder and truncation bound.
- A quadrature for the remaining \(z_0,z_2\) integrations.
- A consistent treatment of excluded intermediate modes in \(W^2\), \(H^\dagger H\) and fourth variations.
- A bound on the transverse momentum tails.
- A prescription for the field-independent asymptotic symbol in the dense determinant.
- Explicit extraction and convergence of the individual quartic coefficients.

Agreement between three truncations and two quadrature sizes is a convergence diagnostic. It does not establish the claimed certified relative error.

The Gaussian triangle correction survives an independent algebraic check. For the centered Gaussian triangle, the area-squared and area-fourth-power weighted mean projected second moments are respectively \(\ell^2/9\) and \(\ell^2/6\). Expanding its form factor therefore yields

\[
r_\triangle(q)
=1+2q^2\left(\frac{\ell^2}{6}-\frac{\ell^2}{9}\right)
+O(q^4\ell^4)
=1+\frac{q^2\ell^2}{9}+O(q^4\ell^4).
\]

That result remains specific to the triangle sector.

Finally, line 15 presents convergence to \(-2\) and an \(O(q^2\ell^2)\) offset as competing outcomes. Both can hold simultaneously. A genuine intrinsic discrepancy requires testing the **intercept**, allowing a general expansion

\[
r(q)=r_0+c_2q^2\ell^2+\cdots.
\]

**Required repair:** Define the two regulated trace densities and their error budgets completely before treating them as pre-cloud scientific references.

---

## D2-C3. E2 still does not specify a complete physical escape action

**References:** 45–52, 77–79, 134, 155.

The graph-level revision is good.

With unitary reversal-consistent transport, the quadratic forms establish

\[
L_{\rm E2}\succeq0,\qquad
R_{1,\rm E2}\succeq0,\qquad
D_{\rm E2}^\dagger=-D_{\rm E2}.
\]

The homogeneous reduction works. The mixed kernel derivative is correct:

\[
\partial_i\partial_jK_{ij}
=\alpha^2K_{ij}(u_{ij}^2-u_{ij}).
\]

The diagonal-cancelling identity also survives exactly.

However, line 155 freezes only \(\ell(s)\), \(\alpha\), and the fermion mass map.

**No E2 scalar mass map \(x_B(s)\) is supplied.**

In particular, neither E2a nor E2b specifies whether its boson slot is constant, calibrated, co-moving with the range, or inherited from some earlier preparation. \(S_{\rm norm}\) and the contact-field normalization remain undefined.

These choices directly affect \(L'(0)\), \(L''(0)\), \(K_J\), \(T\), Eq. 4 and the joint-contact result.

There is an additional derivative omission. For

\[
A_{ij}^{(p)}=\frac{K_{ij}}{\ell_{ij}^{p}\sqrt{d_i d_j}},
\]

a complete derivative must include

\[
\partial_k\ln A_{ij}^{(p)}
=\partial_k\ln K_{ij}
-p\,\partial_k\ln\ell_{ij}
-\frac12\partial_k\ln d_i
-\frac12\partial_k\ln d_j.
\]

The second derivative requires products of these terms and the second log derivatives. The corresponding diagonal terms in \(L\) and \(R_1\) require separate differentiation.

For the fermion operator,

\[
Q_{,ij}
=H_{,ij}^\dagger H+
H_{,i}^\dagger H_{,j}+
H_{,j}^\dagger H_{,i}+
H^\dagger H_{,ij}.
\]

A complete implementation must retain all four terms.

I independently reproduced the R1 two-site result,

\[
L_{uu}=0.2817632713670344,
\]

so negative kinetic response remains a genuine possibility.

There is also a useful qualification to line 78. On a two-site graph, normalized \(W_{12}=1\) for every homogeneous \(\ell\), so \(\partial_\ell W_{12}=0\). Range modulation still changes the explicit prefactors. A universal proof that \(\partial_\ell W\ne0\) is false.

**Required repair:** Publish complete E2a/E2b scalar and fermion maps, total-action normalization, contact convention, physical domains, directional first and second derivatives, and the complete response metric.

---

## D2-C4. The affirmative joint-contact certificate is mathematically unsound

**References:** 80, 161–168. Prior R3-H2 through H4.

For \(s\ne0\),

\[
U(s;c)=F(s)^{-5/3}s^2[c-h(s)]
\]

gives

\[
U'=F^{-5/3}s
\left[
\left(2-\frac53s(\ln F)'\right)(c-h)-sh'
\right].
\]

The branch equation is correct away from the origin. Its claimed unrestricted equivalence is false at \(s=0\), where the prefactor \(s\) was divided out.

The more serious error lies in the witness predicate.

### A small derivative residual does not prove a stationary vacuum

Consider an exterior neighborhood parameterized by \(x=s-s_*\), with

\[
U(x)=-1+10^{-12}x+x^3.
\]

At \(x=10^{-6}\),

\[
U<0,\qquad
U'=4\times10^{-12}<10^{-10},\qquad
U''=6\times10^{-6}>0.
\]

Nevertheless,

\[
U'(x)=10^{-12}+3x^2>0
\]

everywhere. There is **no stationary point**.

The published local witness test accepts exactly this defect.

### Further missing certificate requirements

1. A witness must be an enclosed root with proved existence, appropriate curvature, and interior-domain membership.
2. The admissible contact interval and complete physical field domain are not frozen for every candidate.
3. A nonzero central slope makes
   \[
   h(s)=-L'(0)/s-L''(0)/2+\cdots
   \]
   singular. Reporting a shifted stationary point does not preserve the original \(cs^2\) contact.
4. The relationship between depth matching, local minima and global exterior minima remains unspecified.
5. The witness predicate lacks an explicit core-gap requirement, candidate-specific IR eligibility and calibrated uncertainty rule.
6. Certified \(T,K_E\) positivity must cover the selected physical trajectory, with the branch and barrier evaluated at the same contact.
7. Equality cases in Eq. 2 require a numerical enclosure rule.

**Required repair:** Require interval root existence or an equivalent validated root theorem. Freeze the complete admissibility predicate and its treatment of uncertainty. Make the three-state outcome a logical consequence of that predicate.

---

# 3. High-severity findings

## D2-H1. The 13-point Richardson coefficient is algebraically wrong

**References:** 61–67.

The published one-ray formula gives

\[
G(s)=a_4+5a_6s^2+21a_8s^4+85a_{10}s^6+\cdots.
\]

Consequently,

\[
\begin{aligned}
g
&=\frac{4G(h/2)-G(h)}3\\
&=a_4+\frac{21}{3}\left(\frac4{16}-1\right)a_8h^4
+\frac{85}{3}\left(\frac4{64}-1\right)a_{10}h^6+\cdots\\
&=\boxed{a_4-\frac{21}{4}a_8h^4-\frac{425}{16}a_{10}h^6+O(h^8)}.
\end{aligned}
\]

Line 63 instead gives \(-7/4\).

The exact one-ray linear combination is

\[
\boxed{
g=\frac{189u(0)-256u(h/2)+68u(h)-u(2h)}
{36h^4}.
}
\]

The common origin plus three nonzero nodes on each of four rays gives 13 distinct nodes.

The cancellation of the constant, quadratic and sixth-order terms passes. The claimed order \(O(h^4)\) passes. The eighth-order step-halving ratio of 16 passes, **even with the incorrect published coefficient**.

Add a mandatory absolute polynomial injection \(u(t)=t^8\), checking the coefficient itself.

---

## D2-H2. The Richardson discrepancy is not a rigorous error allowance

**References:** 68, 111.

For a pure eighth-order contamination, the ratio between the error at \(h=0.12\) and the discrepancy between the two proposed steps is

\[
\frac{0.12^4}{0.12^4-0.08^4}
=\frac{81}{65}
=1.246153846\ldots.
\]

The proposed allowance already underestimates the leading error in this elementary case.

There is a stronger exact counterexample. Take

\[
u(t)=t^8-\frac{3900}{323}t^{10}.
\]

The correct fourth-order coefficient is zero, but exact rational evaluation gives

\[
g(0.12)=g(0.08)
=-\frac{972}{7421875}
=-0.0001309642105263158.
\]

Thus

\[
\epsilon_{\rm Rich}=0
\]

while the derivative estimate is wrong.

The exact bosonic ordering theorem remains valuable. The stated numerical check cannot distinguish a theorem violation from truncation error under the published rule.

**Repair:** Supply an independently bounded remainder, or explicitly label the comparison a convergence diagnostic. Separate truncation, subtraction and eigensolver error.

---

## D2-H3. The 16-hol projector is correct, but its interaction with the stencil and the winding claims needs stricter treatment

**References:** 16, 33–38, 62, 92–93, 112.

For a linear observable,

\[
C(\tau)=\sum_{w\in\mathbb Z^5}c_we^{iw\cdot\tau},
\]

the exact projector is

\[
\boxed{
\overline C_{16}
=\sum_{\substack{4\mid w_1\\4\mid w_3}}
(-1)^{w_0+w_2+w_4}c_w.
}
\]

This removes all polarization winding outside \(4\mathbb Z\), including \(\pm2\). The quadrature is closed under inversion, with four self-conjugate nodes and six conjugate pairs.

The C-parity relation required at complex holonomy is

\[
S_\tau(-f,-g)=S_{-\tau}(f,g).
\]

It does not imply that each individual complex-twist action is even.

### Averaging before versus after the stencil

Let \(\mathcal R_h\) denote the linear stencil. Then

\[
\mathcal R_h\left(\frac1{16}\sum_\tau S_\tau\right)
=
\frac1{16}\sum_\tau\mathcal R_h S_\tau.
\]

**Both orders are algebraically valid for the complete linear average.**

Individual unpaired estimates can be badly contaminated. For example,

\[
\mathcal R_h[t]=-\frac{31}{18h^3},\qquad
\mathcal R_h[t^3]=\frac7{9h}.
\]

These contributions cancel after exact conjugate pairing. They can contaminate any intervening nonlinear processing, selective rejection, per-twist ratio, or incomplete pair.

The validator must require complete conjugate pairs and identical field nodes, steps, graph and physical parameters.

### Remaining winding

A term \(c_{(0,4,0,0,0)}=A\) survives AP5, 4-sign, 8-sign, 32-twist and 16-hol identically. Every proposed winding difference can vanish with arbitrary \(A\).

Additionally, 8-sign versus 16-hol changes both the polarization projection and the \(x_4\) boundary treatment. It cannot isolate double polarization winding without the intermediate matched 4-sign comparison.

The phrase “even-winding bound” is therefore unjustified.

**Repair:** Report exact projected sectors, matched differences and an explicitly unbounded residual unless a separate summability or volume argument controls it.

---

## D2-H4. The equivalence gates still permit invalid statistical conclusions

**References:** 106–120.

The Fieller inequality is correct under its sampling assumptions. The surrounding equivalence tests remain problematic.

### Folded numerator

The design applies Student-\(t\) intervals to quantities involving absolute values, for example

\[
|\Delta_{\rm bnd} C_\alpha|/|\bar Y|.
\]

The absolute value changes the sampling distribution. Even a centered Gaussian contrast becomes folded and biased upward.

### Random denominator

Dividing by an estimated \(\bar Y\) introduces denominator variance and covariance.

**Better implementation:** construct paired confidence sets for the signed ratio, or test the two linear inequalities corresponding to the equivalence margin using a denominator of established sign.

### Exact agreement can fail

Line 117 requires the confidence interval of

\[
|D_{\rm cone}|/|\bar Y|
\]

to lie strictly inside \([0,0.25]\).

Perfect agreement produces zero. A literal strict lower bound excludes the desired result.

### Multiple comparisons

The primary Holm family is described, but its actual members, regulator splits, preparations, hypotheses and simultaneous confidence construction are not enumerated.

Holm-adjusted significance tests do not automatically produce the simultaneous confidence intervals required elsewhere.

### Two-seed holonomy comparison

The Pol6 16-hol comparison has only two seeds. Its nominal two-sided 95% Student critical value is approximately \(12.706\). The resulting equivalence gate may be nearly powerless, particularly after multiplicity adjustment.

This is acceptable as a conservative unresolved outcome, provided the design does not treat its failure as evidence of a large physical effect.

---

## D2-H5. The GCP execution order contains an explicit dependency contradiction

**References:** 100, 113, 210.

Line 210 requires verification of both `G_A1` and `G_A2` before running `A4_Iso6`.

Line 113 requires `A4_Iso6` to evaluate `G_A2`.

Line 112 also includes `A4_Iso6` in `G_A1`.

The proposed ordering yields

\[
\text{run Iso6}
\Longrightarrow
\text{pass gates}
\Longrightarrow
\text{run Iso6}.
\]

No valid execution can satisfy this ordering.

Moreover, the controlled comparisons require `A4_Wave6` and its matched geometry, which the fail-fast sequence does not place explicitly. `A2_Mass` and `A3_Dens_Pol6` also lack an execution position in that sequence.

**Repair:** Introduce preliminary gates with explicitly limited prerequisites, then compute the complete gates after all required controls exist.

---

## D2-H6. SmoothK0 has a viable Weyl–Duhamel route, but the stated enclosure is incomplete and can be extremely loose

**References:** 72–75, 131–132.

The individual Weyl singular-value bound is valid:

\[
\sigma_i(H(m))\ge\sigma_i(H(m_0))-r.
\]

The proper-time integral is also correct:

\[
\int_0^\infty t^{k-1}e^{-a^2/t-\sigma^2t}\,dt
=2(a/\sigma)^kK_k(2a\sigma).
\]

Neither identity alone bounds the kinetic response.

### A sufficient explicit bound

For illustration, let

\[
M=\|H(m_0)\|_2+r,\qquad
I_k(\sigma)=2(a/\sigma)^kK_k(2a\sigma).
\]

For unit-norm local mass directions \(E\),

\[
\|Q_{,E}\|_2\le2M,\qquad
\|\partial_mQ_{,E}\|_2\le2,\qquad
\|Q_{,m}\|_2\le2M.
\]

After the direct local second variations cancel in the phase-minus-uniform kinetic difference, a normalized conservative derivative bound for the single fermion action convention in line 52 is

\[
\boxed{
|\partial_m\kappa_F|
\le
\frac{8M}{\mathcal Vq^2}\sum_i I_2(\tilde\sigma_i)
+
\frac{8M^3}{\mathcal Vq^2}\sum_i I_3(\tilde\sigma_i).
}
\]

Here the phase representation combines the sine and cosine insertions. A proof uses Duhamel differentiation of both insertions and their propagators, with Schatten Hölder bounds on the split heat kernels. The two-insertion derivatives supply the \(I_2\) contribution. The differentiated propagators supply \(I_3\).

This gives a legitimate candidate cell enclosure,

\[
\kappa_F(m)\ge
\kappa_F(m_0)-r\sup_{\rm cell}|\partial_m\kappa_F|.
\]

The plan supplies neither this inequality nor an equivalent complete bound.

### Tightness

At a small positive gap,

\[
I_2(\sigma)\sim\sigma^{-4},\qquad
I_3(\sigma)\sim2\sigma^{-6}.
\]

The bound can become catastrophically loose because it applies a global \(M^3\) to near-null singular modes.

For \(H=mI\), the exact phase-minus-uniform kinetic response vanishes identically, while this absolute-value bound is strictly positive. Weyl summation alone does not remove that cancellation loss.

The proposed technique is mathematically plausible. Its useful resolution remains unestablished.

The log Neumann factor independently passes:

\[
\sum_{n=5}^{\infty}(n+1)z^n
=\frac{z^5(6-5z)}{(1-z)^2}.
\]

**Repair:** Publish a fully normalized K0 inequality, its proof, positivity protocol and pilot tightness criterion. If the bound cannot prove a positive integrand where needed, return unresolved coverage without clipping an uncertain physical response.

---

## D2-H7. The transition bracket is still not a justified geodesic endpoint

**References:** 21, 76, 132, 137–144.

The following are correct:

- The sufficient deep-mass triviality bounds.
- The extension of the R2 scan past \(-4r_W/\ell\).
- The singular-value Lipschitz inequality.
- The retreat from a claimed numerical \(m_{\rm crit}\).

The remaining problem is the definition of the output bracket.

A twist cell that fails a sufficient gap certificate can contain:

1. A genuine closing.
2. A small positive avoided crossing.
3. A uniformly gapped family with a loose derivative majorant.
4. An exhausted subdivision budget.

These cases do not carry the same physical information.

Taking the left boundary of an unresolved set as the mass endpoint for the geodesic calculation has no general justification. The unresolved set may be disconnected, encompass the starting mass, or change markedly under further subdivision.

A nearly real eigenvalue with a small singular residual establishes a candidate near-singularity. It does not certify an exact real pole of the nonnormal operator.

**Repair:** Define connected gap-certified intervals separately from unresolved cells and observed spectral-flow features. Specify exactly which mass traversal is independently required before applying a geodesic lower bound to a wall candidate.

---

## D2-H8. The IR ladder and metric screen do not establish candidate-specific exclusion

**References:** 127–134.

The three-harmonic fit now has one residual degree of freedom, as claimed.

However:

- The measurements share graphs and require a joint covariance treatment.
- The density gate tests only \(\rho_2\to\rho_3\). The earlier step can remain large or reverse direction.
- The tested masses do not specify an \(x_B\) ladder or complete operator inventory.
- The fixed positive-mass metric rectangle excludes the negative charged core of E1 and E2b.
- A fixed-\(q\) metric exclusion cannot automatically be transferred to the IR metric.
- No rule maps measured density and harmonic uncertainty to an individual escape candidate's eligibility.

The numerical threshold itself passes:

\[
d_{\max}=\sqrt{6/394.835}=0.12327295407479572,
\]

\[
\frac{2\ln2}{d_{\max}}=11.245730026707708.
\]

An adaptive upper bound over a specified rectangle can exclude trajectories confined to that rectangle under the stated assumptions. Its scope must remain that narrow.

---

## D2-H9. The validator still cannot reconstruct all claimed scientific certificates

**References:** 169–174. Prior R3-C1, H5, M2.

The regression suite is a major improvement. Rejection of the previous fabricated promotion is necessary and useful.

The canonical key still omits information required for identity:

- The Richardson step size.
- The field coordinate or full map identity.
- Second derivatives of the scalar and fermion maps.
- The realized range and range derivatives.
- The complete inhomogeneous wall profile.
- The calibration ensemble and fitted parameter identity.
- The perturbation direction for TT and kinetic measurements.

For example,

\[
m_1(s)=m_0+bs+d_1s^2,\qquad
m_2(s)=m_0+bs+d_2s^2
\]

have identical mass and first derivative at the origin, while

\[
L_1''(0)-L_2''(0)=2(d_1-d_2)L_m.
\]

Their proposed keys can be identical despite legitimately different archived second derivatives.

Likewise, the two optical step sizes deliberately use identical backgrounds and slopes while retaining different raw stencil actions.

Continuous certification also needs more than final branch records. A validator must reconstruct or verify:

- Interval coverage without holes.
- Cell bounds and rounding allowances.
- Excluded branches and folds.
- All required seed and calibration replicates.
- Twist-cell coverage and derivative bounds.
- The exact preparation-to-classification truth table.

The new failure handler is directionally correct. Its contract should additionally require exact array dimensions, finite derived quantities, complete seed membership and numerical range checks at every level.

The provenance disclaimer on line 173 is appropriate.

---

## D2-H10. The historical replay fixtures still mix incompatible targets

**References:** 111, 150–152. Log §§134–135. Prior R3-M2.

The historical \(C2c\) record explicitly contains the held-out slope

\[
L'(0)=-0.00022352407859360657
\pm0.00022245444543802766.
\]

That preparation does not supply exact origin stationarity.

The new evaluator explicitly lists `nonzero_central_slope` as an unresolved reason. Its historical replay must preserve the measured defect.

Further problems include:

- E0b still does not write the complete historical \(x_B(s)\) formula.
- The geodesic value \(d\ge0.5062\) in §135 belongs to the specified pooled four-seed log preparation. The K0 enclosure is a separate new calculation.
- E0c specifies four fresh seeds while requiring the historical engineered locations of three bare minima.
- The legacy optical replay tolerance is imposed alongside a different stencil without requiring the old estimator to be reconstructed first.

The reported log bound checks independently:

\[
\frac8{\sqrt3}\operatorname{asinh}
\left(\frac{\sqrt3(0.0350522)}
{4\sqrt{0.01910287}}\right)
=0.5062055441380261,
\]

giving \(R=16.862353438853084\) using the quoted inputs.

**Repair:** Separate exact legacy-estimator replay, revised-estimator comparison and fresh-seed generalization into distinct tests.

---

## D2-H11. Section 7.2 is not a complete workload inventory

**References:** 181–204.

The detailed arithmetic is audited in Section 5 below.

The largest remaining defects are:

- Missing B1 measurement cardinalities.
- Unspecified B2 wall operator count.
- No priced adaptive twist-cell refinement.
- No computable B3 contact, calibration or replicate inventory.
- Unpriced dispersion, spin, triangle and numerical differentiation work.
- Double-counted overlapping holonomy nodes without declared reuse.
- A continuous-work wall-time approximation for indivisible large shards.

The revised estimates are useful planning proxies. They cannot support the claimed complete execution and spend guarantee.

---

## D2-H12. E1a is supported by an inapplicable R1 citation and incomplete stationarity accounting

**References:** 22, 79, 153–154.

R1 established an existence counterexample with

\[
m_n(s)=0.6+0.1s^2
\]

on a particular two-site graph with constant scalar slot.

The new E1a function is

\[
m_n(s)=0.60+0.02s+0.15s^2.
\]

It is indeed strictly positive, with minimum

\[
m_{n,\min}=0.5993333333333333.
\]

But its nonzero linear coefficient changes the central tadpole.

For homogeneous positive \(m\),

\[
Q_m=H+H^\dagger=2(R_1+mI)\succ0.
\]

Both prescribed regulator functions satisfy \(\phi'(x)>0\) for positive \(x\). Thus the fermionic contribution obeys

\[
\frac{d}{dm}
\left[-\frac12\operatorname{Tr}\phi(Q)\right]
=-\operatorname{Tr}\left[\phi'(Q)(R_1+mI)\right]<0.
\]

With constant neutral \(x_{Bn}\), this implies

\[
\boxed{L_n'(0)<0}
\]

for the specified rising neutral map.

If the charged core is independently calibrated to \(L_c'(0)=0\), the combined action cannot be stationary at the origin for **any** \(\lambda>0\).

If it is not exactly calibrated, stationarity instead determines

\[
\lambda=-\frac{L_c'(0)}{L_n'(0)}.
\]

The continuous multiplicity is then fixed, and no integer multiplicity may satisfy the constraint.

The cited R1 result also does not prove \(h_n>h_{0n}>0\) for this new function. Its individual \(h_n\) has a central pole because \(L_n'(0)\ne0\).

E1b has a legitimate positive linear mass map on the stated interval, but \(b_n,d_n\) remain unspecified. The complete charged scalar map and normalization convention are likewise absent.

**Repair:** Explicitly freeze the coupled calibration problem, including whether \(\lambda\) is fixed before calibration, all scalar coefficients, contact scaling, seed ensembles and the allowed physical interval. Remove the unsupported R1 claim.

---

# 4. Medium and low findings

## D2-M1. The optical rank and raw-channel claims need qualification

**References:** 62–67.

The quartic ray extraction is correct:

\[
g_{22}=\frac{g_++g_-}{2}-g_{40}-g_{04},
\]

\[
g_{\rm odd}=\frac{g_+-g_-}{2}=g_{31}+g_{13}.
\]

The uniform-field factors \(8/3,8/3,4\) are appropriate under locality.

The four rays cannot distinguish \(g_{31}\) from \(g_{13}\). For example,

\[
f^3g-fg^3
\]

vanishes on every listed ray.

Also, a physical simultaneous-even polynomial through sixth order produces a node-evaluation rank of at most

\[
1+3+4+4=12.
\]

A rank-13 statement is possible for an unrestricted independent ray-polynomial model, or with higher-order terms. The design must specify which matrix it means.

The raw odd observable is useful. Its vanishing does not prove locality.

---

## D2-M2. The Iso6 rotation changes the winding ensemble

**References:** 35, 94, 100, 113.

The `8-sign` projector varies twists on \(x_1,x_3,x_4\) while fixing \(x_0,x_2\).

Rotating \((F_{01},F_{23})\) to \((F_{41},F_{23})\) exchanges the roles of \(x_0\) and \(x_4\).

One configuration fixes its propagation-axis twist. The other averages it.

The measured difference can therefore contain an ensemble-induced boundary anisotropy even for an isotropic material.

Use rotated twist projectors or a permutation-invariant full ensemble for this comparison.

By contrast, the \(x_3\leftrightarrow x_4\) control on `A1_Pol6_L4_6` preserves the stated 8-sign ensemble.

---

## D2-M3. The mass sweep still does not independently identify all proposed mechanisms

**References:** 17, 96, 104.

Matched \(am\) is a legitimate improvement. However, at fixed \(\ell,r_W\),

\[
m\ell,\quad mr_W\ell,\quad q/m
\]

remain coupled along each fixed-\(q\) mass scan.

The kinetic coefficient for 3A is still

\[
1+mr_W\ell.
\]

The design needs explicit estimators for \(Z_{\rm kin}\), the spin response and their normalization on the disordered graph. Merely requiring them to be measured does not establish unique separation of the physical contributions.

---

## D2-M4. The excursion quantities remain underdefined

**References:** 73, 79, 153–154.

A consistent sectorwise definition would be

\[
A_c=\int_I\sqrt{\frac{K_c}{T_c+\lambda T_n}}\,|ds|,
\]

\[
A_n=\int_I\sqrt{\frac{\lambda K_n}{T_c+\lambda T_n}}\,|ds|.
\]

Under nonnegative sector costs and positive total \(T\), the Euclidean norm triangle inequality gives the stated sectorwise excursion restriction.

The numerical tilt calculation passes:

\[
\sqrt{\frac6{394.835}-\frac43\ln^2(1.0833)}
=0.08161091174696651.
\]

The normalization and the assumption that the full tilt occurs inside the specified physical interval must be explicit.

For E2, a range direction introduces mixed response terms. Retaining a diagonal two-slot metric without deriving those terms would invalidate the bound.

---

## D2-M5. TT reference success and residuals still need a measurement-level error ceiling

**References:** 80. Prior R3 §4.1.

The new controls address the main R3 procedural failure.

The previous contraction proof used specific componentwise displacement and wavevector bounds. The new plan should state the corresponding bound for every actual TT orientation and preparation.

A successful BVP solve with residual \(10^{-12}\) does not automatically establish that the extracted determinant Hessian meets its required precision.

The historical mixed-link discrepancy was approximately \(7.54\times10^{-7}\) at \(\epsilon=0.01\). Freeze an acceptable extrapolated discrepancy in the final physical observables, with independent reference and discretization allowances.

---

## D2-L1. Several numerical constants are rounded while described as exact

**References:** 31–32, 79, 134.

For example,

\[
1094/7776=0.14068930041152264.
\]

The displayed density is suitable for presentation. It is insufficient as a verbatim canonical key.

Similarly, the exclusion threshold is \(11.245730026707708\), while the text uses \(11.2457\). Store the defining expressions or full-precision values for decision logic.

## D2-L2. The plan's closure labels are premature

**References:** 3, 159, 178.

“Closing 100%,” “complete,” and “machine-verified” are inaccurate descriptions of the current design.

Several requirements remain future implementation obligations. No executed validator or measured large-worker memory result exists within the authorized evidence.

---

# 5. Independent Section 7.2 resource audit

## 5.1 Method

I used the supplied measured timing anchors and the specified cubic extrapolation for every other size,

\[
t_N=17.366(N/900)^3.
\]

For \(S\) optical shards,

\[
H_{\rm thread}=\frac{13St_N}{3600}.
\]

The stated four-matrix memory model simplifies exactly to

\[
\begin{aligned}
M_{\rm worker}
&=0.50+
\frac{4(4N)^2(16)}{2^{30}}\\
&=\boxed{0.50+\frac{N^2}{2^{20}}\ \mathrm{GiB}}.
\end{aligned}
\]

For worker cap \(w\),

\[
M_{\rm package}=wM_{\rm worker}.
\]

I distinguish ideal continuous-work wall time \(H_{\rm thread}/w\) from the equal-duration indivisible-shard schedule

\[
H_{\rm batch}
=\left\lceil S/w\right\rceil
\frac{13t_N}{3600}.
\]

The latter assumes separate packages and homogeneous shard durations within each size. Real scheduling may differ.

## 5.2 Geometry audit

All stated Stage 1 optical site counts pass.

| Geometry | Density multiplier | Recomputed \(N\) | \(4N\) |
|---|---:|---:|---:|
| \(4^5\) | 1 | 144 | 576 |
| \(4,6,4,6,4\) | 1 | 324 | 1296 |
| \(4,6,4,6,6\) | 1 | 486 | 1944 |
| \(4,8,4,8,4\) | 1 | 576 | 2304 |
| \(4,6,4,6,4\) | 1.5 | 486 | 1944 |
| Same | 2 | 648 | 2592 |
| Same | 3 | 972 | 3888 |
| \(6,6,6,6,4\) | 1 | 729 | 2916 |
| Same | 2 | 1458 | 5832 |
| \(6^5\) | 1 | 1094 | 4376 |
| \(8,6,8,6,4\) | 1 | 1296 | 5184 |

The deferred geometries independently give \(1728,2025,2304\), as specified.

The B-stage geometry counts \(144,216,288,384,432\) also pass.

## 5.3 Every package recalculated

The following numbers use unrounded intermediate arithmetic. For the mixed-density package I infer worker caps \(48,48,40\) in increasing \(N\) order, which reproduce its displayed wall and RAM figures.

| Package | Primary + check | Thread-hours | Ideal wall-hours | Four-matrix model GiB | Finding |
|---|---:|---:|---:|---:|---|
| P58_0 | 4+0 | 0.150000* | 0.037500 | 2.000* | Unpriced reference workload |
| A1_Pol4 | 768+144 | 0.233827 | 0.004871 | 24.949 | Arithmetic passes, inventory caveat |
| A1_Pol6 | 528+144 | 2.048107 | 0.042669 | 28.805 | Arithmetic passes, inventory caveat |
| A1_Pol6_L4_6 | 288+48 | 3.317884 | 0.069123 | 34.812 | Pass |
| A1_Pol8 | 162+27 | 3.479385 | 0.072487 | 39.188 | Pass |
| A2_Mass | 576+144 | 12.828400 | 0.267258 | 48.327 | Pass conditional on reuse |
| A3_Dens_Pol6 | 384+72 | 15.070918 | 0.353476 | 56.041 | Pass with inferred caps |
| A3_Dens_W6 | 96+24 | 31.993882 | 1.142639 | 70.764 | Continuous-work arithmetic passes |
| A4_Wave6 | 288+48 | 10.949120 | 0.228107 | 48.327 | Pass |
| A4_Iso6 | 192+48 | 27.031885 | 0.750886 | 59.090 | Continuous-work arithmetic passes |
| A4_Wave8 | 192+48 | 44.940652 | 1.404395 | 67.258 | Continuous-work arithmetic passes |
| B1 | 796+0 | 1.700000* | 0.035417 | 32.543 | Work inventory incomplete |
| B2 | 960+0 | 2.080000* | 0.043333 | 32.543 | Work inventory incomplete |
| B3 | 714+0 | 0.750000* | 0.015625 | 27.797 | Work inventory incomplete |

\* Supplied assumptions. No independently reconstructible timing model is given for these workloads. The P58_0 memory value is also an assumption.

### Published subtotal audit

The printed columns sum correctly:

\[
\boxed{6695\text{ shards},\quad156.57\text{ thread-hours},
\quad4.46\text{ wall-hours}.}
\]

The optical rows independently reconstruct to

\[
3474+747=4221\text{ shards},
\]

\[
151.89405860566401\text{ thread-hours}.
\]

Accepting the supplied P58_0 and B estimates gives:

| Quantity | Published | Recomputed from unrounded rows |
|---|---:|---:|
| Single-pass shards | 6,695 | 6,695 |
| Single-pass thread-hours | 156.57 | 156.574059 |
| Single-pass ideal wall-hours | 4.46 | 4.467786 |
| Two-pass shards | 13,390 | 13,390 |
| Two-pass thread-hours | 313.14 | 313.148117 |
| Two-pass ideal wall-hours | 8.92 | 8.935572 |
| Two-pass VM cost at assumed rate | \$18.73 | \$18.764700 |

The small differences come from summing rounded rows. They are not the principal cost defect.

## 5.4 Shard inventory qualifications

### A1_Pol4 and A1_Pol6

The published fermionic counts reproduce exactly:

\[
3(6\cdot32+4\cdot16)=768,
\]

\[
3(4\cdot32+2\cdot8+2\cdot16)=528.
\]

However, the 16-hol and 32-real sets overlap in four nodes on each shared seed.

If all shared calculations are reused, the source manifest should remove 60 duplicate Pol4 and 36 duplicate Pol6 shards under the stated paired second-step convention.

The advertised four triangle controls in each row are also absent from the arithmetic. They may be inexpensive, but require an explicit separate cost or batching rule.

### A2_Mass

The count

\[
2\cdot4\cdot8\cdot3\cdot3=576
\]

is correct for three additional masses. The \(m=1.5\) measurements must be physically identical to the reused baseline preparations, including the selected seeds, twists and second-step nodes.

### A3_Dens_Pol6

The primary count is correct:

\[
(6+6+4)8\cdot3=384.
\]

The three size-specific thread-hours are approximately

\[
1.658942,\quad3.932307,\quad9.479669.
\]

The stated \(0.35\) hours follows from assigning 48, 48 and 40 workers respectively. This assignment should be written explicitly.

### B1

The internal sum

\[
160+120+320+196=796
\]

is correct.

The stated B1a scientific inventory, however, contains

\[
(6\cdot2+6\cdot2+4\cdot3)\cdot2\cdot5
=\boxed{360}
\]

seed–direction/harmonic–boundary–mass measurements.

Even ignoring the additional BoxL4 direction gives 300.

A count of 160 could represent batching all harmonics and directions within a task. Its cost would then depend on the batch contents. No such algorithm or timing is supplied.

The B1b count of 120 is plausible for three densities, four seeds, five masses and two boundary conditions.

The B1d count is exactly \(7\cdot7\cdot4=196\).

The 320 adaptive B1c shards have no derivable relationship to the required adaptive cells, regulators and coupled jackknife repetitions.

### B2

The bulk count passes:

\[
3\cdot4\cdot16\cdot2=384.
\]

The periodic wall scan requires

\[
2\text{ boxes}\cdot4\text{ seeds}\cdot2\text{ widths}
\cdot12\text{ masses}\cdot3\text{ fluxes}
=\boxed{576}
\]

**per operator**.

Running both 3A and R2 requires 1152 wall preparations. If only one operator is intended, it must be specified.

Adaptive continuous twist certification and pole verification have no separate workload allocation.

### B3

The numerical sum

\[
306+204+204=714
\]

passes.

The scientific inventory cannot be reconstructed from those three numbers. The design includes two E2 maps, two range parameters, continuous and integer neutral multiplicities, exact derivative verification, calibration, stationary branch continuation, contact optimization and uncertainty replicates.

No corresponding task decomposition is supplied.

## 5.5 Indivisible-shard wall time

The three largest packages demonstrate the scheduling discrepancy.

| Package | Shards | Workers | Batches | Ideal wall-hours | Separate-batch wall-hours |
|---|---:|---:|---:|---:|---:|
| A3_Dens_W6 | 120 | 28 | 5 | 1.142639 | **1.333078** |
| A4_Iso6 | 240 | 36 | 7 | 0.750886 | **0.788430** |
| A4_Wave8 | 240 | 32 | 8 | 1.404395 | **1.498022** |

Applying the same separate-batch calculation to the other optical rows gives

\[
H_{A,\rm batch}=4.693129668787423.
\]

Retaining the optimistic supplied P58_0 and B wall contributions gives

\[
H_{\rm pass}=4.825004668787423,
\]

and therefore

\[
\boxed{
C_{\rm two\ passes}\approx \$20.2650
}
\]

at the plan's assumed hourly rate.

This is an illustrative scheduling scenario. It excludes unpriced scientific work, and a mixed-task scheduler could recover some unused capacity. The stated \$18.73 remains unsupported as a conservative estimate.

## 5.6 RSS and operational safeguards

The largest four-matrix model is correctly calculated:

\[
28\left(0.5+\frac{1458^2}{2^{20}}\right)
=70.76402282714844\ \mathrm{GiB}.
\]

The four-matrix model itself remains conditional. It does not prove simultaneous worker RSS, including transient matrix products, geometry storage, conjugation copies, solver workspace, allocator retention and parent-process memory.

The largest single-stencil times under the supplied model are:

| \(N\) | Seconds per complete stencil |
|---:|---:|
| 1094 | 405.478272 |
| 1296 | 674.109776 |
| 1458 | 959.816458 |

A two-minute calibration observation cannot validate complete-stencil throughput or peak lifetime at these sizes under the plan's own speed assumption.

Additionally, the claimed \(<1.6\%\) bosonic overhead follows approximately from \(1/4^3\) for identical cubic kernels. It is not a demonstrated bound on the complete bosonic workflow.

The plan should use measured guest memory, full representative worker lifetimes and cumulative spend commitments before advancing each expensive package. Completion-triggered shutdown should remain in place without an unauthorized duration deadline.

---

# 6. Required changes before GPT Pro

I recommend a narrowly targeted `probe58_v3`.

| Priority | Required design revision |
|---|---|
| **1** | Replace or explicitly renormalize the wall profile and prove realized plateau, crossing and resolution properties. |
| **2** | Complete T4a/T4b trace-density definitions, UV treatment and numerical error contracts. |
| **3** | Correct the Richardson coefficient and replace the false error enclosure. |
| **4** | Freeze all charged, neutral and E2 scalar maps, calibration and total-action normalization. |
| **5** | Require validated stationary roots and a complete joint-contact admissibility predicate. |
| **6** | Publish the full K0 cell inequality and define a useful-enclosure acceptance criterion. |
| **7** | Repair the statistical equivalence tests, twist-matched rotations and residual-winding terminology. |
| **8** | Complete the primitive schema and continuous-certificate validation requirements. |
| **9** | Generate the actual scientific task inventory and eliminate the fail-fast dependency cycle. |

# 7. Final referee disposition

**`REVISE_BEFORE_GPT_PRO` — 4 Critical / 12 High / 5 Medium / 2 Low.**

Several scientific foundations survive this audit:

- The 13-node stencil has the intended order after correcting its coefficient.
- The 16-hol C-parity closure and winding projector are mathematically sound.
- The distinction between raw wave rays and conditional uniform-field reconstruction is appropriate.
- The log Neumann remainder remains valid under its stated hypotheses.
- The K0 Duhamel route admits a defensible separate bound.
- The revised E2 operator construction preserves the important Hermiticity and full-Hessian properties.
- The corrected optical geometry and four-matrix arithmetic largely pass.

The strongest reason to stop is the wall experiment. It would spend computation scanning a nominal negative-mass interior that frequently does not exist. The corresponding spectral interpretation could be wrong even with perfect numerical implementation.

**No GCP launch is justified by this revision. P57B remains deferred.** The design supplies no independent dynamical input for `E06-2` Newtonian free fall.

**Repository changes: none. Commit IDs created: none. GCP spend: \$0.**