# Tier-1 Sprint 13A — Blind physics audit

**Verdict: PHYSICS BUG FOUND.** Gate 1's principal inequalities survive. Gate 2 overstates the reopened window, and Gate 3 calculates the binding threshold for the wrong relative Hamiltonian.

Reviewed the [script](research/substructure_gates/tier1/s13a_active_closure_and_dimer.py), [saved JSON](research/substructure_gates/results/s13a_active_closure_and_dimer.json), [run3 stdout](_scratch/s11c/s13a_run3/stdout), [outcome](_scratch/s11c/s13a_run3/outcome.json), and independent GPT Pro checks. HEAD is `c279b0c7f`. Both Sprint 13A artifacts are uncommitted.

## 1. Gate 1 — Substantially correct

- **1A.** The infinite-tail Schur recurrence, polar-isometry argument, 24-plaquette/56-edge star and 36-dimensional Wilson Hamiltonian are correct. The reduced bright-state spectrum supports \(c=6.485851\). However, lines 540–564 certify only the universal and single-star bounds rationally. The advertised \(L=4,24\) certificates are floating-point evaluations.
- **1B.** The Slater rotation, bipartite cancellation, determinant-phase contribution, fourth-moment estimate, sixth-moment Hermite majorant and rational gain \(0.6819758478797037\) check out. The direct derivative is a finite difference on one link. The \(T^3\) test checks an upper inequality, not an independent exact trace identity. The reported direct ceiling \(6.7830\) rounds the computed \(6.783020392736644\) inward. Use \(6.7831\) for that enclosure.
- **1C.** The rational tension benchmark survives. Its stronger Slater result follows from tighter anchors and slope \(6.27\), explaining the difference from GPT Pro.
- **1D.** The occupation signs, translated electric cloud, integer multipliers, Gauss constraint, moment factorizations and shifted-measure quadrature are consistent. All seven moments and 151,761 terminal states agree with the independent reference. The bounds apply to second-order coefficients only.

## 2. Gate 2 — Reopened window overstated

**A stronger bound already available within Sprint 13A excludes the supposedly open \(g=0.010\) row.**

Lines 816–818 discard Gate 1B's sixth-moment improvement. At uniform activation \(x\), the Wilson operator scales as \(x h(1.5+1/x)\). Consequently the valid fermion cost ceiling is \(xF_6(1.5+1/x)\).

Using the same polar certificate and Slater floor gives conservative improved anchors

\[
H(0.1)\ge0.076,\qquad H(0.2)\ge0.084.
\]

For the latter, the rescaled rotor coefficient exceeds \(0.642\), and Schur elimination gives gauge cost below \(0.2(5.575)\), while \(F_6(6.5)<0.345\).

Joining these anchors to \(H(1)=0\) raises the previous chord by at least \(0.0154\) on \([0.1,0.2]\) and \(0.0226\) on \([0.2,0.4]\). At \(g=0.010\), the resulting additional tension exceeds

\[
2\left(\frac{0.14(0.0154)}{0.54}
+\frac{0.22(0.0226)}{0.525}\right)>0.0269.
\]

Thus \(T_{\min}>0.2759>0.2741214762328144=T_{\rm cap}\). The same improvement excludes the reported \(g=0.012\), \(x=0.9\) opening.

Additional defects follow.

- **Barrier interpretation, lines 855–909.** Failure of a conservative cell enclosure does not establish barrier collapse. The improved chord at \(x=0.4\) is \(0.063\), exceeding the mixing cost even at \(g=0.030\). The claimed \(0.02913\) boundary is therefore not a physical barrier threshold.
- **Exterior and hierarchy, lines 896–909, 1213–1242.** The fallback unnecessarily inflates \(J_{\max}\). At \(g=0.025\), analytic maximization of the original piecewise chord gives \(J_{\max}\le2g^2/6.27\approx0.00019936\), versus the saved \(0.0007071421392139214\). Furthermore, \(J_{\max}>J_{\rm cap}\) cannot exclude a smaller actual \(J\). The printed \(0.05192\) uses the hardcoded S12 slope \(5.86\).
- **Invalid arc coverage.** When the second barrier test fails, the code allows \(x_e=0.4\) but resumes tension integration at \(u=0.01\). Those crossings are unproved.
- **Missing core tension.** For the direct \(D=8\) coherent path through \(A\), Cauchy–Schwarz adds \(2K[2\arccos\sqrt{0.4}]^2/D\approx0.19628\) to the outer-arc floor. This also excludes \(g=0.015\) under that additional path assumption.
- **Live comparison.** The one-grain coefficient ceiling at \(\Delta=6.60\) cannot establish finite-\(g\) pressure or coherent-wall viability. The sweep also mixes \(M=392.62\) with \(392.6195866140589\) and uses rounded floating-point bisection inputs.

No complete exclusion or surviving physical window follows from this audit.

## 3. Gate 3 — Incorrect binding threshold

The inhomogeneous Gaussian trial is sound. Full row rank permits injective loop coordinates. Completing the dual Gaussian square gives the stated \(1/G_{pp}\) exponent, shifted-lattice domination bounds the odd marginal, and differentiating Poisson summation gives the correct electric trace inequality.

The pure-gauge repulsion bounds have the correct subtraction direction. The additive diagnostic is appropriately distinguished from a coupled variational upper bound.

**The principal defect is at lines 1428–1446.** The implemented swap Laplacian removes both the forbidden hop and its diagonal contribution. The Green-function Schur complement removes only the origin. With \(t=2K\), the actual operator is

\[
H_{\rm swap}=H_{\rm Dirichlet}-tP_{\rm adj},
\qquad V_{\rm crit}=t-\frac1{G_{\rm eff}}.
\]

The script omits \(+t=0.5\). Its \(32^4\) zero-mode-deleted sum also cannot supply an exact infinite-volume threshold. Using the independent [Probe 29 Green function](research/substructure_gates/results/probe29_3d_stage3_alpha_em_layer_vs_thick_results.json#L439), the corrected threshold is approximately **\(-2.088\)**, versus the saved **\(-2.597551038770056\)**.

Other defects are:

- The diagonal pair has **one** shared plaquette, as the JSON correctly records. Five sampled fluxes do not certify its continuous minimum. The sampled zero-flux minimum is independently supported by eliminating the inactive leaves and maximizing the imaginary-frequency determinant at zero flux.
- The dimer rotor lower bounds use finite Fourier truncation without tail certificates. Their numerical precision cannot justify the advertised exact rigorous enclosures.
- The relative solver drops other overlapping gauge geometries, including \(r=(2,1,0,0)\). It uses static energy differences without dressed hopping or cloud rearrangement. Neither diagnostic determines mobile \(b_2-2b_1\).
- The advertised \(L=6\) comparison and explicit three-dimensional gauge Krylov calculation are absent. The implemented two-loop Fock calculation remains a valid variational diagnostic.

## 4. Numerical consistency and scope

All **24 stdout lines reproduce byte-for-byte** from the saved JSON and script formatting. Run3 records exit code `0`, zero stderr and verified limits. Zero hardcoded targets cannot be certified, particularly the fixed slope at line 1242 and copied pressure endpoint at line 1345.

Automatic approval review rejected the fresh guarded determinant and Green-function calculation with `approval request failed`, without a substantive reason. I used analytic checks and existing independent measurements instead. No unguarded numerical run, synthetic JSON-tamper fuzzing, repository edits or commits were made.

PHYSICS BUG FOUND