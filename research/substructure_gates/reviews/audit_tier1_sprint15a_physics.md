# Blind physics audit — Sprint 15A

I inspected only the two specified files, without modifying them or accessing `_scratch/`. This was an independent mathematical and numerical-consistency review of the source and saved results, without rerunning the computation.

**The central numerical results are internally consistent. I found one embedded-cluster physics discrepancy and several qualifications that prevent unconditional clearance.** The most consequential overstatement concerns Gate 3.

## Gate 1 — Active bounds

**Assessment: SCOPED CLEAR**

- **Strong lower bound** (Python lines 155–289). The canonical-axis multiplicities, closure restriction, Clifford inversion signs, even-axis parity condition and \(Y=(XW+WX)/2\) normalization check out. The closed-walk totals through length ten are consistent. The square-root Taylor truncation has the correct upper-bound direction, and the exponential truncations have the correct opposing directions for the Gaussian overlap interval. The signed treatment of longer loops is conservative under the positive polar-Gaussian trial.

  The reported combination gives
  \[
  5.667470578747796+0.8381927179338907
  -0.0479488979908304
  =6.4577143986908565.
  \]

- **Wilson upper bound** (292–593). The projector signs, disappearance of odd powers of \(d\), reduced-word equivalences, \(4^{-(n-2i)}\) normalization and plaquette extraction are consistent. The Bernstein conversion correctly certifies the degree-ten polynomial majorant on the normalized spectral interval. The rotor tail and center Schur inequalities have the correct directions. All 32 proposals are subjected to certification. The three direct Bloch comparisons agree to scaled error below \(10^{-15}\).

  The saved ceilings support
  \[
  6.4576<\Delta_0<6.67142,\qquad
  e_0\le0.9402927000846398.
  \]

- **Radial path** (596–694). Concave-hull orientation, downward rounding of the potential, upward rounding of the cap and conservative radial-bin estimates are consistent.

  | \(S\) | \(g\) | \(T_{\rm lower}\) | \(T_{\rm cap}\) | Result |
  |---|---:|---:|---:|---|
  | 6.4576 | 0.0277 | 0.53374823 | 0.53170520 | Excluded |
  | 6.4576 | 0.0278 | 0.53318483 | 0.53362476 | Inconclusive |
  | 6.61 | 0.035 | 0.66719528 | 0.66558140 | Excluded |

  The stated conditional assumptions are appropriate. One proof qualification remains. The minimization at line 656 skips paths whose maximum activation is below \(0.4\). The separate analytical argument covering those paths should be explicit, particularly for the \(g=0.035\) result.

- **Small clusters** (697–853). The integer Gram residual, square-root error allowance, Hermitian-square arithmetic and trace tangent are sound. The integer guard permits at most \(2(72)(5\times10^7)^2=3.6\times10^{17}\), safely within signed 64-bit range. The two-site certificates and edge-isoperimetric reduction give positive gaps for all eight sizes. The smallest reported gap at \(\Delta=6.343\) is \(0.104\).

- **Drift** (856–964). The origin Green-function expansion, geometric tail, decreasing shell-inverse transformation, cloud norms and second-elimination signs check out. The distance-two multiplicities and favorable swap cross term are consistent. The reported endpoint gives
  \[
  A_{\rm ext}<0.882303,\quad A_{\rm act}>1.13150,\quad
  c_\Delta>0.24920.
  \]
  The actual saved finite-\(u\) excess is \(0.00011251561457952458=480.31049185303505\,u^4\). Both advertised strict inequalities follow. This is a **necessary exterior remainder for bare coexistence**, conditional on the stated branch and trial framework.

The files establish the numerical certificates more fully than they establish the underlying variational lemmas. In particular, the Gaussian derivative-cost and colored-trial exclusion estimates are encoded as formulas without their complete analytical proofs.

## Gate 2 — Fourth-order exterior depth

**Assessment: SCOPED CLEAR for the benchmark, with corrections required to its qualifications.**

### Orbital calculation and FFT

The depth convention \(H=H_0-uV\), \(G=QH_0^{-1}Q\) gives the correct sign
\[
A_4=\frac{\langle VGVGVGV\rangle-
\langle VG^2V\rangle\langle VGV\rangle}{V_{\rm box}}.
\]

Writing \(R=v-H_4\Phi\) gives the implemented identity directly:
\[
v^\dagger H_4^{-1}v
=v^\dagger\Phi+\Phi^\dagger R+R^\dagger H_4^{-1}R.
\]

The orbit-size normalization, translation anchoring and stabilizer treatment are correct. The reported 144 and 3,965 orbits cover the required configurations. Both Hermiticity residuals are below \(7\times10^{-16}\).

For \(p=P(e)\) and \(S_2=\sum_rP(r)^2\), I obtain
\[
t_{1,\rm excl}=-4p(2S_2-p^2),\qquad
t_{1,\rm exch}=4[(P*P*P)(e)-p(2S_2-p^2)].
\]
The two forbidden endpoint sets intersect once. The subtraction and factor four are correct. At \(L=4\), the FFT and four-body evaluations agree within \(1.3\times10^{-13}\).

### Leftover cloud

Both coherent sums and degeneracies check out.

| Channel | Energy | Coherent sum | Multiplicity/site | Reported \(A_4\) |
|---|---:|---:|---:|---:|
| Flux loop | 0.025 | \(4/16+24/32=1\) | 12 | 0.6857956622 |
| Fermion pair | 2.00625 | \(1/16+14/32=1/2\) | 16 | 0.0019360493 |

**Qualification gap.** Lines 1805–1807 use \(L=16\) and spatially uniform shifted resolvents. The `scope_notes` call these exact infinite-volume leading-cloud results. They are finite-volume approximations to that leading-cloud expression.

The inhomogeneous electric shift is also omitted without explicit qualification. For an active bond lying on the loop, the square's own electric-weight convention gives an additional loop energy
\[
\delta E=\frac{0.98}{6(3.2)}
\left[4/16+5(1/8)\right]
=0.0446614583\ldots .
\]
Consequently, \(0.013/4.58\) cannot serve as a uniform relative-error estimate. The omitted shift increases the intermediate denominator and suppresses this leading contribution. The fermion calculation likewise freezes activation-dependent intermediate masses.

### Gauss clusters and cumulants

The flux parametrization, charge-transfer signs, magnetic raising/lowering amplitudes, hole hopping sign and disconnected subtraction are consistent. The square solver is exact within its specified zero/one-pair and finite-flux projection. The disjoint live-cloud Kronecker sum reproduces additivity to \(1.39\times10^{-17}\) at fourth order.

**Genuine embedded-cluster discrepancy.** Line 1392 uses exclusively endpoint activation for tree electric coefficients. On a bent three-site cluster, one of the six plaquettes incident on an edge also contains the third site. Its contribution to that edge's electric coefficient is missing. For third-site activation \(1/8\), the missing coefficient is \(0.98/192\). The square includes precisely this type of contribution at line 1642.

Fortunately, the bent-tree cumulant cancels algebraically from the reported aggregate because \(24-6(4)=0\). The discrepancy affects the individual embedded bent-tree result, while leaving this particular composite unchanged.

The \(n=4\) inclusion-exclusion arithmetic is otherwise correct, including the separation from the \(n=0\) cloud channel. The saved synthesis is consistent:
\[
6.719318636699482+0.68773171147517
-0.00036083757988753656
=7.406689510594764.
\]

The factor **64.8468 below 480.3** is a legitimate perturbative benchmark. The final all-orders disclaimer is appropriate. The observed decrease of \(t_1\) alone does not establish monotonicity of the full coefficient.

## Gate 3 — Intermediate-density crystals

**Assessment: UNRESOLVED / NEEDS FIX for the rigorous claims.**

All eight occupation patterns and their orbital energies check out.

| Crystal | \(\bar x\) | \(\bar s\) | \(e_{\rm swap}\) | \(e_\delta\) | Reported all-\(U\) estimate at 6.4576 |
|---|---:|---:|---:|---:|---:|
| Checkerboard | .5 | 0 | 1 | .125 | +1.1250 |
| Staggered dimers | .5 | .0625 | .875 | .109375 | +1.0485 |
| Chains | .125 | .03125 | .1875 | .0234375 | +.2160 |
| Planes | .25 | .125 | .25 | .03125 | +.2311 |
| Slabs | .5 | .375 | .25 | .03125 | +.0519 |
| 2D holes | .75 | .625 | .25 | .03125 | −.0657 |
| 1D holes | .875 | .78125 | .1875 | .0234375 | −.2319 |
| Point holes | .9375 | .875 | .125 | .015625 | −.3741 |

The staggered dimer construction indeed gives exactly one active neighbor per occupied site. The local \(h^2\) Cauchy-Schwarz inequality has the correct factor \(1/2\) multiplying the incident squared hopping weights and is genuinely link-independent. The zero-flux Bloch conventions and atomic subtraction are consistent.

**Two mathematical obstacles prevent the advertised rigorous classification.**

1. **Finite momentum grid** (2015–2031). The sampled polar diagonal is the exact Bloch expression for an \(8^4\) periodic supercell, up to numerical arithmetic. The infinite-volume diagonal requires the Brillouin-zone integral. No one-sided quadrature inequality or error enclosure establishes the required bound for these inhomogeneous coefficients. Uniform calibration cannot supply that missing argument.

2. **Rotor truncation has the wrong variational direction for certification** (1947–1951). The lowest eigenvalue of the \(|n|\le16\) compression is an **upper** bound on the infinite rotor ground energy. Substituting it directly into a purported lower bound is unjustified without a tail correction. The practical error may be extremely small. Gate 1 already illustrates the mathematically correct Schur-tail treatment.

The claimed five-of-eight and six-of-eight classifications therefore remain convincing numerical indications with incomplete rigorous certification. The checkerboard independently has the exact positive orbital cost \(1.125\).

The `scope_notes` correctly qualify the \(U=1\) diagnostic, but omit both issues above. The smallest positive zero-flux diagnostic is the point-hole result \(0.009596464820281092\). Its positivity deserves the stated diagnostic qualification.

## Gate 4 — Controls and consistency

All saved control values satisfy their implemented conditions.

- Missing plaquette minimum error \(0.27412595140448587\).
- Radial exclusion changes correctly between \(0.0277\) and \(0.0278\).
- Orbital disjoint additivity error zero.
- Live-cloud disjoint fourth-order error \(1.3877787807814457\times10^{-17}\).
- No-cloud \(L=16\) discrepancy \(3.3750092165441004\times10^{-8}\).
- Broken-parity odd weight \(0.0006428215746987584\).

The additivity and no-cloud comparisons are positive consistency controls. The radial inconclusive case is a sensitivity check. Calling all of them MUST-FAIL controls overstates their logical scope.

I found no material inconsistency between the inspected JSON values and their implementing formulas. The reported `overall_pass: true` follows the programmed criteria.

---

## Final verdict

**UNRESOLVED / NEEDS FIX**

The active numerical certificates, orbital RS4 calculation, FFT subtraction and composite benchmark receive scoped clearance. The outstanding physics and mathematics issues are:

1. Missing infinite-volume polar-grid certification and wrong-direction truncated-rotor certification in Gate 3.
2. Overstated exactness and omitted intermediate electric and mass shifts in Gate 2.
3. Missing third-site electric contribution in the embedded bent tree, which cancels from the reported aggregate.
4. Incomplete explicit coverage of the low-activation radial-path branch.

None of these findings establishes that the \(7.40669\) benchmark is remotely close to \(480.3\). They limit the strength of the scientific conclusions that the two files currently support.