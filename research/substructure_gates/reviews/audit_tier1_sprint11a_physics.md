# Tier-1 Sprint 11A — Independent physics audit

**The projected-hopping operator inequalities are sound. The claimed clearance of seven parameter configurations at \(K=1\) does not survive a stronger bound obtained from the script’s own equations.**

I audited the [script](research/substructure_gates/tier1/s11a_discrete_active_preflight.py) and [saved results](research/substructure_gates/results/s11a_discrete_active_preflight.json) without consulting previous reviews. Both files are untracked at HEAD `f9cf578a7`. No files were changed.

## 1. Gate 1 — Constant hopping

The two-state compression is correct. With \(\delta=2d+1/(2\beta)\), the compressed Hamiltonian has diagonal entries \(0,\delta\) and off-diagonal magnitude \(t_f\sqrt{m_b}\). Its lowest eigenvalue gives the stated \(D_b\). The bipartite open-block counting, fermionic signs, neutral-sector dimension, Gauss flux assignment and block-tiling argument check out.

**Numerical defect.** The [saved heavy-mass dimer](research/substructure_gates/results/s11a_discrete_active_preflight.json#L17-L23) violates Rayleigh–Ritz.

| Quantity | Saved value |
|---|---:|
| Two-state gain | 2.4999609318606352e-05 |
| Full 70-state gain | 2.4999585222283007e-05 |
| Ratio | 0.9999990361320036 |

The ratio must be at least one. The discrepancy is consistent with loss of absolute eigenvalue precision at \(d_e=10000\). The full ED result needs refinement.

The reference vacuum bracket, activation inequality, conservative shoulder rectangles, convex core-energy inequality, three-polarization harmonic ZPE and Gaussian-flow upper-bound construction are mathematically consistent. The core mass conversion remains conditional on the assumed gravitational budget and core geometry.

## 2. Gate 2 — Projected hopping

**Both many-body fermion bounds pass analytically.** Blockwise trace concavity gives the site contribution

\[
-2\left(\sqrt{d_i^2+\frac{t_f^2}{2}
\sum_{j\sim i}w_{ij}^2}-d_i\right).
\]

For P2, inactive contributions vanish. For P1, each active–inactive edge costs at most \(t_f^2/(8d_e)\) on its inactive endpoint. Eight incident edges per active site establish the stated additional \(t_f^2/d_e\) bound. Both models have exactly zero hopping in the all-inactive sector.

The inversion roots, strict single-corner conditions, monotone cell estimates, pure-gauge scaling identity, gauge chord inequality and harmonic hill formula also pass within their stated preparations.

### Decisive defect — The clearance test omits a stronger available bound

At the actual \(\Delta_{\rm cert}\) used in [lines 912–981](research/substructure_gates/tier1/s11a_discrete_active_preflight.py#L912-L981), the coherent potential satisfies

\[
U(x)\ge
x C_g(\beta)-\sqrt{x}C_g(\beta\sqrt{x})
+0.08x-2\sqrt2g\sqrt{x(1-x)}.
\]

This follows directly from the gauge scaling bound and
\(f_{t_{\rm eff}}(d(x))\le x f_{t_f}(d_a)\). I have conservatively discarded the additional positive P1 contribution.

The gauge difference equals

\[
\frac{\sqrt{1+24\beta^2x}-1
-x(\sqrt{1+24\beta^2}-1)}{2\beta}.
\]

It is concave in \(x\). Checking both endpoints establishes that it exceeds \(0.30\) throughout \(0.10\le x\le0.40\) for both saved \(\beta\) values. The remaining terms are positive there. Every saved \(x_*\ge0.40\).

Consequently, using the script’s own coherent mass functional,

\[
M_{\rm outer}(K=1)>
\frac{6400}{3}\sqrt{0.30}
\left[\arcsin\sqrt{0.40}-\arcsin\sqrt{0.10}\right]
>414.72>392.6195866140589.
\]

**All twelve configurations fail this coherent shoulder test at their saved certified activation penalties.** Seven `clears_all_operator_lower_bounds_at_K1` entries therefore require correction. This conclusion does not exclude other activation penalties or entangled wall preparations.

### Additional defects

- **Coexistence diagnostic**, [lines 553–609](research/substructure_gates/tier1/s11a_discrete_active_preflight.py#L553-L609). Endpoint degeneracy does not establish first-order coexistence. For \(g>0\), the negative mixing term dominates near \(x=0\). All twelve saved zero minima miss a negative dip. The 41-point sampling is insufficient.
- **Constant low-\(g\) control**, [line 997](research/substructure_gates/tier1/s11a_discrete_active_preflight.py#L997). The reported core value uses a rounded threshold and omits the mixing term and correct inactive weighting. It is a weaker numerical floor here, not the stated \(L_{\rm conv}(x_*)\) evaluation.
- **Gauge support**, [lines 1033–1046](research/substructure_gates/tier1/s11a_discrete_active_preflight.py#L1033-L1046). The last certified positive rectangle does not establish an upper bound on positive support. The harmonic approximation also loses weak-coupling control as \(x\to0\).

## 3. Gate 3 — Entangled dimer

The 630-state Hamiltonian construction passes inspection. Swap cancellation on identical orbitals, the \(\nu\) penalty, transverse mixing, flux energy, projected hopping, Hermiticity and observable normalizations are correct. The connected correlator uses exchange symmetry. Tiny gaps and entropies require numerical precision qualification.

Independent numerical rediagonalization remained unavailable because the required systemd guard could not run in the sandbox and escalation approval failed. I did not bypass containment. The analytic defects above are independently decisive.

## 4. Clearance scope

The vacuum certificates and projected-hopping inequalities remain useful. The corrected coherent obstruction applies under the prescribed wall functional. Interacting coexistence, entangled spatial wall energetics and dynamical wall formation remain open.

**PHYSICS BUG FOUND** — Incorrect projected-model clearance, unresolved heavy-dimer variational violation, false exact-coexistence qualification, inconsistent low-\(g\) core evaluation, and overstated gauge-support bound.