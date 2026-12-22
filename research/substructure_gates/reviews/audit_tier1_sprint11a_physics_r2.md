# Tier-1 Sprint 11A — Blind Round-2 physics audit

**All five Round-1 findings are resolved within the stated physics scope.** The corrected results establish a coherent-wall obstruction for all twelve projected-hopping configurations at their certified activation penalties.

Audited the [updated script](research/substructure_gates/tier1/s11a_discrete_active_preflight.py), [saved results](research/substructure_gates/results/s11a_discrete_active_preflight.json), and [Round-1 findings](research/substructure_gates/reviews/audit_tier1_sprint11a_physics.md). The audited files are untracked at HEAD `f9cf578a7`.

## 1. Gate 1 — Heavy-mass dimer

**Resolved.** The Schur-complement equation has the correct sign and normalization,

\[
E=-v^\dagger(H_{ee}-EI)^{-1}v.
\]

At \(d_e=10^4\), the excited block is separated from the vacuum by approximately \(2d_e\), making the fixed-point refinement strongly contractive.

| Quantity | Saved value |
|---|---:|
| Two-state gain per site | 2.4999609318606352e-05 |
| Full 70-state gain per site | 2.4999609365479394e-05 |
| Full/two-state ratio | **1.0000000018749509** |

The Rayleigh–Ritz ordering is restored. The relative correction also agrees with the leading two-pair virtual-excitation contribution \(3/(16d_e^2)\).

One numerical qualification remains. [Lines 317–324](research/substructure_gates/tier1/s11a_discrete_active_preflight.py#L317-L324) reconstruct the Rayleigh quotient without explicitly computing the stated residual norm. Taking the minimum of the quotient and fixed-point estimate does not itself constitute a rigorous floating-point enclosure. This does not invalidate the saved ordering.

## 2. Gate 2 — Certified coherent shoulder

**Resolved.** The exact homogeneous gauge scaling follows directly from the Hamiltonian,

\[
H_g(x;\beta)=\sqrt{x}\,H_g(1;\beta\sqrt{x}).
\]

Consequently,

\[
L_{\rm cert}(x)=
\Delta_{\rm cert}x-\sqrt{x}C_g(\beta\sqrt{x})
-f_{t_{\rm eff}(x)}(d(x))
-2\sqrt2g\sqrt{x(1-x)}
\]

is a valid coherent lower bound. The [rectangle construction](research/substructure_gates/tier1/s11a_discrete_active_preflight.py#L594-L652) uses the correct extremum directions for every term, including increasing-mass configurations.

| Model | Configurations | Minimum \(M_{\rm sh,cert}\) | Maximum \(M_{\rm sh,cert}\) | Clear at \(K=1\) |
|---|---:|---:|---:|---:|
| P2 | 6 | 1401.9754082512359 | 1737.1252921507396 | 0/6 |
| P1 | 6 | 691.0460239415295 | 1513.6768918188025 | 0/6 |

Every shoulder alone exceeds \(M_{\rm ref}=392.6195866140589\). All twelve corrected clearance flags are false.

An independent analytic cross-check also survives. Since \(t_{\rm eff}\le xt_f\) and \(d(x)\ge xd_a\), homogeneity and monotonicity imply

\[
f_{t_{\rm eff}}(d(x))\le x f_{t_f}(d_a).
\]

The remaining gauge difference is concave,

\[
\frac{\sqrt{1+24\beta^2x}-1
-x(\sqrt{1+24\beta^2}-1)}{2\beta}.
\]

Its endpoint values establish a lower bound above \(0.30\) throughout \(0.10\le x\le0.40\) for both tested couplings. Every inversion threshold reaches this interval. This independently establishes \(M_{\rm outer}>414.72\), sufficient for rejection.

The P2 and P1 many-body operator inequalities remain valid, including the P1 inactive-endpoint allowance \(t_f^2/d_e\).

## 3. Endpoint-degenerate free-fermion diagnostic

**Resolved.** The revised sampling captures negative mixing dips in all twelve cases. Near the inactive endpoint,

\[
U_{\rm free}(\theta)=-2g\theta+O(\theta^2),
\]

so endpoint degeneracy cannot establish first-order coexistence.

The [saved P1 low-mass case](research/substructure_gates/results/s11a_discrete_active_preflight.json#L661-L697) correctly records its deepest sampled minimum near the opposite endpoint, at \(x=0.9999152908979118\), with \(U=-5.1586152287807395\times10^{-5}\).

These remain sampled flat-link diagnostics. They establish neither interacting coexistence nor exact continuous-arc extrema.

## 4. Constant low-\(g\) control

**Resolved.** The [corrected expression](research/substructure_gates/tier1/s11a_discrete_active_preflight.py#L1122-L1143) retains both inactive weighting and transverse mixing.

| Quantity | Saved value |
|---|---:|
| \(x_*^{\rm exact}\) | 0.9999149732165632 |
| \(L_{\rm conv}(x_*)\) | 0.07996708403773498 |
| Core mass floor | 341.1928918943359 |
| Outer shoulder floor | 839.7570456425751 |

The core floor falls below the reference supply. The coherent outer shoulder independently rejects this control at \(K=1\).

## 5. Gauge support and Gate 3 precision

**Resolved.**

- `x_last_certified_positive_cell_hi` correctly describes the last positive lower rectangle. The saved qualification excludes an interpretation as the true support endpoint.
- The harmonic photon estimate correctly acknowledges loss of weak-coupling control as \(\beta\sqrt{x}\to0\).
- The 630-state dimer construction preserves Gauss neutrality, swap normalization, projected hopping and orbital–fermion entanglement. The new double-precision caveat appropriately limits claims about tiny gaps and entropies.

A minor pre-existing qualification applies to the Gaussian optimization diagnostic. At \(\beta=0.5\), `lam_opt=5.0` is the search-boundary result. The analytic upper-bound expression tends to zero as \(\lambda\to\infty\), below the reported positive value. This row is a valid finite-search variational upper bound, with no global-optimality clearance.

## 6. Verification limits and clearance scope

I checked all twelve shoulder results, sampled minima, clearance flags and ten entangled-dimer summaries against the saved guarded-run output at printed precision. They agree.

The independent numerical rediagonalization and quadrature run could not launch because the escalation approval request failed. I preserved the required containment and did not run an unguarded substitute. The analytical checks independently establish the decisive rejection and heavy-dimer ordering.

No newly introduced physics defect was identified in the five remediations. Clearance covers the stated operator inequalities, corrected saved results, coherent local-wall exclusion under its stiffness and gravitational-budget assumptions, and qualified finite-dimer diagnostics. Interacting coexistence, alternative activation penalties, entangled spatial walls and dynamical wall formation remain open.

**PHYSICS SCOPED CLEAR** — All five Round-1 remediations, with 12/12 coherent \(K=1\) exclusions at the saved \(\Delta_{\rm cert}\), subject to the stated numerical and physical qualifications.