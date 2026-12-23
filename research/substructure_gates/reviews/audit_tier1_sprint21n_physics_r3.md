# S21N — Round-3 physics-only audit

**All R2 findings are resolved.** I found no new substantive physics, mathematical, or interpretation defects in the revised calculation.

I reviewed the [script](research/substructure_gates/tier1/s21n_curved_td_fan_periodic_bulk_and_clock.py) (P), [saved results](research/substructure_gates/tier1/results/s21n_curved_td_fan_periodic_bulk_and_clock.json) (J), and [R2 audit](research/substructure_gates/reviews/audit_tier1_sprint21n_physics_r2.md) against repository baseline `1de787156`. The S21N artifacts are uncommitted. This review independently checked the equations and saved measurements without rerunning the numerical solver.

## 1. H1-R2 — Flat constrained control

**Resolved.** P:1149–1160,1386 and J:466,501–522 explicitly restrict the conclusion to four sampled multipliers.

| \(z\) | Numerical nullity | \(\sigma_{16}\) |
|---|---:|---:|
| \(i\) | 15 | 0.019372849047065058 |
| \(-1\) | 15 | 0.02603823235802618 |
| \(2\) | 15 | 0.05630100268155473 |
| \(112.67\) | 15 | 0.14736465270514207 |

The largest classified null singular value is `2.1434320550520853e-13`, well separated from the nonzero spectrum. The reported nullity is supported at the stated numerical tolerance. No exhaustive flat-spectrum claim remains.

## 2. H2-R2 — Matched displacement diagnostics

**Resolved.** The revised calculation correctly constructs

\[
u_{\mathrm{proj}}=V_gV_g^Tu,\qquad
\delta D_{\mathrm{ref}}=D'(s_\epsilon)P(z)u_{\mathrm{proj}},
\]

with orthonormal flat-reference displacement columns and the appropriate adjacent-slab assembly. The coupled calculation correctly restores the gravitational component's original amplitude after projection.

| Pencil | Implementation | Saved measurements |
|---|---|---|
| G2 fixed-load 124 | P:1257–1266 | J:539–558,582–601,625–644 |
| G2 constrained 109 | P:1303–1311 | J:559–573,602–616,645–659 |
| G3 fixed-load 132 | P:1541–1568,1577 | J:681–699,725–743,769–787 |
| G3 constrained 117 | P:1541–1568,1578 | J:700–718,744–762,788–806 |

All twelve reported growing-root measurements contain both matched diagnostics. Independently calculated projected-to-eigenvector maximum-response ratios span approximately **0.965–1.622** for crossing hinges and **0.593–1.326** for assembled spatial hinges.

These support comparable response magnitudes. The revised interpretation correctly preserves uncertainty about curved Lie derivatives and the relative contributions of intrinsic mesh lifting and external support (P:1386,1725; J:466,855).

## 3. M1 — Frozen Fan clock

**Resolved.** P:498–499 freezes the gravitational Fan clock, while P:581–589 retains the elastic inertia proportional to \(25/\sqrt{-s_{\rm clock}}\). The coupled Hessian preserves this distinction (P:648–663). The qualification is explicit in P:58–59,1606 and J:666.

## 4. Numerical reporting

All five corrections are verified.

| Item | Verified result | Evidence |
|---|---|---|
| Flat \(\sigma_6\) | Minimum `0.06299344270229484` | P:23; J:85–90 |
| G2 singular-value contrast | Minimum `2099.1531785669617` | P:50; J:653 |
| Full G2 preparation ranges | Gauge distance ≈ \(3.3\times10^{-4}\)–\(9.5\times10^{-4}\), crossing response ≈ \(2.4\times10^{-4}\)–\(4.9\times10^{-4}\) | P:51–52; J:548–658 |
| Coupled roots | \(13.9046\) at \(c_g=0.005\), \(13.9066\) at \(c_g=0.0025\) | P:63–64,1606; J:684,703,728,747,772,791 |
| Negative exponents | `2P8EM5_TO_4P3EM5` and `3P2EM13` | P:1721–1722; J:851–852 |

## Final disposition

The revised evidence establishes numerically isolated, predominantly flat-gauge-like growing modes in the tested externally supported curved periodic TD Fan systems under both fixed-load and persistent linear-constraint evolution.

The physical origin of the instability remains open, as the revised verdict explicitly acknowledges. The complete flat constrained spectrum and stability of autonomous, covariantly conserved matter systems remain separate research questions.

**VERDICT: CLEARED**