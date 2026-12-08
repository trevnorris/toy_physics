# Model M M1d · Findings

**The flat Wilson kinetic term has a unit sine cone.** Direct application of the pinned four-spin stencil gives a maximum matrix-identity error of 1.1e-14. At δ=0.05 the six mass-subtracted free curvatures span 0.999559412–1.000000001. The Wilson mass block accounts for the finite-step departure from unity. At H/a=8 the zero-mode weighted link is 0.91636532, and the full smooth stencil gives **0.91632505**. All 48 paired spatial/temporal tests have Holm-adjusted p=1. Four replicas per preparation leave appreciable uncertainty on anisotropy. These Euclidean data do not determine a common interacting pole speed.

| Sector | Result |
|---|---|
| Exterior and shedding | The resting exterior has cₛ=c and a quadratic phase portal. A massive radion can decay to two bulk phonons. At ε=0.5 the calculated Γ/mᵦ is 4.46393e-07 (g/v²)² m³/Kθ. Two-phonon exchange gives potential r⁻⁹ and force r⁻¹⁰. Rolling backgrounds give cₛ²/c²=5/7 or 1/2 at the two M1.1 anchors, zero static single-phonon exchange, and a moving-source channel. |
| Charge | A periodically returning same-position tube has zero 4D charge. A localized first-brane charge needs a distinct flux termination. At ε=1e-06 and g₄²q²=4πα, the BPS value of Kθma⁴ is 1.53351. An elementary fixed-side scalar force survives in neutral matter. The electrostatic BI core plus J/R expands without a growing energy. |
| Wall and compact gauge sector | At ε=1e-06, mH₀=16.58809758, the M1.1 face width is 18.35084443, and mᵦ/m=0.0007071061365. The smallest stipulated monopole line cost is 10.215292 against ln7=1.945910. This screens straight crossing defects under the stated estimate. |
| Gravity | Scalar PV with zero shift gives α₁=−8 and α₂=−1. A single flat-space embedding coordinate and a smooth elastic displacement supply no linear TT carrier. Paper 6A supplies a conditional Einstein reference. A dynamical metric and universal mouth free fall remain open in Model M. |

![Four panels showing wall lengths, curvature speeds, paired ratios and species slopes](figures/model_m_stage1d.png)

**Audit disposition.** Two independent CAS implementations check 101 named identities. The accepted Wolfram outputs contain zero kernel messages. The earlier high-precision shooting run emitted 4 messages and exited unsuccessfully. The historical zero-message gate failed. The corrected solver uses exact rational trial values at the inner integration boundary. An initial BVP seed exceeded the mesh budget, and an initial SymPy expression needed factoring before substitution. The successful outputs replace those attempts. Independent blind review is pending.

**Baseline.** Master at b45e46fa42423397458929b939d3ab4136ee9a15, immediately above a7e87f8c927fe886a09e7563422e97d81692ddbe. The measurements reuse the archived fields' reduced data. [Methods and tables](model_m_stage1d_methods.md) · [Sealed inventory](../../../research/pde_ledger_v3/_measurements/model_m_stage1d.json)
