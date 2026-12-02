# Paper 4 Stage 1D — fixed D1 with the authorized invariant optical sector

Deliverable: consequences of unmodified D1, using the expressly authorized canonical subspace `G=div Π=0` for quantitative optical loops. **Uncommitted against `8c95845bae352351589b8f7888d3b8630ed8a9cf`; pending audit and independent review.** Initial foundations/partial-summary runs are preserved without replay. No hidden notes, production states or protected files were opened or changed.

**Reduction and characteristics.** The requested Hamiltonian identity has zero symbolic residual. With its boundary qualification, W_L drops from the integrated Hamiltonian on G=0; this is a sector selection, not a Gauss equation supplied by the original action. Both transverse polarizations obey `(ω−v·k)²=c_γ²k²`. All three local cones coincide across density variations only if `c_s,0=c_γ,0=c_ψ,0` and `(γ_p−1)/2=−(n_μ+n_ε)/2=n_cψ`, with κ_Q=0 for an exact phonon metric. A massive packet held at zero substrate group velocity ticks at `ω_rest=ω_ψ(ρ)√(1−v²/c_ψ²)` in substrate time t.

**Sources, rays and backreaction.** Fixed drains have source-inclusive interaction `U₁₂=−D₁D₂/(4πρ₀R)`, while their field-energy cross term is positive. This supplies an attractive fixed-source interaction, not a mobile-mouth inertia or universal-free-fall derivation. Ordinary point-drain density/clock changes scale as r⁻⁴ and bending as b⁻⁴. Prescribed r⁻¹/² inflow gives b⁻¹ bending but requires distributed intake `σ_req=(3/2)ρ₀√(2α_v)r⁻³/²` throughout space. Quartering flow strength reduces ray-ODE fractional offsets from leading analytic bending by factors `0.247416656450259`–`0.24990000437156382`; maximum ray-Hamiltonian drift is `8.968381592922015e-13`.

At positive quantum pressure, the literal point-drain density convolution diverges at its core. The exterior expansion and undetermined screened homogeneous term are recorded; no core law is invented. A localized Bernoulli source produces a Yukawa density response (contact response at κ_Q=0). A divergence-free spin current produces no velocity potential or rotational flow in this single-valued irrotational sector.

**One-loop results.** Entries are `(δc_W/c_γ,0, δc_ψ/c_ψ,0)/ε_loop` at specified background density, with κ_Q positive. They include exchange and quartic tadpole terms with no silent subtraction.

| Case | Q/Λ_Q=1 | Q/Λ_Q=4 | Q/Λ_Q=16 |
|---|---|---|---|
| A: pure advection, both speeds = c_s,0 | (−0.002373015, −0.002373015) | (−0.826934, −0.826934) | (−255.650101, −255.650101) |
| B: density coupling | (−0.002473024, −0.003759541) | (−0.869801, −1.017303) | (−260.429249, −271.418309) |
| C: pure advection, both speeds = 1.5 c_s,0 | (−0.001298243, −0.001298243) | (−0.493970, −0.493970) | (−164.250450, −164.250450) |

Pure-advection equality follows algebraically at this loop order; it is not all-orders speed locking. Case B splits the speeds. Common shifts grow as Q⁴; B's difference grows as Q³. These are cutoff-dependent coefficients, perturbative only when their products with ε_loop are small. The fixed-chemical-potential background shift is emitted separately. All raw Z coefficients and κ_Q=0 controls are retained. Residue integration versus direct 2D quadrature differs by at most `1.1368683772161603e-13`; doubling quadrature order changes coefficients by at most `2.6147972675971687e-12`.

The unprojected three-component theory has a longitudinal `∫dν/ν²` contribution at finite external frequency/momentum. Its tensor is proportional to `ω² k_i k_j`: it vanishes in the transverse contraction and is not a divergence of the displayed leading transverse coefficients.

Read the [methods](paper4_stage1d_class_d_methods.md), [manifest](../../../research/pde_ledger_v3/_measurements/paper4_stage1d_class_d.json), and [figure](figures/paper4_stage1d_class_d.png). One failed JSON serialization attempt is preserved; its correction changed serialization only. Stage 1C's 26 hashes and Stage 1B's 35 hashes remain protected. Stop for audit; no classification or clearance verdict is assigned.
