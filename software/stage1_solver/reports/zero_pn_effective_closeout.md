# Effective 0PN M1–M3 package — causal PDE follow-up

**28 November 2026. Uncommitted against `89ab484e`; reviewed by one fresh non-author leg (Claude Opus) plus orchestrator verification (Grok leg waived by user due to login unavailability), with all blocking wording findings (B1–B3) folded below.** Deliverable: test causal dynamical fidelity and finite-box behavior with the unchanged effective action/PDE. All three requested new controls completed, bringing the PDE set to 14 cases. No original trajectory was rerun. The accepted R4 state and blind radius 3 were not loaded or modified; the old survival job was stopped only on the user's explicit instruction.

**The causal comparison explains the preceding instantaneous mismatch.** Exact frozen-partner spectral gradients combined with the proposed open-space self mass give these maximum fractional discrepancies over `18≤t≤24`:

| Box | Separation 40 | Separation 80 |
|---|---:|---:|
| `L=256` | 0.0007550780084089048 | 0.00029628834881423316 |
| `L=384` | 0.0007343549712486297 | 0.00015927666390158635 |

Pre-crossing (`18≤t≤24`), the data discriminate cleanly between open self-mass (`≤0.076%` at `L=256`) and static box self-mass (`0.99%`) or current-position partner forcing (`2.4%`). After nominal wave crossing (`50≤t≤60`), the instantaneous-position/open-self-mass comparator has maximum discrepancy `0.00612169927005235` (below the ~1.5% stop allowance), whereas the frozen comparator diverges to `0.17475745298665957`. Post-crossing therefore cleanly discriminates instantaneous-position forcing from frozen forcing, though it does not by itself isolate open vs box self-mass (`0.61%` vs `0.49%`) or assign the residual specifically to `v²/c²` (exact collinear Liénard–Wiechert forcing has no `v²/c²` term, leaving `O((ad/c²)²)`). The comparison uses observed positions and intakes and an algebraic self mass; it is a consistency test, rather than an exact solution of arbitrary retarded self-history.

**Three-box raw trajectories track the computed static finite-box bias without image multipliers.** At `t=24`, the separation-40/separation-80 acceleration ratios are:

| `L` | Body 1 | Body 2 |
|---:|---:|---:|
| 192 | 7.22054023347528 | 7.005390517406287 |
| 256 | 4.628745011253238 | 4.485268468432928 |
| 384 | 4.070866843926344 | 3.945100415320329 |

These raw values track the independently computed periodic static-box bias rather than establishing open-domain convergence: the largest box (`L=384`) still carries initial static box/open force ratios `1.0696810587620165` (`+7.0%`) at separation 40 and `1.029316074794632` (`+2.9%`) at separation 80 (their ratio `1.039` accounts for essentially the entire `3.6%` gap between raw `4.071` and the open static causal-mass benchmark `3.931`). Because the periodic zero-mode bias decays asymptotically only as `~+28/L`—with a non-monotone crossover at `d=80` (`−40.0%` at `L=192`, `+2.9%` at `L=384`, `+3.2%` at `L=768`, then `1/L`) and growing `d=40` raw `G/G_iso` steps (`−0.0037` then `−0.0166`)—three boxes establish consistency with the static box bias rather than infinite-domain convergence (reaching `<1.5%` static bias requires `L ≳ 1900`).

**Budgets remain controlled.** The crossing run's maximum energy error/kinetic transfer is `3.422970337938686e−6`, total-momentum change `1.3883688052664217e−18`, and sampled mean-drop error `4.644548634580303e−14`. Total momentum is `ΣM_body v+P_field` (matching the dynamics' bookkeeping consistently; the direct dynamical test against double-counted carrier inertia is the pre-crossing acceleration agreement, not momentum conservation alone). Every original raw input hash and instantaneous summary record is preserved.

**M1–M3 interpretation and compactness:** the conditional virial identity

\[
M=\frac{2E_f}{3c_s^2}+\frac{2E_r}{3c_w^2}+\frac{4E_i}{3c_\gamma^2},\qquad E_i=E_f+E_r
\]

closes `M=E₀/c²` at equal speeds and fixes exact order-unity compactness `G_eff M/(Rc²)=1/(1+ζ)` (`2/3` for `ζ=1/2`, `1` for `ζ=0`). Consequently `(v_K/c)²=(R₁+R₂)/[(1+ζ)d]`, so finite-separation shielding `−[ζ/(1+ζ)](R₁+R₂)/d` is `1PN`-sized (`−ζ(v/c)²`), Kepler speed at `d=40` is `v_K/c≈0.29–0.35`, and M2's retained radial monopole `γ_d/(μΩ_K)∼0.16(v/c)⁵` reflects `ζ²(R₁R₂/d²)(v/c)` at fixed compactness. The reserved `(7,10)` run (`2.22×10⁻¹⁶`) verifies linear scaling of the stipulated constitutive laws (guaranteed for linear `R¹` scaling; broken by `R²` area tension) rather than serving as an independent prediction. Asymptotic 0PN free fall follows from the analytic `1/d` expansion (`F/F_∞=1−[ζ/(1+ζ)](R₁₀+R₂₀)/d+O(d⁻²)`); the 72 ODE trajectories verify numerical integration of that reduced model (`1.4×10⁻¹⁷` on the analytically closed `T+V+E_rad` budget), with the three-point `1/d` quadratic serving as exact interpolation. The live PDE tests support causal dynamical fidelity and consistency with the quantified periodic-box bias. No action, PDE, source sign or physical parameter was adjusted. Work stops here for checkpoint commit approval.

## Explicit Assumptions & Microscopic Substrate Obligations

| Effective input/result | Independent obligation |
|---|---|
| Reversible glide; zero assigned bare mass/wall | Conversion-front mobility and inertia |
| Reciprocal coupling gives `C/D=1`; receiver tow probe | Horizontal recoil routing and physical bulk response |
| Linear NG rim and chosen `S_len/a` | Derive opening law and coefficient |
| Neutral conserved-action `B/R` mode | Confinement, stability, absence of extra long-range forces |
| Equal-speed virial closure | Independent `c_s`, `c_γ`, `c_w`, reference `c` measurements |
| Fixed-drop ensemble and numerical uniform return | Physical reservoir budget; `R-S14a-01` remains open |
| Rim-branch radial monopole, leading 2.5PN scaling | Eccentric-binary discriminator; full causal radiation |
| Held-width PDE; relaxed-width ODE | Distinct preparations; curved startup remains a transient, not a steady-drag bound |

Read the [methods, exact numbers and limitations](zero_pn_effective_closeout_methods.md), [M3 manifest](../../../research/pde_ledger_v3/_measurements/zero_pn_effective_m3.json), [PDE reduction](../../../research/pde_ledger_v3/_measurements/zero_pn_effective_wave_summary.json), and [causal/convergence figure](figures/zero_pn_effective_wave_causal.png). [Original-budget figure](figures/zero_pn_effective_wave_live.png) · [ODE figure](figures/zero_pn_effective_ode_live.png) · [M1–M2](../../../research/pde_ledger_v3/_measurements/zero_pn_effective_closeout.json) · [Kepler continuation](../../../research/pde_ledger_v3/_measurements/zero_pn_effective_resume.json). All evolution uses substrate time `t`; operational `τ` never rescales the PDEs.
