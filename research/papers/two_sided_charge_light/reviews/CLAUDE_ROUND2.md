# Round 2: revised manuscript (25 pages)

Nov 30, 2026 · @Trevor Norris

## Verdict

This is a substantial, responsive revision, and it now reads like a paper. Nearly every round-1 item was addressed, several more thoroughly than I asked. Every new number I checked reproduces.

- **Hedging halved:** 7.8 negations per 1,000 words, down from 14.9. The internal-history language is gone.
- **Lead with results:** the abstract now opens with four results instead of caveats.
- **Decisive check added:** the dual code matches an independent standard-Maxwell code to 10⁻¹⁴–10⁻²⁰ (Table 2).
- **Three-mesh optics:** observed orders 1.9–2.3, and the group speed extrapolates to within 0.002% of the continuum.

What remains is mostly one issue. The new width control in Sec. 5.3 was built around a matched-delay statistic the data cannot supply, since no pair reaches its threshold. Meanwhile its most informative result — the *uniform* reference failing as the interface widens — is treated as a nuisance. That section needs re-reading more than new physics.

As a referee I would now ask for a minor-to-moderate revision. One substantive section (5.3), a structural reframing of G1 that Eq. 29 already supports, and a handful of smaller gaps.

## Round-1 items

Of 26 round-1 items, 20 are fully addressed, 4 partly, and 2 are still open. The partial and open rows are the to-do list.

| Round-1 item | Status | Note |
| --- | --- | --- |
| Width sweep at fixed stencil | Partial | Run, but read through the wrong statistic (see below) |
| Null-energy split | Partial | Split given for rest offsets only; the attachment-change split is missing |
| Chiral order in targets | Partial | Row added; the mapped number is missing |
| Undefined symbols | Partial | r\_BA, D\_mass and G\_eff now defined; κ in Eq. 30 is not |
| Paper 1 reference, author block | Open | \[30\] still has no author or DOI; no author block on the title page |
| Geometric schematic | Open | Figure 1 is a dependency diagram; there is still no sketch of the geometry |
| Abstract and hedging | Addressed | Four results lead; negation density halved |
| Exact same-torus comparator | Addressed | Table 2; box sequence added too |
| Critical-layer framing | Addressed | Intermediate-value argument, Eq. 24, Ginzburg |
| Loss per unit time | Addressed | Eq. 20 |
| Quantitative targets | Addressed | Table 8, with explicit uncertainty conversions |
| Standalone definitions | Addressed | Sec. 2 definitions, Table 1, Figure 1 |
| Internal-history language | Addressed | Gone |
| Null-space lemma | Addressed | Sec. 3.3 |
| Dirac string framing | Addressed | Sec. 3.2 |
| Closed-form guide speed | Addressed | Eq. 18 |
| α\_H identity | Addressed | Eq. 19 |
| Static-shear regimes | Addressed | Love-type decay formula added |
| Richardson, third mesh | Addressed | Three meshes with observed orders |
| Causality statement | Addressed | Pre-crossing floors; can be sharpened (below) |
| Helicity subgroup | Addressed | Table 6 caption |
| Two different 15s | Addressed | Appendix A |
| Laue identity | Addressed | Eq. 29 |
| Shapiro target | Addressed | Eq. 31 |
| Missing literature | Addressed | All added |
| Minor items | Addressed | BibTeX, labels, mismatch value, 98 + 3 count |

## New numbers checked

Every new quantitative claim I could check reproduces. That includes the LHAASO conversion, which I checked against the source.

| Claim | Manuscript | Check |
| --- | --- | --- |
| LHAASO subluminal E\_QG,2 | 6.900×10¹¹ GeV | Matches the paper's main text; the velocity convention uses (n+1)/2 ([source](https://arxiv.org/pdf/2402.06009v3)) |
| ħω0 bound | 6.857×10¹¹ GeV | 6.9×10¹¹ × √(1.481233/1.5) = 6.857×10¹¹ |
| Dispersion coefficient a\_g, Eq. 21 | 1.481233 | 1.48123 from the matching equation |
| Three-mesh orders | 2.012, 1.909, 2.264 | Same |
| Richardson estimates | 0.4825382, 2225.6, 2228.3 | Same; gaps to continuum 0.002%, 0.20%, 0.08% |
| MICROSCOPE conversion | 2.746×10⁻¹⁵, 1.373×10⁻¹², 7.284×10¹¹ | Same |
| Damping, quality factor | 8.289×10⁻¹⁸ s⁻¹, 1.257×10⁵³ | Same |
| Thickness response, Eq. 31 | −7.536 \|Φ\|/c² | 2/0.265409 = 7.536 |
| E0 box powers | 2.6612, 2.9082 | Same |
| Membrane Green function, Sec. 6.1 | (1 − e^{−r/ℓz})/(4πT\_z r) | Correct by partial fractions of 1/(Tk² + Bk⁴) |
| Love-type decay rate, Sec. 5.1 | β ≃ ω²H(ρ\_s − Cρ\_b/χ)/(2χ) | Matches my low-frequency expansion |
| Eq. 24 field solutions | U = (J/a) ln\|y\|; U = Jy²/(2a) at a pole | Both correct |

## Main remaining issue: the Sec. 5.3 width control

The width control is the right experiment, but it is being read through the wrong statistic.

**The matched-delay design cannot deliver.** No pair reaches the half-input threshold, so Table 4's delay column is entirely dashes. Figure 6(c) plots partial-window flux means that the text itself says not to use.

**The uniform reference is the clean isolation.** It has no taper, so only the interface width changes. Its transmission falls from 0.314 at ℓ = 0 to 0.0124 at ℓ = 16 and 2.5×10⁻⁶ at ℓ = 32. That is the interface law acting alone, which is exactly what the sequence was built to isolate.

**The trend has the expected shape.** Read as a damping exponent, −½ ln T is 1.12 at ℓ = 8 and 2.20 at ℓ = 16, doubling as the width doubles. It then jumps to 6.46 at ℓ = 32, where ℓ/H = 0.4 and a thin-layer picture should fail. Thin-boundary resonant-absorption theory predicts damping linear in ℓ for thin layers. This is suggestive, not proof, because T mixes damping with slowing.

**Where did the energy go?** At ℓ = 32, roughly 97% of the uniform packet's energy appears to remain upstream at the end of the window. I infer this from T and the central fraction of about 3% in Fig. 6(b). Three readings predict different things:

- **Continuum absorption:** energy builds up in the transition-layer cells near the launch region.
- **A slowed guided mode:** energy stays in the slab and moves slowly.
- **A launch artifact:** the semidiscrete eigenmode chosen at the carrier is itself a slow, layer-localized member of a discretized continuum.

**Four checks would settle it:**

1. For each ℓ, report the launched mode's semidiscrete group velocity and normal profile. A critical layer predicts a band of closely spaced near-carrier modes that becomes denser as ℓ grows. Confirm that the launched mode is the slab-peaked guided branch.
2. Track the energy in cells whose local fraction lies within a narrow band around f\*(ω). Phase mixing into the continuum predicts monotonic growth there.
3. Run a face-aligned ℓ = 0 uniform guide, with the step on cell faces so there are no cut cells. If transmission returns to near 1, the 0.314 comes from a grid-scale critical layer. That would be a demonstration with no taper at all.
4. Predict the damping from the thin-boundary jump conditions (Sakurai, Goossens and Hollweg, Sol. Phys. 133, 227, 1991) applied to the slab guide, and compare it with the uniform runs. That makes the critical-layer claim quantitative and falsifiable.

**Why this matters beyond the paper.** Physical phase boundaries have finite width, so how the loss scales with ℓ, H and λ decides whether any real interface can meet the transparency target in Table 8. In coronal-loop theory the damping scales with ℓ/R, where R is the tube radius (Ruderman and Roberts, ApJ 577, 475, 2002). That suggests ℓ/H, not ℓ/λ, may be the controlling ratio here. Varying the carrier frequency at fixed ℓ would tell.

**One route your analysis leaves open.** Eq. 24 shows that a pole is regular at leading order. If the tangential modulus shares the pole, the solution near it is U ≈ 1 + (k²/2) y² ln|y|, so the singular part enters only at order k². Absorption through a pole should then be suppressed by roughly (kℓ)². Grading through a local resonance, rather than through zero, is the one local design your analysis does not exclude. It deserves a sentence, and the fixed-stencil apparatus could test it.

**Presentation of this section.**

- Rebuild Table 4 around the uniform reference. Drop the empty delay column and add the launched-mode group velocity and regional energy fractions.
- Drop Fig. 6(c).
- Split Fig. 6(b): its symlog axis with a "0" tick and four crossing series is hard to read.
- State in the abstract what the width test found, not only that it was run.

I cite the two solar-physics references from memory, so check the details before using them.

## G1 as a structural requirement

Eq. 29 already contains the logic of a fix, and the paper should say so.

- **Eq. 29 is a trace identity.** It shows the inertial weights are Laue weights: Mc² = E0 − (1/3) R dE0/dR.
- **Trace coupling gives universality.** A scalar source coupled to the stress trace gets universality for stationary composite bodies from that same identity. The EM field is traceless, but in a bound system the support stresses carry the balancing trace. This is why Nordström gravity satisfies the equivalence principle \[33\].
- **Why the drainage completion fails.** Its source is set by the individual drain radii, and U\_E = q1q2/(4πεd) does not change them.
- **G1 as a concrete requirement.** The drainage source must respond to the local stress trace, support stresses included. Laue closure then gives universality for stationary bodies, with Eq. 29 as the template for the proof. That is a target the throat solve can check directly.
- **What trace coupling still cannot do.** A trace-coupled scalar does not bend light, since Nordström gives no deflection. In this architecture that whole burden falls on the thickness optics, which is exactly Eq. 31 with "thickness as its sole source." Saying so ties G1, Eq. 31 and G2 into a single statement.

**Define κ in Eq. 30.** As written, the reader cannot tell what −1 means. If κ\_EM = −1 means "no gravitational response," then the order-one deficit in Sec. 7.1 is not hypothetical: it is Eq. 30, and η ≈ Δf\_EM ≈ 2×10⁻³ directly. And κ\_neut = −1 would mean the neutral trapped-mode energy also fails to gravitate. That is a second violation that depends on composition, and it should be named and sized.

## Other substantive items

- **Split the attachment-change null energy.** Table 9 splits only the rest-offset runs, where the lemma already guarantees roundoff, so that split carries no information. The informative split is for the open transfer (1.66×10⁻⁹) and the 1% mismatch (1.59×10⁻¹⁴). If the longitudinal part dominates, attachment changes create magnetic charge, a physical failure mode. If corner sliders dominate, it is harmless. The text concedes that the aggregate cannot tell, so compute the split.
- **Sharpen the causality statement.** The two pre-crossing floors are 6.66×10⁻¹¹ for t ≤ 5 and 7.31×10⁻⁵ for t ≤ 10, a ratio of 1.098×10⁶. Gaussian tail overlap, exp\[−(d − c\_γt)²/(2(σ1² + σ2²))\] with σ = 1.5 and d = 20, predicts 1.076×10⁶, within 2%. So the floors are not numerical noise. They are the causal front convolved with the two supports, and they pass a causality test; say so.
- **Give the flux-mean column an exact comparison.** For a lossless, adiabatic, reflection-free taper, the flux-weighted mean arrival time is the energy-weighted spectral average of the group transit time ∫dx/v\_g(ω, x). Use that as the continuum comparison for the flux-mean column instead of the carrier ray. The remaining 0.08% gap then reflects discretization or nonadiabaticity, not bandwidth. Keep the carrier ray for the half-input statistic, which has no such identity.
- **Put a number in the chiral row.** With ω² = v²k²(1 ± λk), the splitting is δω = vλk²/2. That is the same k² scaling as the dimension-five form ω± = k ± ξk²/M\_Pl used in \[39\]. The bound |ξ| < 2×10⁻¹⁵ then gives |λ| ≲ 2|ξ|ℓ\_Pl ≈ 6×10⁻⁵⁰ m, about 15 orders of magnitude below the Planck length. This assumes \[39\]'s Planck-mass convention. It implies the chiral order's optical overlap must vanish essentially by symmetry, a sharper statement about the charge-sign mechanism than "must obey the mapped bound."
- **Say what the two codes share.** Sec. 4.1 should list the components common to the dual and standard codes: FFT derivatives, profile deposit and averaging, and the RK4 body update. Roundoff agreement verifies the W/string formulation. The analytic self-energy ratios and the Darwin check cover the shared parts. One sentence does it.
- **Run thickening on all three meshes.** Table 3 has thickening only on the primary mesh. Thickening is where the graded control failed hardest, so it deserves the same three-mesh treatment.

## Presentation, length and minor items

- **Length.** The paper grew from 18 to 25 pages, about 25% more words, mostly verification. Move the box-size sequence (Fig. 3b–c and its paragraph) into Appendix B: with Table 2 in hand, the approximate comparators no longer carry an argument. Together with the Sec. 5.3 rebuild, the main text could come back to about 20 pages.
- **Abstract.** "The associated critical-layer condition is tested with a fixed-stencil width sequence" says a test ran but not what it found. State the finding.
- **Companion reference and author.** \[30\] still has no author or DOI, and the title page has no author block.
- **Geometric sketch.** Optional, but one figure of the brane, its faces, the bulk and a mouth would save every reader from building it out of Sec. 2.
- **Sec. 2.2 wording.** "A charged sector of selected sign then minimizes the sector ordering" should read "is lowest in the sector ordering."
- **Sec. 5.1.** The 0.1%-per-wavelength example now competes with the per-time framing you adopted. Drop it, or label it as a numerical example only.
- **Table 7.** The reversible-bulk row should reflect the width-control finding, not only the zero crossing of the parallel mixture.
- **Eq. 30.** Define κ (see G1).
