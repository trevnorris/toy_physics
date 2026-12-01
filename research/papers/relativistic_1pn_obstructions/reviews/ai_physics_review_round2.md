# Referee report: Paper 3, Post-Newtonian Obstructions on a Two-Sided Brane

Dec 1, 2026 · @Trevor Norris

## Round 2: revised manuscript

**Updated recommendation:** accept as a technical record after three small fixes, listed under "Still to fix" below. The revision deals properly with all eight major issues and 12 of the 15 minor ones. I recomputed every new equation and number. All of them check out except a likely normalization slip in the α2 bound.

### Status of Round 1 issues

| Round 1 item | Status | Note |
| --- | --- | --- |
| M1, S2 PPN mapping | Done | Eq. 10 matches my mapping. The new caveat, that γeff is an orbital coefficient and not a photon parameter, is a good addition. |
| M2, slab force cost | Done | Eq. 18. I confirmed αH²/4 = 0.0176105 and βtension ≲ 5.81851×10⁻⁷. The dynamical-stability caveat is right. |
| M3, which field bends light | Done | The Corridor I / Corridor II paragraph settles it. |
| M4, Fig. 5 coverage | Done, by declaration | The caption and text now say blank regions are not unconstrained. The Earth 710 km geometry is stated. |
| M5, Shapiro bound | Done |  |
| M6, vacuum density | Done | Eq. 22 now carries the 4π. I confirmed the 4788 kg/m³ floor at 1 AU (qtol = 1). P4-VAC added. |
| M7, Weinberg–Witten and Lorentz violation | Done | Section 7 and P4-IR. The gauge-description loophole is a good addition. |
| M8, what survives from Paper 1 | Done | Abstract and Section 6.3. I confirmed fsc ≲ 5.71265×10⁻⁵. |
| Minor 4, weak-field α2 | Needs a fix | See below. |
| Minor 5, degenerate aether point | Done | I verified Eq. 35. The s\_S² expression is exact along the path, and α1 = α2 = 0 holds all along it. |
| Minor 12, B1913 masses | Open | Still flagged rather than rerun. |
| Minor 13, TT precursor | Partly done | Flanagan & Hughes cited; still in the main text. |
| Other minors (1–3, 6–11, 14, 15) | Done |  |
| Presentation | Mostly done | The abstract now leads with the result, and the provenance has moved to Appendix A. Refs. 1–2 still point to repository checkpoints. |
| Literature | Done | 17 of the suggested references added. |

### Still to fix

1. **Appendix A cites this review.** It reads "The separately preserved external physics referee report found agreement in its twenty-six checks." I'm Claude, an AI model, and wrote this review at your request. It is not independent peer review, and calling it an "external physics referee report" will mislead readers. Remove the sentence, or describe it accurately as an AI-assisted review. The reasoning is the same as for the internal verdicts: a verdict does not belong in the manuscript.
2. **The α2 normalization.** The manuscript quotes Nordtvedt's bound as |α2| ≲ 1.2×10⁻⁷. Pulsar-gravity reviews quote this bound as 2.4×10⁻⁷, and a 2024 review notes that Nordtvedt's α2 is defined differently from standard PPN by a factor of 1/2 ([arXiv:2407.16540](https://arxiv.org/abs/2407.16540); [arXiv:1502.05474](https://arxiv.org/abs/1502.05474)). Eq. 10 uses Will's standard α2 = χ − 1, so quote 2.4×10⁻⁷ or state the conversion. No conclusion changes.
3. **Spurious precision.** The density-floor ratios (5.63321×10²⁹ and 5.63321×10³¹) carry six figures from a ρcrit given as ≃8.5×10⁻²⁷. Quote about 6×10²⁹ and 6×10³¹.

Optional, carried over from Round 1: give Refs. 1–2 citable DOIs, rerun B1913 with the published masses, and move the commit IDs, R4 status and review verdicts from Appendix A into the reproducibility record.

The Round 1 report follows unchanged.

## Summary and recommendation

**Recommendation:** accept as a technical record after a moderate revision. Restructure heavily before any external submission. Every equation and number I recomputed agrees with the manuscript. I found no derivation errors.

The paper asks which relativistic completions of the Paper 1 Newtonian mechanism survive. Its answers:

- **S1**, universal conformal scalar coupling: repairs closed-stress equivalence, but gives −1/6 of the GR perihelion advance and no light bending.
- **S2**, velocity-dependent substrate intake: fails the unequal-mass and boost tests.
- **T1**, an unconstrained elastic tensor: exerts no force on static dust and radiates order-unity extra power.
- **T2**, Fierz–Pauli plus Einstein–Hilbert: GR imposed by construction, not derived.
- **T3**, a long-range scalar drain: limited to about 3×10⁻⁵ of gravity by Cassini, and about 3×10⁻¹² if it misses electromagnetic binding.

**Strengths.** The ledger separating stipulated, derived and excluded statements is unusually honest. Negative controls are kept, and each exclusion states its scope.

**Main weaknesses.** Several exclusions stay qualitative where a standard framework would make them quantitative. One claimed obstruction, the slab force cost, is really a parameter constraint. Two Paper 4 obligations are missing from the ledger. The literature context for each no-go result is thin. Internal process metadata crowds out the physics.

## Verification log

All 26 checks below agree with the manuscript to the quoted precision. The few last-digit differences come from input rounding (αH to six digits, physical constants). I used independent SymPy/SciPy scripts, not the authors' package. I did not check the near-zone TT comparator (Eqs. 27–28), Fig. 4's run values, or any Stage 1/2 saved run.

| Item | Manuscript | Recomputed |
| --- | --- | --- |
| Eq. 6, Delaunay apsidal ratio | (4A+2B+C+D)/3 | Same, from an explicit orbit average |
| Eq. 7, S1 coefficients and ratio | −1/6 | −1/6; also from γ = −1, β = 1/2 in the PPN formula |
| Eq. 9, S2 ratio; test-mass fit; ν = 4/25; χ | κ = 5/2; 0.6267; −13 | 5/2; 0.62667; −13 |
| Eq. 10, boost terms | As printed | Residual 0 after substitution |
| Eqs. 12–13, co-scaled clock, ruler, mass, αem | 1−u, 1−u, 1+3u, constant | Same; cγ = c(1−2u) |
| Eq. 16, λH and FH/FN | 4βtension/αH² | Same |
| Eq. 17, β2; linear-thinning n coefficient; GR | 42.6551; 13.0711; 7/4 | 42.6552; 13.0711; 7/4 |
| Eq. 18, pH and c1 | 1.99061; 3.78553 | 1.99061; 3.78554 |
| Eq. 20, helicity weights | (0, 0, ½, ½, ⅔) | Same |
| T1 channel ratios | 0.810874; 0.380363 | Both reproduce with Kdiv = 0.3 KQ (not stated in the text) |
| Eq. 22, poles from the full 10×10 Hessian at k̂ = (2,3,6)/7 | ω² = 2 (×5), 14, −16 | Same; extra-pole trace residue has the opposite sign to the TT residue, so a ghost in both detunings |
| Eq. 22 vs Hinterbichler (3−4a)/(2a) | — | Identical |
| Eq. 24, R; GR; naive β = 0 | 1; 4/3 | 1; 4/3 |
| Eq. 31, zero-PPN surface | α1 = α2 = 0 | 0, 0; the other α2 branch forces c13 = 0 |
| Eq. 32, linear Einstein-frame factor | β−1 = −f²/2 | Same, via β0 = −α0² |
| Eq. 33, uniform-sphere Yukawa factor | Closed form | Matches a direct numerical integral |
| MICROSCOPE envelope; T3a contour | 6.882×10⁻¹⁵; 3.441×10⁻¹² | Same |
| ΔfEM, Pt vs Ti | 0.002 | 0.00203 (liquid-drop Coulomb energy) |
| Cassini envelope; scalar fraction | 6.608×10⁻⁵; 3.304×10⁻⁵ | Same |
| B1913+16 monopole; dipole coefficient | 0.01471647; 8090.424 | 0.0147165; 8090.6 |
| J1738+0333 monopole; dipole coefficient | 9.03125×10⁻¹⁵; 37198.16 | 9.03125×10⁻¹⁵ (with e = 3.4×10⁻⁷); 37199.0 |
| J1738 envelopes; one-channel bounds | 0.337473, 0.193213; 2.47×10⁻⁷, 9.14×10⁻⁶ | Same |
| Eq. 35, Bessel coefficients | — | Match eccentric-anomaly quadrature at e = 0.6 |
| Annual solar potential; unmatched αem drift | 3.3×10⁻¹⁰; −6.6×10⁻¹⁰ | Same |
| Optical mismatch; speed-lock budget | 0.4599208; 3.767767×10⁻¹⁵ | Same; the budget is 10⁻¹⁵/αH since d ln cγ/d ln h = αH |
| App. B weaker-field ratios | −0.166589, 1.00298, 1.33915 | Same |

Lange et al.'s slope matches their abstract: 14(11)×10⁻⁹ ([arXiv:2010.06620](https://arxiv.org/abs/2010.06620)).

## Major issues

### 1. S2 maps directly onto PPN parameters, so make the exclusion quantitative

Eq. 8 has the form of the PPN pair Lagrangian (with ζ1 = α3 = 0). Matching coefficients gives:

```latex
\gamma_{\rm eff}=\tfrac{1}{2}(\kappa_{\rm sub}-1),\qquad \alpha_1=-2(\kappa_{\rm sub}+1),\qquad \alpha_2=\chi-1,\qquad \beta=\tfrac12\ (D=0)
```

S1 lands at α1 = α2 = 0 and γ = −1, as it must. As a cross-check, Will's perihelion formula, (2+2γ−β)/3 + (2α1−α2)ν/6, reproduces Eq. 9 exactly.

What follows:

- The test-mass fit κsub = 5/2 means α1 = −7. Lunar laser ranging bounds |α1| at about 10⁻⁴.
- Any cs ≠ c means α2 = χ − 1. The weak-field solar spin-alignment bound is |α2| ≲ 4×10⁻⁷, so cs = c to about 10⁻⁷, with no strong-field translation needed.
- χ = −13 is the line 2α1 = α2. The unequal-mass failure and the boost failure are one defect, Lorentz violation, seen two ways.
- S2's only viable point is S1 itself (κsub = −1, cs = c), which is already excluded.

**Request:** replace "generically of order unity" and the saved-boost discussion (w/c = 0.00123) with this mapping. State that it assumes S2 is semi-conservative, which holds because it comes from a Lagrangian.

### 2. The slab force cost is a constraint on TH, not an obstruction

Eq. 16 makes λH ∝ TH. The matched thinning amplitude therefore does not depend on TH, while FH/FN = 4βtension/αH² is linear in TH. Scaling (TH, V, λH) → ε·(TH, V, λH) leaves η(r) and ℓH unchanged and multiplies the force by ε.

A soft slab with βtension ≪ αH²/4 ≈ 0.018 (that is, TH·H0² ≪ 10⁻³ c⁴/G) gives matched optics and a negligible force, with no cancellation law. If rH must sit below the Cassini-level 3×10⁻⁵, then βtension ≲ 6×10⁻⁷. The sentence "None of these choices supplies a free source amplitude and an independently adjustable reciprocal force" overstates the result.

**Request:** state the allowed βtension region and say whether anything else in the trilogy fixes TH. If nothing does, reword P3-H as a constraint.

### 3. Which field bends light?

Section 3 has the slab thickness, a scalar, carry the optical response. Section 6's Cassini template assumes the drain scalar does not bend light. If the drain is the thickness field, the Cassini template does not apply, and the binding constraints move to clocks and the light/GW Shapiro comparison. If they are different fields, the paper should say so and state what couples matter to thickness.

**Request:** add one paragraph on architecture. In the intended completion, which field sets light cones, which sets matter's metric, and which carries the drain?

### 4. Figure 5 leaves large regions uncovered, which understates the exclusions

- **T3b (composition-independent).** Lunar laser ranging and planetary ephemerides bound |αY| at roughly 10⁻¹⁰–10⁻⁸ for ranges of 10⁸–10¹² m. Laboratory and geophysical inverse-square tests cover mm–km at roughly 10⁻⁴–10⁻³. Fig. 5a shows T3b unconstrained below about 10¹⁰ m, and Fig. 5b stops at 1 mm.
- **T3a (composition-dependent).** Rotating torsion-balance tests sourced by the Earth and local masses reach η ≈ 10⁻¹³. They cover about 1 m to 10⁷ m, exactly where the MICROSCOPE curve rises to unity.
- **Geometry.** The MICROSCOPE curve turns over at 10⁴–10⁶ m. That matches the Earth as source at the satellite's radius, which is correct, but the caption says both curves use the Cassini force-calibration template. I reproduced the turnover with Earth geometry; solar geometry would put it near 10¹¹ m.

**Request:** overlay the standard Yukawa compilations, or say explicitly that the white regions are not covered here, rather than unconstrained.

### 5. Use the Shapiro-delay bound for the common cone

The 3.77×10⁻¹⁵ speed-lock budget applies to a uniform speed offset. The scenario Section 5 actually describes, with optics following thickness and tensor speed fixed, predicts different Shapiro delays for light and gravitational waves through the Milky Way's potential. The same GW170817 paper (ref. 17) bounds −2.6×10⁻⁷ ≤ γGW − γEM ≤ 1.2×10⁻⁶. In that scenario γEM = 1 and γGW = −1, a difference of 2.

**Request:** add this. It is more direct, and it does not depend on a speed-offset model.

### 6. Missing Paper 4 obligation: the substrate density must not gravitate

Eq. 19 gives ρ3 ≳ c²/(G·L²·qtol). That is 6×10⁴ kg/m³ ÷ qtol at L = 1 AU, and 1.3×10²⁷ kg/m³ ÷ qtol at L = 1 m. The critical density is 8.5×10⁻²⁷ kg/m³. If any appreciable fraction of ρ3 sources the tensor sector, the model fails by more than 30 orders of magnitude.

This is the model's cosmological-constant problem. **Request:** add it to Table 2 as an explicit P4 obligation with a candidate mechanism, such as Volovik's equilibrium-vacuum argument. Print these numbers next to Eq. 19, not only the scaling.

### 7. Missing Paper 4 obligation: no-go theorems for an emergent spin-2 field

The P4 row asks for a protected gapless tensor with nonlinear self-coupling, derived from a local medium action. The Weinberg–Witten theorem rules this out in a Lorentz-invariant theory with a covariant conserved stress tensor. A substrate escapes by breaking Lorentz invariance, and Section 5 shows that breaking must then be hidden to about 10⁻⁷ (α2) and 10⁻¹⁵ (cones). Collins et al. (2004) show that radiative corrections generally carry substrate-scale Lorentz violation down to low energies unless a symmetry protects it.

**Request:** the handoff should name which no-go assumption the medium gives up, and what protects infrared Lorentz symmetry. Without that, the P4 obligation is stated but not scoped.

### 8. Be clearer about what survives from Paper 1

In every tested completion, scalar drainage supplies at most about 3×10⁻⁵ of the long-range force, or about 3×10⁻¹² if it misses EM binding. Paper 1's free-fall result therefore survives as mathematics about a subdominant force, not as an account of gravity. The reactive-inertia result is unaffected. The abstract's "conditional Newtonian inertia and gliding results survive" reads more favorably than Section 6.3 does.

**Request:** have the abstract say plainly that the drain cannot be observed gravity in any tested completion. Also illustrate the T3b pulsar bound with a typical sensitivity contrast. For example, a Brans–Dicke-like Δs ≈ 0.2 for a neutron star–white dwarf pair gives fsc ≲ 6×10⁻⁵ from J1738, comparable to Cassini.

## Minor issues and corrections

1. **T1 normalization (Section 4.1).** State Kdiv/KQ. Both quoted channel ratios reproduce exactly with Kdiv = 0.3 KQ, but the text never gives it.
2. **Redshift test (Section 3.1).** The unmatched law gives atomic clocks slope 0, so no gravitational redshift. Gravity Probe A (about 10⁻⁴) and the eccentric Galileo satellites (about 2.5×10⁻⁵) exclude that directly, without relying on the Bohr scaling capturing transition-specific αem sensitivities. Add them.
3. **Newer αem bound.** Filzinger et al. (PRL 130, 253001, 2023) tighten the αem–potential coupling to −2.4(3.0)×10⁻⁹ ([arXiv:2301.03433](https://arxiv.org/abs/2301.03433)). Lange et al. is no longer the best value.
4. **Weak-field α2 (Section 5).** Use the solar spin-alignment bound |α2| ≲ 4×10⁻⁷ (Nordtvedt 1987, tabulated in Will's reviews) instead of translating Shao et al.'s strong-field α̂2.
5. **Degenerate aether point (Section 5).** On the exact zero-PPN surface with c13 → 0, you get c3 → −c1, c4 → −c1 and c2 → 0, so c14 → 0 and c123 → 0. The spin-1 speed diverges and the spin-0 speed is 0/0. Say so explicitly; it is the known post-GW170817 degeneracy.
6. **The 7/4 target (Section 3.3).** Say that 7/4 is the isotropic-coordinate coefficient, and that the observable it fixes is the second-order deflection 15π/4·(GM/bc²)². Matching in substrate coordinates assumes they coincide with isotropic coordinates at O(u²).
7. **Superposition (Eq. 18).** GR also breaks linear superposition at O(G²). The informative test is whether 2β2·u1u2 matches GR's two-body cross term. Without that comparison, drop the "out-of-sample" label on P3-N's nonadditivity.
8. **Eq. 19 direction.** Say in words that the bound means a medium length below √qtol·L, and define qtol operationally.
9. **S2 kinetic term (Section 2.2).** The free particle term uses c while the carrier uses cs. The relativistic kinetic term is itself a stipulation in S2; list it.
10. **Matching is chosen, not fixed (Eq. 12).** "Local isotropic-GR matching fixes five independent exponents" reads like a derivation. Say the exponents are chosen to match, as Table 2 already does.
11. **Figure 5 caption.** "Both use the declared Cassini force-calibration template" contradicts the MICROSCOPE curve's Earth geometry (Major issue 4).
12. **B1913 masses.** Rerun with Weisberg and Huang's 1.438 and 1.39 solar masses instead of flagging the mismatch. The change is negligible and removes a caveat.
13. **TT precursor (Section 4.4, Fig. 4c).** The early TT signal is a known property of the nonlocal TT projection; cite Flanagan and Hughes (2005). It bears on no exclusion, so move it to an appendix.
14. **Section map.** Sections are labeled Corridor I, Corridor II and Gate 3, while Section 1 defines G1–G3. Map each gate to its section in one sentence.
15. **"Trilogy."** Figure 1 and Section 7 describe four papers. Use "series" or say "Papers 1–3" consistently.

## Presentation and structure

The physics is clean, but an outside reader has to dig it out from under process bookkeeping. Six changes would fix most of that.

- **Move internal provenance to a supplement.** This includes checkpoint hashes (e3c81cde), file and hash-pin counts, "Stage 1/Stage 2", item codes (N2, N3, N8, B1), review rounds and verdicts (REVISE, SCOPED CLEAR, Round 3), and "Blind radius three remains blind; the paused R4 work remains at step ten." Readers cannot use these. Quoting your own review verdicts in the manuscript also reads as an appeal to authority. Keep one sentence that points to the reproducibility record.
- **Cut the jargon.** Define "frozen" once, then say "previously computed". "Saved live", "immutable" and "consume without replay" can go.
- **Lead the abstract with the result.** The headline, that the medium's own dynamics supply no relativistic gravity in any tested completion and GR appears only when imposed, is currently the fourth sentence.
- **Collect the disclaimers.** Many sentences say what is not claimed. Put them in one scope paragraph in Section 1, and keep each section's statements positive.
- **Make references citable.** Refs. 1–2 point to repository checkpoints. Replace them with Zenodo or HAL DOIs.
- **Shrink Table 1 and Appendix A.** Table 1 runs to about 40 rows of symbols, several used only once. Appendix A's record counts (2536 comparisons, 405/2097/34 layers) belong in the supplement.

## Missing literature

Each no-go result in the paper has a literature, and citing it shows which parts are standard and which are new to this model. The Filzinger entry comes from a search I ran; the others are cited from memory. Check their details before you cite them.

| Reference | Where it bears |
| --- | --- |
| Einstein & Fokker, Ann. Phys. 1914 | S1 is their conformally flat form of Nordström's theory |
| Norton, Arch. Hist. Exact Sci. 45 (1992) | History of Nordström gravity, including the von Laue closed-stress argument |
| Giulini, Stud. Hist. Phil. Mod. Phys. 39 (2008), "What is (not) wrong with scalar gravity?" | Modern treatment of S1's trace coupling, WEP and failures |
| Will, Theory and Experiment in Gravitational Physics | PPN N-body Lagrangian with α1 and α2 (Major issue 1); stratified preferred-frame theories that S2 resembles |
| Nordtvedt, ApJ 320 (1987) | Weak-field α2 bound from solar spin alignment |
| Abbott et al., ApJL 848 (2017), already ref. 17 | The γGW − γEM Shapiro bound (Major issue 5) |
| Oost, Mukohyama & Wang, PRD 97 (2018); Gupta et al., CQG 38 (2021) | Einstein–aether after GW170817, including the c13 → 0 degeneracy |
| Weinberg & Witten, PLB 96 (1980) | No-go for emergent massless spin-2 (Major issue 7) |
| Collins, Perez, Sudarsky, Urrutia & Vucetich, PRL 93 (2004) | Lorentz-violation fine-tuning from radiative corrections |
| Carlip, Stud. Hist. Phil. Mod. Phys. 46 (2014), "Challenges for emergent gravity" | A catalogue of exactly the obstructions the P4 row must face |
| Barceló, Liberati & Visser, Living Rev. Rel. 14 (2011); Volovik, The Universe in a Helium Droplet (2003) | Analog-gravity context; Volovik on vacuum energy (Major issue 6) |
| Adelberger, Heckel & Nelson, Annu. Rev. Nucl. Part. Sci. 53 (2003) | Yukawa compilations across lab, geophysical, LLR and planetary ranges |
| Wagner, Schlamminger, Gundlach & Adelberger, CQG 29 (2012) | Torsion-balance EP tests covering T3a's 1 m to 10⁷ m gap |
| Vessot et al., PRL 45 (1980); Delva et al., PRL 121 (2018) | Redshift tests (Minor issue 2) |
| Filzinger et al., PRL 130 (2023) ([arXiv:2301.03433](https://arxiv.org/abs/2301.03433)) | Current αem–potential bound |
| Flanagan & Hughes, New J. Phys. 7 (2005) | Nonlocality of the TT projection (Minor issue 13) |

## Bottom line and Paper 4

The paper delivers what it claims, correctly: the brane's own dynamics give no relativistic gravity in any tested completion, and GR appears only when imposed. For an analog-sufficiency program that is a real result, because it marks where sufficiency currently stops, at 0PN plus electromagnetism.

Two suggestions for Paper 4:

1. **Pre-register the go/no-go.** Fix the action class, the calibration inputs and one specific held-out observable before solving. Candidates are the 2PN perihelion coefficient or γGW − γEM. State in advance that failing it ends the gravitational branch.
2. **Start from the no-go side.** Before building the tensor sector, answer three questions at the level of a stated mechanism. Which Weinberg–Witten assumption does the medium give up? What protects infrared Lorentz symmetry to 10⁻¹⁵? Why does a substrate density of at least 10⁴ kg/m³ not gravitate?

If those three cannot be answered, the honest framing for the series is analog sufficiency for 0PN plus EM, with gravity left as an open obligation. This paper already supports that framing.
