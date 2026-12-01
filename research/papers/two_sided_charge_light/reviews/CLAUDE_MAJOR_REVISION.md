# Review: Charge, EM and Guided Light on a Two-Sided Brane

Nov 30, 2026 · @Trevor Norris

## Verdict

The manuscript is internally sound and unusually honest. Every number I could check reproduces exactly. Its problem is framing: it reads like an audit log, and the model-specific results are buried among identities and reproductions of textbook physics.

As a referee I would ask for a major revision. Not because of errors, but for three things: lead with the results, add one decisive check that is missing (issue 2), and turn the gates into numbers. That last one matters most if this is meant as a constraint paper for the eventual throat solve.

**Genuinely new here, ranked by weight:**

1. The two-face registered curl normalization, including its factor-of-two ambiguity in ε (Secs. 2.1, 6.3).
2. The endpoint completion. Holding W fixed at the final time leaves a −q v×B(t\_f) term, and holding D\_EM fixed removes it (Sec. 3.1). This is modest, but correct and cleanly done.
3. The bulk-loaded guide and its interface obstruction (Sec. 5).
4. The gravitational obstruction from electromagnetic binding energy (Sec. 7, Eq. 24).

**True by construction or already in textbooks:**

- Null-space protection under rest offsets (Eq. 9) is a one-line linear-algebra lemma. The 491,522-DOF run checks the code, not the model.
- Once Sec. 3.1 is accepted, Sec. 4's attraction, repulsion, 4/3 self-inertia and Darwin sign all follow from Maxwell plus the Lorentz force. That section is code verification.
- M = E0/c² (Eq. 23) is von Laue's theorem, with weights (1 − n/3) for each energy term scaling as R^n.
- α\_H equals the bulk-energy fraction exactly at low frequency, so their 9-digit agreement only checks the solver.

The manuscript half-says each of these. It should say them up front and build the paper around items 1–4.

## Independent checks

I re-derived or re-solved everything I could from the stated inputs, without the supplementary package. Everything matches.

| Claim | Manuscript | My value | Method |
| --- | --- | --- | --- |
| Bare angular speed, Eq. 1 | 1/√2 | 1/√2 | Direct |
| ε, µ\_EM, C\_curl,3, Eq. 21 | — | Consistent with Eq. 1 | Algebra |
| Terminal force, Sec. 3.1 | q\[E + v×(B(t) − B(t\_f))\] | Same | Variation, time integration by parts |
| Dual Maxwell, Eqs. 4, 5, 8 | — | Correct | Algebra |
| Initial acceleration ratios | 1.66514, 1.24943 | 1.66514, 1.24943 | Gaussian self-energy q²/(8π^{3/2}εσ), M\_EM = 4E/3c² |
| Guide speed, ω/ω0 = 10⁻⁴ | 0.484345745 | 0.4843457454 | Solved Eq. 17 |
| α\_H, ω/ω0 = 10⁻⁴ | 0.265409200 | 0.2654092 | Finite difference in H |
| Phase, group α at ω/ω0 = 0.05 | 0.266170205, 0.267692478 | 0.266170205, 0.267692479 | Finite difference |
| Carrier group speed | 0.482547 | 0.4825468 | Solved Eq. 17 |
| Damping, 0.1% per wavelength | 6.00×10⁻⁸ | 5.997×10⁻⁸ | 2π f\_b g/r (see issue 4) |
| Zero-modulus fraction, Eq. 18 | 399/400 | 1 − r² | Algebra |
| 4D hemisphere forces, Eqs. 19–20 | Sum to 0 | Sum to 0; angular factor 4π/3 | Integration over S³ |
| Mass weights, Eq. 23 | M = E0/c² | Mc² = E0 − (1/3) R dE0/dR | SymPy |
| Table 4 helicity census | As listed | Same | SO(2) of the two in-brane axes transverse to k |

One by-product is worth putting in the paper. At low frequency, Eq. 17 reduces to a closed form that matches the solved speed to 8 digits:

```latex
c_\gamma^2 = \frac{C_{\mathrm{curl}}}{\rho_{U,s} + 2\sqrt{\rho_{U,b} I_b}/H_{\mathrm{slab}}}, \qquad \alpha_H = \tfrac{1}{2}\,\frac{2\sqrt{\rho_{U,b} I_b}/H}{\rho_{U,s} + 2\sqrt{\rho_{U,b} I_b}/H}
```

It shows at a glance that the bulk is an added-mass load. Each face adds an inertia √(ρ\_U,b I\_b) per unit area, with decay length √(I\_b/ρ\_U,b) ≈ 45, compared with H0 = 80.

## Major issues

### 1. Lead with the results, not the caveats

The abstract closes with two full sentences on what the work does not do, and the 18 pages contain roughly 130 negations. The hedging is epistemically right, but it buries the findings. Collect the caveats in the Scope box and Table 5, then state each result once, positively, in the body.

### 2. Replace the Sec. 4.3 comparator with an exact one

The 3–6% residuals come from the comparator, not the model. The comparator multiplies a periodic static force by an open-space Liénard–Wiechert factor, and there is no reason that hybrid should close.

The dual theory is exactly Maxwell, so run a standard (A, φ) or (E, B) spectral Maxwell solver on the same torus. Use the same Gaussian supports and drive it with the recorded trajectories. Fields and forces should agree to roundoff, and the uniform torus field (Eq. 14) is included automatically.

That single check makes Figure 3 and most of Sec. 4.3 unnecessary. For an open-space statement, add a box sequence such as L = 64, 96 and 128.

### 3. The graded-interface failure looks like a critical layer, and the obstruction is broader than stated

A local modulus that varies continuously from C\_curl > 0 to M\_b < 0 at the carrier frequency must pass through either a zero or a pole. That is just the intermediate value theorem on the extended real line.

- **Zero:** if the vanishing modulus multiplies the highest derivative across the layer, the layer is critical. It has the same singularity as ε-near-zero resonance absorption in graded plasmas, or Alfvén resonance.
- **Pole:** this is a local resonance layer, which is also singular.
- **Signature:** in lossless theory the field is logarithmically singular at the layer, so finer grids resolve more of it. Your graded thinning delays moved away from the continuum under refinement (4349.3 to 7598.7), which is what this predicts.
- **Hint in the data:** coarse thickening, which crosses f\* only in f\_w, never arrived. Coarse thinning, which crosses only in f\_x, arrived late. The w-face modulus multiplies the derivative across the interface, so it should matter more.

The defensible claim is therefore stronger than "this realization fails." Every local, smooth grading contains a singular layer, and only a sharp jump or a nonlocal law avoids it. One example of a nonlocal law is adding a ∇θ gradient energy to Eq. 15.

The test that isolates this: one solver, one stencil, a single graded layer of width ℓ, swept toward ℓ = 0 on a fixed grid. That removes the confound you name in Sec. 5.3. It also shows whether the sharp interface is the limit of graded ones, and how the error scales with ℓ, which a physical interface of finite width needs.

### 4. Measure loss per unit time, not per wavelength

From Eq. 16, the low-frequency energy decay rate is Γ = f\_b γ\_b/I\_b, where f\_b ≈ 0.265 is the bulk-energy fraction. This rate does not depend on ω. I checked that 2π f\_b g/r reproduces your 6.00×10⁻⁸ bound, with g = γ\_b/(I\_b ω0) and r = ω/ω0.

Loss per wavelength diverges as ω → 0 only because wavelengths grow. Loss per unit distance stays constant. The physical requirement is transparency over cosmological distances in every band, roughly f\_b γ\_b/I\_b ≲ H0, or γ\_b/I\_b ≲ 10⁻¹⁷ s⁻¹ to order of magnitude.

That replaces "γ\_b = 0 exactly" with a bound the throat solve can be tested against. Combined with the dispersion bound in the targets table, the reference oscillators need a quality factor Q = ω0 I\_b/γ\_b ≳ 10⁵³.

### 5. Turn the gates into numbers

Table 5 lists the obligations qualitatively. A constraint paper should give observational bounds; the targets section below proposes rows. These two are the sharpest:

- **Binding energy (G1):** Eq. 24 shows electromagnetic binding energy does not source the drainage. That is not an open question but a measured one. MICROSCOPE tests the weak equivalence principle at about 10⁻¹⁵, and the Coulomb energy fractions of its Pt and Ti test masses differ by about 0.2%. If the coupling deficit is of order one, the predicted violation is about 10⁻³, roughly 12 orders of magnitude above the bound.
- **Hierarchy:** read your own bound the other way. With E\_neut + E\_col ≥ 0, |F\_e|/|F\_g| ≤ λ\_e(1+ζ). The electron needs 4.17×10⁴², so λ\_e(1+ζ) ≥ 4×10⁴². The whole 42-order hierarchy lands in the ratio of electric to drain radius. That is natural: the classical electron radius over its gravitational radius equals F\_e/F\_g exactly.

### 6. Make the paper standalone

Paper 1 is unpublished, yet this paper uses its vocabulary: mouth, throat, drain, collar, D\_mass. It also refers to project history the reader never saw. "Saved" appears 26 times, "retained" 11, "original" 5, "earlier" 4 and "old" 3, along with "certified" and "emitted literals." Add a schematic and a notation table, and remove the references to history (details under Presentation).

## Technical corrections and sharpenings

- **Sec. 3.3, what the bare-null energy means.** If W is proportional to U, then a gradient-like U̇ is a longitudinal Ẇ, which means ∇·B ≠ 0 in the Maxwell identification. Split the null energy into its longitudinal (magnetic-monopole) part and its corner-slider (internal) part. A failure in the first part is serious for attachment-change protocols; a failure in the second may be harmless.
- **Sec. 3.3, Eq. 9.** State the null-space identity as a lemma with its one-line proof. Figure 1c then becomes a code check, and the 491,522-DOF detail can move to the appendix.
- **Sec. 3.2, Eq. 8.** This is the classical form of Dirac's question of whether the string can be seen. Here the history sheet can be seen under time-dependent relabeling, and saying so outright sharpens the open problem. The real obligation is a physical reason for this sheet's kinetic term to vanish, not a compact nonlinear realization in general.
- **Sec. 5.1, closed form.** Add the formula from Independent checks. It replaces a paragraph of numbers with a single line of physics.
- **Sec. 5.1, α\_H.** At low frequency, α\_H equals the bulk-energy fraction by a Hellmann–Feynman identity. Call the 9-digit agreement a solver check, not a confirmation.
- **Sec. 5.1, "larger terms produce leakage."** This is incomplete. When χ\_B/ρ\_U,b exceeds the guide speed squared, the slab becomes a slow-layer (Love-type) guide and a bound mode exists. At χ\_B = 2.5 and ω/ω0 = 10⁻⁴ I find its decay into the bulk takes about 10⁴ wavelengths, so in effect it is a bulk wave. Your conclusion holds, but in that regime the mechanism is delocalization, not leakage.
- **Sec. 5.2, two-point extrapolation.** If you assume second-order joint convergence, your numbers already give strong Richardson estimates:
  - Discrete group speed extrapolates to 0.4825477, against a continuum value of 0.482547.
  - Flux-mean delay extrapolates to 2231.8, against 2230.1, with an observed order of 2.1.
  - The half-input delay ratio extrapolates to 0.9975 with an observed order of 1.6, so the threshold detector adds its own error.
  - A third resolution would confirm the order. Report these estimates either way.
- **Sec. 4.2, causality.** The causal turn-on test should report the largest partner force before t = d/c, less the support width divided by c. That is the causality statement; the overshoot after arrival is not.
- **Table 4, helicity.** In four spatial dimensions, "helicity" needs a named subgroup. The counts reproduce under the SO(2) of the two in-brane axes transverse to k, with the bulk normal counting as helicity 0. Say this.
- **Two different 15s.** The lattice has "fifteen coordinates per cell" (Sec. 3.3), and the bulk census in Sec. 7 also has 15. Name the lattice's 15, which I'd guess are 3 edges plus 12 corner sliders, so readers don't conflate them.
- **Sec. 7, Eq. 23.** The weights are (1 − n/3) for each term scaling as R^n, so Mc² = E0 − (1/3) R dE0/dR, and stationarity gives M = E0/c². State that line. It explains "by construction" and covers any scaling family.
- **Sec. 6.2, chiral order.** The brane-wide chiral order that fixes a universal charge sign generally permits the k³ optical-activity term. Its coefficient is free, but naturalness suggests it is nonzero, and vacuum birefringence bounds limit it. Add it to Table 5.
- **Sec. 5 and Sec. 7, gravity link.** Section 5 tests the sign of thickness-dependent delay, but not its size. If thinning is meant to model Shapiro delay, the brane must thin by δH/H ≈ −(2/α\_H)|Φ|/c², about −7.5|Φ|/c² for your parameters. That must hold to the Cassini precision on γ.

## Quantitative targets for Table 5

Each row turns a qualitative obligation into a number the throat solve must hit. The derived values use this manuscript's guide parameters.

| Gate or assumption | Observable | Current bound | Required here |
| --- | --- | --- | --- |
| G1: universal coupling | Weak equivalence principle for Coulomb energy | MICROSCOPE: η ≲ 10⁻¹⁵ | EM binding energy sources drainage universally to about 10⁻¹² |
| G2: speed locking | \|c\_gw − c\|/c | GW170817: −3×10⁻¹⁵ to +7×10⁻¹⁶ | Tensor-channel speed locked to brane light at the 10⁻¹⁵ level |
| Guide dispersion | Quadratic time-of-flight | LHAASO GRB 221009A: E\_QG,2 > 6×10⁻⁸ E\_Pl ([source](https://arxiv.org/abs/2402.06009v3)) | δv\_g/v ≈ −1.48(ω/ω0)², so ħω0 ≳ 7×10¹¹ GeV |
| Bulk damping | Transparency over cosmological distances | Sources seen in all bands to z ≳ 1 | f\_b γ\_b/I\_b ≲ H0, about 10⁻¹⁷ s⁻¹ (order of magnitude) |
| Thickness delay as gravity | Light deflection, Shapiro delay | Cassini: γ − 1 = (2.1 ± 2.3)×10⁻⁵ | δH/H ≈ −7.5\|Φ\|/c² with the PPN factor of 2 exact |
| Chiral order | Vacuum birefringence | GRB and CMB polarization (very tight) | k³ optical-activity coefficient near zero |
| Charge selection | F\_e/F\_g | 4.17×10⁴² (electron), 1.24×10³⁶ (proton) | λ\_e(1+ζ) ≥ 4×10⁴² under positivity |

The dispersion coefficient −1.48 is close to the standard −3/2 convention, so ħω0 maps almost one-to-one onto E\_QG,2. Only the LHAASO bound was looked up in this session. The MICROSCOPE, GW170817 and Cassini figures are the published headline values from memory, so check them against the papers before citing.

## Missing literature

Each item places a construction you already have within existing work. A referee will look for these.

| Where | Reference | Why |
| --- | --- | --- |
| Sec. 3.1–3.2 | P. A. M. Dirac, Phys. Rev. 74, 817 (1948) | The history sheet is a Dirac string for electric charge in dual variables, including the question of whether it can be seen |
| Eq. 15 | R. D. Mindlin, Arch. Ration. Mech. Anal. 16, 51 (1964); A. C. Eringen, *Microcontinuum Field Theories I* (1999) | A micromorphic continuum with micro-inertia and no curvature energy |
| Eq. 16 | Z. Liu et al., Science 289, 1734 (2000); N. Fang et al., Nat. Mater. 5, 452 (2006) | Negative dynamic modulus from local resonators with positive energy |
| Sec. 5.3 | V. L. Ginzburg, *Propagation of Electromagnetic Waves in Plasmas* (1970) | Resonance absorption at a zero-crossing (critical) layer |
| Eq. 23 | M. von Laue, Ann. Phys. 35, 524 (1911) | Stationary stresses integrate to zero, which gives M = E/c² |
| Sec. 7, G1 | N. Deruelle, Gen. Relativ. Gravit. 43, 3337 (2011), on Nordström's scalar gravity | The failures in G1–G3 are the classic failures of scalar gravity |
| Sec. 7, G2 | S. Weinberg and E. Witten, Phys. Lett. B 96, 59 (1980) | The standard obstruction to an emergent massless spin-2 field; analog models get around it only by lacking a covariant stress tensor |
| Sec. 1 | C. Barceló, S. Liberati and M. Visser, Living Rev. Relativ. 14, 3 (2011) | The analog-gravity program, and its distinction between kinematics and dynamics |
| Targets | Touboul et al., PRL 129, 121102 (2022); Abbott et al., ApJL 848, L13 (2017); Bertotti, Iess and Tortora, Nature 425, 374 (2003); LHAASO, PRL 133, 071501 (2024) | The bounds in the targets table |

I've given these references from memory, apart from LHAASO. Check volume and page numbers before using them.

## Presentation

**A proposed abstract** that leads with the results:

> We test whether a registered two-face angular medium can carry classical electromagnetism and guided light, and find where it cannot. A history-sheet action in dual variables reproduces Maxwell's equations. Completing its terminal variation gives the Lorentz force with the same charge that sources the field. Rest-offset transport moves conserved charge without exciting the medium's null space; changing attachment stiffness does excite it. A reversible bulk reference law confines two transverse polarizations by inertial loading, with c² = C/(ρ\_s + 2√(ρ\_b I\_b)/H). Sharp phase interfaces reproduce the predicted thickness-dependent delay, while every local graded interface contains a singular zero-modulus layer. Electromagnetic binding energy does not source the scalar drainage, which violates universality. We state this and the remaining gates as quantitative observational targets.

**References to project history the reader never saw.** Some examples:

- "An earlier parameter choice admitted a neutral trial" and "the retained successful certificate" (Sec. 2.1)
- "the earlier Maxwell-parent assumption" (Sec. 3.1)
- "the original 25–30 instantaneous summary window" (Sec. 4.3)
- "the historical D\_b" and "called ρ\_b in the original calculation" (Sec. 5.1)
- "The old thinning half-input delays" (Sec. 5.3)
- "saved" throughout, and "emitted literals" (Appendix B)

Keep the negative controls, but describe them as controls run for this paper, not as artifacts of its history.

**Symbols that are undefined or inconsistent:**

- r\_BA (Eq. 7)
- D\_mass, G\_eff, Δϕ and Θ\* (Table 3, Eq. 21)
- β\_H in Table 3, where the text uses α\_H
- c\_s and c\_w (Eq. 23)
- ζ, S\_area, B\_neut and B\_col (Eq. 22): define them inline
- Throat, mouth, drain and collar: never defined in this paper

**Figures to add:**

1. A schematic of the brane, its two counterrotating faces, the bulk half-spaces and a mouth.
2. A small flow diagram for Sec. 2.2, showing which model feeds which and where independent normalizations enter.

**Structure.** Move Sec. 4 to a shorter verification section or an appendix, since it confirms Maxwell. Give the companion reference \[23\] an author and a Zenodo DOI, and add an author block to the title page.

## Minor items

- **BibTeX case folding.** Protect the German titles with braces. They should read "Elektrodynamische Elementargesetze" \[18\] and "Prinzipien der Dynamik des Elektrons" \[19\].
- **Abstract wording.** Change "delay convergence at two prescribed resolutions" to "approach to the continuum delay at two resolutions." Two points do not show convergence.
- **Sec. 3.3.** "The mismatch channel lies below the full energy-budget discrepancy": give the discrepancy's value so readers can compare.
- **Sec. 5.3.** "Not a pole" appears in two consecutive sentences. Keep one.
- **Figure 1a.** The tick label says "Open attached" while the caption says "open transfer." Use one name.
- **Sec. 4.1.** Give the open-space Gaussian self-energy formula. The 1.66514 and 1.24943 ratios then follow in one line, as in the checks table.
- **Sec. 6.3.** "101/101 accounted for" with three intentional failures will be misread. Say "98 compatible, 3 negative controls caught."
