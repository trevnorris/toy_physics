# Author inspection report — sensitivity and motivation revision

**Deliverable:** revised manuscript/PDF and standalone supplement with sector motivation, analytic speed and area-tension sensitivity, a quantified periodic-grid barrier and an explicit conclusion reference to the eight falsifiable obligations.

**Baselines:** scientific checkpoint a635c83c9f8394daf071c9c007cc9ce8d3977428; prior paper commit 304224b6. No new commit, push, formal review or PDE/ODE evolution. R4 accepted step 10 and blind radius 3 are untouched; no production states loaded.

**Scientific additions:** both CAS implementations derive the first-order speed response from the sector inertia, and the added membrane kernel from the geometric area/normal transformation. The membrane preserves equal-speed Laue closure while changing D/M; fixed-support radius shifts leave the leading sensitivity coefficient unchanged. This is an explicit constitutive extension absent from the saved trajectories. The historical 0.274% spread retains its earlier-ansatz attribution.

**Validation:** both engines completed the same 81 named checks with zero residuals under 2 GiB / zero-swap / no-deadline guards. All commands, hashes, operands and outputs are preserved. The superseded 62-check source remains bundled. The 18-page PDF compiles without TeX/BibTeX warnings or overfull boxes; every page was visually inspected, and four changed pages re-inspected after float placement fixes. Four figures and six tables retain sequential citations. Two verified numerical-method sources bring the bibliography to 17 entries.

**Numerical qualification:** 511 cubed = 133432831 and 2561 cubed = 16796884481, giving a ratio of 125.88269584867011 (126 in prose). Scaling the existing allocation gives 3.4421049646120732 TiB (3.4 in prose), not a measured memory requirement or a proposed run. Numerical absorbing boundaries would not supply physical replenishment.

**Read:** manuscript.pdf; calculations/COVERAGE.md; calculations/verification.json; CLAIM_EVIDENCE.md; REPRODUCIBILITY.md; VALIDATION.json; release/EXTRACTION_CHECK.json.

**Open:** formal two-leg/fidelity review, microscopic realization and composition dependence, full shape stability, infinite-domain causal accuracy, and higher-sector completion. Authors, disclosures, licenses, venue and DOI remain undecided. No established-physics or formal-clearance claim is made.
