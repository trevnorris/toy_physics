# Fixed scientific checkpoint and review scope

Designated scientific baseline: `3b9e18415017f3dcdee0f21771ab17ce8290fef8` (checkpoint of charge/light Stage 2 and sharp-interface closeout). Stage 1 ancestor: `a1dc79f9034951d37772fb29fc3e0ec47b7948ea`. Both Git objects were available and the ancestry was checked before export. The user supplied the review status **reviewed**; no placeholder is being substituted by working-tree HEAD.

The baseline [Stage 2 dynamics report](evidence/software/stage1_solver/reports/charge_light_stage2_dynamics.md) records this scope literally:

> reviewed by one fresh non-author leg (Claude Opus, with independent standard-Maxwell PDE cross-check, derivations, and mandatory FORM ablations) plus orchestrator verification (Grok leg waived by user due to login unavailability), with both blocking wording findings (B1–B2) and non-blocking notes (N1–N4) folded below.

The final disposition in [methods §8](evidence/software/stage1_solver/reports/charge_light_stage2_methods.md) records the same scope across Stage 1, Stage 2 and the dimensional audit, and says zero scripts or manifests were modified by the review folding. The raw review transcript, independent Maxwell implementation and FORM ablation outputs are not separately tracked in this checkpoint. This package can trace the recorded disposition but cannot independently audit those absent review artifacts. Pass 2 now reconstructs the B1 corrections at full precision with an explicitly author-written saved-data reducer. N1 metric-ablation values remain report-only, at their original quoted precision.

The following review qualifications are binding on the manuscript:

- **B1:** The original LW comparators omit the evolved uniform torus electric field. Raw E1 ratios near unity partly reflect cancellation. The reviewed corrections retain approximately 3–6% residuals; the original independent review outputs are unavailable here. Pass 2 supplies separately identified full-precision author-written reductions from the frozen inputs, without asserting independent-review status.
- **B2:** The graded law crosses a continuum zero modulus. The old numerical failure is consistent with that obstruction, but the sharp implementation changes several features and is not an isolated one-variable causal test.
- **N1:** For the gentle taper, the delay is mainly sensitive to the slab Jacobian. The mapping cross term is checked through physical energy convergence.
- **N2:** Zero relaxed static bulk shear and the low-frequency damping restriction are load-bearing material assumptions.
- **N3:** Rest-offset null orthogonality, compatible Gauss/continuity/Ampère, endpoint algebra and isotropic polarization degeneracy include structural identities, not independent experimental discoveries.
- **N4:** 101 audit records include three intentional incompatibilities; the log-derivative check is trivial and registered symbols have the stated formula-only coverage.

Historical `uncommitted` and `pending` strings in saved manifests describe their preparation before checkpointing and review folding. They are preserved byte-for-byte. Earlier foundational local verdicts (including literal “Scoped clear” exclusions) remain inside their manifests; they are not upgraded to project-wide clearance.

The new manuscript, figures and packaging were checked by their authoring agent for selection, arithmetic formatting, hashes, compilation and visual layout. That is **not independent scientific review**. No formal review round was launched. Author inspection is the stopping point.

## Pass 2 manuscript status

The author states that Pass 1 (17 pages) received a full scientific, numerical, bibliographic and visual-PDF referee audit, and supplied the Pass 2 changes. This statement does not change the literal frozen scientific review scope above. Pass 2 uses author-written saved-data reduction and paired SymPy/Wolfram algebra checks; no formal independent reviewer or new physics run was launched. The new revision stops at author inspection.

## Pass 2b manuscript status

The author reports that Pass 2 passed the full audit across boundaries, B1 restoration, 90/90 paired CAS checks, bibliography and visual figures, with one blocking typo and four layout/hygiene corrections remaining. This is the author's reported manuscript-audit disposition; it does not broaden the literal frozen scientific review scope above.

Pass 2b corrects the inline inequality, adds a newline-in-inline-math validator, cites and contains the two requested tables, compacts the bibliography to an 18-page manuscript, and removes the two Wiechert scan/extraction files. Typesetting, mechanical validation, standalone saved-data reproduction and archive checks are repeated. The existing paired CAS outputs are checked by hash and residual inventory only; no physics or CAS is rerun. No independent reviewer was commissioned. Final author inspection and deposit metadata/licensing decisions remain outstanding.
