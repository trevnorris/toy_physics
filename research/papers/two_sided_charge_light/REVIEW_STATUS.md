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

## Author-supplied major-revision review and Option B status

The attached Claude report is preserved verbatim in `reviews/CLAUDE_MAJOR_REVISION.md`. Its verdict requests **major revision** for framing, an exact torus comparison, and quantitative observational targets. Its numerical statement is “Every number I could check reproduces exactly”; this is not upgraded to independent verification of every supplementary artifact. The scientific baseline and its literal review scope above remain unchanged.

The user authorized two targeted families of **author-written post-baseline supplement controls (not yet independently reviewed)** under `calculations/option_b/`. New standard-Maxwell and optical controls are distinct from the frozen evidence. Exact torus agreement, box dependence, graded-width behavior and three-level convergence are measured outcomes, never acceptance targets. Both author-written symbolic engines have now completed **116/116** common identities. No new independent-review verdict is claimed.

The initial shared-admission refusal stopped further launches without disturbing admitted jobs. The author subsequently approved continuation and explicitly authorized cleanup of only stale reservation `s11c-guard-8b6d265f2e00`, after terminal/no-queued-start/dead-owner checks. That cleanup has completed under the existing admission lock, with registry and run-record backups and a before/after proof. No other reservation, shared guard code or containment limit was changed. The author subsequently authorized the same restricted cleanup for `s11c-guard-7fa843984778`, whose contained worker has now finished. That second cleanup also completed after terminal/no-job/dead-owner/empty-cgroup proof and preserved every other entry. Runtime records remain under the paper-local `_scratch/`.

The first Wolfram continuation encountered native address-space exhaustion under its 2 GiB cap, without a cgroup OOM event or a nonzero algebraic residual. A deliberate unchanged-source 4 GiB continuation completed, reusing the pinned successful SymPy result. Kernels were serialized. This is resource-qualified execution history, not an additional review.

The standard-Maxwell program has a final relative-checkpoint-path annotation exception after writing each of its four complete result JSONs. Numerical completion and the nonzero process exits are recorded separately in `calculations/option_b/em/EXECUTION_STATUS.json`; no completed physics was replayed to repair metadata, and the producing source files were not modified. The portable record preserves the literal exception and original source/configuration/result hashes.

At the major-revision checkpoint preceding Pass 4, all four electromagnetic and twelve optical numerical controls were complete, with the stated EM metadata exceptions. All ten fixed-width uniform/thin preparations have null half-input arrivals in the common observation window. The revised manuscript reports the resulting finite-window evidence gap alongside the measured partial transmission, localization and backflow. No additional evolution was launched to obtain a desired arrival.

**Historical major-revision handoff: ready for author/referee inspection.** That candidate completed calculations, manuscript revision, mechanical validation, every-page visual inspection and fresh-copy reproduction. Its separate archive-check receipt identifies the tested release and outcome; artifact hashes and check outcomes are recorded in `validation/MAJOR_REVISION_AUDIT.md`. This historical handoff does not certify the later Pass 4 presentation. These author-written checks do not change the supplied review verdict or confer independent-review status on the supplement. No formal review round was launched.

## Author-requested presentation correction

The author flagged ambiguous perspective alignment in the physical architecture schematic. That schematic was removed from the manuscript and reproduction inventory. The geometry is defined in prose, and the remaining figures/references were renumbered. Checks for that earlier correction concern only the presentation artifacts identified in their receipts. No physics or CAS was rerun for that removal; the scientific review scope and supplement status above remain unchanged.

## Round 2 and Pass 4

The author's next report is preserved verbatim in `reviews/CLAUDE_ROUND2.md`. Its verdict is **minor-to-moderate revision** and its numerical statement is **“Every new number I checked reproduces.”** The checked Pass 3 results do not constitute review of any new Pass 4 numerical script or output. The frozen baseline's literal scope is unchanged.

Pass 4's separately authorized computations are complete. The supplement now contains **22 completed PDE controls: 4 electromagnetic, 15 optical and 3 attachment**. Optical modal reconstructions, roots, quadratures and symbolic checks are separate computations, not additional PDE controls. New computations are **author-written post-baseline supplement controls (not yet independently reviewed)**. The paired symbolic layer completed **40/40** checks in addition to the unchanged **116/116**; algebraic agreement is not independent scientific review. The uniform width diagnostics correct the report's upstream-energy inference: the width-32 uniform final right-region fraction is `0.9728105803364321`, while its left-region fraction is `8.22832512286882e-08`. Finite-window detector deficit therefore cannot be equated with absorption. The Gaussian ratio comparison differs by 2.04908%, slightly more than the requested “within 2%.” Pole-field boundedness alone does not establish relative attenuation suppression. These discrepancies are preserved, not adjusted to the review's interpretation.

The separately approved binary phase-assignment evolution, modal reconstruction and stored-profile reduction are complete. Both coefficient arrays have zero partial edges, but the directional discrete brane measures change from 80/80 to 84/80. Its detector fraction `0.6311615153991442`, compared with `0.3140637750048405` for zero-width interval averaging, is a finite-window transport result under changed coefficient quadrature. It is not unchanged-law face alignment or a measured irreversible damping rate. The additional thickening sequence and three instrumented attachment evolutions are likewise complete and separately sourced.

The author subsequently requested removal of the new geometry schematic; it is removed from the manuscript and active figure inventory, while the geometry definitions remain in the text. The model-dependency diagram is Figure 1, and the active presentation has seven vector figures. **Final compilation, every-page visual inspection, mechanical validation and standalone reproduction are complete** after this removal; see `validation/PASS4_AUDIT.md`. The separate archive-check receipt identifies the tested ZIP and outcome. Earlier readiness statements apply only to their named artifact hashes. No fresh independent review or Git operation is part of Pass 4.

The first Pass 4 mechanical-validation outer launcher terminated with signal 143 while its contained worker remained active. The worker then completed with two expected renderer-source mismatches after a pending layout-source change. The author explicitly authorized reconciliation of only `s11c-guard-d05f11c6d162`, after terminal, no-queued-job and dead-owner checks. Backups and before/after proof were preserved, and the one-entry cleanup completed without changing guard limits or other reservations. This is runtime bookkeeping, not a scientific result or waiver of validation.

## Round 3 and Pass 5

The author reports Round 3's verdict **“Minor Revision”**, explicitly withdrawing three Round 2 misreadings corrected by the regional/modal evidence. No complete Round 3 attachment is available here. This is the supplied scoped disposition, not an independently reconstructed review record or blanket acceptance. The frozen review scope above is unchanged.

Pass 5 adds twelve primary fixed-k mesh/width cases, a preserved stiffness-eigensolve conditioning control, three cusp eigenprofiles, analytic/saved-data reductions and a separate **27/27** paired symbolic layer. The primary full-resolvent results are cross-checked by conservative midpoint. The 116/116 and 40/40 layers are preserved without replay. New Pass 5 results are **author-written post-baseline supplement controls, not yet independently reviewed**; Pass 4/5 author checks are not independent review. See PASS5_RESPONSE.md and the final audit for interpretation and artifact-specific checks. No geometry sketch is restored, and no new formal review is launched.

## Pass 6 review boundary

The author's Pass 6 instruction reports Claude Round 4's literal verdict **“Accept with Minor Revisions”**, with Pass 5 quantitative claims reproduced to 5–6 significant digits. The full Round 4 review document was not supplied in this session, so this is an attributed author report, not an independently inspected review artifact. It does not broaden the frozen checkpoint's scope or review new Pass 6 results.

Pass 6 adds author-written post-baseline pole controls, instrumented rest-offset diagnostics, stored-result fits, calibration arithmetic and a separate 31-check paired CAS layer. These additions await final author/referee inspection. No formal independent review was launched. The requested all-optical interpretation of closed-loop raw divergence is contradicted by a direct projection of its preserved final state; see the response and monopole results.
