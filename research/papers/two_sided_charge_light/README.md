# Paper 2 — manuscript package

**Pass 6 final closeout.** The manuscript incorporates the new pole controls, zero-width fits, calibration closure and the author-approved measured lattice-branch attribution. See [PASS6_RESPONSE.md](PASS6_RESPONSE.md) and [validation/PASS6_AUDIT.md](validation/PASS6_AUDIT.md) for artifact-specific checks. The author reports Round 4's scoped verdict **“Accept with Minor Revisions”** on Pass 5; new Pass 6 controls remain author-written and await inspection. The Pass 5 checkpoint is unsigned commit 459500aa; this revision is uncommitted.

**Previous major-revision candidate:** its calculations, manuscript revision, mechanical validation, every-page visual inspection and fresh-copy reproduction completed before Pass 4. The separate archive-check receipt identifies the tested release and its outcome; that candidate's artifact hashes and inspection outcomes are recorded in `validation/MAJOR_REVISION_AUDIT.md`. `release/paper2-pass2.zip` remains the separate historical Pass 2b artifact. New results are **author-written post-baseline supplement controls, not yet independently reviewed**.

This package contains the manuscript, bibliography, vector figures, numerical and symbolic sources, configurations, computed results and the tools needed to reproduce the presentation in a standalone copy. It requires no changing research checkout, Git or network. Creating an archive does not publish it or assign a license.

The evidence has two explicitly separated layers:

- [SOURCE_MANIFEST.json](SOURCE_MANIFEST.json) fixes all 172 original evidence files at `3b9e18415017f3dcdee0f21771ab17ce8290fef8`, with byte sizes, SHA-256 hashes and original blob identities. Nothing in `evidence/` is changed by this revision. [REVIEW_STATUS.md](REVIEW_STATUS.md) quotes the baseline review scope literally.
- [OPTION_B_MANIFEST.json](OPTION_B_MANIFEST.json) inventories the separately authorized supplement: the preceding **22 completed PDE controls (4 standard-Maxwell, 15 optical and 3 attachment)** plus Pass 5 fixed-k controls and Pass 6 pole/rest-offset controls, their code/configurations/results, modal diagnostics, saved-output reductions and analytic supplements. This is outside the reviewed checkpoint. Numerical completion and process-exit disposition are recorded separately; modal, root and symbolic calculations are not counted as PDE controls.

The 15 optical controls comprise the ten fixed-width uniform/thin preparations, two coarse sharp references, two additional thickening meshes and the binary-assignment uniform preparation. The four Maxwell outputs were written before a final optional checkpoint-path annotation exception; [EXECUTION_STATUS.json](calculations/option_b/em/EXECUTION_STATUS.json) preserves their nonzero process exits separately from numerical completion. All ten fixed-width uniform/thin preparations have null half-input arrivals in the common observation window. Their partial-transmission and localization diagnostics remain available without inventing an arrival delay or extending the simulations.

[CLAIM_EVIDENCE.md](CLAIM_EVIDENCE.md) maps claims to assumptions, exact selectors, sources/configurations and limitations. [NUMBER_PROVENANCE.json](NUMBER_PROVENANCE.json) preserves full literals, units, windows and displayed precision, including null observables. The figure manifest hashes every input, renderer dependency and vector output. Negative controls, partial-window arrivals and comparator limitations remain visible.

Both symbolic programs are included alongside the paper: [verify_sympy.py](calculations/verify_sympy.py) and [verify_wolfram.wl](calculations/verify_wolfram.wl), with explicit configuration and completed **116/116 paired checks**. These are author-written algebra checks, not independent scientific review. A licensed Wolfram engine is needed only for a fresh symbolic computation; ordinary manuscript/archive reproduction consumes the serialized results and launches neither CAS nor physics.

Pass 4 adds separate paired symbolic sources/results under `calculations/option_b/pass4/analytics/`, three instrumented attachment evolutions, optical modal/critical-band diagnostics, packet-weighted references, two thickening meshes and the completed binary phase-assignment control. Its **40/40 paired checks** supplement the unchanged **116/116** layer. These are separate author-written verification layers, not independent review. The binary control changes coefficient assignment and finite-grid material quadrature; it is not unchanged-law face alignment.

The geometry schematic was removed at the author's request. Geometry is defined in the manuscript text, and the model-dependency diagram is Figure 1. The active presentation contains seven vector figures; the removed schematic is excluded from reproduction and release inventories.

Start with [AUTHOR_REPORT.md](AUTHOR_REPORT.md), [REVISION_RESPONSE.md](REVISION_RESPONSE.md), [AUTHOR_DECISIONS.md](AUTHOR_DECISIONS.md), and [REPRODUCIBILITY.md](REPRODUCIBILITY.md). [LITERATURE.md](LITERATURE.md) records primary-source verification and access limits.

For typesetting from the supplied vectors and numeric macros:

```sh
python3 scripts/s11c_guarded_run.py --pool paper2-typeset --memory-gib 2 --log-directory _scratch/s11c/author-typeset-01 -- bash build.sh
```

For complete saved-output reproduction, use the guarded command in REPRODUCIBILITY.md. The release tools produce `release/paper2-pass6.zip` from an explicit inventory and check a fresh extraction. They exclude runtime logs, checkpoints, build caches, third-party scans and unrelated checkout files. The previous Pass 2b archive is preserved separately.

All revision edits are confined to this paper directory. The author explicitly authorized the initial unsigned Pass 5 checkpoint; no subsequent Git action, production-state load, radius-three evaluation or R4 continuation is part of Pass 6. R4 remains at accepted outer step 10. The historical shared-runtime exceptions are three individually authorized orphan-reservation cleanups after terminal checks, documented in REVIEW_STATUS.md; Pass 6 required no registry reconciliation. Publication metadata, licensing and referee acceptance remain author decisions.

Pass 5 adds self-contained fixed-k finite-volume/resolvent and midpoint sources/results, a preserved conditioning control, three cusp eigenprofiles, conditional analytic conversions and **27/27** new paired SymPy/Wolfram checks under `calculations/option_b/pass5/`. Prior physics and 116/116 + 40/40 layers are unchanged. Ordinary reproduction consumes all three symbolic layers without running CAS and reads the new eigen/analytic results without recomputation. See the Pass 5 README for assumptions, complete case inventory and optional source-level reproduction. The latest archive excludes all older ZIP files and runtime logs.


## Pass 6 standalone supplement

All new scripts, configurations and completed outputs are under calculations/option_b/pass6/, explicitly inventoried separately from the unchanged 172-file baseline. The preserved 116/40/27 paired CAS layers are joined by 31 new author-written SymPy/Wolfram identities. Both engine sources and results are bundled; a Wolfram license is unnecessary for ordinary reproduction. See calculations/option_b/pass6/README.md for deliberate fresh-run commands and methodological limits.

The twelve pole cases and three instrumented rest-offset protocols ran with 8 GiB caps; the paired CAS layer used 4 GiB, and scalar reductions 2 GiB, with zero swap and no deadlines. A diagnostic of the preserved closed-loop final velocity uses its supplied exact JSON export; the historical NPZ exporter is archival only. No prior completed physics or CAS layer is part of the rebuild whitelist.

The Pass 6 referee response and audit identify the final PDF/archive checks. Round 4's “Accept with Minor Revisions” is an author-reported verdict on Pass 5. New Pass 6 work awaits inspection. Author/companion-DOI placeholders and the decision against a geometry sketch remain intentional.
