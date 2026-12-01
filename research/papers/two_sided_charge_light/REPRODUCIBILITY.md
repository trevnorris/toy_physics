# Standalone reproduction of Paper 2

**Current Pass 5 status:** the current build/visual/standalone outcome is recorded in `validation/PASS5_AUDIT.md`; `release/paper2-pass5.check.json` identifies the exact checked archive. Historical receipts apply only to their own artifacts.

**Historical major-revision reproduction:** the preceding candidate completed manuscript revision, mechanical validation, every-page visual inspection and fresh-copy reproduction. Its sixteen PDE controls and 116 paired symbolic checks were complete. Its artifact hashes and check outcomes are identified in `validation/MAJOR_REVISION_AUDIT.md`; the separate archive-check receipt identifies the tested release. These historical outcomes do not certify the final Pass 4 presentation. The historical Pass 2b archive remains separate.

## Evidence and supplement

`SOURCE_MANIFEST.json` enumerates the 172 byte-preserved files from `3b9e18415017f3dcdee0f21771ab17ce8290fef8`. Stage 1, Stage 2, sharp-interface closeout, dimensional audit and recorded review disposition are included. Neither working-tree HEAD nor Paper 3 results are inputs. `REVIEW_STATUS.md` preserves the exact scope of that review and the distinction between historical preparation wording and checkpoint status.

`OPTION_B_MANIFEST.json` separately enumerates the author-written post-baseline supplement, **not yet independently reviewed**. Its **22 completed PDE controls comprise 4 electromagnetic, 15 optical and 3 attachment runs**. The optical count comprises ten width-control preparations, two coarse sharp references, two additional thickening meshes and one binary-assignment uniform preparation; unchanged frozen sharp outputs supply the other comparisons. Optical modal reconstructions, eigenproblems, analytic roots and symbolic checks are recorded separately from this PDE count. The supplement includes all producing source/configuration bytes and outputs. The preceding 42-record analytic supplement includes a scalar Love-mode matching root and closed-form arithmetic; the Pass 4 analytic layer adds its separate declared roots and quadratures. Neither analytic producer is part of the ordinary rebuild. The two symbolic engines completed **116 common identities in the unchanged layer and 40 in the separate Pass 4 layer**. Hashes establish identity, not scientific independence.

## Environment and containment

Presentation uses Python 3.12.3, NumPy 1.26.4 and Matplotlib 3.6.3. `requirements.txt` also lists SymPy 1.14.0 and mpmath 1.3.0 for the optional analytic/CAS sources; neither is needed to consume their supplied results. A licensed Wolfram Language 15.0.1 `math` executable is needed only for a fresh symbolic run. The new evolution engines additionally use SciPy; their own READMEs specify the numerical environment.

Typesetting uses pdfTeX 1.40.25, BibTeX and the listed TeX packages. Poppler supplies `pdfinfo`, `pdftotext` and `pdftoppm`; `rg` checks the build log. Install missing dependencies in an author-selected environment without modifying shared research configuration.

All numerical, CAS, figure and saved-output reduction commands run through the included byte-identical `scripts/s11c_guarded_run.py`, with shared admission, a memory cap, zero swap, and no wall/CPU/inactivity deadline. It requires Linux cgroups and a systemd user manager. No unguarded fallback is provided. Fresh log directories are mandatory. Runtime logs and checkpoints live under this paper's `_scratch/`, not in the release. The guard's machine-wide registry is not a package dependency and must not be edited to force admission.

The author separately authorized three specific stale-reservation reconciliations, each conditional on the worker being terminal, its owner dead and no queued start. All are complete, after their workers terminated. Prior registry/run records and before/after comparisons are preserved locally. This runtime exception changes no numerical source, guard limit or evidence byte, and authorizes no other registry change.

## Build the supplied manuscript

From the package root:

```sh
python3 scripts/s11c_guarded_run.py --pool paper2-typeset --memory-gib 2 --log-directory _scratch/s11c/author-typeset-01 -- bash build.sh
```

This executes only TeX/BibTeX, resolves citations and cross-references, and rejects overfull boxes. It uses the supplied vector PDFs, tables and `numbers.tex`. All products stay in the package. PDF creation timestamps can differ; byte-identical timestamp metadata is not required for scientific reproduction.

## Rebuild from stored outputs

The complete presentation pipeline is explicit and has a separate executable whitelist. It never imports or runs an evolution solver, a CAS engine or the analytic Love root:

```sh
python3 scripts/s11c_guarded_run.py --pool paper2-rebuild --memory-gib 2 \
  --log-directory _scratch/s11c/author-rebuild-01 -- \
  python3 rebuild_saved_package.py --input . --output validation \
  --standalone-output _scratch/author-standalone-01
```

The parent and its children share the guard containment. The standalone destination must be new. Steps are:

1. Reproduce the frozen-data B1 correction, the frozen null/causality diagnostics, the two earlier supplement summaries, the new three-mesh optics summary, and both modal-profile summaries. The EM summary uses cubic-Hermite interpolation and a bracketed retarded-time calculation on recorded trajectories; the optics summary computes three-point convergence estimates from existing scalar outputs. These reductions evolve no fields.
2. Rebuild the separate supplement inventory and claim/number declarations, then generate tables and seven vector figures. The model-dependency diagram is explicitly schematic. The geometry schematic was removed at the author’s request; its physical definitions remain in the text. An inverse-volume display curve is analytic, labeled and fully registered; it is not fitted evidence.
3. Export full literals and Decimal-rounded TeX macros, typeset the manuscript, and perform mechanical validation.
4. Copy the explicit inventory into a fresh local directory and repeat the stored-output/presentation steps there, comparing deterministic outputs byte for byte.

`number_selection.json` defines scalar selections. `NUMBER_PROVENANCE.json` retains source/configuration hashes, statistic/window, units, limitations and full original literals. Analytic arithmetic preserves 60-digit strings without passing through float64; this precision does not improve experimental precision. Null arrivals remain null, with reasons; no replacement delay is invented. Extrema identify every candidate and selected source. `figures/FIGURE_DATA.json` includes all plotted scalar selectors and separately identified analytic reference curves. Figure PDF timestamps are suppressed; font/library differences on another platform should be reported separately from data identity.

Individual scripts have explicit input/output arguments. For example:

```sh
python3 scripts/s11c_guarded_run.py --pool paper2-render --memory-gib 2 \
  --log-directory _scratch/s11c/author-render-01 -- \
  python3 render_figures.py --input . --output figures
python3 scripts/s11c_guarded_run.py --pool paper2-validation --memory-gib 2 \
  --log-directory _scratch/s11c/author-validation-01 -- \
  python3 validate_package.py --input . --output validation
```

## Numerical and symbolic source availability

`calculations/option_b/` supplies the completed controls, exact configurations, results and saved-output reductions. Its EM execution record distinguishes all four complete numerical outputs from their final checkpoint-path annotation exception and nonzero process exits; no clean process exit is inferred from a `completed` data row. The producing source/configuration files remain pinned. All ten fixed-width uniform/thin preparations have null half-input arrivals in the common window; the reducer preserves these nulls and reports partial flux/localization diagnostics. Optional future experiments require deliberate fresh outputs/logs; ordinary reproduction never replays completed runs.

`calculations/verify_sympy.py`, `verify_wolfram.wl`, `verification_config.json`, both result JSONs and `verification_summary.json` provide the unchanged 116/116 paired algebra check. The corresponding files in `calculations/option_b/pass4/analytics/` supply the separate completed 40/40 layer. `calculations/README.md` and each analytic supplement's `FORMULAE.md` map coverage to stable mathematical topics. These are author-written verifications under stated assumptions, not independent review. The symbolic runners serialize Wolfram kernels; the completed runs used a 4 GiB cap. The complete serialized results suffice for package validation without a Wolfram license.

Historical scripts in `evidence/` are provenance, not standalone build commands. Their original manifests can refer to historical logs, prior report versions and runtime paths absent from the package. `validation/PROVENANCE_LINKS.json` reports such references without substituting current files. The optional `snapshot_baseline.py` documents immutable-object export; reproduction never invokes Git or refreshes the snapshot. New archival `build_execution_status.py` also requires original guard receipts; its supplied status JSON, rather than regeneration of runtime history, is the portable input.

## Clean archive

```sh
python3 scripts/s11c_guarded_run.py --pool paper2-pack --memory-gib 2 \
  --log-directory _scratch/s11c/author-pack-01 -- \
  python3 pack_release.py --input . --output release/paper2-pass6.zip
python3 scripts/s11c_guarded_run.py --pool paper2-release-check --memory-gib 2 \
  --log-directory _scratch/s11c/author-release-check-01 -- \
  python3 check_release.py --input release/paper2-pass6.zip \
  --output _scratch/author-release-check-01
```

The packer uses an explicit allowlist, fixed ZIP timestamps and per-file hashes. It excludes runtime files, preview images, third-party literature scans and unrelated research. The checker rejects unsafe/duplicate members, verifies payload hashes, and reproduces the presentation in a fresh extraction without network, Git, physics, CAS or historical logs. Its post-pack receipt is excluded from the archive to avoid a self-referential checksum. Creating this local archive assigns no authorship, license, DOI, venue or public status. The previous `paper2-pass2.zip` remains separate.

## Mechanical and visual limits

Validation checks all frozen identities, supplement hash/dependency closure, numeric selection and formatting, figure inputs/outputs, symbolic result consistency, claim selectors, review scope, dimensional inventory (98 compatible plus 3 intentional negative controls), labels/citations and TeX diagnostics. It rejects inline math containing newlines, unreferenced figures/tables, project-history language and unresolved result placeholders. It emits diagnostics before its integrity verdict and asserts no desired physical trend, convergence order or target force.

Render every final page locally, then inspect equations, glyphs, vector labels, captions, float order, margins and bibliography:

```sh
mkdir -p _scratch/pdf-inspection
python3 scripts/s11c_guarded_run.py --pool paper2-preview --memory-gib 2 --log-directory _scratch/s11c/author-preview-01 -- pdftoppm -r 110 -png manuscript.pdf _scratch/pdf-inspection/page
```

`validation/VISUAL_INSPECTION.md` identifies the inspected PDF hash. Compilation and mechanical checks alone do not establish scientific validity or visual quality.

## Pass 4 supplement boundary

`calculations/option_b/pass4/` contains completed author-written post-baseline controls, **not yet independently reviewed**: three instrumented attachment evolutions, coarse/refined sharp thickening, the binary-assignment uniform evolution and modal reconstruction, uniform-guide eigenmode/critical-band reconstruction, packet-weighted continuum references, and a separate 40-check paired symbolic layer. Existing producing code and all frozen evidence remain unchanged. New producers have explicit inputs/outputs and are never invoked by ordinary manuscript reproduction.

The ordinary rebuild may rerun only stored-result reducers (optics summary and modal-profile summary); it never reconstructs modes, solves eigenproblems or roots, evolves fields or launches a symbolic engine. The completed Pass 4 analytic JSON contains the conditional thin-layer coefficient, Gaussian ratio and chiral conversion. Its two roots and new quadratures are provenance computations, not build steps. The prior 116 and new 40 symbolic records remain distinct author-written verification layers.

A zero-mixed-cell control cannot be obtained by translating the current staggered interval averages alone. The separately authorized binary material-assignment ablation is complete, including its two-dimensional evolution, modal reconstruction and stored-profile reduction. Both directional coefficient arrays contain no partial edges, while their discrete brane measures are 84 and 80 rather than the interval-average values 80 and 80. These are quadrature measures, not a newly inferred physical slab thickness. Its finite-window detector fraction is `0.6311615153991442`; nearly all energy is already in the right region. The result remains separate from unchanged-law alignment and from an irreversible absorption measurement. Full selectors and controls are in `calculations/option_b/pass4/optics/RESULTS.md`.

The geometry schematic has been removed from the manuscript, renderer and active release inventory at the author's request. Textual definitions and the model-dependency diagram remain. The final presentation checks are recorded in `validation/PASS4_AUDIT.md`; the post-pack archive receipt identifies its own tested checksum.

## Pass 5 standalone layers

`calculations/option_b/pass5/` contains every new source, input and completed result. The new 27/27 paired symbolic layer is separate from the preserved 116/116 and 40/40 layers. The primary twelve fixed-k cases are split among probe/wide/thin output files without duplicating the completed finest probe; the first stiffness-eigensolve result is a preserved conditioning control. Three cusp eigenprofiles and high-precision conversions are also inventoried. None is executed by the ordinary rebuild: the independent reduction whitelist is unchanged. The declared source/configuration hashes and output checksums, all figure inputs and exact number selectors are validated mechanically. This does not count as independent review.

New computations used the shared admission mechanism with 6 GiB for fixed-k spectra/midpoint, 2 GiB for cusp and analytic reductions, and 4 GiB for the serialized paired CAS layer; swap was zero and no time deadline was set. No completed Pass 3/4 calculation was replayed. Runtime receipts are paper-local `_scratch/` records, excluded from portable scientific inventory.


## Pass 6 standalone supplement

All new scripts, configurations and completed outputs are under calculations/option_b/pass6/, explicitly inventoried separately from the unchanged 172-file baseline. The preserved 116/40/27 paired CAS layers are joined by 31 new author-written SymPy/Wolfram identities. Both engine sources and results are bundled; a Wolfram license is unnecessary for ordinary reproduction. See calculations/option_b/pass6/README.md for deliberate fresh-run commands and methodological limits.

The twelve pole cases and three instrumented rest-offset protocols ran with 8 GiB caps; the paired CAS layer used 4 GiB, and scalar reductions 2 GiB, with zero swap and no deadlines. A diagnostic of the preserved closed-loop final velocity uses its supplied exact JSON export; the historical NPZ exporter is archival only. No prior completed physics or CAS layer is part of the rebuild whitelist.

The Pass 6 referee response and audit identify the final PDF/archive checks. Round 4's “Accept with Minor Revisions” is an author-reported verdict on Pass 5. New Pass 6 work awaits inspection. Author/companion-DOI placeholders and the decision against a geometry sketch remain intentional.
