# Reproduce the manuscript, not the physics runs

This directory is self-contained for typesetting, saved-data figure rendering, literal-number export and mechanical validation. It does not need the mutable research checkout, Git, a production state, an archived runtime log or network access. The optional immutable-Git export tool is provenance infrastructure, not a prerequisite for use of this package.

## Inputs and evidence boundary

`SOURCE_MANIFEST.json` explicitly enumerates the 172 files exported from `3b9e18415017f3dcdee0f21771ab17ce8290fef8`. Each entry contains its original repository path, Git blob object ID, byte count, SHA-256 and selection reason. `evidence/` is the byte-preserving copy. `SOURCE_SELECTION.json` records the same fixed selection. The baseline includes Stage 1 at `a1dc79f9034951d37772fb29fc3e0ec47b7948ea`, completed Stage 2, sharp-interface closeout, dimensional audit and review-folded reports. The literal review disposition and old preparation wording are reconciled in `REVIEW_STATUS.md`.

The evidence contains actual producing Python/Wolfram code and its local source/configuration dependency closure, saved outputs, and foundational manifests with selected stdout and code hashes. Paper 1 files are read-only manuscript/package context; its trajectories and production states are intentionally absent. Reports can contain historical links outside this selected closure. Such links are not dependencies of the reproduction tools and do not authorize loading those files. Nothing in this package resumes R4 or evaluates radius three.

## Environment

The observed Python environment is Python 3.12.3, NumPy 1.26.4 and Matplotlib 3.6.3, as pinned in `requirements.txt`. The package uses standard-library JSON/Decimal for literal preservation and rounding. SciPy, SymPy and Wolfram are **not** required for the saved-data rendering/build/validation commands. The separately authorized paired symbolic verification uses SymPy 1.14.0 and a licensed Wolfram engine; its versions and results are recorded under `calculations/`. Archived physics calculations are never run.

Typesetting uses pdfTeX 1.40.25 (TeX Live), BibTeX, Latin Modern, microtype, amsmath/amssymb/bm, geometry, graphicx, booktabs/array/longtable, natbib, placeins, hyperref, fancyhdr and caption. Poppler supplies `pdfinfo`, `pdftotext`, `pdftoppm`; `rg` checks the final TeX log. Missing dependencies should be installed into an author-selected environment, rather than modifying shared research configuration.

Numerical formatting, saved-data reduction and figure workloads use the byte-identical `scripts/s11c_guarded_run.py`. This paper-local placement directs its run logs to this package's `_scratch/s11c/`; its real-user machine-wide admission registry and containment behavior remain unchanged. It requires Linux cgroups and a systemd user manager. Admission, memory cap and zero swap are mandatory. There is no wall-clock, CPU-time or inactivity deadline and no unguarded fallback. Do not change the registry to make a refused launch pass. Pure typesetting and read-only PDF inspection need no physics solver.

## Build from the supplied vector figures

Run from the package directory:

```sh
bash build.sh
```

The script runs pdfLaTeX, BibTeX and two resolving pdfLaTeX passes, writing logs under `build/` and the final `manuscript.pdf` here. It refuses unresolved references/citations and overfull boxes. It runs no Python or archived solver. PDF creation metadata can differ across builds; byte-identical PDF timestamps are not a scientific reproducibility requirement.

## Regenerate only the saved-data artifacts

Use fresh log directories for each invocation; the guard deliberately refuses to reuse one. All examples below keep outputs inside the package. No command has a time limit.

```sh
mkdir -p _scratch/s11c
python3 scripts/s11c_guarded_run.py \
  --pool paper2-figures --memory-gib 2 \
  --log-directory _scratch/s11c/author-figures-01 -- \
  python3 render_figures.py --input . --output figures

python3 scripts/s11c_guarded_run.py \
  --pool paper2-numbers --memory-gib 2 \
  --log-directory _scratch/s11c/author-numbers-01 -- \
  python3 prepare_numbers.py --input number_selection.json \
  --output NUMBER_PROVENANCE.json --tex-output numbers.tex

bash build.sh

python3 scripts/s11c_guarded_run.py \
  --pool paper2-validation --memory-gib 2 \
  --log-directory _scratch/s11c/author-validation-01 -- \
  python3 validate_package.py --input . --output validation
```

`render_figures.py` reads only named frozen JSON records. All ordinates are saved scalars; category spacing and reference lines are visual labels. It performs no fit, trajectory interpolation, root search or extrapolation. Figure 3 selects the separately recorded B1 uniform-field restoration as well as the original points; the analytic self-image estimate is excluded from that figure. Lines join existing observations. The missing graded thickening arrival remains null. The LW alternatives retain their raw points, and box/source-frozen-image points additionally show measured uniform-field restoration. The actual evolved uniform field is plotted separately. The refined optical gap and all failed controls are retained.

`figures/FIGURE_DATA.json` stores original numeric tokens as strings, JSON pointers, units, preparation and statistic. `FIGURE_MANIFEST.json` pins every source file, the renderer and each vector PDF. The PDF metadata omits creation timestamps, allowing the observed environment to reproduce identical vector files. Fonts/layout may change under different Matplotlib/font versions; that should be reported separately from data identity.

`number_selection.json` is the declared numerical selection. `prepare_numbers.py` reads the JSON numeric tokens without first rounding through binary floating point, writes their exact literals and Decimal-formatted displays, and builds the TeX macros. `static_number_notes.json` separates report-only rounded N1 metric controls and interpretations, exact structural constants, inventory counts, imposed parameters and the explicitly excluded quantum claims. The main registry incorporates every figure selection and declared scalar, including full-precision B1 reductions, 12 indexed global extrema and their candidate sets. Transmission defects and percentage displays specify their exact Decimal transform; original literals are retained. Current inventory counts are in `validation/validation_results.json`. Raw rows are emitted to the durable guarded log before finite-value checks. Agreement with a desired physical result is never a validation assertion.

`make_number_selection.py --input . --output number_selection.json` and `assemble_provenance.py --input . --output .` rebuild the author-maintained declaration/index from the same frozen structures. They do not run physics. They should be used only when intentionally revising the selection or claim map; ordinary reproduction uses the supplied declarations.

## Standalone copy check

The included standalone checker copies the required local files into a fresh directory under this package, then executes only the author B1 saved-data reducer, renderer, number serializer, build script and validator. It has no Git or external-checkout dependency. Launch the parent under the guard; all children inherit its containment:

```sh
python3 scripts/s11c_guarded_run.py \
  --pool paper2-standalone --memory-gib 2 \
  --log-directory _scratch/s11c/author-standalone-01 -- \
  python3 standalone_check.py --input . --output build/author-standalone-01
```

The final `STANDALONE_RESULT.json` compares the B1 result, regenerated vector hashes and the number registry, and the copied validator checks the PDF. The copy is deliberately not a new evidence snapshot. No source is refreshed from Git or the working tree. The saved package validation and standalone result are summarized in `validation/`.

## Mechanical checks and their limits

Validation rejects inline `$...$` spans containing a newline, and verifies all original SHA-256 and Git blob hashes without needing Git; active producing-source hashes; embedded recovered Stage 1 A source identity; claim-selector resolution; numeric literals, metadata and rounding; figure inputs/outputs; the literal review quote; seven EM and five sharp configurations; the 101-record dimensional inventory including its three negative controls; citations; compilation diagnostics; and the paired author CAS input/source identities, coverage and residuals. It emits raw inventories before the final mechanical verdict. Numerical target agreement is not tested. A hash match, same-author check or accurate transcription is not independent scientific review.

`validation/PROVENANCE_LINKS.json` separately records historical path-hash references. Older reports, pre-closeout manifests, embedded pre-CLI sources and `_scratch/` runtime logs need not have the same hash or location as their later checkpoint counterparts. Differences are reported rather than silently replaced. The active source pins for the load-bearing saved charge/light calculations are checked against the frozen code. The five historical differences are explicit: the two Stage 2 report hashes precede review wording, two follow-up source hashes precede CLI cleanup (their old sources are embedded in the historical manifest), and the moving-mirror manifest pins an earlier optical-matter report. These do not replace the designated baseline or the current load-bearing producing-source pins. The initial Stage 1 open-transfer calculation emitted completed samples before a NumPy API failure in its final reduction; the source and raw rows were embedded in `charge_light_stage1_checks.json`, and the saved recovery did not replay that physics.

## Archival provenance tools are not standalone reproduction commands

The copied `charge_light_stage1_checks.py`, validation/summary tools, Stage 2 manifest builders and foundational manifest builders may refer to historical `_scratch/` stdout, outcome receipts, installation paths and prior report versions. Those logs are not exported, and replaying those tools would not be a valid package check. Their saved outputs and recorded hashes are archival evidence. The package never launches them.

Likewise, `snapshot_baseline.py --repository /path/to/original/repo --output . --inventory` or `--export` uses immutable Git objects only and refuses conflicting existing evidence. It is supplied to audit the export method, not to refresh the snapshot. Normal manuscript/figure reproduction does not invoke it. No mutable checkout file, future Paper 3 result or production state is an input.

## Visual inspection

The final PDF was rendered with Poppler and every page inspected for equations, glyphs, labels, captions, float order, bibliography, margins and overflow. `validation/VISUAL_INSPECTION.md` records the inspected PDF hash and observations. To inspect a later local build, render it into a paper-local directory, for example:

```sh
mkdir -p build/inspection
pdftoppm -r 110 -png manuscript.pdf build/inspection/page
```

Inspect those images; a clean compilation log alone does not establish visual quality.

`rebuild_saved_package.py --input . --output validation --standalone-output build/fresh-copy` combines the saved-data render, number export, typesetting, validation and standalone check. Run that parent under the same guard; all children inherit containment. The standalone output must be a fresh paper-local directory.

## Pass 2 B1 and paired algebra checks

[calculations/README.md](calculations/README.md) defines the B1 comparators, exact sample windows, the separate analytic self-image estimate, and coverage of Eqs. 1–24 by 90 paired symbolic identity checks. Its explicit commands use the shared guard, 2 GiB memory, zero swap and no deadlines. The symbolic runner serializes engines and launches only one Wolfram kernel. It uses `--tasks-max 64` for Wolfram's internal tasks while retaining the guard's one-CPU allocation. A fresh run requires a licensed Wolfram `math` executable; plotting and manuscript reproduction only validate the supplied CAS output and do not need that license.

For a full saved-data regeneration after an intentional declaration edit:

```sh
python3 scripts/s11c_guarded_run.py --pool paper2-rebuild --memory-gib 2 \
  --log-directory _scratch/s11c/author-rebuild-01 -- \
  python3 rebuild_saved_package.py --input . --output validation \
  --standalone-output _scratch/author-standalone-01
```

This parent rebuilds B1 results, the number/claim declarations, figures, numbers, typesetting and mechanical validation, then reproduces the saved-data package in a new local copy. It never runs the archived physics code or a new CAS job.

## Clean standalone archive

`pack_release.py` uses an explicit allowlist, fixed ZIP timestamps, per-file SHA-256/size records and a checksum inventory. It excludes all runtime logs, caches, build intermediates, third-party literature scans, preview images and concurrent research. No author, license or public-release status is assigned by creating the local archive.

```sh
python3 scripts/s11c_guarded_run.py --pool paper2-pack --memory-gib 2 \
  --log-directory _scratch/s11c/author-pack-01 -- \
  python3 pack_release.py --input . --output release/paper2-pass2.zip
python3 scripts/s11c_guarded_run.py --pool paper2-release-check --memory-gib 2 \
  --log-directory _scratch/s11c/author-release-check-01 -- \
  python3 check_release.py --input release/paper2-pass2.zip \
  --output _scratch/author-release-check-01
```

The checker rejects unsafe/duplicate members, verifies every payload byte, extracts a fresh package, and rebuilds B1, figures, numbers and PDF from its own files without network or Git. It checks all original evidence hashes and author CAS result/source/configuration consistency. Its `RELEASE_CHECK_RESULT.json` records the archive checksum and exact output comparisons; copy that result to `validation/` for the inspection record. A CAS result is not rerun as part of archive checking, and no historical guard log is required. The author checkout keeps the post-pack receipt in `validation/RELEASE_CHECK_RESULT.json`. That receipt is excluded from the archive to avoid a self-referential archive checksum; it is not a reproduction dependency. Running the checker produces a new receipt for the downloaded archive.

`MPLCONFIGDIR` is set by the renderer to the package's `_scratch/mpl-cache`. Figure outputs contain only vector figures and provenance JSON. Optional literature and visual-inspection files remain outside the release allowlist.

The stable archive filename now contains the Pass 2b candidate. Pass 2b reruns typesetting, mechanical validation, standalone saved-data reproduction and archive checking; it preserves the existing 90-pair CAS outputs without launching either CAS engine. The inline-math regression check rejected the saved pre-polish newline typo and accepted the corrected source, displayed-math and escaped-dollar controls. Visual QA and the final PDF hash are in `validation/VISUAL_INSPECTION.md`.
