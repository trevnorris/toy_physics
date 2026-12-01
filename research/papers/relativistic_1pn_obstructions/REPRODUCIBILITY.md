# Reproducing Paper 3

## Boundary and immutable evidence

Work from this package directory. Every command below uses its byte-identical copy of `e3c81cde:scripts/s11c_guarded_run.py`. The copy's location makes the package its working root. It enforces a per-job memory cap and zero swap, with no wall-clock, CPU-time, native-alarm or inactivity deadline. A usable user systemd/cgroup environment is required; failure of guard admission is not permission for an unguarded fallback. Wolfram verification additionally requires a licensed engine. The supplied driver serializes all six engine scripts and refuses a third live Wolfram kernel.

`SOURCE_MANIFEST.json` and `SOURCE_SELECTION.json` were written before drafting, from Git blobs at `e3c81cde406460a86b25678e42a64454a8d12e36`. Both have SHA-256 `d4bd9085c9fda140a3b93da984e5dda82d7adaa737afee6d7d479a6be1388fa6`. Their 339 bundled files total 56,527,195 bytes. Paper 1 remains locked at `356445e1`; Paper 2 at `ba1431e7`. Current working-tree changes elsewhere are not package inputs.

All 15 Stage 1 and 4 Stage 2 computational runs are preserved, never replayed. Their producer scripts in `evidence/` are archival data, outside the build's executable allowlist. All 71 Stage 1 pins and 25 Stage 2 pins are checked. The latter include the methods text used before the prose fold: its literal bytes are embedded in `metadata_refresh.historical_report_inputs` in the closeout JSON and are hashed directly. The current revised report is separately verified against the baseline source manifest. Both literal independent review reports remain embedded and retain their original verdicts.

## Recorded environment

Python 3.12; SymPy 1.14.0; mpmath 1.3.0; NumPy 1.26.4; SciPy 1.15.3; Matplotlib 3.6.3; Pillow 10.2.0; Wolfram 15.0.1 for Linux x86 (64-bit), July 2, 2026. Python dependency versions are listed in `requirements.txt`. The TeX environment uses pdfTeX 1.40.25, BibTeX, Latin Modern, amsmath, microtype, geometry, booktabs, longtable, natbib and hyperref. Poppler supplies `pdfinfo`, `pdftotext` and `pdftoppm`. No installation or network access is part of the build.

PDF timestamps and trailer IDs are suppressed, the source epoch is fixed, and Matplotlib PDF dates are suppressed. Figure caches and transient outputs are contained in the package's `_scratch/`. With the recorded environment the extracted build is tested for byte-identical manuscript PDF, all six vector figures, numeric provenance, equations and tables. Across different TeX/font/library versions, mathematical and provenance identity should be distinguished from byte identity.

## Ordinary paper rebuild

Use a fresh log-directory name for each intentional invocation:

```bash
python3 scripts/s11c_guarded_run.py --pool paper3-rebuild --memory-gib 4 \
  --log-directory _scratch/s11c/user-rebuild -- \
  python3 reproduce.py --input . --output build --render
```

This allowlisted pipeline runs `prepare_numbers.py`, `equation_catalog.py`, `build_tables.py`, `build_claims.py`, `render_figures.py`, `build_paper.py` and `validate_package.py`. It does not run a historical simulation or a new CAS verification. The build uses local files only. `build/` holds command logs, extracted text, PDF metadata and optional page PNGs. Figures are vector PDFs with embedded fonts and no rasterized scientific curves.

`prepare_numbers.py` reads exact JSON selectors from immutable saved data and writes `numbers.tex`, `NUMBER_PROVENANCE.json` and `number_selection.json`. Original literals, scale conversions and rounding formats remain explicit. All evaluated scientific values in TeX use generated macros. Integers and exact rational coefficients in mathematical formulas, figure labels and structural numbering are not empirical values. Computed pole, speed-endpoint and envelope aliases select current paired records. Additional primary-source inputs and explicitly labeled chosen benchmarks are in `OBSERVATIONAL_INPUTS.json`.

## Deliberate fresh paired verification

This is new Paper 3 verification, not any of the nineteen historical jobs. Choose an empty output directory; the driver refuses replay into an existing result directory and does not retry failed engines.

```bash
python3 scripts/s11c_guarded_run.py --pool paper3-fresh-cas --memory-gib 4 \
  --log-directory _scratch/s11c/user-fresh-cas -- \
  python3 calculations/run_verification.py \
  --input calculations/verification_config.json --output _scratch/fresh-cas
```

The six programs implement paired cross-engine evaluations of one author's construction and emit values without physics target-answer acceptance tests. Shared inputs state preparation constants and dimensional operands, not desired results. The separate comparator checks cross-engine agreement. It groups duplicate emitted polynomial roots, retaining multiplicities and source residues. Positivity assumptions used to simplify square roots are listed explicitly. Numerical quadratures use high precision; their comparison tolerance is in the comparator, not an observational target.

The complete selected results and actual guard invocation/limits/outcome/stdout records, with selected per-engine exit codes are in `calculations/results/VERIFICATION_RUNS.json`. Old failed attempts remain in local scratch and are excluded from the release. Three complementary layers cover the parent/action algebra, dimensional and source identities, and display-level TT/aether/phase-space checks. `EQUATIONS.json` declares which displays are definitions or model premises and which are deductions. `validation/DISPLAY_COVERAGE.json` expands every link into actual paired record IDs; `DIMENSION_RESULTS.json` retains both sides, including deliberately invalid controls. This is an explicit coverage contract, not an automatic semantic parser or independent scientific review.

## Validation, packaging and isolated self-check

```bash
python3 scripts/s11c_guarded_run.py --pool paper3-validation --memory-gib 3 \
  --log-directory _scratch/s11c/user-validation -- \
  python3 validate_package.py --input . --output validation

python3 scripts/s11c_guarded_run.py --pool paper3-package --memory-gib 3 \
  --log-directory _scratch/s11c/user-package -- \
  python3 pack_release.py --input . --output release

python3 scripts/s11c_guarded_run.py --pool paper3-standalone --memory-gib 4 \
  --log-directory _scratch/s11c/user-standalone -- \
  python3 standalone_check.py --input release/paper3-e3c81cde.zip \
  --output _scratch/standalone-user
```

The packer uses a positive file allowlist and a payload hash manifest. It excludes process logs, intermediate failures, release recursion and old producer execution. The standalone checker rejects unsafe archive paths, verifies all extracted hashes, runs the local build, compares generated bytes, and with `--verify` freshly runs both engines and compares their full canonical expressions against the release. Its output directory must be fresh. It uses no Git command, no source-checkout path and no network retrieval; this is an allowlisted offline workflow, not a claim of a separate operating-system network namespace.

The standalone report is an adjacent release artifact because embedding an archive's own hash inside itself would be circular. The exact reviewed PDF hash and per-page visual observations are in `validation/VISUAL_REVIEW.json`. No scripts commit, stage or push. Independent review of assumptions, coverage fidelity and physical interpretation remains the next step.

Historical Round 1 provenance (preserved; superseded by the current polish run): only eight selected JSON result/provenance files were retained in `calculations/results`. Earlier files, including the superseded `16 Pi` Wolfram angular-integral output, are archived locally in `_scratch/round1_superseded`. The then-selected first five revised engine outputs completed inside a driver that subsequently stopped on the sixth script's delimiter error; the actual failed enclosing-driver status is retained. The corrected sixth script was separately guarded and completed. No completed engine was automatically retried. That historical standalone fresh verification deliberately evaluated all six sources; the final three-item polish retains them unchanged and does not repeat CAS.


## Post-Round-2 polish and comparator provenance

Round 2 returned **SCOPED CLEAR** for the audited revision. Its literal report and scope are preserved; the N1–N6 polish is subsequent work awaiting Round 3 verification. All six final engine scripts and the comparator completed inside this actual guarded invocation:

```bash
python3 scripts/s11c_guarded_run.py --pool paper3-round2-polish-cas --memory-gib 4 \
  --log-directory _scratch/s11c/round2-polish-verification -- \
  python3 calculations/run_verification.py \
  --input calculations/verification_config.json --output _scratch/round2-polish-verification
```

The driver then invoked `calculations/compare_engines.py --input _scratch/round2-polish-verification --output _scratch/round2-polish-verification/verification_summary.json` inside that same guard. `VERIFICATION_RUNS.json` records the actual full command, comparator source hash, six input hashes, output hash, literal stdout/stderr and enclosing guard invocation/limits/outcome. This is a guarded child invocation, not an unguarded standalone command. `run_verification.py` now saves `comparator_execution.json` as durable local run evidence for future deliberate executions too.

The prior, separately guarded Round 1 comparator invocation is also preserved under `historical_comparator_runs`, using its actual `_scratch/s11c/round1-compare` records and the source/output hashes of the Round 2 audited package. It is labeled superseded rather than represented as a run of the polished source. `capture_verification.py` captures this author's actual local run files; ordinary archive rebuilding consumes the selected manifest and does not require those scratch paths.

`prepare_numbers.py` additionally reduces the frozen plus-polarization precursor rows directly, using a three-point unweighted log-log fit and Decimal precision 50. `NUMBER_PROVENANCE.json` records the literal operands, normalized-log formula and component slopes. This deterministic data reduction is reproduced by the standalone build, separately from the paired algebraic suite. The previous review-sourced approximation is no longer an active numeric input.

## Path 1 physics-and-clarity revision

The scientific checkpoint remains `e3c81cde`; the previously authorized Option B commit is `93383407`. This revision is uncommitted. The literal author-requested AI-assisted physics review and `PATH1_DISPOSITION.md` are included alongside the untouched Round 1/2 reports. All current additions await independent Round 3 review. The pre-existing protected-note diff remains unchanged; no B1913 masses, historical simulations, paused R4 work or blind R3 data were rerun or accessed.

The complete Option B payload and adjacent reports were preserved in `_scratch/path1_option_b/` before editing. An initial incomplete Path 1 engine attempt is in `_scratch/path1-verification/`, including the exact failed source. Its positive-domain `kappa` declaration prevented solving the negative no-preferred-frame root; declaring `kappa` real in both implementations resolves that domain error. No completed historical or Paper 3 engine was automatically retried. The successful current invocation was:

```bash
python3 scripts/s11c_guarded_run.py --pool paper3-path1-verification-final --memory-gib 4 \
  --log-directory _scratch/s11c/path1-verification-final -- \
  python3 calculations/run_verification.py \
  --input calculations/verification_config.json --output _scratch/path1-verification-final
```

Inside that guard the final child command is `python3 calculations/compare_engines.py --input _scratch/path1-verification-final --output _scratch/path1-verification-final/verification_summary.json`. Actual absolute commands, all source/input/output hashes, literal stdout/stderr and the guard outcomes are retained in `calculations/results/VERIFICATION_RUNS.json`. The Option B and Round 1 comparator records remain explicitly historical. `capture_verification.py` consumes the author's local run evidence; archive reproduction consumes its selected output.

The new display translations take five historical operands with exact JSON pointers and hashes in `verification_config.json`, plus the declared illustrative sensitivity and rounded cosmological density reference. Validation compares those operands against the immutable inputs. New literature access and exact-number checks have keyed records in `LITERATURE_VERIFICATION.json`. The manuscript keeps process metadata out of its body and appendices, retaining it in this record and `reviews/`; no fabricated archival DOI is used for companion papers.

## Final three-item polish and review provenance

The reports supplied by the author from Claude are **AI-assisted physics reviews**, not external peer review. `reviews/external_physics_report.md` retains its original filename and exact bytes solely to preserve its pinned hash; that filename does not characterize its authority. The newly supplied second review is preserved as `reviews/ai_physics_review_round2.md`. Its literal recommendation is **“accept as a technical record after three small fixes”** and concerns the pre-polish manuscript. The report states that the new equations and numbers were recomputed, flags the normalization issue, and carries forward the earlier exclusion of the near-zone TT comparator, Figure 4 run values and saved Stage 1/2 runs from its audit. These edits are author implementation awaiting checking, not a new review verdict.

Metadata removed from the manuscript: scientific source checkpoint `e3c81cde`, prior authorized Option B commit `93383407`, R4 paused at step 10 and blind R3 unchanged. The Stage 2 and Paper 3 Round 1 historical verdicts remain `REVISE`; the separately preserved Opus Round 2 verdict remains `SCOPED CLEAR` with its literal pre-polish scope. Those AI-assisted review records are distinct from the newly supplied manual physics review's own round numbering. No later clearance is inferred. Historical B1 source/kernel dependencies, N2 slab variation, N3 notation and N8 literature dispositions remain in `reviews/`; the eight old methods displays remain mapped in `STAGE2_DISPLAY_INVENTORY.json`.

Only review labeling/prose, the standard-PPN solar bound and density-ratio formatting change in this pass. `reviews/FINAL_POLISH_INPUTS.json` pins every unchanged calculation file and the exact supplied review. No `verification_config.json`, paired script or selected CAS output is changed. The complete prior package and adjacent records are in `_scratch/final3_before/`. The new source convention is checked in Freire & Wex Sec.5.4.2 footnote 32 and Manchester's quoted solar bound; full literals remain in numeric provenance.

The guarded build uses `reproduce.py --input . --output build --render`, which includes `prepare_numbers.py` but no CAS. Its final log directory is `_scratch/s11c/final3-build-final`; the first layout is retained in `final3-build`. Visual inspection also removed the remaining internal R3 name from the ledger's displayed held-out-test description; the exact blind status remains recorded above. Validation, packing and the isolated rebuild use `_scratch/s11c/final3-validation`, `final3-package` and `final3-standalone`, respectively. Each invocation uses `scripts/s11c_guarded_run.py`, zero swap, no deadlines and explicit `--input` / `--output`. The isolated invocation is `standalone_check.py --input release/paper3-e3c81cde.zip --output _scratch/standalone-final3` **without `--verify`**. It checks payload integrity and byte-identical regeneration; retained paired agreement is validated by hashes and existing records, not claimed as a fresh engine run.
