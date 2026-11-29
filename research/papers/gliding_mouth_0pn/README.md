# Conditional gliding-mouth 0PN paper and standalone supplement

Deliverable: a journal-register manuscript, compiled PDF, vector figures, frozen evidence, and executable calculation sources for author inspection and a future Zenodo release.

Scientific baseline: **a635c83c9f8394daf071c9c007cc9ce8d3977428**. All 105 files under `evidence/` are byte-identical to that checkpoint. No changing light/charge results are incorporated. `SOURCE_MANIFEST.json` contains their checksums and 58 verified active source/result pins. The standalone bundle deliberately includes these files; removing them to avoid repository duplication would defeat the requested offline release. The current pre-deposit changes are uncommitted; the preceding paper commit is 5e397bae.

## Build without the original repository

Unpack the release, enter its top-level directory, then run:

```bash
bash build.sh
python3 validate_package.py
```

This needs TeX Live (`pdflatex`, BibTeX, lmodern, microtype, natbib, hyperref, fancyhdr, placeins, float, AMS, graphics and table packages), `rg`, Python 3.12, and Poppler (`pdfinfo`, `pdftotext`). It uses the supplied vector PDFs. No Git checkout, network connection, physics run, Mathematica license, or production state is needed for the document build and checksum checks. Build outputs stay in `build/`; the deliverable is `manuscript.pdf`.

`NUMBER_PROVENANCE.json` retains full-precision source literals and rounded display forms. Mechanical validation checks source presence and rounding tolerance, not the physical correctness of the calculations. `CLAIM_EVIDENCE.md` supplies the scientific qualifications and selectors.

## Regenerate figures and symbolic checks

Install the Python dependencies in `requirements.txt` in your chosen environment. The baseline used Python 3.12.3. Mathematica/Wolfram Engine is a separate licensed dependency (the supplementary algebra was checked with 15.0.1). Then:

```bash
python3 reproduce.py figures
python3 reproduce.py algebra-sympy
python3 reproduce.py algebra-wolfram
python3 reproduce.py static-box-bias
python3 reproduce.py static-collapse
# Historical Option B suite: inspect only; the current revision uses saved data
python3 reproduce.py single-mouth-probe --plan
```

All numerical commands use the **unchanged, bundled** `scripts/s11c_guarded_run.py`, copied from the checkpoint. They enforce a 2 GiB cap, zero swap and no wall-clock, CPU-time or inactivity deadline. The guard requires Linux, cgroup v2, and a working systemd user manager. It fails closed if containment cannot be established; there is no unguarded fallback. It uses the same machine-wide admission registry as other guarded jobs. Runtime logs are local under `_scratch/s11c/`; only the guard's shared runtime admission registry lies outside the bundle. No shared source or status file is modified.

`render_figures.py` selects saved samples and plots them; it does not import solvers, integrate trajectories, fit curves, or correct observations. `figures/provenance.json` records the renderer, input and output hashes, selections and matplotlib version. PDF timestamps are suppressed for reproducibility with the same fonts/library environment. The two algebra scripts compute 201 named equality checks each from the stipulated kernels and support laws; their commands, versions, emitted operands/residuals and guarded outcomes are retained in `calculations/verification.json`. They were written by the same author and **are not independent review legs or formal proofs**. They do not prove the constitutive assumptions. See `calculations/COVERAGE.md` for starting equations, domains and exclusions. The original 19-check and subsequent 62-check results are retained as superseded records; the latter sources are bundled under calculations/history/cas62/. Mathematica emitted the documented endpoint-limit assumption notices; all 201 checks completed with zero residuals.

## Inspect or rerun the original calculations

Every supplied entry point accepts `--plan`, which prints the exact command and relocated configuration **without launching a workload**. For example:

```bash
python3 reproduce.py m1 --plan
python3 reproduce.py m2 --plan
python3 reproduce.py reserved --plan
python3 reproduce.py ode --plan
python3 reproduce.py wave --case z05_d40_causal --plan
python3 reproduce.py wave-summary --plan
python3 reproduce.py rim --plan
python3 reproduce.py energy-wolfram --plan
```

Omitting `--plan` explicitly runs the selected workload through the guard, writing fresh timestamped outputs under `_scratch/reproduction/`. Physics configurations are unchanged except for relocating input paths to the bundled evidence. Input/source hashes are verified before launch. A rerun's path metadata, timings and hashes need not match historical manifests byte-for-byte. The saved prediction file is reused; a repeated reserved-radius evaluation cannot recreate historical predeclaration or constitute a new empirical holdout.

`REPRODUCIBILITY.md` maps all calculations, dependencies, configurations, saved outputs, commands and coverage limits. It lists the fourteen PDE case names and resource caps (up to 28 GiB), and distinguishes original sources, archival packaging scripts, new algebra checks, and the explicitly handed-off static-box supplement. None of the frozen two-body PDEs, ODEs or reserved-body experiments was rerun. Thirteen separately authorized single-mouth evolutions are bundled under calculations/single_mouth_runs/, with methods in calculations/PROBE_METHOD.md. Omitting --plan from the single-mouth suite explicitly launches all thirteen cases and their reduction; use --case to select one case. The historical static-box calculation was rerun once by explicit authorization. Source collectors requiring old runtime logs are archival provenance, not standalone workload entry points.

## Create and inspect the release archive

```bash
python3 pack_release.py
python3 check_release.py
```

These mechanical commands create `release/gliding_mouth_0pn.zip` and a checksum manifest, and test a fresh extraction without Git. The archive includes the manuscript source/PDF, bibliography, all frozen evidence, dependencies, reproduction entry points, algebra checks/results, vector figures, and documentation. It excludes `build/`, `_scratch/`, caches, obsolete cropped figures and the archive itself. Extracted-build verification writes only under this paper directory. A license, author/affiliation metadata, disclosures and archival DOI remain author decisions; the archive is a **release candidate**, not a published deposit.

## Scientific and review status

This is a conditional effective model with common-material radius-family universality, fixed-width PDE tests and separately equilibrated-radius ODEs. The comparator uses observed positions/intakes. Three boxes retain substantial periodic bias; the curved startup is not steady drag. Uniform return does not solve physical replenishment requirement R-S14a-01. The retained scalar monopole is not GR tensor radiation. All evolution uses substrate time `t`, not operational clock time `tau`.

Formal two-leg review remains pending. The checkpoint reports one fresh non-author assessment plus orchestrator verification, with the second leg waived for that checkpoint. Gemini's supplied audit and this author revision do not establish formal clearance. No formal review round was launched. R4 remains paused at accepted step 10; radius 3 remains blind; no production states were loaded. The manuscript omits these internal workflow details so its physics can be read independently.

`AUTHOR_DECISIONS.md` and `AUTHOR_REPORT.md` identify the remaining scientific and publication decisions. The static-box provenance gap is closed: the user explicitly handed off the independent review script, which is bundled outside the immutable snapshot with original and adapted hashes in `calculations/static_box_provenance.json`. Its one guarded rerun is recorded in `calculations/verification.json`. The ~28/L and L near 1900 statements remain approximate static estimates, not a certified threshold or a causal trajectory bound.

Maintainers with the original repository may use `snapshot_baseline.py` to verify/restore the immutable allowlist and local-import dependency closure. This is the only operation requiring Git; it is not part of standalone reproduction. Do not change the baseline or refresh from a later working tree without an explicit scientific handoff.


Structural revision: `python3 reproduce.py static-collapse` reproduces the new six-input endpoint diagnostic and conditional SI illustrations without evolving a state. The current paired CAS inventory has 201 checks. See calculations/COVERAGE.md for domains, and REPRODUCIBILITY.md for the ratio-of-ratios geometry and equivalent-mass sensitivity qualifications. “Mouth” is retained for continuity and means a localized conversion region, not a resolved spacetime throat.

Option B adds direct reactive-inertia and damping measurements, with box, grid and step controls. Finite-frequency agreement improves under step refinement; the raw plateau has box-dependent drift now quantitatively accounted for by the leading uniform-return force. This supplement removes pair-force ambiguity in its own preparation and does not establish a resolved zero-frequency infinite-domain limit. The original 105-file evidence snapshot is unchanged. The current release has five figures.

The preceding uniform-background revision performed saved-data processing only: paired CAS checks derive the local quadratic background and its force, and the plateau reduction retains both raw and background-accounted values. Maximum accounted carrier-mass discrepancies are approximately 0.00923%, 0.0217%, and 0.0124% on the three existing plateau controls. No PDE evolution was repeated. Previous successful sources and their summary are preserved under calculations/history/pre_background/.

The preceding pre-deposit revision added only the three missing half-step cases dt-0.3, dt-0.5 and dt-1. All thirteen outputs are unchanged in the current revision. The full-frequency table reports signed errors, refinement ratios and two-level Richardson residuals, including the omega=0.3 damping residual that does not show fourfold improvement. The paired CAS adds the leading equal-speed cluster inertia tensor with explicit balancing-matter/energy/boost assumptions. See AUTHOR_REPORT.md for measured results and AUTHOR_DECISIONS.md for remaining limits. Raw periodic trends now appear in Appendix C.

## Current intake and harmonic-accounting revision

This revision executes zero PDE/ODE evolutions. It adds 24 paired CAS checks, saved-plateau intake slopes, and harmonic-background accounting of the existing two-level Richardson response. Run only `algebra-sympy`, `algebra-wolfram`, `single-mouth-summary`, and `figures` to reproduce this revision under the existing guard. Successful preceding sources/results are preserved under `calculations/history/pre_intake/`.

The velocity source weights are kappa=-2/3 (held sphere) and -1 (relaxed sphere or contracted profile). The retained total-intake radiation coefficient and conditional bound-cluster mass ratio change accordingly. Fully held mutual radii have static source weight 2(1+zeta), while the relaxed binding coefficient is 2*zeta; those preparations must not be silently combined. The LLR mapping depends on support energy and its source coupling. The manuscript derives no general empirical bound or complete post-Newtonian radiation law. `calculations/PROBE_METHOD.md` records the free-intercept slope extraction and the limits of background accounting.

## Final derivation audit

The current revision has 201 paired author CAS checks and an [equation-by-equation derivation map](calculations/DERIVATION_MAP.md), with machine-checked source/display links in the JSON companion. It includes the exact conditional pulsar orbit average and corrects the mixed held/relaxed LLR assignment. All 105 baseline files and 13 saved single-mouth trajectories are unchanged. No new evolution, commit, push or public deposit was performed. Standard analytic premises and constitutive hypotheses remain explicit; same-author CAS agreement is not formal review or physical establishment.
