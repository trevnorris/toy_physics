# Toy Superfluid Gravity

Research sandbox for a one-medium brane and draining-throat model, with conditional gravity, light and electromagnetic calculations and an open physical realization.

> **Where is the work right now?** See [`STATUS.md`](STATUS.md) — the single front door to current state, the next step, and a map of which doc holds what.

> **Current physical target map:** [Throat model force targets and candidate mechanisms](docs/throat_model_force_targets.md). Start here for the full gravity, light and charge/magnetism picture and the next brainstorming discussion. The [recovery evidence audit](docs/model_recovery_evidence_audit.md) preserves the detailed result inventory.

> **Older model documents:** Superseded overviews and plans are in [`docs/old/`](docs/old/README.md). They are historical references, not the current model or work instructions.

## Repository Layout

### `research/`
Each published paper lives in its own folder with subdirectories for the paper source, Mathematica derivations, Python scripts, and notes (where applicable):

```
research/<paper_name>/
  paper/        .tex and .pdf
  mathematica/  .wl derivation scripts
  scripts/      Python verification / simulation scripts
  notes/        working notes (when present)
```

Papers currently in `research/`:
- `1pn_orbital_dynamics` — Paper 1: Newtonian and 1PN orbital dynamics
- `1pn_optics` — Paper 2: 1PN light propagation, lensing, Shapiro delay
- `1pn_spin_and_nbody` — Paper 3: Spin precession, Lense-Thirring, EIH N-body
- `em_fields` — Paper 4: Emergent electromagnetism from superfluid vacuum
- `brane_bulk_ontology` — Paper 5: Brane-bulk throat ontology
- `1pn_hybrid` — Paper 6: Unified scalar/vector/optical 1PN model
- `4d` — 4D bulk superfluid construction
- `4d_1pn_bridge` — Bridge from 4D bulk to 1PN observables
- `4d_1pn_full` — Full 4D 1PN derivation
- `4d_2pn` — 2PN extensions
- `4d_2_5pn` — Conditional 2.5PN dissipative sector
- `4d_3pn` — Full conservative 3PN sector
- `4d_4pn` — Conditional full conservative 4PN sector
- `4d_em_fields` — 4D electromagnetic sector
- `4d_plasma` — Plasma dynamics in the 4D model
- `pde` — Moving-throat PDE paper: geometry lift, reduced wall-support-gauge dynamics, quadrupole response (draft)
- `pde_ledger` — Moving-throat PDE derivation companion archive ledger
- `research_proposal` — Far-field-first research proposal for the one-medium brane--bulk model (draft)

### Work in progress (not yet published)
Files for ongoing work that doesn't have a paper yet remain in the original directories:
- `mathematica/` — `moving_throat/`, `inner_throat/`
- `scripts/` — `moving_throat/`, `inner_throat/`, `4pn/`, and loose audit scripts for 3pn, lepton, atom work
- `notes/` — `moving_throat/`, `inner_throat/`, `4pn/`, and various top-level working notes
- `notes/summaries/` — Per-paper summaries (kept together for easy batch upload)

### `superfluid_lib/`
WIP physics engine (scalar Poisson + wave solvers, particle dynamics, 1PN orbit integrator); uses CuPy if available, otherwise NumPy.
- `core.py` — Unit scaling helper and grid classes (3D FFT-ready; 4D stub)
- `solvers.py` — Spectral Poisson solver and scalar wave equation solver with CFL guard
- `dynamics.py` — Particle ensemble, force accumulator, leapfrog stepper
- `pn_orbit.py` — Fast two-body 1PN toy integrator with scalar 1/r^3 correction

### `experiments/`
Python experiments that exercise the engine:
- `verify_radial_law.py` — Fits inverse-square slope from a Gaussian source
- `verify_mercury_calibrated.py` — Mercury perihelion: Newtonian vs scalar-only vs full 1PN

Both use CuPy on GPU if installed; otherwise CPU.

## Python Environment
- Core deps: `numpy`, `scipy`, `matplotlib`
- Optional GPU accel: `cupy` (falls back to NumPy when unavailable)
- Python 3.9+

## Mathematica Notes
The `.wl` files in each `research/<paper>/mathematica/` directory are runnable scripts. Each file's output is stored as a final comment block within the file itself, so you can inspect results without re-running.

## Singular Notes

The S15 Singular build is currently **unfinished**. Its
[run record](research/pde_ledger_v3/directives/_measurements/S15_separation_departure_singular_run_record.md)
reports trials stopped on the user's 2026-11-10 instruction; no full-run
transcript or accepted Singular result is available.

Singular 4.4.1 is installed locally at
`/var/projects/_tools/singular/bin/Singular`; its libraries are in
`/var/projects/_tools/singular/share/singular/LIB/`. The independent S15 item-4
engine is `research/pde_ledger_v3/singular/S15_separation_departure_item4.py`.
Python 3 with SymPy constructs the exact objects. Singular computes the
conditions using `differential_module.sing`, with no imported S15 engine results.
The construction and special-function conventions are described in
[`singular/CONSTRUCTION.md`](research/pde_ledger_v3/singular/CONSTRUCTION.md).

Choose fresh guard-log and engine-work directories in the locations authorized
by the S15 Singular directive, assigning their absolute names to
`GUARD_LOG_DIRECTORY` and `ENGINE_WORK_DIRECTORY`. With no other guarded job
running, set `MEMORY_GIB` to the largest whole-GiB cap admitted by the guard:

```bash
python3 scripts/s11c_guarded_run.py --pool s15-singular \
  --memory-gib "$MEMORY_GIB" --log-directory "$GUARD_LOG_DIRECTORY" -- \
  python3 -B research/pde_ledger_v3/singular/S15_separation_departure_item4.py \
  --work-directory "$ENGINE_WORK_DIRECTORY" --object-index "$OBJECT_INDEX"
```

`OBJECT_INDEX` is the zero-based index in the engine's emitted inventory. Repeat
`--object-index` to select several objects; omitting it selects the whole
inventory. The accepted resume note requires representative trials before the
full run, followed by one guarded attempt per object across the available
cores. Overlapping caps are sized from measured trial peaks. A shared-cap
out-of-memory attempt must be repeated alone at the largest admitted cap.

No time limit is imposed. Keep the guard launcher in a detached supervisor that
waits for the guard to finish, even if the initiating terminal or assistant turn
ends. If a trial is stopped on permitted computed evidence, stop the service
while its launcher is alive. Retain each attempt's guard logs and generated
inputs. Assemble the full run's object transcripts, with complete outcome
accounting, at `research/pde_ledger_v3/singular/out/S15_separation_departure_item4.out`.
The run record and manifest are in `research/pde_ledger_v3/directives/_measurements/`
under the `S15_separation_departure_singular_run_` prefix. Do not commit the
transcript.

## Large derivation transcripts (`.out` files)

The full stdout transcripts of the `pde_ledger_v3` CAS audit runs
(`research/pde_ledger_v3/scripts/out/*.out` and `research/pde_ledger_v3/mathematica/out/*.out`, ~370 MB total) are
**not stored in Git** — one exceeds GitHub's 100 MB per-file limit. They are versioned with
[git-annex](https://git-annex.branchable.com/) via [DataLad](https://www.datalad.org/) and hosted on **GIN**:
<https://gin.g-node.org/trevnorris/toy_physics>. They can be regenerated by re-running the audit scripts, but that
takes hours, so they are provided ready-made.

In a plain `git clone` from GitHub these files appear as small symlinks (annex pointers) with **no content**. To
fetch the real transcripts you need `datalad` + `git-annex` installed (`pip install datalad`, or on Debian/Ubuntu
the NeuroDebian `datalad` + `git-annex-standalone` packages).

**Easiest — clone from GIN (content-ready):**
```bash
datalad clone https://gin.g-node.org/trevnorris/toy_physics
cd toy_physics
datalad get research/pde_ledger_v3/scripts/out/S11c_b_brane_operator_sympy_audit.out   # one file
datalad get research/pde_ledger_v3                                                       # or a whole subtree
```

**If you already cloned from GitHub**, add GIN as the content source, then fetch:
```bash
git remote add gin https://gin.g-node.org/trevnorris/toy_physics
git fetch gin
datalad get <path/to/file.out>
```

`datalad drop <path>` frees the local copy again (the content stays on GIN). Everything else in the repository —
paper sources, scripts, `*_exports.py`, notes — is ordinary Git and needs none of this.

Long-running S11c calculations keep their logs, intermediate objects, source
snapshots and resumable worker caches in **`_scratch/s11c/` inside this
repository**, not in `/tmp`. This local working directory is intentionally
Git-ignored; validated transcripts are published to `scripts/out/` through
DataLad/git-annex, and code, reports and checkpoint inventories go into Git.
Do not delete the working runs while their checkpoints or later calculations
depend on them. New run directories must use the repository path directly.

Historical frozen manifests retain absolute `/tmp` names. The migrated data
lives in the repository; those old names are compatibility symlinks only. If
a restart clears the links, restore them from the committed migration map:

```bash
python research/pde_ledger_v3/_measurements/S11c_storage_paths.py --restore
```

The helper refuses to overwrite conflicting files or links. The migration
checkpoint records the durable paths and the file-hash verification inventory.

## Long-running scripts

Run scripts silently by default. Do not spend model turns repeatedly checking
healthy jobs or sending routine progress updates. Keep logs and checkpoints in
the repository, and use a lightweight local completion/error watcher when the
assistant needs to resume afterward. Completion wakes the assistant to validate
and continue; investigate or notify the user when an issue is detected. Provide
status when the user asks. Do not create recurring model-polling automations
unless explicitly requested.

`scripts/codex_job_watch.py` waits on an owned supervisor process and uses
`codex queue` to notify the existing session. It makes no model calls while
waiting. Give each watcher its own durable directory and a continuation message
file. Use `--error-log` only when nonempty content actually means an issue.

## Papers List

All papers are archived on Zenodo under author Norris, T. (2026). Within each section, papers are listed in reading order (foundations first, extensions later).

### Derivation archive

- *Moving-Throat PDE Derivation Companion Archive Ledger.* [10.5281/zenodo.19699523](https://doi.org/10.5281/zenodo.19699523)

### Unified 4D Toy Model series

- *4D Toy Model — Action, Projections, and Controlled Brane Limits.* [10.5281/zenodo.19449589](https://doi.org/10.5281/zenodo.19449589)
- *Deriving Key Post-Newtonian Coefficients from the Unified 4D Toy Model.* [10.5281/zenodo.19449653](https://doi.org/10.5281/zenodo.19449653)
- *Maxwell from the Unified 4D Toy Model: Localized 5D Gauge Dynamics, Brane Reduction, and KK Corrections.* [10.5281/zenodo.19449834](https://doi.org/10.5281/zenodo.19449834)
- *Plasma Dynamics from the Unified 4D Toy Model: A 4+1D Alternative to MHD with a Controlled MHD Limit and 4D Interaction Corrections.* [10.5281/zenodo.19449935](https://doi.org/10.5281/zenodo.19449935)
- *A Controlled Derivation of the Full First Post-Newtonian Sector from the Unified 4D Toy Model.* [10.5281/zenodo.19450102](https://doi.org/10.5281/zenodo.19450102)
- *A Controlled Derivation of the Full Conservative Second Post-Newtonian Sector from the Unified 4D Toy Model.* [10.5281/zenodo.19450284](https://doi.org/10.5281/zenodo.19450284)
- *A Conditional Derivation of the Point-Particle 2.5PN Sector from the Unified 4D Toy Model.* [10.5281/zenodo.19492270](https://doi.org/10.5281/zenodo.19492270)
- *A Full Conservative Derivation of the Two-Body 3PN Sector from the Unified 4D Toy Model.* [10.5281/zenodo.19501724](https://doi.org/10.5281/zenodo.19501724)
- *A Conditional Full Conservative Derivation of the Two-Body 4PN Sector from the Unified 4D Toy Model.* [10.5281/zenodo.19561056](https://doi.org/10.5281/zenodo.19561056)

### Superfluid Defect Toy Model series

- *Newtonian and 1PN Orbital Dynamics from a Superfluid Defect Toy Model.* [10.5281/zenodo.19449058](https://doi.org/10.5281/zenodo.19449058)
- *Gravitational Optics and Soliton Geodesics in a Superfluid Defect Toy Model.* [10.5281/zenodo.19449182](https://doi.org/10.5281/zenodo.19449182)
- *Spin, Vorticity, and N-Body Dynamics in a Superfluid Defect Toy Model.* [10.5281/zenodo.19449261](https://doi.org/10.5281/zenodo.19449261)
- *Electromagnetic Fields and Charged Defects in a Superfluid Defect Toy Model.* [10.5281/zenodo.19449355](https://doi.org/10.5281/zenodo.19449355)
- *Brane-Bulk Throat Ontology for a Superfluid Defect Toy Universe.* [10.5281/zenodo.19449422](https://doi.org/10.5281/zenodo.19449422)
- *Hybrid 1PN Dynamics and the Acoustic Horizon in a Superfluid Defect Toy Model.* [10.5281/zenodo.19449512](https://doi.org/10.5281/zenodo.19449512)
