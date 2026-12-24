# Instructions for Codex in this repository

Written by Claude (orchestrator) for the 2026-10 cleanup. These replace the earlier S11c-era instructions; those
are kept in the tag `archive/pre-cleanup-2026-10-04`. `CLAUDE.md` governs the research method. This file governs
how you work in the repository.

## Scope and stopping

- Do the task the user gives you, under the directive it names, and nothing else. Before starting, write down the
  deliverable in one sentence. When it is done, or a stop condition in the directive is hit, stop and report.
- If the work turns into prerequisites for prerequisites, stop and report:
  - a second method failure;
  - a new sub-problem the directive did not name;
  - a repair to a repair.

  Say what blocks the deliverable and what the options are. ⛔ Do not open a new line of work without the user's
  go-ahead. Four weeks of S11c work produced 1,200 commits and no answer this way.
- Questions that the plan assigns to a later step (`research/pde_ledger_v3/V3_STEP_PLAN.md`) go to that step. Do
  not answer them inside the current one.

## Project research priority

At natural research milestones, ask whether a new result supplies an independent input or a decisive test for
Newtonian (0PN) / 1PN 3+1D $1/r^2$ free fall and cross-sector (gravity + EM + chiral matter) coexistence of two
conserved brane-trapped excitations on the warped slab (updating the earlier hydrodynamic "draining mouths"
terminology retired on 24 December 2026). The user considers a derivation from the model worth a paper.
Flag a concrete connection when one appears, and keep working in the agreed sector when the gravity input is still open.

### Standing direction for the common-medium research

**Current full-model direction, 26 November 2026:** start with
[Throat model force targets and candidate mechanisms](docs/throat_model_force_targets.md).
The user wants the gravity, light and charge/magnetism requirements considered together to guide physical
brainstorming about the same medium. The 0PN roadmap remains a sector calculation plan, not a prerequisite
for discussing the other sectors. The current next phase is iteration with the user and another AI on this
map. Preserve paused runs; a candidate in the map does not by itself authorize launching its calculation.

The user authorizes Codex to pursue the [joint requirements](research/pde_ledger_v3/SUBSTRATE_REQUIREMENTS.md#joint-requirements-for-one-brane-and-bulk-medium) for light, 0PN gravity, electric charge, magnetism and gravitomagnetism. The aim is to find which physically plausible laws can coexist in one medium and what each would predict.

The observable forces are behaviors we want to explain. Use what we know about them to constrain lower-level laws for the same material in its brane and bulk states. When the written equations allow several different outcomes, identify the material property or local interaction that could distinguish them. State each new law as a hypothesis, give an independent way to test it, and derive what an observer would measure. Assigning a defect or brane-trapped excitation the desired charge or acceleration as input leaves its origin open. [Project memory](memory/topics/foundations.md#how-we-use-the-force-requirements)

1. Start from the existing results. State the assumption you are adding, why the medium might behave that way, and an outcome that would rule it out. You may introduce a material law, coupling or parameter. Identify what would fix each new parameter independently.
2. Run a test that distinguishes the hypothesis from a plausible alternative. Use the same parameters across the preparations being compared. Check the prediction against the other sectors' requirements, and record which conclusions depend on the new assumption.
3. Send a potentially useful result to a fresh, independent agent for review. Address substantive objections, then use the evidence to decide what to keep, revise or rule out. A negative result should say which possibility it eliminates and under what conditions.
4. Continue to the next discriminating test within this research scope without waiting for a routine “go.” Update the user when a finding changes the direction or a decision needs their input. At a stopping point, leave the result, its review status and the next calculation in the research record.

After compaction, resume from the [current research entry in STATUS.md](STATUS.md#common-medium-research). Keep that entry pointed at the latest result and open test.

## Git hygiene

- **Commit durable artifacts only:** specs, directives, scripts that produce reported results, result reports,
  review reports, step records, and outputs that a record relies on. Use one commit per meaningful unit of work,
  with a message that says what changed.
- ⛔ **Do not commit process records.** That means launch, admission, readiness, receipt, hook, guard, resume,
  journal or checkpoint files, resource samples, "record that X started" notes, and per-attempt review prompts.
  Run state lives under `_scratch/`, which is ignored. Move a run output into the tree only when a record cites it.
- ⛔ Never `git add -f`. A file that `.gitignore` excludes stays untracked.
- ⛔ Never edit `.gitattributes` or `.gitignore` unless the user asks. The annex policy there is the user's.
- ⛔ Never stage or commit an engine transcript (`research/pde_ledger_v3/*/out/*.out`). Transcripts are regenerable and stay on local disk; a run's committed record is its run manifest (see CLAUDE.md, Repository infrastructure). ⛔ Never annex a `*_exports.py`.
- ⛔ Never push, force-push, or move or delete tags. The user or Claude pushes after review.

## Reviews

- By default, Claude runs the reviews at the directive's STOP points. Do not launch, wait for or record review
  rounds yourself unless the user's current instruction asks you to.
- A review verdict is quoted literally, with its scope. "Scoped clear" is not "cleared", and "unresolved" is not a
  result.

## Running computations

- Run CAS and numerical jobs through `scripts/s11c_guarded_run.py`: per-job memory cap, zero swap.
  After the 2026-09-20 host freeze (cause unconfirmed), ⛔ never fall back to an unguarded launch.
- **No time limits** (user, 2026-09-30). Add no wall-clock, CPU-time or inactivity deadline unless the user asks
  for one for a specific run.
- The machine is dedicated to this work; use all of it (user, 2026-10-15). There is no host-memory reserve. Pooled
  jobs (`--pool`) share one machine-wide registry for the real user ID across every checkout, matching the scope of
  `systemctl --user`. Its path uses that user's account-database home, independent of `$HOME`.
  Each takes one logical CPU and keeps its own
  hard cap (`--memory-gib`, 1 GiB up to `MemTotal` rounded down to whole GiB). All available logical CPUs are used,
  choosing an idle physical core whenever one exists, then sibling threads. A job is admitted when the registry is
  clean, a CPU and job slot are free, the reserved caps plus its own fit within that budget, and both memory checks
  pass: `MemAvailable` immediately before the first live-unit walk and immediately after the second must each cover
  its cap plus the unused reserved caps in that paired walk. Only unreclaimable live usage is credited; file LRU
  and reclaimable slab are excluded. Every observed sample is validated against its reservation before crediting
  usage; raw accounting is never overwritten. A free and reallocation entirely between the walks cannot improve
  either comparison. These are not atomic snapshots: memory can change between each `MemAvailable` read and any
  cgroup read in its paired walk, between `memory.current` and `memory.stat` within a sample, or after the final read
  before reservation and workload start. These intervals have no fixed time bound; changes by units or other
  processes within them can still invalidate the observed headroom. Either failed comparison refuses admission.
  A live unit with a dead launcher remains accounted and verified; once inactive, its dead owner's reservation
  blocks admission until explicitly reconciled. Install the shared guard in every checkout only with launches
  stopped, no live guarded unit, and no launch in flight or queued; keep launches stopped through installation and
  confirmation that every old per-checkout registry is empty. A legacy (non-pooled) launch holds the
  machine-wide admission lock for its whole run: a pooled launch from another checkout waits until it ends, and one
  from the same checkout is refused.
- At most two Wolfram kernels at once (two licence seats). No automatic retries, and no replaying completed jobs.
- Don't poll the model while waiting.

## Reporting

### Choosing sources for physics answers

- Start with the latest accepted result for the specific question and model. Use STATUS and the
  sector ledger to find it, then check the cited report, saved measurements and the code revision
  that produced them. A newer commit in another sector does not supersede that result.
- For claims about the production solver, use the accepted state's pinned solver and driver.
  Identify any result from a standalone test by its preparation and assumptions. Distinguish
  what was imposed, what was measured or derived, and what remains open in the production model.
- If sources appear to disagree, name both claims and their models or revisions. Explain whether
  a later result supersedes an earlier one, the tests used different assumptions, or the conflict
  remains unresolved. Cite the local evidence for that judgment. Use older plans and prior-art
  notes as historical context or when the question asks what was proposed.

At each stop, write a short report (at most one page) covering:
- what was done;
- the commit IDs;
- the files to read;
- open questions.

Quote numbers exactly and keep their qualifications. No process narrative.
