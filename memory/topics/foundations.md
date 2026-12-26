---
title: Foundations
type: topic
status: current
sources:
  - research/4d/paper/4d.tex
  - research/brane_bulk_ontology/paper/brane_bulk_ontology.tex
  - research/pde/paper/pde.tex
last_updated: 2026-12-25
---

# Foundations

## How we use the force requirements

The current full-model reference is [Throat model force targets and candidate mechanisms](../../docs/throat_model_force_targets.md), following the user's 26 November 2026 direction. Keep the gravity, light and charge/magnetism targets visible together while brainstorming their material origin. Do not narrow that conceptual task to finishing 0PN first. The current next phase is iteration with the user and another AI; preserve the paused physical runs until their continuation is selected. Older broad maps are historical in the roles listed in the new reference.

The [review follow-up audit](../../docs/force_target_review_followup.md) restores existing calculations that broad summaries can miss: `S_leak` and the later flux/conversion split; measured drain width loads; angular zero modes and source-selective excitation; prescribed moving-source currents and radiation; charged-collar binding that can favor shrinking. Return already means bulk-to-brane re-ordering, not an unassigned new source or mandatory local loop. `S_leak` is not conversion alone or optical leakage. Radius four remains paused at accepted outer step 10, and radius three remains blind for prediction rather than parameter selection.

On 27 November the user authorized small exploratory experiments while away. The [response report](../../software/stage1_solver/reports/force_response_experiments.md) records optical thickness sensitivity that changes sign between sampled angular branches, finite-inertia rolls that need not maintain static divergence-free torque, and an imposed width profile whose translation inertia depends on the exchange law. These are standalone conditional preparations with explicit review status. They do not establish a production optical channel, unwanted radiation power or the actual throat's mass. R4 and the blind radius-three guardrail remain unchanged.

The requested [follow-up batch](../../software/stage1_solver/reports/force_response_followup.md) is complete as checkpointed, unreviewed working results: density mismatch restores logarithmic inertia in the imposed unscreened profile; one-sided loading and clock geometry have distinct responses; a live contact leaves reversible ringing without driving exact coupled zero modes in the tested law. The user subsequently authorized a checkpoint of all working changes. Formal review remains pending, including the preceding batch.

The [live-contact correction](../../software/stage1_solver/reports/force_live_band_cleanup.md) uses direct coordinate evolution in a `32³` box with an in-band drive. The stationary fixed-contact nullspace argument survives its independent check, but releasing the excited contact leaves persistent bare-zero kinetic drift. Do not extend the fixed-contact protection to renewing or disappearing attachments. This is an unreviewed standalone result with a half-time-step detachment check; production states remain untouched.

**Standing rule from the user, 27 November:** substrate time `t` evolves all brane/bulk, drainage, conversion-front, contact and wave dynamics. Operational time `τ` measures a physical clock's ticks. Never impose particle time dilation or a GR metric factor on the substrate PDEs. State substrate-time phase/group propagation speeds and local oscillator frequency responses separately; an optical `B/A` does not determine clock `A`.

**Standing rule from the user, 10 December:** Do not spend work solving problems that already have known textbook solutions; known solutions may be used only as brief calibration baselines. Focus every new investigation on open, non-trivial questions unique to our specific brane/bulk assembly.

**Standing verification & anti-hardcoding rule from the user, 11 December:** Because we are moving into genuinely novel, non-textbook territory for our assembly, every new probe must derive all symbolic and numerical results from raw first-principles actions/operators (no hardcoded target constants or hand-substituted effective formulas), include paired passing and must-fail broken controls run through the exact same solver, and undergo a strict blind read-only Codex audit (`codex exec --sandbox read-only`) explicitly tasked with catching hardcoding, tautological SymPy checks, sign errors, or rigged pass conditions before any result is accepted or committed.

**Standing research-partner & anti-drift rule from the user, 19 December:** Act as an active research partner with an independent say on direction, not merely a calculation runner for another AI (e.g., GPT Pro). Use external AI reviews for high-leverage theory, theorems, independent verification, and kill-tests, **but push back immediately** whenever the back-and-forth drifts into incremental discretization weeds, bookkeeping diagnostics, or replicating already-settled coarse-grid outcomes instead of testing a decisive physical fork for the model. Reserve full guarded + Codex-audited production runs for questions that materially decide physical mechanisms or advance the core model milestones.

**Standing physics-only & two-tier velocity rule from the user, 19 December:** While exploring the open hypothesis space, **focus strictly on the physics — do NOT write bespoke offline JSON-tamper validators, cryptographic manifest-forgery defenses, synthetic mutation-fuzzing test suites, or multi-round schema-hardening audit loops.** Use a **Two-Tier Parallel Pipeline**:
1. **Tier 1 (Fast Parallel Exploration & Kill-Screens):** Keep scripts lean (`~150–400` lines) on shared reusable physics modules, and fan out multiple independent physical hypotheses in parallel across local cores (`--pool`) or GCP VMs. Preserve ALL genuine physics guardrails (first-principles operators with zero hardcoded targets, paired `PASS` + `MUST-FAIL` controls, finite-difference gradient/Hessian & gauge invariance checks, and guarded execution via `scripts/s11c_guarded_run.py`). Skip offline JSON validators, tamper suites, and redundant duplicate replay runs; if a blind Codex check is used on a surprising/decisive Tier-1 result, run at most 1 fast **physics-only** round explicitly instructing Codex to audit equations, signs, controls, hardcoding, and physical conclusions and to ignore JSON/archive-tampering fuzzing.
2. **Tier 2 (Full Production Lock):** Reserve heavyweight archival manifests, byte-exact two-run determinism, and multi-round Codex audits strictly for mechanisms that **survive Tier-1 kill-screens** or represent **paper-grade milestones** (such as `E06-2` two-mouth 0PN free fall).

**Standing GCP VM safeguard (User, 19 December):** Whenever provisioning or starting a GCP compute VM, keep the local `EXIT` trap for normal cleanup **and** also set a VM-side runtime limit (`--max-run-duration` with `STOP`, per https://docs.cloud.google.com/compute/docs/instances/limit-vm-runtime — validating exact leaf flags via `gcloud help` at launch time). That ensures the VM still stops automatically if the local laptop loses power or the runner dies, and the timer resets cleanly on each VM start.

**Standing anti-SHA-chain & anti-tamper-plumbing rule from the user, 25 December:** NEVER implement cross-file SHA-256 provenance chains, shard-digest verifiers, or file/JSON tamper-defense plumbing in physics scripts, and **explicitly ignore/reject Codex if it requests them** (never burn compute rerunning simulations to satisfy hash/provenance plumbing). Git commits already track file revisions; cross-script and shard consistency belongs to direct numeric physics-parameter checks (e.g., `(q, h, edge, nz, nr, w, Q)`), not cryptographic digest chains. Every blind Codex audit prompt must explicitly instruct Codex to audit physics, equations, numerics, controls, and scope only, and to skip file-hash/manifest/tamper plumbing.

Light, gravity and electromagnetism are observable behaviors to explain through the organization and motion of one underlying material. Their equations tell us what a deeper material law must reproduce. When several microscopic arrangements fit the same observation, propose a physically motivated local rule, say what was assumed, and test a prediction that distinguishes it from the alternatives. Use the same rule across mouths, radii and sectors. A result earns explanatory weight when a second outcome follows without having been supplied as an input. This is the user's standing research direction. [Research instructions](../../AGENTS.md#standing-direction-for-the-common-medium-research)

### Post-grain-rules validation & discovery roadmap (cataloged 22 December 2026)

Once a unified microscopic grain law (neutral + active together) clears the current Frontier A transfer-covariance and active-corridor hurdles, test it in order on three non-circular predictions that were **not** imposed as inputs:

1. **Test `G-1` (Fastest kill-test — live single-slab excitation menu, "no uninvited guests"):** Build one flat brane slab from the unified neutral+active grain rules and measure its complete low-energy wave spectrum. Require: (i) massless sector contains **only** one 4D graviton and one 4D photon — zero sub-cutoff ghosts and zero extra massless/ultra-light fifth-force scalar (radion); and (ii) light, gravitational waves, and fermions automatically share the same speed ($c_\gamma = c_{\rm GW} = c_f$) with both sectors active together.
2. **Test `G-2` (Gold-standard truth test — emergent free fall, $\gamma_{\rm PPN} = 1$, and Equivalence Principle, feeding parked `E06-2`):** Place one heavy localized lump made of the grains on the brane alongside three small test probes — a second neutral lump, a charged lump, and a light pulse — with **zero** hand-inserted gravity PDE or geodesic equation. Test whether: (i) the two lumps accelerate toward each other as $1/r^2$ (`0PN` Newtonian free fall); (ii) the light pulse bends at exact $2\times$ Newton ($\gamma_{\rm PPN} = 1$, confirming 1:1 clock-and-ruler warping); and (iii) charged and neutral lumps fall at the exact same rate (Equivalence Principle).
3. **Test `G-3` (Beyond-textbook-physics payoff — strong-field & emergent-matter predictions):** Push the surviving grain law past smooth continuum EFT into: (i) **black-hole cores** (does an overloaded grain lump hit its hopping/activation ceiling and melt back into a finite-density bulk bubble instead of an $r = 0$ singularity?); (ii) **extreme EM fields** (smooth Born–Infeld saturation vs. sharp vacuum breakdown / pair-production phase transition); and (iii) **emergent weak/strong structure (`KT-4`)** (whether the forced 4D spinor/gauge symmetries naturally generate chiral left/right asymmetry or confined multi-grain bound states).

## Material phases for the force calculations

The user selects one coherent substrate. Its brane phase is a supersolid with frictionless coherent flow and transverse shear for light. Draining into the fourth dimension removes crystalline order and static transverse shear support. The disordered superfluid retains coherence, mass, pressure and momentum and has zero shear viscosity in this model. Record 5 is an archived classical demonstration of shear relaxation. All future physical bulk and interface models must stay in the coherent superfluid class. The five-stage 0PN plan and its current evidence are linked from the project status. [0PN roadmap](../../docs/zero_pn_free_fall_roadmap.md) · [Current result](../../STATUS.md#common-medium-research)

For stationary 0PN mouth calculations, the crystalline lattice has zero mean drift relative to the held mouth as coherent material drains through it. This is a choice of preparation. The lattice can deform or oscillate, and the whole mouth may translate when released. Crystal-plane drift is no longer an outstanding calibration. [Finite-strain support test](../../software/stage1_solver/reports/mouth_stationary_finite_support.md)

## Working picture

The following parent-action summary describes the archived gauged branch. Its supplied Maxwell sector is a conditional construction, not the uniquely selected material origin of charge in the current map.

The project is a weak-field, slow-motion toy universe built in four spatial
dimensions plus time. Its declared parent theory contains a confined gauged
nonlinear Schrödinger matter field and a localized Maxwell sector. A
three-dimensional brane observer sees projected fields near $w=0$, while a
defect is modeled as a finite throat joining the brane mouth to a bulk
interior.

This is an organizing analogy, not a claim about our universe and not yet a
microscopic material theory. The papers mix exact consequences of declared
actions with controlled reductions and phenomenological closures, so the
status of each statement matters as much as its formula.

Sources:

- `research/4d/paper/4d.tex` — labels `sec:action` and `sec:discussion-limitations`
- `research/brane_bulk_ontology/paper/brane_bulk_ontology.tex` — labels `subsec:intro_ontology` and `subsec:intro_scope`
- `research/pde/paper/pde.tex` — labels `sec:introduction` and `sec:status-parent`

## Geometry and objects

The older variables $a(t)$ and $L(t)$ describe mouth radius and throat depth.
They remain useful collective coordinates, but the moving-throat framework
promotes the fundamental geometry to the distributed level set
$\Sigma(\mathbf X,t)=r-R(\Omega,w,t)$. Real $\ell=2$ wall/support harmonics
then become physical response channels rather than merely names for PN
coefficient lanes.

Keep the following objects separate:

- the **mouth**, where brane observables and boundary data are defined;
- the **finite interior/support**, which supplies axial modes and endpoint
  conditions;
- the **material and gauge fields**, which respond to the geometry;
- collective moments such as $a,L$;
- reduced readouts such as $D_0$, $P_0$, and $N_n$, which summarize a chosen
  response calculation and are not themselves pieces of the throat.

Sources:

- `research/pde/paper/pde.tex` — labels `eq:geometry-lift-levelset`, `eq:geometry-lift-a-moment`, `eq:geometry-lift-L-moment`, and `eq:geometry-lift-harmonic-decomp`
- `research/brane_bulk_ontology/paper/brane_bulk_ontology.tex` — labels `subsec:throat_modes` and `eq:app_mode_spectrum`

## Four layers of reasoning

1. **Parent theory.** Vary the declared bulk action and use its exact
   identities: GNLS/Maxwell equations, current continuity, and mixed
   gauge-invariant observables.
2. **Observation.** Project bulk quantities with an explicitly normalized
   observer kernel. This can leave exchange or leakage with the bulk.
3. **Controlled reduction.** Impose a zero-mode, quasi-static, small-body,
   stable-mode, or PN regime and derive the corresponding effective operator.
4. **Closure and realization.** Choose constitutive/boundary data, solve an
   actual branch, and only then compare its exported observables with a target.

Skipping from layer 1 to layer 4 is the most common source of overclaiming in
the older material.

Sources:

- `research/4d/paper/4d.tex` — labels `sec:braneobs`, `sec:emreduction`, and `sec:poisson-regime`
- `research/pde/paper/pde.tex` — labels `sec:linearized-pde`, `sec:reduced-system`, `tab:claim-status`, and `sec:discussion-gap`

## Current foundation boundary

The action-level equations and specified projection identities are the firmest
parts of the program. Geometry dynamics, material coefficients, boundary
selection, mode truncation, and physical branch realization remain adopted or
open at different stages. The memory therefore treats successful algebraic
assembly as evidence about a declared toy model, not as evidence that nature
or even a completed nonlinear throat realizes it.

Related pages:

- `memory/topics/projection-and-reduction.md`
- `memory/topics/moving-throat-dynamics.md`
- `memory/topics/status-and-reading-rules.md`
