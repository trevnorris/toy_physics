# Claim and evidence map

Baseline `bd6919ee92966206599d221072aef507c47db816`. Paper 5 Round 1: `REVISE`; Round 2: literal `SCOPED CLEAR`, zero blocking findings and zero physics errors. N1-R2/N2-R2 pre-lock fixes have separate post-fix verification; see reviews/ROUND2_DISPOSITION.md.

Paired suite: 157 rows (137 positive, 10 structural, 10 negative), 10 protocol controls and six c1 closed-form comparisons. Structural and evidence-only portions are separated in EQUATIONS.json; row counts do not certify a full numerical evolution.

## parent

A fixed classical covariant parent, supplied gravity and a low-energy EFT regime are assumptions. No microscopic G_ind, UV form factor, vacuum relaxation or draining-mouth attraction is derived.

Sources: [path_b_stage1_b1_methods.md](evidence/software/stage1_solver/reports/path_b_stage1_b1_methods.md), [path_b_stage3_b3_methods.md](evidence/software/stage1_solver/reports/path_b_stage3_b3_methods.md)

Verification limits: eq:eom: The full spacetime PDE and on-shell Noether proof remain B1 evidence; the new EL checks are radial reductions and Noether-off-shell is structural.

## bound

Saved bound primary neutral, charged and partial defects satisfy charge-constrained BVP and stress checks. Whole-branch numerical extrema are weaker than the refined reproduced subset; returned/fission-metastable states are not assigned blanket stability.

Sources: [path_b_stage1_b1.md](evidence/software/stage1_solver/reports/path_b_stage1_b1.md), [path_b_stage1_b1_methods.md](evidence/software/stage1_solver/reports/path_b_stage1_b1_methods.md), [path_b_stage1_b1_opus_review.md](evidence/software/stage1_solver/reports/path_b_stage1_b1_opus_review.md)

Verification limits: eq:firstlaw: The general Legendre derivative is checked; the integrated Gauss substitution remains B1 evidence, with Legendre-Gauss only structural.; eq:stress: The full covariant stress tensor and its on-shell divergence are B1 evidence; the mapped Derrick row checks only its integrated spatial trace.

## inertia

Total boost inertia includes the compensating material stress and exact Coulomb tail. EM-sector four-thirds inertia is not the total body mass; finite-kappa mass is not separately boosted.

Sources: [path_b_stage2_b2.md](evidence/software/stage1_solver/reports/path_b_stage2_b2.md), [path_b_stage2_b2_methods.md](evidence/software/stage1_solver/reports/path_b_stage2_b2_methods.md)

Verification limits: eq:boost: Tensor transformation is checked; integrated material stress cancellation is supplied to the structural Poincare row and supported by B1/B2 data.; eq:uniform: Coordinate rescalings are supplied in the structural rows; only the logarithmic surface exponent is a new derivative check. Full fixed-charge scaling derivations and probes remain B2 evidence.

## fall

Separate-boundary triple limits have ppm-scale central composition differences. Deterministic sensitivity envelopes extend to tens or hundreds of ppm; not statistical ppm accuracy or MICROSCOPE sensitivity.

Sources: [path_b_stage2_b2.md](evidence/software/stage1_solver/reports/path_b_stage2_b2.md), [path_b_stage2_b2_methods.md](evidence/software/stage1_solver/reports/path_b_stage2_b2_methods.md), [path_b_stage2_b2_opus_review_r3.md](evidence/software/stage1_solver/reports/path_b_stage2_b2_opus_review_r3.md)

Verification limits: See the named checks and their scope in EQUATIONS.json.

## live

Live 3D and axisymmetric evolution resolves finite-time persistence, Coulomb observables and magnetic signs. No asymptotic ell>=1 proof; distinguish total-energy and charge centroids, scalar overlap and partner-vector-potential preparation.

Sources: [path_b_stage3_b3.md](evidence/software/stage1_solver/reports/path_b_stage3_b3.md), [path_b_stage3_b3_methods.md](evidence/software/stage1_solver/reports/path_b_stage3_b3_methods.md), [path_b_stage3_b3_opus_review.md](evidence/software/stage1_solver/reports/path_b_stage3_b3_opus_review.md)

Verification limits: eq:ADM: New Legendre transforms check real-scalar and diagonal-spatial-metric Maxwell sectors; full complex/off-diagonal ADM expression remains B3 evidence.; eq:Gauss: Finite local shift-link Ward fixtures and cubic div-curl are checked; general nonlinear lattice conservation is B3 evidence.

## metric-response

Prescribed shift response and densitized TT work agree with the covariant equations within numerical resolution. Uniform curl is Coriolis/shift covariance, not self-sourced frame dragging; matched-flat work does not erase raw drift; no Love number.

Sources: [path_b_stage3_b3_methods.md](evidence/software/stage1_solver/reports/path_b_stage3_b3_methods.md), [path_b_stage3_b3_opus_review.md](evidence/software/stage1_solver/reports/path_b_stage3_b3_opus_review.md)

Verification limits: See the named checks and their scope in EQUATIONS.json.

## self-gravity

Fixed-charge nonlinear gravity shows binding and consistent ADM/Komar masses. Memory caps and solver stops are distinct; no physical turning point inferred solely from a stop.

Sources: [path_b_stage3_b3_methods.md](evidence/software/stage1_solver/reports/path_b_stage3_b3_methods.md), [path_b_stage3_b3_opus_review.md](evidence/software/stage1_solver/reports/path_b_stage3_b3_opus_review.md)

Verification limits: eq:tails: The two exterior RN tails are checked. The curved ADM first law requires equilibrium boundary variations and remains B2/B3 evidence-only; it is not verified by the exterior tail checks.

## optics

Saved exterior optical/orbital data and resolved metric orders agree with RN. Non-discriminating Einstein-Hilbert consistency; exclude spatial rho^-3 and higher fixed-endpoint fitted delay coefficients; retain five nonfinite orbit samples.

Sources: [path_b_stage3_b3_methods.md](evidence/software/stage1_solver/reports/path_b_stage3_b3_methods.md), [path_b_stage3_b3_opus_review.md](evidence/software/stage1_solver/reports/path_b_stage3_b3_opus_review.md)

Verification limits: eq:Shapiro: Structural diagnostics: Shapiro-endpoint-chain

## New finite-endpoint correction

Both CAS legs now derive the Binet first-order solution and differentiate the finite-endpoint roots in-engine, obtaining db/dm=2S-1/S. Direct c1 quadrature/closed-form comparisons supplement the derivation. The historical review remains immutable.
