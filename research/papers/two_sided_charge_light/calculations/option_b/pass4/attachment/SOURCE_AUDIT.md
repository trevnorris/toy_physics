# Source and state availability audit

The frozen Stage 1 writer serializes `config`, `source_sha256` and scalar `rows`. It does not serialize coordinate/velocity arrays or a checkpoint. The recovered A record contains its original source snapshot and scalar stdout rows, not the in-memory arrays. The remaining/refined JSONs likewise contain aggregate `E_zero`, displacement norm, sector energies, work and torque-divergence norm, but no `x`, `v`, Fourier coefficients or separate null components. The named historical charge-light runtime directories contain logs and receipts, not numerical state files. The report's phrase “actual saved coordinates and velocities” refers to the diagnostic's live state; it is not evidence that those arrays were persisted.

Consequently the exact Stage 2 split cannot be obtained as a saved-state reduction from these files. Pass 4 expressly authorizes three instrumented diagnostic evolutions with the original preparations. They are additional post-baseline numerical controls, not a validation replay of the frozen run. The previous results, sources, configurations and review disposition remain unchanged.

Read-only audit inputs:

- `evidence/software/stage1_solver/tools/charge_light_stage1_lattice.py`, especially its scalar writer and sample row;
- `evidence/software/stage1_solver/tools/charge_light_stage2_monopole.py`, especially the `realv`/`corner`/`harmonic`/`long` diagnostic;
- `evidence/research/pde_ledger_v3/_measurements/charge_light_stage1_checks.json`: `recovered_A_source_snapshot`, `recovered_A_raw_rows`, and the `recovered_A` reduction row;
- the primary/remaining/refined configuration and result paths explicitly declared in the three new configurations;
- frozen Stage 1 methods §2, including the open-contact reactive-motion and initial-A NumPy exception qualifications.

The historical A run took 32.052320094779134 s, the four-case remaining run 124.4747129669413 s, and the two-case refined run 98.02204669918865 s. These are recorded historical durations, not deadlines or promises. A's recorded peak memory was 487948288 bytes; the new reconstructions add several arrays of the same grid size. The requested 8 GiB cap is retained. Actual new execution receipts must establish duration, peak memory and completion separately.

## Read-only κ and scalar-source caveat

Frozen `charge_light_stage1_em.py:63–66` defines `source = −∂L*/∂Δφ`, `weight = source(u)/source(0)` and `κ = c² ∂²_u weight|u=0`, with `L* = −2√(Acoef K) Δφ √(1−u²/c²)`. Thus `weight = 1 + κu²/(2c²) + O(u⁴/c⁴)`. The value κ=−1 concerns the velocity-dependent intake of charged and neutral supports. It does **not** mean those supports have zero static gravitational response.

Paper 1's read-only manuscript gives the same definition `δq/q₀ = κ K_kin/(Mc²)`, with `K_kin = Mu²/2`, and explicitly qualifies internal-kinetic composition sensitivity by the missing source law for balancing stresses. Its kinetic anomaly is `(κ−1) ΔK_int/(Mc²)` when those support assumptions apply. The separate leading interbody electric-binding defect follows from `U_E=q₁q₂/(4πεd)` having no drain-radius dependence at that order. That static-binding defect must not be relabeled as the definition of κ.

Laue closure describes integrated stress/inertia at stationary equilibrium. A proposed trace-sensitive drainage law must include material support stresses and specify its source/response normalization; the existing action does not supply that law. Conditional stationary universality and absence of scalar light bending therefore remain distinct obligations. This source audit adds no gravitational completion and performs no new calculation.
