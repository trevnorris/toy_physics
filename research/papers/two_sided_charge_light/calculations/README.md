# Author-written calculations

**Major-revision verification completed:** both engines now verify 116 identities with matching source/configuration hashes and zero unresolved algebraic residuals. The completed SymPy result was reused without replay; the serialized Wolfram continuation completed under a 4 GiB guard. These are author-written checks, not independent review. The new analytic supplement has 42 finite scalar records; see `option_b/analytics/README.md` and `FORMULAE.md` for stable topics, result selectors and qualifications. The equation numbers in the historical coverage table below refer to Pass 2b, not the revised manuscript.

## Completed Pass 2 scope

These scripts perform saved-data reduction and symbolic algebra only. They import no archived solver, production state or trajectory integrator. They are not independent scientific review. Original evidence remains unchanged at `3b9e18415017f3dcdee0f21771ab17ce8290fef8`.

## B1: measured uniform-field restoration

`b1_saved_data.py --input calculations/b1_config.json --output calculations/b1_results.json` reads exactly the three frozen JSON files declared in that config: E1, E2 and the Stage 2 summary closeout. It uses the saved integer samples, seven per window, with no interpolation, retarded-root solve, fit or evolution.

Write n=(X2−X1)/|X2−X1|, a_i=acceleration_i·n, m_i=M_support,i+M_EM,open,i and u_i=q_i uniform_E·n/m_i. The opposition percentage is −100 u_i/a_i. It is relative to measured acceleration times the open dressed mass. Percentages relative to the static instantaneous or frozen-partner forces are separately labeled; they are not interchangeable denominators.

For the box-rescaled comparison C_i=a_static,instantaneous,i × saved_LW_factor, the restored ratio is a_i/(C_i+u_i). For the baseline source-frozen-image convention, recover C_i=a_i/saved_ratio, then use the same restoration. That image field holds the source at its initial position while evaluating its static periodic-minus-open contribution at the moving target; it does not freeze both positions. The late statistic is the arithmetic mean of pointwise ratios at t=24,25,...,30, not a ratio of means. The pre-crossing opposition range uses t=8,9,...,14.

The E2 `uniform_E` is exactly zero in every saved sample. The displayed image mean is therefore selected **directly** from frozen `charge_light_stage2_summary_closeout.json`, `/closeout_LW_rows/30/LW_frozen_images_mean` (the selector builder resolves the unique `LW_window`, `name=E2`, `body=1` row and the registry is authoritative). The author's Pass 2 clarification confirms use of 0.9600153246568331, displayed 0.960015; there is no data discrepancy.

A separate analytic, unretarded self-image estimate is F_self=−q_i²[X_i(t)−X_i(0)]/(3 epsilon V). It is added to the comparator only in explicitly named alternative fields. It is not a periodic retarded solution and is not plotted in Figure 3. No self-image model is inserted into the evolved dynamics.

All calculated rows are emitted to the guarded log and saved before finite-value validation. Output `repr` preserves IEEE float64 reduction precision, not exact continuum accuracy. Input bytes, configuration and reducer hashes accompany the results. `NUMBER_PROVENANCE.json` retains the full literals and rounded manuscript forms; figure selections retain the result selector and its file hash.

## Paired symbolic verification: scope and equation coverage

`verify_sympy.py` and `verify_wolfram.wl` separately encode the stated equations and emit the computed expression, comparison expression and symbolic residual before reporting identity status. `run_verification.py` runs the engines serially. It refuses to launch Wolfram if two kernels are already present. One Wolfram kernel is launched; the guard's supported 64-task allowance accommodates its internal threads without increasing the one-CPU allocation. `verification_config.json` records assumptions and exclusions. Both engines use the same names for 116 identity checks (the original 90 plus 26 analytic additions); `verification_summary.json` compares their coverage and results.

| Manuscript equations / accompanying result | Verified symbolic content | Assumptions and limits |
|---|---|---|
| (1), (21) | Single-face electric and kinetic energies; bare speed; two-face permeability/modulus doubling and permittivity halving; uniform thickness projection | Supplied turn-to-charge map, equal face participation and uniform depth density; not a physical calibration |
| (2)–(5) | Component Euler–Lagrange derivative of dual action; curl/Ampère identity; electric Gauss and continuity; magnetic constraint preservation | Smooth commuting derivatives; magnetic Gauss imposed initially; periodic/decaying spatial boundary terms |
| (6)–(7) | Translating-profile current variation; fundamental theorem for history integral; triple-product terminal term and Lorentz-force completion | Fixed worldline endpoints and terminal physical D; the completion is an algebraic boundary-condition argument, not a microscopic derivation or independent force test |
| (8) | Electric displacement invariant; changes in B and current; kinetic action change; time-independent residual | Arbitrary time-dependent relabeling is not a same-field symmetry |
| (9) | Null-force pairing and representative rectangular S null vector; work derivative | General proof zᵀSᵀo=(Sz)ᵀo applies to any fixed S; no spectrum or driven trajectory is recomputed |
| (10)–(12) | Local Poynting energy identity; momentum normalization; angular stress integral and 4/3 EM inertia | Standard homogeneous Maxwell law; does not derive the support stress of a relativistic body |
| (13) | Collinear velocity-field reduction and zero transverse acceleration cross product; retarded-time definition | The standard point-charge LW field is supplied, not rederived from a Green-function integral; periodic application remains approximate |
| (14) | Derivative of uniform torus field equals minus volume-averaged translating current / epsilon | Initial harmonic electric field zero; fixed charges and periodic volume |
| (15)–(17) | Reference-oscillator response, modulus and static/low-frequency limits, weak-damping term; slab/tail ODEs, continuity and traction condition | Positive coefficients, local loss convention and prescribed matching law; no new roots or optical propagation |
| (18) | Mixture law, f*=1−r²=399/400, finite slope and nonzero denominator at r=1/20 | Zero as a function of fraction f, not a pole; no claim about every smooth interface |
| (19)–(20), Sec. 6.1 | Hemisphere angular integral, plane traction, full signed balance and reservoir term; tension/bending Green function, Fourier decomposition and distributional flux normalization | Radial incompressible flow and linear support law; retains the core and plane |
| (22)–(23), Sec. 7 | Virial stress −R E′/3; Mc²−E=−R E′/3 at equal speeds; stationarity; sensitivity to altered electric/area inertia weights; negative-collar bound gap; isolated D/M and radius independence of leading interbody Coulomb energy | The per-sector stress weights are imposed. Positivity required for hierarchy bound; radial stationarity is not shape stability |
| (24) | Covariant scalar source weight sqrt(1−v²/c²) and kappa=−1, independent of energy coefficient | This specific scalar completion; not universal tensor coupling |
| Table 4 | Exact coupled 2×2 determinant, product characteristic polynomial and helicity characteristic polynomials of the added 15-coordinate homogeneous block | Three zero, nine internal gapped, three coupled gapped; local gapped ±2 are not propagating gravity; full brane modes are separate |

For the tension/bending check, the archived Green function is G(r)=(1−exp(−r/ell))/(4π T r), ell²=B/T, for r>0; the far tension flux normalizes the delta source. Pure bending gives G_b(r)=−r/(8πB), whose integrated biharmonic flux is one. These are algebra checks of the archived law, not new material hypotheses.

A zero residual verifies only algebra under these assumptions. It is neither agreement with an empirical target nor evidence that a real throat supplies the action, endpoint, support stresses, compact string or gravitational gates. No formal review was launched.

## Guarded commands (from the package root)

Use a fresh log-directory name for each invocation. No deadline is set.

```sh
python3 scripts/s11c_guarded_run.py --pool paper2-b1 --memory-gib 2 \
  --log-directory _scratch/s11c/author-b1-01 -- \
  python3 calculations/b1_saved_data.py --input calculations/b1_config.json \
  --output calculations/b1_results.json

python3 scripts/s11c_guarded_run.py --pool paper2-cas --memory-gib 4 --tasks-max 64 \
  --log-directory _scratch/s11c/author-cas-01 -- \
  python3 calculations/run_verification.py --input calculations/verification_config.json \
  --output calculations
```

The outer guard provides the shared admission mechanism, memory cap, zero swap and no wall/CPU/inactivity deadline. A licensed `math` executable is needed only for a fresh Wolfram verification. Standalone figure/build checks validate the serialized symbolic results and their hashes without rerunning either engine. Archived provenance tools may refer to historical runtime logs; these author-written scripts do not require those logs.
