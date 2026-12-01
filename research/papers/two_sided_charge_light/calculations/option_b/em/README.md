# B-1: independent standard-Maxwell torus controls

These are **author-written post-baseline supplement controls (not yet independently reviewed)**. They do not replace the 172-file frozen snapshot at `3b9e18415017f3dcdee0f21771ab17ce8290fef8`. The four configurations read the snapshot's E1/E2 parameter records; only the explicitly prescribed box size and odd grid count change in the larger E1 cases.

The sole field state is `(E, B)`, split by source to retain the frozen force decomposition. Each source contributes the analytic Fourier coefficient

`rho_hat_i(k) = q_i exp(-sigma_i² k²/2) exp(-i k·X_i) / L³`,

with translating current `j_hat_i = rho_hat_i v_i`. The code evolves `E_dot = c_gamma² curl B - j/epsilon` and `B_dot = -curl E`. Gaussian averaging uses the conjugate of the same normalized cloud form factor. Body positions and velocities evolve under the sum of source Lorentz forces divided by their prescribed non-EM support masses. The bodies are not driven along prerecorded trajectories. All field components evolve; no longitudinal projection, dual potential, history sheet, assigned electromagnetic mass, or force normalization correction enters the dynamics.

The initial field is the periodic Poisson electric field, with the zero charge mode removed by the explicitly recorded static uniform background; `B(0)=0`. The evolving zero electric mode remains in exactly the same current equation as every other mode. Thus `E_0(t) = -sum_i q_i [X_i(t)-X_i(0)] / (epsilon L³)` is a diagnostic identity, not an imposed evolution rule. The Fourier half-space has odd `N`; Parseval weights are one at `k_z=0` and two otherwise. Classical RK4 is accumulated in low-storage form. The result records its actual step, stability scale, grid, equations, parameters, source/configuration hashes, and input hashes.

Completed numerical results and exact selectors are summarized in [RESULTS.md](RESULTS.md).

## Four unique runs

| Case | L | N | dt | Interval | Guard memory cap |
|---|---:|---:|---:|---|---:|
| E1 attraction, exact frozen configuration | 64 | 95 | 0.05 | 0–30 | 3 GiB |
| E2 repulsion, exact frozen configuration | 64 | 95 | 0.05 | 0–30 | 3 GiB |
| E1 larger box | 96 | 143 | 0.05 | 0–30 | 7 GiB |
| E1 larger box | 128 | 191 | 0.05 | 0–30 | 12 GiB |

The requested `L/N` spacings are near-matched, not exactly equal. Their actual values are emitted for every run. The L=64 attraction run belongs both to the cross-check and the box sequence and is executed only once.

Raw diagnostics are printed and written to the output JSON at every integer substrate time. Numerical finite-state guards occur only after that output is durable. There is no assertion of target physics, agreement with the dual solver, sign of a residual, or a convergence power. The program refuses to overwrite an existing output. Optional runtime checkpoints contain only the standard-Maxwell state and bodies, not any production throat state; they are excluded from figure inputs and release archives. A completed job is never automatically replayed.

## Comparisons and limits

`frozen_dual_comparison` rows report maximum absolute discrepancies in positions, velocities, accelerations, electric/magnetic forces by source, total force, uniform electric field, total energy and field momentum at the **31 common integer-time samples**, including both endpoints. Peak-normalized differences use the maximum magnitude of the reference quantity over the whole sampled interval. They are not maxima over unrecorded times, and no tiny instantaneous denominator is used for a relative-error claim. The original dual code is never imported or executed.

`summarize_em.py` independently reads the completed outputs and adds a separate late-window point-charge diagnostic. It uses cubic Hermite interpolation of the recorded positions and velocities and a bracketed retarded-time solve to evaluate the collinear Liénard–Wiechert velocity field. It distinguishes:

- live acceleration divided by the open point-charge force and the approximate open dressed mass;
- the original periodic-static-force rescaling;
- a source-frozen static image approximation;
- each of those comparators with the measured uniform electric force added;
- the live partner force divided directly by the open point-charge force.

These diagnostics do not alter the evolved fields or fit a correction. They retain finite Gaussian support widths, initial periodic image fields, radiative/self-force effects and the nonrelativistic open dressed-mass approximation. The point-charge comparator is not an exact Gaussian-body dynamics solution. The identity `E_0=-dipole_displacement/(epsilon L³)` fixes the inverse-volume factor; freely evolving trajectories need not have exactly the same dipole displacement between boxes. The reducer therefore emits both raw harmonic-field ratios and dipole ratios and does not assert that all acceleration-comparator residuals vanish as `L^-3`.

## Commands

Run from the paper directory. Every numerical invocation must use the copied shared guard, with zero swap and no deadlines. The following is the L=64 E1 example; use the tabulated cap and corresponding configuration/output names for the other three cases. Use a fresh log directory for any explicitly authorized future execution.

```sh
python3 scripts/s11c_guarded_run.py --pool paper2-optionb-em --memory-gib 3 \
  --log-directory _scratch/s11c/optionb-em-e1-L64 -- \
  python3 calculations/option_b/em_maxwell_crosscheck.py \
  --input calculations/option_b/em/e1_L64_config.json \
  --output calculations/option_b/em/e1_L64_results.json

python3 scripts/s11c_guarded_run.py --pool paper2-optionb-em-reduction --memory-gib 2 \
  --log-directory _scratch/s11c/optionb-em-summary -- \
  python3 calculations/option_b/em/summarize_em.py \
  --input calculations/option_b/em/summary_config.json \
  --output calculations/option_b/em/summary_results.json
```

Ordinary manuscript/figure/archive reproduction reads these outputs and does not launch the new Maxwell evolutions. The numerical dependence is NumPy plus Python's standard library. No licensed CAS is needed for these controls.

## Numerical completion and terminal process status

`EXECUTION_STATUS.json` distinguishes completed numerical data from process success. The producing runs supplied an optional relative checkpoint pathname. After the final sample, comparison, summary and completed JSON had been written, the final metadata annotation attempted to express that relative pathname against an absolute package root and raised `ValueError`. The numerical trajectory is preserved; neither the code nor the completed case is repaired or replayed to manufacture a zero exit. The source remains the exact producing source. The example above omits the optional runtime-only checkpoint argument; the commands actually used are recorded in the execution manifest.

The status manifest gives the actual inner/outer outcomes, complete sample inventory, source/config/output hashes, containment verification and literal terminal exception separately. The E1 L64 and L128 outer launchers also terminated with observed exit 143 while their systemd-contained workers continued; absence of their outer outcomes is retained explicitly. The summary reducer consumes this durable status record and reports the distinction. A completed JSON does not silently become a clean process receipt.

`build_execution_status.py --input calculations/option_b/em/execution_status_config.json --output calculations/option_b/em/EXECUTION_STATUS.json` is an **archival provenance builder** requiring the original paper-local guard logs. Root coordination runs it under the guard after all workers are terminal. It is never executed by standalone or archive reproduction; those consume the serialized execution record. The original runtime paths and hashes are evidence locators, not external runtime dependencies of the published package.
