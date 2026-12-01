# Pass 4 attachment-change null diagnostic

These are author-written post-baseline diagnostic evolutions, not yet independently reviewed. The frozen evidence is unchanged. The requested three preparations are declared explicitly below; agreement with their historical aggregate energies is a descriptive comparison, never an acceptance target.

| Requested case | Frozen preparation | Timestep request | Frozen output |
|---|---|---|---|
| A_open_transfer | original A, recovered after the NumPy reduction exception | 0.04 | `charge_light_stage1_checks.json` → `recovered_A_raw_rows` |
| B_closed_loop | primary closed loop | 0.04 | `charge_light_stage1_lattice_remaining.json` → `rows` |
| C_mismatch_01 | **C_mismatch_01_refined**, the half-step preparation | 0.02 | `charge_light_stage1_lattice_refined.json` → `rows` |

Each configuration keeps the corresponding frozen parameters and selects that one protocol. In particular, the mismatch preparation is identified by its refined configuration, not chosen after inspecting a new aggregate result. All use the same 32³ lattice, 491,522 real coordinates, drive, transfer law, velocity-Verlet integrator, sampling rule and final substrate time 2T. The requested timestep is adjusted to cover 2T by an integer number of steps exactly as in the frozen source. The post-drive statistic uses the same trapezoidal sample mean for t≥T, and records its actual first/last sample times.

`attachment_null_split.py` copies the frozen Stage 1 evolution body and adds diagnostics only. The material matrices/constants are imported from the frozen `mouth_torsion_power.py`; bytecode writes are disabled. Stage 2's mass-weighted Fourier projector uses eigenvalues below 10⁻⁹. At each sampled time, its exact definitions are

- corner energy: ½ Σ(cell,plane) (Σcorner v)²/4;
- harmonic energy: k=0 bare-null kinetic energy minus k=0 corner energy;
- longitudinal energy: total bare-null energy minus corner and harmonic energies.

No projected state enters the time update. Non-subtractive reconstructed norms and native backward edge-velocity divergence are additional diagnostics, with subtraction residuals retained rather than clipped. A nonzero longitudinal component carries magnetic-divergence significance under the angular-to-electromagnetic identification; corner motion is internal. The native divergence is not assigned an invented SI normalization. Very small component ratios in the closed-loop preparation must be read as numerical roundoff. The open case remains attached after transfer, so its bare-null energy includes reactive motion and is not all permanent free drift.

The initial A source snapshot is preserved inside the frozen checks JSON. The new script records and checks the snapshot's hash and that its only difference from the frozen corrected source is `np.trapezoid` → `np.trapz` in the final scalar reduction. It does not execute that historical failing reduction.

## Execution

The parent session coordinates admission. Each command must run under the included shared guard with an 8 GiB cap, zero swap and no time or inactivity deadline. The guard requires log paths beneath `_scratch/s11c/`. Example from the paper root, using fresh output/log paths:

```sh
python3 scripts/s11c_guarded_run.py --pool paper2-pass4-attachment-A --memory-gib 8 \
  --log-directory _scratch/s11c/pass4-attachment-A-01 -- \
  python3 calculations/option_b/pass4/attachment/attachment_null_split.py \
  --input calculations/option_b/pass4/attachment/A_open_transfer_config.json \
  --output calculations/option_b/pass4/attachment/A_open_transfer_results.json \
  --state-output _scratch/pass4/attachment/A_open_transfer_final_state.npz
```

Use the B and C configurations with separate output/state/log paths. All raw scalar diagnostics are emitted before the inherited numerical conservation/finite-state guard. There are no agreement, fraction, trend or desired-physics assertions. Fresh output paths are required; source/configuration bytes remain pinned during execution. Final full x/v states are retained only in the declared paper-local runtime path for possible subsequent diagnosis; the portable result contains complete scalar samples, definitions and their hash receipts. Ordinary manuscript reproduction consumes the result JSONs and never invokes this evolution script.

Completion status: all three Pass 4 attachment evolutions completed with guarded exit 0. See [RESULTS.md](RESULTS.md) for exact selectors, physical scope and the resolved distinction between full edge-velocity divergence and bare-null divergence. The producing code and configurations were held unchanged. These controls are author-written and not yet independently reviewed.
