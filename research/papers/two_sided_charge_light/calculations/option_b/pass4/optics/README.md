# Pass 4 optical diagnostics

These are **author-written post-baseline supplement controls, not independently reviewed**. They preserve all frozen evidence and all earlier Option B sources/results. [FEASIBILITY.md](FEASIBILITY.md) records the source audit, including why a translation cannot make both staggered directional interval averages pure and why the uniform width-32 packet's missing detector flux is predominantly downstream of the central region.

The separate author-approved binary assignment is documented in [BINARY_METHODS.md](BINARY_METHODS.md). Its new PDE and modal producers preserve all previous outputs and change only the specified coefficient assignment, including its finite-grid directional material measures. The zero-width binary control and the zero-width interval-averaged control must remain separately labeled.

Completed binary outputs are `results/binary_uniform.json`, `results/binary_modal_results.json` and `results/binary_profile_summary.json`. At the common observation endpoint the binary detector fraction is `0.6311615153991442`, compared with `0.3140637750048405` for the zero-width interval average. Almost all energy in each case is already right of the central region. This is a finite-window transport comparison, not a measured absorption coefficient. Binary tangential/normal brane measures are `84.0/80.0`, versus `80.0/80.0` under averaging; the changed face-tie quadrature remains part of the test. [RESULTS.md](RESULTS.md) supplies the completed findings and limitations.

Both new thickening evolutions and `results/summary_results.json` are complete. The thickening half-input and flux-mean delays have three-level joint space/time observed orders `1.9125399841974862` and `2.2618043950433524`, with Richardson estimates `−2092.6522104853716` and `−2095.0877904500517`. These are three-point leading-error estimates, not demonstrated exact continuum limits. Refined flux-mean delay `−2083.1775655501406` remains separated from the actual-packet midpoint-frequency continuum reference `−2097.4120312698`. Full budgets and selectors are in [the completed thickening results](RESULTS.md#completed-three-mesh-thickening-sequence).

## Producers and inputs

| Producer | Object computed | Evolution? | Memory cap |
|---|---|---|---|
| `run_sharp_thick.py` | New coarse/refined thickening using the pinned archived sharp source | Two new fitted-sharp evolutions | 2 / 16 GiB |
| `modal_uniform.py` | Five original uniform width preparations: complete carrier eigenvalue census, launched normal profiles, actual packet eigenmodes, exact midpoint modal reconstruction and transition-band energies | No 2D PDE; new spectral reconstruction | 2 GiB |
| `packet_spectral_reference.py` | Actual initial sharp-packet energy weights and frequency-dependent continuum transit integrals, thin and thick | No evolution; new eigenproblems/roots/quadrature | 2 GiB |
| `summarize_pass4_optics.py` | Three-level convergence, packet-reference comparisons and uniform energy destinations from the completed outputs | Stored-data reduction only | 1 GiB |
| `reduce_modal_profiles.py` | Peak-to-center profile ratios and explicitly defined finite-spectrum frequency-window counts | Stored-data reduction only | 1 GiB |
| `binary_uniform.py` | New zero-width uniform preparation with binary directional midpoint assignment | One new Cartesian evolution | 2 GiB |
| `binary_modal.py` | Matching binary carrier spectrum, profiles and exact midpoint temporal reconstruction | No 2D PDE; new spectral reconstruction | 2 GiB |

`optics_diagnostics.py` is an explicit shared producing dependency. Its hash is recorded by both diagnostic producers. Once a job is admitted its producer, dependency and configuration are held unchanged. All results are emitted before finite-state checks; comparisons with prior records, observed orders and transmissions are never target-answer assertions. Raw JSON files use full literals. The wrappers refuse existing output paths; new execution needs explicitly chosen fresh outputs.

## Uniform reconstruction

The archived Cartesian law averages the same physical phase profile on staggered directional intervals. The new eigenproblem reproduces that operator, the same six-candidate search, core-U selection rule, central-U normalization, longitudinal FFT packet envelope and normal boundary. It separately emits the entire finite-dimensional carrier spectrum, so a six-candidate search is not misrepresented as a full mode census.

At each positive packet wavenumber, the chosen eigenmode has spatial frequency `omega_j` and initial velocity `-i omega_j q_j`. Implicit midpoint multiplies that mode by `exp[-i n phi_j]` after `n` steps, where `phi_j=2 atan(omega_j dt/2)`. The diagnostic reconstructs all six real fields at the original observation times with this exact linear update. It also differentiates `phi_j/dt` to distinguish the numerical temporal group speed from the semidiscrete eigenfrequency derivative.

This is a **new numerical modal diagnostic**, not selection of stored field states: no full states or eigenvectors were archived. It emits differences from original total energy, centroid and regional fractions. Such differences are measurements; no agreement threshold is imposed. It preserves the selected branches and does not retune packet frequencies.

Transition bands use `1e-12 < f < 1-1e-12` and `abs(f-f_star)<=delta_f`; pure brane and bulk are excluded. Four declared halfwidths and three threshold conventions are retained: nominal, actual semidiscrete carrier, and actual midpoint carrier. Empty bands remain explicit. Positive directional edge energy is selected on the band; U kinetic energy is included at nodes adjacent to any selected edge. Edge energy is shared equally to endpoints before longitudinal partitioning. This declared mask does not identify a uniquely resolved continuum critical surface on a coarse grid.

Every band reports global energy as well as left, central and right regional fractions. Uniform translation invariance prevents scattering among normal branches. Apparent local growth can be translation of the packet through a region; it is not automatically irreversible absorption or global transfer into the band. The original strict region masks omit nodes exactly at `x=±W`; that convention is retained and its boundary-node contribution is explicitly available in reconstructed diagnostics.

Machine-readable selectors in `results/modal_uniform_results.json` are `/cases/<name>/carrier_mode`, `/census`, `/group`, `/packet_modes`, `/critical_bands`, `/time_series`, `/critical_band_global_ranges`, and `/max_absolute_archived_differences`, relative to each case. Case names are `width_0_cut`, `width_4`, `width_8`, `width_16`, `width_32`. A binary phase-assignment ablation is a separate law and is not silently part of this producer.

The binary modal output uses the same schema at `/cases/width_0_binary`, with source-result and producing-dependency hashes. All binary transition masks are empty because pure phases are excluded; the corresponding zero band energies are recorded, not imputed. The unchanged profile reducer accepts this separate modal file through `--input` and writes `--output results/binary_profile_summary.json`. Standalone reproduction may repeat that stored-output reduction; it does not invoke the binary evolution or modal eigenproblems.

## Packet-weighted continuum reference

The prepared sharp packet uses amplitudes proportional to `exp[-(k-k0)^2 packetwidth^2/2]` and eigenvectors with `U(center)=1`. Its modal energy weights are therefore proportional to `|A_j|^2 omega_j^2 q_j^dagger M q_j`. The script retains each weight and checks the Parseval total against the archived initial energy by emitting their difference, without a desired-answer guard.

For each frequency, the continuum matching law supplies `v_g(omega,H(x))`. The reference integrates the taper's excess transit time relative to the uniform guide and takes the weighted mean. It reports **both** spatial-eigenfrequency and midpoint-temporal-frequency conventions; the latter incorporates the actual phase frequency of the time-discrete launch. The group derivative step is halved, and both changes and quadrature error estimates are reported. These are numerical controls, not uncertainty bounds for adiabaticity or reflection.

The spectral mean identity assumes complete collection, negligible reflection and lossless adiabatic propagation. It is not exact for every finite-window tapered calculation. The carrier ray is retained separately for comparison with the half-input threshold statistic. No spectral fitting, discarded tail modes, trajectory matching or automatic extrapolation is used.

Selectors in `results/packet_spectral_reference.json`: `/cases/{coarse,primary,refined}/packet_modes`, `/initial_energy_reconstruction`, and `/spectral_references/{thin,thick}/{semidiscrete,midpoint}/energy_weighted_mean_delay`.

## Explicit guarded commands

From the paper directory, under a fresh shared admission and log directory:

```sh
python3 scripts/s11c_guarded_run.py --pool paper2-pass4-optics --memory-gib 2 \
  --log-directory _scratch/s11c/pass4-author-modal -- \
  python3 calculations/option_b/pass4/optics/modal_uniform.py \
  --input calculations/option_b/pass4/optics/configs/modal_uniform.json \
  --output calculations/option_b/pass4/optics/results/author-modal.json

python3 scripts/s11c_guarded_run.py --pool paper2-pass4-optics --memory-gib 2 \
  --log-directory _scratch/s11c/pass4-author-spectral -- \
  python3 calculations/option_b/pass4/optics/packet_spectral_reference.py \
  --input calculations/option_b/pass4/optics/configs/packet_spectral_reference.json \
  --output calculations/option_b/pass4/optics/results/author-spectral.json

python3 scripts/s11c_guarded_run.py --pool paper2-pass4-optics --memory-gib 16 \
  --log-directory _scratch/s11c/pass4-author-sharp-refine-thick -- \
  python3 calculations/option_b/pass4/optics/run_sharp_thick.py \
  --input calculations/option_b/pass4/optics/configs/sharp_refine_thick.json \
  --output calculations/option_b/pass4/optics/results/author-sharp-refine-thick.json
```

The coarse thick command substitutes `coarse` and uses a 2 GiB cap. No timeout, CPU-time limit, inactivity deadline or swap is permitted. Root coordinates admission; no automatic retry/replay is built into these scripts. Standalone manuscript reproduction consumes completed results and never invokes an evolution or new eigenproblem implicitly.

Only after all declared inputs are complete, the stored-data summary command is:

```sh
python3 scripts/s11c_guarded_run.py --pool paper2-pass4-optics --memory-gib 1 \
  --log-directory _scratch/s11c/pass4-author-optics-summary -- \
  python3 calculations/option_b/pass4/optics/summarize_pass4_optics.py \
  --input calculations/option_b/pass4/optics/configs/summary.json \
  --output calculations/option_b/pass4/optics/results/summary_results.json
```

The JSON status and completeness inventory are authoritative; the listed final outputs now contain completed markers and the summary has no missing input. Producer commands above document provenance, not required standalone regeneration steps. Dependencies are Python, NumPy and SciPy for new numerical diagnostics; the summary reducer uses the Python standard library only.
