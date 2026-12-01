# Option B-2: post-baseline optical controls

These are **author-written post-baseline supplement controls, not yet independently reviewed**. They extend the fixed baseline `3b9e18415017f3dcdee0f21771ab17ce8290fef8`; they do not modify or replace any of its 172 evidence files. They run only when explicitly requested, under the paper-local shared guard. Ordinary manuscript/figure reproduction reads their JSON outputs and does not replay the evolutions.

## Completion and result inventory

All **12 new evolutions** completed: the coarse fitted-sharp uniform/thinning pair and five uniform/thinning width pairs. The saved-output reduction additionally reads **four frozen primary/refined sharp runs**, without replaying them. [RESULTS.md](RESULTS.md) reports the outcomes and limitations; [summary_results.json](summary_results.json) retains full-precision diagnostics, input hashes, completion inventory and selectors.

`--require-complete` makes final completeness a mechanical check after raw outputs are emitted. A completed run can still have a valid null half-input arrival. In fact, none of the ten width cases—including their uniform references—reaches half-input within the common observation window. Conditional net-flux means remain explicitly conditional; they are not replacement packet delays. Runtime scheduling and admission history remain local under `_scratch/` and are not reproduction dependencies.

## Third fitted-sharp mesh

`../sharp_coarse_control.py` launches `sharp_solver_archived.py`, a byte-identical copy of the frozen `charge_light_stage2_guided_sharp.py`. Configurations `configs/sharp_coarse_uniform.json` and `configs/sharp_coarse_thin.json` change the original primary mesh to `(Nx,Nw,dt_nominal)=(768,121,120)` and supply supplement labels; the laws, domain, packet, detector protocol and observation window are unchanged. Both interfaces at normal coordinates ±40 are grid aligned, with normal spacing 8. Actual dt is the common end time divided by the ceiling of end time/nominal dt, exactly as in the frozen solver. Each configuration is run once. The wrapper refuses existing output paths.

`summary_config.json` also points to the frozen primary `(1536,241,60)` and refined `(3072,481,30)` uniform/thin JSONs. `summarize_optics.py` reduces the three levels without rerunning them. For each observable Q it reports raw adjacent differences, ratio R=(Q_coarse−Q_primary)/(Q_primary−Q_refined), observed p=log2(R) when R>0, and Q_infinity=Q_refined+(Q_refined−Q_primary)/(R−1) when p>0. Nonmonotone/degenerate sequences remain explicit and have no extrapolation. No order of two or target continuum answer is imposed. The eigenfrequency derivative tests spatial discretization, while arrival statistics test jointly refined space and time. These are leading-error estimates, not proof of an asymptotic limit. A finite-bandwidth half-input threshold need not share the error expansion of the net-flux mean.

## Fixed-stencil interface-width sequence

`../graded_width_sweep.py` implements a fixed Cartesian edge-gradient Hamiltonian and full live reference coordinates. For each directional control interval, f is the exact interval average of a prescribed bulk fraction. At each face the physical fraction is a compact C2 quintic transition of total width ell: with s=d/ell+1/2, d the signed distance into the bulk, f=0 for s≤0, f=6s^5−15s^4+10s^3 for 0<s<1, and f=1 for s≥1. The interval integral is analytic. Width ell=0 uses the exact step-average limit. Both faces use the same law.

The five widths are **32, 16, 8, 4 and 0** in guide length units. Every run has `Nx=768`, `Nw=241`, nominal `dt=120`, normal spacing 4, `H0=80`, the same physical domain (16 taper widths), packet envelope (1.5 carrier wavelengths), launch location (−4 taper widths), and observation time. Each width has a uniform run and a 5% thinning run. Thus the completed width suite contains **10 evolutions**. Matching uniform references are necessary: changing width changes the uniform guide's dispersion, and that baseline change must not be counted as taper delay. The width/normal-mesh ratios are 8, 4, 2, 1 and 0. Narrow layers are explicitly underresolved; the experiment is a fixed-grid width test, not an interface-grid convergence study.

Only ell varies across the five matched preparations. The numerical stencil, material constants, interval averaging, midpoint timestep rule, energy partition, flux, packet envelope and eigenmode selection rule are fixed. The uniform discrete eigenmodes of that same ell supply the packet. At each longitudinal k, six modes nearest `(0.48435 k)^2` are examined and the one with largest core-U inertia fraction (`|w|≤H0/4`) is selected, using deterministic `v0`; all candidates, fractions and selected frequencies are retained. This explicit branch-selection diagnostic is important near local reference modes. A mode switch, anomalous group speed or incomplete detector arrival is not silently repaired.

The Hamiltonian per edge is `C[(1−f)g²+f(g−theta)²]/2 + I_b f theta_dot²/2`, plus nodal `rho U_dot²/2`. Half of each edge energy is assigned to each endpoint. Exact midpoint power is `−C(g−f theta)(V_left+V_right)/2` times the transverse measure. Evaluating it at the same midpoint as the evolution yields the discrete strip/far energy budgets, rather than a trapezoidal endpoint-power approximation. Reference coordinates advance dynamically; the local Schur elimination solves an implicit time step, not a frequency-substituted model.

The zero-width control **still contains mixed cut cells** due to fixed Cartesian control-volume averaging. It is not the fitted pure-phase sharp solver. Its result therefore cannot establish equality between an unresolved graded limit and the fitted-sharp branch. The output separates physical continuous normal-profile crossing (ell>0), along-x crossings of averaged directional fx/fw layers, and actual sample distance from f_star=1−r². A finite sample need not equal f_star. This distinction also prevents treating a zero modulus as automatic proof that every excited solution has a logarithmic singularity.

## Observables and qualifications

Every JSON records source/configuration hashes and raw samples before numerical validity checks. Common outputs include half-input detector time, conditional net-flux mean time, net detector transmission, integrated negative reference flux, central-region energy at the observation endpoint, full Hamiltonian drift, strip and far-flux closure, boundary contamination and modal residuals. A null half-input time means that threshold was not reached within the window. Negative reference-plane power is not a full asymptotic directional reflection coefficient. Tiny conservation-scale excesses are preserved. Controls guard finite-state/conservation/boundary validity only, never agreement with a desired delay, scaling law or order.

## Explicit commands

From the paper directory, with fresh output and guard-log paths:

```sh
python3 scripts/s11c_guarded_run.py --pool paper2-optics --memory-gib 2 \
  --log-directory _scratch/s11c/author-sharp-coarse-uniform -- \
  python3 calculations/option_b/sharp_coarse_control.py \
  --input calculations/option_b/optics/configs/sharp_coarse_uniform.json \
  --output calculations/option_b/optics/results/author-sharp-coarse-uniform.json

python3 scripts/s11c_guarded_run.py --pool paper2-optics --memory-gib 3 \
  --log-directory _scratch/s11c/author-width-32-thin -- \
  python3 calculations/option_b/graded_width_sweep.py \
  --input calculations/option_b/optics/configs/width_32_thin.json \
  --output calculations/option_b/optics/results/author-width-32-thin.json

python3 scripts/s11c_guarded_run.py --pool paper2-optics-reduction --memory-gib 1 \
  --log-directory _scratch/s11c/author-optics-summary -- \
  python3 calculations/option_b/optics/summarize_optics.py \
  --input calculations/option_b/optics/summary_config.json \
  --output calculations/option_b/optics/summary_results.json --require-complete
```

The Python/SciPy dependencies of the new PDE controls are separate from the standard-library saved-output reduction. The evolution controls use NumPy 1.26.4 and SciPy 1.15.3; no Mathematica kernel is used. `run_width_campaign.py` is a standard-library launcher, with independent guarded cases and no retries; it stops scheduling after a failed case and leaves already admitted jobs intact. Runtime logs stay under the paper's `_scratch/` and are not reproduction inputs. No job has a wall-clock, CPU-time or inactivity deadline.


## Frequency-specific crossing diagnostics

The evolution source's geometry report uses the nominal `omega/omega0=0.05`, hence nominal `f_star=399/400`; that diagnostic never feeds back into the equations. Changing width changes the actual uniform-guide semidiscrete eigenfrequency at a fixed nominal carrier wavenumber. The saved-output reducer therefore also computes `f_star=1−omega_eigen²/omega0²` from both stored near-carrier group-speed probes and from every stored packet-mode eigenvalue, and compares these thresholds with the recorded directional layer extrema. No geometry is rebuilt and no additional eigenproblem is solved. Probe values are not silently averaged into an exact carrier frequency. Packet tail modes are included, with no claim that unweighted mode counts are energy fractions. New nearest-sample distances cannot be reconstructed from extrema and are explicitly unavailable.

Selectors in `summary_results.json`: `/runs/<case>/frequency_crossings/nominal`; `/runs/<case>/frequency_crossings/near_carrier_group_probes/{0,1}`; `/runs/<case>/frequency_crossings/packet_mode_fstar_range`; and `/width_pairs/<ell>/{actual_probe_fstars,fx_near_carrier_probe_crossings,fw_near_carrier_probe_crossings}`. Nominal flags also have explicit `fx_nominal_along_x_crossing` and `fw_nominal_along_x_crossing` names. A threshold lying between averaged layer extrema demonstrates a coefficient crossing in that interpolation, not inevitable excitation of a logarithmically singular field.

The reported `grid_cg` is the derivative of spatial generalized eigenfrequencies, without applying the midpoint time-update phase map. Its observed order therefore tests spatial discretization. Arrival-time orders involve the jointly refined space and time discretization. A positive three-point order alone is not proof of an asymptotic error law; nonmonotone or degenerate sequences retain raw differences and null Richardson estimates.
