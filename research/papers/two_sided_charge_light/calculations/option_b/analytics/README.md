# Author-written analytic supplement

The post-baseline reduction completed with 42 finite scalar records in `analytic_results.json`. It uses `mpmath==1.3.0` at 60 decimal digits. `analytic_config.json` pins the frozen guide/EM input paths and external constants. `analytic_reductions.py --input analytic_config.json --output analytic_results.json` performs closed-form arithmetic and a single scalar Love dispersion root; it evolves no PDE or trajectory. Raw values are emitted and saved before finite-value checks, with no desired physical-answer assertions.

These are author-written supplement controls, **not yet independently reviewed**. They do not alter the frozen baseline or independently calibrate the model. `FORMULAE.md` maps stable mathematical topics to formulas, units, limitations and `/values/<key>/value` selectors. Each record also retains a 60-digit `full_precision_literal`, its formula, preparation, statistic, source keys and scientific limitation. Numerical precision is not experimental precision.

## Completed paired CAS verification

Both `calculations/verify_sympy.py` and `verify_wolfram.wl` completed all **116** identities, with zero unresolved algebraic residuals. Versions were SymPy 1.14.0 and Wolfram Language 15.0.1 for Linux x86 (64-bit), July 2, 2026. `verification_summary.json` records matching source hashes and coverage. The completed SymPy result was reused unchanged after validating its source/configuration hashes, 116 unique rows and zero residuals; it was not rerun. Only one Wolfram kernel was launched at a time.

The 26 new checks cover loaded guide speed and thickness sensitivity, tail length, bulk energy fraction, energy decay rate and wavelength/distance loss, fixed-damping order of limits, quadratic group dispersion, Gaussian energy/inertia ratio, a simple normal-zero logarithmic solution and its zero-flux/tangential/pole exceptions, Love slow-layer traction and existence condition, Laue radial scaling, PPN thickness factor, dispersion-to-QG energy conversion, WEP composition contrast, and the hierarchy positivity gap. The original 90-check coverage is retained. Equation numbers in the historical coverage table in `calculations/README.md` refer to Pass 2b; the stable topic names and `FORMULAE.md` are authoritative for the major revision.

A zero residual verifies the written algebra under the stated assumptions. It does not establish the material laws, throat coupling, source stress, physical-photon identification, or gravitational gates.

## Standalone artifacts and reproduction

Durable inputs/results are this directory's configuration, reducer, formulas and results, together with the two CAS sources, their configuration and three result JSONs in `calculations/`. No historical guard logs are required to inspect the serialized results or reproduce their selection. `requirements.txt` pins mpmath and SymPy; a licensed `math` executable is needed only for a fresh Wolfram computation. The ordinary build and release checks consume the saved results without launching CAS.

From the paper-package root, authorized fresh runs use distinct log directories:

```sh
python3 scripts/s11c_guarded_run.py --pool paper2-analytics --memory-gib 2 \
  --log-directory _scratch/s11c/analytics-new -- \
  python3 calculations/option_b/analytics/analytic_reductions.py \
  --input calculations/option_b/analytics/analytic_config.json \
  --output calculations/option_b/analytics/analytic_results.json

python3 scripts/s11c_guarded_run.py --pool paper2-cas --memory-gib 4 --tasks-max 64 \
  --log-directory _scratch/s11c/cas-new -- \
  python3 calculations/run_verification.py --reuse-sympy \
  --input calculations/verification_config.json --output calculations
```

The guard supplies shared admission, a memory cap, zero swap and no wall/CPU/inactivity deadline. `--reuse-sympy` requires the unchanged completed result; omit it only when a fresh paired verification is explicitly needed.

## Resolved execution qualifications

An initial partial Wolfram run ended after `guide_dispersion_omega4_balance` without printing a reason; its cause remains undetermined. A generic limit was rewritten as the equivalent regular Taylor derivative. After an admission refusal and an author-authorized continuation, the 2 GiB continuation explicitly reported native Mathematica memory exhaustion. The guard had a 2 GiB native-address-space limit; cgroup peak was about 222 MB with no OOM event, consistent with a rejected virtual-address allocation rather than a scientific nonzero residual. A deliberate 4 GiB continuation with the same revised source completed, with containment verified. Previous results and partial logs remain under `_scratch/major-revision-cas-before/`; execution bookkeeping stays outside the release artifacts. There was no containment bypass. The two separately authorized terminal-reservation cleanups for electromagnetic workers are recorded in the package REVIEW_STATUS.md; neither changed the CAS configuration or guard limits.
