# New paired checks

These are newly authored local algebra and analytic RN quadrature scripts. They do not import or execute historical simulation code.

The six groups contain 39 + 18 + 36 + 25 + 31 + 8 = 157 paired rows: 137 positive, 10 structural and 10 negative. The 10 dimensional closures have separate density, energy, action, number and dimensionless-parameter targets. The ten structural rows are supplied-form consistency diagnostics, counted separately from derivations. Ten negative controls change a dimension, omit a stress/connection/curl contribution, use flat data in the curved Gauss operator, or test the false finite-endpoint `2S` identity. The added quadrature control removes the turning-point lapse factor; the saved-data control removes the Coulomb tail. The comparator also rejects ten protocol corruptions and directly compares six quadrature c1 values against the closed forms in both engines. A paired value compares emitted numbers across engines, not a desired physical result; saved-integral residuals are reported at their actual precision.

The SymPy and Wolfram files construct their objects in separate languages. They share conventions and physical equations, so agreement is not two independent empirical proofs. The RN quadrature pair uses mpmath and Wolfram high-precision integration, with fixed endpoints and fixed conserved impact treated separately. First and second coefficients use a central mass step of 1e-18 and a charge-squared step of 1e-36. SymPy/mpmath uses 100 digits; Wolfram uses 140-digit roots/inputs and 120-digit integration with 100-digit goals, leaving genuine input precision headroom for nested integration without padding or message suppression. Saved B3 trajectory fits are not replaced by these analytic checks.

All execution must inherit the required 2 GiB / 64-task / zero-swap / no-deadline guard. The runner is serial and refuses a Wolfram launch if another kernel is live. Completed engine records, actual resource limits and source/result hashes are in `results/VERIFICATION_RUNS.json`. Full transcripts remain local process records outside the release.

## Run the mathematics checks from the extracted paper folder

Requirements: Linux with a working systemd user manager and cgroup memory controls; Python 3 with `sympy` and `mpmath`; a licensed Wolfram kernel exposed as `math`; and `pgrep`. NumPy, Matplotlib, pdfLaTeX, BibTeX and Poppler are used by the separate publication rebuild, not by the analytic-only command below. The tested engine versions are recorded in the result JSON files; the publication environment is recorded in `validation/ENVIRONMENT.json` once packaging completes.

Run from the top level of the extracted paper folder, using new output and guard-log directories:

```sh
python3 scripts/s11c_guarded_run.py \
  --pool paper5 --memory-gib 2 --tasks-max 64 \
  --log-directory /tmp/paper5-math-guard \
  -- python3 calculations/run_verification.py \
  --input "$PWD/calculations/verification_inputs.json" \
  --output /tmp/paper5-math-results
```

The command executes the twelve engine scripts serially and then the comparator. Read `/tmp/paper5-math-results/verification_summary.json`: it contains every comparison, all ten protocol controls, the category counts and any unresolved check IDs. A nonzero exit status or nonempty `unresolved` list requires investigation; raw engine results are retained. Existing nonempty result directories are refused rather than overwritten.

| Script pair | What it independently computes |
| --- | --- |
| `verify_foundations_*` | Dimensions, Euler–Lagrange/Noether identities, stress and scaling, boost and exterior-field relations |
| `verify_geometry_*` | ADM/shift, local gauge structure, lattice curl identity, metric work and gravitomagnetic relations |
| `verify_optics_*` | Isotropic RN series, null deflection, finite-endpoint relations and orbital expansions |
| `verify_quadrature_*` | High-precision analytic RN delay quadratures in both endpoint conventions |
| `verify_saved_*` | Arithmetic consistency of compact saved stationary integrals and a dropped-tail input control |
| `verify_gravity_*` | Literal static-metric curvature, stress metric variation and curved radial EL equations |

Everything this command reads is included in the paper folder. It does not fetch the 24 GiB field snapshots, import historical solver scripts, run a PDE/BVP simulation, or require access to the original checkout. See `EQUATIONS.json` and `CLAIM_EVIDENCE.json` for the link between these finite checks and the paper's claims.

The ten structural IDs are listed by category in the verification summary. They do not supply first-principles verification of a full Noether identity, Gauss-integrated Legendre relation, stress cancellation or coordinate scaling. `EQUATIONS.json` explicitly records the portions still supported only by historical evidence, including the curved ADM first-law boundary argument. Round 1 dispositions are in `reviews/ROUND1_DISPOSITION.md`.

Round 2's literal verdict was `SCOPED CLEAR`. The requested N1-R2 correction makes every multi-rule `AssociateTo` use a list. The runner rejects any `::` message in either Wolfram stream immediately after that kernel returns and before the next engine; there is no allowlist. It also requires all eight formerly omitted intermediate operands. The captured `WOLFRAM_DIAGNOSTICS.json` is re-scanned by package validation. Fourteen stream-message and eight missing-operand fixtures test this failure path, separately from the 157 paired rows and ten comparator controls. See `reviews/ROUND2_DISPOSITION.md` for the pre-lock scope and post-fix verification records.
