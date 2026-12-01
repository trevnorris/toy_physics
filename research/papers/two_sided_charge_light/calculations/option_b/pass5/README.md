# Pass 5 author-written supplement

## Scope and scientific interpretation

These are author-written post-baseline supplement controls, not yet independently reviewed. The fixed 172-file evidence layer is untouched. The unchanged paired CAS layers (116 and 40 checks) were not replayed; this directory adds 27 paired checks. No production state, R3 evaluation or R4 continuation is used.

The primary fixed-k result comprises `optics/resolvent_probe_results.json` (width 2, 800 ramp intervals), `resolvent_wide_results.json` (widths 8 and 4, all four meshes) and `resolvent_thin_results.json` (width 2, the three other meshes). Together they contain twelve unique mesh/width cases. The separate `fixed_k_results.json` retains the first stiffness-eigensolve conditioning control; it is not substituted for the primary rates. The original source/configuration bytes accompany each output. `optics/cusp_results.json` contains three fixed-grid eigenprofiles. `analytics/analytic_results.json` contains high-precision conditional conversions and saved-data reductions, and the three symbolic JSONs preserve each engine and their comparison.

The conservative sharp-profile launch tests coherent amplitude transfer before discrete recurrence, not destruction of total Hamiltonian. The finest measured/theoretical amplitude-rate ratios are 0.916122940682626, 0.958110942311922 and 0.9785828404038034 for widths 8, 4 and 2. Mesh sensitivity and all three fit windows are retained. The earlier exact-eigenmode uniform packet cannot test transfer into an initially unoccupied continuum.

## Reproduction and containment

Ordinary paper reproduction reads these completed outputs; it executes no eigenproblem, physics, root, quadrature or CAS here. Optional new computations require the included shared guard, fresh log/output paths, zero swap and no time deadlines. Do not overwrite or replay the completed results to rebuild the paper. Python numerical sources use NumPy/SciPy; analytic conversions use mpmath; symbolic sources require SymPy and a licensed Wolfram engine. All paths are explicit input/output arguments and resolve within the standalone package. See `optics/METHODS.md` and `analytics/FORMULAE.md`.

Example for an explicitly authorized new computation (replace the output and log directories with fresh paths):

```sh
python3 scripts/s11c_guarded_run.py --pool paper2-new-fixed-k --memory-gib 6 --log-directory _scratch/new-guard -- python3 calculations/option_b/pass5/optics/fixed_k_resolvent.py --input calculations/option_b/pass5/optics/resolvent_probe_config.json --output _scratch/new-result.json
```

Runtime admission/launch records stay under `_scratch/`; portable scientific provenance is in `OPTION_B_MANIFEST.json`. Guard failures have no unguarded fallback.
