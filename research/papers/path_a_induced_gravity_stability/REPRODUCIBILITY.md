# Rebuilding Paper 6A

Use this directory as the working directory, either in a source checkout or after extracting the deposit. There are no Git dependencies in the scientific build. All scientific and release commands require the bundled Linux systemd-user guard. They run with a 3 GiB cap, 64 tasks, zero swap, and no CPU, wall-clock or inactivity deadline. A licensed local WolframScript installation is required. The Python and TeX build scripts make no network calls. Software versions are in `validation/ENVIRONMENT.json`. Install the Python packages in `requirements.txt` in the active interpreter, including python-flint; an existing installation on PYTHONPATH also works. The host supplies pdfTeX, Latin Modern, BibTeX and Poppler. PDF dates, fonts, renderer resolution and archive metadata are fixed.

```sh
guard6a() {
  job=$1
  shift
  python3 scripts/s11c_guarded_run.py --pool paper6a-stability --memory-gib 3 --tasks-max 64 --log-directory "_scratch/s11c/$job" -- python3 -B "$@"
}
guard6a source-hashes validate_package.py --hashes
guard6a repack-core pack_release.py core
guard6a verify-core standalone_check.py release/paper6a-science.zip
guard6a repack-zenodo pack_release.py zenodo
guard6a verify-zenodo standalone_check.py release/paper6a-zenodo.zip
```

Use a fresh guard directory name when repeating a command. The two ZIPs and transient build logs are gitignored. The first pack command reads the Git-visible scientific inputs and products. The second includes the recorded closed receipts, so regenerated ZIPs reproduce the published bytes even though fresh runs consume different resources. The clean checker authenticates every file, removes all generated scientific products, and regenerates them in a fresh extraction. It intercepts Git on PATH, counts actual attempted calls and checks that the regenerated scientific ZIP matches byte-for-byte. In deposit mode it additionally verifies SHA256SUMS and regenerates the outer archive.

## Arithmetic and evidence

The saved stage checkpoints are A1 at `276c43ad0232b651320075a1adbc07dbc217f2cd` and A3a at `6fd552fb86eb95f0fe6a75208c0d1529919185f3`. SOURCE_MANIFEST.json records the source Git identities, the compact bytes in the locked monograph, and the 91 excluded annex link records (350,157,185 bytes). This release contains none of those raw chunks. The additional phase-space scan uses the published Arb functions through a new population constructor and driver; it executes no upstream producer.

- **Interval certificates.** The arithmetic uses python-flint 0.8.0 at 230 bits. The exterior expands through order five with a Cauchy remainder. Euclidean coverage uses exact rational parameter nodes, interval interpolation, a low-momentum estimate and a high-momentum sign proof. A bank segment is accepted if a direct complex enclosure separates it from zero or degree-eight Bernstein controls after rotation lie strictly in an open half-plane with their analytic error included. Otherwise it is bisected. Half-width below the unresolved precision floor raises an error. A winding is accepted only if its enclosure contains a unique integer. Real-axis indentations, origin limits and analytic branches are explicit in `lib/`.
- **Species extension.** The archived 4- and 10-scalar brackets are immutable controls. For each new multiplicity, the driver evaluates ratios 0.05, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9 and 1 in both windows and bisects the first detected birth to width at most 0.001. It saves every additional probe, both channels, the enclosed winding and the exterior margin in results/species_probes.jsonl. An empty bracket means that the grid detected no transition. No continuum monotonicity in ratio or species count is assumed.
- **Positive-time and static checks.** The inherited angular kernels use analytic logarithmic primitives. The finite static integrals use 32- and 64-point Gauss–Legendre panels with the exponential tail cut at scaled argument 80. The cut inversions compare 48- and 96-point panels, with oscillatory-tail absolute tolerance 5e-11 and recorded tail error estimates. The independent de Hoog inversion uses 65-decimal working precision and degrees 36 and 55. The positive-time difference is a comparison of numerical procedures, not a rigorously bounded quadrature error. Negative-time support follows by analytic contour closure.
- **Exact constructions.** SymPy reduces the angular moments recursively; Wolfram finds the polynomial total derivative and performs the endpoint evaluation. Both engines construct the metric Hessian and compare its entries to both archived direct tensors. At time-directed Euclidean momentum 36 of the 300 entries are nonzero and 264 vanish by transversality. They evaluate the signed heat sums, solve the scale match, project the threshold densities, reduce the sharp endpoint, and compute the phase-shift and healing integrals. The programs compare expression trees, including the Mathematica `Erf` / SymPy `erf` translation. Five changes of physical terms have nonzero discrepancies. The separate rejected comparator and message-control cases are exercised in memory.
- **Inspection.** VISUAL_REVIEW.json binds every published page raster, every vector figure and the reviewed contact sheets by SHA-256. The TeX and BibTeX diagnostic scans are in validation/TYPESET_CHECK.json.

## Receipt and archive ordering

The scientific ZIP is sealed first. Its clean-directory rebuild produces the standalone result. The deposit then carries validation/RUN_HISTORY.json and release/STANDALONE_RESULT.json with the complete pre-deposit receipts, including raw file bytes in base64 and individual SHA-256s. The outer deposit's own verification necessarily accompanies it as the detached release/ZENODO_REBUILD.json. Its SHA-256 binds that observation to the tested ZIP. Host-specific receipt times and peaks are historical inputs when repacking.

The first Wolfram invocation emitted one parser diagnostic before producing any scientific output. Its receipt is retained under the authorized historical exception. The first completed kernel produced zero messages; its initial Python comparator rejected a spelling difference for the error function. The final paired verification and both clean-extraction procedures enforce zero kernel messages and zero diagnostic lines. Historical and accepted counts are recorded separately.
