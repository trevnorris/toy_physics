# Rebuilding Paper 6

The publication is pinned to `2dfc18470a78ed4efae8b4a4350295ae62956046`. Extract the distribution named in `release/DISTRIBUTION.json` into a new directory and run the following commands **from the extracted directory**. In the repository, use the Paper 6 directory instead. The first command tests the exact scientific payload identified by `release/RELEASE.json`. The second attaches the receipts after the guard has taken its final resource sample. Each log directory must be fresh. The distribution omits scratch directories.

```sh
python3 scripts/s11c_guarded_run.py --pool paper6-path-a --memory-gib 3 --tasks-max 64 --log-directory _scratch/s11c/paper6_r2_clean_rebuild -- python3 -B standalone_check.py
python3 scripts/s11c_guarded_run.py --pool paper6-path-a --memory-gib 3 --tasks-max 64 --log-directory _scratch/s11c/paper6_r2_attest -- python3 -B certify_release.py
```

Host prerequisites are a Linux systemd user manager, Python and the library versions in `validation/ENVIRONMENT.json`, licensed WolframScript, pdfTeX, Latin Modern, microtype, natbib, BibTeX and Poppler. All children inherit the three-GiB cgroup with zero swap and 64 tasks. There is no runtime, CPU or inactivity deadline. Kernel jobs are serial. The Python and LaTeX publication scripts make no network calls. Local WolframScript licensing is an external host prerequisite; the licensing client's network behavior has not been tested.

The first extraction probe rejected an empty temporary directory because an ancestor carried a marker named `.git`. The production probe tests the extraction itself and bounds parent discovery.

The standalone checker measures whether its temporary extraction starts empty and contains no Git metadata, with Git discovery bounded at its parent, removes all generated products and regenerates them. It checks the hashes of every member, rebuilds the PDF and page images, and verifies every indexed file in the clean directory. A Git sentinel on the child PATH denies and counts attempts to invoke Git. The checkout hash index contains the persistent `validation/TYPESET_CHECK.json` with the diagnostics and digests of the final LaTeX and BibTeX logs. The transient log files can be absent. To check that index alone, use the same guard with a fresh log directory and `-- python3 -B validate_package.py --hashes`.

## What is derived and what is checked

- The 300-entry metric-vertex comparison and 39 four-component dimensional residuals come from `evidence/A1/tensor_compare.json`. A1’s report quotes 38 dimensions. The core verifies the saved comparison. The Zenodo companion reconstructs three covariant Hessians and compares their entries with the two saved direct-vertex tensors.
- For the six angular form factors, SymPy reduces even angular moments recursively. Wolfram solves for a polynomial antiderivative plus the master integral and evaluates both endpoints. Each result is also compared with A1's bundle expressions. Both engines independently compare the heavy squared mass and the five bilayer masses. The first three dimension checks compare independent constants. The last three check the defining units of compressibility and two couplings.
- Both engines vary the unreduced four-form with its fixed-momentum Legendre term. Wolfram differentiates the normalized contravariant total stress and applies the explicit Lorentz projector in normal coordinates. SymPy differentiates the mixed stress. They construct the time and acoustic symbols from first variations of density, flux and source; the determinant alone cannot fix the sign of the vacuum gradient. They take the kernel-origin and proper-time-window limits and solve for the PV subtraction weights.
- The boundary suite compares exact expressions in both engines before testing their expected values. Its form changes reverse the vacuum stress sign, omit the projector subtraction, remove the fixed-momentum term or the phase vertex, delete the Maxwell contact weight, and change a factor in each dimensioned term. `calculations/boundary.json` records the nonzero discrepancies. Separate controls damage the engine output, mass lists and message summaries in memory to test the comparator. All accepted engine streams and exact results are retained.
- `calculations/bounds.json` reduces saved certificate margins and classification tables. It does not rerun the stage interval quadratures, cosmologies or PDE solvers. Negative-time vanishing is analytic; the inverse quadratures use positive times. Numerical macros identify sources, selectors and rounding in `NUMBER_PROVENANCE.json`.

## Sources and execution history

Twenty A1 annexed summaries are packaged as regular files for annex-free rebuilding (1,582,362 bytes, about 1.58 MB or 1.51 MiB). The 91 bulk raw chunks total 350,157,185 bytes (about 0.33 GiB) and remain pointer-only. `SOURCE_MANIFEST.json` identifies the plain summaries and the exact excluded link blobs. The four stage manifests are unmodified. Historical upstream scratch guard receipts, including A2’s earlier geodesic source, are outside committed Git history.

A1’s manifest records 11 historical runs containing 57 diagnostic-marker strings. A3a preserves the superseded exit-2 quadrature run with four Wolfram messages on five diagnostic lines; its replacement is `checks_clean_wolfram`. The original Paper 6 runs included a Python comparator parse failure, a preliminary typesetting failure, and an inventory failure on extensionless annex keys. The new revision also preserved the first rejected Wolfram attempt. A solved trace constant was passed as a substitution rule, producing one kernel message and one diagnostic line. The corrected derivation and the final clean rebuild each produced zero kernel messages and zero diagnostic lines. The all-attempt history therefore contains one Paper 6 kernel message. The original stream and object are in `validation/rejected_wolfram/`.

The final assembly guard creates the immutable scientific ZIP. The clean rebuild tests its exact bytes. After both guards exit, the distribution binds that unchanged ZIP, both complete receipt sets, `validation/RUN_HISTORY.json`, and `release/STANDALONE_RESULT.json`. Each summary records resource limits, null deadlines, sampled swap, peak memory, outcome and raw receipt SHA-256s. `release/DISTRIBUTION.json` identifies the transport ZIP and its member index. This ordering lets the measured outcome refer to the exact archive it tested without creating a checksum cycle. Rebuilding on another host yields new resource observations; byte identity applies to the scientific payload.

## Recreating the release files

Round 2 returned **SCOPED CLEAR**, with zero blocking findings, for the submitted version. This was an independent, AI-assisted technical review. External peer review remains separate. The pre-lock edits have their own rebuild and verification records. The Round 2 verdict applies to the bytes the reviewer examined. [Round 2 review](reviews/ROUND2_VERBATIM.md) · [Disposition of all six notes](reviews/ROUND2_DISPOSITION.md)

The three release ZIPs are local, gitignored build outputs, following the Paper 5 convention. `pack_release.py` regenerates the scientific payload, `certify_release.py --from-recorded` binds the original closed receipts, and `replication/bundle.py` regenerates the Zenodo ZIP deterministically. Run these commands from the package directory of a checkout containing the published files. The receipt option preserves the original measurements so that the distribution and its deposited digest can be reproduced. A fresh scientific rebuild uses the commands at the top of this document and produces host-specific guard receipts.

```sh
python3 scripts/s11c_guarded_run.py --pool paper6-path-a --memory-gib 3 --tasks-max 64 --log-directory _scratch/s11c/paper6_repack_core -- python3 -B pack_release.py
python3 scripts/s11c_guarded_run.py --pool paper6-path-a --memory-gib 3 --tasks-max 64 --log-directory _scratch/s11c/paper6_repack_distribution -- python3 -B certify_release.py --from-recorded
python3 scripts/s11c_guarded_run.py --pool paper6-path-a --memory-gib 3 --tasks-max 64 --log-directory _scratch/s11c/paper6_repack_zenodo -- python3 -B replication/bundle.py release/paper6-zenodo.zip
```
