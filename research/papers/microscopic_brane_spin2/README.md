# Paper 4: microscopic brane architectures

A standalone author package pinned to `185ad1a739e1005c70c2924758ba561adf6e4a87`. Read `manuscript.pdf`, then `AUTHOR_REPORT.md` for scope and review status. The manuscript distinguishes imported covariance and source assumptions from consequences, conditional probes, and unresolved microscopic physics.

The package contains the full manuscript and appendices, six vector figures, an immutable source snapshot, a schema-version-2 parameter ledger preserving all 34 Paper 3 rows, numeric provenance, equation and claim coverage, primary-source literature records, and four paired SymPy/Wolfram verification programs. Positive checks, structural diagnostics and corrupted-input controls have disjoint totals. The new package is for orchestrator audit and fresh independent non-author review; it is not externally peer reviewed. The literal Round 2 package-review verdict remains `REVISE`; see `reviews/ROUND2_DISPOSITION.md` for this author response and `reviews/ROUND1_DISPOSITION.md` for the preceding revisions.

`SOURCE_SELECTION.json` mirrors `SOURCE_MANIFEST.json` by the locked Paper 3 blueprint convention.

## Rebuild

Use Linux with Python, the versions in `requirements.txt`, TeX Live with pdfLaTeX/BibTeX and Latin Modern, Poppler (`pdfinfo`, `pdftotext`, `pdftoppm`), and Wolfram Engine 15.0.1 (`math` on PATH) for the paired suite. A Wolfram licence is required. Byte identity is tested in the recorded author environment; another font/toolchain version may change PDF bytes.

Every command below runs within the included resource guard. It needs a working `systemd --user` service and access to the real user's shared guard registry. Memory is capped at 2 GiB, swap at zero, and no wall, CPU-time or inactivity deadline is imposed. The 64-task allowance accommodates native Wolfram threads; it does not authorize additional Wolfram kernels. The driver runs one kernel at a time and refuses to start one when any Wolfram kernel is already live. Use a fresh log/output directory for each explicitly selected run.

From this directory:

```sh
python3 scripts/s11c_guarded_run.py --pool p4-rebuild --memory-gib 2 --tasks-max 64 --log-directory _scratch/s11c/rebuild -- python3 reproduce.py --input . --output build
python3 scripts/s11c_guarded_run.py --pool p4-verify --memory-gib 2 --tasks-max 64 --log-directory _scratch/s11c/verify -- python3 calculations/run_verification.py --input calculations/verification_inputs.json --output _scratch/fresh-verification
python3 scripts/s11c_guarded_run.py --pool p4-validate --memory-gib 2 --tasks-max 64 --log-directory _scratch/s11c/validate -- python3 validate_package.py --input . --output validation
```

`reproduce.py` regenerates metadata, numbers, tables, coverage, claims, figures and PDF. It does not launch CAS or execute any historical producer. `snapshot_baseline.py` documents the original extraction and is not a rebuild step. Do not change or replay the files under `evidence/`.

## Release check

The archive is `release/paper4-185ad1a7.zip`. Its complete extraction/rebuild and fresh paired verification are recorded in `release/STANDALONE_RESULT.json` beside the archive. This record is outside its own payload to avoid a recursive archive hash.

```sh
python3 scripts/s11c_guarded_run.py --pool p4-standalone --memory-gib 2 --tasks-max 64 --log-directory _scratch/s11c/standalone -- python3 standalone_check.py --input release/paper4-185ad1a7.zip --output _scratch/standalone --verify --report release/STANDALONE_RESULT.json
```

`pack_release.py` uses an explicit allowlist and fixed ZIP metadata. No script stages, commits or pushes. The two research paths discussed in the manuscript, held-out 2PN calculations, blind R3, and paused R4 are not executed by this package.
