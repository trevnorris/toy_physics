# Nonlocal induced gravity and dynamical vacuum exchange

[Paper 6 (PDF)](paper/manuscript.pdf) · [Equation and calculation guide](replication/README.md) · [Claim evidence](paper/CLAIM_EVIDENCE.md)

This deposit contains the paper and the scripts for its derivations. The original publication files occupy `paper/`. The companion in `replication/` adds the original numerical and symbolic source needed to follow the results back to their field equations, a self-contained input library, and a new independent check of the complete metric tensor. The source checkpoint is `2dfc18470a78ed4efae8b4a4350295ae62956046`.

## Rebuild the publication

Extract the ZIP. Open a shell in the directory containing this README. The following command verifies the released files, prepares the derivation library, independently reconstructs the tensor and five analytic identities, and rebuilds the paper from a clean directory. Its results are in `paper/_scratch/s11c/deposit-rebuild/reader-rebuild.json`. Use a fresh log directory on subsequent runs.

```sh
python3 paper/scripts/s11c_guarded_run.py --pool paper6-path-a --memory-gib 3 --tasks-max 64 --log-directory paper/_scratch/s11c/deposit-rebuild -- python3 -B replication/rebuild.py
```

The full rebuild uses Linux with a systemd user manager, Python 3.12, SymPy, Matplotlib, Pillow, licensed WolframScript, TeX Live with pdfLaTeX and BibTeX, and Poppler. The reference versions are in [the environment record](paper/validation/ENVIRONMENT.json). The compact tests and the manuscript use only the files in this deposit. For optional interval and differential-equation calculations, the scientific Python dependencies are pinned in [requirements-derivations.txt](replication/requirements-derivations.txt). The Wolfram kernels run serially.

## Recalculate a derivation

List the named calculations or inspect their inputs without running a solver.

```sh
python3 -B replication/reader.py list
python3 -B replication/reader.py plan flat-tensor
```

To construct both direct one-loop tensors from the vertices and compare them componentwise with the covariant expansion, use the following separate computation. It writes the raw matrices and comparison to a fresh directory.

```sh
python3 paper/scripts/s11c_guarded_run.py --pool paper6-path-a --memory-gib 3 --tasks-max 64 --log-directory paper/_scratch/s11c/tensor-run -- python3 -B replication/reader.py run-tensors reader-results/tensors
```

For a single calculation, replace the reader subcommand with, for example, `run rigid-active-gap reader-results/rigid-gap` and choose a fresh guard log. The [reader guide](replication/README.md) covers the five proof modules, including the distinction between a symbolic derivation, a numerical certificate and a saved observable.

`SHA256SUMS` authenticates every deposited member except the checksum list itself. A detached archive checksum accompanies the ZIP. Round 2 returned **SCOPED CLEAR**, with zero blocking findings, for the submitted version. This was an independent, AI-assisted technical review. External peer review remains separate. The pre-lock edits have their own rebuild and verification records. The Round 2 verdict applies to the bytes the reviewer examined. [Round 2 review](paper/reviews/ROUND2_VERBATIM.md) · [Disposition of all six notes](paper/reviews/ROUND2_DISPOSITION.md)

The three release ZIPs are local, gitignored build outputs, following the Paper 5 convention. `pack_release.py` regenerates the scientific payload, `certify_release.py --from-recorded` binds the original closed receipts, and `replication/bundle.py` regenerates the Zenodo ZIP deterministically. [Archive regeneration commands](paper/REPRODUCIBILITY.md)
