# Nonlocal induced gravity and dynamical vacuum exchange

[Read Paper 6](manuscript.pdf) · [Claim and evidence catalog](CLAIM_EVIDENCE.md) · [Reproducibility](REPRODUCIBILITY.md)

The paper tests the propagator and vacuum obligations of the E2 brane–bulk model. Five proof modules cover sharp-cutoff instability, a stable composite scale hierarchy, finite-depth transverse modes, fixed-flux sensitivity and the boundary of open vacuum relaxation.

The reference source tree is `2dfc18470a78ed4efae8b4a4350295ae62956046`. The package includes the finite data for the paper, independent exact checks, all figure sources, and the images used for page inspection. [Parameter ledger](PARAMETER_LEDGER.json) · [Notation](NOTATION.json) · [Equation catalog](EQUATIONS.json)

Use the [distribution and its detached digest](release/DISTRIBUTION.json) for transfer. It contains the scientific ZIP and the closed guard receipts. The extraction test discards the publication products and rebuilds them with the bundled loader, guard and evidence. [Release](release/RELEASE.json) · [Standalone result](release/STANDALONE_RESULT.json)


## Review and release

Round 2 returned **SCOPED CLEAR**, with zero blocking findings, for the submitted version. This was an independent, AI-assisted technical review. External peer review remains separate. The pre-lock edits have their own rebuild and verification records. The Round 2 verdict applies to the bytes the reviewer examined. [Round 2 review](reviews/ROUND2_VERBATIM.md) · [Disposition of all six notes](reviews/ROUND2_DISPOSITION.md)

The three release ZIPs are local, gitignored build outputs, following the Paper 5 convention. `pack_release.py` regenerates the scientific payload, `certify_release.py --from-recorded` binds the original closed receipts, and `replication/bundle.py` regenerates the Zenodo ZIP deterministically. [Rebuild commands](REPRODUCIBILITY.md)
