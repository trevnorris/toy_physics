# Paper 5 author report

Baseline: `bd6919ee92966206599d221072aef507c47db816`. Uncommitted publication package: 14 pages, 8 vector figures. No push or historical B1/B2/B3 producer execution occurred. The paper tests an assumed classical covariant parent with supplied gravity.

Validation: **1435/1435**. Paired verification: **157** rows = **137** positive checks + **10** structural diagnostics + **10** invalid-input controls; **10** comparator corruption controls; dimensional closure **10/10**. Six direct quadrature/closed-form comparisons also pass in both engines. Counts are not independent empirical confirmations. Catalogued: 28 equations, 102 numeric macros, 72 ledger rows, including 54 inherited rows preserved byte-for-byte.

Post-fix Wolfram verification: all six stdout/stderr pairs contain zero messages, with no allowlist. All eight previously omitted intermediate operands are emitted. The message guard rejects 14 injected-message fixtures and eight missing-operand fixtures. The representative virial maximum is now a sourced macro with all six saved operands retained.

LaTeX/BibTeX: zero warnings, overfull/underfull boxes or missing glyphs. Every page and figure was inspected; `VISUAL_REVIEW.json` pins their bytes. The 517-file snapshot excludes 24 GiB annex chunks and records their immutable pointer.

`release/RELEASE.json` and `release/STANDALONE_RESULT.json` record the archive and fresh-extraction test outside the payload. Final acceptance requires a passing byte-identical rebuild and fresh paired verification. `OUTPUT_HASHES.json` pins the payload inventory without circular self-hashes.

## New qualification requiring independent attention

For fixed areal endpoints and conserved `b=L/E`, both analytic legs integrate the Binet forcing and differentiate its roots in-engine; together with high-precision RN quadrature they give **db/dm = 2S - 1/S**. The historical review's `2S` is the large-S term, not exact; its delay coefficients are reproduced. Historical artifacts remain unchanged. The detailed `2.8e-8` fixed-b delay discrepancy is also reported separately from the blanket `5e-9` bound.

## Scope retained

Retained qualifications: ppm-scale central estimates with wider envelopes; finite-time persistence; both Coulomb centroids; magnetic/preparation effects; raw versus matched TT work; memory versus solver endpoints. Uniform curl tests shift covariance. Spatial rho^-3, higher measured endpoint-delay coefficients and five nonfinite interior orbits remain excluded.

Open: microscopic G_ind, UV form factors, vacuum relaxation, draining-mouth attraction, paused R4, blind R3, asymptotic stability, equilibrium Love response and live Einstein two-body dynamics.

## Hashes and preservation

- Manuscript SHA-256: `b3b9d1be748f5e7de309aefd7dcfb760c6e1f6f8e7c3de40481d7bbf95ea6ea6`
- Source-manifest SHA-256: `a259b23391619559db22686c6aec700571b73f75a570bcd7623cd827f222657b`
- Hashes: B1 880 references (including repeated/local entries); B2 774 current + 9 historical; B3 12559; zero mismatches through annex links.
- Immutable HEAD and tracked baseline are unchanged. Unrelated pre-existing untracked files are outside this package.

Read `manuscript.pdf`, `CLAIM_EVIDENCE.md`, `PARAMETER_LEDGER.json`, `REPRODUCIBILITY.md`. B1–B3 have scoped `SCOPED CLEAR` verdicts. Paper 5 Round 1 returned `REVISE`; Round 2 returned literal `SCOPED CLEAR`, zero blocking findings and zero physics errors, verifying closure of B1/B2 and N1–N10. Both verbatim reviews and dispositions are in `reviews/`. N1-R2/N2-R2 pre-lock fixes have separate post-fix verification; this does not retrospectively extend the review to edited bytes. Awaiting user verification and locking. AI-assisted independent technical review, not external peer review.
