# Publication-package validation

Author checks only; formal two-leg review remains pending.

- 25-page PDF, five vector figures, seven numbered tables, 24 references. All floats are referenced; figures follow first-citation order. TeX/BibTeX warnings, unresolved references and overfull boxes are absent. All rendered pages were visually inspected, including the cluster tensor, LLR convention, eight-row refinement table and Appendix C. Abstract count: 211 words, treating each inline formula as one token (method in calculations/editorial_counts.json).
- Both CAS engines passed 111 checks in exact name/order lockstep, each run once under pooled 2 GiB / zero swap / no deadlines. Prior endpoint-limit notices remain recorded; no new Wolfram diagnostics. Ten new identities cover leading cluster self stress, cross-gradient tensor, cross momentum/stress and conditional balancing cancellation.
- Only three new PDE cases ran: dt-0.3, dt-0.5 and dt-1. The earlier ten raw outputs and observable fields are unchanged. Every case retains source/configuration hashes, guard command, actual stdout and limits. The summary verifies matching windows/preparations and reports all signed errors and two-level extrapolations without an expected-accuracy acceptance target. Low-frequency damping does not show fourfold convergence.
- All 105 evidence files, the faithful static_box_bias.py and static-collapse output remain untouched. No baseline two-body PDE, ODE, blind-radius or production-state run occurred. The 111-check sources, summary and figures have current execution records; earlier sources/results remain archived separately.
- The release check rebuilds and validates a fresh extraction without Git or the source checkout and inspects 57 launch plans. It executes zero numerical workloads. Actual file count and archive SHA-256 appear in release/EXTRACTION_CHECK.json and release/SHA256SUMS. The archive excludes scratch/build/cache output and itself. It remains an author-inspection release candidate, with no assigned license/DOI.

Scientific baseline: a635c83c9f8394daf071c9c007cc9ce8d3977428. Preceding paper commit: a19bedbc. No new commit or push; R4 and blind radius 3 unchanged.
