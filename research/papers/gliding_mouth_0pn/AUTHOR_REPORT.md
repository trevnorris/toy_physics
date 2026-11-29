# Author inspection report — uniform-background plateau diagnostic

**Deliverable:** revised paper/PDF and standalone release explaining the dominant single-mouth plateau drift using the known uniform-return background, with raw results preserved.

**Baselines and scope:** scientific checkpoint a635c83c9f8394daf071c9c007cc9ce8d3977428; preceding paper commit f41aa494. Current Option B and background revisions are uncommitted. This pass performed zero PDE/ODE evolutions. All 105 evidence files, ten saved probe trajectories and the probe driver retain their hashes. No push, formal review round or production-state read; R4 and blind radius 3 remain untouched.

**Result:** the local quadratic background gives Fbg=D^2 X/(3 rho L^3). Adding this specified force to the mass diagnostic leaves maximum fractional carrier-mass discrepancies 9.232897136424167e-05 at L=128,N=255; 0.00021658451443262727 at L=96,N=191; and 0.00012370264415950682 at L=128,N=191. Raw maxima 0.012851150504968767 and 0.0303587483092016 remain reported. Mean accounted ratios are 0.9999331193080478, 0.9998422402806303 and 0.9999017469633138. All prior summary observables are unchanged. The harmonic sign in the supplied prompt is corrected: a=-omega^2 X yields a positive apparent-mass shift.

**Validation:** both CAS engines completed 101 matching zero-residual checks; the summary and figure rendering also completed under 2 GiB / zero swap / no deadlines. Commands, operands, literal output, source/input hashes and limits are preserved. Prior successful 96-check sources and the uncorrected summary are archived separately. The 24-page PDF has five figures, seven tables and 24 references; document and fresh-extraction checks accompany the rebuilt ZIP. The ZIP remains excluded from Git.

**Read:** manuscript.pdf Sec. 6.5 and Fig. 5; calculations/PROBE_METHOD.md; calculations/single_mouth_probe.json; calculations/verification.json; CLAIM_EVIDENCE.md; REPRODUCIBILITY.md; release/EXTRACTION_CHECK.json.

**Limits:** this is leading local background accounting of periodic trajectories, with D(t)^2 approximating D(t)D(0). It establishes no certified remainder bound or evolved open-domain limit. The finite-frequency measurements and microscopic obligations retain their earlier scope. Formal two-leg review, author metadata, licensing, venue and DOI remain open.
