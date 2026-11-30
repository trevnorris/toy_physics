# Pass 2 change disposition

This is an author-written implementation and mechanical-check record, not a new independent referee verdict. The author's Pass 1 audit supplied the requested changes. Original evidence bytes and scientific review scope remain fixed; no Git command or physics evolution was executed during Pass 2.

| Requested item | Location and disposition |
|---|---|
| B2 wording | Abstract, Sec. 1 and Sec. 5.3 now say zero-modulus crossing. At fixed r the law is linear in f, with finite slope and no pole at f*. Validator rejects the superseded terms in manuscript prose. |
| Cartesian directional crossings | Sec. 5.3 reports the longitudinally varying fx/fw layers: none in uniform; fx only in coarse thin; both in refined thin; fw only in coarse thick. C12 selects all eight frozen geometry records. |
| N1 metric energy | Sec. 5.3 retains −1.1e−4 with the cross-term and +1.5% without, with the O(h²) and report-only-precision qualification. The numeric report anchor is in the registry. No ablation was replayed. |
| Explicit assumptions / G1–G3 | Framed box near the end of Sec. 1; Table 5 maps seven assumed mechanisms to independent tests and failure/gate status. The full gates remain visible in Sec. 7 and the conclusion. |
| Journal prose | Empty date; clean data/code availability section; Appendix A covers numerical methods, independent units and sampled-diagnostic limits. Internal review/checkpoint terms and raw SHAs are mechanically forbidden in the manuscript. |
| B1 restoration | `calculations/b1_saved_data.py` uses exactly three frozen JSONs; mean-of-ratios and opposition denominators/windows documented. Full precision is exported through the registry and TeX macros. E2 image mean is selected directly from the frozen closeout as the author clarified. Author Decision 2 closed. |
| Figure 3 | Raw and uniform-field-restored box/image points shown together; original longitudinal-mass alternative retained. Separate self-image estimate remains outside the plotted correction. |
| Paired CAS | SymPy 1.14.0 and Wolfram 15.0.1: 90 named identities in each engine, zero symbolic residuals, explicit assumption/coverage map for Eqs. 1–24 and accompanying controls. One Wolfram kernel, serialized runner, guarded 2 GiB/zero swap/no deadlines. Not independent review or microscopic derivation. |
| Eq. 6 / Eq. 13 | Explicit history integral; retarded unit vector/time and vanishing collinear transverse acceleration term. |
| Bulk low-frequency restrictions | Sec. 5.1 states chi_B=0 and the 6.00e−8 weak-loss tangent bound at ratio 1e−4, with its linear scaling and 0.1% target. Full saved literal retained. |
| Eq. 21 normalization | Single-face electric/kinetic energy identities followed by two-face doubling/halving and unchanged speed. |
| Virial grounding | Sec. 7 defines A and all six energy sectors, exposes prescribed stress weights, gives force hierarchy and interbody Coulomb binding, and quotes saved universal/area-collar/negative-collar diagnostics. |
| Mode census | Table 4 gives 3+9+3 branches, omega² and helicities for the added homogeneous 15-coordinate block only. Other brane/phase modes and absent gapless gravity remain explicit. |
| Bibliography | 24 scholarly entries; requested DOI/volume/page/year/edition metadata and new citations added. Popov confirmed by author; Decision 3 closed. Verification mirrors/access limits stay in LITERATURE.md. Wiechert primary scan was retrieved and read. Darwin full-text access limitation is recorded without inventing a reading claim. |
| Precision and typography | Leading zeros throughout; all 12 global extrema and guide observation time use macros; transmission shown as 1−defect; Table 2 signs matched; vector rest-offset notation; companion caption/fancyhdr styling. |
| Figure polish | Figure 1 roundoff label centered above the marker; Figure 5(b) legend names discrete center-frequency speed and continuum group speed. |
| Hygiene | Requested Kelvin PDF/PNGs and figure cache removed. Matplotlib cache is paper-local `_scratch/mpl-cache`. Third-party scans, caches and runtime logs are excluded from the release allowlist. |
| Reproduction / archive | Guarded saved-data rebuild, typesetting, package validator and standalone-copy reproduction completed. `pack_release.py` makes the deterministic allowlisted ZIP; `check_release.py` verifies/extracts and rebuilds solely from archive contents. Its separate saved result identifies the final archive checksum. |
| Visual inspection | All 19 Pass 2 pages inspected; final changed-page checks and PDF hash recorded in VISUAL_INSPECTION.md. Equations, figures, tables, citations, glyphs, float order and bibliography checked. |

The current machine-readable status and inventory are in `validation_results.json` and `validation_status.json`; the separate copy/archive records retain exact output comparisons. A hash check, symbolic identity or matching saved-data output is not independent scientific review. R4 and radius three were not touched. No paper-local artifact asserts a new gravity result or a closed microscopic obligation.

## Pass 2b polish disposition

The author reports that the full Pass 2 audit passed, subject to the five corrections below. The preceding table records the historical Pass 2 revision; the current candidate is **18 pages**, superseding its 19-page visual-layout entry. The frozen scientific review scope and all scientific data remain unchanged.

| Requested correction | Completed disposition |
|---|---|
| Blocking inequality typo | The literal newline in inline math is replaced by `r \ne 1`. `validate_package.py` rejects newline-containing inline dollar spans and emits their source lines before reporting failure. Regression: the saved original produces exactly one violation; the corrected source and display/escaped-dollar controls produce none. |
| Table 3 citation and containment | Explicit `Table~\ref{tab:units}` in Sec. 6.3; flexible here placement and a barrier before Sec. 7. Visually checked on pp. 13–14, before Eqs. (22)–(23). |
| Table 2 containment | Here-preferred placement and subsection barriers keep the delay table in Sec. 5.2, after its heading on p. 10. |
| Bibliography ending | 10-point bibliography text, 11-point leading, `bibsep=0pt plus 0.5pt`; 24 entries finish cleanly on p. 18. No overflow or orphan p. 19. |
| Wiechert hygiene | Removed `literature/wiechert1901.pdf` and `.txt`. The literature manifest records their removal while retaining the prior verification hash. The citation and DOI 10.1002/andp.19013090403 remain in LITERATURE.md and references.bib. Literature is excluded from the release allowlist. |

Guarded typesetting/validation, standalone-copy saved-data reproduction, archive creation and archive-only reproduction were repeated with 2 GiB memory, zero swap and no deadlines. The archive still includes all 11 calculation files: both CAS sources, their configuration/runner, the saved 90-pair results and summary, and the B1 reducer/configuration/output and documentation. No CAS engine or archived physics solver was launched. The existing scientific, numeric, figure and CAS artifacts match their pre-polish hashes. The inline-math check is mechanical syntax validation, not a physics assertion. See the current visual record, `STANDALONE_RESULT.json`, and the post-pack `RELEASE_CHECK_RESULT.json` for the exact package outcome. No Git command, out-of-directory edit, R4 continuation or radius-three evaluation occurred.
