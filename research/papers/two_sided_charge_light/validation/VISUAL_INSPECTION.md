# Pass 2b visual PDF inspection

Inspected manuscript: `manuscript.pdf`, **18 pages**, SHA-256 `1e06d342fc2eaf4843bfc32f758c0b1f42157f6280fa33aa5421ab1e0dc0320c`.

The final PDF and saved pre-polish PDF were rendered with Poppler at 110 dpi. Changed raster pages are **10, 11, 13, 14, 15, 16, 17 and 18**; each was visually inspected. Pages 1–9 and 12 are pixel-identical to the previously inspected Pass 2 manuscript (page 12 was also inspected again). The former page 19 is gone. Runtime images, before/after comparison and the inline-math regression are paper-local under `_scratch/pass2b/`, excluded from the release archive.

- **Page 10 / Sec. 5.2:** Table 2 follows the subsection heading and its preparation paragraph; the caption, matched signed delays, table rules and Fig. 4 remain legible. The table no longer floats above the subsection heading.
- **Page 11 / Sec. 5.3:** the inequality renders as `r ≠ 1`, with a genuine not-equal symbol. The zero-modulus formula, directional crossing discussion and metric-energy qualification are intact, with no broken equation or overflow.
- **Pages 13–14 / Sec. 6.3:** the prose explicitly cites Table 3. The table is before the Sec. 7 heading; Eqs. (22) and (23) follow together below it. The conversion cells and single-/two-face normalization remain readable.
- **Pages 15–16:** shifted mode/obligation tables, gravitational gates, interpretation and data/code availability remain readable; equations and table numbering are intact.
- **Pages 17–18:** appendices and optical diagnostics are intact. All 24 bibliography entries fit by page 18; references [22]–[24] are present at the end. Bibliography text remains 10 point, with 11-point leading and compact entry spacing. There is no trailing orphan page, clipped text, collision or overflow.

The final TeX log has no overfull boxes, unresolved references/citations or missing-character diagnostics. Five vector figures, six tables and 24 references remain. The validator finds zero newline-containing inline-math spans; its helper rejects the actual saved pre-polish typo and accepts displayed-math and escaped-dollar controls. This is author visual/mechanical QA, not a newly commissioned independent scientific review.
