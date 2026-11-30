# Paper 2 — Pass 2b deposit candidate

[manuscript.pdf](manuscript.pdf) is the journal-style manuscript; [manuscript.tex](manuscript.tex) is its editable source. It presents conditional classical charge transport, dual electromagnetism and guided light, with the retained failures and gravitational gates. The package is uncommitted and unpublished.

Scientific evidence is fixed at **3b9e18415017f3dcdee0f21771ab17ce8290fef8**. The user-designated status is **reviewed**, with the literal scope and limitations in [REVIEW_STATUS.md](REVIEW_STATUS.md). The author reports that Pass 2 passed the full scientific, numerical, bibliographic and visual-PDF audit, subject to one typo and four layout/hygiene corrections. This Pass 2b candidate incorporates those corrections and has an 18-page manuscript. It stops for author inspection; no new independent review was commissioned. No result from concurrent Paper 3 work is included.

Read [AUTHOR_REPORT.md](AUTHOR_REPORT.md) for the handoff and [AUTHOR_DECISIONS.md](AUTHOR_DECISIONS.md) for outstanding author choices. [LITERATURE.md](LITERATURE.md) documents primary-source verification and bibliographic scope and access qualifications; [references.bib](references.bib) contains the verified entries.

The evidence and reproduction layers are separate:

- [SOURCE_MANIFEST.json](SOURCE_MANIFEST.json) enumerates 172 immutable original files with Git blob identity, byte size and SHA-256. `evidence/` preserves their original bytes. `SOURCE_SELECTION.json` is the fixed export inventory, not a query against current HEAD.
- [CLAIM_EVIDENCE.md](CLAIM_EVIDENCE.md) and its JSON counterpart map 18 claim groups to assumptions, report sections, exact saved selectors, source/configuration and limitations.
- [NUMBER_PROVENANCE.json](NUMBER_PROVENANCE.json) records full numeric literals, units, preparation, windows and rounded forms. Figure samples have an additional literal registry in [figures/FIGURE_DATA.json](figures/FIGURE_DATA.json). Full-precision B1 corrections are reproduced from frozen saved data; N1 metric controls retain only their originally reported precision.
- `figures/` contains five vector PDFs and input/output hashes. Rendering uses frozen saved values and explicitly hashed B1 saved-data reductions; it runs no archived solver, trajectory interpolation, root solve, fit or physics experiment.
- [calculations/README.md](calculations/README.md) documents the B1 denominator/window choices and paired SymPy/Wolfram verification, with a coverage map for Eqs. 1–24. These are author-written checks, not independent review.
- `release/paper2-pass2.zip` (the stable filename, updated for Pass 2b) is the clean standalone archive produced by `pack_release.py`; `check_release.py` verifies its inventory and rebuilds it without the checkout or network.
- [REPRODUCIBILITY.md](REPRODUCIBILITY.md) gives standalone build, guarded rendering and validation commands. `validation/` contains mechanical results and the visual inspection record.

For a typeset-only build with the listed TeX dependencies installed:

```sh
bash build.sh
```

This command uses only files inside this directory and does not regenerate figures or physics. Python dependencies are in `requirements.txt`. All new scripts have explicit input/output arguments except the fixed-location typesetting wrapper. The copied guard is byte-identical to the designated guard and uses its existing machine-wide admission registry; no containment settings are changed. Paper-local `_scratch/` holds runtime logs only.

No production states were loaded, no radius-three evaluation was made, and no R4 continuation was launched. R4 remains at accepted outer step 10. No shared solver, measurement, status, Paper 1 file, Git policy or another session's file was modified. No files were staged or committed.
