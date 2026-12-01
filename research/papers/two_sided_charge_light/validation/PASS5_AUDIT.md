# Pass 5 / Option 5A closeout audit

## Artifact and boundaries

The inspected manuscript is 29 pages, with main text/data availability ending on
page 21, seven vector figures, fourteen tables and 42 references. Its SHA-256 is
f6db1d10914eff479fc1a246b2404ecd48a8535a24aeb70c27720ff1bb9abe9b.

All edits are paper-local. No Git command, production-state load, R3 evaluation,
R4 continuation, shared-research edit or independent-review launch was used.
The 172 frozen files (9,344,275 bytes) still match baseline
3b9e18415017f3dcdee0f21771ab17ce8290fef8. The baseline review scope is quoted
literally in REVIEW_STATUS.md. Round 3's author-reported verdict is
“Minor Revision”; no full Round 3 review file was supplied. New Pass 5 work is
author-written, not yet independently reviewed.

## Scientific/numerical disposition

- Twelve primary fixed-k mesh/width cases, three cusp eigenprofiles and the
  new analytic/saved-data conversions are complete. The first twelve-case
  stiffness-eigensolve output remains a separate conditioning control.
- Finest amplitude-rate ratios for widths 8, 4 and 2 are
  0.916122940682626, 0.958110942311922 and 0.9785828404038034.
  Nonmonotonic mesh behavior and all three fit windows remain in Table 4.
- Primary full-resolvent/midpoint overlap differs by at most
  1.8957336268638653e-6; midpoint relative energy error is at most
  7.526878920138813e-8. The first method's 0.03135170352322753 overlap
  discrepancy is disclosed, not replaced or described as a physical effect.
- Coherent decay is conservative and pre-recurrence. The coarse uniform exact
  eigenmode launch remains a propagation/slowdown control.
- New paired author-written CAS: 27/27. Prior 116/116 and 40/40 layers were
  preserved without replay. Raw engine residuals, source/configuration hashes
  and the paired comparison are bundled.
- Physical interface widths are conditional classical extrapolations under
  the explicit Hubble energy criterion and imported photon calibration.
  Thickness rows are separate physical speed calibrations. Complete trace
  coupling is a stationary-body consistency condition, not a tensor completion.

All new numerical/CAS/presentation runs used shared guarded admission with
memory caps, zero swap and no wall/CPU/inactivity deadline. No guard fallback
or new registry exception was used in Pass 5. Durable runtime logs remain
under _scratch/s11c/pass5-* and are excluded from release payload.

## Mechanical, visual and standalone checks

The final mechanical verdict is pass, with no errors:

- 172 frozen source identities, 161 separately inventoried supplement files;
- 3,188 selected numbers, 2,532 plotted selectors, 12 explicit global extrema;
- 38 claim groups and 1,638 exact evidence selectors;
- 98 compatible dimensional checks and 3 intentional negative controls;
- zero inline-math newline violations, unreferenced floats, undefined
  references/citations, overfull boxes or missing glyphs.

All 29 pages were visually inspected at 110 dpi. Figure 1 is the dependency
diagram; no geometry sketch is present. The cusp/f-star annotation, plus signs,
small-number notation, equation glyphs and table captions were inspected.
Float placement removes sparse standalone figure pages; the bibliography ends
cleanly on page 29 without an orphan tail. See VISUAL_INSPECTION.md.

A fresh explicit-inventory copy reproduced all 28 deterministic outputs
byte-for-byte and passed mechanical validation. Its payload contained 401 files;
the command/result inventory is STANDALONE_RESULT.json. Reproduction executed
only the independent saved-data whitelist and presentation tools: no physics,
eigenproblem, root/quadrature or CAS replay. PDF timestamps may differ.

## Exact archive check and stopping point

The standalone archive is release/paper2-pass5.zip. Its independent post-pack
receipt is release/paper2-pass5.check.json; that receipt names the exact ZIP
checksum, verifies safe members and payload hashes, and reports fresh-extraction
reproduction. It is kept outside the ZIP to avoid a self-referential checksum.
The archive and its receipt form the inspection handoff together.

No authorship, DOI, license, venue, acceptance or public deposit is assigned.
Title-page authorship and the unpublished companion Paper 1 DOI remain
intentional pre-deposit slots. Stop for author/referee inspection.
