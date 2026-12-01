# Pass 4 analytic supplement

Author-written post-baseline analytic and saved-data controls; not an independent
scientific review. These sources leave the earlier 116 paired checks unchanged.
No PDE evolution occurs in this directory. The separate analytic reduction
solves one declared sharp-guide dispersion root and one monotone profile root;
these are explicitly excluded from ordinary saved-package reproduction.

The coverage contract is `verification_config.json`. `verify_sympy.py` and
`verify_wolfram.wl` express the new identities separately; `run_verification.py`
runs them serially and writes a combined receipt. Algebraic equality tests check
the stated formulas, never a desired physical answer. Raw expressions precede
status flags. All launches require the shared guard, zero swap, and no deadlines.
Only one Wolfram kernel is launched by the serial runner.

`analytic_reductions.py` reads the explicit `analytic_config.json`, frozen E3
diagnostics, and completed uniform-width outputs. It writes full precision
arithmetic, exact saved selectors, source/input hashes, and domain qualifications
to `analytic_results.json`. `FORMULAE.md` explains the slab-specific critical-layer
benchmark, including its passive causal limiting prescription and the distinction
between finite-window detector throughput and attenuation. `LITERATURE_NOTES.md`
records primary-source access and conventions. The literature scans are not part
of this supplement.

Runtime logs belong under `_scratch/pass4/analytics/`. Sources/configuration may
be archived before completion; a source file alone is not a completed check.
The centrally scheduled guarded runs are now complete: 40 paired identities have
zero residuals, and the analytic reducer wrote 30 scalar records. `RESULTS.md`
gives selectors and scientific limitations. This does not upgrade independent
review status. Requirements: Python 3, SymPy 1.14.0, mpmath 1.3.0, and a separately
licensed Wolfram Language installation (the preceding checks used 15.0.1).
