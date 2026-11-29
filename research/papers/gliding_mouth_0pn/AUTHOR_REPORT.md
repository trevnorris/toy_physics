# Pre-deposit revision for author inspection

Completed the three missing half-step probes, the leading equal-speed cluster inertia tensor, the LLR convention clarification, and manuscript restructuring. Baseline a635c83c and all 105 evidence files are unchanged. All ten earlier probe trajectories and their reported observables are unchanged. Only dt-0.3, dt-0.5 and dt-1 were evolved, once each, under pooled 2 GiB / zero-swap containment with no deadlines. No commit or push was made; preceding paper commit is a19bedbc.

Both CAS engines passed **111 identical named checks**. The manuscript has a **211-word abstract**, **25 pages**, five figures, seven tables and 24 references, with zero TeX/BibTeX warnings or overfull boxes. All rendered pages were inspected. Raw periodic trends are retained in Appendix C; figure and table numbers update automatically.

Signed errors and Richardson residuals below are percentages; ratios are dimensionless. R=(4 e_0.05-e_0.1)/3 applies to normalized responses.

| omega | Observable | dt=.1 | dt=.05 | Ratio | R |
|---:|:---|---:|---:|---:|---:|
| .3 | Re Mf | .03954 | .01368 | 2.889 | +.005066 |
| .3 | damping | .02517 | .02224 | 1.132 | +.021265 |
| .5 | Re Mf | .10943 | .02956 | 3.702 | +.002935 |
| .5 | damping | .01207 | .00301 | 4.012 | -.000012 |
| .7 | Re Mf | .24727 | .06312 | 3.917 | +.001741 |
| .7 | damping | .02673 | .00663 | 4.031 | -.000068 |
| 1 | Re Mf | .73413 | .18431 | 3.983 | +.001032 |
| 1 | damping | .06825 | .01705 | 4.002 | -.000013 |

The low-frequency damping residual prevents claiming fourfold convergence everywhere. Two-level extrapolation assumes quadratic dominance without a third step size. The cluster tensor's anisotropy matches carrier tension, but balancing matter, its energy and boost behavior remain assumptions. The LLR zeta uncertainty is approximately 5.5–5.6e-5; shifted central values require an approximately 9e-5 common one-sigma envelope, not a strict 6e-5 bound.

Read manuscript.pdf, calculations/single_mouth_probe.json (full precision), calculations/verification.json (commands, source/output hashes and literal stdout), calculations/COVERAGE.md and AUTHOR_DECISIONS.md. Release checksum and fresh offline extraction results are in release/SHA256SUMS and release/EXTRACTION_CHECK.json. This remains a conditional effective construction; formal two-leg review and author/license/deposit metadata remain pending.
