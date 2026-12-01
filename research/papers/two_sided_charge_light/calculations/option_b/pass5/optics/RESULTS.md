# Fixed-k and cusp results

Primary amplitude-rate ratios by ramp interval count 100,200,400,800:

| Width | 100 | 200 | 400 | 800 |
|---|---:|---:|---:|---:|
| 8 | 0.9282790030262191 | 0.8993372779075974 | 0.919144659750672 | 0.916122940682626 |
| 4 | 0.9572683326460859 | 0.9615547615677646 | 0.9551415534426976 | 0.958110942311922 |
| 2 | 0.9802910530453421 | 0.978584222115113 | 0.9790302764599134 | 0.9785828404038034 |

The first declared fit window is used here. Nonmonotonic mesh sensitivity is visible. The finest three-window ratios lie in 0.9157191985223627–0.916122940682626, 0.9569474007517025–0.958110942311922, and 0.9770625832619521–0.978870718542143. The rate approaches the thin-layer value as ell/H decreases, within these finite-mesh/window qualifications. The total energy remains conservative: maximum finest midpoint relative energy error is 7.526878920138813e-8 and maximum Cayley-overlap discrepancy is 1.8957336268638653e-6. This is coherent dephasing/transfer before recurrence, not irreversible loss in a finite Hamiltonian.

Cusp peak nodes for nominal r=0.03,0.05,0.08 are 56,56,52. Their actual ratios are 0.026930919127424537,0.042945406524692434,0.07103283981713941. Nominal local critical positions are 54.53212852765866,53.91580669229262,53.110689196947696; actual-frequency positions are 54.63632232378984,54.12313914293901,53.34105040980235. The first two peaks do not resolve the predicted subcell shift. At nominal r=0.05, 1-s*=0.06513104086585553 and the bulk-edge distance is 0.5210483269268442 normal cells. Only one carrier-near branch is available in the coarse uniform preparation, which explains why that launch is a slowdown/hybridization diagnostic rather than a continuum-decay test.

All exact matrices' diagnostic summaries, mode frequencies/weights, mesh fractions, time samples, fit residuals and comparison histories are in the JSON files. The initial stiffness-eigensolve output remains a separate conditioning control. No unfavorable case or fit window is removed.
