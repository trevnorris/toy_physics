# Radius-4 shape release paused at accepted step 10

**The exit still favors narrowing at the last accepted geometry. Holding the other five coordinates and all material and fluid fields fixed, the first narrower probe reverses the exit force.** A stationary neck remains unestablished. The accepted shapes retain one winding quantum, a parked breathing mode and the prescribed distant phase difference. Radius 3 remains blind. [Accepted ledger, Hessian, wall profile and scan](mouth_r4_pause10_tables.md) · [Machine-readable measurements](../../../research/pde_ledger_v3/_measurements/mouth_r4_pause10.json)

| Accepted quantity | Step 5 | Step 10 |
| --- | ---: | ---: |
| Depth | 0.81804544 | 0.80961742 |
| Exit radius, also minimum wall radius | 3.16484193 | 2.72400469 |
| Inward current | 10.04306786 | 7.67593208 |
| Dense, subsonic share of positive incident disk current | 61.96827% | 39.60298% |
| Exit force | −0.65503847 | −0.71119104 |
| Mean-width force | +0.80525503 | +0.46241670 |
| Certified lower bound on the physical inverse determinant | 1.28394148e−5 | 1.52186768e−5 |

All five additional shape steps took their full proposed displacement. The wall broadened slightly at 15% depth and narrowed at every sampled depth from 34% to the exit. The softest transported Hessian mode used for step 9 lay predominantly along the exit coordinate (component 0.96507, eigenvalue 1.29501). Step 10 retained its accepted internal residual of 9.47350702e−5. Step 11 was interrupted during internal settlement, after two rematches and before acceptance. The Step 10 checkpoint received no extra polish or all-node order sweep. [Accepted Step 10 fields](../../../_scratch/s11c/r4_newton_release615_01/primary/outer_10/accepted.npz)

**Energy and ensemble.** From steps 5 to 10 the total fell by 0.533599694215809 and the phase sector fell by 0.5337990943341837. The combined vortex terms rose by 0.023358803117801308, the combined order terms rose by 0.0019430673855822533 and both crystal sectors fell. At a stationary meridional phase, the positive quadratic energy is one half the imposed bulk-minus-feed phase difference times intake. The prior fixed-intake control retuned the phase difference and included reservoir work through the potential $E-Q\Delta\Phi$. The repository leaves the driving ensemble for an isolated mouth open. [Derivation and ledger evidence](mouth_r4_pause10_tables.md#phase-energy-conjugate-current-and-reservoir-work)

**Frozen exit scan.** A shift of −0.25 in scaled log exit reduced the radius to 2.55896559 and changed the exit force to +0.94345665. Interior and exterior crystal energy rose by 0.13629738 and 0.10593235. Phase energy fell by 0.18406961, leaving the native total 0.03606945 higher. All seven narrowed probes raised total energy and retained positive orientation in all 28,080 cells. The dense/subsonic disk share first reached zero at radius 2.25827921. Feed current stayed fixed under this transport while disk current fell as low as 0.44813876. The two radii bracket a reversal of the frozen-field slope, consistent with a minimum along this direction. Whether internal rematching preserves that minimum and sustained drainage is the open physics decision. [Seven-point force, sector and flux tables](mouth_r4_pause10_tables.md#isolated-exit-radius-probes-on-the-step-10-fields)

**Independent local review.** “Scoped clear for the seven frozen step-10 exit probes and the sign reversal of their transported exit force. Interior and exterior crystal energy dominate the narrowing cost. The off-stationary probes leave a relaxed stationary neck unresolved.” The solver was pinned to `a947f85a`, the preceding pilot to `3ce32813` and the continuation driver to `f81995d7`. Step 10 SHA-256 is `a522fef235bcdc7dda22481822444f666f4b13ce9657bb9056618f0c54aa2c93`. The numerical fields remain in the preserved local archive.
