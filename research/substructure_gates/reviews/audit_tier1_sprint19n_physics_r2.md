VERDICT: ISSUES FOUND

**Scope:** Blind physics-only R2 audit of the supplied S19N script, saved JSON, R1 report, and imported S16N/S18N mathematics. No files were modified. The approval system rejected the guarded independent dispersion calculation with “approval request failed,” so the numerical assessment relies on the supplied measurements and analytical verification.

**R1 Major #4 remains partially unresolved.** The other three major corrections are mathematically sound within their stated preparations.

## Remaining findings

### Major — G3 dispersion roots are insufficiently established

[S19N lines 1211–1245](research/substructure_gates/tier1/s19n_ir_torus_scaling_and_lorentzian_fan.py#L1211), [JSON lines 875–954](research/substructure_gates/tier1/results/s19n_ir_torus_scaling_and_lorentzian_fan.json#L875).

The calculation samples the sorted projected eigenvalues at just three frequencies, \(\omega/|k|=0.96,1.00,1.04\), then independently fits five quadratic polynomials.

The axis data demonstrate the branch-assignment problem. The nearly degenerate pairs occupy ranks \((1,2),(4,5)\) at \(0.96\), but \((1,2),(3,4)\) at \(1.00\). Consequently, fitting by sorted index mixes distinct spectral branches.

The reported interpolants give:

| Direction | Minimum speed | Maximum speed |
|---|---:|---:|
| Axis | 0.9988233548398681 | 1.0017724845852292 |
| Diagonal | 0.9987352686902297 | 1.0022890142192562 |

All ten estimates lie within the requested interval. The endpoint signs support five zero crossings counting multiplicity in the wider interval \((0.96,1.04)\).

However, no Hessian eigenvalue is evaluated at the fitted roots, no tighter brackets are supplied, and no polarization identification is performed. The claimed narrow interval and final `5_UNIT_SPEED_GRAVITON_ROOTS` verdict therefore remain unsupported.

**Required correction:** Refine the actual projected eigenvalue zeros, report residuals and brackets, and establish the graviton identification or explicitly qualify it.

### Minor — G3 finite-torus interpretation

[S19N lines 1306–1319](research/substructure_gates/tier1/s19n_ir_torus_scaling_and_lorentzian_fan.py#L1306), [S16N lines 103–111](research/substructure_gates/tier1/s16n_linear_regge_fan_mirror_and_response.py#L103).

The Euclidean control uses Cartesian momentum \(k=(0,2\pi/N,0,0,0)\) and lattice momentum \(Bk\). The skew basis has \(B_{01}=1/\sqrt{48}\), so translation by \(N\) primitive steps along direction zero produces phase \(e^{2\pi i/\sqrt{48}}\neq1\).

The arbitrary-momentum periodic-unit-cell Bloch calculation is valid. Its description as an exact finite periodic \(N=8,16\) torus wave needs qualification.

### Minor — G2 convergence evidence

[JSON lines 506–551](research/substructure_gates/tier1/results/s19n_ir_torus_scaling_and_lorentzian_fan.json#L506).

Joint halving and Richardson extrapolation are implemented correctly for both \(q_+\) realizations. The relative differences between the finer estimate and extrapolation remain:

- Scalar: `0.025649923097812596`
- Hinge: `0.07589659487299079`

Two step sizes cannot independently establish the truncation regime or roundoff floor. The differentiated Ward residual also reaches `1.0911216714291424e-06` at \(N=4\). The introductory scalar exponent \(2.03\) is stale. The current saved exponent is `2.012185498993646`.

## R1 disposition

| R1 finding | R2 assessment |
|---|---|
| **Major #1 — Fan normalization** | **Resolved.** The action gives \(H_F=J^\dagger\operatorname{diag}(A_2/(2k))J\). Direct single-edge calibration error is `1.2695902556918158e-11`. Both sampled timelike momenta give \((1,25)\) at \(+0.5\), versus \((6,20)\) at zero and \(-0.5\). Spacelike gives \((6,20)\) at \(+0.5\). |
| **Major #2 — Stress sign** | **Resolved.** The positive curvature action correctly produces the negative dihedral derivative. Mixed and diagonal ratios approach unity monotonically over \(N=4,8,16,32,64\), reaching `0.9999896069592173` and `0.999974456199842`. The momentum-normalized improvement is disclosed. |
| **Major #3 — Conformal control** | **Resolved for Bloch physics**, subject to the finite-torus qualification above. Frozen exterior geometry is removed. Both momenta yield negative conformal and positive TT quotients with exactly one negative projected eigenvalue. The site-RP proof is explicitly excluded. |
| **Major #4 — Dispersion and constraints** | **Partially resolved.** Flat maximum one-sided boost is `1.4988010832439613e-15`. Bare Weyl lifting retains lapse ratio `4.006963808457674`. The final verdict correctly leaves the hard-relaxed Schur calculation open. Dispersion remains unresolved as detailed above. |
| **Minor #5 — Preparation** | **Resolved.** The quadrature background, single-cosine limitation, and open backreaction are clearly distinguished. |
| **Minor #6 — Convergence** | **Improved, partially resolved.** Genuine joint halving and matrix/vector Richardson extrapolation are present. Finite-\(N\) crossings are disclosed. The roundoff claim remains unverified. |

The added \(n=4\) Packet counts correctly give **17, 15, 20**, with determinant powers `17.000163569261073`, `14.999979200886827`, and `19.99999375211454`. G4 C4 is physically meaningful, although it reuses G3 measurements and supplies no independent replication.

**Bottom line:** Retain the corrected common-\(\kappa\) inertia, mixed-exchange sign and amplitude evidence, Bloch conformal control, quadrature-background IR evidence, and bare Weyl lifting. Withhold clearance of the explicit five-root dispersion claim pending actual root refinement.