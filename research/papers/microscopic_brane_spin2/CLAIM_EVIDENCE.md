# Paper 4 claim–evidence map

Source baseline: `185ad1a739e1005c70c2924758ba561adf6e4a87`. New checks are finite implementations of shared mathematical constructions; they do not independently establish a microscopic parent.

## P4-bounds

Imported observational comparison conventions.

**Status:** imported premise. saved derivation or imported definition; no additional paired algebra claimed

- Evidence: `evidence/research/papers/relativistic_1pn_obstructions/OBSERVATIONAL_INPUTS.json` /values; SHA-256 `483d8a611b57ea9baaa7151eda48c45dff307504710ca5aad55976617772daaa`.
- New checks: none; source-backed scope stated above.

## P4-metric

Definition of weak metric and shift sign.

**Status:** imported premise. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_probe.json` /shift_and_Sagnac; SHA-256 `418c002bc812352ec2c7bb6e6b597568f2506960d8ec37167ea3aefc69582bd9`.
- New checks: `probe-common-cone`.

## P4-a1

Saved parent Hessian; partial fractions checked.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1a_a1.json` /tilt_fourier_operator; SHA-256 `6d498d49cc80ae915c82ad146d841d24665d5ebd9fd6e52f12640e020192d0e0`.
- New checks: `A1-pole-split`.

## P4-a1stationary

Stationary geometry from saved full calculation; no new Killing-closure proof counted.

**Status:** derived consequence. saved derivation or imported definition; no additional paired algebra claimed

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1a_a1.json` /stationary_metric; SHA-256 `6d498d49cc80ae915c82ad146d841d24665d5ebd9fd6e52f12640e020192d0e0`.
- New checks: none; source-backed scope stated above.

## P4-a2spectrum

Transverse determinant roots; longitudinal roots from saved Hessian.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1a_a2.json` /modes; SHA-256 `3c79bf580632a0516ed7dfd34dc48ec7f2cac0af8629cd6b72c279586abcfb95`.
- New checks: `A2-transverse-root-0`, `A2-transverse-root-1`.

## P4-a2static

Exterior isotropic trace cancellation; fixed source preparation.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1a_a2.json` /far_static; SHA-256 `3c79bf580632a0516ed7dfd34dc48ec7f2cac0af8629cd6b72c279586abcfb95`.
- New checks: `A2-exterior-trace`.

## P4-a2cone

Saved local optical eigenvalues and supplied material couplings; no arithmetic checks counted.

**Status:** derived consequence. saved derivation or imported definition; no additional paired algebra claimed

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1a_a2.json` /propagation; SHA-256 `3c79bf580632a0516ed7dfd34dc48ec7f2cac0af8629cd6b72c279586abcfb95`.
- New checks: none; source-backed scope stated above.

## P4-pvweights

PV cancellation conditions.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1b_pv_scan.json` /rows; SHA-256 `89b3654053d80303390929919f1ba3076b2ea67cfe063c24ba49e19a3205a87d`.
- New checks: `B-PV-sum`, `B-PV-mass`.

## P4-pvkernel

Asymptotic radial integrand and finite regulated quadratures.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1b_pv_scan.json` /rows; SHA-256 `89b3654053d80303390929919f1ba3076b2ea67cfe063c24ba49e19a3205a87d`.
- New checks: `B-PV-UV`, `B-PV-covariant-decay`, `PV-0`, `PV-1`, `PV-2`, `PV-3`, `PV-4`, `PV-5`, `PV-6`, `PV-7`, `PV-8`, `PV-9`, `PV-10`, `PV-11`.

## P4-uvectors

Imported normalized prescriptions; saved response for both.

**Status:** imported premise. saved derivation or imported definition; no additional paired algebra claimed

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1b_dispersive_metric.json` /numerical; SHA-256 `bb04224650207c9daed7b3d8ce98c00342aabc9627ab08b24dd629468bdd2510`.
- New checks: none; source-backed scope stated above.

## P4-inducedG

Covariant scalar reference and induced coefficient.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1b_covariant.json` ; SHA-256 `f2146c22a7f902cd4b62dbce17f49d436abbd9d587358ed8f363dfce8e3dd94c`.
- New checks: `E2-heat-scalar-0`, `E2-heat-scalar-1`, `E2-heat-scalar-2`, `E2-heat-Dirac-0`, `E2-heat-Dirac-1`, `E2-heat-Dirac-2`, `E2-heat-Maxwell-0`, `E2-heat-Maxwell-1`, `E2-heat-Maxwell-2`.

## P4-c1spectrum

Saved constrained kernels; independently checked dispersion substitutions.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1c_tensor.json` /helicity/C1_modes; SHA-256 `2274fdc9fe8bd5c13c17c06d2864d4791acc384f0567a8ee29fb7bf12c635088`.
- New checks: `C1-saved-kernel-tensor_doublet`, `C1-saved-kernel-vector_doublet`, `C1-saved-kernel-scalar`, `C1-full-rank`.

## P4-c1static

Biharmonic Green function away from source; conservation premise.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1c_static_boost.json` ; SHA-256 `e9a12b8dc04ef82aaccc24c7b609889f8dc79bdd2b66848eaa1e4f75058fcb17`.
- New checks: `C1-biharmonic`.

## P4-c2spectrum

Full saved axial Hessian rank and reduced dispersion roots.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1c_tensor.json` /helicity/C2_modes; SHA-256 `2274fdc9fe8bd5c13c17c06d2864d4791acc384f0567a8ee29fb7bf12c635088`.
- New checks: `C2-saved-kernel-tensor_doublet`, `C2-saved-kernel-scalar`, `C2-full-rank`.

## P4-c2static

Partial fractions; source normalization from saved parent response.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1c_static_boost.json` ; SHA-256 `e9a12b8dc04ef82aaccc24c7b609889f8dc79bdd2b66848eaa1e4f75058fcb17`.
- New checks: `C2-Yukawa-spatial`, `C2-Yukawa-lapse`.

## P4-c2yukawa

Yukawa denominator and Bessel derivative; saved line-of-sight normalization.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1c_static_boost.json` ; SHA-256 `e9a12b8dc04ef82aaccc24c7b609889f8dc79bdd2b66848eaa1e4f75058fcb17`.
- New checks: `C2-Yukawa-spatial`, `C2-Yukawa-lapse`, `C2-Bessel-deflection`.

## P4-c2shift

Saved constrained source solution; no new full inversion claimed.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1c_shift.json` ; SHA-256 `a9511a02cc68a94e057e64ced3f62262762c974829aeecbe3c60203df3755360`.
- New checks: none; source-backed scope stated above.

## P4-c2longitudinal

Zero-curvature limit of finite-curvature longitudinal response.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1c_shift.json` ; SHA-256 `a9511a02cc68a94e057e64ced3f62262762c974829aeecbe3c60203df3755360`.
- New checks: `C2-longitudinal-zero-b`.

## P4-c2boost

Saved source reduction; tuned pair-coefficient checks.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1c_static_boost.json` /boosted_pair; SHA-256 `e9a12b8dc04ef82aaccc24c7b609889f8dc79bdd2b66848eaa1e4f75058fcb17`.
- New checks: `C2-boost-tuned-A`, `C2-boost-tuned-B`.

## P4-c2AB

Exact coefficient mapping on generic nonsingular branch.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1c_static_boost.json` /boosted_pair; SHA-256 `e9a12b8dc04ef82aaccc24c7b609889f8dc79bdd2b66848eaa1e4f75058fcb17`.
- New checks: `C2-alpha1`, `C2-alpha2-linear`, `C2-alpha1-equal-speeds`, `C2-boost-tuned-A`, `C2-boost-tuned-B`.

## P4-c2ppn

Exact alpha1 and small-delta alpha2 relation.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1c_static_boost.json` /boosted_pair; SHA-256 `e9a12b8dc04ef82aaccc24c7b609889f8dc79bdd2b66848eaa1e4f75058fcb17`.
- New checks: `C2-alpha1`, `C2-alpha2-linear`, `C2-alpha1-equal-speeds`.

## P4-dham

Local integration-by-parts identity and transported constraint.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1d_classical_v2.json` /hamiltonian; SHA-256 `0b1613f9d240a6e10191f0743223b0f3c092e23212b6b10f043467fcec7c3f22`.
- New checks: `D1-Legendre`.

## P4-ddrain

Fixed-source ensemble; source/core normalization from saved calculation.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1d_classical_v2.json` /static_flow; SHA-256 `0b1613f9d240a6e10191f0743223b0f3c092e23212b6b10f043467fcec7c3f22`.
- New checks: `D1-bounded-Yukawa`.

## P4-drays

Independent straight-ray integrals and impact-parameter derivatives.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1d_classical_v2.json` /weak_ray_derivation; SHA-256 `0b1613f9d240a6e10191f0743223b0f3c092e23212b6b10f043467fcec7c3f22`.
- New checks: `D1-ray-four`, `D1-ray-one`.

## P4-dintake

Radial divergence of stipulated inverse-square-root flow.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1d_classical_v2.json` /static_flow; SHA-256 `0b1613f9d240a6e10191f0743223b0f3c092e23212b6b10f043467fcec7c3f22`.
- New checks: `D1-distributed-intake`.

## P4-dloops

Frequency residues; remaining derivative combination and ultraviolet limits.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1d_loops.json` /numerics; SHA-256 `d81b3538262b7341f6bfd159c82d29093ef20ef5b5c2a67d904ef5cfe3352319`.
- New checks: `D1-Legendre`, `D1-distributed-intake`, `D1-laplacian12`, `D1-laplacian360`, `D1-bounded-Yukawa`, `D1-residue-I`, `D1-residue-K`, `D1-residue-T`, `D1-a0-equality`, `D1-coincidence`, `D1-UV-common`, `D1-UV-splitting`, `D1-1-psi`, `D1-1-W`, `D1-1-rho`, `D1-3-psi`, `D1-3-W`, `D1-3-rho`, `D1-5-psi`, `D1-5-W`, `D1-5-rho`, `D1-7-psi`, `D1-7-W`, `D1-7-rho`, `D1-9-psi`, `D1-9-W`, `D1-9-rho`, `D1-11-psi`, `D1-11-W`, `D1-11-rho`, `D1-13-psi`, `D1-13-W`, `D1-13-rho`, `D1-15-psi`, `D1-15-W`, `D1-15-rho`, `D1-17-psi`, `D1-17-W`, `D1-17-rho`, `D1-19-psi`, `D1-19-W`, `D1-19-rho`, `D1-21-psi`, `D1-21-W`, `D1-21-rho`, `D1-23-psi`, `D1-23-W`, `D1-23-rho`, `D1-ray-four`, `D1-ray-one`.

## P4-dshifts

Finite quadratures, fixed-density ensemble, no phonon self energy.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1d_loops.json` /numerics; SHA-256 `d81b3538262b7341f6bfd159c82d29093ef20ef5b5c2a67d904ef5cfe3352319`.
- New checks: `D1-a0-equality`, `D1-UV-common`, `D1-UV-splitting`.

## P4-virial

Saved minimization; derivative and covariance consequences independently checked.

**Status:** conditional probe relation. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_probe.json` /virial_parent; SHA-256 `418c002bc812352ec2c7bb6e6b597568f2506960d8ec37167ea3aefc69582bd9`.
- New checks: `probe-covariant-locus`.

## P4-probe

Conditional coordinate inertia and shared energy-clock interpretation.

**Status:** conditional probe relation. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_probe.json` /virial_parent; SHA-256 `418c002bc812352ec2c7bb6e6b597568f2506960d8ec37167ea3aefc69582bd9`.
- New checks: `probe-optical-ratio`, `probe-mixed-drain`.

## P4-bounce

Flight-time quadrature and closed form against saved DOP853 trajectory.

**Status:** conditional probe relation. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_probe.json` /bouncing_ray_checks; SHA-256 `418c002bc812352ec2c7bb6e6b597568f2506960d8ec37167ea3aefc69582bd9`.
- New checks: `probe-bounce-series`, `bounce-0`, `bounce-identity-0`, `bounce-1`, `bounce-identity-1`, `bounce-2`, `bounce-identity-2`, `bounce-3`, `bounce-identity-3`.

## P4-covrim

Metric proper-tension scaling and virial locus.

**Status:** conditional probe relation. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_probe.json` /virial_parent; SHA-256 `418c002bc812352ec2c7bb6e6b597568f2506960d8ec37167ea3aefc69582bd9`.
- New checks: `probe-covariant-locus`, `probe-proper-rim`.

## P4-probecone

First-order inverse-metric null cone.

**Status:** conditional probe relation. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_probe.json` /shift_and_Sagnac; SHA-256 `418c002bc812352ec2c7bb6e6b597568f2506960d8ec37167ea3aefc69582bd9`.
- New checks: `probe-common-cone`.

## P4-sagnac

Opposite-leg first-order travel time; loop topology supplied.

**Status:** conditional probe relation. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_probe.json` /shift_and_Sagnac; SHA-256 `418c002bc812352ec2c7bb6e6b597568f2506960d8ec37167ea3aefc69582bd9`.
- New checks: `probe-Sagnac`.

## P4-cavity

Independent Dirichlet and PEC boundary integrals and characteristic polynomials.

**Status:** conditional probe relation. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_probe.json` /rigid_coordinate_cavities; SHA-256 `418c002bc812352ec2c7bb6e6b597568f2506960d8ec37167ea3aefc69582bd9`.
- New checks: `probe-scalar-spectrum-plus`, `probe-scalar-spectrum-cross`, `probe-Maxwell-spectrum-plus`, `probe-Maxwell-spectrum-cross`.

## P4-cover

Smooth interval plus actual reflected derivative jumps on periodic cover.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_boundary_check.json` ; SHA-256 `3fc2eb419c26b9e56d5d928ecc61d9d6c02aaf748a66580d4b3d85bf178c00bb`.
- New checks: `E1-interval-endpoint`, `E1-cover-reflection`, `E1-cover-periodic-values`, `E1-cover-bulk-nonzero`, `E1-cover-jump`, `E1-cover-cancel`.

## P4-junction

Saved full junction variation; DGP scalar projection independently checked.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_junction_variation.json` ; SHA-256 `97bf533d5595af56a49a54ee85b6ccd0da6fd5f3eab6586d36de5359abeb877e`.
- New checks: `E1-DGP-junction`.

## P4-dgp

Two integral representations at saved separations; trace weight imported.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_brane.json` /DGP_response; SHA-256 `8be0b6eb4de19fbb4123c42bb4bea993df9f3e9f97cdcffb289f6a05aab57959`.
- New checks: `DGP-0`, `DGP-identity-0`, `DGP-1`, `DGP-identity-1`, `DGP-2`, `DGP-identity-2`, `DGP-3`, `DGP-identity-3`, `DGP-4`, `DGP-identity-4`.

## P4-dgpghost

Branch substitution and mass degeneracy; ghost principal operator supplied.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_brane.json` /DGP_response; SHA-256 `8be0b6eb4de19fbb4123c42bb4bea993df9f3e9f97cdcffb289f6a05aab57959`.
- New checks: `E1-DGP-junction`, `E1-DGP-ghost`, `E1-DGP-mass`.

## P4-rsresponse

Saved Bessel response and bending derivation; no trace-arithmetic check counted.

**Status:** derived consequence. saved derivation or imported definition; no additional paired algebra claimed

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_brane.json` /RS_response; SHA-256 `8be0b6eb4de19fbb4123c42bb4bea993df9f3e9f97cdcffb289f6a05aab57959`.
- New checks: none; source-backed scope stated above.

## P4-rspotentials

Positive Bessel spectral quadrature vs saved Macdonald response.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_brane.json` /RS_response; SHA-256 `8be0b6eb4de19fbb4123c42bb4bea993df9f3e9f97cdcffb289f6a05aab57959`.
- New checks: `RS-0`, `RS-1`, `RS-2`, `RS-3`.

## P4-rstension

Saved warped junction result; no new complete warped junction derivation.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_brane.json` ; SHA-256 `8be0b6eb4de19fbb4123c42bb4bea993df9f3e9f97cdcffb289f6a05aab57959`.
- New checks: `E1-DGP-junction`.

## P4-radion

Jordan-to-Einstein normalization; potential cancellation from saved parent.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_brane.json` /radion_from_parent; SHA-256 `8be0b6eb4de19fbb4123c42bb4bea993df9f3e9f97cdcffb289f6a05aab57959`.
- New checks: `E1-radion-normalization`.

## P4-radionPPN

Scalar-strength to long-distance PPN conversion.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_brane.json` /radion_from_parent; SHA-256 `8be0b6eb4de19fbb4123c42bb4bea993df9f3e9f97cdcffb289f6a05aab57959`.
- New checks: `E1-radion-strength`, `E1-radion-BD`.

## P4-sphere

Full truncated Euler--Maclaurin residuals including fractional powers; integer coefficient rows are dependent diagnostics.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_heat_kernel.json` /spectral_heat_kernels; SHA-256 `e955b44837b6c6aba84baa32b4ccc82345b75b1076ad308cdc8a99fdfeb22aa1`.
- New checks: `E2-spectrum-S2-full`, `E2-spectrum-S2-0`, `E2-spectrum-S2-1`, `E2-spectrum-S2-2`, `E2-spectrum-S4-full`, `E2-spectrum-S4-0`, `E2-spectrum-S4-1`, `E2-spectrum-S4-2`, `E2-spectrum-S2xR2-full`, `E2-spectrum-S2xR2-0`, `E2-spectrum-S2xR2-1`, `E2-spectrum-S2xR2-2`, `E2-spectrum-S2xS2-full`, `E2-spectrum-S2xS2-0`, `E2-spectrum-S2xS2-1`, `E2-spectrum-S2xS2-2`, `E2-spectrum-S4xi-full`, `E2-spectrum-S4xi-0`, `E2-spectrum-S4xi-1`, `E2-spectrum-S4xi-2`.

## P4-scalarheat

Spectral and endomorphism coefficients; total derivative from saved inhomogeneous insertion.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_heat_kernel.json` /curved_background_inverse_problem; SHA-256 `e955b44837b6c6aba84baa32b4ccc82345b75b1076ad308cdc8a99fdfeb22aa1`.
- New checks: `E2-heat-scalar-0`, `E2-heat-scalar-1`, `E2-heat-scalar-2`, `E2-spectrum-S4xi-full`, `E2-spectrum-S4xi-0`, `E2-spectrum-S4xi-1`, `E2-spectrum-S4xi-2`.

## P4-heatpopulation

Independent invariant conversion; nonnegative population premise.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_heat_kernel.json` /multiplet; SHA-256 `e955b44837b6c6aba84baa32b4ccc82345b75b1076ad308cdc8a99fdfeb22aa1`.
- New checks: `E2-heat-scalar-0`, `E2-heat-scalar-1`, `E2-heat-scalar-2`, `E2-heat-Dirac-0`, `E2-heat-Dirac-1`, `E2-heat-Dirac-2`, `E2-heat-Maxwell-0`, `E2-heat-Maxwell-1`, `E2-heat-Maxwell-2`.

## P4-heatcoeffs

Proper-time matching definitions and independently checked thresholds.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_heat_kernel.json` /multiplet; SHA-256 `e955b44837b6c6aba84baa32b4ccc82345b75b1076ad308cdc8a99fdfeb22aa1`.
- New checks: `E2-threshold-0`, `E2-threshold-1`, `E2-threshold-2`.

## P4-wick

Sign convention argument in text; no trivial CAS multiplier check counted.

**Status:** derived consequence. saved derivation or imported definition; no additional paired algebra claimed

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_heat_kernel.json` /multiplet; SHA-256 `e955b44837b6c6aba84baa32b4ccc82345b75b1076ad308cdc8a99fdfeb22aa1`.
- New checks: none; source-backed scope stated above.

## P4-poles

Zeros and residues of supplied local projectors; no full nonlocal spectrum.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_induced_metric.json` /Hessian_off_axis_and_poles; SHA-256 `4cf048b6c3fbe1d928489ee2957045321923b4ec53537291f41c6c095a19c2f7`.
- New checks: `E2-pole-tensor`, `E2-pole-scalar`, `E2-residue-tensor`, `E2-residue-scalar`.

## P4-pseudotensor

Full flat pullback and compensating linear Einstein tensor.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_induced_metric.json` /quadratic_source_coordinate_test; SHA-256 `4cf048b6c3fbe1d928489ee2957045321923b4ec53537291f41c6c095a19c2f7`.
- New checks: `E2-pullback-flat-0`, `E2-pullback-flat-1`, `E2-pullback-flat-2`, `E2-pullback-flat-3`, `E2-pullback-flat-4`, `E2-pullback-flat-5`, `E2-pullback-flat-6`, `E2-pullback-flat-7`, `E2-pullback-flat-8`, `E2-pullback-flat-9`, `E2-pullback-flat-10`, `E2-pullback-flat-11`, `E2-pullback-flat-12`, `E2-pullback-flat-13`, `E2-pullback-flat-14`, `E2-pullback-flat-15`, `E2-pseudotensor-0`, `E2-pseudotensor-1`, `E2-pseudotensor-2`, `E2-pseudotensor-3`, `E2-pseudotensor-4`, `E2-pseudotensor-5`, `E2-pseudotensor-6`, `E2-pseudotensor-7`, `E2-pseudotensor-8`, `E2-pseudotensor-9`, `E2-pseudotensor-10`, `E2-pseudotensor-11`, `E2-pseudotensor-12`, `E2-pseudotensor-13`, `E2-pseudotensor-14`, `E2-pseudotensor-15`.

## P4-qvac

Fixed integration constant; nondegenerate susceptibility.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_foundations.json` /E2_q_variation; SHA-256 `0a9613454572c6a7ba1d33829f95e7a46b6e6969b64832ab3825702481f3320f`.
- New checks: `E2-q-response`.

## P4-flrw

Independent lapse Euler--Lagrange variation before gauge fixing.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_induced_metric.json` /FLRW_parent_variation; SHA-256 `4cf048b6c3fbe1d928489ee2957045321923b4ec53537291f41c6c095a19c2f7`.
- New checks: `E2-FLRW`.

## P4-parenta1

Imported fixed parent; canonical field normalizations retained.

**Status:** imported premise. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1a_a1.json` /parent_D; SHA-256 `6d498d49cc80ae915c82ad146d841d24665d5ebd9fd6e52f12640e020192d0e0`.
- New checks: none; source-backed scope stated above.

## P4-parenta2

Imported nonlinear material action; representative term dimensions.

**Status:** imported premise. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1a_a2.json` /parent_linear_stresses; SHA-256 `3c79bf580632a0516ed7dfd34dc48ec7f2cac0af8629cd6b72c279586abcfb95`.
- New checks: none; source-backed scope stated above.

## P4-parentb

Imported charged dispersion and determinant measure.

**Status:** imported premise. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1b_sqed_v3.json` ; SHA-256 `ae4f93e5315a9d3b9113fa82fa4faf9ffebdbb75bcb7f43574cccab6f3bb458c`.
- New checks: none; source-backed scope stated above.

## P4-parentc1

Imported scalar-charge parent; saved axial Hessian used as data.

**Status:** imported premise. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1c_tensor.json` /parents_and_axis_hessians; SHA-256 `2274fdc9fe8bd5c13c17c06d2864d4791acc384f0567a8ee29fb7bf12c635088`.
- New checks: none; source-backed scope stated above.

## P4-parentc2

Imported quadratic ADM action; does not assert nonlinear completion.

**Status:** imported premise. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1c_tensor.json` /parents_and_axis_hessians; SHA-256 `2274fdc9fe8bd5c13c17c06d2864d4791acc384f0567a8ee29fb7bf12c635088`.
- New checks: none; source-backed scope stated above.

## P4-parentd

Imported fluid action and constitutive exponents.

**Status:** imported premise. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1d_classical_v2.json` ; SHA-256 `0b1613f9d240a6e10191f0743223b0f3c092e23212b6b10f043467fcec7c3f22`.
- New checks: none; source-backed scope stated above.

## P4-pvfull

Full density identity from fs minus ft and paired quadratures; B-PV-UV checks only the leading large-q asymptote.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1b_pv_scan.json` /rows; SHA-256 `89b3654053d80303390929919f1ba3076b2ea67cfe063c24ba49e19a3205a87d`.
- New checks: `B-PV-density`, `PV-0`, `PV-1`, `PV-2`, `PV-3`, `PV-4`, `PV-5`, `PV-6`, `PV-7`, `PV-8`, `PV-9`, `PV-10`, `PV-11`.

## P4-dfrequency

Direct residue sums of rational frequency kernels.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1d_loops.json` /numerics; SHA-256 `d81b3538262b7341f6bfd159c82d29093ef20ef5b5c2a67d904ef5cfe3352319`.
- New checks: `D1-residue-I`, `D1-residue-K`, `D1-residue-T`.

## P4-rsspectral

Positive continuum integral vs saved oscillatory transform.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_brane.json` /RS_response; SHA-256 `8be0b6eb4de19fbb4123c42bb4bea993df9f3e9f97cdcffb289f6a05aab57959`.
- New checks: `RS-0`, `RS-1`, `RS-2`, `RS-3`.

## P4-heatinverse

Independent spectral inverse and curvature-basis conversion.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_heat_kernel.json` /curved_background_inverse_problem; SHA-256 `e955b44837b6c6aba84baa32b4ccc82345b75b1076ad308cdc8a99fdfeb22aa1`.
- New checks: `E2-heat-scalar-0`, `E2-heat-scalar-1`, `E2-heat-scalar-2`, `E2-heat-Dirac-0`, `E2-heat-Dirac-1`, `E2-heat-Dirac-2`, `E2-heat-Maxwell-0`, `E2-heat-Maxwell-1`, `E2-heat-Maxwell-2`, `E2-spectrum-S2-full`, `E2-spectrum-S2-0`, `E2-spectrum-S2-1`, `E2-spectrum-S2-2`, `E2-spectrum-S4-full`, `E2-spectrum-S4-0`, `E2-spectrum-S4-1`, `E2-spectrum-S4-2`, `E2-spectrum-S2xR2-full`, `E2-spectrum-S2xR2-0`, `E2-spectrum-S2xR2-1`, `E2-spectrum-S2xR2-2`, `E2-spectrum-S2xS2-full`, `E2-spectrum-S2xS2-0`, `E2-spectrum-S2xS2-1`, `E2-spectrum-S2xS2-2`, `E2-spectrum-S4xi-full`, `E2-spectrum-S4xi-0`, `E2-spectrum-S4xi-1`, `E2-spectrum-S4xi-2`.

## P4-thresholds

Derivative at proper-time lower endpoint; matching domain stated.

**Status:** derived consequence. paired finite checks and saved derivation

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_heat_kernel.json` /multiplet/proper_time_mass_integrals; SHA-256 `e955b44837b6c6aba84baa32b4ccc82345b75b1076ad308cdc8a99fdfeb22aa1`.
- New checks: `E2-threshold-0`, `E2-threshold-1`, `E2-threshold-2`.

## P4-A2-loops

Generic photoelasticity generates cutoff-dependent probe splitting; the pure material-pullback cancellation does not equalize input speeds.

**Status:** conditional consequence of saved fixed-parent calculation. Massive scalar derivatives are off-shell at zero external momentum; kappa_c=0 is the loop preparation.

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1a_loops.json` /numerical; SHA-256 `8296507e3e9a86dc9115445237631bcfe250308ea0abe459a84ddcdc7224ad17`.
- New checks: none; source-backed scope stated above.

## P4-B-metric

The TT speed ratio grows with cutoff and the gauge kernel fails for the two normalized preferred-vector prescriptions.

**Status:** conditional consequence of saved fixed-parent calculation. Divergent frequency contacts are not assigned finite zeros; no finite constrained nonlinear metric theory established.

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1b_dispersive_metric.json` ; SHA-256 `bb04224650207c9daed7b3d8ce98c00342aabc9627ab08b24dd629468bdd2510`.
- New checks: none; source-backed scope stated above.

## P4-B-scalar-gauge

Coulomb-gauge off-shell scalar derivative coefficients are not an on-shell scalar-light cone measurement.

**Status:** conditional consequence of saved fixed-parent calculation. Photon regulator and instantaneous subtraction choices remain explicit.

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1b_sqed_v3.json` /regulator_scope; SHA-256 `ae4f93e5315a9d3b9113fa82fa4faf9ffebdbb75bcb7f43574cccab6f3bb458c`.
- New checks: none; source-backed scope stated above.

## P4-D-core

A literal point drain at positive quantum pressure has core-dependent divergent density response.

**Status:** conditional consequence of saved fixed-parent calculation. The weak exterior expansion does not determine the homogeneous Yukawa coefficient or microscopic core.

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1d_classical_v2.json` /static_flow; SHA-256 `0b1613f9d240a6e10191f0743223b0f3c092e23212b6b10f043467fcec7c3f22`.
- New checks: none; source-backed scope stated above.

## P4-D-backreaction

Resting matter produces contact or Yukawa density response; a divergence-free spin source does not source potential flow.

**Status:** conditional consequence of saved fixed-parent calculation. Prescribed source reduction, not autonomous mouth motion.

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1d_classical_v2.json` /static_backreaction; SHA-256 `0b1613f9d240a6e10191f0743223b0f3c092e23212b6b10f043467fcec7c3f22`.
- New checks: none; source-backed scope stated above.

## P4-probe-EM-compatible

Trapped-wave mechanics is compatible with two-sided dual-EM charge and magnetism without continuous mass intake.

**Status:** conditional consequence of saved fixed-parent calculation. Conditional compatibility; no new compact charge, stability or microscopic inertia derivation.

- Evidence: `evidence/research/pde_ledger_v3/_measurements/paper4_stage1e_probe.json` /virial_parent; SHA-256 `418c002bc812352ec2c7bb6e6b597568f2506960d8ec37167ea3aefc69582bd9`.
- New checks: none; source-backed scope stated above.

## P4-gates

M1-M7 definitions and A-E retirement or conditional retention.

**Status:** imported preregistered criteria and derived gate assessment. Gate outcomes rely on saved fixed-parent results. No held-out data accessed.

- Evidence: `evidence/docs/notes/paper4_stage1_preregistration_2026-12-01.md` Sections 2-3 and accepted class outcome entries; SHA-256 `959789796154135ae923fadd1aeeb062259bc1998a075e22400ee1f5900e27f3`.
- New checks: none; source-backed scope stated above.

## P4-no-go

Every specified A-D parent fails necessary gates; no theorem about every preferred-frame theory.

**Status:** scoped derived consequence. Gate outcomes rely on saved fixed-parent results. No held-out data accessed.

- Evidence: `evidence/docs/notes/paper4_stage1_preregistration_2026-12-01.md` Sections 2-3 and accepted class outcome entries; SHA-256 `959789796154135ae923fadd1aeeb062259bc1998a075e22400ee1f5900e27f3`.
- New checks: none; source-backed scope stated above.

## P4-paths

Path A nonlocal determinant/vacuum relaxation and Path B relativistic defect inertia/covariant rim are open; 2PN and blind R3 remain held out.

**Status:** open frontier. Gate outcomes rely on saved fixed-parent results. No held-out data accessed.

- Evidence: `evidence/docs/notes/paper4_stage1_preregistration_2026-12-01.md` Sections 2-3 and accepted class outcome entries; SHA-256 `959789796154135ae923fadd1aeeb062259bc1998a075e22400ee1f5900e27f3`.
- New checks: none; source-backed scope stated above.

## Review scope

AI-assisted independent technical reviews, not external peer review. Round 2 literal verdict REVISE, per user-provided independent non-author Claude Opus review and orchestrator-audit summary: zero physics errors or number drift; B2, B3 and eight non-blocking findings closed. Remaining spectral-check repair and supplied polish are recorded in reviews/ROUND2_DISPOSITION.md. Full review text was not supplied here. Fresh orchestrator audit and Round 3 non-author review remain pending.

- 1A: literal **SCOPED CLEAR** — Historical class-A artifacts and specified loop/source checks.
- 1B: literal **REVISE** — Historical PV claim precision; audited closeout folded corrections without a new review verdict.
- 1C: literal **REVISE** — Historical dimensional prose; audited fold retained the expected point-particle volume offset.
- 1D: literal **SCOPED CLEAR** — Historical fluid, ray, loop and canonical-sector calculations.
- 1E: literal **SCOPED CLEAR** — Historical braneworld, covariant induced gravity and cavity calculations.
