# Sprint 9 S9A — Blind Round-3 physics and mathematics audit

**Zero remaining physics or mathematics defects identified within the audited scope.** Both Round-2 blocking findings and the rotor reporting discrepancy are resolved.

I inspected the revised [verification script](research/substructure_gates/tier1/s9a_active_closure_verification.py), [saved JSON](research/substructure_gates/results/s9a_active_closure_verification.json), [Round-2 findings](research/substructure_gates/reviews/audit_tier1_sprint9a_physics_r2.md), underlying operators and archived S8A measurements against repository baseline `6411a44fb`. Both S9A artifacts remain uncommitted. Guarded run `s9a_run4` confirms `exitCode=0`, `stderrBytes=0`.

## 1. H1 — Overshoot thresholds — RESOLVED

[Script lines 395–447](research/substructure_gates/tier1/s9a_active_closure_verification.py#L395) · [JSON lines 312–373](research/substructure_gates/results/s9a_active_closure_verification.json#L312)

The sufficient overshoot condition is

\[
10\log I_0(\beta z^4)>\operatorname{tail}(z)+2Jz.
\]

Since \(I_0(x)\) increases strictly for \(x>0\), the minimum individual threshold certifies at least one trial point, while the maximum certifies all four simultaneously.

| \(J\) | At least one point | All four points |
|---|---:|---:|
| 0.0046 | 0.5178699452783166 | 0.6031027649993878 |
| 0.00092 | 0.4820548357857559 | 0.5912614641686317 |

Both minima occur at \(z=0.70\), and both maxima occur at \(z=0.80\). The archived flagship \(\beta=0.7749751616064766\) exceeds both simultaneous thresholds.

The revised claims correctly distinguish the four discrete trials and their strict inequalities. The displayed four-decimal thresholds are rounded summaries.

## 2. H2 — Full normalization and linear-only control — RESOLVED

[Script lines 395–445](research/substructure_gates/tier1/s9a_active_closure_verification.py#L395)

The revised specification correctly distinguishes the fermionic determinant weight \(a(z)^4\) from the compensating four Gaussian bosons’ weight \(a(z)^{-4}\).

For linear-only subtraction, the complete inequality is now evaluated:

\[
U_{\rm lin}+J\ge
\Delta(z)+2Jz-10h^4-\operatorname{tail}(z)
-r\log I_0(10\beta z^4/r).
\]

At \(z=0.70,\ \beta=0.52,\ J=0.0046\), the saved values are

- \(\Delta=0.15021202791346222\)
- \(\operatorname{tail}=0.03217416144488674\)
- **\(U_{\rm lin}+J\ge0.022868956869310453>0\)**

An independent analytical sign check using \(\log I_0(x)\le x^2/4\), \(10h^4<0.0044\) and the gauge ceiling below \(0.098\) gives the conservative lower bound \(>0.022\).

The even-\(L\ge6\) hopping expansion, fourth-order plaquette sign, tail coefficient and character-expansion direction remain consistent. The contrast establishes that cancelling only the linear slope is insufficient at the specified test point.

## 3. Rotor range — RESOLVED

[JSON lines 187–310](research/substructure_gates/results/s9a_active_closure_verification.json#L187)

| Quantity | Saved result |
|---|---:|
| Minimum lower bound | 0.676837020653811 |
| Maximum lower bound | 1.3394303730477188 |
| Flagship lower bound | 1.063477915914139 |
| Two-site tree equality error | 2.220446049250313e-16 |
| Triangle strict gap | 0.18616754083791043 |

The revised range \(0.677\ldots1.339\) correctly summarizes all ten strictly positive lower bounds.

## 4. Remaining physics and mathematics

| Component | Round-3 assessment |
|---|---|
| Theorem 1 | **Pass.** Laurent-dependent claims retain their unrestricted product-Haar restriction. Three constant-\(K\) exclusions and ten holonomy-independent monotone-arc exclusions are consistent. Center-lowest bounds remain conditional on the core-minimum hypothesis. |
| Theorem 2 | **Pass.** Normalized rotor measure, spanning-tree integration, Hadamard estimate and plaquette Hölder bound are consistent. |
| Theorem 4 | **Pass.** Integer reconstruction supports \(A=CX\) and zero pure-ring helicity. Projected flux ranks \(572\to582\) and \(860\to870\) establish algebraic restoration. Dynamical photon stiffness remains open. |
| Diagnostic 5 | **Pass.** The \(1-4\xi\) calibration, finite-\(q\) response kernels and sufficient smooth-wall stability inequality are consistent under the stated assumptions. |

Automatic approval rejected the separate guarded numerical cross-check because the approval request failed. This verdict rests on analytical verification, source inspection and saved measurements. Independent numerical reproduction remains unperformed. No files were modified.

**Exact scope:** Clearance covers the four S9A analytic and algebraic closure results under their stated ensemble, normalization, lattice, monotonicity and geometric assumptions, the saved Round-4 measurements, and Diagnostic 5 as a calibration only, excluding independent numerical reproduction, AP5 transfer of Laurent bounds, dynamical photon stiffness, independent gravity-supply prediction and two-mouth 0PN free fall.

PHYSICS SCOPED CLEAR