# Round 2 blind physics audit — Sprint 15A

I inspected only the three authorized files, without modifying anything or accessing `_scratch/`. I independently checked the revised mathematics and saved numerical identities without rerunning the production computation.

**The bent-tree correction is verified. The rotor Schur certificate has the correct variational direction. However, Gate 3 still has a numerical certification gap, and several reporting qualifications remain inconsistent.**

| Round 1 finding | Round 2 assessment |
|---|---|
| Gate 2 bent-tree electric weight | **CLEARED** |
| Gate 3 infinite-rotor certificate and finite grid | **NEEDS FIX** |
| Gate 2 leftover cloud and monotonicity | **SCOPED CLEAR** |
| Gate 1 radial branch and Gate 4 controls | **SCOPED CLEAR** |

## 1. Gate 2 — Bent three-site electric weight

**CLEARED.** Python lines 1401–1414 correctly implement

\[
a_e=\epsilon_0+0.98\left[
\frac{s_u+s_v}{4}+
\mathbf 1_{\mathrm{bent}}\frac{s_w}{24}
\right].
\]

The correction is present exclusively on bent three-site clusters. At \(s_w=1/8\), the additional coefficient is exactly \(0.98/192\), consistent with the square prescription at line 1664.

Independent reduction of the bent-tree resolvent reproduces the regenerated JSON values.

| Quantity | JSON lines 705–713 |
|---|---:|
| \(A_2\) | 0.36221068379352955 |
| \(A_4\) | −0.020145093668246097 |
| \(A_{4,n=0}\) | 0.0037694434878773227 |
| \(A_{4,n=4}\), including subtraction | −0.02391453715612342 |
| Finite-\(u\) discrepancy | \(5.955734183257788\times10^{-8}\) |

The bent cumulant cancels with multiplicity \(24-6(4)=0\). I independently recover the bulk cluster shift of \(-0.00036083757988753656\) and composite **7.406689510594764**.

## 2. Gate 3 — Rotor certificate and finite supercell

**The Schur mathematics is correct.** Python lines 1969–1997 use the finite compression only to propose a witness. The actual rational certificate starts with

\[
t_{17}=289A_r-2P_r+c,
\qquad
t_j=A_rj^2+c-\frac{P_r^2}{t_{j+1}},
\]

requires positive pivots, and finishes with \(c>2P_r^2/t_1\). This establishes \(E_0\ge-c\) for the certified rotor parameters. Decreasing \(A\) and increasing \(P\) are conservative.

**The remaining defect is upstream of that certificate.** Lines 2072–2077 construct the polar diagonal through floating-point eigendecomposition and clipping, without a one-sided error enclosure. Flooring the resulting kinetic coefficient at \(10^{-10}\) resolution does not establish \(A_r\le A_{\rm true}\).

There is a concrete counterexample to the claimed rounding guarantee in the saved uniform calibration. The exact finite-supercell expression is

\[
R_{pp}=\frac{1}{2\cdot8^4}
\sum_{k\in(2\pi/8)\mathbb Z_8^4}
\sqrt{8-2\sum_{\mu=1}^4\cos k_\mu}.
\]

| Quantity | Independent finite-cell expression | Saved calibration |
|---|---:|---:|
| \(R_{pp}\), uniform mean | 1.3887942538405238 | 1.3887942671274776 |
| \(R_{pp}^2/3.2\), using that mean | 0.6027342123438928 | 0.602734223876921 |

The discrepancy exceeds the nominal downward-rounding increment by more than two orders of magnitude. This is consistent with positive numerical noise in the curl nullspace surviving the square-root operation.

The witness padding may absorb this error in practice. The script supplies no proof that it does. The final conversion to floating point and accumulation are likewise unenclosed.

The module docstring and JSON `scope_notes` correctly specify the \(8^4\) periodic supercell and absence of an infinite-volume quadrature enclosure. Checkerboard \(+1.125\) is independently exact in infinite volume.

All regenerated crystal energy sums agree with their recorded components. The five-of-eight and six-of-eight classifications remain convincing **numerical** results. The smallest positive all-\(U\) value at 6.4576 is \(0.0518948118840733\). Their rigorous classification remains unsupported.

The appropriate repair is a certified lower enclosure for each polar diagonal, analogous to the integer Gram residual treatment already present in Gate 1, with conservative final arithmetic.

## 3. Gate 2 — Leftover cloud and monotonicity

**SCOPED CLEAR.** The module docstring and JSON scope note correctly disclose the \(L=16\) uniform-shifted resolvents, omitted activation-dependent fermion masses and omitted positive electric correction

\[
\delta E=\frac{0.98}{6(3.2)}
\left(\frac4{16}+\frac58\right)
=0.044661458333333334.
\]

The JSON explicitly disclaims inference of full \(A_{4,\mathrm{orb}}(L)\) monotonicity from decreasing \(t_1\). The module docstring makes no such inference.

Residual reporting inconsistencies remain. Python line 1820 still calls the calculation “Exact infinite-volume,” and the JSON retains several `infvol` field names for these finite-volume estimates. The module title and lines 38–39 also overstate infinite-volume exactness.

The composite remains a legitimate perturbative benchmark, **64.84678469550582 times below 480.3**, with no all-orders exclusion implied.

## 4. Gate 1 and Gate 4 — Qualifications

**SCOPED CLEAR.**

- **Radial branch.** The JSON scope note explicitly identifies the exterior-barrier inequality for \(\max x<0.4\). Lines 634–646 verify that inequality, and every saved scan has `ext_ok: true`. The implication from this barrier to exclusion of every low-activation connecting path remains an imported analytical argument. The inspected files do not independently establish it. In particular, positivity of the barrier alone does not establish a sufficient interface-cost lower bound.
- **Imported lemmas.** The JSON acknowledges their origin. The module docstring still describes independent verification of the underlying theorems too broadly. The direct Bloch comparisons are also floating-point checks.
- **Controls.** The revised module docstring and JSON correctly distinguish the two MUST-FAIL controls, radial sensitivity and positive consistency checks. All saved values satisfy their implemented conditions. Python lines 2269 and 2297 retain the obsolete blanket MUST-FAIL classification.

## Final verdict

**UNRESOLVED / NEEDS FIX**

The corrected bent-tree calculation, rational rotor recurrence, finite-volume cloud benchmark, regenerated numerical arithmetic and control outcomes receive scoped clearance.

The blocking issue is **Gate 3’s claim of rigorous finite-supercell certification without a certified lower enclosure for the polar kinetic coefficients**. The uniform calibration directly demonstrates why decimal flooring alone is insufficient. The remaining reporting inconsistencies and conditional radial argument should also be resolved before unconditional clearance.

No inspected evidence indicates a material change to the \(7.40669\) benchmark or a likely reversal of the reported crystal signs.