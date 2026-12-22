# Round 2 blind physics audit — Sprint 15N

**The computational fixes are correct, and the principal Round 1 physics objections have been addressed. Two remaining reporting inconsistencies prevent unconditional clearance.**

I inspected exclusively the three authorized files. I independently checked the saved numerical relationships and gate predicates without rerunning the computation or modifying any files.

## 1. Computational fixes

| Finding | Assessment |
|---|---|
| Flat preconditioner freeze | **Fixed.** Python 1303–1308 correctly refreezes the flat exterior before every κ-dependent reference Hessian. |
| RNC contraction | **Fixed.** Python 246–248 correctly uses \(C_{manb}u^mv^au^nv^b\). |
| Regenerated JSON | **Consistent in all independently checkable computational relationships.** All 32 odd/even decompositions, Richardson extrapolations, repeated preparations, control summaries and four Boolean gate predicates agree. |

The κ = 1 sweep reproduces the corresponding refinement results exactly. The JSON `scope_notes` match the script's serialized strings verbatim. Complete numerical regeneration cannot be certified from static inspection alone.

## 2. Gate 2 — Linear transfer and continuum agreement

**The substantive transfer qualification is scientifically correct.**

| Diagnostic | \(k=0.025\) | \(k=0.050\) |
|---|---:|---:|
| \(\|R_1-R_1^\dagger\|_F\) | 0.329758 | 0.439564 |
| Maximum \(|\operatorname{Im}r|\) | 0.004727 | 0.007391 |
| Maximum Markov residual | \(2.02132\times10^{-12}\) | \(8.78986\times10^{-13}\) |

The revised account correctly identifies the surviving shifted inversion, broken origin-centered inversion, complex UV spectrum and obstruction to ordinary positive self-adjoint one-step transfer on the tested space. It avoids attributing measured transfer non-Hermiticity to the Regge/Sine control.

The five light decay modes are appropriately restricted to two sampled momenta along one ray. The saved EH relative errors support the revised finite-momentum description.

| Preparation | Relative EH error |
|---|---:|
| Temporal | \(7.589289334713677\times10^{-7}\) |
| Spatial | \(4.6830402669599274\times10^{-5}\) |
| Oblique | \(5.318423704722631\times10^{-5}\) |

**Remaining correction 1.** Python 1480 and JSON 2019 claim a Markov residual \(\leq2.0\times10^{-12}\). JSON 1567 records \(2.0213227571453603\times10^{-12}\), which exceeds that bound. Use approximately \(2.02\times10^{-12}\), or an upper bound of \(2.1\times10^{-12}\). Specify the whitened covariance and tested separations \(n=2,\ldots,6\). The numerical test alone does not establish exact factorization at every separation.

The internal comment at Python 1160 also retains the overstated “Exact ... continuum IR ... limit” wording.

## 3. Gate 3 — Refinement and coupling dependence

The measured refinement ratios remain correct at **15.999880395173035** for Fan and **15.996821134829375** for Regge.

The five sampled couplings support the reported sign pattern. The JSON correctly qualifies uniqueness, physical coupling scaling and Lorentzian interpretation.

**Remaining correction 2.** The module docstring at Python 29–32 omits the fixed lattice-unit coupling qualification and the \(a^3\) versus \(a^2\) scaling caveat explicitly requested for both locations. Its refinement description also risks implying that each successive ε halving represents \(a\to a/2\). At fixed curvature, halving \(a\) quarters ε. The actual ratio calculation at Python 1298–1299 is correct.

## 4. Overall assessment

I found no new substantive mathematical defect in the Fan construction, boundary predictor, corrected stationary computation or sampled Euclidean results. The outstanding issues concern numerical reporting and the completeness of the scientific qualifications. They require no apparent computational rerun.

**Final verdict — UNRESOLVED / NEEDS FIX**

**Exact scope:** The revised computational results and principal physical conclusions are scoped clear. The complete script-and-JSON scientific reporting requires correction of the Markov bound and completion of the requested docstring qualifications before clearance.