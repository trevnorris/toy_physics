### Blockers

None.

### Major

**P11C correctly classifies all seven controls, but its wave-speed reporting can erase a real, representable mode.** For \(\mathbf e=(1,0,0)\), \(\mathbf b=(0,1,0)\), \(\mathbf k=(a,0,1)\), \(a=2^{-320}\), and \(\kappa=1\), independent transverse Maxwell reduction gives the exact characteristic polynomial \((w^2-w-a^2/2)^2\). The negative normalized speed is `-1.0959046745042015e-193`, with multiplicity two. The isolated classifier correctly finds four real, diagonalizable modes but returns `[0.0, 0.0, 1.0, 1.0]`. On the audit installation, `rt.evalf(40)` yielded `0.e-173` before mpmath normalization. [Root evaluation](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_dbi_brane_throat.py:868)

The promised 40-digit reporting also fails on an archived control. At \(b=2^{30}\), \(\kappa=7/4\), and \(45^\circ\), the positive speeds differ by approximately \(1.31425150001432\times10^{-19}\). Conversion to binary64 stores both as `0.7071067811865476`. Preserving the split requires both reliable root evaluation and a precision-preserving output field. [Saved spectrum](/var/projects/toy_physics/research/substructure_gates/results/probe11_3d_dbi_brane_throat_results.json:299)

### Minor

- **P11B:** The revised scope note correctly distinguishes the direct pointwise Hamiltonian gate from matched-node integrated energy scaling. The largest pointwise residual across the four gated boosts is `9.073852780261404e-13`. The helper docstring still attributes the pointwise test to the integrated ratio. [Scope note](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_dbi_brane_throat.py:668) · [Helper docstring](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_dbi_brane_throat.py:498)
- **P11C:** The real-root and diagonalizability decisions apply to the supplied direction. The docstring’s “decides strong hyperbolicity” is broader. With \(\mathbf e=0\), \(\mathbf b=2\hat z\), and \(\kappa=-1/2\), the axial direction passes and the perpendicular direction has two imaginary roots. [Classifier scope](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_dbi_brane_throat.py:735)

### Predicate and provenance verification

The **R3 classification failure is fixed**. I verified the invariant four-dimensional restriction \(T_4=(Q^TQ)^{-1}Q^TM_6Q\), exact real-root counting with multiplicity, and \(p_{\rm sqf}(T_4)=0\) against an independent formulation in transverse \((D,B)\) variables. All seven archived decisions agree. At the crossed-field \(\kappa=4\) threshold the double zero has nullity one. At \(4+2^{-40}\) the unstable branch has \(v^2=-1024/290486574011973121\). The healthy \(45^\circ\) control passes. Additional tests correctly handled \(k^T\epsilon k=0\) and a semisimple double zero. All 70 magnetic and five electric archived spectra agree with analytic roots at binary64 precision. [Classifier](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_dbi_brane_throat.py:831)

The **R3 radial-cutoff issue is fixed**. P11D integrates to \(t=\arctan(7.5/1.5)\). Independent quadrature gives `60.8375556691079058` for the ball and `60.9487970878772727` for full space. Both archived four-decimal values round correctly. [Quadrature](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_dbi_brane_throat.py:1390)

| Predicate | Independently recomputed from JSON |
|---|---|
| P11A | `True` · 11/11 clauses |
| P11B | `True` · 13/13 |
| P11C | `True` · 47/47 |
| P11D | `True` · 31/31 |
| `all_modules_passed` | `True` · 4/4 recomputed passes |
| `run_valid` | `True` · 10/10 clauses |
| `all_modules_executed_ok` | `True` · 4/4 Boolean `passed` fields |

The script SHA-256 matches the digest recorded in both JSON and stdout exactly: `42ca3fa31030a97ebd88ce49ae5c6d8977b236681bd51eda0146abb8d8d775ef`. The script contains **0 AST `Assert` nodes and 0 script-level RNG calls**. The isolated formatter reconstructed **all 3,624 bytes across 33 lines**, including the final newline, from JSON alone. The audit used only the four authorized files, with no production run, edits, or commit. [Formatter](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_dbi_brane_throat.py:1832) · [Archived stdout](/var/projects/toy_physics/research/substructure_gates/results/probe11_3d_dbi_brane_throat_stdout.txt:1)

NEEDS REVISION