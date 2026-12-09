### Blockers

None. All seven saved predicates independently recompute to `True`.

### Major

**P11C still misclassifies the physical Fresnel spectrum.** All four requested controls give the expected decisions: the tilted cone and healthy slow magnetic mode pass, while the tiny-imaginary magnetic mode and defective electric threshold fail. The Schur reduction can nevertheless lose a coefficient before balancing. [Classifier](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_dbi_brane_throat.py:811)

- For \(\mathbf e=(257/64,0,0)\), \(\mathbf b=(0,255/64,0)\), \(\hat{\mathbf k}=(0,1,0)\), and \(\kappa=4\), exact arithmetic gives \(Q_0=3/4\) and characteristic polynomial \(v^2(v^2-3072/69121)\). The zero eigenspace has dimension one, so the double root is defective. The isolated classifier splits it into real roots near \(\pm1.57\times10^{-7}\) and returns `hyperbolic=True` with `min_eigvec_sv=0.8555996771673521`. Increasing only \(\kappa\) to \(4+2^{-40}\) gives exact \(v^2=-1024/290486574011973121\) on that branch. The classifier again reports four real roots and accepts it. [Schur complement and eigenvector test](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_dbi_brane_throat.py:815)
- The reverse error occurs on the healthy \(b=2^{30},\ \kappa=7/4\) control when propagation turns \(45^\circ\) to the field. Both exact squared speeds are positive, \(\tfrac12+\tfrac{1}{2(1+s b^2)}\) for \(s=1,7/4\). The classifier returns a spurious pair \(\pm0.08838834764831845\,i\) and rejects the preparation. [Magnetic control](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_dbi_brane_throat.py:952)

The other R2 Major is fixed. The completed BIon docstring and gate agree on \(\mu^{-1}_{zz}=1\), \(\epsilon_\perp=8\), and \(v^2=1/8\). The saved stiffness-to-permittivity ratio is `0.12499999653055312`. [Docstring](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_dbi_brane_throat.py:61) · [Gate](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_dbi_brane_throat.py:1123)

### Minor

- P11B now computes the rationalized \((\Delta-1)/(\sqrt{\Delta}+1)\) and directly gates the maximum pointwise \(\lvert H'/(\gamma^2H_{\rm rest})-1\rvert\). The largest residual across the four gated boosts is `9.073852780261404e-13`. Its scope note still credits the integrated energy ratio with the pointwise test. P11C correctly identifies luminal axial propagation and scopes its 27-point boosted BIon result to exterior consistency. [Hamiltonian calculation](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_dbi_brane_throat.py:581) · [P11B scope](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_dbi_brane_throat.py:665) · [P11C scope](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_dbi_brane_throat.py:1134)
- P11D exports both radial references and correctly describes \(B=2\) as a spherical trial. Independent quadrature reproduces the full-space energy `60.94879708787727`. At the exact endpoint \(r=7.5\), it gives `60.8375556691079`. Masking the full-space midpoint nodes gives the saved `60.83692065184914`, so the four-decimal stdout value `60.8369` overstates the truncated reference’s precision. The Cartesian energy gates use the full-space value. [Radial cutoff](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_dbi_brane_throat.py:1325) · [Cartesian comparison](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_dbi_brane_throat.py:1612) · [Trial scope](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_dbi_brane_throat.py:1714)

### Predicate and provenance verification

| Predicate | Independent result |
|---|---|
| P11A | `True` · 11/11 clauses |
| P11B | `True` · 13/13 clauses |
| P11C | `True` · 34/34 clauses |
| P11D | `True` · 31/31 clauses |
| `all_modules_passed` | `True` · 4/4 recomputed module passes |
| `run_valid` | `True` · 10/10 clauses |
| `all_modules_executed_ok` | `True` · all four saved `passed` fields are Booleans |

Across both couplings at all 35 magnetic field/angle pairs and all five electric preparations, the largest absolute discrepancy between saved and analytic roots was `1.1102230246251565e-15`. The adversarial failures are outside those archived preparations. [Saved measurements](/var/projects/toy_physics/research/substructure_gates/results/probe11_3d_dbi_brane_throat_results.json:221)

The script SHA-256 matches JSON and stdout exactly: `421e1d60cf35a871b2e9ec4edc38f0518cf46a31d60fbe547bef7a6253b1287e`. The script contains **0 AST `Assert` nodes and 0 script-level RNG calls**. The isolated formatter reconstructed **all 3,601 bytes across 33 lines**, including the final newline, from JSON alone. The audit inspected only the four authorized files, with no production run, edits, or commit. [Formatter](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_dbi_brane_throat.py:1766) · [Archived stdout](/var/projects/toy_physics/research/substructure_gates/results/probe11_3d_dbi_brane_throat_stdout.txt:1)

NEEDS REVISION