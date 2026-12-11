**Probe 19 R4 reproduced field for field.** Substituting only the saved `elapsed_seconds` made the regenerated JSON byte-identical. `format_stdout` reproduced all 2,628 bytes, including the final newline. The source contains 0 AST `Assert` nodes and 0 source-level RNG calls. Its SHA-256 matches both artifacts exactly: `df1679f7983ef0a0e98eb2c5dab2ea3b559d7535f934c9c3ec3c8532ebfbadb4`. The host unit, exit code and 4.80 s duration are user-supplied provenance. [Source](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_teleparallel_inplane_frame_gravity.py) · [JSON](/var/projects/toy_physics/research/substructure_gates/results/probe19_3d_teleparallel_inplane_frame_gravity_results.json) · [Stdout](/var/projects/toy_physics/research/substructure_gates/results/probe19_3d_teleparallel_inplane_frame_gravity_stdout.txt)

| Scope | Independent verification |
|---|---|
| **P19A** | The common-\(k\) coefficient system has the single TEGR line. The position-space witness gives \((I_1,I_2,I_3)=(4,2,4)\), hence \(L_{\rm TEGR}=+2\). An invertible 16-field basis gave zero coupling between the five stated blocks. The pseudoscalar requires \(A\ge0\), hence \(c_1\ge1/4\). The vector diffeomorphism is a null direction. Eliminating \(p_{10}\) at \(k_3\ne0,\ A\ne-2\) gave \(K=\mathrm{diag}(-2B,4A/(A+2))\) and \(G=\mathrm{diag}(-4A/(A+2),2B)\). Their opposite paired signs prove unbounded energy in all four nonzero quadrants and confirm all three witnesses. An independent derivative-coefficient calculation gave 64/64 nonzero momentum differences, 16/16 zero EL residuals and the full 4D plane-wave match. |
| **P19B** | With \(s=2c_1+c_2\), fixing \(E_3=S=0\) while retaining \(b_3\) gave gauge determinant \(-k_3^2/2\), constraint determinant \(-4k_3^4(s+c_3)^2\), and luminal scalar coefficient \(2s(s+3c_3)/(s+c_3)\). The stated Type-2 wave solves all 16 EL equations on shell in its stated domain. Both vector branches reduce to pure constraints. The three generic scalar ranks are \(2,3,2\), with the \(c_3=+1\) rank dropping to 2 on shell. Both imposed-\(W=0\) tensor polarizations have coefficient \(+2\) and speed \(c\). |
| **Static PPN** | Finite \(\gamma\) and \(c_{\rm eff}\) require \(s+2c_3\ne0\). The static Hessian determinant is \(8s(s+3c_3)\). At \(s=1,\ c_3=-1/2\), its determinant is \(-4\), with \(\Phi=0\) and \(\nabla^2\Psi=8\pi G\rho\). At \(c_3=-1/3\), the action collapses to \(-\tfrac23|\nabla(\Phi+\Psi)|^2\), forcing \(\rho=0\). TEGR gives \((\gamma,c_{\rm eff})=(1,-2)\), and \(c_3=+1\) gives \((1/3,-4/3)\). For finite \(c_3\ge0\) on \(A=0\), \(0\le\gamma<1/2\). The distance from unity in the supplied Cassini units has unattained infimum \(0.5/(2.3\times10^{-5})\), and is \(28{,}985.5\) at \(c_3=+1\). |
| **P19C** | The harmonic kinetic identity, \(K^2=I_{10}\), exchange ratios \((1,2,0,8,2)\), all-24-component torsion identity and diagonal-coframe axial zero checked exactly. The prescribed metric gives \(\ddot r=-(GM/r^2)/(1+2\gamma GM/r)\) at coordinate rest and \(\Omega^2=(GM/r^3)/(1+\gamma GM/r)\). Independent 70-digit optical quadrature at \(\epsilon=10^{-6}\) agreed with all three saved deflection coefficients within \(2.3\times10^{-16}\) relative. Both the docstring and stdout correctly qualify the imposed worldline and metric and leave dynamical two-mouth sourcing open. |
| **Validators** | The unmodified validators accepted both saved and reproduced records. A field-by-field mutation sweep rejected 1,038 module mutations and 1,097 record mutations. Both validators also rejected coordinated changes to the Hamiltonian witness, PPN result and deflection rows that preserved their internal arithmetic. |

### Blockers

0.

### Majors

0.

### Minors

1. **P19B reports two correct conclusions with only partial executable provenance.** Stdout prints the on-shell rank of 2 as literal text. The three rank computations are off shell. The `diagonal_b3_zero_antisymmetric_obstruction_exact` flag checks the antisymmetric equation alone. I independently obtained rank 2 and both diagonal-preparation equations, \(-4k_3^2(\Phi-\Psi)=0\) and \(-4k_0k_3(\Phi+\Psi)=0\), confirming the traveling-wave obstruction at \(c_3=+1\). [Obstruction and rank checks](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_teleparallel_inplane_frame_gravity.py:544) · [Stdout formatter](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_teleparallel_inplane_frame_gravity.py:1230)

**Audited scope:** Probe 19 R4 P19A, P19B and P19C science, mathematics, artifact provenance, reproduction, stdout formatting and both validators across the three authorized files only. **0 Blockers, 0 Majors, 1 Minor.**

SCOPED CLEAR