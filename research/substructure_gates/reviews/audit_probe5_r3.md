Both Major fixes pass. Two field labels still need revision. I found no numerical regression in the requested scope.

**C1.** With \(s=e^y\), the code integrates the scaled deficit directly. For \(y\ge0\), it rationalizes \(1-(1+e^{-2y})^{-3/2}\) to avoid cancellation. The limiting integral is exactly \(2\). The 16- and 32-panel rules, each using 24 points per panel, differ by at most `1.141309269314661e-13` across all five \(q\) values. An independent small-\(q\) expansion through \(q^9\) agrees with every saved scaled deficit to within `2.220446049250313e-16`. [Quadrature and pass conditions](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_massless_causal_mass.py:826) · [Saved values](/var/projects/toy_physics/research/substructure_gates/results/probe5_3d_massless_causal_mass_results.json:397)

| \(q\) | \(F(q)\) | \((1-F(q))/q\) |
|---:|---:|---:|
| `1e-1` | `0.8400014303380969` | `1.599985696619031` |
| `1e-2` | `0.980734480540668` | `1.9265519459331955` |
| `1e-3` | `0.9980107868610021` | `1.9892131389978662` |
| `1e-4` | `0.9998001423954114` | `1.998576045886764` |
| `1e-5` | `0.9999800017693299` | `1.9998230670119612` |

**B1.** The prescribed \(\omega=(\omega_{\rm real}+10^{-4})+10^{-7}i\) gives \(z=0.00037242917781332707+3.724391778237173\times10^{-7}i\). Its imaginary-to-real ratio is `0.0010000268507705248`, and \(\lvert zK_0+1\rvert\) is `0.0013017930733633556`. The pass condition enforces positive real part, \(0<\operatorname{Im}z<0.01\operatorname{Re}z\), and residual below `0.005`. [B1 implementation](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_massless_causal_mass.py:500) · [Saved upper-lip values](/var/projects/toy_physics/research/substructure_gates/results/probe5_3d_massless_causal_mass_results.json:228)

**Verdicts and wording.** All 128 combinations of the seven check flags produced the expected aggregate and section verdicts. Failure of either A check makes all three A verdict fields `undetermined`. B2 records the crossing as `observed` and leaves the imposed Dirichlet spectrum open. C1 correctly limits the counterexample to what removing moment control *can* change. D1 stdout correctly attributes `3802x` to the 2,000-point grid comparator and `245.2x` to the exact global KG bound. [Verdict construction](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_massless_causal_mass.py:1117) · [C1 and B2 wording](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_massless_causal_mass.py:48) · [D1 stdout](/var/projects/toy_physics/research/substructure_gates/results/probe5_3d_massless_causal_mass_stdout.txt:15)

**Remaining label fixes**

- C1’s metric `pow_deficit_over_q_1e5` names \(10^5\). It stores the value at \(10^{-5}\). The five-row JSON series has the correct key. [Metric definition](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_massless_causal_mass.py:889) · [Saved metric](/var/projects/toy_physics/research/substructure_gates/results/probe5_3d_massless_causal_mass_results.json:87)
- D1 still emits `massive_K_R_finite_diamond_response_bounded_tested_T` as `fail`. The field names no bound. The check establishes growth of finite-sample medians and exceedance of specified KG comparators. An affirmative field such as `m9_T12_median_exceeds_global_KG_bound` with value `observed` would report exactly what passed. [D1 predicate](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_massless_causal_mass.py:1010) · [Saved verdict](/var/projects/toy_physics/research/substructure_gates/results/probe5_3d_massless_causal_mass_results.json:32)

Using the saved section measurements, I reproduced all seven detail strings and metric dictionaries, the JSON summary, and stdout byte for byte, including `7/7`. A fresh full numerical replay was unavailable because the required guard could not access the systemd user bus. The four reviewed files were untracked at HEAD `7d2aa6c65`. No files were edited or committed.

**Verdict scope — Probe 5 Round 2 fixes in the four specified working-tree files. Revision is limited to the C1 metric key and D1 verdict label.**

REVISE REQUIRED