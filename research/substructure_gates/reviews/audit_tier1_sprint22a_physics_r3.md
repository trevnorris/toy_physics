# S22A — Independent blind R3 physics audit

**All six R2 findings are substantively resolved.** I found no remaining CRITICAL, HIGH or MEDIUM issues. Five LOW issues remain.

I inspected exclusively the four authorized files, without executing Python, rerunning solvers or modifying files. References below use **PY** for S22A, **JSON** for its results and **REF** for the imported S21A constants and helpers.

| Severity | Remaining |
|---|---:|
| CRITICAL | 0 |
| HIGH | 0 |
| MEDIUM | 0 |
| LOW | 5 |

## R2 closure verification

### G4 MEDIUM #1 — Third wall eigenvalue

**Resolved.** Expanding the homogeneous exterior potential gives

\[
C(r)=\frac{3t_f}{2b}
+\frac{\pi^2}{16}[E(r)-8rE'(r)+\Pi],
\qquad r=m_e^2.
\]

The Relay coupling produces no quadratic conversion–Relay mixing at the exterior because both first derivatives of the sine conversion functions vanish there. Mass normalization therefore gives the two thresholds

\[
\omega_{\mathrm{conv}}^2=\frac{2C}{t_{\mathrm{grad}}},
\qquad
\omega_{\mathrm{Relay}}^2=\mu_{\mathrm{rel}}^2.
\]

At \(m_e=0.33\), \(t_{\mathrm{grad}}=0.1497027\). An independent interpolation check using the saved G3 coefficients and spinodal roots brackets the conversion threshold between approximately \(0.4764351\) and \(0.4764430\), consistent with the reported \(0.47644003915153205\). The Relay constant independently gives \(0.5379477413910018\).

**PY 1052–1068, 1083–1097, 1183–1229, 1305–1306; REF 92–96; JSON 880–881, 897–898, 914–930, 1561–1562.**

The finest-grid third mode has the following saved diagnostics.

| Observable | Value |
|---|---:|
| \(\omega_2^2\) | 0.0222838780847447 |
| `peak_abs_u` | 14.1875 |
| `mean_abs_u` | 14.085653700542323 |
| `conversion_field_share` | 0.949744892036128 |
| `active_share_s_gt_0p005` | 0.6792547047142733 |
| `rev_parity` | −0.9999999999999973 |

The definitions correctly use normalized mass-weighted eigenvectors. The coarser grid corroborates their spatial character. The mode is correctly identified as a soft, conversion-dominated inhomogeneous fluctuation, odd under the defined combined reversal.

**PY 1247–1248, 1278, 1292–1306, 1487–1492; JSON 1504–1521, 1546–1563, 1597.**

The saved JSON contains aggregate diagnostics only. Their formulas and consistency are verified, while independent reconstruction of the eigenvectors remains unavailable.

### G4 MEDIUM #2 — Coexistence

**Resolved.** The numerical one-wall estimate and six-start corroborating search are explicitly qualified.

At \(m_e=0.33060515820303565\), the saved record includes both the exterior \((1,1)\) with \(V=0\) and the competing state \((1,0.7527565629361298)\) with

\[
V=1.3877787807814457\times10^{-17},
\quad s=0.03723605732841312.
\]

The independently parameterized one-wall result gives \(s=0.037236061591058356\). The numerical degeneracy precedes the local spinodal \(0.35184098391664714\). No exhaustive global certificate is claimed in the result interpretation.

**PY 1087–1144, 1406–1413, 1450–1458; JSON 967–977, 1028–1044, 1047–1063.**

### G4 MEDIUM #3 — Spinodal MUST-FAIL

**Resolved.** The negative exterior coefficient \(C=-0.2983707064732349\) gives \(\omega_{\mathrm{conv}}^2=-3.9861766885064185\). Long-wavelength exterior perturbations consequently destabilize an infinite-volume equilibrium wall.

The attempted Newton solve ended with residual \(0.050314747895734445\). Equilibrium observables are withheld and stationary saddles remain a separate existence question.

**PY 1260–1276, 1441–1445, 1493–1496; JSON 1104–1110, 1579–1584, 1597.**

### R2 LOW findings

| Finding | Verification | Status |
|---|---|---|
| G1 dressing attribution | \(a_{\min}=4(1-t_0)/0.875\) gives 0.22345009451065323 for Coulomb and 0.62112 for the slab. PY 33–38, 409–425; JSON 162–186, 216–240. | Resolved |
| G2 \(N=11\) parity | Explicit even seed, `resolve_parity=False`, ground-energy-only qualification. PY 623–628, 718, 792–798, 880–884; JSON 710–716, 735–741, 755. | Resolved |
| G4 registry attribution | Both negative bond eigenvalues belong to \(m_e=0.25\). No \(m_e=0.30\) bond run is claimed. PY 1364–1376, 1484–1487; JSON 1285–1299, 1369–1383. | Resolved |

The independent discrete shift-mode formula is

\[
\mathcal O_0^2=
\frac{|U_0^{T}M^{1/2}D_ac|^2}
{(D_ac)^TM(D_ac)},\qquad
(D_ac)_i=\frac{c_{i+1}-c_{i-1}}{2a}.
\]

PY 1157–1159, 1278 and 1287–1291 implement this correctly. The reported bond overlaps are \(0.9999949666451035\) and \(0.9999996859878466\), supporting the translation-mode interpretation.

## Remaining findings

**LOW 1 — G4 bounded-minimum label.** At \(m_e=0.33\), `min_1wall_bounded` reports \(4.9823034037686786\times10^{-5}\). The allowed endpoint \(\phi_R=0.96\) has a lower value. Concavity of \(E\), the saved exterior coefficient and \(E'(r)\le E(0.0625)/0.0625\) give an upper bound of approximately \(3.967\times10^{-5}\) there. The solver found the competing local dip. Label it accordingly. This does not invalidate the numerical coexistence crossing. **PY 1099–1107, 1141; JSON 880–881, 1009–1025, 1561.**

**LOW 2 — G4 spatial-mask terminology.** The reported 67.9% includes every site with \(s>0.005\), including the core. It does not isolate the shoulder/tail alone. The peak and mean independently support outer localization. **PY 1295–1303, 1491; JSON 1554–1559, 1597.**

**LOW 3 — G4 residual global terminology.** The section heading and `run_g4` docstring retain “Global Bulk Stability” despite the correctly restricted numerical certification elsewhere. **PY 1046–1051, 1455–1458; JSON 977.**

**LOW 4 — G1 scope-note normalization.** The standalone scope note should explicitly retain \(b=1,\ t_f=0.1996\) for the quoted numerical coarea floors. Their dependence on \(\sqrt{bt_f}\) prevents unconditional extrapolation. **PY 29–32, 340–351, 376, 479–486; JSON 95–98, 117–120, 285.**

**LOW 5 — G3 jump-position qualification.** The quoted Trigger caps 1.7211 and 1.1566 apply specifically to \(r_{\rm pos}=0.5\). Other saved positions give different caps. Add this qualification to the summary and scope note. **PY 70–71, 995–1000, 1039–1040; JSON 932–947, 959.**

## Overall gate assessment

- **G1:** Conditional rational bounds, dressing inversion and cutoff scaling remain consistent.
- **G2:** Parity-resolved spectra, occupation probabilities and finite-cluster envelope conclusions remain consistent. Ultra-near-critical feasibility remains open.
- **G3:** Tensor-pole limit, massive-core control, uniform identity and spinodal estimates remain consistent.
- **G4:** The two finest stable site-centered examples survive scrutiny within the stated local six-band comparator. The near-coexistence saddle and spinodal failure are appropriately distinguished.

The remaining LOW findings do not change any principal gate conclusion or reopen an R2 MEDIUM finding.

VERDICT: CLEARED