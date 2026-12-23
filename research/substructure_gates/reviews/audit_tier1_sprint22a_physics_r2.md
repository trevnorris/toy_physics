# S22A — Independent blind R2 physics audit

**Verdict: revisions required.** The principal R1 numerical failures have been corrected. Three interpretation issues remain in G4.

I inspected exclusively the four authorized files. This audit independently checks the analytical arguments, implementation and saved numerical evidence. I did not rerun the numerical solvers or modify any files.

References use **PY** for the S22A script, **JSON** for its results, **REF** for S21A and **R1** for the previous audit.

## Findings summary

| Severity | Count | Remaining issues |
|---|---:|---|
| CRITICAL | 0 | |
| HIGH | 0 | |
| MEDIUM | 3 | Bulk-gap identification, global-minimum certification, spinodal interpretation |
| LOW | 3 | N=11 parity qualification, registry attribution, dressing threshold |

## G1 — Compact U(1) and Wilson bounds

**R1 substantive findings resolved.**

- **Coarea dichotomy.** PY 324–343, 452–468 and JSON 260–276 explicitly distinguish bulk instability from the stable-endpoint branch. Given the underlying potential lower bound, clipping is now logically valid.
- **Analytical premises.** PY 452–458 identifies the Gaussian trial, Slater electric derivative cost, Wilson variance inequality and rotor commutator bound. The rational arithmetic certifies the resulting scalar inequalities conditionally.
- **Downward reporting.** PY 345–367 and JSON 109–120 correctly give \(T\ge1.045452\) at \(s_{\max}\ge0.8\) and \(T\ge0.801306\) at \(s_{\max}\ge0.5\).
- The finite-\(\beta\) joint result \(0.823620\), prescribed-wall bounds and Wilson cutoff scaling remain consistent with R1.

### LOW — Dressing thresholds require separate attribution

**PY 33–37, 394–405; JSON 150–158, 209–232.**

The inversion threshold \(a_{\min}=0.22345009451065323\) belongs specifically to the Coulomb-dressed hopping. For the slab proxy \(c_y=0.86413\), the same formula gives

\[
a_{\min}=\frac{4(1-0.86413)}{0.875}=0.62112.
\]

Both prescriptions lose inversion at \(a=0.125\). The opening summary should distinguish their thresholds.

## G2 — Parity-resolved compact-angle cube

**The R1 excitation-spectrum failure is resolved.**

PY 548–604 implements separate projected C-even and C-odd operators, with the complementary sector shifted to 2000. The independent random parity seeds remove the original continuation-induced trapping.

At \(N=9,\ u_4=2,\ \rho=-5.75\), JSON 425–439 gives

\[
\begin{aligned}
E_0^+&=4.627517496369881,\\
E_1^+&=5.08905188143969,\\
E_0^-&=4.752953541249738.
\end{aligned}
\]

Consequently,

\[
E_1=4.752953541249738<5.072940710833477,
\qquad
\Delta=0.12543604487985682.
\]

The previously misidentified excitation is correctly retained as the first **even-sector** excitation.

I independently checked every adjacent saved \(N=9\) step against

\[
0\le\frac{\Delta E_1}{\Delta\rho}\le4.
\]

All ten pass. The ground-energy secants also lie between their endpoint Hellmann–Feynman derivatives. The saved unstabilized \(N=7\) spectrum passes the corresponding checks.

### Occupancy and Trigger bounds

At \(\rho=-3.5,\ u_4=0\), JSON 327–341 gives

\[
P_1=\langle n_c^2\rangle-4P_2=0.6387060709364906.
\]

This establishes an intervening singly occupied majority at the sampled point, followed by \(P_2=0.9028453353737138\) at \(-4\). The stabilized result at \(-6\) gives \(P_2=2.4335651858757115\times10^{-6}\).

The corrected envelope interpretations agree with JSON 645–731.

| \(\lambda\) | N=9 one cube | N=9 four independent cubes | N=11 four independent cubes |
|---:|---:|---:|---:|
| 4.00 | 0.809851 | 1.464702 | — |
| 1.50 | 0.638482 | 1.073572 | — |
| 0.85 | 0.514600 | 0.762346 | 0.756966 |
| 0.40 | 0.428263 | 0.505526 | 0.497885 |

The broad-window factors round to \(1.10\) and \(1.98\). Both tight-window estimates exceed \(0.738\). The ultra-near-critical result correctly leaves feasibility **open**.

PY 850–863 and JSON 744 appropriately qualify algebraic FFT convergence, the absence of a continuum variational enclosure and the uncoupled four-cube comparator.

### LOW — N=11 cross-checks remain parity-conditional

**PY 605–610, 695–704, 765–779; JSON 587–636, 701–705, 725–729.**

The \(N=11\) calculation uses `resolve_parity=False` with a C-even starting vector. It supplies a useful ground-branch cross-check, but does not independently verify odd-sector ordering at that resolution.

The \(N=9\) parity-resolved spectrum supports the assumed ordering. Explicitly identify the \(N=11\) envelopes as even-seeded ground-energy cross-checks.

## G3 — Dual-London tensor pole and Trigger

**Cleared. No remaining substantive findings.**

- PY 647–664 and 1014–1019 explicitly require both conversion fields to complete their kink transitions for the combined Trigger floor.
- JSON 927–930 gives \(1.7211125091614683\) and \(1.1566437055282335\), correctly reported as **1.7211** and **1.1566**.
- JSON 854–905 gives a maximum entrywise residue discrepancy of \(2.472438920264608\times10^{-12}\), consistent with the stated \(2.5\times10^{-12}\) ceiling. The second eigenvalues are approximately \(4.0\times10^{-12}\).
- Exact rank one is correctly attributed to the limiting residue.
- The sharp-wall pole, massive-core false-photon control, uniform-medium identity and two local spinodal estimates remain consistent.

## G4 — Bulk stability and mobile walls

### Verified corrections

PY 1040–1060 and JSON 951–955 establish the requested 50-point spline comparisons.

| Quantity | Maximum sampled absolute error |
|---|---:|
| \(E\) | \(1.2784912017949068\times10^{-15}\) |
| \(dE/dr\) | \(1.3606560322898531\times10^{-11}\) |
| \(d^2E/dr^2\) | \(1.3063870840657188\times10^{-7}\) |

The spline is correctly described as \(C^2\).

The continuous one-wall calculation records \(m_e=0.33060515820303565\) and \(s_{\rm onset}=0.037236061591058356\). The competing minimum precedes the local spinodal.

The two finest site-centered examples remain convincing within the stated comparator.

| Observable | \(m_e=0.25\) | \(m_e=0.30\) |
|---|---:|---:|
| Lowest \(\omega^2\) | \(1.52687\times10^{-5}\) | \(3.27349\times10^{-6}\) |
| Unloaded tension | 0.420511 | 0.379886 |
| \(K/K_D\) | 1.007207 | 1.000522 |
| \(\omega_b\) | 0.044850 | 0.047045 |
| \(Z_b\) | 9.557488 | 10.583888 |
| Photon core share | 44.55% | 46.27% |

**JSON 1181–1207, 1271–1297.**

The registry energy splitting is correctly renamed. The \(m_e=0.33\) saddle is explicitly identified, its shoulder broadening is measured, and established wetting is no longer claimed.

The unconverged \(m_e=0.50\) run correctly withdraws all equilibrium observables. The local six-band comparator limitations in PY 1399–1405 and JSON 1379 are appropriately comprehensive.

### MEDIUM — The third wall eigenvalue is incorrectly identified as a bulk gap

**PY 84–86, 937–940, 1239–1246, 1367–1372; JSON 856–870, 1331–1345.**

The value

\[
\omega_2^2=0.0222838780847447
\]

belongs to the inhomogeneous wall Hessian. It cannot be the homogeneous exterior bulk gap.

This can be demonstrated independently from the saved data. Write \(r=m_e^2\) and let \(E(r)\) denote the six-band energy. The exterior quadratic coefficient is

\[
C(r)=\frac{3t_f}{2b}
+\frac{\pi^2}{16}\left[E(r)-8rE'(r)+\Pi\right].
\]

Since \(E''(r)<0\),

\[
C'(r)\ge-\frac{7\pi^2}{16}E'(r).
\]

Using concavity, \(E'(r)\le E(0.0625)/0.0625\) for \(r\ge0.0625\). The saved \(m_e=0.25\) values therefore imply

\[
C(0.33^2)\ge0.03408217,
\qquad
\omega_{\rm conversion,bulk}^2
=\frac{2C}{t_{\rm grad}}\ge0.45533.
\]

The exterior Relay threshold is independently \(\mu_{\rm rel}^2\simeq0.53795\) from REF 92–96.

Thus the observed third mode lies far below both homogeneous exterior thresholds.

**Required revision:** describe it as a soft third wall fluctuation mode accompanying shoulder broadening. Establish its spatial character separately before assigning a bulk interpretation.

### MEDIUM — Continuous minimization improves the estimate but does not certify globality

**PY 71–73, 1062–1110, 1346–1350; JSON 956–1017.**

The revised scalar minimization is a meaningful improvement over R1. However, it restricts the search to \(\phi_L=1,\ \phi_R\in[0,0.96]\). The two-dimensional search uses six local minimization starts at seven masses.

At the reported onset, the saved two-dimensional result actually records the exterior solution \((1,1)\), with \(s=0\). It does not independently record the competing degenerate minimum.

The evidence supports a **numerical one-wall coexistence estimate** of \(0.330605\), with onset occupation approximately \(0.03724\). The six-start search provides corroboration. Neither establishes an exhaustive two-dimensional global certificate or an exact onset occupation.

**Required revision:** qualify the globality and precision claims as numerical estimates, or supply a global reduction or enclosure establishing them.

### MEDIUM — Spinodal instability does not prove nonexistence of stationary walls

**PY 1226–1237, 1333–1339, 1412–1413; JSON 1019–1024, 1360–1366, 1379.**

The exterior quadratic coefficient is correctly negative,

\[
C=-0.2983707064732349,
\]

and the Newton residual is \(0.050314747895734445\).

These establish exterior instability and failure of this Newton solve. The final scope statement goes further by asserting that the instability prevents **any** converged stationary wall.

An unstable exterior precludes a stable equilibrium wall in the infinite-volume preparation. Stationary saddles and finite-domain stationary solutions are separate existence questions.

**Required revision:** retain the bulk-spinodal MUST-FAIL conclusion and state that the attempted Newton solve did not converge. Withdraw the universal stationary-wall nonexistence claim.

### LOW — Registry-mode attribution remains ambiguous

**PY 1301–1313, 1405–1409; JSON 1151–1165, 1211–1225, 1379.**

The negative bond eigenvalues \(-3.72183\times10^{-5}\) and \(-1.10007\times10^{-5}\) both belong to \(m_e=0.25\), at pitches \(0.125\) and \(0.0625\), respectively. No bond calculation is saved for \(m_e=0.30\).

Their identification as translation modes is physically plausible, but no eigenvector-overlap diagnostic is reported. Specify the mass and pitches and qualify the mode identification.

## Overall assessment

All four R1 HIGH findings have been substantially addressed. The parity repair, Trigger lower-bound interpretation, conditional coarea argument and withdrawal of unconverged equilibrium observables survive R2.

The remaining MEDIUM findings concern G4 interpretation. They do not invalidate the two stable site-centered examples or the numerical evidence for a competing bulk phase below the exterior spinodal. They prevent full physics-only clearance under the requested standard.

VERDICT: REVISIONS REQUIRED