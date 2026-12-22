# Tier-1 Sprint 18A — Blind physics audit

**The saved `all_pass = true` does not establish physical clearance.** Gate 1 substantially reproduces the companion calculations. Gates 2 and 3 contain material discrepancies between the implemented Hamiltonians, measured observables and claimed conclusions.

I reviewed the [implementation](research/substructure_gates/tier1/s18a_two_face_breathing_and_vacancy_excess.py), [saved results](research/substructure_gates/tier1/results/s18a_two_face_breathing_and_vacancy_excess.json), original companion derivations and S17A at `b224671e3`. Both Sprint 18A files are untracked. Automatic approval failed for an independent guarded numerical calculation, so this audit relies on source inspection, analytical checks and comparison with existing numerical evidence. No files were changed.

## Gate 1 — Companion verification

| Gate | Assessment | Finding |
|---|---|---|
| **1A Registry** | Clear | Fourier normalization, finite-padding inversion and exterior-sign reversal are consistent. Maximum discrepancy `4.1523117850193487e-14`. The positive registry costs measure static relative shear at fixed mean width. |
| **1B Stair** | Scoped clear | The projected height graph, winding gcd and diagonal kinetic term are consistent. Perfect `(111)` degree changes from `0` to `54`, with all `2437` representatives winding. The quadrature error `1.887379141862766e-15` covers only raw `L=3,(1,1)`. |
| **1C Corner** | Clear | Folding and cancellation of the alternating plaquette component are correct. At `L=32`, excess `0.24463305728954615` and rebate shift `-0.1160419869057733` substantiate the reconstruction control within the composite model. |
| **1D Crystal** | Clear within frozen-sector assumptions | Integer walks, Hermite majorization, curl borrowing and shifted-Schur bounds agree with the companion derivation. Maximum arbitrary-link Bloch discrepancy `2.942091015256665e-14`. Eight exclusions survive at `Delta=6.4576`. |
| **1E Endpoint** | Clear within trial assumptions | The rational calculation reproduces `6.467933067025263`, including the six-link bounds and wedge-phase electric allowance. The certificate applies to the fully active zero-mixing endpoint on compatible even lattices of size at least twelve. |

The remaining crystal lower bounds are `-0.11478206192119261` for `point_hole` and `-0.06205284105148151` for `hole_1d`. Both remain inconclusive.

**Gate 1B qualification.** The claimed zero shift across bulk crystals is false for the companion's stated \(H_*\). In `planes_2d`, active sites have four active and four identical inactive neighbors. In-plane active diagonal pairs therefore satisfy both projectors. Their frozen diagonal contribution is \(\lambda/2=0.005\) per lattice site. The complementary `hole_2d` pattern likewise activates inactive diagonal pairs. Pure phases and flat films retain the advertised zero shift.

## Gate 2 — Blocking physics defects

**1. Inconsistent Relay dynamics** — lines 290–324, 1285–1312.

Writing \(G=(\mu^2+L_4)^{-1}\), Stair uses the original hopping-boson overlap

\[
O_{\rm hop}=\exp[-\mu^4v^2\Delta S^TG^2\Delta S].
\]

Gate 2 instead computes

\[
O_{\rm canonical}
=\exp[-\mu^4v^2\Delta S^TG^{3/2}\Delta S/4].
\]

The latter is correct for canonical unit-mass oscillators. The original hopping oscillator has different dynamics, while S17's canonical completion includes mixed gradients omitted here. Consequently `0.9941095785546996` is valid for a separate oscillator hypothesis. It cannot consistently dress the existing Stair Hamiltonian without qualification.

**2. The stepped move is misidentified** — lines 1242–1260.

The periodic six-cell terrace becomes an eight-cell cube. Its tangential broken-bond count changes from 22 to 24. This contradicts the zero-area-cost description. The preparation has no imposed helical winding. Only its Wilson overlap `0.9263742855394179` is calculated. The stepped Relay overlap and rearrangement energy are absent. Applying this single Wilson factor to every Stair transition, including diagonal moves, establishes a sensitivity estimate only.

**3. Occupation susceptibility is overinterpreted** — lines 1314–1350.

The three-orientation counting and intensive normalization are reasonable in an independent dilute-domino approximation. However, the Hamiltonian reuses the outward bump energy for the inward pit and reverses S17A's positive compressive-load convention. It omits inter-face and inter-domino correlations.

The reported \(\chi_D^{occ}=0.01138364254330615\), factor-four COM relation and vanishing cross response follow from this imposed independent-face construction. They provide no independent evidence of dynamical decoupling.

**4. The breathing observable is uncalibrated** — lines 1369–1429.

The odd/even field decomposition, spectral sum and Yukawa cross propagator are mathematically consistent. However, the measured compliance is conjugate to an imposed polarization source. No stress-to-displacement calibration connects that source to occupation width.

Moreover, on the padded chain of length \(M\),

\[
\omega_1^2=\mu^2+4\sin^2\frac{\pi}{2M},
\qquad
Z_1=\frac8M\sin^2\frac{9\pi}{2M}.
\]

Thus the reported lowest odd residue vanishes as \(M^{-3}\). This is a finite-box bulk mode. The ratio `109.52051002415942` cannot establish enhanced mechanical breathing. The independently computed \(C_1(+-)\) and reversed \(C_1(++)\) signs are sound.

**5. Tilt release was never performed.** The positive static excess `0.635230611693278` compares two imposed configurations of equal active volume. It supplies no relaxation trajectory or spontaneous-faceting measurement. The saved Boolean asserting spontaneous faceting is unsupported.

## Gate 3 — Defect and vacancy diagnostics

**3A — Scoped clear.** The Bloch construction, electric weights and SCHA normalization are consistent. Uniform calibration error is `2.6645352591003757e-15`. The positive matched excesses at both sizes support the frozen-pattern diagnostic. They do not rigorously close the remaining two crystals.

**3B — Blocking accuracy claim.** The 81-twist nonwrapping traces correctly recover \(9\) and \(22.5\). The plaquette corrections and four-corner mass weighting are correct within Gaussian SCHA. However, lines 1595–1702 retain only the quadratic electric derivative cost. For the exponential Slater rotation, the derivative contains noncommuting higher-order terms. Its occupied-to-empty norm contains a quartic contribution proportional to

\[
-\frac{s^4}{6}\left\|[X,\partial_e X]\right\|_{\rm HS}^2.
\]

The quadratic expression can serve as a conservative derivative-cost estimate, subject to the wedge-phase treatment. The claim of an exact total expansion through fourth order is unjustified. The optimized polynomial remains a diagnostic with uncontrolled higher-order remainder.

**3C — Incorrect separation.** Line 1817 uses displacement `(2,2,2,2)`, whose minimum-image Euclidean distance is **4**, not 2. The saved binding energies are consistent with the stated subtraction for the actual geometries.

| Actual distance | Binding energy |
|---|---:|
| \(1\) | `-0.3081059360527223` |
| \(\sqrt2\) | `-0.031134048111110424` |
| \(4\) | `-0.00042136824813177043` |

The requested axial distance-two measurement is missing. These are finite-volume, gauge-omitted formation diagnostics.

## Gate 4 — Controls and disposition

The registry, arbitrary-link moment, uniform SCHA, quartic-trace, reconstruction and raw-pair isolation controls substantiate their narrow claims. The control named `calib_Hstar_unlocks_111_preserves_flat_and_crystals` checks only degree and winding count. It never evaluates preservation of flat or crystalline energies.

Clearance requires consistent Relay dynamics, a genuine stepped transition, calibrated mechanical response, corrected occupation and release claims, accurate electric-order qualification, and the missing distance-two vacancy calculation.

**VERDICT: BLOCKED**