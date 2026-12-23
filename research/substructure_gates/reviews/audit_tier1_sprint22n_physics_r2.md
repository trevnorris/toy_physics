# S22N — Independent blind physics R2 audit

**Findings: 0 CRITICAL, 0 HIGH, 3 MEDIUM, 3 LOW.**

The principal R1 objections have been addressed. The fixed-pitch obstruction, revised Kasner interpretation, high-precision trajectory and direct interior compatibility calculation are convincing. Three mathematical and interpretation issues remain.

I inspected exclusively the four authorized files. This is an independent mathematical and saved-results audit, without executing the imported dependency chain. References below use **S22N**, **JSON**, **S21N** and **R1**.

## G1 — Cubic Noether obstruction

**No substantive remaining finding.**

- The explicit permutation projectors and eigenspace projections correctly distinguish branch 4 from branch 2. Both templates have nonzero projections before fallback at all four periods, with multiplicities one and two respectively (S22N:148–160, 190–229, 402–407, JSON:14–33, 58–77, 102–121, 146–165).
- All five orthonormal displacement columns are tested. Maximum crossing and assembled spatial deficit residuals are `1.5858933482927786e-14` and `6.977687768569579e-15` (S22N:486–495, JSON:207–208).
- The \(q^4\) trend is appropriately qualified as numerical evidence for the orthonormal projection. The distinction from the unnormalized displacement generator is explicit (S22N:595–601).
- The restricted universal symmetric clock-family exclusion remains sound, with joint fractional floor `0.3867446944857323` (S21N:495–505, S22N:513–535, JSON:257–260).

R1 G1.1–G1.3 are resolved.

## G2 — Kasner vacuum and tidal decomposition

### Verified

The revised interpretation correctly acknowledges
\[
\operatorname{Sym}^2_0(V_\perp)=\mathbf1\oplus\mathbf2\oplus\mathbf2.
\]

The continuum gauge-invariance qualification is confined to the transverse shear difference. The physical singlet question and ghost question remain explicitly open (S22N:1006–1019).

The real \(q=\pi\) construction fixes the R1 singular-vector error. The MP50 calculation propagates the maximizing right singular vector of the double-precision operator using the same assembled Hessians (S22N:695–728, 880–914).

| \(q=\pi\) measurement | Proper | Frozen |
|---|---:|---:|
| MP50 initial edge norm | 1.0 | 1.0 |
| Full final edge operator norm | 4859914.293608619 | 167322506.4247032 |
| Full final crossing operator norm | 1252.91832646051 | 7838.9391840683475 |
| MP50 final crossing norm | 1252.9165144847611 | 7839.082120362578 |
| Final MP50 relative discrepancy | 1.5053390530397812e-06 | 1.834469907031456e-05 |
| Odd-doublet final flat-gauge overlap | 0.9999888961178697 | 0.999988588345887 |

JSON:428–501, 607, 820–893, 999.

All five spatial slices are included. The fractional length conversion \( |\delta s_2-\delta s_3|/(2\bar s)\) is correct.

### MEDIUM G2.1 — The odd projector and shear select different transpositions

**S22N:768–791, 857–861, 979–985. JSON:447–460, 593–606, 839–852, 985–998.**

`P_mats[1]` corresponds to permutation `(0,2,1)`, exchanging transverse axes **3 and 4**. The shear functional compares axes **2 and 3**.

On this selected odd subspace,
\[
(\delta s_2,\delta s_3,\delta s_4)=(0,a,-a).
\]
Consequently,
\[
|\delta s_2-\delta s_3|
=\tfrac12|\delta s_3-\delta s_4|.
\]

The saved measurements exhibit precisely this factor of two. The proper final fractional shear is `0.4673357739532239` in the selected odd block versus `0.9346715915365692` in the full space.

The measured restricted observable is legitimate, but the numerical thresholds do not establish the corresponding bounds for the symmetry-aligned odd shear. Select the \(2\leftrightarrow3\) projector or measure \(3\leftrightarrow4\) shear and revise the thresholds. The qualitative finite-segment boundedness conclusion survives.

### LOW G2.2 — Residual quantitative summary discrepancies

**S22N:39–52, 1007–1016. JSON:438, 496, 532, 830, 888, 924, 1191.**

The header's frozen `7839.2` agrees with neither the full operator nor MP50 result at the displayed precision. The singlet norm is `7838.925363793493`.

The proper cancellation example is accurate. Frozen \(\delta(XY)\) instead changes from `0.741317321432016` to `66.81737490516934`. Explicitly limit the approximately 35-fold residual-amplification example to the proper clock throughout.

## G3 — Two-slab stationary blocking

### Verified

The seven displacement columns and complementary solve are correctly constructed (S22N:1047–1078).

| Measurement | Period 16 | Period 32 |
|---|---:|---:|
| Interior numerical nullity | 7 | 7 |
| Complementary minimum singular value | 0.002940344091696127 | 0.0007371042932806535 |
| Minimum singular value divided by \(q^2\) | 0.019066825195929994 | 0.019119175542539443 |

JSON:1196–1227.

The doubled-momentum compatibility calculation is now genuinely implemented. The five-vertex and two-boundary-time projected norms are respectively `0.00035529533768162224` and `0.007182919294761287` (S22N:1104–1147, JSON:1206–1208).

The genuine three-leg harmonic extension is also now evaluated separately from the fine-gauge comparison.

### MEDIUM G3.1 — The reported spatial-four vector difference uses incompatible bases

**S22N:1170–1197. JSON:1211–1213.**

The harmonic extension uses the SVD-derived orthonormal boundary basis returned by `la.orth`. The matched fine contraction uses the QR-derived basis `Q_sp`.

These bases span the same space but generally differ by a unitary transformation. Directly subtracting their four-component contraction vectors therefore produces a basis-dependent number.

With \(U=V_{\rm bdy,sp}\) and \(Q=Q_{\rm sp}\), the correct comparison is
\[
\left\|B_{\rm harmonic}-U^\dagger Q B_{\rm fine}\right\|.
\]

The reported difference `0.014755420240306419` is consequently unsupported as a matched vector difference.

The individual norms `0.014831746798934802` and `0.00026031094731767936` remain valid. Their substantial separation independently establishes that the two contractions differ.

### MEDIUM G3.2 — Compatibility and refinement conclusions exceed the direct test

**S22N:1142–1147, 1216–1246. JSON:1206–1213, 1227–1242.**

The calculation establishes failure of second-order interior compatibility for the selected complementary harmonic representative \(Lv\), with fixed linear boundary data.

For a general first-order interior representative,
\[
u_{\rm int}^{(1)}=L_{40}v+V_7a,
\]
the compatibility condition involves \(C(u^{(1)},u^{(1)})\). The implementation does not establish independence of the entire seven-component obstruction from \(a\). The fine-gauge third-leg agreement tests a different contraction.

Additionally, the period-32 direct two-slab cubic audit is `null`. The refinement factor `13.095222360879573` compares **fine-lattice** obstructions exclusively. It establishes no refinement law for the genuine harmonic-extension contraction.

Restrict the conclusion to the tested representative and period, or demonstrate representative independence and measure the blocked refinement separately.

### LOW G3.3 — Normalization and scaling qualifications

**S22N:62–66, 1144–1147, 1219–1220, 1236–1242.**

The two reported compatibility norms use separately orthonormalized subspaces. They are not literally norms of the corresponding raw \(V_7^\dagger C\) components, and those subspaces need not be mutually orthogonal.

The two complementary singular values strongly support \(q^2\) scaling. Two sampled momenta do not prove an asymptotic scaling theorem.

## G4 — Canonical ADM and Einstein cubic control

**No substantive calculation defect found.**

The ADM coefficients, constraint algebra, Dirac bracket, TT reduction, conserved-source exchange and cubic connection variations remain sound (S22N:1271–1449).

The saved results recover the rank-10 bracket, five TT pairs, clock coefficient `0.6666666666666665`, spatial response ratio `0.5`, and gravitomagnetic exchange `-0.3086419753086419` (JSON:1252–1307). The spectral and centered-sine controls behave consistently.

### LOW G4.1 — Off-shell vertex terminology

**S22N:85–87, 1425–1438. JSON:1313–1318, 1413–1418.**

The nonzero \(00\) and \(13\) probes are off-shell third-leg Einstein vertex components. Calling them physical vertices risks suggesting an on-shell three-graviton amplitude. The mixed-wave Ward control itself is valid.

## Overall judgment

The major R1 physics objections are resolved. The remaining revisions concern symmetry-aligned shear normalization, basis-consistent harmonic-extension comparison, and the scope of the nonlinear blocking conclusion. None overturns the fixed-pitch cubic obstruction or the continuum ADM positive control.

VERDICT: REVISIONS REQUIRED