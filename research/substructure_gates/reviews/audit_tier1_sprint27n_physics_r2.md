# S27N / N3b — Independent audit, Round 2

**The saved benchmark passes all five G1 predicate groups, all 20 coarse predicates and all 17 fine predicates when independently evaluated against the supplied records.** I found no incorrect 5D trace coefficient, missing shift contribution to the ADM charge, or incorrect midpoint parity prescription.

I found a significant constraint transient in the G1 normal-kick experiment, together with several limitations on the physical interpretation and provenance guarantees.

**Audit completeness is blocked.** The repository's mandatory numerical-job guard requires `_scratch/` writes and a systemd user manager. The sandbox denied access to the manager, and the outside-sandbox approval request failed. I completed the read-only compilation, analytical examination, provenance verification and saved-data consistency checks. I could not independently execute the requested SymPy/SciPy solver and optimizer replays under that guard. The distinction matters for the verdict.

No repository files were modified. I did not inspect `_scratch/`.

## 1. Findings by severity

File abbreviations throughout this report refer to the seven requested files.

| Abbreviation | File |
|---|---|
| `E` | `s27n_engine.py` |
| `G` | `s27n_g1_asymmetric_v2b_gauge_and_em.py` |
| `C` | `s27n_g2_live_3d_charged_pairs_coarse.py` |
| `F` | `s27n_g2_live_3d_charged_pairs_fine.py` |
| `GJ`, `CJ`, `FJ` | Corresponding G1, coarse and fine JSON files |

### CRITICAL

None identified.

### HIGH — H1. The normal-kick experiment has a substantial constraint-violating transient

**Evidence:** `G:1194–1206,1532–1555,1577–1607`, `GJ:8514,9840,21070,22252,22332`.

The kick rotates the matter phase and changes its spatial momentum while retaining the originally stationary gravitational initial data. There is no corresponding momentum-constraint solve.

The retained raw histories reveal the following.

| Diagnostic | Symmetric kick | V2B-ratio kick |
|---|---:|---:|
| Initial ADM M RMS | 0.0009928048 | 0.0009422410 |
| Maximum GH C RMS | 0.01916238 | 0.02049503 |
| Maximum ADM M RMS | 0.2409780 | 0.3429337 |
| Maximum ADM H RMS | 4.0921233 | 7.0352890 |
| Maximum ADM H RMS during 10–40 | 4.0921233 | 6.8842482 |
| Maximum ADM H RMS during 40–70 | 0.0019227 | 0.0051739 |

The first spectral window used by the acceptance predicate overlaps this transient.

There is meaningful contrary evidence to a purely transient explanation. The asymmetric fundamental persists strongly in both later windows. Consequently, the result supports a **persistent asymmetric oscillatory response**, but the artifacts do not establish a clean, constraint-controlled physical radiation-channel measurement.

This finding concerns the G1 kicked preparation. It does not invalidate the separately prepared G2 charged pairs.

### MEDIUM — M1. FIN is profile-specific, but its test-body approximation changes the gravitational coupling

**Evidence:** `E:2218–2223,2257–2278,2280–2304,2325–2335,2381–2391`, `G:1445–1489`.

The six FIN tables are genuinely computed separately. Their saved source labels, values and hashes agree.

However, the source uses `cpl=0.02`, while `fair_pull_force()` constructs the test lump using `cpl=1e-9`. The Maxwell coefficient follows that coupling through `ce` at `E:224`.

The gravitational FIN numerator contains the test matter stress and wall-binding response. Its test-body calculation does not include the full gravitational response of the extended Maxwell stress in the same way as the separate WEP calculation at `G:1366–1386`.

For the coarse charged preparation, the saved test-body electromagnetic energy share is `0.009126292843346748`. The source share is `0.010082936903962302`.

This is a legitimate weak-backreaction approximation if explicitly scoped. It leaves an approximately percent-scale ingredient whose effect on the near-cancellation force has not been independently bounded by the six FIN comparisons.

### MEDIUM — M2. The provenance checker does not independently authenticate all dependencies and shard identities

**Evidence:** `G:42–44,1470–1475,2093–2096`, `C:349–374,619–628`, `F:98–106,277–286`.

Every supplied hash checked against the current files and serialized profile contents matched.

The implementation nevertheless has gaps.

- The shard verifier compares the stored profile digest with another stored digest. It does not independently canonicalize and hash the profile.
- It does not require the record's internal tag to match the expected filename/tag and parameter specification.
- G1's recorded hashes omit the imported Probe-54 and Probe-56 utilities.
- Fine runs call coarse-driver implementation code, while their run provenance records the fine driver, engine and G1 JSON. The aggregate additionally records the coarse JSON.

These are reproducibility limitations. I found no evidence of an actual mismatch or substituted shard in the seven supplied artifacts.

### MEDIUM — M3. The causal-face test establishes the requested geometric inequalities, with limited physical scope

**Evidence:** `C:91–110,480–489`, `F:177–183`, `G:1494–1496,1520–1527`, `E:2533–2544,2604–2680`.

Every G2 record satisfies the requested axis-specific face inequalities, including the shifted preparation.

The inequalities use unit coordinate propagation speed and the initial excitation center. The extended source, finite-difference stencil, elliptic initial-data solve and dynamical metric require additional qualifications for an exact causal-independence claim.

The G1 lone and kicked experiments also extend beyond their nominal transverse one-way crossing times. In particular, the comment describing the lone `T=100` preparation on `edge=(76,130)` as causal is too strong.

The e76/e96 comparison provides useful empirical evidence for the G2 hover preparation.

### MEDIUM — M4. Completion and MUST-FAIL enforcement have residual fail-open cases

**Evidence:** `C:194–230,543–550`, `G:940–947,1254–1262,1581–1607`, `E:1909–1926,2746–2751,2828–2855`.

The supplied positive records completed successfully. The remaining weaknesses concern what future failures could satisfy the predicates.

- `hover_Fgauge` accepts any non-completed status.
- The wrong-EM-trace control does not explicitly require completion through its target time.
- A general `RuntimeError` from measurement is classified as `level_surface_failed`.
- `ds2_lv <= 0` does not explicitly reject NaN.
- `level()` checks convergence and displacement but does not certify a unique continuous level-surface branch.
- Both least-squares calls check optimizer success. Neither separately certifies parameter identifiability or an acceptable residual.

The actual saved `hover_Fgauge` failure has the expected derivative-failure explanation. None of these weaknesses produced an identified false positive in the supplied records.

### LOW — L1. Several labels overstate exactness

**Evidence:** `C:9,19–29`, `F:4–12,86–89,145–173`, `G:628–658`, `E:2839–2855`.

- The coarse and fine drivers describe zero fitted parameters, while their inverse diagnostic fits both force and tide normalization.
- The forward predictions remain distinguishable from those fits.
- The matched GH values are linearly interpolated to exact target times. The histories have no snapshots exactly at 30, 56 or 70.
- The fine radial face is `74.97695406385388`, despite the introductory claim that all faces exceed 75.
- The G1 maximum-error key says 13 diagnostics, while the current Cartesian evaluator returns 15 error quantities.

These discrepancies do not change the evaluated predicates.

### LOW — L2. Half-domain species retention is symmetry-enforced

**Evidence:** `E:2756–2771`, `F:125–135,154–157`.

The half-domain reconstruction correctly obtains individual full-domain charges using exchanged species parity. It then sets `Q_1 = Q_0` exactly.

Consequently, the separately reported half-domain species-loss convergence ratios are mathematically identical. The full-domain and shifted tests provide the independent species check, over their shorter duration.

---

## 2. Static, C-engine, provenance and mathematical verification

### 2.1 Static hygiene

| Test | Independent result |
|---|---|
| AST `Assert` nodes, all four scripts | 0 |
| Literal `_scratch` references | 0 |
| Active `-ffast-math` compiler options | 0 |
| Strict JSON parsing | 3/3 passed |
| Duplicate JSON object keys | 0 detected |
| Frozen profile canonical hashes | 6/6 matched |
| Embedded G2 run provenance | 17/17 matched |
| Aggregate provenance | 3/3 matched |

There is one literal `-ffast-math` occurrence in `E:28`, in documentation explicitly stating that the option is excluded. The actual compiler flags at `E:1468–1478` exclude it.

### 2.2 Independent GCC compilation

I extracted the C sources through the Python AST and compiled them into anonymous memory-backed objects. GCC compilation and assembly used `-pipe`, followed by direct shared-object linking into memory to avoid filesystem temporary files.

| Variant | Return code | stderr bytes | Shared object bytes |
|---|---:|---:|---:|
| slab2d | 0 | 0 | 99,328 |
| slab2d4 | 0 | 0 | 95,232 |
| slab3d | 0 | 0 | 132,240 |
| kern | 0 | 0 | 14,816 |

This verifies clean compilation. Independent execution of the compiled numerical kernels remains outstanding.

### 2.3 SHA-256 provenance

**Independently recomputed file digests**

| File | SHA-256 |
|---|---|
| E | `1da063992dcf6f6938be1be8d84a1826aefb3a427543318b6b97b0cb2c6fff14` |
| G | `be94d9632c5560557262f7f2cf2ee9f2c7b53c73254fbe765b64eb9be2e3f733` |
| C | `46063224407de1642ceb4b4ba23f5d3eca5ddc1b13fb53aae33ef080ded30e7c` |
| F | `ca91a068cc2c191a1258234113759b433562b3104ef9fb28ff76eeb79f491a7b` |
| GJ | `9c1e7ff72573d8ecd9b32762a67cbdae7ff158322c4669f4efab95c24e18948f` |
| CJ | `8c4a8b7e100223012eb98282f4c7cb1a0ddda521c7e0349a8aae185d1c97e3f7` |
| FJ | `b8a8f2938606be5f69d38cb9b579ebd364fdc329130651d075d23f46f55b8591` |

**Independently recomputed frozen profile digests**

| Profile | SHA-256 |
|---|---|
| coarse_e76_q0.0000 | `e6149aec8995829751d4833590cbc3258db5ffa90c539bd546a1e9dd732e3899` |
| coarse_e76_q0.1806 | `9ddc3ec31fa6e430f1cda367b37bd1b1181421d62e174be1b10733e0e52f911b` |
| coarse_e76_q0.1844 | `a881f4ec7150541d1d16f92e896547b50f1c86e3e19c4e0a7efcb51197a920ab` |
| coarse_e96_q0.1844 | `be017508869206c5c60b77db60d28785ceb5326f4a0c5e06e6d642a8b4b0a9cf` |
| fine_e76_q0.0000 | `2d82c8e13f60d0d6f74120f7d5494fca87dbc9229731f6befe1bc7f8e2b797fd` |
| fine_e76_q0.1844 | `43c424bbd2db1a48fdd6c49b25d5de01acbaaabfce4e081908be02ccf1c3b165` |

All ten frozen prediction references agree with their G1 originals. The saved isolated-lump setup values agree with the referenced profiles across all 17 runs.

Repository HEAD was `74eff5f37d5efd13b80a63c3de858dfbd559b0b5`. All seven audited files were untracked. The digests identify the audited content more precisely than that commit.

### 2.4 Variational potential and EM trace reversal

**Pass by independent derivation.**

For fixed wall field,

\[
U(s)=\frac{s[1-\ln(s+\epsilon)]}{R^2}+Bs
\]

gives

\[
\boxed{
U'(s)=\frac{-\ln(s+\epsilon)+\epsilon/(s+\epsilon)}{R^2}+B.
}
\]

The derivative is finite at \(s=0\). Both the C implementation and energy expression agree at `E:645–649,2151–2154`.

In five dimensions,

\[
T^{\rm EM}_{ab}
=Z\left(F_{ac}F_b{}^c-\frac14G_{ab}F^2\right),
\qquad
T^{\rm EM}=-\frac14ZF^2.
\]

Therefore,

\[
T_{ab}-\frac13G_{ab}T
=Z\left(F_{ac}F_b{}^c-\frac16G_{ab}F^2\right).
\]

The C implementation correctly distinguishes the physical and trace-reversed sources at `E:600–613`.

The saved wrong-trace Cartesian error is `0.0014124816088905796`.

### 2.5 ADM Hamiltonian, momentum, Maxwell Gauss and Lorenz

**Pass by analytical inspection.**

Writing \(\mathcal E_{ab}=G^{\rm Einstein}_{ab}-T_{ab}\), the implemented projections are

\[
\mathcal H=2n^an^b\mathcal E_{ab},
\qquad
\mathcal M_k=-n^a\mathcal E_{ak}.
\]

With the stated extrinsic-curvature convention these give

\[
\mathcal H={}^{(4)}R+K^2-K_{ij}K^{ij}-2\rho,
\]

\[
\mathcal M_i=D_jK^j{}_i-D_iK-S_i.
\]

The conformal factors and signs at `E:835–954` agree with the independent spatial construction in `G:288–334`.

The Maxwell constraint uses the physical normal projection of the Maxwell residual, including the conformal-volume derivative, dielectric derivative, suppressed angular directions and charged current. The Lorenz diagnostic is the stated conformal coordinate gauge residual. See `E:577–585,957–1011`.

The following are maxima independently extracted from the six saved Cartesian test records.

| Diagnostic | Maximum recorded error |
|---|---:|
| Einstein | \(1.6211\times10^{-15}\) |
| Scalar | \(1.15668\times10^{-13}\) |
| Maxwell | \(3.10862\times10^{-15}\) |
| ADM H versus Gauss–Codazzi | \(1.59872\times10^{-14}\) |
| ADM M versus Codazzi | \(5.55112\times10^{-16}\) |
| Maxwell Gauss | \(1.33227\times10^{-15}\) |
| Lorenz | \(5.55112\times10^{-17}\) |
| ADM Noether density | \(2.22045\times10^{-16}\) |

These are verified saved-record maxima. Fresh Cartesian jet execution remains outstanding.

### 2.6 Exact shift-included ADM Noether charge

**Pass by independent derivation and code tracing.**

With \(G_{ab}=\Omega^2\hat g_{ab}\),

\[
\sqrt{-G}=\Omega^5\sqrt{-\hat g},
\qquad
G^{0b}=\Omega^{-2}\hat g^{0b}.
\]

Hence the requested density is

\[
\boxed{
J^0_{\rm ADM}
=2\Omega^3\sqrt{-\hat g}
\sum_b(-\hat g^{0b})
\operatorname{Im}(\chi^*D_b\chi).
}
\]

Equivalently, in physical ADM variables,

\[
J^0_{\rm ADM}
=\frac{2\sqrt{\gamma}}{\alpha}
\operatorname{Im}
\left[\chi^*(D_t-\beta^iD_i)\chi\right].
\]

The C contraction retains every shift component. The suppressed directions enter the determinant with the appropriate multiplicity.

| Implementation | Evidence | Result |
|---|---|---|
| `point()` | `E:618–643` | Correct determinant, conformal power and inverse-metric contraction |
| `diag_full()` | `E:1292–1298` | Separate `X[5+f]` outputs |
| `point1()` | `E:1331–1335,1360–1369` | Correct output ordering |
| Python allocation | `E:1851–1856,1870–1877` | Correct species-dependent size |
| Stationary charge | `E:2011–2018` | Correct zero-shift reduction |
| Lone evolution | `G:1220–1228` | Correct coordinate measure and current |
| 3D density | `E:2561–2573,2587–2590` | Correct \(2\pi\rho\,d\rho\,dx\,dz\) measure |
| Pair moments | `E:2753–2771` | Correct symmetry and full-domain reconstruction |

The reported stationary discrepancy is `2.220446049250313e-16`.

The stored quantity `Q` is the **mean charge per species**. It equals \((Q_0+Q_1)/2\), which I checked across all 1,974 G2 history rows. Electric charge additionally carries the appropriate signed coupling.

The histories contain integrated moments, so independently reconstructing every spatial density and centroid from raw 3D fields is outside what these JSONs permit.

### 2.7 Midpoint EM parity and interpolation

**Pass within the implemented symmetry class.**

The reflection operation exchanges species and applies the correct one-form parity, `E:247–251,313–328`.

Consequently,

\[
F_{tx}(-x)=-s_A F_{tx}(x).
\]

- Like charges give an odd midpoint electric field.
- Opposite charges give an even midpoint electric field.
- The half-domain like-charge null follows exactly from imposed symmetry.
- The full-domain calculation independently measures the null.

The six-point centered interpolation weights reduce by reflection to

\[
\frac{1}{128}(150,-25,3),
\]

matching `E:2504`.

For the shifted run the physical midpoint is \(x=0.37(0.27)=0.0999\). The target is correctly transformed into the uniform stretched coordinate before constructing the six-point Lagrange weights at `E:2705–2717`.

There is no saved opposite-charge full-domain or shifted-domain run. That part of the parity verification is analytical rather than an independently evolved registry comparison.

### 2.8 Level-following observer and nonlinear diffeomorphism

**Pass for the tested midpoint geometry.**

For a spacelike scalar gradient, define the unit normal \(m_a\), project the coordinate directions into its tangent space, and write

\[
D=(u\cdot e)^2-u^2e^2.
\]

The physical observables are

\[
E_{\rm level}
=\frac{R^{(5)}(u,e,u,e)+K_{uu}K_{ee}-K_{ue}^2}{D},
\qquad
F_{\rm em,level}=\frac{F(u,e)}{\sqrt D}.
\]

The conformal conversion and extrinsic-curvature contribution agree with `E:1015–1123`.

The C runtime guards enforce positive normal norm, timelike projected observer, positive plane determinant and future orientation. The root and worldline checks are present at `E:1894–1926,2742–2751`, subject to M4.

The clock follows directly from \(d\theta=0\) at fixed midpoint,

\[
\dot z_s=-\frac{\theta_t}{\theta_z},
\]

\[
\boxed{
\frac{d\tau_{\rm level}}{dt}
=\sqrt{-(G_{tt}+2G_{tz}\dot z_s+G_{zz}\dot z_s^2)}.
}
\]

I independently evaluated the analytic midpoint contractions for the nonlinear transformation in `G:433–540`, using the symmetry-reduced tangent direction.

| Quantity | Independent calculation | Saved transformed value |
|---|---:|---:|
| \(E_{\rm level}\) | 0.10619661608196944 | 0.10619661608196942 |
| \(F_{\rm em,level}\) | −0.003534218909401138 | −0.003534218909401051 |
| \(d\tau/dT\) | 0.9761048990922951 | 0.9761048990922953 |

The mapped point is \(t=0.2618,\ z=-0.1502\). The level velocity transforms consistently.

This establishes a meaningful local nonlinear slicing check on the symmetry axis. General diffeomorphisms moving the spatial observer require a corresponding geometric specification of that observer.

### 2.9 Confined-light energy

**Pass for the energy functional and saved energy accounting.**

The face-flux spatial operator at `G:1002–1007` has the discrete quadratic energy

\[
\mathcal E_h=
\frac h2\sum_iw_i(|V_i|^2+p^2|A_i|^2)
+\frac h2\sum_fw_f
\left|\frac{A_{i+1}-A_i}{h}\right|^2.
\]

Discrete summation by parts cancels the gradient-energy derivative with the kinetic-energy derivative. The semidiscrete system therefore conserves this energy for the stated zero-flux endpoints.

RK4 does not conserve it exactly.

The gradient term is included in initial, final and interior energies at `G:1009–1034`. The constant transverse mode has zero gradient and energy

\[
\mathcal E_0=p^2h\frac{(\sum_iw_if_i)^2}{\sum_iw_i}.
\]

For the requested V2B-ratio packet, \(\ell=0.5,\ p=2\),

| Quantity | Value |
|---|---:|
| L²-only fraction | 0.7023914634101098 |
| Initial gradient / kinetic-potential | 0.2276494699727907 |
| Correct full-energy zero-mode fraction | **0.5721433361802187** |
| Final interior energy fraction | 0.5721117687504778 |
| Initial total energy | 2.0577095455696024 |
| Final total energy | 2.057704937175481 |
| Relative energy drift | \(2.2395746432923858\times10^{-6}\) |

I verified the zero-mode accounting identity and energy drift across all six confined packets. The saved records meet the stated \(10^{-5}\) conservation threshold. Fresh packet evolution remains outstanding.

---

## 3. G1 independent reproduction summary

### 3.1 Predicate reconciliation

| Section | Saved-data predicate evaluation | Fresh solver replay |
|---|---|---|
| G1.1 Cartesian equations and 1PN identities | PASS | Incomplete |
| G1.2 Gauge shootout and Probe-54 | PASS | Incomplete |
| G1.3 Confined EM, packets and light | PASS | Incomplete |
| G1.4 Lumps, stability, slosh and WEP | PASS | Raw-history checks completed with H1 qualification |
| G1.5 Exact-wall companions | PASS | Incomplete |
| G1.6 Frozen predictions | Hashes and reference consistency PASS | RK4 reconstruction outstanding |

G1.6 has no separate Boolean acceptance predicate in `G:2089`.

### 3.2 Raw lone charged 2D histories

I recomputed the reported endpoint and maximum diagnostics directly from the retained histories at `GJ:1891–8476`.

| Quantity | coarse_h16 | fine_h12 |
|---|---:|---:|
| History rows | 197 | 210 |
| Final time | 100.352 | 100.32000000000001 |
| Height drift | −1.39475117e−5 | −7.04853523e−7 |
| Maximum height deviation | 1.85005259e−5 | 9.13979679e−6 |
| Q retention | 0.9915089249164031 | 0.9978818791906326 |
| Flux retention | 0.9960733417774799 | 0.9991179923385244 |
| Relative tide drift | −0.0070121738 | −0.0016045121 |
| C maximum | 1.99982696e−5 | 9.75262849e−6 |
| C end | 3.19079389e−6 | 7.70427382e−7 |
| ADM H end | 1.69766997e−5 | 4.41194352e−6 |
| ADM M end | 9.12758474e−6 | 2.63458009e−6 |
| Gauss end | 3.85539874e−6 | 9.86248030e−7 |
| Lorenz maximum at end | 1.99329224e−4 | 5.03301944e−5 |

Both completed. All reconstructed summary quantities agree with their saved values.

### 3.3 Raw normal-kick histories

Both preparations contain 783 records and terminate at `100.096`.

I independently reconstructed the quadratic detrending using orthogonal polynomial moments on the uniformly sampled windows, followed by the Hann-weighted sine and cosine moments at the reported frequencies. The height and tide amplitudes agree within approximately \(1.4\times10^{-17}\). Each reported peak exceeds its two adjacent frequency samples.

| Preparation | Window | \(\omega\) | Height amplitude | Relative tide at \(\omega\) | Relative tide at \(2\omega\) |
|---|---|---:|---:|---:|---:|
| Symmetric | 10–40 | 1.173 | 0.03004232 | 1.145144e−5 | 5.413642e−4 |
| Symmetric | 40–70 | 1.173 | 0.02743572 | 2.243473e−5 | 2.157952e−4 |
| Symmetric | 70–100 | 1.173 | 0.02503825 | 1.882140e−5 | 7.610440e−5 |
| V2B ratio | 10–40 | 1.066 | 0.03210590 | 0.02394146 | 0.00161971 |
| V2B ratio | 40–70 | 1.066 | 0.02895872 | 0.02153799 | 0.00041423 |
| V2B ratio | 70–100 | 1.065 | 0.02597869 | 0.01937914 | 0.00035832 |

The first-window discrimination predicate passes. The later-window persistence is particularly important given H1.

I did not independently repeat the entire 2,601-frequency optimizer scan.

### 3.4 Per-profile FIN comparison

All six saved FIN arrays match their respective fair-pull rows exactly. I independently recomputed all five maximum transfer differences.

| Comparison | Maximum absolute difference |
|---|---:|
| Neutral coarse versus fine | 0.00213669159601082 |
| Charged coarse versus fine | 0.002120626689352756 |
| Neutral versus charged coarse | 0.00891012650049372 |
| Neutral versus charged fine | 0.008919955998970108 |
| Charged e76 versus e96 | 0.00004152326848561039 |

These differences justify retaining separate tables. I found no hardcoded FIN lookup or unverified substitution among the six profiles.

All recorded source and test Newton residuals are below \(10^{-10}\). The engine checks post-update residuals at `E:2138–2143`. The deliberate off-peak failure bypass is localized to `G:1434–1436`.

The sextic BVP and Newton residual checks are present at `G:1765–1784`.

### 3.5 Charged 1PN analytical identities

The supplied center-of-mass Lagrangian gives, with \(d=2a,\ s=\pm1,\ \lambda=e^2/m^2\),

\[
\ddot a=-\frac{m}{d^2}
\left[
(1-s\lambda)
\left(1-\frac32v^2-(7-s\lambda)\frac md\right)
-(7-s\lambda)v^2
-\frac{2m}{d}(1+\lambda-2s\lambda)
\right].
\]

This agrees algebraically with the point-kernel limit of `E:2403–2416`.

The supplied harmonic RN metric gives

\[
K_g^{\rm RN}=1-(4+\lambda)m/r,\qquad
K_e^{\rm RN}=1-2m/r
\]

through the retained order.

Expanding the supplied midpoint expressions at rest gives

\[
E_1=-\frac{2m}{a^3}+(6+3\lambda)\frac{m^2}{a^4},
\]

\[
\frac{E_{\rm pair}}{2E_1}
=1+\left(-\frac{15}{8}+\frac38s\lambda\right)\frac ma.
\]

The Majumdar–Papapetrou limit correctly gives \(-3/2\).

The midpoint calculation at `G:598–622` inserts the time-derivative contributions explicitly. The symbolic identity verifies their algebraic consequences. It does not independently derive the full moving 5D two-body metric or the velocity-dependent midpoint law.

### 3.6 Gauge shootout and exact Probe-54 companion

Both healthy gauges meet their recorded pencil and live-evolution criteria.

| Diagnostic | Gauge A | Gauge B |
|---|---:|---:|
| Maximum thick-wall rate, \(p=0\) | 0.001092987 | 0.002522598 |
| Maximum thick-wall rate, \(p=0.3\) | 0.001201883 | 0.002485467 |
| Live coarse final ratio | 0.03831041 | 0.03044774 |
| Live fine final ratio | 0.08339314 | 0.06573786 |

Gauge B genuinely includes the shift coupling through `E:512–518,1774–1777` and `C:73`.

The Probe-54 companion reconstructs the named canonical model through continuation at `G:770–793`. The saved finest result is

| Quantity | Value |
|---|---:|
| Lie-source identity maximum error | 2.6645352591003757e−15 |
| Constant trial / \(k_{\rm eff}\) | 3.2069546796817305 |
| Frozen tachyon / \(k_{\rm eff}\) | 6.596136944397149 |
| Live-F minimum at root / h | 3.382689188277665e−5 |
| Anchor minimum at zero / h | 3.350450420516879e−5 |

The independently evaluated predicates pass. A fresh BVP, complex-step and tridiagonal spectral computation remains outstanding.

The reconstructed companion's recorded curvature scales imply \(D/k=-0.47464848766841694\), differing from the pinned live value by approximately \(4.34\times10^{-12}\). This is consistent with numerical reconstruction precision.

### 3.7 EMTail, sextic reversal and self-susceptibility

For the EMTail bound, maximizing \(x^n(1+x)e^{-x}\) gives

\[
x_n=\frac{n+\sqrt{n^2+4n}}2.
\]

I independently evaluated

\[
\min\left(\frac{C_2B}{d^2},\frac{C_4D}{d^4}\right)
\]

from every saved profile's moments at all three resolutions and both quoted distances. All agree.

Finest \(L=20,\ h=0.005\) values include

| Quantity | Value |
|---|---:|
| \(I_\gamma\) | 12.6936885691837 |
| Scalar force bound at 100 | 2.065941282522676e−7 |
| Scalar duality error | 5.273559366969494e−16 |
| Scalar force bound at \(8/k_{\rm eff}\) | 3.0324878407839238e−18 |

The underlying moment integrals and exterior admittance were not freshly solved.

For the sextic pair, I independently checked the force identity

\[
\frac{F_{\rm net}}{G_4M^2/d^2}
=G_{\rm pull}\left[1-\left(\frac{0.004347}{e_{5,\rm crit}}\right)^2\right]
\]

against every saved distance at both resolutions.

| \(d\) | Coarse net | Fine net |
|---:|---:|---:|
| 160 | +34.23900235 | +33.98034369 |
| 200 | +0.18892091 | +0.02183861 |
| 240 | −24.08236942 | −24.18749317 |

The sign reversal is internally consistent at fixed \(e_5\). The precise zero crossing remains resolution-sensitive.

| Self-response | Coarse | Fine |
|---|---:|---:|
| \(\delta\ln H/\lambda\) | 0.3526640283 | 0.3464412513 |
| \(\delta\ln I_\gamma/\lambda\) | 0.3273980593 | 0.3218285433 |
| \(eA_0/\omega\) | 0.002277779 | 0.002276539 |
| EM self-energy / M | 0.000699110 | 0.000699309 |

Both specified two-percent self-response predicates pass. The level-asymmetry response changes appreciably more between resolutions and is outside those predicates.

---

## 4. G2 quantitative reproduction

### 4.1 Coverage

I independently checked the arithmetic and record consistency across **all 1,974 saved G2 snapshots**, including both cumulative clocks, charge sums and losses, endpoint and maximum diagnostics, unscaled forward discrepancies against saved prediction arrays, field growth, force decomposition, invariance comparisons and matched-time interpolation.

The 16 completed records have force fits. `hover_Fgauge` has a null fit, consistently with its termination status.

I inspected the predictor construction at `E:2368–2447` and optimizer at `E:2799–2908`. I did not independently regenerate the cubic splines, RK4 trajectories or least-squares optima. The following fit columns therefore identify the reconciled stored coefficients.

### 4.2 All 14 coarse and 3 fine runs

Positive displacement denotes closing.

| Run | \(f_{\rm pred}\) | \(f_{\rm fit}\) | \(f_{\rm fit,level}\) | \(E_{0,\rm fit}\) | Unscaled worst error | Displacement |
|---|---:|---:|---:|---:|---:|---:|
| neutral | 1.000000 | 0.979134 | 0.979133 | 0.993738 | 2.9816% | +0.848981 |
| hover | −0.002867 | −0.006684 | −0.006685 | 0.993150 | 0.9717% | −0.000121 |
| opposite | 2.002867 | 1.985967 | 1.985910 | 0.995263 | 1.4051% | +1.129820 |
| crit4d | 0.037584 | 0.033255 | 0.033254 | 0.993162 | 1.0046% | +0.031946 |
| near | 0.028897 | 0.026638 | 0.026640 | 0.991972 | 1.3527% | +0.042786 |
| far | −0.023270 | −0.040910 | −0.040912 | 0.992869 | 1.3548% | −0.014167 |
| hover_pad96 | −0.003011 | −0.006678 | −0.006678 | 0.993079 | 0.9713% | +0.000050 |
| hover_altgauge | −0.002867 | −0.006674 | −0.006675 | 0.993211 | 0.9647% | +0.000153 |
| opposite_altgauge | 2.002867 | 1.985916 | 1.985917 | 0.995326 | 1.4032% | +1.130132 |
| hover_fullx | −0.002867 | −0.022383 | −0.022384 | 0.994069 | 0.7800% | −0.000011 |
| hover_shift | −0.002867 | −0.022388 | −0.022389 | 0.994051 | 0.7818% | −0.000011 |
| hover_Fgauge | — | — | — | — | — | Failed as designed |
| hover_emtrace4d | −0.002867 | −0.025581 | −0.025582 | 0.989336 | 1.2723% | +0.000032 |
| hover_frozen | −0.002867 | −0.000196 | −0.000196 | 1.002899 | 0.3139% | +0.003228 |
| neutral_fine | 1.000000 | 0.990037 | 0.990048 | 0.996820 | 1.4670% | +0.855764 |
| hover_fine | −0.002295 | −0.001628 | −0.001628 | 0.996403 | 0.4381% | −0.000267 |
| opposite_fine | 2.002295 | 2.001224 | 2.001247 | 0.998157 | 0.2345% | +1.131250 |

The fixed-charge sign reversal is present in the raw centroid histories at \(q=0.1844\). The pure-4D comparison at \(q=0.1806\) closes.

The near-zero hover centroid displacement changes sign under the padding and gauge comparisons. Exact equilibrium is unresolved.

The far fitted force differs substantially from its small predicted net coefficient in relative terms. Its sign and the forward tide discrepancy still satisfy the specified predicates.

### 4.3 Forward 1PN versus 0PN predictions

For a fair comparison I also evaluated both **unscaled** discrepancies directly from the saved prediction arrays, using the same \(\tau_{\rm level}\geq8\) mask.

| Fine run | 0PN maximum relative error | 1PN maximum relative error |
|---|---:|---:|
| Neutral | 5.51772% | 1.46704% |
| Hover | 1.19692% | 0.43810% |
| Opposite | 7.51911% | 0.23445% |

This comparison avoids the fitted normalization used by the stored `worst_rel_vs_0pn` statistic.

The recorded forward 1PN predictions outperform the recorded 0PN predictions for all three fine preparations.

### 4.4 Separated gravity and electricity

I independently recomputed the half-sum and half-difference of the like- and opposite-charge fitted forces.

| Preparation | Gravity | Electric |
|---|---:|---:|
| Coarse predicted | 1.00000000 | 1.00286718 |
| Coarse Gauge A bulk | 0.98964165 | 0.99632574 |
| Coarse Gauge A level | 0.98961290 | 0.99629748 |
| Coarse Gauge B level | 0.98962110 | 0.99629577 |
| Fine predicted | 1.00000000 | 1.00229541 |
| Fine Gauge A bulk | 0.99979818 | 1.00142607 |
| Fine Gauge A level | 0.99980981 | 1.00143741 |

The gauge-dependent differences in the separated level coefficients are approximately \(8.19\times10^{-6}\) for gravity and \(1.71\times10^{-6}\) for electricity.

This decomposition measures the charge-sign-even and charge-sign-odd fitted response. Its interpretation as pure sector forces depends on the model and retained perturbative order.

### 4.5 Opposite-charge field growth

Recomputed directly from the last six observations and the first observation satisfying the fitting mask.

| Run | Bulk growth | Level growth | Predicted growth |
|---|---:|---:|---:|
| Coarse A | 1.920255331 | 1.920255393 | 1.942881700 |
| Coarse B | 1.920302096 | 1.920302139 | 1.942891859 |
| Fine A | 1.932578081 | 1.932578179 | 1.938196444 |

All requested field-growth tolerances pass.

### 4.6 Common proper-time gauge invariance

I independently interpolated the two histories onto the common \(\tau_{\rm level}\) interval, using a separate scalar interpolation implementation.

| Diagnostic | Hover | Opposite |
|---|---:|---:|
| Common proper-time end | 69.42276072 | 55.66674202 |
| Maximum relative level-tide difference | 4.490897e−4 | 4.511273e−4 |
| Maximum absolute level-field difference | 0 | 1.682012e−6 |
| Maximum relative level-field difference | Both zero | 2.145817e−5 |
| Maximum coordinate \(z_s\) difference | 4.427364e−4 | 4.950978e−4 |
| Absolute level-fit difference | 9.903710e−6 | 6.485238e−6 |

The saved comparison agrees with my interpolation to floating-point precision.

Both physical observables are stable under the tested gauge change. The coordinate location of the level surface changes detectably.

### 4.7 Padding, reflection and lattice registry

The following maxima were independently recomputed from the paired history entries.

| Diagnostic | e76/e96 | Half/full x | Full/shifted x |
|---|---:|---:|---:|
| Common observations | 138 | 50 | 50 |
| Maximum time mismatch | 0 | 0 | 0 |
| Relative \(E_{\rm bulk}\) | 3.733976e−4 | 3.917089e−11 | 2.268676e−5 |
| Relative \(E_{\rm level}\) | 3.733169e−4 | 3.906053e−11 | 2.268892e−5 |
| Absolute \(F_{\rm em}\) | 0 | 7.897566e−16 | 1.358888e−6 |
| Absolute \(F_{\rm em,level}\) | 0 | 7.907055e−16 | 1.358875e−6 |
| Relative \(Q\) | 8.172742e−7 | 1.332268e−15 | 7.663219e−7 |
| Relative \(Q_0\) | 8.172742e−7 | 4.884981e−15 | 3.577537e−5 |
| Relative \(Q_1\) | 8.172742e−7 | 6.661338e−15 | 3.424027e−5 |
| Absolute \(X_{\rm rel}\) | 1.714829e−4 | 1.465494e−14 | 4.031807e−8 |

The centered like-charge maximum measured level-field magnitude is `7.907054680201262e-16`. The shifted maximum is `1.3588745613869164e-06`.

The reflection and registry checks cover hover through \(t=25.088\). Padding covers hover through \(t=70.144\).

### 4.8 Causal-face inequalities

I independently reconstructed all 51 face positions from the stored cell counts, spacings and stretching lengths.

| Grid | \(z_f\) | \(r_f\) | \(x_f\) | Largest applicable \(t_{\rm end}\) |
|---|---:|---:|---:|---:|
| Coarse e76 | 75.175328 | 74.976954 | 75.167922 | 70.144 |
| Coarse far | 95.573018 | 98.262657 | 98.583322 | 90.112 |
| Coarse padded | 95.573018 | 98.262657 | 95.300715 | 70.144 |
| Fine e76 | 75.175328 | 74.976954 | 75.167922 | 70.08 |

All records satisfy

\[
z_f>t_{\rm end},\qquad r_f>t_{\rm end},\qquad
x_f>t_{\rm end}+a_0.
\]

The shifted case also passes after adding \(|x_{\rm shift}|\) to the required x extent.

### 4.9 MUST-FAIL controls

| Control | Independent record check | Outcome |
|---|---|---|
| `hover_Fgauge` | Last valid time 68.608, final C RMS 0.003065329933657529, null fit | Expected failure captured |
| `hover_emtrace4d` | Matched-time ADM H degradation 4.93442859×, C degradation 12.39541156× | PASS |
| `hover_frozen` | Exactly one distinct bulk tide and one distinct level tide over the entire history | PASS |

The exact recorded failure at `CJ:38057–38058` is:

> Level-surface root finder encountered vanishing/non-finite derivative

This is consistent with the runtime check at `E:1912–1913`.

### 4.10 Matched-time 4:3 refinement

All three spatial spacings have the requested coarse-to-fine ratio \(4/3\).

The actual terminal timestamps are \(70.144\) versus \(70.08\) for neutral and hover, and \(56.32\) versus \(56.160000000000004\) for opposite.

I independently reconstructed the interpolated GH values.

| Run | Target \(t\) | Coarse C | Fine C | Fine/coarse |
|---|---:|---:|---:|---:|
| Neutral | 70 | 2.00775678e−6 | 5.03297723e−7 | 0.25067664 |
| Hover | 70 | 1.98656775e−6 | 5.01672675e−7 | 0.25253238 |
| Opposite | 56 | 2.01532365e−6 | 5.20826414e−7 | 0.25843314 |

**Endpoint and peak refinement ratios**

| Fine/coarse diagnostic | Neutral | Hover | Opposite |
|---|---:|---:|---:|
| GH C maximum | 0.352395 | 0.352714 | 0.352596 |
| GH C at 30 | 0.250040 | 0.250944 | 0.251857 |
| GH C matched | 0.250677 | 0.252532 | 0.258433 |
| GH C terminal | 0.250811 | 0.252681 | 0.259341 |
| ADM H terminal | 0.513863 | 0.499399 | 0.499156 |
| ADM H conformal terminal | 0.294510 | 0.298390 | 0.305430 |
| ADM M terminal | 0.422601 | 0.418709 | 0.438874 |
| Maxwell Gauss terminal | N/A | 0.264618 | 0.329758 |
| Lorenz terminal | N/A | 0.257386 | 0.260434 |
| \(Q_0\) loss | 0.238736 | 0.244991 | 0.242753 |
| \(Q_1\) loss | 0.238736 | 0.244991 | 0.242753 |

I additionally interpolated the other constraints and species losses to the same target times. This checks whether endpoint offsets materially affect the conclusion.

| Matched-time fine/coarse diagnostic | Neutral | Hover | Opposite |
|---|---:|---:|---:|
| ADM H | 0.518057 | 0.502699 | 0.490234 |
| ADM H conformal | 0.294493 | 0.298189 | 0.303377 |
| ADM M | 0.424266 | 0.419233 | 0.427129 |
| Gauss | N/A | 0.264798 | 0.329429 |
| Lorenz | N/A | 0.257455 | 0.260136 |
| \(Q_0\) loss | 0.238960 | 0.245226 | 0.243416 |
| \(Q_1\) loss | 0.238960 | 0.245226 | 0.243416 |

The improvement survives matched-time comparison.

**Absolute terminal species-charge losses**

| Run | Coarse | Fine |
|---|---:|---:|
| Neutral | 0.005316952034818634 | 0.0012693474655005588 |
| Hover | 0.006302932188183674 | 0.0015441645473306398 |
| Opposite | 0.0048257994807334725 | 0.0011714760164974747 |

The two species have identical reported loss ratios in the half-domain runs for the reason described in L2.

The early G2 physical ADM H transient also improves. For hover its maximum decreases from `0.021181146224045818` to `0.010610120009932323`.

### 4.11 Predicate totals

| Predicate group | Independently evaluated |
|---|---:|
| Coarse provenance, completion and causality | 3/3 |
| Coarse force, reversal and field growth | 9/9 |
| Coarse midpoint null and invariance | 5/5 |
| Coarse MUST-FAIL controls | 3/3 |
| **Coarse total** | **20/20** |
| Fine provenance, completion and causality | 3/3 |
| Fine force, forward prediction and midpoint field | 7/7 |
| Fine charge, GH, ADM and Maxwell convergence | 6/6 |
| Fine opposite field growth | 1/1 |
| **Fine total** | **17/17** |

These totals establish agreement with the acceptance logic using the audited records, including the stored fit results. They do not substitute for the outstanding independent optimizer replay.

---

## 5. Honest scope statement

### Permanent Gate 1 — Bare-parameter consistency

**SCOPED PASS.**

The live charged-pair comparisons use consistent bare parameters within the stated surrogate model. The fixed-charge near/hover/far reversal uses \(q=0.1844\), with domain-specific isolated preparations and separately calculated FIN tables. No hidden pair-by-pair force retuning was identified.

The scope is limited by the weak-backreaction FIN test-body construction, the zero-floor reference normalization, the analytic 4D predictor inputs and the distinct exact-wall companion matter model.

### Permanent Gate 2 — Coordinate, slicing, gauge, topology and lattice-registry invariance

**SCOPED PASS.**

The recorded results support the tested level-observer construction, nonlinear midpoint slicing check, two healthy gauges for hover and opposite, hover padding, hover reflection and shifted-registry comparisons.

The artifacts do not establish arbitrary-coordinate invariance of the centroids or bulk tide, independently evolved full-domain opposite-charge invariance, general topology independence, or continuum-limit invariance.

### Exact scope statement

> S27N establishes a finite-resolution numerical benchmark for two-sided asymmetric warped-slab gravity, dielectric-confined Maxwell electromagnetism and warp-peak-bound logarithmic charged scalar excitations. Within the tested parameter family, the saved live evolutions exhibit charge-dependent attraction, near-cancellation and repulsion at fixed bare charge, with separately resolved charge-sign-even and charge-sign-odd responses, consistent level-following observables across two healthy gauges, and improved constraint and charge retention under 4:3 refinement. The exact Probe-54 V2B_ZeroEps_AsymLocked companion calculations provide separate evidence for the gauge mechanism, electromagnetic tail bounds, weak-source sextic-pair force reversal and linear self-susceptibility on that wall.
>
> The artifacts leave open a live three-dimensional charged-pair evolution on the exact Probe-54 Jordan-frame V2B wall, a first-principles five-dimensional derivation of the charged harmonic 1PN two-body and midpoint-tide laws, a continuum-order demonstration, infinite-line photon normalization at nonzero dielectric floor, a constraint-controlled normal-kick radiation measurement, and a universal cross-sector free-fall result including chiral matter. The independent audit additionally leaves outstanding fresh guarded execution of the Cartesian CAS checks, confined-light evolution, Probe-54 companion solvers, complete predictor reconstruction and least-squares refits.

The blocked verdict applies to completion of the requested independent verification. The recorded G1 and G2 acceptance arithmetic passes.

## VERDICT: BLOCKED
## COUNTS: CRITICAL: 0 | HIGH: 1 | MEDIUM: 4 | LOW: 2
## PERMANENT GATE 1 (Bare-Parameter Consistency): SCOPED PASS
## PERMANENT GATE 2 (Coordinate, Slicing, Gauge, Topology, & Lattice-Registry Invariance): SCOPED PASS