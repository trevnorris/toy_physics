# Linear rim energy and pair binding: standalone addendum

**27 November 2026. Working results based on `dc574d4f`, checkpointed at the user’s request; review pending.** This extends the [gliding/virial pair test](gliding_virial_0pn.md) with a common linear lattice-opening energy. No production state was loaded or changed. R4 remains paused at accepted outer step 10; neither isolated nor paired states sampled R3.

**Finding:** a linear rim can restore the *leading* binding-source match for equal and unequal mouths. The original equal-speed mass formula requires **`S_len/a=1/2`**, while the acoustic flow-mass coefficient requires **`S_len/a=(sqrt(19)−1)/6`**. These are **matched conditions, not predictions of microscopic lattice physics**. A nonzero second-order discrepancy remains in both cases.

## Preparation and definitions

The same 45-digit, alternating-image exterior capacitance determines intake at fixed `Δφ`. We minimize

\[
E_{\rm pair}=\tfrac12\Delta\phi D_{\rm pair}
+S_{\rm len}(R_1+R_2)+B_1/R_1+B_2/R_2,
\qquad B_i=(a+S_{\rm len})R_{i,0}^2,
\quad a=2\pi\rho_3\Delta\phi^2.
\]

Both coordinates are solved independently, including for equal mouths. All `B_i` remain at their isolated values. The original positive-flow-energy mechanical functional and its reservoir qualifications are retained; the separate flow Legendre expression is also saved. Nothing converts substrate time `t` into operational clock time `τ`.

To keep the two mass laws and speeds explicit, define

\[
\sigma=S_{\rm len}/a,\qquad h=(1+\sigma)^{-1},\qquad
m=\frac{\alpha}{c_s^2}+\frac{1+\sigma}{c_\gamma^2}+\frac{\sigma}{c_w^2},
\qquad \mu=c^2m,
\]

where `α=1` is the original mass ansatz and `α=2/3` is the measured acoustic field coefficient. The reference speed `c` in the requested binding comparison remains explicit. Isolated mouths have

\[
M_i=a m R_{i,0},\qquad
\frac{D_i}{M_i}=\frac{2}{\Delta\phi m},\qquad
G_{\rm eff}=\frac{1}{\pi\rho_3\Delta\phi^2m^2},\qquad
\frac{2G_{\rm eff}M_i}{c^2R_{i,0}}=\frac4\mu.
\]

`C/D=1` is the supplied full-recoil law from the preceding benchmark. It makes `C/M` equal to `D/M` in this preparation; the three quantities have not been identified as a general material identity.

The numerical scan uses `ρ₃=1`, `Δφ=0.02`, and explicitly `c_s=c_γ=c_w=c=1`. Equal mouths scan all five requested rim ratios and six separations, held and relaxed. Unequal isolated radii `(1,4)` and `(1,10)` use `σ=0,1/2,1` and all five requested separations relative to their initial radius sum. Both mass coefficients are evaluated for every geometry. Their masses do not enter the static functional, so changing `α` does not change the relaxed radii.

## Equal-mouth expansion through fourth order

Let `x=R₀/d`, `F_D=ΔD_pair/(2D₁)` and `F_E=U_bind/(2M₁c²)`. The table gives the coefficient of each power; all three series have remainder `O(x⁵)`.

| Power | `(R_*(d)−R₀)/R₀` | `F_D` | `μ F_E` |
|---|---|---|---|
| `x` | `h` | `h−1` | `−1` |
| `x²` | `(5h²−3h)/2` | `(5h²−7h+2)/2` | `1−h` |
| `x³` | `8h³−9h²+2h` | `8h³−15h²+8h−1` | `−2h²+3h−1` |
| `x⁴` | `(231h⁴−378h³+175h²−40h)/8` | `(231h⁴−546h³+427h²−140h+16)/8` | `(−21h³+42h²−25h+8)/4` |

The Newtonian comparison is exactly `−x/μ` using isolated masses. Thus matching the leading intake and binding fractions requires

\[
\boxed{\mu\frac{\sigma}{1+\sigma}=1}
\quad\Longleftrightarrow\quad
\boxed{c^2\sigma\left[\frac\alpha{c_s^2}+\frac{1+\sigma}{c_\gamma^2}
+\frac\sigma{c_w^2}\right]=1+\sigma}.
\]

Set `A=c²(c_γ⁻²+c_w⁻²)` and `B=c²(αc_s⁻²+c_γ⁻²)−1`. The positive matched rim ratio is

\[
\sigma_{\rm match}=\frac{-B+\sqrt{B^2+4A}}{2A}.
\]

At this condition the residual is

\[
F_D-F_E=
\frac32h(h-1)x^2
+2h(h-1)(3h-2)x^3
+\frac{h(189h^3-420h^2+293h-74)}8x^4+O(x^5).
\]

For any finite positive matched `σ`, `0<h<1`: the second-order coefficient is nonzero. Leading tuning alone therefore does not repair the full binding-source relation.

For `α=1` and equal speeds, `σ=1/2`, `h=2/3`, `μ=3`, giving

\[
\begin{aligned}
(R_*-R_0)/R_0&=\tfrac23x+\tfrac19x^2-\tfrac8{27}x^3-\tfrac{103}{54}x^4+O(x^5),\\
F_D&=-\tfrac13x-\tfrac29x^2+\tfrac1{27}x^3-\tfrac{25}{54}x^4+O(x^5),\\
F_E&=-\tfrac13x+\tfrac19x^2+\tfrac1{27}x^3+\tfrac{17}{54}x^4+O(x^5),\\
F_D-F_E&=-\tfrac13x^2-\tfrac79x^4+O(x^5).
\end{aligned}
\]

At `d=160 R₀`, the relaxed radius is `1.0041709316504803 R₀`, the intake fraction is `−0.002092005554234654`, and the binding fraction is `−0.002078983528957449`; their difference is `−1.302202527720512e−5`. The Newtonian comparison is `−0.0020833333333333333`. Held-radius controls do not acquire this match: their unchanged rim/internal energies give `F_D=μ F_E` exactly in this model.

## Unequal mouths: no retuning at leading order

Write `p=R₁₀`, `q=R₂₀`. Independent minimization gives

\[
R_1=p+\frac{hpq}{d}
+\frac{hpq[2(h-1)p+(3h-1)q]}{2d^2}+O(d^{-3}),
\]

with `R₂` obtained by exchanging `p,q`. In particular, both absolute leading shifts are equal, but their fractional shifts differ. The intake and binding fractions are

\[
\begin{aligned}
F_D&=\frac{2pq(h-1)}{(p+q)d}
+\frac{pq(5h^2-7h+2)}{2d^2}+O(d^{-3}),\\
F_E&=-\frac{2pq}{\mu(p+q)d}
+\frac{pq(1-h)}{\mu d^2}+O(d^{-3}).
\end{aligned}
\]

The first term of `F_E` equals `−G_eff M₁M₂/[(M₁+M₂)c²d]`. The same matched condition works for arbitrary positive `p,q`, with no mass-ratio retuning. The residual is

\[
F_D-F_E=\frac32h(h-1)\frac{pq}{d^2}+O(d^{-3}).
\]

For the equal-speed `α=1` match this is **`−pq/(3d²)`**. Numerically, the normalized residual `d²(F_D−F_E)/(pq)` is:

| Initial radii | Separation | Normalized residual |
|---|---:|---:|
| `(1,1)` | 160 | −0.3333638470964511 |
| `(1,4)` | 800 | −0.33383974580314796 |
| `(1,10)` | 1760 | −0.33426848831910483 |

These finite-separation values approach the symbolic `−1/3` limit. The unequal-radius remainders are only specified through `O(d⁻³)`; the equal-pair cubic cancellation has not been imposed on them.

## Acoustic coefficient and gravitational normalization

With equal speeds but `α=2/3`, the leading match shifts to

\[
\sigma=\frac{\sqrt{19}-1}{6}
=0.559816490590112258706163663976602609856167321,
\quad \mu=\frac{4+\sqrt{19}}3.
\]

The general expansion above applies with this `h` and `μ`. Its second-order residual coefficient is `(117−27sqrt(19))/2`, still negative. Retaining the old `σ=1/2` instead leaves an unmatched **`+x/24`** leading residual under the acoustic mass formula.

For the stated numerical units, the derived matched normalizations are:

| Flow-mass coefficient | Matched `σ` | `G_eff` (rounded) | Compactness (rounded) |
|---|---|---:|---:|
| 1 | `1/2` | 88.419412828831 | 1.333333333333 |
| 2/3 | `(sqrt(19)−1)/6` | 102.502508980140 | 1.435595774163 |

The second `G_eff` is `1.15927606507150423893729716210767254213571738` times the first, at their respective matched rims. `G_eff M₁M₂=D₁D₂/(4πρ₃)` remains unchanged for fixed isolated intakes; the mass normalization and the binding-*mass fraction* change. The compactness values are diagnostic ratios, not derived horizons.

The matched criterion compares intake with the requested `U_bind/c²`. For unequal speeds or `α=2/3`, this is not automatically the change of the speed-weighted mass ansatz applied to the composite. That separate quantity is saved as `mass_weighted_change`. No additional energy–inertia equivalence has been assumed.

## Numerical scope, artifacts and disposition

There are 60 relaxed geometries and corresponding held controls, each evaluated with both mass coefficients. Both true two-radius Hessian eigenvalues are positive at every relaxed sample; the minimum is `0.0004856049240186783`. Maximum radial gradient magnitude is `4.000906829089799e−50`. Equal-mouth symmetric/antisymmetric directions are eigenmodes. For unequal mouths they generally mix, so the script records their directional stiffnesses, mixing, and the actual eigenvalues separately. This establishes local radial minima only, not general shape stability.

Ninety image reflections per seed give a largest terminal image magnitude of `5.832378315647524e−76`. The independent equal-sphere series differs by at most `8.758115402030107e−46`. Raw high-precision quantities are emitted before geometry/finite-arithmetic checks. No desired match, sign, Hessian positivity, or expansion coefficient is a pass/fail assertion.

![Leading tuning and surviving second-order residual](figures/rim_pair_binding_0pn.png)

[Experiment and symbolic derivation](../tools/rim_pair_binding_0pn.py) · [Explicit input configuration](../tools/rim_pair_binding_0pn_config.json) · [Reduction/plot script](../tools/rim_pair_binding_summary.py) · [Manifest with commands, source hashes, raw results and outcomes](../../../research/pde_ledger_v3/_measurements/rim_pair_binding_0pn.json).

Both workloads used `scripts/s11c_guarded_run.py`, 2 GiB memory caps, zero swap and no time limit. Both scripts require explicit `--input`/`--output`; no scratch paths are embedded. The experiment reuses the pinned capacitance functions from `virial_sink_0pn.py`; its symbolic image expansion is separately constructed. Existing calculations and production states were preserved.

**Disposition:** retain the rim term as a concrete way to change the leading binding-source relation. Its required coefficient still needs independent lattice physics, and the next-order mismatch remains. This does not establish universal free fall for the full throat model. The requested follow-up is complete. The user subsequently authorized this checkpoint; review remains pending and no further run is initiated.
