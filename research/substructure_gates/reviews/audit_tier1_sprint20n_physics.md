VERDICT: ISSUES FOUND

**Scope.** Blind, physics-only Round 1 audit of S20N, its saved JSON, and the S16N–S19N operator conventions at `069a25e12`. I checked the derivations, implementation and numerical consistency of the saved results without rerunning the production calculation. Both S20N files are untracked. No files were modified.

## Major findings

### M1. The curved star does not establish the static TD Fan limit

`S20N:482–540, 1095–1101`

The two instantaneous-action Schur complements are credible. At \(\epsilon=0.002\), the saved results give

| \(\kappa\) | \(Z_{00}/\epsilon^2\) | Hard \(n_-\) | Minimum hard \(|\lambda|\) |
|---|---:|---:|---:|
| \(+0.5\) | 4.106196839 | 1 | 0.041285610 |
| \(-0.5\) | −5.698123737 | 26 | 0.101858238 |

The sign flip and five negative lifted eigenvalues are convincing **for the clamped instantaneous star**.

However, \(-0.5F\) is the flat TD symbol at zero transport-frame frequency. Local Cartesian static gives \((0.5-\cos\phi)F\). Moreover, varying 62 central spokes with frozen exterior does not impose a time-independent perturbation across successive layers. The curved TD Hessian and its interlayer contributions were never constructed.

The saved `curved_62x62_weyl_star_static_limit` interpretation therefore overstates the calculation.

### M2. The universal Cherenkov threshold is unsupported

`S20N:543–575, 803–829, 1098`

| Sample | Local minimum \(\omega/|k|\) |
|---|---:|
| \(4^4\) | 0.07282217272075872 |
| \(5^4\) | 0.08876810657193297 |
| Random 128 | 0.08690900579283882 |

The advertised \(0.0869c\) already exceeds another saved minimum. The Cartesian \(0.08826831454764245c\) excludes the \(4^4\) comparison.

Additionally, the minimization includes every branch without identifying optical polarization. Skew reciprocal-lattice representatives affect \(|k|\), and actual emission requires directional phase matching and source overlap. The Cartesian scan also discards imaginary eigenvalues and clips out-of-band roots before computing frequencies.

The Drift pole itself is credible at \(\alpha=0.6971912606247693\), with residual \(1.2509013452267383\times10^{-14}\). Its projected drift speed is \(1/\sqrt{12}\), giving comoving frequency approximately \(0.774385\). This supports an optical-frequency crossing interpretation, but does not establish a universal radiation threshold.

### M3. Floquet instability is supported, but the claimed collision location is inconsistent

`S20N:950–1000`

The mirror transfer matrix is algebraically consistent with the alternating recurrence. The saved instability is persuasive.

However, writing \(Z=r e^{2i\theta}\),

\[
s=\sqrt Z+1/\sqrt Z,\qquad
|\Im s|=(\sqrt r-1/\sqrt r)|\sin\theta|.
\]

The saved maximum growth \(r=1.005449876900686\) and maximum \(|\Im s|=0.004890349193521512\) imply a folded frequency **at most approximately \(0.79143\)** for the fastest-growing multiplier, well below the claimed Nyquist collision frequency \(1.11072\).

No branch continuation or Krein-sign computation establishes the proposed mechanism or bubble width. Retain the instability discovery and withdraw the specific collision interpretation pending verification.

## Minor findings

- **Pole and Null, lines 292–480.** The Lorentzian Jacobian, three-lag reduction, inertia and unreduced backsolves are consistent. `P_herm_err` is tautological after `sym()`. The independent complex-step check omits the distinct \(-1566.3810426868579\) root. Two off-root singular values fall below the advertised \(0.002\), and the diagonal maximum `sv6` exceeds the advertised \(3\times10^{-13}\).
- **Real time and Transport.** The \(495241483876.2378\) blowup agrees with \(z_*^5\). TD energy drift is \(1.1569545493368358\times10^{-15}\), but the second initial datum differs between evolutions. TD maximum norm is 1.1619462685870316. All 1,007 sampled comoving energy tests pass. The advertised timelike 26-dimensional inertia comparison is absent.
- **EH and residues, lines 689–784.** The transverse projector, Schur complement and \(\gamma_5\) indexing are correct for Cartesian static response. EH halving ratios are approximately 4.00030 and 4.00026. Comoving static response remains untested. All 20 reported slopes and energies are positive and satisfy \(E=\sin(\omega\Delta t)\,\partial_\omega H/\Delta t\) to relative error below \(3\times10^{-12}\).
- **Bent flat, lines 786–801.** Vanishing one-sided defects imply vanishing difference-square action and first variation on the tested flat embedding. The calculation supports this construction, without proving arbitrary nonlinear flat-embedding invariance.
- **Mirror, lines 866–931.** The odd temporal sign, alternating phases and ten gauge columns are consistent. The measured \(0.03364185604416627\) physical gap establishes removal of the identified pole. Slab equality is measured at one momentum only.
- **Force and Gate 4.** The doubled-momentum factors and Euclidean S19N response conventions are consistent. C1–C3 are meaningful physical contrasts, subject to the qualifications above. C4 measures a genuine nonzero force, but its cosine-component suppression does **not** independently test cancellation between quadrature sources. That advertised control is incomplete.

**Disposition.** Retain the runaway rejection, sampled TD stability, static EH recovery, positive residue signs, instantaneous-star sign flip and mirror instability. Revise the three major interpretations before clearance.