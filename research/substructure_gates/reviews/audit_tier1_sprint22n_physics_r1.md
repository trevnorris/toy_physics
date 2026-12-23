# S22N — Independent blind physics audit

**Findings: 0 CRITICAL, 3 HIGH, 4 MEDIUM, 3 LOW.**

The fixed-pitch cubic Noether obstruction in G1 is convincing. The numerical S3 decomposition in G2 is sound, but its physical interpretation exceeds what the observables establish. G3 has a substantive distinction between the contraction actually evaluated and the claimed stationary blocked vertex. G4 is mathematically sound with minor normalization qualifications.

I inspected exclusively the three authorized files. This is an independent mathematical audit of the implementation and saved numerical measurements, without executing the imported dependency chain.

Line references below use **S22N**, **JSON**, and **S21N** for the respective files.

## G1 — Cubic Noether obstruction and support

### Verified

- **Bloch halo** — S22N:131–168, S21N:345–418. The five-cell centered halo accommodates the spatial support of the simplex and fan interactions. Selecting the central gradient row and applying the conjugate upper-slice temporal phase correctly assembles the infinite-lattice symbol.
- **Bilinear derivative** — S22N:199–231. The complex-step Hessian derivative, complex bilinear extension and Richardson coefficients are correct. The equal-wave source is \(C(v,v)\), with the factor \(1/2\) entering the second-order Taylor coefficient. The independent scalar extraction at lines 233–244 correctly compensates for the three permutations of the repeated leg.
- **Gauge obstruction** — S22N:368–407, 447–479. Projection onto the orthonormalized displacement space at the summed momentum is correct. The scalar-action agreement, flat displacement control and gauge-addition test support the nonzero result (JSON:100–125).
- **Clock exclusion** — S21N:495–505, S22N:378–384, 463–479. For a universal smooth symmetric function of the three normalized clock lengths with background value one, its first derivative has one real independent coefficient. Since the fan action begins quadratically in the defects, only this derivative enters the cubic correction. The real least-squares minimization is correct. The joint fractional floor is `0.38674469402277745` (JSON:173–176).
- **Support** — S22N:261–352, S21N:1177–1208, 1232–1235. The contact matrix has the correct factor two, reciprocal temporal phases and Lorentzian signature. The TT and cross load cancellations, trace control and projected second-order \(C_{15}\) reaction are consistent. The latter correctly includes the Taylor factor \(1/2\).

### MEDIUM G1.1 — The branch-4 “plus” polarization label is misleading

**S22N:170–188, 360–366, 447–453. S21N:445–451.**

The prescribed plus and cross tensors lie in the traceless symmetric tensors of the two-dimensional plane perpendicular to both propagation and drift. Under transverse S3 permutations these form a doublet.

A genuinely nondegenerate branch-4 eigenmode cannot belong to that doublet. Its projection against the prescribed plus template therefore vanishes in exact symmetry, activating the fallback at lines 185–186.

The resulting mode can still have excellent continuum TT overlap, as the saved measurements demonstrate. However, the calculation does not establish the advertised plus polarization. The mixed-wave labels should identify the actual eigenbranches and their S3 representations. Record the template projection before fallback.

### LOW G1.2 — The infrared conclusion requires a numerical qualification

**S22N:21–24, 508–513, 546–551. JSON:16–18, 85–87.**

The four periods provide strong evidence for \(q^4\) scaling of the **orthonormal-gauge-projected** obstruction. They do not prove its asymptotic coefficient or an exact continuum scaling theorem. The unnormalized displacement generator itself scales with \(q\).

The fixed-pitch exclusion is justified. The statement that this obstruction alone leaves a continuum limit open is also justified.

### LOW G1.3 — The deficit check samples one gauge direction

**S22N:429–430, 481–494. JSON:123–124.**

The assembled spatial phase is correct. The numerical test applies the deficit Jacobian to the particular normalized projected source \(T_{16}\), rather than all five gauge columns. The analytic flat-deficit argument supports the broader conclusion for cubic products of linearized gauge-invariant deficits. The numerical verification should be described at its actual scope.

## G2 — Kasner vacuum and tidal decomposition

### Verified

The Kasner seed has the appropriate three expanding and one contracting spatial exponents, \(p=(1/2,1/2,1/2,-1/2)\), satisfying both Kasner identities. The orbit reduction, shared-slice assembly, clock condition and unrestricted interior residual check are consistent (S22N:560–634).

The replicated residuals are below \(8\times10^{-14}\) for all four preparations (JSON:314, 499, 644, 829). The six permutation matrices, alternating signs, singlet projector and odd-doublet projector are correct (S22N:711–730). The saved curved-Hessian commutation errors support the decomposition.

### HIGH G2.1 — S3 symmetry does not separate all physical TT modes from the singlet

**S22N:42–55, 752–767, 927–934. JSON:982.**

In four spatial dimensions, the three-dimensional transverse vector representation decomposes under S3 as

\[
V_\perp=\mathbf1\oplus\mathbf2.
\]

Consequently, the five continuum graviton polarizations transform as

\[
\operatorname{Sym}^2_0(V_\perp)
=\mathbf1\oplus\mathbf2\oplus\mathbf2.
\]

**One physical TT polarization is an S3 singlet.** For example, in an adapted orthonormal transverse frame, \(\mathrm{diag}(2,-1,-1)\) is traceless and invariant under the permutation group when its distinguished direction is the invariant axis.

The observed blowup is convincingly localized to the singlet representation. Its identification entirely with clock/lapse/scalar contamination is unsupported. A physical singlet shear component remains possible.

This invalidates the general physical TT exclusion.

### HIGH G2.2 — The claimed exact gauge invariance of all tidal observables is unsupported

**S22N:732–750, 795–809, 927–934. S21N:1191–1200.**

For perturbations depending on time and the longitudinal coordinate, a transverse metric component transforms at first order as

\[
\delta_\xi g_{AB}=\xi^0\dot{\bar g}_{AB},
\qquad A,B=2,3,4.
\]

S3 symmetry gives equal diagonal background derivatives. Hence the difference \(\delta g_{22}-\delta g_{33}\) is invariant under all five continuum displacement components in this Fourier sector. The doublet projection also removes the singlet time displacement.

There are two important limitations.

- Individual transverse periods on an evolving background generally change under time reparametrization. Their doublet components enjoy the symmetry protection. The unrestricted transverse norm does not.
- The crossing-deficit Jacobian measures changes in curved-background hinge deficits. Curvature perturbations generally acquire a Lie derivative of the background curvature. Neither a relational hinge construction nor a curved gauge-annihilation identity is demonstrated.

Indeed, S21N already explicitly evaluates curved deficit responses to projected flat displacements.

The small odd-doublet deficit responses are useful numerical evidence. They cannot be called exact five-diffeomorphism-invariant tidal measurements on the present evidence.

### HIGH G2.3 — Bounded finite-segment responses do not exclude a physical ghost

**S22N:48–55, 680–692, 776–799, 901–911. JSON:451–490, 924–964.**

The initial space is selected by orthogonality to ten **flat-reference** gauge directions together with the crossing equations. Those ten directions have no demonstrated exact gauge status on the curved solution.

The subsequent calculation measures finite-segment operator norms for that initial preparation. It establishes neither the sign of the reduced kinetic form nor a conserved positive physical energy. A negative-energy mode can have bounded oscillatory evolution.

The very small forward singular values and large edge responses establish serious conditioning problems. Attributing the large responses exclusively to broken transverse shifts would additionally require identifying the amplified singular vectors with those displacement directions.

The defensible conclusion is that the sampled odd-doublet shear observables show no comparable amplification during the four-slab experiment. The physical ghost question remains open.

### MEDIUM G2.4 — The 50-digit test does not propagate the actual worst singular vector

**S22N:811–846, 895. JSON:342–405, 672–735.**

For \(M=U\Sigma V^\dagger\), the maximizing right singular vector is `vh[0].conj()`. Taking `vh[0].real` before mapping through the complex initial basis generally changes the physical initial direction. Taking another real part afterward changes its normalization.

The saved results expose the mismatch.

| Proper clock, \(q=\pi\) | Full operator | MP50 trajectory |
|---|---:|---:|
| Initial edge norm | 1.0000000000000004 | 0.96965099002959 |
| Final crossing-deficit norm | 1252.9167169190525 | 1200.6500004214395 |

The frozen-clock final MP50 relative difference is `9.063794464511752e-06`, exceeding the advertised \(4\times10^{-6}\).

Furthermore, MP50 solves matrices assembled in double precision. This checks linear-solve roundoff for the selected trajectory without independently validating Hessian assembly or background accuracy.

Use an explicitly real \(q=\pi\) representation throughout, or retain the complex maximizing vector and propagate both components at high precision.

### MEDIUM G2.5 — Several quantitative summaries disagree with the saved measurements

**S22N:38–47, 927–934. JSON:342–358, 574–585, 672–688, 905–915.**

The frozen \(q=\pi\) full edge amplification reaches `167326518.41346404`, substantially exceeding the stated upper range of \(4.9\times10^6\).

The approximately ninefold reduction in final crossing-deficit response applies to the proper clock. The frozen singlet falls from `7838.923429724549` to `3042.118354632412`, approximately 2.58-fold.

Also, the shear and transverse measurements use lower-slice squared-edge variations. The final upper spatial slice is omitted, and a physical length variation requires division by \(2\bar L\).

## G3 — Two-slab stationary blocking

### Verified

**S22N:946–1016. JSON:985–1013.**

The 77-variable assembly, interior ordering and seven displacement columns are correct. The two boundary normal displacements leave the corresponding spatial boundary lengths unchanged. The reported nullities and separated complementary singular values support the seven-dimensional kernel at both tested momenta.

**The cell and phase registration in `eval_2slab_cubic_proj` is correct** (S22N:1030–1058).

In particular,

- `F_col` applies the incoming spatial phase once.
- The bilinear derivative generates the doubled outgoing spatial momentum automatically.
- `F_row` selects cell zero, where the outgoing spatial phase is unity.
- The second-slab gauge columns have the correct \(e^{2i\omega}\) and \(e^{4i\omega}\) factors.
- The factor \(1/2\) converts the two-slab sum to a per-fine-slab contraction.

I find no spatial registration error or missing phase factor.

### MEDIUM G3.1 — The direct contraction is not the claimed three-leg harmonic extension

**S22N:1001–1016, 1018–1023, 1051–1063, 1101–1107. JSON:997–998, 1025.**

The actual comparison evaluates

\[
S'''_{\rm fine}[Lv,Lv,V_{2p}^{\rm fine}]
\]

against the corresponding fine-wave contraction. The third leg is explicitly reconstructed from the **fine displacement columns**. It is never obtained by applying the harmonic extension at doubled momentum to retained boundary data.

This distinction matters because a pure boundary time displacement has zero retained spatial boundary variation. Its fine interior displacement can be nonzero, whereas \(L_{40}0=0\).

Moreover, a nonlinear stationary interior solution requires second-order compatibility along the seven eliminated null directions. In schematic form,

\[
V_7^\dagger C_{\rm int}(Lv,Lv)=0
\]

for fixed linear boundary data, subject to any retained second-order boundary corrections. The G1 obstruction makes this compatibility particularly consequential. The five interior-vertex equations already probe the local displacement obstruction.

The reported agreement establishes preservation of the fine cubic contraction under the tested change of the two wave representatives. It does not establish the stated \(S'''_{\rm fine}[L,L,L]\) identity for a stationary boundary-only effective action.

### LOW G3.2 — Two advertised numerical bounds are false at period 32

**S22N:59–66, 1105–1107. JSON:1006–1009.**

The complementary minimum singular value is `0.0007371042932806535`, below \(2\times10^{-3}\). The harmonic reconstruction error is `1.0929911389327433e-12`, above \(10^{-12}\).

Neither discrepancy undermines the practical invertibility or reconstruction result.

## G4 — Canonical ADM, static exchange and Einstein cubic vertex

**No substantive physics or mathematics defect found.**

| Calculation | Audit result |
|---|---|
| ADM quadratic Hamiltonian, S22N:1133–1147 | Correct \(1/3\) DeWitt subtraction and spatial potential coefficients. |
| Constraint algebra, S22N:1149–1162 | Correct linearized first-class brackets and Hamiltonian preservation. |
| Dirac matrix, S22N:1164–1181 | Correct rank-10 gauge-fixed bracket and five-dimensional common TT space. |
| Static exchange, S22N:1192–1249 | Correct scalar, vector and tensor signs and relative factors. |
| Einstein cubic vertex, S22N:1254–1318 | Correct inverse-metric, volume-density and connection variations, including all permutations. |
| Centered-sine control, S22N:1294–1307 | Correctly keeps both input legs on shell while breaking derivative additivity at the third leg. |

The reduced raw canonical Hamiltonian is

\[
H_{\rm TT}=\pi_{\rm TT}^{2}+\frac{k^2}{4}h_{\rm TT}^{2}.
\]

The stated oscillator form follows through the canonical rescaling \(Q=h/\sqrt2,\ P=\sqrt2\pi\). The supplied step is symplectic and preserves oscillator energy in those coordinates.

The KKT exchange correctly yields

\[
\mathcal A=
\frac{T_{1\,ab}T_2^{ab}-T_1T_2/3}{2k^2}.
\]

The saved clock coefficient `0.6666666666666665`, spatial response ratio `0.5`, and negative vector exchange `-0.3086419753086419` are consistent (JSON:1062–1090). The mass-null probe represents a conserved trace-free counterstreaming source, sufficient for this ratio.

The cubic calculation suppresses common Fourier \(i\) factors consistently for the Ward test. Its nonzero third-leg probes are off-shell vertex components. The spectral cancellation and centered-sine violation provide a valid positive and negative control.

## Overall judgment

**Keep** the fixed-pitch cubic obstruction, restricted clock-family exclusion, support audit, source-free discrete vacuum, exact S3 representation decomposition, seven-dimensional blocking kernel, and continuum ADM benchmark.

**Revise** the physical interpretation of the singlet and doublet, the curved gauge-invariance claims, the ghost exclusion, the high-precision verification and the identification of the tested two-slab contraction with a fully stationary blocked cubic vertex.

The decisive unresolved physics is whether the strongly amplified singlet response contains genuine physical shear, and whether the interior nonlinear stationarity conditions permit the proposed blocking at all.

VERDICT: REVISIONS REQUIRED