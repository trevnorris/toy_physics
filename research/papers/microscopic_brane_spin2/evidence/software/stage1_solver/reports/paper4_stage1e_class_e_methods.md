# Paper 4 Stage 1E — methods, derivations and scope

Base `3eefc441ab5cfc80d3871bb194b8cd3896e05bba`. The continuation uses the explicitly authorized full-cover action. Results are uncommitted and await orchestrator audit and independent review; the earlier **SCOPED CLEAR** verdict belongs to Stage 1D only.

## 1. Action definition, preserved preflight, conventions

E1a/E1b integrate over the full real `y` line with coefficient `A5=c⁴/(16πG5)` and one brane action. E1c integrates over the reflected circle of circumference `2H5`, retaining both distributional curvature jumps and exactly one action at each fixed point. Smooth bulk integrals are twice the positive-side integral. There is no added Gibbons–Hawking term or stabilizing sector.

The preserved preflight computed the literal interval endpoint term `[-8 A5 a³ δa′]`. With `a=1+ε sin(πy/H5)`, fixed endpoint values, and a flat zero-tension background, the interval derivative was `16π A5/H5`; the full reflected cover including curvature jumps gave zero. This is the reason the covering-space definition was explicitly authorized. Original foundations/boundary scripts, configs, JSONs, stdout and history remain unchanged; the initial figure is `figures/paper4_stage1e_class_e_preflight.png`, and the initial report texts are embedded in the initial-history record.

All evolution uses substrate time `t`; `x0=ct` only rescales coordinates. Signature is `(+−−−)` or `(+−−−−)`. The implemented opposite-Riemann convention gives `R5=−20 k_w²` for the supplied warped AdS metric and a healthy positive-EH tensor kinetic term. Potentials in this report are dimensionless: `g00=1+2Φ`, `gij=−(1−2Ψ)δij`. `H` is inverse length; physical Hubble rate is `H_time=cH`. Write `A4=c⁴/(16πG4br)` and `r_c=A4/(2A5)`.

The preflight's 22 dimensional rows plus eight continuation rows give 30 zero residuals in `(M,L,T,Q)`. Targets distinguish bulk density, brane density, total energy, and scales. General cavity exponents require `[σ0]=E L^(−p)` and `[αmode]=L^(q−1)`. The Dirac normalization uses `[Ψ_D]=L^(−3/2)` with explicit `ℏc`; the Maxwell potential uses `Abar=(A0/c,A)`. These are normalizations, not new physical sectors.

## 2. What is actually constructed

| Script stem `paper4_stage1e_…` | Construction and output |
|---|---|
| `foundations`, `boundary_check` | Preserved parent curvature, dimensions, q variation and literal-interval/full-cover distinction; **not replayed**. |
| `heat_kernel` | Scalar sphere spectra and Euler–Maclaurin expansion; three-background invariant inversion; Dirac/vector curvature-connection contractions and gauge ghosts; proper-time weights. |
| `induced_metric` | EH `ΓΓ` expansion, curvature-square quadratic form, axial/off-axis 10×10 Hessians, projectors, poles and static transforms; cubic vertices, coordinate-source test, lapse variation on FLRW. |
| `probe` | Differentiation of the supplied live-radius energy, minimal scalar/Maxwell parent expansion, exact separable cavity integrals, shift circulation and direct Hamilton-ray wall impulses. |
| `brane` | Full-cover backgrounds, five-dimensional EH inverse, TT geometric variation, boundary Green functions, principal bending kinetic term and variable-modulus substitution into the five-dimensional curvature. |
| `checks` | Finite-difference Hessian, all four cubic gauge directions at two triples, full radion potential, direct de Sitter TT geometry and normalizability, Bessel derivatives, threshold/population/domain checks. |
| `junction_variation` | Generic distributional Einstein coefficient from the parent metric; shape displacement, Gauss contraction, independent 4D/5D trace weights and conformal Einstein-frame normalization. |
| `observables` | Computed tensor coefficients contracted with dust; independent positive Laplace transform; Mellin derivation of the KK asymptotic coefficients. |
| `final_summary` | Saved-data reduction, dependency-linked endomorphism heat factors, numerical summary and figure. |

No desired physics value is an assertion. Scripts emit incremental raw JSON before numerical validity checks. Geometric variation identities, spherical-harmonic spectra, and spinor/vector bundle definitions are mathematical ingredients; final kinetic weights and heat coefficients are computed, not used as fitted premises. Human-readable response annotations in the brane JSON are supported by the dependency-linked `observables` calculation. Similarly, the four static source projector components and bundle-potential weights are independently reconstructed from saved parent data.

## 3. E1: background and junction variation

For `ds5²=a(y)² ds_dS4²−dy²`, direct Christoffel contraction gives

\[
R_5=12H^2/a^2-8a''/a-12(a'/a)^2,
\quad G_{55}=6[H^2-(a')^2]/a^2.
\]

The generic normal-derivative test `gμν=ημν+y² Sμν/2` gives the distributional Einstein coefficient `−Sμν/2+ημν tr(S)/2`. On the reflected cover `[g′]=4K`, so variation of bulk and brane actions yields

\[
2A_5(K_{\mu\nu}-Kg_{\mu\nu})-A_4G^{(4)}_{\mu\nu}=T^{\rm total}_{\mu\nu}/2.
\]

Tension is included in `Ttotal`. This normalization is computed in `junction_variation`, not supplied as a reduced source law.

For flat bulk with `a=1+εH|y|`,

\[
\sigma_b=6A_4H^2-12A_5\epsilon H,
\qquad H^2-\epsilon H/r_c=\sigma_b/(6A_4).
\]

Thus flat Minkowski requires `σb=0`; the positive-H zero-tension self-accelerating solution has `ε=+1,H=1/r_c`. The saved positive-symbol root list excludes `H=0` by its symbol assumptions; that root is separately evaluated by the `DGP_flat_sigma` entry.

For warped bulk,

\[
\sigma_{\rm flat}=12A_5k_w=\frac{3c^4k_w}{4\pi G_5},\qquad
H^2=\frac{\sigma_b^2}{144A_5^2}-k_w^2
=\frac{\Delta\sigma_b(24A_5k_w+\Delta\sigma_b)}{144A_5^2}.
\]

A negative right side does not define a real spatially flat de Sitter Hubble rate. The two-face flat-slice tensions are `(σ0,σ2)=(+12A5k_w,−12A5k_w)`; both vanish at `k_w=0`.

## 4. E1a: propagator, crossover and branch kinetic sign

Inverting the actual five-dimensional EH quadratic form in a transverse gauge produces source trace weight `−1/3`; the independent four-dimensional inversion gives `−1/2`. For a normalized decaying flat-bulk TT profile `f(y)=exp(−p|y|)`, integrating the quadratic parent over both sides gives

\[
S_{\rm boundary}^{(2)}/h_{xy}(0)^2=\frac12(A_4p^2+2A_5p).
\]

For a conserved brane source, up to longitudinal gauge terms,

\[
h_{\mu\nu}(p)=-\frac{T_{\mu\nu}-\eta_{\mu\nu}T/3}
 {A_4(p^2+p/r_c)}.
\]

Contracting the computed response with `T00=Mc²δ³(x)` gives

\[
\Phi(r)=-\frac{4G_4^{\rm br}M}{3c^2r}F(r/r_c),\quad \Psi=\Phi/2,
\]
\[
F(x)=\frac2\pi\{\sin x\,\mathrm{Ci}(x)+\cos x[\pi/2-\mathrm{Si}(x)]\}
=\frac2\pi\int_0^\infty\frac{e^{-xu}}{1+u^2}\,du.
\]

The positive Laplace representation independently checks the oscillatory Fourier transform. Its limits are `F(0)=1`, `xF(x)→2/π`, hence `Φ→−4G5M/(3πc²r²)` at large distance. `Ψ/Φ=1/2` holds in both linear limits. No nonlinear Vainshtein recovery is assumed.

The normal-displacement variation and traced junction give `□ξ=−T/(12A5)` in the flat principal reduction. The difference between the independently computed 5D and 4D trace weights gives `π(p)=−T/(6A4p²)` for a conformal metric perturbation with coupling `−πT/2`, hence `Lπ=3A4(∂π)²/2`.

On the de Sitter branch, the exact Gauss contraction `R4=K²−KμνKμν` linearizes to `δR4=6εH δK`; the traced junction gives

\[
\beta=1-2\epsilon H r_c,\qquad
\mathcal L_{\pi,\rm principal}=\frac{3A_4\beta}{2}(\partial\pi)^2,
\qquad \pi=\xi/r_c.
\]

It is positive at Minkowski and negative at `ε=+1,Hr_c=1`. This is a **principal, short-wavelength boundary coefficient**, not a global isolated scalar action at arbitrary momentum. The full de Sitter TT geometric variation yields `f″+4a′f′/a+m²f/a²=0` and boundary condition `f′(0)+r_c m²f(0)=0`. For `f=a^s`, the nonzero discrete root is `m²=(3Hr_c−1)/r_c²`, equal to `2H²` at self-acceleration. The other algebraic root has `f=constant` and divergent norm `∫a²f²dy`; `f=a^(−2)` has norm `1/H`. Bending and helicity zero mix at this degeneracy, so no singular diagonalization is assigned a finite standalone normalization. The negative principal kinetic direction diagnoses the branch's ghost. See the independent primary analysis [Gorbunov, Koyama & Sibiryakov, hep-th/0512097](https://arxiv.org/abs/hep-th/0512097).

## 5. E1b: zero mode, bending and KK continuum

The parent TT variation gives the Euclidean radial equation

\[
f''-4k_w f'-p^2e^{2k_wy}f=0,
\quad f(y)=e^{2k_wy}\frac{K_2[(p/k_w)e^{k_wy}]}{K_2(p/k_w)}.
\]

Its brane derivative is `−pK1/K2`. The full-cover boundary response is

\[
h^{\rm TT}_{\mu\nu}=-\frac{1}{2A_5}\frac{K_2(p/k_w)}{pK_1(p/k_w)}
(T_{\mu\nu}-\eta_{\mu\nu}T/3)+\text{longitudinal terms}.
\]

The normal displacement obeys `□ξ=−T/(12A5)`. Pullback adds `−2k_w ξ ημν`, giving `+k_w ημν T/(6A5p²)`. The Bessel identity `K2=K0+2K1/z` then separates

\[
h_{\mu\nu}=-\frac{k_w}{A_5p^2}(T_{\mu\nu}-\eta_{\mu\nu}T/2)
-\frac{K_0(p/k_w)}{2A_5pK_1(p/k_w)}(T_{\mu\nu}-\eta_{\mu\nu}T/3)
+\text{gauge terms}.
\]

The zero-mode integral is `2A5∫exp(−2k_wy)dy=A5/k_w`, so `G4=k_wG5`. Bending changes the zero-mode trace term; it is not omitted or absorbed into a fitted normalization.

The exact KK sine transform is evaluated with scaled Macdonald functions. The small-momentum term `K0/K1≈−z[ln(z/2)+γ_E]` and the differentiated Mellin sine integral derive

\[
\Phi=-\frac{G_4M}{c^2r}\left[1+\frac{2}{3(k_wr)^2}+\cdots\right],\quad
\Psi=-\frac{G_4M}{c^2r}\left[1+\frac{1}{3(k_wr)^2}+\cdots\right].
\]

At `k_w r=5,10,20,50`, the exact `δΦ` values are respectively `0.02136569109958502`, `0.006074361919166566`, `0.0016108517907634159`, `0.0002646025196034032`; `δΨ=δΦ/2`. The finite-r corrections are not replaced by their asymptotic values. Direct Bessel-profile finite differences approach the radial equation and boundary derivative under halved spacing. The source/tensor structure has the primary oracle [Garriga & Tanaka, hep-th/9911055](https://arxiv.org/abs/hep-th/9911055).

## 6. E1c: unstabilized radion

Set `zeta=y/H5`, let the live proper separation be `d(x)`, and substitute

\[
ds_5^2=e^{-2k_wd(x)\zeta}g^{J}_{\mu\nu}(x)dx^\mu dx^\nu-d(x)^2d\zeta^2
\]

into the parent curvature. Integrating both smooth halves and integrating four-dimensional second derivatives by parts gives the two-derivative Jordan action

\[
\mathcal L_J=\sqrt{-g_J}\{F(d)R_J+K_J(d)(\partial d)^2\},\quad
F=\frac{A_5}{k_w}(1-e^{-2k_wd}),\quad K_J=6A_5k_we^{-2k_wd}.
\]

The parent potential is checked separately: smooth bulk `−4A5k_w(1−e^(−4k_wd))`, curvature jumps `+16A5k_w(1−e^(−4k_wd))`, and tensions `−12A5k_w(1−e^(−4k_wd))` sum to zero, including both derivatives with respect to `d`. The radion mass is therefore zero; it was not stabilized by assigning a mass.

The conformal transformation `gJ=F(d0)gE/F(d)` is recomputed from the curvature. At the ambient separation,

\[
Z_d=2K_J+3F'^2/F=\frac{12A_5k_w}{e^{2k_wH_5}-1}>0,
\quad \chi_d=\sqrt{Z_d}\,\delta d,
\quad \mathcal L_{\chi T}=\frac{F'}{2F\sqrt{Z_d}}\chi_d T.
\]

The static scalar/tensor ratio is `F′²/(F Z_d)=e^(−2k_wH5)/3`. With `Gtensor=c⁴/(16πF)`, the long-range potentials are `Φ=−Gtensor M(1+strength)/(c²r)` and `Ψ=−Gtensor M(1−strength)/(c²r)`. At `k_w→0`, `F→2A5H5`, `Z_d→6A5/H5`, and strength tends to `1/3`. At large `k_wH5` it vanishes. The finite-radius massive KK tower is outside this two-derivative radion response; no claim about its omission as an exact all-distance potential is made.

## 7. E2: heat kernel derived from spectra and bundle contractions

For the Euclidean Laplace-type operator `P=−∇²+E`, write the normalized diagonal trace as `(4πs)^−2(a0+s a1+s² a2+…)`; our `a2` is also called `a4` in conventions indexed by derivative order.

The scalar sphere spectra are `l(l+1)` with degeneracy `2l+1` on unit `S²`, and `l(l+3)` with degeneracy `(l+1)(l+2)(2l+3)/6` on unit `S⁴`. Euler–Maclaurin summation yields

\[
K_{S^2}=1+s/3+s^2/15+\cdots,\qquad
K_{S^4}=1+2s+29s^2/15+\cdots.
\]

`S⁴`, `S²×R²`, and `S²×S²` provide three independent rows of `(R²,Ricci²,Riemann²)`. Inverting this matrix, then multiplying by `exp(−s ξR)`, gives

\[
a_0=1,\quad a_1=(1/6-\xi)R,
\quad a_2=\frac{R_{abcd}^2-R_{ab}^2}{180}
+\frac12(\xi-1/6)^2R^2+(1/30-\xi/6)\Box R.
\]

A conformal-metric heat insertion independently derives the local `□R` coefficient. The three homogeneous backgrounds alone would not determine it. Exact spectral sums at three proper times verify the truncated coefficients with the expected higher-order remainder.

For the Dirac square, use its covariant spin connection and endomorphism `E=R/4`; for Lorenz-gauge Maxwell use `E^a_b=R^a_b` and subtract two real scalar ghost traces. Explicit gamma-matrix and vector-connection contractions compute `tr ΩabΩab`. The connection coefficient `1/12` is independently obtained from the constant magnetic factor `Bs/sinh(Bs)`. The endomorphism terms come from multiplying the **saved spectral** `a1` by `exp(−sE)`; the final summary emits this dependency explicitly. These operator identities are mathematical inputs, not assumed final population weights.

Discarding only integrated total derivatives and keeping the Euler density separately, the signed multiplet coefficients are

\[
A_0=N_0-4N_{1/2}+2N_1,\quad
A_1=N_0(1/6-\xi)+N_{1/2}/3-2N_1/3,
\]
\[
b_R=\tfrac12N_0(\xi-1/6)^2,\quad
b_W=N_0/120+N_{1/2}/20+N_1/10.
\]

For different scalar couplings, replace `bR` by `Σs(ξs−1/6)²/2` and the scalar part of `A1` by `Σs(1/6−ξs)`. All three `bW` weights are positive, so a nonempty nonnegative population cannot make `cW=0`. `cR=0` with positive `A1` is possible: one Dirac field gives `A1=1/3,bR=0,bW=1/20`. Pure conformal scalars instead have zero `A1`.

The determinant convention is explicit: `ΓE=+ℏ Tr log P/2` for one real scalar and `log P=−∫ds exp(−sP)/s`, with lower proper-time cutoff `Λ⁻²` and no reset of the additive vacuum constant. Consequently

\[
\Delta\varepsilon=-\frac{\hbar c}{32\pi^2}\sum_s a_{0,s}I_0(\mu_s),\quad
A=\frac{\hbar c}{32\pi^2}\sum_s a_{1,s}/R\ I_1(\mu_s),
\]

with the analogous `cR,cW` sums weighted by `I2`. Exact threshold functions are

\[
I_0=\tfrac12[\Lambda^4e^{-x}-\mu^2\Lambda^2e^{-x}+\mu^4E_1(x)],\quad
I_1=\Lambda^2e^{-x}-\mu^2E_1(x),\quad I_2=E_1(x),\quad x=\mu^2/\Lambda^2.
\]

At leading UV order, `A=ℏc Λ² A1/(32π²)`, `Gind⁻¹=ℏΛ²A1/(2πc³)`, and `cR,W=ℏc bR,W ln(Λ²/μ²)/(32π²)` for a common matching scale. The vacuum sign is a stated proper-time convention, not a claim of regulator-independent absolute vacuum energy. For a massless gauge field `I2(0)` diverges; a local logarithmic coefficient requires an explicit IR matching scale, while the complete determinant contains nonlocal curvature form factors. No counterterm or photon mass was introduced. Primary oracle: [Vassilevich, hep-th/0306138](https://arxiv.org/abs/hep-th/0306138).

## 8. E2: ten-component Hessian, poles, static response and Ward checks

The Lorentzian local curvature action is `√−g[A R+B R²+C C_abcd C^abcd]`, with `B=cR,C=cW`. The code constructs EH from its `ΓΓ` representation (equal to the curvature action up to a total derivative), computes linearized Riemann/Ricci tensors, and differentiates the quadratic form with respect to all ten symmetric metric components. At axial momentum and at off-axis `(p0,p1,p2,p3)=(5,1,2,1)`, its rank is six off shell and the four exact gauge columns vanish. Barnes–Rivers projection gives, for `z=p²`,

\[
K_2=z(A/2+Cz),\qquad K_{0s}=z(-A+6Bz),
\]

with zero spin-one and longitudinal scalar kinetic blocks. The poles and residues are

\[
m_2^2=-A/(2C),\quad \operatorname{Res}_2=-2/A;
\qquad m_0^2=A/(6B),\quad \operatorname{Res}_0=+1/A.
\]

The massless tensor residue is `2/A`; its massless scalar projector is a constraint contribution, not an additional physical scalar. For nonzero coefficients, the local spectrum contains two massless tensor polarizations, a five-polarization massive ghost, and one scalar. If `B=0` the massive scalar is absent. If `C=0` the extra spin-two pole is absent, but the nonempty positive-population loop coefficient does not realize that cancellation.

In the specified proper-time convention, `A>0,C>0` gives negative `m2²` as well as negative residue. A stable Yukawa interpretation is therefore not silently assigned to that branch. Formally, when both masses are real positive,

\[
\Phi=-\frac{G_{\rm ind}M}{c^2r}(1+e^{-m_0r}/3-4e^{-m_2r}/3),\quad
\Psi=-\frac{G_{\rm ind}M}{c^2r}(1-e^{-m_0r}/3-2e^{-m_2r}/3).
\]

The four source projector contractions `(2/3,1/3,1/3,−1/3)` are independently emitted. For `m2²<0`, its static Helmholtz Green function is oscillatory and boundary-prescription dependent; analytic continuation is not a unique stable decaying solution. These are **formal local-truncation poles**. A local derivative expansion cannot by itself establish the UV pole spectrum of the full nonlocal determinant. At a common logarithm `ell=ln(Λ²/μ²)`,

\[
\frac{m_2^2}{\Lambda^2}=-\frac{A_1}{2b_W\,\ell}.
\]

Generic finite-difference Hessian checks give absolute errors `2.4604958070995053e−9` and `1.077158628959296e−8` against maximum entry `114.74322169059012`; decreasing the finite-difference step reaches cancellation error rather than a new physical discrepancy.

The EH cubic term is constructed from the expansion of `√−g g⁻¹` and `Γ1,Γ2`. At one generic momentum-conserving triple, `δ0S3=87i` and `δ1S2=−87i`. A separate check covers all four gauge directions at two triples, with zero exact residuals. These finite exact contractions check the cubic expansion; they are not a formal proof for every nonlinear background.

For the flat coordinate change `x0_new=x0+εxy`, the exact pullback has zero Einstein tensor. The isolated quadratic term from `h1` at the origin is `diag(1,0,0,−1)` and is cancelled by the linear term from `h2`. The quadratic gravitational source is therefore coordinate dependent, not a standalone gauge-invariant local stress tensor.

## 9. E2: coupled q and curvature equations, vacuum and FLRW

Let `ρq=ε(q)+Δε−q ε′(q)`. Direct parent variation gives

\[
\partial_\mu\varepsilon'(q)=0,\qquad
A G_{\mu\nu}+B\mathcal E^{R^2}_{\mu\nu}+C\mathcal E^{C^2}_{\mu\nu}
=-\tfrac12(T^{\rm mat}_{\mu\nu}+\rho_q g_{\mu\nu}).
\]

Here each `E` is the metric Euler derivative of its displayed invariant, with the sign convention fixed above. Explicitly,

\[
\mathcal E^{R^2}_{\mu\nu}=2RR_{\mu\nu}-\tfrac12g_{\mu\nu}R^2
+2\nabla_\mu\nabla_\nu R-2g_{\mu\nu}\Box R,
\]
\[
\begin{split}
\mathcal E^{C^2}_{\mu\nu}={}&4R_{\mu\alpha\nu\beta}R^{\alpha\beta}-g_{\mu\nu}R_{\alpha\beta}R^{\alpha\beta}
-\tfrac43RR_{\mu\nu}+\tfrac13g_{\mu\nu}R^2\\
&-2\Box R_{\mu\nu}+\tfrac13g_{\mu\nu}\Box R+\tfrac23\nabla_\mu\nabla_\nu R.
\end{split}
\]

These follow by varying the parent coefficients saved in `junction_variation`, using the opposite-R Palatini identity and two integrations by parts; the Euler-density variation vanishes in four dimensions. The full scripted checks cover their quadratic Hessian and the conformally flat lapse equation, not a separate arbitrary-background nonlinear tensor-component expansion.

For the supplied quadratic `ε`,

\[
q=q_{\min}+\mu_q/\chi_q^{-1},\quad
\rho_q=\varepsilon_0+\Delta\varepsilon+\tfrac12\chi_q^{-1}(q_{\min}^2-q^2).
\]

At fixed integration constant `μq`, a loop shift changes `ρq` with unit coefficient. Reselecting `μq` can set `ρq=0` only if `qmin²+2(ε0+Δε)/χinv≥0`, with roots of either sign. No local equation evolves between these integration-constant sectors. Since `χinv≠0`, `q̇=0` also on FLRW.

The actual lapse-dependent FLRW metric is inserted into the parent and varied **before** setting the lapse to one. Writing prime for `d/dx0` and `mathcal H=a′/a`, the saved constraint is equivalently

\[
6A\mathcal H^2+B[216\mathcal H^2\mathcal H'+72\mathcal H\mathcal H''-36(\mathcal H')^2]-\rho_q=0.
\]

The Weyl term vanishes on FLRW. At constant `mathcal H`, the exact local-action result is `H_time²=c²ρq/(6A)=8πGind ρq/(3c²)`. Generic `R²` initial data retain the differential constraint; there is no unique algebraic `H²(q)` for every FLRW solution. The flat-space Hessian and static potentials presuppose the selected `ρq=0` Minkowski background.

## 10. E-probe: live-radius energy and physical limitations

With `z=c_local/c` and the supplied energy, differentiating the live radius gives

\[
R_{\rm eq}=\left(\frac{qJ\alpha_{\rm mode}c}{p\sigma_0}\right)^{1/(p+q)}z^{(1-s)/(p+q)},
\quad pE_{\rm rim}=qE_{\rm mode},
\]
\[
a_E=\frac{p+sq}{p+q},\quad E_{\rm rest}\propto z^{a_E},\quad
\omega_{\rm clock}\propto z^{a_E},\quad
m_{\rm coord}=E_{\rm rest}/c_{\rm local}^2,
\quad \mathbf a=-a_Ec_{\rm local}\nabla c_{\rm local}.
\]

The primary calculation uses positive `p,q`; the real-exponent check states the general positive-energy equilibrium conditions `p/q>0`, `p+q≠0`, positive real radius and `p(p+q)>0` for stability. At `p+sq=0`, the energy/clock slopes vanish and a potential-normalized optical ratio is undefined.

Define orbital potential mechanically by `Uorb/c²=a_E δln c_local` at weak field and the optical comparison by `δln c_local=(1+γopt)Uorb/c²`. Then

\[
\gamma_{\rm opt}=1/a_E-1,\qquad
\gamma_{\rm eff}=(1-f)/a_E-1,\qquad \eta_{\rm clock}=1-f.
\]

The latter assumes fraction `f` of the **mechanical** potential is the separate non-metric contribution and the remaining fraction is the wave-gradient contribution. It is not an additional fitted clock law. For `p=q=1,s=0,f=0`, the values are `γopt=1,ηclock=1`; at `f=0.1`, `γeff=0.8,ηclock=0.9`. These are conditional probe relations. The coordinate-inertia formula is explicitly stipulated in the directive; no translation action for a physical rim was supplied from which to derive it independently.

## 11. Minimal scalar and Maxwell cavities, shift and TT response

Expanding the two minimal field parents directly gives the common travelling-wave dispersion

\[
\omega=c|\mathbf k|[1+\Phi+\Psi-\tfrac12h^{TT}_{ij}n_in_j]-\mathbf N\cdot\mathbf k.
\]

At generic direction `(1,2,4)`, the full Maxwell quadratic form restricted to both physical transverse polarizations gives zero residual at the scalar-cone frequency. No extra birefringence is introduced. In a **rigid-coordinate** cavity, uniform `Φ,Ψ` give `δω/ω=Φ+Ψ`. This is distinct from the radius-relaxed virial probe, where the length changes.

A constant shift cancels between opposite legs of a standing mode at first order, although each travelling mode has `−N·k`. For a closed path of length `Lpath`,

\[
\Delta T=2\oint\mathbf N\cdot d\mathbf l/c^2,\quad
\omega_+-\omega_-=-4\pi n\oint\mathbf N\cdot d\mathbf l/L_{\rm path}^2.
\]

For `N=ΩN×r`, the explicitly integrated square path has circulation `2ΩN area`. These are substrate-coordinate times and frequencies.

Exact separable integrals are evaluated for the complete Dirichlet scalar triplet with mode indices `(2,1,1)`, `(1,2,1)`, `(1,1,2)` and the corresponding six transverse PEC Maxwell modes, all with `ω0²=6π²c²/L0²`. At long GW wavelength relative to the cavity and slow mode evolution, fractional TT shifts per unit amplitude have eigenvalues:

| Perturbation | Scalar | Maxwell |
|---|---|---|
| `+` | `−1/4,0,+1/4` | Each scalar value twice |
| `×` | `−32/(27π²),0,+32/(27π²)` | `±68/(27π²), ±32/(27π²), 0,0` |

Cross polarization mixes degenerate cavity modes. The difference between these boundary-mode spectra is not a split in the local vacuum light cone. Finite GW wavelength across the cavity, parametric resonance and fast nonadiabatic mode conversion were not claimed.

## 12. Direct bouncing-ray check and reproducibility

A packet evolves with Hamiltonian `Hray=c(x)|p|`, `c(x)=1+g x`, between walls at `x=±1`. DOP853 integrates each leg to an event at the wall; reflection reverses momentum, and the impulse `2p` is accumulated on the walls. Twenty legs are observed. The separate rim force is obtained from the supplied rim energy. Dividing the sum by the **stipulated** total coordinate inertia checks the energy-gradient prediction, not an independently evolved massive wall.

For `(p,q,s)=(1,1,0)`, halving `g` from `0.001` to `0.0005` changes the acceleration ratio from `1.0000006666672723` to `1.0000001666665508`. For `(2,1,1/4)` it changes from `1.0000005925931803` to `1.0000001481479461`. Finite-gradient corrections are retained. Maximum ray Hamiltonian error over all runs is `5.10702591327572e−15`.

All jobs ran via `scripts/s11c_guarded_run.py` with 2 GiB memory caps, zero swap and no wall, CPU or inactivity deadlines. Explicit input/output paths, literal incremental stdout, hashes, effective limits, exit codes, sampled current-memory peaks and kernel high-water marks are embedded in the manifest. It records unchanged preflight runs, the archived initial report/figure, and protected Stage 1D/1C/1B pins. The old pre-launch permission/log-directory failures remain history, not scientific replays. No Stage 1E failure was repaired by changing a parent action.

The summary figure is visually inspected. Papers 1–3, Stage 1A–1D artifacts, planning/status notes, R4 step 10 and blind R3 remain unchanged. Prohibited notes and orchestrator-only review lines were not manually read. This package stops for audit and independent review; it assigns no new clearance or class-evaluation verdict.
