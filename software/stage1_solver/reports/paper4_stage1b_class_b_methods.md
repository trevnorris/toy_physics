# Paper 4 Stage 1B — fixed-parent methods and reproducibility

Base: `3d680d19127c654d2527563582b4f13b24d7aef6`. Independent review status: **`REVISE`; B1/N1–N7 folded into this uncommitted record, pending orchestrator audit**. No new clearance is claimed. All new jobs use `scripts/s11c_guarded_run.py`, 2 GiB, zero swap, no time deadline, explicit input/output paths, and raw emission before validity checks. No desired physics outcome is an assertion. All time derivatives use substrate time, with partial_0=c^-1 partial_t. No operational clock rescaling is present.

## 1. Immutable history and execution scope

The original failed foundations script, original unvalidated SQED script, failed SQED-v2 script, their configs/raw records, and completed foundations-v2 and covariant runs are unchanged. No completed scientific case was replayed. `paper4_stage1b_initial_history.json` and `paper4_stage1b_v2_history.json` preserve earlier manifests, including their literal exceptions, resource records, and historical artifact hashes. Historical report/figure hashes describe those earlier versions; the current manifest separately pins the authorized updated reports/figure.

The completed package includes `paper4_stage1b_sqed_v3.py`, `paper4_stage1b_dispersive_metric.py`, and the saved-data summary. This review fold adds only the scientific companion `paper4_stage1b_pv_scan.py` and a read-only packager. All nine earlier run records, scripts, configs and scientific JSONs remain unchanged, including the frozen summary. Packaging performs no scientific replay. The preregistration was never opened. Locked papers, planning/status files, prior Stage 1A, and production states were not modified.

## 2. Completed foundations and covariant baseline, reused without replay

The four-form script constructs C, F, q, and the actual vacuum Lagrangian before Euler variation. Only for Hessian rank, an unevaluated epsilon'' is replaced by a strictly nonzero symbolic jet coordinate; the zero-jet branch is evaluated separately. Rank 1 does not imply a local propagating mode: the C equations require spatial and temporal constancy of epsilon'(q). The quadratic epsilon benchmark gives

\[
\rho_{\rm grav}=\varepsilon-q\varepsilon',\qquad
q_0=\pm\sqrt{q_{\min}^2+2\varepsilon_0/\chi_q^{-1}},\qquad
\varepsilon''=\chi_q^{-1}.
\]

Positive susceptibility requires chi_q^-1>0; shifted roots require a nonnegative radicand. Selecting a new chemical integration constant mu_q permits a new equilibrium branch; holding the old constant fixed leaves Delta epsilon_loop uncancelled. Matter independent of C does not change the C equation. A constant metric-proportional stress cannot cancel arbitrary localized matter stress. **N2:** q-theory removes only stress proportional to g_mu_nu. The linear loop tadpole's isotropy (P=-rho) was not computed or established under a spatial cutoff or alpha_s>0; cancellation of that full loop stress is therefore not demonstrated.

**N6:** the saved foundation contains 16 dimensional checks, including alpha_QED and the induced curvature scale. All have zero residual. This is a check-inventory statement, not a new computation or inspection of the preregistration.

The bare SQED check differentiates actual covariant derivatives, including both spatial D applications in D², and applies direct local gauge transformations to D Phi, D² Phi, and F. This establishes bare-action covariance, not a regulated one-loop Ward identity.

The covariant induced calculation constructs the scalar Laplace–Beltrami operator in first-order constant-curvature Riemann normal coordinates. Conjugation to flat L² measure and a Gaussian-bridge Duhamel integral yield 2Ks; the Christoffel curvature is 12K, giving Rs/6. The regulator convention is

\[
W_E=-\frac{\hbar c}{2}\int_{\Lambda^{-2}}^\infty\frac{ds}{s}\operatorname{Tr}e^{-sD}.
\]

For massless real scalars the Euclidean volume and R coefficients are respectively `-N_s hbar c Lambda^4/(64 pi^2)` and `-N_s hbar c Lambda^2/(192 pi^2)`. Massive exponential-integral expressions are also saved. The negative Euclidean R coefficient corresponds to positive Lorentzian Newton coupling. These coefficients are regulator-dependent; the additive vacuum convention is explicit.

The ten-component derivative form is constructed from linearized Christoffels, not supplied FP weights. Its fitted Gamma–Gamma coefficients are `(-1/4,+1/2,-1/2,+1/4)` in the saved basis, and its Hessian annihilates all four gauge directions. The metric-volume Hessian is stored separately. A nonzero vacuum tadpole means flat space is not stationary unless the total vacuum equation closes; the algebraic volume Hessian alone is not a physical graviton-mass identification. **N7:** the covariant baseline also leaves a Weinberg–Witten premise escape unaddressed: a Lorentz-covariant conserved stress-energy tensor whose integral generates energy-momentum cannot support massless spin>1 particles carrying that energy-momentum. Establishing which premise an emergent-graviton construction escapes is an obligation, not a result of this calculation. See [Weinberg and Witten, *Limits on massless particles*, Physics Letters B 96 (1980), 59–62](https://doi.org/10.1016/0370-2693(80)90212-9). No new sector or solution of this issue is attempted here.

## 3. SQED-v3: vertices, angular integration, and precise regulator scope

All vertices are generated by differentiating the actual Euclidean covariant-derivative parent, including the higher-spatial-derivative cubic and quartic terms. The loop momentum retains both q_x=q sqrt(1-z²) cos(phi_q) and q_y=q sqrt(1-z²) sin(phi_q) for a fixed transverse photon polarization. Symbolic azimuthal integration agrees with the independent x/y-polarization average for both the cubic-square and quartic expressions, with exact zero residuals. The scalar external-leg loop is rotationally invariant after the internal transverse sum.

The v3 script fixes the local result-list/polarization-vector name collision. Completed PV rows are now durably emitted before the later vertex controls. The initial scripts and failed v2 output remain untouched.

The external expansion is about Euclidean omega=k=0. With tree kinetic coefficients one, the reported shift is delta c²/c²=Pi_k²-Pi_omega². These are off-shell coefficients in a specified gauge for a massive charged field; they are not a separately established on-shell propagation speed. All numerical coefficients are divided by alpha_QED/pi, with c=hbar=Lambda=1. The photon mass coefficient additionally has Lambda² units before normalization. The angle-integrated kernels use radial/frequency measure q² dq dnu/(2 pi) in this normalization.

### 3.1 Raw fixed spatial cutoff

Loop momentum routing is explicit: charged-scalar momentum q in the photon loop, photon momentum q in the charged-scalar loop. No integration-domain shift or mass subtraction is made. The sharp Q=Lambda_cut/Lambda table covers Q=1,2,4,8,16 for all six parameter tuples. Alpha_Phi=alpha_A=0 under this regulator is **not** the covariant proper-time control.

The directly integrated photon mass is compared with the independently differentiated boundary expression

\[
\frac{\Pi_A^{xx}(0)}{\alpha_{\rm QED}/\pi}
=\frac{2Q^3(1+2\alpha_\Phi Q^2)}{3\sqrt{Q^2+\mu_\Phi^2+\alpha_\Phi Q^4}}.
\]

The maximum absolute integral-minus-surface residual across 30 cases is `6.739355740137398e-10`; the Q=1 alpha-zero example agrees within `8.43769498715119e-15`. Nonzero boundary terms are retained, not treated as numerical failures.

| Case | (alpha_Phi, alpha_A, mu/Lambda) | Scalar shift, Q=1 | Photon shift, Q=1 |
|---|---|---:|---:|
| 1 | (0,0,0.2) | 0.8235602032522962 | 0.0604401304050107 |
| 2a | (1,1,0.05) | 3.5064275944330467 | 0.053571039292444333 |
| 2b | (1,1,0.2) | 3.511302984104907 | 0.049676799040875935 |
| 3 | (1,0,0.2) | 3.56821073667798 | 0.04967679904087585 |
| 4 | (0,1,0.2) | 1.1410921091405035 | 0.060440130405010756 |
| 5 | (2,0.5,0.2) | 5.965378361675399 | 0.08239823302961802 |

### 3.2 Explicit PV comparison

For photon polarization, two heavy charged-scalar determinants use masses M1=10 and M2=20 in Lambda units and the same alpha_Phi/covariant coupling. Weights solve sum c=0 and sum c M²=0, including the physical scalar weight 1. The saved symbolic surface expansion gives zero infinite-cutoff mass, with leading Q^-2 when alpha_Phi=0 and Q^-5 for the positive-alpha examples. This asymptotic statement is distinct from the nonzero finite-Q values.

For the light-scalar loop, the implementation uses exactly the requested transverse and instantaneous-Coulomb propagator differences, for M_PV,A=10 and 20. The difference is algebraically combined before quadrature to reduce cancellation; vertices remain unchanged. No light–heavy scalar coupling is added. These two replacements are a fully specified computational prescription, but they do not alone derive a complete Lorentz-covariant massive-vector/Stueckelberg regulator action. **N1 corrects the principal attribution:** the independent review reports a covariant Coulomb-gauge PV result `0.9979`, whereas its covariant Feynman-gauge values `-1.27e-4` (Q=256) and `-7.9e-6` (Q=1024) tend to zero. The author's literal prescription gives approximately `1.08938`/`1.08961`. About 92% of the Case-1 coefficient is therefore an off-shell Coulomb-gauge artifact that remains with a covariant regulator; only about `0.091` is the additional A0-regulator effect. Positive-alpha scalar coefficients share the off-shell gauge qualification. On-shell analysis is required to compare the matter cone to the light cone. These gauge-control values are quoted from the independent review, not recomputed in this fold; their evidence status is recorded in §6.

Both schemes retain raw mass, temporal, spatial, and difference coefficients. PV comparisons use Q=16,64,256. At Q=256:

| Case | Scalar shift, M_A=10 | Scalar shift, M_A=20 | Photon shift |
|---|---:|---:|---:|
| 1 | 1.0893761759751288 | 1.0894844658526903 | 0.000002684197888069839 |
| 2a | 24.770392389816998 | 44.60969964533612 | 0.3364049950653818 |
| 2b | 24.782112347903524 | 44.62265171674639 | 0.3387158460123363 |
| 3 | 704.2586962421626 | 2229.8567482967087 | 0.33871584601234306 |
| 4 | 3.7579643674601497 | 4.597474593806965 | 0.000002684197888735973 |
| 5 | 47.34139333439725 | 84.0530295197292 | 0.46608587409639046 |

The cutoff sequence is a convergence test, not a declaration that every entry has reached an infinite-cutoff value. Case 3 has pronounced continuing growth; several other scalar coefficients approach their limits slowly and retain PV-mass dependence. Scalar mass terms also need not converge with these subtractions. No counterterms or extrapolated universal answer are inserted.

**B1 correction:** the positive-alpha photon coefficient is also regulator-mass dependent. Its finite Q limit at fixed M1,M2 is not a regulator-removal limit. The new mass scan in §3.4 supersedes the frozen summary's `scope` field on this point, without modifying `paper4_stage1b_summary.json` or its producing script.

For case 2b the Q=256 photon mass is `1.3969838619232178e-8`, versus boundary `1.7695128917694092e-8`; their discrepancy reflects subtraction of large loop contributions in floating-point arithmetic. For case 1 it is still `0.15154729039932135`, with analytically established Q^-2 decay, not zero at the sampled cutoff. Maximum PV integral/surface residual is `6.51925802230835e-9`.

### 3.3 Numerical controls

Radial integration uses a logarithmic mapping; frequency integration covers the full real line by a tangent mapping with the geometric mean of scalar/photon energy scales. Quadratures `(128,512)` and `(256,1024)` give maximum squared-speed-coefficient changes `2.78980838430698e-10` (sharp) and `1.3376233454209796e-10` (PV). Direct finite differences of the pointwise periodic parent, independent of Fourier vertex extraction, approach the symbolic cubic/quartic coefficients: cubic residual falls from `1.4399985470703314e-7` to `3.600002340675701e-8`; quartic residual from `1.7566313292860514e-8` to `6.908172256459011e-9`. These checks do not replace review of regulator scope or on-shell interpretation.

### 3.4 New guarded PV photon mass scan (B1)

`paper4_stage1b_pv_scan.py` reconstructs the Euclidean B1-sqed covariant-derivative parent, including D², and differentiates it for the transverse photon cubic and quartic vertices. It imports only polynomial operations from the preserved v3 script; that script's main is never called. The full azimuth is integrated symbolically, followed by the polar angle and exact rational/Beta frequency integration. The emitted radial kernels include q² and use the same alpha_QED/pi normalization as v3. Here M1,M2 are **heavy charged-scalar PV masses regulating the photon loop**, distinct from the photon regulator M_PV,A used in the light-scalar loop. Alpha_A does not enter this one-loop photon polarization.

Weights are solved from `1+c1+c2=0` and `mu²+c1 M1²+c2 M2²=0`. With E²=q²+mu²+alpha_Phi q⁴, the derived temporal radial density is

\[
f_t(q)=\frac{q^4(1+2\alpha_\Phi q^2)^2}{6E^5}.
\]

The complete spatial and difference densities are saved symbolically. Their computed limits are `f_t -> 0`, `f_s -> 4 sqrt(alpha_Phi)/15`, and `f_s-f_t -> 4 sqrt(alpha_Phi)/15`. Thus a single loop's k² term diverges linearly in Q. The PV condition sum c=0 cancels that leading Q contribution. Rescaling the derived density with `q=sqrt(M1) x`, `M2=2 M1` produces the saved nonzero limiting density and `dq=sqrt(M1) dx`: the remaining z=2 term scales as sum c sqrt(M), rather than being regulator-independent. The square-root result is obtained from these parent-derived integrands, not entered as a fit target.

Log-mapped radial quadratures of orders 256 and 512 use long-double accumulation. Every mass pair is evaluated at Q=16 M2 and Q=64 M2, including Q=81920 at the largest pair. The Q=64 M2 refined values are:

| (M1,M2)/Lambda | Case 2b | Case 5 |
|---|---:|---:|
| (5,10) | 0.15903122866089298 | 0.2378943663625225 |
| (10,20) | 0.3387158460115863 | 0.4660858740961508 |
| (40,80) | 1.0489619541957362 | 1.330680270480523 |
| (160,320) | 2.557551723019246 | 3.135363441775011 |
| (640,1280) | 5.620911114152501 | 6.783750245283891 |

For Case 2b the successive fourfold-mass ratios are `3.0968788928754605`, `2.4381739612092805`, `2.1977702595656177`; for Case 5 they are `2.8550109420523038`, `2.356210963166079`, `2.1636248464527075`. Their approach toward 2 is consistent with the derived asymptotic square-root growth; finite masses do not already exhibit an exact exponent 1/2. The maximum positive-alpha cutoff shift change is `1.2609635557936372e-12`; the largest shift quadrature change is `2.7533531010703882e-14`. These differences measure numerical stability, not regulator independence. **The old value 0.3387 alpha_QED/pi at (10,20) is regulator-specific and is not a prediction independent of UV regulation.**

The alpha-zero control behaves differently. For (10,20), Q=320 -> 1280 gives `1.1039638245382869e-6 -> 4.342010866412039e-9`; for (40,80), Q=1280 -> 5120 gives `1.1044821294859268e-6 -> 4.3440471727823474e-9`. These are decreasing finite-cutoff residuals, not evidence of square-root growth. Their near-unit mass-pair ratio at fixed Q/M2 is not a physical mass-scaling exponent. The photon speed-difference residual is distinct from the photon mass boundary term discussed in §3.2.

Raw kernels, all coarse/refined temporal and spatial coefficients, cutoff differences and ratios precede the finiteness check. The guarded scan exited 0; sampled-current peak `72433664` bytes, kernel high-water `72843264` bytes, sampled swap zero, 2 GiB cap, no deadlines. None of the nine preserved runs was replayed.

## 4. Dispersive metric calculation from the actual parent

### 4.1 Measure, continuation, and vertices

The Euclidean continuation uses g_E=I+h_E and positive scalar quadratic action. The dictionary to the supplied Lorentzian fields is h_E00=h_L00, h_E0i=i h_L0i, and h_Eij=-h_Lij. Coefficients are reported in Euclidean form; shift-row signs must not be interpreted as Lorentzian ghosts without this continuation and a constraint analysis.

The functional determinant uses the covariant scalar configuration-space measure, implemented by chi=sqrt(V) phi, V=sqrt(det g_E). This is an explicitly declared measure convention. No extra physical term is added. A different contact/phase-space measure prescription can change local divergent terms; no such cancellation is silently assumed.

Metric amplitudes a exp(ipx), b exp(-ipx) are expanded through ab using polynomial jets. Inverse metric, V, both normalized u choices, P=g_E^-1-u u, and the complete variable-coefficient operator Delta_perp=-V^-1 partial_mu(V P^munu partial_nu) are expanded before the parent bilinear is differentiated. Both derivatives acting on V, P, and the rescaled scalar remain live. The two prescriptions are

\[
u^\mu_{\rm coord}=\delta^\mu_0/\sqrt{g_{00}},\qquad
u^\mu_{\rm normal}=g^{\mu0}/\sqrt{g^{00}}.
\]

Here the displayed u is the preferred vector (not a new independent field). Its normalization residuals are saved. The symbol nu in loop expressions denotes Euclidean frequency, distinct from this vector.

For every metric pair the data include cubic vertices V_A(q,p), quartic vertex V_AB(q;p,-p), and the exact bubble denominator. The polarization is generated as

\[
\Pi_{AB}(p)=\frac12\int\frac{d\nu\,d^3q}{(2\pi)^4}
\left[\frac{V_{AB}(q;p,-p)}{K(q)}-
\frac{V_A(q,p)V_B(q,p)}{K(q)K(q+p)}\right],\quad
K=\nu^2+q^2+\mu^2+\alpha_s q^4.
\]

The complete requested expansion is Pi=M+Zt omega_E²+Zmix omega_E k+Zs k². The scalar basis is `(h00,h0z,hzz,hperp)`, with hxx=hyy=hperp and hperp=(hxx+hyy)/2. All ten independent entries are retained. Exact rotational moments integrate the full sphere. The emitted vertices also specify the unexpanded polarization integral.

### 4.2 Divergent contacts are part of the result

Tadpole and bubble are combined before dividing the rational frequency integrand into a polynomial contact plus a convergent remainder. Only convergent integrals are assigned full finite values. The full frequency integral of a nonzero constant contact is divergent; JSON `null` denotes **undefined**, not zero. The remainder is separately labeled and is not a prescribed renormalized value.

After angular averaging, before radial integration, the nonzero contacts are:

| Entry | Coordinate-stationary | Slice-normal |
|---|---:|---:|
| M_(00,00) | 1/2 | 1/2 |
| M_(0z,0z) | 1+10 alpha_s q²/3 | 1 |
| Zs_(0z,0z) | alpha_s | 0 |

Thus the strict full-frequency integral does not give a finite complete scalar/shift matrix under either choice. The coordinate-stationary choice additionally has a divergent spatial-derivative coefficient. **N4:** unbounded Euclidean nu integration under a spatial-only cutoff contributes to these divergent contacts; the regulator does not bound frequency. The analytic polynomial and its symmetric frequency-cutoff divergence are emitted, as are finite remainders. No mass/kinetic counterterm is supplied.

### 4.3 TT values and cutoff dependence

Both prescriptions give the same exact TT block. For mu/Lambda=0.2, in units hbar=c=Lambda=1 per real scalar:

| alpha_s | Q | Pi_TT(0) | Zt | Zs | Zs/Zt |
|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 0.0036911097405414 | 0.00015606675784066783 | 0.0002654214998430447 | 1.7006920853319685 |
| 0 | 4 | 0.9708087834625398 | 0.0032651709957285937 | 0.005183088831764919 | 1.5873866448480929 |
| 0 | 16 | 248.9767034285709 | 0.053867323812329275 | 0.08473410198366993 | 1.5730148815055074 |
| 0.5 | 1 | 0.005676173315161044 | 0.0002102562854617666 | 0.00032688141634330304 | 1.5546808297569004 |
| 0.5 | 4 | 4.90699318552885 | 0.004685679753549839 | 0.020294455298982196 | 4.331165672090001 |
| 0.5 | 16 | 5008.4347578452835 | 0.03209289550036574 | 1.3877383500258942 | 43.24129463513441 |
| 1 | 1 | 0.0072513739036059776 | 0.00023933559863262944 | 0.00039798801499736386 | 1.66288683033843 |
| 1 | 4 | 6.922860170020168 | 0.004057311002278859 | 0.029498922623760193 | 7.270559887371615 |
| 1 | 16 | 7082.895368229304 | 0.023863335593796893 | 1.969081177118468 | 82.51491789062032 |
| 2 | 1 | 0.00976709022571839 | 0.00026487638318328896 | 0.0005420289016024489 | 2.04634665834808 |
| 2 | 4 | 9.783819553091648 | 0.0033148712001368676 | 0.04252720491243413 | 12.829217892592093 |
| 2 | 16 | 10016.691639823179 | 0.017478813228761048 | 2.7895933850374393 | 159.59855789563662 |

Pi(0) restores dimension hbar c Lambda⁴; derivative coefficients restore hbar c Lambda², with external omega_E expressed as physical frequency/c. Zs/Zt is the requested formal derivative ratio. Nonzero raw algebraic terms, vacuum equilibrium, and the missing finite scalar/shift completion prevent identifying it alone as an established massless graviton speed. Alpha_s=0 under the same spatial cutoff already differs from the separately computed covariant baseline. **N3:** the Q=1 comparison `1.663` versus `1.701` cannot isolate dispersion from cutoff artifacts. The separation appears for Q>=4; its high-Q behavior follows z=2 power counting `Zs~Q³`, `Zt~Q`, hence a ratio scaling as alpha_s Q². The Q=1 number is not presented as a standalone UV-dispersion effect.

### 4.4 Full scalar/shift block, gauge test, and prescription difference

The raw JSON stores full integrand matrices, all finite values, all contact coefficients, and both prescription matrices at every parameter point. The summary stores a convenient numerical example at alpha_s=1, mu=0.2, Q=1. For example, Zt_(0z,0z)=`0.0016051184253216408` for coordinate-stationary and `0` for slice-normal; Zs_(0z,0z) is undefined for the former and `-0.0004210786784758702` for the latter. These are Euclidean coefficients, not a completed Lorentzian ghost classification.

Every exact difference vanishes at alpha_s=0 and every TT difference vanishes identically. The nonzero differences involve h0z only: its mass, temporal and spatial coefficients, and mixed omega k couplings to h00, hzz, hperp. With E=sqrt(q²+mu²+alpha_s q⁴), two finite frequency-integrated differences before radial integration are

\[
\Delta Z_{t,(0z,0z)}(q)=\frac{\alpha_s q^2}{6E},\qquad
\Delta Z_{{\rm mix},(00,0z)}(q)=
\frac{\alpha_s q^2(\alpha_s q^4+3\mu^2+2q^2)}{24E^3}.
\]

The complete exact remaining expressions, including divergent contacts, are in `differences`. They are not compressed into four assumed Lorentz-invariant FP coefficients: the preferred-vector and cutoff structures require a larger operator basis.

The two scalar gauge columns are generated from delta h_mu_nu=p_mu xi_nu+p_nu xi_mu, giving rows `(2 omega,0)`, `(k,omega)`, `(0,2k)`, `(0,0)`. Multiplication by the complete cutoff polarization is emitted and is nonzero. This raw failure mixes nonstationary vacuum tadpoles, cutoff boundary terms, and preferred-vector restrictions; it is not by itself a proof of a physical ghost or a degree-of-freedom count. No gauge-restoring subtraction is introduced.

### 4.5 Independent checks

Frequency integration of each convergent rational remainder is exact. Radial Gauss orders 96 and 192 give maximum finite-coefficient relative change `3.262802711531477e-11` (absolute maximum `1.7462298274040222e-10` on the largest coefficients).

An independent pointwise periodic evaluation of the exact metric parent uses a nonzero-frequency/nonzero-wavevector cosine metric and two scalar harmonics. Matrix inverses/determinants, normalized u, and the variable-coefficient Delta_perp are recomputed numerically with spectral derivatives. This tests the generated vertices for both TT and shift, under both prescriptions. Step halving from 0.001 to 0.0005 reduces the worst shift quadratic residual from `8.821044231943631e-6` to `2.2085558972761987e-6`; the remaining checks are saved in full. No expected physical coefficient is asserted.

## 5. Evidence, figure, and remaining obligations

The six-panel figure compares sharp/PV photon mass terms, off-shell speed coefficients, regulator sensitivity, TT derivative ratios, and the exact divergent prescription difference. It was previously visually inspected and remains unchanged in this fold. Its photon PV panel uses the fixed (10,20) masses and must be read with §3.4. **N5:** the historical `partial_plot` PNG (`d463f964…`) was overwritten by the authorized final PNG (`a78fd057…`). Its old content was not retained; only its hash survives. The manifest preserves that historical record verbatim rather than substituting the final PNG's hash or regenerating the lost render.

The manifest includes exact guarded commands, inputs/artifact hashes, literal stdout/stderr, exit codes, startedUtc, wallSeconds, effective memory/swap/deadline limits, `peak_sampled_bytes`, and the separately sampled kernel high-water mark for every new run. The kernel peak is not conflated with the largest sampled current allocation. All historical attempts remain embedded/pinned. No runtime limit, formal review, or commit was introduced.

Open physical obligations are explicitly outside this closed computational batch: a regulator/measure-independent treatment of local metric terms and vacuum equilibrium, a complete physical constraint analysis of the induced sector, on-shell common-cone comparison, and the covariant baseline's Weinberg–Witten premise escape. B1 has not supplied these by the present calculations. No new physical action term or counterterm was added to supply them.

## 6. Independent review and fold disposition

The existing independent review verdict is literally **`REVISE`**, with this exact scope statement:

> Scope: every computed object I recomputed matches the package, in all six areas, mostly to 10 digits. That covers the foundations, the covariant baseline, sharp and PV SQED, TT and both preferred vectors, the contacts and the prescription differences. The pre-registration is unchanged and no protected file was touched.

The review further states:

> One record-level wording defect (B1 below) changes what may be claimed about the PV photon number, so it must be fixed before commit. It does **not** change the gate outcome: retiring the UV-dispersive Class B is supported, and B1 makes that conclusion stronger.

The full literal report, its SHA-256 and this fold's disposition are embedded in `paper4_stage1b_class_b.json`. B1 is addressed by the new guarded scan and corrected photon interpretation (§3.4); N1 by the gauge/onshell distinction (§3.2); N2 by the conditional vacuum-isotropy statement (§2); N3/N4 by the cutoff/frequency qualifications (§4); N5 by the explicit historical-render loss (§5); N6 by the dimension inventory (§2); N7 by the unaddressed premise obligation (§2). The reviewer's gauge-control source files `gaugetest.py` and `scalar.py` are embedded with hashes in the manifest for provenance; their original stdout files were not available in the review directory. Their N1 numbers therefore remain **review-reported**, rather than newly validated guarded measurements. No reviewer computation was replayed or new formal review launched. The original nine run records and frozen summary are preserved; the new scan/report supersede only the summary's incomplete photon-regulator interpretation. Stop for orchestrator audit with the verdict still `REVISE`; this fold does not issue `SCOPED CLEAR`.
