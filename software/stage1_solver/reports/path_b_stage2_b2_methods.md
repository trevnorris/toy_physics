# Path B Stage B2 — methods, raw comparisons and scope

**Targeted author revision after the user-reported Round-2 verdict `REVISE`; fresh independent Claude Opus Round 3 review pending.**
Base commit: `645cfd8639bcbb47b545465717b967dee47261d7` (`Checkpoint Path B Stage B1 (SCOPED CLEAR)`). B1's literal review verdict is **`SCOPED CLEAR`**, for B1's stated scope only. The user-reported B2 Round-1 verdict is **`REVISE`**; the user reports a narrow Round-2 `REVISE`; no Round-3 verdict is claimed. The preregistration contents were not opened. B2 remains uncommitted.

The deliverable is the dimensional/variational derivation, boosted inertia, uniform-metric scaling, nonlinear self-gravity and live axisymmetric external-metric tests of the unchanged `S_PathB`, using immutable bound B1 profiles and the fixed material pairs `(eta_w, alpha_em)=(1,0.010),(2,0.010)`.

## 1. Normalization and immutable state selection

Write `tau=m_Phi c t`, `r=m_Phi r_physical`, `u=chi/chi_0`, `psi_s=Phi_s/chi_0`, `a_mu=q_e A_bar_mu/(hbar m_Phi)`, and `s=+1,-1`. The dimensionless matter density is

\[
\mathcal L=\tfrac12\partial u\cdot\partial u-\frac{(u^2-1)^2}{8\eta_w^2}
+\sum_s(D_s\psi_s)^*\cdot D_s\psi_s-u^2\sum_s|\psi_s|^2-\frac{F^2}{4\alpha},\quad D_s=\partial+is a.
\]

The dimensional scales are `E0=chi_0²/m_Phi`, `P0=E0/c`, and `beta=chi_0²/(hbar c m_Phi²)`: `E=E0 Ehat`, physical particle number `Q_s=beta Qhat_s`, electric charge `q_e beta(Qhat_+−Qhat_−)`. Thus `E0=beta hbar m_Phi c` and the physical first law is `dE=sum hbar omega_s dQ_s`. `Mhat_ADM` is an energy in units E0; its physical mass is `E0 Mhat_ADM/c²`.

`path_b_b2_foundations.py` records separate `(M,L,T,Q)` density, action, energy, momentum, number, surface-tension and dimensionless targets. In particular `[c⁴ R/G]=[M L⁻¹ T⁻²]`, `[kappa]=[alpha]=[beta]=1`, `[E0]=[M L² T⁻²]`, and the exterior mass and charge terms are dimensionless. B1's separate dimensional/negative-control package is preserved rather than replayed.

State inputs are the committed gzip archives in `path_b_stage1_b1_data/`, not new flat BVP solutions. The higher-EM state is `charged_core`, row 3, strictly before the frequency fold; the partial state is `partial`, row 1, with both species occupied. No return-branch or unbound upper-frequency state is used. The B1 neighbor slopes below are coarse interpolation diagnostics. The fixed-composition charge variations in a constant metric give a more accurate local concavity check via the exact coordinate map; for a partial state this is a ray `Q_s=zeta_s Q_total`, **not** the full two-charge Hessian or an exhaustive survey of every fission channel.

Tables display 12 significant digits; complete binary64/raw symbolic precision is retained in the data archives. Neutral EM fractions are analytically zero; the tiny raw roundoff values are not overwritten.

| state | eta | w+ | w− | Q+ | Q− | E/Q | Rrms | Rwall | fEM |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| neutral | 1 | 0.75 | 0.75 | 79.1826254008 | 79.1826254008 | 0.914367148601 | 2.85126801784 | 2.68295760679 | 1.243178459e-34 |
| charged | 1 | 0.75 | 0.75 | 208.599836265 | 0 | 0.895890573944 | 2.98523768973 | 3.11599860041 | 0.0305285111294 |
| high_em | 1 | 0.66910737722 | 0.75 | 441.484573166 | 0 | 0.79288566315 | 3.37309289272 | 4.28738270289 | 0.0634988391633 |
| partial | 1 | 0.75 | 0.702234244656 | 133.291434418 | 45.2100669928 | 0.900363379457 | 2.88181245439 | 2.86740420881 | 0.00646195188595 |
| secondary_neutral | 2 | 0.75 | 0.75 | 37.4626276907 | 37.4626276907 | 0.911616423548 | 3.12518031755 | 2.5579394517 | 8.44049853216e-33 |
| secondary_charged | 2 | 0.75 | 0.75 | 82.0997424052 | 0 | 0.906883199696 | 3.16695936915 | 2.75586548201 | 0.011267412065 |

Constant-metric fixed-composition variations mapped back to flat coordinates:

| state | d²Eflat/dQtotal² | dQtotal/dweighted wflat |
| --- | --- | --- |
| neutral | -0.00126582605425 | -789.997959547 |
| charged | -0.000672150305938 | -1487.76247093 |
| high_em | -0.000172885220542 | -5784.18442516 |
| partial | -0.00102154059054 | -978.913622488 |
| secondary_neutral | -0.00303928304995 | -329.024965284 |
| secondary_charged | -0.00248443494271 | -402.506011653 |


## 2. B2-A: direct boosted stress and field calculation

For a stationary spherical rest profile let `v_s=w_s−s a`, `G_Phi=f_+'²+f_-'²`, `K=sum v_s² f_s²`, `V_chi=(u²−1)²/(8 eta²)`, and `V_Phi=u² sum f_s²`. The orthonormal rest stresses are

| sector | epsilon | p_r | p_t |
|---|---|---|---|
| chi | `u'²/2+V_chi` | `u'²/2−V_chi` | `−u'²/2−V_chi` |
| Phi | `K+G_Phi+V_Phi` | `K+G_Phi−V_Phi` | `K−G_Phi−V_Phi` |
| EM | `a'²/(2 alpha)` | `−epsilon_EM` | `+epsilon_EM` |

For a boost along z, `Tzz=p_t+(p_r−p_t) mu²`, `T00_lab=gamma²(epsilon+v² Tzz)`, `T0z_lab=gamma² v(epsilon+Tzz)`. On a lab equal-time slice, `z_rest=gamma z_lab` and `d³x_lab=d³x_rest/gamma`. The code integrates these transformed components directly over radial, polar and azimuthal quadrature nodes, separately for all three sectors and both energy and momentum. It does not assign total momentum or energy by the desired Lorentz formula.

The main radial rule has 800 intervals × 8 Gaussian nodes, with 24 polar and 8 azimuthal nodes; the independent refinement uses 1600 × 8, 36 and 12. Cubic Hermite interpolation uses both stored field values and stored derivatives. Speeds are `0.01,0.05,0.10,0.20,0.40`. The rest-frame sphere cutoff becomes an ellipsoid on the lab slice. Both finite-domain quadrature and exterior pieces are retained:

\[
I_{E,tail}=\frac{\alpha Q_{net}^2}{8\pi R},\quad
E_{EM,tail}(v)=\gamma(1+v^2/3)I_{E,tail},\quad
P_{EM,tail}(v)=\tfrac43\gamma v I_{E,tail}.
\]

The nonzero EM spatial stress gives `P_EM/(gamma v)=4 E_EM/3`. The matter sectors supply the compensating stress; only the complete, isolated total obeys `P/(gamma v)=E_rest`. `integral Tzz_sector` is measured separately and is not silently set to zero. The independent R2 supplement differentiates the pulled-back covariant 4-potential and separately computes `J^T F_rest J`; the full tensor residual vanishes. It supersedes the old boost script’s tautological numerical subtraction as evidence. The covariant field-strength transformation gives `E_perp=gamma E_perp_rest`, `E_parallel=E_parallel_rest`, and `B_phi=v E_rho` dimensionlessly. With `E_phys=c F_0i`, `B_phys=−curl A_cov`, this is `B_phys=(v_phys/c²) cross E_phys`.

| state | v | Echi | EPhi | EEM | Pchi | PPhi | PEM | E/(γE0) | P/(γvE0) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| neutral | 0.01 | 26.0293664903 | 118.781857066 | 1.80032416259e-32 | 0.0623312982785 | 1.38578093728 | 2.40035220505e-34 | 1 | 1 |
| neutral | 0.05 | 26.0130883543 | 118.972239531 | 1.80393060779e-32 | 0.312031191247 | 6.93723520298 | 1.20161905598e-33 | 1 | 1 |
| neutral | 0.1 | 25.9622096553 | 119.571268873 | 1.81527389335e-32 | 0.626421795002 | 13.9269260577 | 2.41232411076e-33 | 1 | 1 |
| neutral | 0.2 | 25.7585847466 | 122.031361343 | 1.86179230342e-32 | 1.27226868002 | 28.2857205379 | 4.89945343006e-33 | 1 | 1 |
| neutral | 0.4 | 24.9450199911 | 133.049078146 | 2.06890573329e-32 | 2.72022485976 | 60.4774143948 | 1.04754720673e-32 | 1 | 1 |
| charged | 0.01 | 36.137030266 | 145.049217771 | 5.7057238275 | 0.0839015531585 | 1.70894438358 | 0.0760737819073 | 0.999999999977 | 0.999999999982 |
| charged | 0.05 | 36.1137980363 | 145.285717553 | 5.71715364704 | 0.420012133592 | 8.55499510698 | 0.380826221285 | 0.999999999977 | 0.999999999982 |
| charged | 0.1 | 36.0411742241 | 146.02982931 | 5.75310364763 | 0.843200173662 | 17.1746784984 | 0.764532046196 | 0.999999999977 | 0.999999999982 |
| charged | 0.2 | 35.7503718915 | 149.085377297 | 5.90053331963 | 1.71254764841 | 34.8819369271 | 1.55277192622 | 0.999999999977 | 0.999999999982 |
| charged | 0.4 | 34.5856547953 | 162.763075264 | 6.55693290384 | 3.66158089078 | 74.5807182677 | 3.31996602726 | 0.999999999978 | 0.999999999982 |
| high_em | 0.01 | 76.8715448371 | 250.963330237 | 22.2294171442 | 0.162016323327 | 3.04224424966 | 0.296382349177 | 1 | 0.999999999998 |
| high_em | 0.05 | 76.8181688932 | 251.393052738 | 22.2739475551 | 0.811055565429 | 15.229509468 | 1.48369342582 | 1 | 0.999999999998 |
| high_em | 0.1 | 76.6512582489 | 252.744993135 | 22.4140082351 | 1.62824389803 | 30.5741763181 | 2.97860574553 | 1 | 0.999999999998 |
| high_em | 0.2 | 75.9819987291 | 258.294616711 | 22.9883920955 | 3.30697898992 | 62.0964456496 | 6.04957686723 | 1 | 0.999999999998 |
| high_em | 0.4 | 73.2842199812 | 283.102423102 | 25.54571534 | 7.0706184946 | 132.767785461 | 12.9345394126 | 1 | 0.999999999998 |
| partial | 0.01 | 30.0373349969 | 129.648289468 | 1.03862699961 | 0.0714501588922 | 1.52194445734 | 0.0138478983982 | 1.00000000002 | 1.00000000001 |
| partial | 0.05 | 30.0184353048 | 129.858344882 | 1.04070759789 | 0.357680311652 | 7.61887133993 | 0.069322737578 | 1.00000000002 | 1.00000000001 |
| partial | 0.1 | 29.959360982 | 130.519261004 | 1.04725166528 | 0.718065209976 | 15.2953524985 | 0.139169656516 | 1.00000000002 | 1.00000000001 |
| partial | 0.2 | 29.7229085898 | 133.233302868 | 1.07408865258 | 1.45839733572 | 31.0650077776 | 0.282654908573 | 1.00000000002 | 1.00000000001 |
| partial | 0.4 | 28.7776678282 | 145.384524357 | 1.19357468999 | 3.11818466517 | 66.4197804692 | 0.604341615184 | 1.00000000001 | 1.00000000001 |
| secondary_neutral | 0.01 | 12.1089784413 | 56.1975303142 | 5.76559472129e-31 | 0.0432105717394 | 0.639854515812 | 7.68720338828e-33 | 1.00000000001 | 1 |
| secondary_neutral | 0.05 | 12.1048215272 | 56.2838111038 | 5.7771444754e-31 | 0.216312615759 | 3.20311901577 | 3.84822279793e-32 | 1.00000000001 | 1 |
| secondary_neutral | 0.1 | 12.0918800105 | 56.5553117002 | 5.81347170396e-31 | 0.434260871498 | 6.43045829952 | 7.72554379264e-32 | 1.00000000001 | 1 |
| secondary_neutral | 0.2 | 12.0408948592 | 57.6706578692 | 5.96244837447e-31 | 0.881987999421 | 13.0603225462 | 1.5690653617e-31 | 1.00000000001 | 1 |
| secondary_neutral | 0.4 | 11.8525288185 | 62.6722558128 | 6.62573564393e-31 | 1.88576966462 | 27.9241441877 | 3.35480285769e-31 | 1.00000000001 | 1 |
| secondary_charged | 0.01 | 13.7187855737 | 59.9008308418 | 0.83898369441 | 0.0487476868533 | 0.684652237853 | 0.0111860763896 | 1 | 0.999999999999 |
| secondary_charged | 0.05 | 13.7140261756 | 59.9934300123 | 0.840664363246 | 0.244031477275 | 3.42737692407 | 0.0559976261945 | 1 | 0.999999999999 |
| secondary_charged | 0.1 | 13.6992076117 | 60.2848088511 | 0.845950539937 | 0.489908189693 | 6.88066983414 | 0.112418676404 | 1 | 0.999999999999 |
| secondary_charged | 0.2 | 13.640805945 | 61.4817558111 | 0.867628962276 | 0.995008236953 | 13.9747064956 | 0.228323411125 | 1 | 0.999999999999 |
| secondary_charged | 0.4 | 13.4246234243 | 66.848159979 | 0.964147574958 | 2.12741709697 | 29.8791793069 | 0.48817598732 | 1 | 0.999999999999 |

Electromagnetic box/tail accounting and inertial sector weights:

| state | v | EEM box | EEM tail | PEM box | PEM tail | PEM/(γv) | Pmatter/(γv) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| neutral | 0.01 | 1.63960534563e-32 | 1.60718816961e-33 | 2.18606759192e-34 | 2.14284613127e-35 | 2.40023218444e-32 | 144.803982813 |
| neutral | 0.05 | 1.64288983569e-32 | 1.61040772094e-33 | 1.09434793385e-33 | 1.07271122128e-34 | 2.40023218444e-32 | 144.803982813 |
| neutral | 0.1 | 1.65322048171e-32 | 1.62053411636e-33 | 2.19697073982e-33 | 2.15353370945e-34 | 2.40023218444e-32 | 144.803982813 |
| neutral | 0.2 | 1.69558609309e-32 | 1.66206210332e-33 | 4.46206866603e-33 | 4.37384764031e-34 | 2.40023218444e-32 | 144.803982813 |
| neutral | 0.4 | 1.88421006083e-32 | 1.84695672461e-33 | 9.54030410545e-33 | 9.35167961829e-34 | 2.40023218444e-32 | 144.803982813 |
| charged | 0.01 | 5.45836568057 | 0.247358146929 | 0.0727757832148 | 0.00329799869243 | 7.60699781231 | 179.27562922 |
| charged | 0.05 | 5.46929998735 | 0.247853659693 | 0.364316402155 | 0.0165098191302 | 7.60699781231 | 179.27562922 |
| charged | 0.1 | 5.50369146078 | 0.249412186848 | 0.731387569539 | 0.0331444766576 | 7.60699781231 | 179.27562922 |
| charged | 0.2 | 5.64472966843 | 0.255803651204 | 1.4854551759 | 0.067316750317 | 7.60699781231 | 179.27562922 |
| charged | 0.4 | 6.27267260284 | 0.284260301001 | 3.17603676093 | 0.14392926633 | 7.60699781231 | 179.27562922 |
| high_em | 0.01 | 21.4538357223 | 0.775581421902 | 0.286041608243 | 0.010340740934 | 29.6367529689 | 320.410035595 |
| high_em | 0.05 | 21.496812473 | 0.777135082044 | 1.43192755857 | 0.0517658672469 | 29.6367529689 | 320.410035595 |
| high_em | 0.1 | 21.6319864545 | 0.782021780633 | 2.87468258531 | 0.103923160217 | 29.6367529689 | 320.410035595 |
| high_em | 0.2 | 22.186330138 | 0.802061957497 | 5.83850793105 | 0.211068936183 | 29.6367529689 | 320.410035595 |
| high_em | 0.4 | 24.654428713 | 0.891286627014 | 12.4832550445 | 0.451284368108 | 29.6367529689 | 320.410035595 |
| partial | 0.01 | 0.99452417666 | 0.0441028229508 | 0.0132598803594 | 0.000588018038743 | 1.3847205986 | 159.331494451 |
| partial | 0.05 | 0.996516427286 | 0.0441911706036 | 0.0663791125586 | 0.00294362501939 | 1.3847205986 | 159.331494451 |
| partial | 0.1 | 1.00278261643 | 0.0444690488463 | 0.133260148363 | 0.00590950815234 | 1.3847205986 | 159.331494451 |
| partial | 0.2 | 1.02848003496 | 0.045608617623 | 0.270652640778 | 0.0120022677955 | 1.3847205986 | 159.331494451 |
| partial | 0.4 | 1.14289238224 | 0.0506823077494 | 0.57867968721 | 0.0256619279744 | 1.3847205986 | 159.331494451 |
| secondary_neutral | 0.01 | 5.47859683386e-31 | 2.8699788743e-32 | 7.30455229341e-33 | 3.8265109487e-34 | 7.6868190185e-31 | 68.3030933443 |
| secondary_neutral | 0.05 | 5.48957166809e-31 | 2.87572807311e-32 | 3.65666722271e-32 | 1.91555575228e-33 | 7.6868190185e-31 | 68.3030933443 |
| secondary_neutral | 0.1 | 5.52409061176e-31 | 2.89381092207e-32 | 7.34098420167e-32 | 3.84559590973e-33 | 7.6868190185e-31 | 68.3030933443 |
| secondary_neutral | 0.2 | 5.66565157031e-31 | 2.96796804164e-32 | 1.49096093956e-31 | 7.81044221485e-33 | 7.6868190185e-31 | 68.3030933443 |
| secondary_neutral | 0.4 | 6.2959219431e-31 | 3.29813700824e-32 | 3.18780857879e-31 | 1.66994278898e-32 | 7.6868190185e-31 | 68.3030933443 |
| secondary_charged | 0.01 | 0.800667542949 | 0.0383161514608 | 0.0106752113989 | 0.000510864990645 | 1.11855170718 | 73.3363253793 |
| secondary_charged | 0.05 | 0.802271456108 | 0.0383929071381 | 0.0534402302153 | 0.00255739597922 | 1.11855170718 | 73.3363253793 |
| secondary_charged | 0.1 | 0.807316214583 | 0.0386343253541 | 0.107284546788 | 0.00513412961517 | 1.11855170718 | 73.3363253793 |
| secondary_charged | 0.2 | 0.828004589417 | 0.0396243728596 | 0.217895944583 | 0.010427466542 | 1.11855170718 | 73.3363253793 |
| secondary_charged | 0.4 | 0.920115223961 | 0.0440323509966 | 0.465881126056 | 0.0222948612641 | 1.11855170718 | 73.3363253793 |

Quadrature refinement (sector discrepancies divided by total rest energy):

| state | max ΔE/E0 | max Δinertia/E0 | max E ratio error | max P ratio error |
| --- | --- | --- | --- | --- |
| neutral | 3.00657300026e-12 | 1.97179999743e-12 | 4.48641124251e-12 | 1.31739064102e-12 |
| charged | 1.67113591395e-11 | 1.07522828023e-11 | 2.32186492255e-11 | 1.78672632245e-11 |
| high_em | 2.92980537628e-12 | 1.87639403187e-12 | 2.58482124593e-12 | 2.13540296556e-12 |
| partial | 1.28049253513e-11 | 8.40150803213e-12 | 1.58613122636e-11 | 7.96385180024e-12 |
| secondary_neutral | 1.34466463417e-12 | 8.99217166776e-13 | 6.3840044362e-12 | 2.54352094942e-13 |
| secondary_charged | 1.31928502191e-12 | 8.8411206859e-13 | 2.90079071874e-12 | 1.46349599106e-12 |


## 3. B2-B: constant metric and fixed charges

For `ds²=A² d tau²−B² d x²`, use proper coordinates `T=A tau`, `X=B x`. A fixed-charge solution maps as

\[
u(r)=u_0(Br),\quad f_s(r)=f_{s0}(Br),\quad a(r)=A a_0(Br),\quad w_s=A w_{s0}.
\]

The coordinate radial equations are

\[
\Delta u=B^2\left[\frac{u(u^2-1)}{2\eta^2}+2u\sum f_s^2\right],\quad
\Delta f_s=B^2[u^2-(w_s-sa)^2/A^2]f_s,\quad
\Delta a=-2\alpha B^2\sum_s s(w_s-sa)f_s^2.
\]

`Qhat_s=8 pi integral r² B³/A (w_s−s a) f_s² dr`. The coordinate Hamiltonian sectors are

\[
I_G=\int AB\,[u'^2/2+\sum f_s'^2]d^3x,\quad
I_V=\int AB^3 Vd^3x,\quad I_K=\int B^3K/A\,d^3x,\quad
I_E=\int B a'^2/(2\alpha A)\,d^3x.
\]

All four scale by A at fixed conserved charges. Consequently `E_coord=A E_flat`, `R_coord=R_flat/B`, `f_EM` is unchanged and `c_local=A/B`. The exterior coordinate energy is `(A/B) alpha Qnet²/(8 pi R_coord)`. A coordinate surface-energy coefficient, defined either as energy per coordinate area or as `E_chi/(4 pi R_wall²)`, scales as `A B²`. The isolated planar chi kink gives proper reference tension `2/(3 eta)` in units `chi_0² m_Phi`; it is not an extra soliton surface term.

There is no unique exponent depending only on `c_local` when A and B vary independently:

| metric path | a_E | p_R for R_coord | surface exponent: s_cov (isotropic), s_sigma (otherwise) |
|---|---:|---:|---:|
| `A=e^(−U), B=e^U` | 1/2 | 1/2 | −1/2 |
| lapse only `A=e^(−U), B=1` | 1 | 0 | 1 |
| space only `A=1, B=e^U` | 0 | 1 | −2 |


Notation: `p_R` denotes the coordinate-radius scaling exponent. It is distinct from Paper 4’s rim dimension `p`. On the isotropic GR-like path, `A B²=c_local^(−1/2)`, so `s_cov=−1/2`, matching the supplied Paper 4 relation `s_cov=(1−p)/2` for a two-dimensional wall, `p=2`. The non-isotropic lapse-only and space-only surface exponents are named `s_sigma`. No locked-paper content was changed or consulted for this supplied comparison.

The numerical solves treat occupied frequencies as unknown eigenparameters and integrate separate charge fields, imposing the B1 values at the outer boundary. They start from the unscaled B1 profiles, not the exact mapped result. There are 54 independent fixed-charge probes (six states × three metric paths × three U values), plus six deliberately fixed-coordinate-frequency preparations at `U=0.01`. The latter change Q; they are an ablation of the preparation protocol, not a modification of the action. An additional 18 constant-metric solutions at `(A,B)=(0.999,1.001)`, charge factors `0.999,1,1.001`, measure the fixed-composition curvature and first law.

| state | path | U | E/(AEflat) | R/(Rflat/B) | w+/(Aw+flat) | fEM−fEMflat |
| --- | --- | --- | --- | --- | --- | --- |
| neutral | GR_like | 0.0001 | 1 | 1 | 1 | 1.5826551089e-34 |
| neutral | GR_like | 0.001 | 1 | 1 | 1 | 1.46927738145e-34 |
| neutral | GR_like | 0.01 | 1 | 1 | 1 | 1.39554002055e-34 |
| neutral | lapse_only | 0.0001 | 1 | 1 | 1 | 1.8143705101e-34 |
| neutral | lapse_only | 0.001 | 1 | 1 | 1 | 1.91008734936e-34 |
| neutral | lapse_only | 0.01 | 1 | 1 | 1 | 1.49904542331e-34 |
| neutral | space_only | 0.0001 | 1 | 1 | 1 | 1.53289391351e-34 |
| neutral | space_only | 0.001 | 1 | 1 | 1 | 1.78688846011e-34 |
| neutral | space_only | 0.01 | 1 | 1 | 1 | 1.8760941358e-34 |
| charged | GR_like | 0.0001 | 1 | 1 | 1 | 1.12479470182e-14 |
| charged | GR_like | 0.001 | 1 | 1 | 1 | 1.0977330156e-14 |
| charged | GR_like | 0.01 | 1 | 1 | 1 | 4.17027523625e-15 |
| charged | lapse_only | 0.0001 | 1 | 1 | 1 | 1.12687636999e-14 |
| charged | lapse_only | 0.001 | 1 | 1 | 1 | 1.1265294253e-14 |
| charged | lapse_only | 0.01 | 1 | 1 | 1 | 1.12722331469e-14 |
| charged | space_only | 0.0001 | 1 | 1 | 1 | 1.12479470182e-14 |
| charged | space_only | 0.001 | 1 | 1 | 1 | 1.09807996029e-14 |
| charged | space_only | 0.01 | 1 | 1 | 1 | 4.1737446832e-15 |
| high_em | GR_like | 0.0001 | 1 | 0.999999999999 | 1 | 4.46281900324e-13 |
| high_em | GR_like | 0.001 | 1 | 0.999999999999 | 1 | 4.43797776306e-13 |
| high_em | GR_like | 0.01 | 1 | 0.999999999998 | 1 | 4.4263204213e-13 |
| high_em | lapse_only | 0.0001 | 1 | 0.999999999999 | 1 | 4.47183956531e-13 |
| high_em | lapse_only | 0.001 | 1 | 0.999999999999 | 1 | 4.47183956531e-13 |
| high_em | lapse_only | 0.01 | 1 | 0.999999999999 | 1 | 4.47170078743e-13 |
| high_em | space_only | 0.0001 | 1 | 0.999999999999 | 1 | 4.46295778112e-13 |
| high_em | space_only | 0.001 | 1 | 0.999999999999 | 1 | 4.43783898518e-13 |
| high_em | space_only | 0.01 | 1 | 0.999999999998 | 1 | 4.42618164342e-13 |
| partial | GR_like | 0.0001 | 1 | 1 | 1 | 2.22218077273e-15 |
| partial | GR_like | 0.001 | 1 | 1 | 1 | 2.17707796235e-15 |
| partial | GR_like | 0.01 | 1 | 1 | 1 | 8.90780504914e-16 |
| partial | lapse_only | 0.0001 | 1 | 1 | 1 | 2.22825230489e-15 |
| partial | lapse_only | 0.001 | 1 | 1 | 1 | 2.22825230489e-15 |
| partial | lapse_only | 0.01 | 1 | 1 | 1 | 2.22911966663e-15 |
| partial | space_only | 0.0001 | 1 | 1 | 1 | 2.22478285794e-15 |
| partial | space_only | 0.001 | 1 | 1 | 1 | 2.17447587714e-15 |
| partial | space_only | 0.01 | 1 | 1 | 1 | 8.89045781438e-16 |
| secondary_neutral | GR_like | 0.0001 | 0.999999999997 | 1 | 1 | 1.00103991388e-33 |
| secondary_neutral | GR_like | 0.001 | 0.999999999996 | 0.999999999999 | 1 | 8.9154745119e-34 |
| secondary_neutral | GR_like | 0.01 | 0.999999999997 | 0.999999999999 | 1 | 8.69823744155e-34 |
| secondary_neutral | lapse_only | 0.0001 | 0.999999999997 | 1 | 1 | 8.10889781555e-34 |
| secondary_neutral | lapse_only | 0.001 | 0.999999999997 | 1 | 1 | 9.42947479361e-34 |
| secondary_neutral | lapse_only | 0.01 | 0.999999999997 | 1 | 1 | 7.62168674422e-34 |
| secondary_neutral | space_only | 0.0001 | 0.999999999997 | 1 | 1 | 7.29976755962e-34 |
| secondary_neutral | space_only | 0.001 | 0.999999999996 | 0.999999999999 | 1 | 9.03255718864e-34 |
| secondary_neutral | space_only | 0.01 | 0.999999999997 | 0.999999999999 | 1 | 5.74689039496e-34 |
| secondary_charged | GR_like | 0.0001 | 0.999999999997 | 1 | 1 | -9.31442423191e-14 |
| secondary_charged | GR_like | 0.001 | 0.999999999997 | 1 | 1 | -8.78429273765e-14 |
| secondary_charged | GR_like | 0.01 | 0.999999999998 | 0.999999999999 | 1 | -7.32695154548e-14 |
| secondary_charged | lapse_only | 0.0001 | 0.999999999997 | 1 | 1 | -9.5173868786e-14 |
| secondary_charged | lapse_only | 0.001 | 0.999999999997 | 1 | 1 | -9.51790729564e-14 |
| secondary_charged | lapse_only | 0.01 | 0.999999999997 | 1 | 1 | -9.51773382329e-14 |
| secondary_charged | space_only | 0.0001 | 0.999999999997 | 1 | 1 | -9.31494464895e-14 |
| secondary_charged | space_only | 0.001 | 0.999999999997 | 1 | 1 | -8.78481315469e-14 |
| secondary_charged | space_only | 0.01 | 0.999999999998 | 0.999999999999 | 1 | -7.32695154548e-14 |

Raw coordinate energy sectors at the largest GR-like probe (`U=0.01`):

| state | Igrad | Ipot | Ikin | IE box | IE tail | Q+ | Q− |
| --- | --- | --- | --- | --- | --- | --- | --- |
| neutral | 38.6565621587 | 45.9105381161 | 58.7960588354 | 3.62542692894e-32 | 1.5752324337e-33 | 79.1826254007 | 79.1826254007 |
| charged | 50.8433885648 | 56.7331378076 | 71.7981072656 | 5.30906429775 | 0.339415891936 | 208.599836265 | 0 |
| high_em | 103.160094139 | 97.1730207317 | 124.22425319 | 20.4860757026 | 1.52032105992 | 441.484573166 | 0 |
| partial | 44.0947537891 | 49.819292869 | 64.1748085322 | 0.967690502196 | 0.060516296611 | 133.291434418 | 45.2100669928 |
| secondary_neutral | 17.9829956012 | 21.8230693709 | 27.8174012377 | 5.90215453013e-31 | 3.93808108426e-32 | 37.4626276906 | 37.4626276906 |
| secondary_charged | 19.9584336115 | 23.2745414501 | 29.6504971709 | 0.777990413253 | 0.0525760355379 | 82.0997424049 | 0 |

Fixed-coordinate-frequency ablation (relative changes, not percentages):

| state | ΔQ+/Q+ | ΔQ−/Q− | E scaling residual | R scaling residual |
| --- | --- | --- | --- | --- |
| neutral | -0.036621188244 | -0.036621188244 | -0.0301877539316 | 9.87065134923e-05 |
| charged | -0.0514681443285 | — | -0.0433002249902 | -0.00470101860516 |
| high_em | -0.0807363276682 | — | -0.0684649833146 | -0.017524422308 |
| partial | -0.0223276180395 | -0.0801947710239 | -0.0298780277683 | -0.000770120771453 |
| secondary_neutral | -0.0323656209695 | -0.0323656209695 | -0.0267604673928 | 0.00210240016183 |
| secondary_charged | -0.0359795213621 | — | -0.0299035549867 | 0.000729964031106 |


## 4. B2-C: Einstein–matter equations and signs

Using the Ricci convention given in the instruction, the reduced Einstein–Hilbert density is `−R_MTW/(2 kappa)`. Direct metric variation in SymPy gives `G^mu_nu=+kappa T^mu_nu`: both lapse and radial-metric Euler residuals vanish identically. This sign is an input convention verified against the literal action, not a fitted choice.

Let `N=e^nu`, `F=e^(−2 lambda)=1−kappa m/(4 pi r)`, `G=u'²/2+sum f_s'²`, `K=sum v_s² f_s²`, `V=V_chi+u² sum f_s²`. Then

\[
\epsilon=FG+K/N^2+V+F a'^2/(2\alpha N^2),\quad
p_r=FG+K/N^2-V-F a'^2/(2\alpha N^2),\quad
p_t=-FG+K/N^2-V+F a'^2/(2\alpha N^2).
\]

The exact spherical equations are

\[
\begin{aligned}
m'&=4\pi r^2\epsilon,&
\nu'&=\frac{\kappa(m+4\pi r^3p_r)}{8\pi r^2F},&
\lambda'&=\frac{\kappa(rm'-m)}{8\pi r^2F},\\
u''+(2/r+\nu'-\lambda')u'&=F^{-1}V_u,\\
f_s''+(2/r+\nu'-\lambda')f_s'&=F^{-1}[u^2-v_s^2/N^2]f_s,\\
a''+(2/r-\nu'-\lambda')a'&=-2\alpha F^{-1}\sum_s s v_sf_s^2,\\
q_s'&=8\pi r^2v_sf_s^2/(N\sqrt F),&
K_{vol}'&=4\pi r^2N(\epsilon+p_r+2p_t)/\sqrt F.
\end{aligned}
\]

Regularity sets scalar/gauge derivatives and the mass, charge and Komar integrals to zero at the origin. The exact Coulomb Robin condition is `R a'(R)+a(R)=0`. `nu(R)=log F(R)/2` fixes the asymptotic lapse using the vacuum exterior; no arbitrary post-solve lapse shift is used. Scalar asymptotic Robin conditions are numerical truncations, not exact nonlinear exterior equations. Their raw boundary amplitudes, volume-versus-surface checks and independent box results are retained.

With `C=alpha Qnet/(4 pi)` and `D=alpha Qnet²/(8 pi)`, the Reissner–Nordström exterior is

\[
a=C/r,\quad m(r)=M_{ADM}-D/r,\quad
N^2=F=1-\frac{\kappa M_{ADM}}{4\pi r}+\frac{\kappa D}{4\pi r^2}.
\]

All mixed Einstein residuals and the Maxwell flux derivative vanish in SymPy. The two finite-box mass corrections are different:

\[
M_{ADM}=m(R)+D/R,\qquad
M_{Komar}=K_{vol}(R)+2D/R,
\quad K_{surf}(R)=\frac{N}{\sqrt F}[m+4\pi R^3p_r].
\]

`K_surf=M_ADM−2D/R` in the exact exterior. The raw interior volume integral, independently evaluated surface expression and both tails appear separately below. Exterior ODE integration from R to 6R followed by an RN fit is an additional check; it is conditional on the imposed vacuum outer model, not independent evidence that matter is exactly zero at R. The residual scalar boundary fields quantify that approximation.

For the first law, put `H=N/sqrt(F)` and

\[
\mathcal B=4\pi r^2N\sqrt F\,[u'\delta u+2\sum_s f_s'\delta f_s].
\]

Linearizing the mass constraint, charge equations and Maxwell flux, and using the matter equations, yields the exact local identity verified by `path_b_b2_variation.py`:

\[
\frac{d}{dr}\left[H\delta m-\mathcal B-\sum_s w_s\delta q_s+a\delta(q_+-q_-)\right]=0.
\]

The origin boundary vanishes. At infinity, `H→1`, `a→0`, `B→0`, so `delta M_ADM=sum_s w_s^infinity delta Qhat_s`. At finite R, the variation of the ADM tail is `alpha Qnet delta Qnet/(4 pi R)` and is retained. This is a variation at fixed material parameters, kappa, asymptotic lapse and gauge.


`M_Komar=M_ADM` is an exact identity for the complete stationary covariant solution and its asymptotically normalized exterior. The numerical comparison tests internal Einstein/matter/stress consistency. No separate boost of the self-gravitating solution at `kappa>0` was performed, so it is not an independent measurement of `M_in` there. The finite-coupling ratio `M_ADM/E_flat<1` is physical gravitational self-binding at unchanged charges.

Numerics: adaptive `solve_bvp`, tolerance `2e-9`, singular-origin matrix entries `−2` in all radial derivative equations, initial mesh 1001 nodes, maximum 25000. Charge and mass variables are scaled internally by the B1 charge and energy, without changing their equations. Six fixed-charge states are solved at `kappa=1e-6,1e-5,1e-4,1e-3,0.01,0.03`. The last two values extend the requested sample to a genuinely mild compactness range; there is no material retuning.

The independent discretization is two-point trapezoidal finite differences on uniform radial grids, with frequencies promoted to constant fields. A sparse complex-step Newton Jacobian is assembled independently of `solve_bvp`. At the origin the regular second derivative equals its source divided by three. `N=600,1200` demonstrates second-order convergence. These discrepancies, not the much smaller collocation identities, set the demonstrated independent numerical accuracy.

| state | kappa | m(R) | Kvol(R) | Ksurface(R) | ADM tail | Komar tail | MADM | MKomar/MADM | MADM/Eflat |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| neutral | 1e-06 | 144.803821831 | 144.803821831 | 144.803821831 | 1.60705423972e-33 | 3.21410847943e-33 | 144.803821831 | 0.999999999996 | 0.999998888279 |
| neutral | 1e-05 | 144.802372987 | 144.802372986 | 144.802372987 | 1.60705423972e-33 | 3.21410847943e-33 | 144.802372987 | 0.999999999996 | 0.999988882721 |
| neutral | 0.0001 | 144.787883653 | 144.787883653 | 144.787883653 | 0 | 0 | 144.787883653 | 0.999999999996 | 0.999888821016 |
| neutral | 0.001 | 144.642901551 | 144.642901551 | 144.642901551 | 1.60705423972e-33 | 3.21410847943e-33 | 144.642901551 | 0.999999999996 | 0.998887590946 |
| charged | 1e-06 | 186.536116215 | 186.189843666 | 186.189843667 | 0.346272547779 | 0.692545095558 | 186.882388762 | 0.999999999995 | 0.999998725009 |
| charged | 1e-05 | 186.53397174 | 186.187699191 | 186.187699192 | 0.346272547779 | 0.692545095558 | 186.880244288 | 0.999999999995 | 0.999987250029 |
| charged | 0.0001 | 186.512526001 | 186.166253452 | 186.166253453 | 0.346272547779 | 0.692545095558 | 186.858798548 | 0.999999999995 | 0.999872494902 |
| charged | 0.001 | 186.297968795 | 185.951696247 | 185.951696248 | 0.346272547779 | 0.692545095559 | 186.644241343 | 0.999999999995 | 0.998724409557 |
| high_em | 1e-06 | 348.495078236 | 346.944044651 | 346.944044653 | 1.5510335826 | 3.10206716521 | 350.046111818 | 0.999999999993 | 0.999998066698 |
| high_em | 1e-05 | 348.488987497 | 346.937953912 | 346.937953914 | 1.5510335826 | 3.10206716521 | 350.04002108 | 0.999999999993 | 0.999980666912 |
| high_em | 0.0001 | 348.428078377 | 346.877044792 | 346.877044794 | 1.5510335826 | 3.10206716521 | 349.979111959 | 0.999999999993 | 0.999806664116 |
| high_em | 0.001 | 347.818812717 | 346.267779132 | 346.267779134 | 1.5510335826 | 3.10206716521 | 349.369846299 | 0.999999999993 | 0.998066137763 |
| partial | 1e-06 | 160.654283398 | 160.59254459 | 160.592544591 | 0.061738806896 | 0.123477613792 | 160.716022205 | 0.999999999995 | 0.999998800101 |
| partial | 1e-05 | 160.652547796 | 160.590808989 | 160.590808989 | 0.061738806896 | 0.123477613792 | 160.714286603 | 0.999999999995 | 0.999988000931 |
| partial | 0.0001 | 160.635190806 | 160.573451998 | 160.573451999 | 0.061738806896 | 0.123477613792 | 160.696929613 | 0.999999999995 | 0.999880003176 |
| partial | 0.001 | 160.461523234 | 160.399784426 | 160.399784427 | 0.061738806896 | 0.123477613792 | 160.523262041 | 0.999999999995 | 0.998799417924 |
| secondary_neutral | 1e-06 | 68.3030606656 | 68.3030606653 | 68.3030606656 | 3.25428483543e-32 | 6.50856967085e-32 | 68.3030606656 | 0.999999999996 | 0.999999521563 |
| secondary_neutral | 1e-05 | 68.3027665533 | 68.3027665531 | 68.3027665533 | 4.01763559929e-32 | 8.03527119858e-32 | 68.3027665533 | 0.999999999996 | 0.999995215576 |
| secondary_neutral | 0.0001 | 68.2998253291 | 68.2998253288 | 68.2998253291 | 3.25428483543e-32 | 6.50856967085e-32 | 68.2998253291 | 0.999999999996 | 0.999952154213 |
| secondary_neutral | 0.001 | 68.2704028974 | 68.2704028971 | 68.2704028974 | 4.01763559929e-32 | 8.03527119858e-32 | 68.2704028974 | 0.999999999996 | 0.999521391414 |
| secondary_charged | 1e-06 | 74.401201583 | 74.3475634408 | 74.3475634411 | 0.0536381419093 | 0.107276283819 | 74.4548397249 | 0.999999999996 | 0.999999498197 |
| secondary_charged | 1e-05 | 74.4008653242 | 74.3472271821 | 74.3472271823 | 0.0536381419093 | 0.107276283819 | 74.4545034661 | 0.999999999996 | 0.999994981921 |
| secondary_charged | 0.0001 | 74.3975026318 | 74.3438644896 | 74.3438644899 | 0.0536381419093 | 0.107276283819 | 74.4511407737 | 0.999999999996 | 0.999949817754 |
| secondary_charged | 0.001 | 74.3638652115 | 74.3102270693 | 74.3102270696 | 0.0536381419093 | 0.107276283819 | 74.4175033534 | 0.999999999996 | 0.999498035124 |
| neutral | 0.01 | 143.184004903 | 143.184004902 | 143.184004903 | 0 | 0 | 143.184004903 | 0.999999999996 | 0.988812614964 |
| neutral | 0.03 | 139.878234667 | 139.878234667 | 139.878234667 | 1.60705423972e-33 | 3.21410847943e-33 | 139.878234667 | 0.999999999998 | 0.965983337959 |
| charged | 0.01 | 184.142119219 | 183.79584667 | 183.795846671 | 0.346272547779 | 0.692545095559 | 184.488391767 | 0.999999999995 | 0.987188561573 |
| charged | 0.03 | 179.277446349 | 178.931173801 | 178.931173802 | 0.346272547779 | 0.692545095558 | 179.623718897 | 0.999999999996 | 0.961157929691 |
| high_em | 0.01 | 341.707247137 | 340.156213552 | 340.156213554 | 1.5510335826 | 3.10206716521 | 343.258280719 | 0.999999999993 | 0.980606855806 |
| high_em | 0.03 | 327.966741198 | 326.415707614 | 326.415707616 | 1.55103358261 | 3.10206716521 | 329.517774781 | 0.999999999995 | 0.94135351486 |
| partial | 0.01 | 158.714815243 | 158.653076435 | 158.653076436 | 0.061738806896 | 0.123477613792 | 158.77655405 | 0.999999999995 | 0.987931143117 |
| partial | 0.03 | 154.761668696 | 154.699929889 | 154.699929889 | 0.061738806896 | 0.123477613792 | 154.823407503 | 0.999999999996 | 0.963334082108 |
| secondary_neutral | 0.01 | 67.9751509809 | 67.9751509806 | 67.9751509809 | 4.01763559929e-32 | 8.03527119858e-32 | 67.9751509809 | 0.999999999996 | 0.99519871872 |
| secondary_neutral | 0.03 | 67.3121605928 | 67.3121605925 | 67.3121605928 | 4.01763559929e-32 | 8.03527119858e-32 | 67.3121605928 | 0.999999999996 | 0.985492124837 |
| secondary_charged | 0.01 | 74.026431748 | 73.9727936058 | 73.972793606 | 0.0536381419093 | 0.107276283819 | 74.0800698899 | 0.999999999996 | 0.994965981929 |
| secondary_charged | 0.03 | 73.2694774682 | 73.215839326 | 73.2158393263 | 0.0536381419093 | 0.107276283819 | 73.3231156101 | 0.999999999996 | 0.984799364114 |

Weak-limit fit and exterior checks:

| state | M/E intercept | linear binding slope | min F | min N(0) | max Komar ratio residual | max RN M fit residual |
| --- | --- | --- | --- | --- | --- | --- |
| neutral | 1 | -1.11172119158 | 0.92940074042 | 0.894521264873 | 4.19886347913e-12 | 5.49051915044e-11 |
| charged | 1 | -1.27499121936 | 0.916106020954 | 0.878628383581 | 5.42232925227e-12 | 2.85913515086e-11 |
| high_em | 1 | -1.9333033535 | 0.868511635996 | 0.815729180115 | 7.24009741049e-12 | 5.18411980011e-11 |
| partial | 1 | -1.19990023031 | 0.923540265152 | 0.886103799095 | 4.59388083129e-12 | 1.57310275917e-10 |
| secondary_neutral | 1 | -0.478441184736 | 0.970400018499 | 0.955526503479 | 4.12248013504e-12 | 1.20917720281e-11 |
| secondary_charged | 1 | -0.501806685437 | 0.968613938155 | 0.953173468036 | 4.05975253415e-12 | 1.00796038183e-11 |


Successful box comparisons:

| state | kappa | R | MADM | MKomar | ΔMADM/M at R50 |
| --- | --- | --- | --- | --- | --- |
| neutral | 0.001 | 35 | 144.642901551 | 144.642901551 | -6.99440505514e-14 |
| neutral | 0.001 | 50 | 144.642901551 | 144.642901551 | 0 |
| neutral | 0.001 | 70 | 144.642901551 | 144.642901551 | -1.28674848554e-13 |
| charged | 0.001 | 35 | 186.644241343 | 186.644241342 | -1.23234755733e-13 |
| charged | 0.001 | 50 | 186.644241343 | 186.644241342 | 0 |
| charged | 0.001 | 70 | 186.644241343 | 186.644241342 | -1.51323398256e-13 |
| neutral | 0.03 | 35 | 139.878234667 | 139.878234667 | -2.11941575401e-13 |
| neutral | 0.03 | 50 | 139.878234667 | 139.878234667 | 0 |
| neutral | 0.03 | 70 | 139.878234667 | 139.878234667 | 1.02140518266e-13 |
| charged | 0.03 | 35 | 179.623718897 | 179.623718897 | 4.30322444345e-13 |
| charged | 0.03 | 50 | 179.623718897 | 179.623718896 | 0 |
| charged | 0.03 | 70 | 179.623718897 | 179.623718896 | 4.76951811379e-13 |
| high_em | 0.03 | 35 | 329.517774781 | 329.517774779 | -2.6012525467e-13 |
| high_em | 0.03 | 50 | 329.517774781 | 329.517774779 | 0 |
| high_em | 0.03 | 70 | 329.517774781 | 329.517774778 | -6.3793414995e-13 |
| partial | 0.03 | 35 | 154.823407503 | 154.823407503 | 3.63931107472e-13 |
| partial | 0.03 | 50 | 154.823407503 | 154.823407503 | 0 |
| partial | 0.03 | 70 | 154.823407503 | 154.823407503 | 5.43343148252e-13 |
| secondary_neutral | 0.03 | 35 | 67.3121605927 | 67.3121605925 | -1.24034116311e-12 |
| secondary_neutral | 0.03 | 50 | 67.3121605928 | 67.3121605925 | 0 |
| secondary_charged | 0.03 | 50 | 73.3231156101 | 73.3231156098 | 0 |

Independent finite-difference Newton comparisons:

| state | kappa | N | Newton residual | max profile difference | ΔMADM/M | ΔMKomar/M |
| --- | --- | --- | --- | --- | --- | --- |
| neutral | 0.001 | 600 | 1.28196064875e-15 | 0.000362787918594 | 3.87461063436e-05 | -0.00039328892072 |
| neutral | 0.001 | 1200 | 1.10848607846e-16 | 9.07141229574e-05 | 9.6797119753e-06 | -9.83461143339e-05 |
| charged | 0.001 | 600 | 1.04690561775e-15 | 0.000471093517484 | 4.79493638157e-05 | -0.000386934379024 |
| charged | 0.001 | 1200 | 2.43624363738e-10 | 0.000117797123345 | 1.19812709809e-05 | -9.67540074123e-05 |
| neutral | 0.03 | 600 | 1.44849410244e-15 | 0.000443150171215 | 3.97427890946e-05 | -0.000451606742746 |
| neutral | 0.03 | 1200 | 1.10732341076e-16 | 0.000110825112172 | 9.92601114458e-06 | -0.000112935995987 |
| charged | 0.03 | 600 | 1.49533163629e-15 | 0.000584098334895 | 4.99693936347e-05 | -0.000438075837165 |
| charged | 0.03 | 1200 | 2.71669621695e-10 | 0.000146075257058 | 1.24833521229e-05 | -0.000109546725317 |
| high_em | 0.03 | 600 | 3.67414432212e-15 | 0.000601808359957 | 6.14904653387e-05 | -0.000457032214891 |
| high_em | 0.03 | 1200 | 2.11636264069e-16 | 0.00015052882377 | 1.53653568402e-05 | -0.000114293064581 |
| partial | 0.03 | 600 | 1.52482193538e-15 | 0.000534536268383 | 4.37627644518e-05 | -0.000462349628587 |
| partial | 0.03 | 1200 | 2.05564731903e-16 | 0.000133683803142 | 1.09311245333e-05 | -0.000115622856424 |
| secondary_neutral | 0.03 | 600 | 1.83880688454e-16 | 0.000219724153476 | 2.30794456191e-05 | -0.000278151416503 |
| secondary_neutral | 0.03 | 1200 | 1.83933610096e-10 | 5.49394872568e-05 | 5.76476033465e-06 | -6.95523983292e-05 |
| secondary_charged | 0.03 | 600 | 1.52655665886e-16 | 0.000303423677651 | 2.61830012203e-05 | -0.000276025685322 |
| secondary_charged | 0.03 | 1200 | 1.71639658215e-10 | 7.58684167583e-05 | 6.54104963793e-06 | -6.9020506951e-05 |

Excluded cold-start trial (not a physical nonexistence result):

| state | kappa | R | status | nodes | max collocation residual |
| --- | --- | --- | --- | --- | --- |
| secondary_neutral | 0.03 | 70 | 1 | 9001 | 0.0366719184668 |


Numerical first law from symmetric charge-factor steps `1±0.001`, including exterior-tail variations:

| state | kappa / uniform | dM/(Σw dQ) | Δenergy | ΔQ+ | ΔQ− | ray curvature |
| --- | --- | --- | --- | --- | --- | --- |
| neutral | 1e-06 | 1.00000006297 | 0.237547375281 | 0.158365250801 | 0.158365250801 | -0.00126582895073 |
| neutral | 0.001 | 1.00000006315 | 0.237031803003 | 0.158365250801 | 0.158365250801 | -0.00126872722846 |
| neutral | 0.03 | 1.00000006903 | 0.221838754165 | 0.158365250805 | 0.158365250805 | -0.00135819126456 |
| neutral | uniform | 1.00000006298 | 0.237310343274 | 0.158365250803 | 0.158365250803 | -0.0012645602282 |
| charged | 1e-06 | 1.00000005152 | 0.312899064774 | 0.417199672529 | 0 | -0.000672152395948 |
| charged | 0.001 | 1.0000000517 | 0.312193834704 | 0.41719967253 | 0 | -0.000674240495221 |
| charged | 0.03 | 1.0000000579 | 0.291501802632 | 0.417199672529 | 0 | -0.000735557982685 |
| charged | uniform | 1.00000005152 | 0.312586870743 | 0.417199672524 | 0 | -0.000671478155632 |
| high_em | 1e-06 | 1.00000004011 | 0.590799396168 | 0.88296914633 | 0 | -0.000172886288166 |
| high_em | 0.001 | 1.00000004035 | 0.589003837481 | 0.88296914633 | 0 | -0.00017395082996 |
| high_em | 0.03 | 1.00000004816 | 0.536560578556 | 0.882969146332 | 0 | -0.000203246511562 |
| high_em | uniform | 1.00000004012 | 0.590210392177 | 0.882969146332 | 0 | -0.000172712335321 |
| partial | 1e-06 | 1.00000005899 | 0.263432685533 | 0.266582868835 | 0.0904201339854 | -0.00102154321045 |
| partial | 0.001 | 1.00000005919 | 0.2628369204 | 0.266582868835 | 0.0904201339854 | -0.00102416351199 |
| partial | 0.03 | 1.00000006554 | 0.245282405851 | 0.266582868835 | 0.0904201339855 | -0.00110405290113 |
| partial | uniform | 1.00000005899 | 0.263169848374 | 0.266582868834 | 0.0904201339852 | -0.00102051904995 |
| secondary_neutral | 1e-06 | 1.00000006926 | 0.112387780906 | 0.0749252553814 | 0.0749252553815 | -0.00303928538585 |
| secondary_neutral | 0.001 | 1.00000006937 | 0.112277918616 | 0.0749252553813 | 0.0749252553813 | -0.00304162029865 |
| secondary_neutral | 0.03 | 1.00000007285 | 0.109068276257 | 0.0749252553814 | 0.0749252553815 | -0.00311077594379 |
| secondary_neutral | uniform | 1.00000006929 | 0.112275502973 | 0.074925255384 | 0.074925255384 | -0.0030362437669 |
| secondary_charged | 1e-06 | 1.00000006634 | 0.123149500884 | 0.16419948481 | 0 | -0.00248443685575 |
| secondary_charged | 0.001 | 1.00000006645 | 0.123028707891 | 0.16419948481 | 0 | -0.0024863485157 |
| secondary_charged | 0.03 | 1.0000000697 | 0.119503079057 | 0.164199484809 | 0 | -0.00254254308783 |
| secondary_charged | uniform | 1.00000006635 | 0.123026472157 | 0.164199484811 | 0 | -0.00248195050776 |


## 5. B2-D: unchanged evolution equations and historical Round-1 measurements

The trajectory tables in this section retain the original Round-1 measurements. Their initial Gauss boundary was flat. The boundary mechanism is corrected below; new runs, core diagnostics, and joint extrapolations are in Section 6.

The dynamical calculation has independent coordinates `(rho,z,tau)`. It is not a translated spherical profile model. The axisymmetric parity sector `a_phi=0` consistently contains dynamical `E_rho,E_z,B_phi`; the decoupled azimuthal polarization is initialized to zero. Temporal gauge is imposed only after varying the action. With `dV=2 pi rho d rho dz`, define

\[
p_u=B^3u_\tau/A,\quad p_s=B^3D_\tau\psi_s/A,\quad
\pi_i=B F_{0i}/(\alpha A),\quad C=\partial_\rho a_z-\partial_z a_\rho.
\]

The exact Hamiltonian is

\[
H=\int dV\left[\frac A{B^3}(p_u^2/2+\sum|p_s|^2)
+AB( |\nabla u|^2/2+\sum|D_i\psi_s|^2)+AB^3V
+\frac{\alpha A}{2B}\pi_i^2+\frac A{2\alpha B}C^2\right].
\]

The exact field equations include

\[
\partial_\tau(B^3D_\tau\psi_s/A)-\rho^{-1}D_\rho(\rho AB D_\rho\psi_s)-D_z(AB D_z\psi_s)+AB^3u^2\psi_s=0,
\]

and the real-field equation with the same differential operator and potential derivative `u(u²−1)/(2 eta²)+2u sum|psi_s|²`. Maxwell evolution and constraint are

\[
\begin{aligned}
\dot\pi_\rho&=-\partial_z(AC/(\alpha B))-2AB\sum_s s\,\Im(\psi_s^*D_\rho\psi_s),\\
\dot\pi_z&=\rho^{-1}\partial_\rho(\rho AC/(\alpha B))-2AB\sum_s s\,\Im(\psi_s^*D_z\psi_s),\\
\rho^{-1}\partial_\rho(\rho\pi_\rho)+\partial_z\pi_z&=\sum_s s[-2\Im(\psi_s^*p_s)].
\end{aligned}
\]

The saved SymPy variation independently reproduces all three Maxwell equations and both real components of each complex scalar. Each displayed residual is exact, with raw expressions retained in `variation_complete.json`.

### Discretization, initialization and conservation

Matter occupies cell centers, link coordinates are `theta_e=integral a_i dx^i`, electric momenta are dual-face fluxes, and the plaquette curl is the magnetic field times plaquette area. Every species hopping term is `W_e |exp(i s theta_e) psi_j−psi_i|²`, with the proper metric/area weight `W_e=AB area_face/h`. Electric energy is `alpha A h/(2B area_face) Pi_e²`, and magnetic plaquette energy is `A/(2 alpha B) (2 pi rho_face/h²) C_plaquette²`. Matter masses are `volume B³/A`.

The evolution uses a symmetric potential-half / kinetic-full / potential-half splitting. Both subflows are explicit Hamiltonian maps. Each oriented matter edge changes charge at its left node by exactly the electric-flux change there; magnetic curls have identically zero discrete divergence. The kinetic drift preserves `Im(psi* p)`. Thus species charges and discrete Gauss are preserved to roundoff without projection. Energy conservation is measured for the actual discrete Hamiltonian and has the expected finite-step error; energy is not renormalized. A first-kick local Gauss check is independent of a telescoping global charge sum.

There is exactly one variable-coefficient 2D elliptic Gauss solve on initial data. For a rest drop, real B1 profiles and their integrated canonical charge momenta are sampled on the grid, with zero initial matter translation. This preserves the same preparation charges to quadrature error in both external metrics; it is not a global static solution in the gradient. For a flat boost,

\[
r'=\sqrt{\rho^2+\gamma^2z^2},\quad
\psi_s=f_s(r')e^{iw_s\gamma vz},\quad
D_0\psi_s=e^{iw_s\gamma vz}[-\gamma v(\gamma z/r')f_s'-i\gamma(w_s-sa)f_s],
\quad a_z=-\gamma v a(r'),\ a_\rho=0.
\]

The analytic transformed electric field is sampled, followed by one initial discrete Gauss correction; its norm is recorded. This is a temporal-gauge initial slice of the boosted configuration. No instantaneous Coulomb solve, damping or extra potential is applied during evolution. Vacuum scalar ghosts and dynamical outer gauge links are numerical domain boundaries, not physical confining walls.

The historical runs used `tau=12`, `h=0.30,0.15`, `dt=h/10`, and cylinders `(Rrho,Zhalf)=(24,30),(48,54)`. Their initial variable-coefficient Gauss solve imposed **flat Coulomb Dirichlet data**. The elliptic solve communicates this boundary choice to the defect core at `t=0`; the core is therefore **not causally isolated from the initial boundary data**. Later hyperbolic propagation can remain free of reflected signals over the stated window, but that does not undo the initial `O(g C/R)` field. Both this field and the finite-domain electromagnetic stress/energy contribution affect the sign and coefficient of the offset. Missing exterior energy alone is not a complete attribution.

### Observables and finite boundaries

`z_CoE=sum z H_cell/H` uses all node, link and plaquette energies, including boundary links. Quadratic least-squares fits over the entire saved `0<=tau<=12` window give the raw acceleration; linear fits give the mean translation velocity. `Q_s=−2 sum Im(psi_s* P_s)` uses canonical node momenta. Raw time histories, initial/final field arrays, and maximum H/Q/Gauss changes are archived.

The translation generator and gauge-improved stress momentum are both reported:

\[
P_z^{can}=-\int[p_u\partial_z u+2\Re\sum p_s^*\partial_z\psi_s+\pi_i\partial_z a_i]dV,
\quad
P_z^{imp}=-\int[p_u\partial_z u+2\Re\sum p_s^*D_z\psi_s+\pi_iF_{zi}]dV.
\]

On Gauss-constrained data, `P_imp=P_can+surface integral a_z pi.n`. At infinity the surface term vanishes; at a finite boundary it need not. Independent boundary midpoint quadrature of this surface term is included in the analysis, along with its lattice discrepancy. The reported inertia ratio using `P_imp` is therefore explicitly distinct from the raw finite-box canonical ratio. No distinction is suppressed by calling both numbers simply “momentum.”

For flat initial boosts only, analytic exterior Coulomb/magnetic energy and momentum outside the lab cylinder are estimated by angular integration with cutoff
`r_b(mu)=min(Rrho/sqrt(1−mu²),gamma Zhalf/|mu|)`; both nominal and half-cell boundary locations are reported. These initial tail estimates are **not** added to the evolved curved-domain CoE, and are not substituted for the direct exact ellipsoidal tail calculation in B2-A.

The metric controls are `A=e^(gz),B=e^(−gz)` and `A=e^(gz),B=1`, with common `g=1e-4,2e-4` where indicated. A pointlike freely falling center would obey

\[
\ddot z=-AA'/B^2+(2A'/A-B'/B)\dot z^2.
\]

At the origin this gives `−g` at rest for either metric, and `−g+3g v²` versus `−g+2g v²` for motion. This is a derived comparison, not an imposed acceleration. The extended-body momentum balance contains the integrated spatial stress: `Pdot=−(A'/A)H+(B'/B)integral spatial_trace` to leading uniform-gradient order. The measured static stress closure explains the point limit; finite domains and finite size limit its numerical verification here.

All live trajectory preparations and raw fitted measurements:

| job | h | Rrho | g | spatial gradient | initial v | mean vCoE | raw a | raw a/(−g) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| pde_neutral_g2_fine | 0.15 | 24 | 0.0002 | True | 0 | -0.00119918069117 | -0.000199881700182 | 0.999408500909 |
| pde_neutral_g2_box_coarse | 0.3 | 48 | 0.0002 | True | 0 | -0.00119672120355 | -0.000199528172786 | 0.997640863931 |
| pde_neutral_g2_box_fine | 0.15 | 48 | 0.0002 | True | 0 | -0.00119918069117 | -0.000199881700182 | 0.999408500908 |
| pde_neutral_g1_fine | 0.15 | 24 | 0.0001 | True | 0 | -0.000599591820029 | -9.99414624373e-05 | 0.999414624373 |
| pde_neutral_lapse_fine | 0.15 | 24 | 0.0002 | False | 0 | -0.00119884933155 | -0.000199775608606 | 0.99887804303 |
| pde_neutral_rest_fine | 0.15 | 24 | 0 | True | 0 | 3.86995214138e-18 | 2.31084104377e-18 | — |
| pde_neutral_boost05_fine | 0.15 | 24 | 0 | True | 0.05 | 0.0499597369425 | -1.2914826708e-08 | — |
| pde_neutral_boost10_fine | 0.15 | 24 | 0 | True | 0.1 | 0.0999169238662 | -2.75225316096e-08 | — |
| pde_neutral_boost10_coarse | 0.3 | 24 | 0 | True | 0.1 | 0.0996659933327 | -4.42857858669e-07 | — |
| pde_neutral_boost10_box | 0.15 | 48 | 0 | True | 0.1 | 0.0999169238662 | -2.75225315853e-08 | — |
| pde_neutral_moving_gr | 0.15 | 24 | 0.0002 | True | 0.1 | 0.0987529540134 | -0.000194143656524 | 0.97071828262 |
| pde_neutral_moving_lapse | 0.15 | 24 | 0.0002 | False | 0.1 | 0.0987416656695 | -0.00019592995085 | 0.979649754252 |
| pde_charged_g2_fine | 0.15 | 24 | 0.0002 | True | 0 | -0.00119588923948 | -0.000199336449492 | 0.996682247458 |
| pde_charged_g2_box_coarse | 0.3 | 48 | 0.0002 | True | 0 | -0.0011952101087 | -0.000199290156723 | 0.996450783617 |
| pde_charged_g2_box_fine | 0.15 | 48 | 0.0002 | True | 0 | -0.00119743765167 | -0.000199594482341 | 0.997972411705 |
| pde_charged_g1_fine | 0.15 | 24 | 0.0001 | True | 0 | -0.000597946073415 | -9.96688360122e-05 | 0.996688360122 |
| pde_charged_lapse_fine | 0.15 | 24 | 0.0002 | False | 0 | -0.00119923948146 | -0.000199848616242 | 0.999243081212 |
| pde_charged_rest_fine | 0.15 | 24 | 0 | True | 0 | -2.9434303779e-18 | -6.5971001474e-19 | — |
| pde_charged_boost05_fine | 0.15 | 24 | 0 | True | 0.05 | 0.0498329283036 | -1.19644937514e-05 | — |
| pde_charged_boost10_fine | 0.15 | 24 | 0 | True | 0.1 | 0.099664570956 | -2.39313863404e-05 | — |
| pde_charged_boost10_coarse | 0.3 | 24 | 0 | True | 0.1 | 0.0994468231502 | -2.38675060225e-05 | — |
| pde_charged_boost10_box | 0.15 | 48 | 0 | True | 0.1 | 0.0998321218873 | -5.3883406259e-06 | — |
| pde_charged_moving_gr | 0.15 | 24 | 0.0002 | True | 0.1 | 0.0985036988257 | -0.000217546566437 | 1.08773283219 |
| pde_charged_moving_lapse | 0.15 | 24 | 0.0002 | False | 0.1 | 0.0984888347644 | -0.00021992694731 | 1.09963473655 |
| pde_high_em_g2_fine | 0.15 | 24 | 0.0002 | True | 0 | -0.00119132071713 | -0.000198575973049 | 0.992879865244 |
| pde_high_em_g2_coarse | 0.3 | 24 | 0.0002 | True | 0 | -0.00118962269496 | -0.000198362731878 | 0.991813659388 |
| pde_high_em_g2_box | 0.15 | 48 | 0.0002 | True | 0 | -0.00119506421741 | -0.000199199821837 | 0.995999109187 |
| pde_neutral_g2_coarse | 0.3 | 24 | 0.0002 | True | 0 | -0.00119672120355 | -0.000199528172786 | 0.997640863931 |
| pde_charged_g2_coarse | 0.3 | 24 | 0.0002 | True | 0 | -0.00119366990205 | -0.000199033589385 | 0.995167946925 |

Raw conservation maxima over the full trajectory (unoccupied Q− has no relative drift; its absolute drift is zero):

| job | max |ΔH|/H | max |ΔQ+|/Q+ | max |ΔQ−|/Q− | max Gauss density | max |ΔPimp| |
| --- | --- | --- | --- | --- | --- |
| pde_neutral_g2_fine | 8.48445580459e-09 | 4.4408920985e-16 | 4.4408920985e-16 | 8.52962301126e-15 | 0.347349202903 |
| pde_neutral_g2_box_coarse | 1.35506689647e-07 | 4.4408920985e-16 | 4.4408920985e-16 | 4.08963532335e-15 | 0.346803755002 |
| pde_neutral_g2_box_fine | 8.48445647073e-09 | 6.66133814775e-16 | 6.66133814775e-16 | 8.53179529842e-15 | 0.347349202903 |
| pde_neutral_g1_fine | 8.48422421207e-09 | 4.4408920985e-16 | 4.4408920985e-16 | 8.57340436644e-15 | 0.173674325753 |
| pde_neutral_lapse_fine | 8.48253711716e-09 | 4.4408920985e-16 | 4.4408920985e-16 | 6.78474418833e-15 | 0.347198628152 |
| pde_neutral_rest_fine | 8.48420800281e-09 | 4.4408920985e-16 | 4.4408920985e-16 | 9.04312223306e-15 | 1.54616477678e-15 |
| pde_neutral_boost05_fine | 8.51725068252e-09 | 4.4408920985e-16 | 4.4408920985e-16 | 6.50049892065e-15 | 1.86069485526e-05 |
| pde_neutral_boost10_fine | 8.615056446e-09 | 4.4408920985e-16 | 6.66133814775e-16 | 7.60516186165e-15 | 3.90643945263e-05 |
| pde_neutral_boost10_coarse | 1.37547614187e-07 | 4.4408920985e-16 | 4.4408920985e-16 | 4.42526028712e-15 | 0.000628202533989 |
| pde_neutral_boost10_box | 8.61505755623e-09 | 4.4408920985e-16 | 4.4408920985e-16 | 7.60516186165e-15 | 3.90643945192e-05 |
| pde_neutral_moving_gr | 1.16131262384e-08 | 4.4408920985e-16 | 6.66133814775e-16 | 7.94595674119e-15 | 0.352499939934 |
| pde_neutral_moving_lapse | 9.02883967591e-09 | 4.4408920985e-16 | 6.66133814775e-16 | 6.45989585241e-15 | 0.348939986474 |
| pde_charged_g2_fine | 6.48354614441e-09 | 4.4408920985e-16 | — | 2.85609175185e-11 | 0.445601215309 |
| pde_charged_g2_box_coarse | 1.03354913294e-07 | 2.22044604925e-16 | — | 3.00102327972e-12 | 0.446289553147 |
| pde_charged_g2_box_fine | 6.47317821567e-09 | 4.4408920985e-16 | — | 1.46278166052e-11 | 0.446891302127 |
| pde_charged_g1_fine | 6.48625220201e-09 | 2.22044604925e-16 | — | 2.38982901933e-11 | 0.22280017783 |
| pde_charged_lapse_fine | 6.48538667214e-09 | 4.4408920985e-16 | — | 2.397083206e-11 | 0.446785983809 |
| pde_charged_rest_fine | 6.48715392515e-09 | 4.4408920985e-16 | — | 7.14295761397e-11 | 6.94010875502e-15 |
| pde_charged_boost05_fine | 6.46249476155e-09 | 4.4408920985e-16 | — | 9.68563977071e-14 | 0.0267509379482 |
| pde_charged_boost10_fine | 6.38686503684e-09 | 4.4408920985e-16 | — | 7.73003364849e-14 | 0.0537069152863 |
| pde_charged_boost10_coarse | 1.04402089862e-07 | 4.4408920985e-16 | — | 3.48005498916e-14 | 0.0531108625479 |
| pde_charged_boost10_box | 6.50776033062e-09 | 4.4408920985e-16 | — | 1.0261542676e-13 | 0.0120569588005 |
| pde_charged_moving_gr | 9.0508240902e-09 | 2.22044604925e-16 | — | 8.53924997492e-14 | 0.505901259219 |
| pde_charged_moving_lapse | 6.92261914459e-09 | 4.4408920985e-16 | — | 8.41704246187e-14 | 0.502699995893 |
| pde_high_em_g2_fine | 3.3694893542e-09 | 6.66133814775e-16 | — | 6.04673773522e-11 | 0.827698482786 |
| pde_high_em_g2_coarse | 5.36083806235e-08 | 2.22044604925e-16 | — | 1.37025138377e-11 | 0.827036487569 |
| pde_high_em_g2_box | 3.35656769046e-09 | 4.4408920985e-16 | — | 3.26315684992e-11 | 0.833486615344 |
| pde_neutral_g2_coarse | 1.35506689203e-07 | 3.33066907388e-16 | 5.55111512313e-16 | 4.08807752491e-15 | 0.346803755001 |
| pde_charged_g2_coarse | 1.03519605998e-07 | 4.4408920985e-16 | — | 6.11600392815e-12 | 0.445006135476 |

Flat moving-inertia measurements. The listed tail-completed ratio uses the **initial** exact-boost tail estimate; the main live ratio is the **time-mean finite-box momentum** divided by measured mean CoE velocity. They are different observables.

| job | vCoE | charge-center endpoint velocity | Pimp/(γvCoE Erest) | Pcan/(γvCoE Erest) | initial tail-completed P/(γvinit Erest) |
| --- | --- | --- | --- | --- | --- |
| pde_neutral_boost05_fine | 0.0499597369425 | 0.0499590796395 | 1.00008804885 | 1.00008804885 | 0.999282243288 |
| pde_neutral_boost10_fine | 0.0999169238662 | 0.0999155888735 | 1.00009201416 | 1.00009201416 | 0.999254412094 |
| pde_neutral_boost10_coarse | 0.0996659933327 | 0.0996608997426 | 1.0003727739 | 1.0003727739 | 0.997023844668 |
| pde_neutral_boost10_box | 0.0999169238662 | 0.0999155888735 | 1.00009201416 | 1.00009201416 | 0.999254412094 |
| pde_charged_boost05_fine | 0.0498329283036 | 0.049963563512 | 0.996798292832 | 1.00455738925 | 0.999368489588 |
| pde_charged_boost10_fine | 0.099664570956 | 0.0999249733867 | 0.996813763204 | 1.00457143924 | 0.999345001645 |
| pde_charged_boost10_coarse | 0.0994468231502 | 0.0996991389519 | 0.997075924085 | 1.00463432088 | 0.997384825687 |
| pde_charged_boost10_box | 0.0998321218873 | 0.0999249765658 | 0.998416379084 | 1.00199020531 | 0.999345631388 |

Matched neutral/charged acceleration comparisons (raw fits):

| h | Rrho | g | spatial gradient | initial v | neutral a/(−g) | charged a/(−g) | (ach−aneu)/(−g) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0.15 | 24 | 0.0001 | True | 0 | 0.999414624373 | 0.996688360122 | -0.0027262642508 |
| 0.15 | 24 | 0.0002 | False | 0 | 0.99887804303 | 0.999243081212 | 0.000365038182614 |
| 0.15 | 24 | 0.0002 | False | 0.1 | 0.979649754252 | 1.09963473655 | 0.119984982298 |
| 0.15 | 24 | 0.0002 | True | 0 | 0.999408500909 | 0.996682247458 | -0.00272625345096 |
| 0.15 | 24 | 0.0002 | True | 0.1 | 0.97071828262 | 1.08773283219 | 0.117014549568 |
| 0.15 | 48 | 0.0002 | True | 0 | 0.999408500908 | 0.997972411705 | -0.00143608920276 |
| 0.3 | 24 | 0.0002 | True | 0 | 0.997640863931 | 0.995167946925 | -0.0024729170063 |
| 0.3 | 48 | 0.0002 | True | 0 | 0.997640863931 | 0.996450783617 | -0.00119008031362 |

Second-order joint grid/time-step extrapolations at fixed finite box:

| state | Rrho | a/(−g), h→0 estimate | fine−coarse |
| --- | --- | --- | --- |
| neutral | 24 | 0.999997713235 | 0.00176763697752 |
| neutral | 48 | 0.999997713233 | 0.00176763697707 |
| charged | 24 | 0.997187014302 | 0.00151430053286 |
| charged | 48 | 0.998479621068 | 0.00152162808793 |
| high_em | 24 | 0.993235267196 | 0.00106620585589 |

No second grid exists for the larger-box higher-EM state, so it has no Richardson extrapolation. Full saved arrays and per-step histories accompany every preparation.


Explicit moving-metric paired controls at `vinit=0.10`, `h=0.15`, `Rrho=24`:

| state | spatial gradient | raw curved a | raw flat a | raw curved a/(−g) | (acurved−aflat)/(−g) |
| --- | --- | --- | --- | --- | --- |
| neutral | True | -0.000194143656524 | -2.75225316096e-08 | 0.97071828262 | 0.970580669961 |
| neutral | False | -0.00019592995085 | -2.75225316096e-08 | 0.979649754252 | 0.979512141594 |
| charged | True | -0.000217546566437 | -2.39313863404e-05 | 1.08773283219 | 0.968075900485 |
| charged | False | -0.00021992694731 | -2.39313863404e-05 | 1.09963473655 | 0.979977804848 |

The subtraction is shown explicitly. The flat charged CoE acceleration is a substantial finite-domain diagnostic; paired differences cannot by themselves establish an infinite-domain bound. The weak box dependence previously quoted for the charge center applies strictly to the **flat-boost endpoint velocities**. In flat-BC gravity drops the charge centroid can be more box dependent than total CoE. The corrected curved BC removes the leading injected core dipole field; component centroids can still show internal EM–matter dipole motion after release of a flat profile. Only total CoE and total momentum are used as global equivalence observables.

![Visually inspected B2 summary](figures/path_b_stage2_b2.png)


## 6. Historical Round-2 boundary and convergence revision

Round-2 raw values and tables are retained for provenance. The fixed-g shared-intercept model in Section 6.4 is **superseded** by Section 7; it is not a current physical estimate.

The user supplied the literal independent-review verdict **`REVISE`**, with no retirement triggered. The user reports independent reproduction of the stationary B2-A/B/C results and a line-by-line evolution-solver inspection without sign or metric-weight bugs. These are attributed review statements, not an author-generated review. The revision retains the parent action, material pairs, evolution Hamiltonian, species charges and integrator.

### 6.1 Exact initial exterior solution and the injected core field (B2)

For `W=B/A=exp(−k g z)`, `k=2` in the GR-like metric and `k=1` in the lapse-only metric, the new guarded SymPy derivation evaluates

\[
\phi_{ext}=\frac C r e^{(kg/2)(z-r)},\qquad
\rho^{-1}\partial_\rho(\rho W\partial_\rho\phi_{ext})+\partial_z(W\partial_z\phi_{ext})=0\quad(r>0).
\]

The weighted flux is exactly `−4 pi C`, and

\[
\phi_{ext}=C/r+(kgC/2)(z/r)-(kgC/2)+O(g^2).
\]

The constant term is a gauge offset; the dipole is not. On a spherical boundary, omitting it gives the illustrative interior error `delta phi=−kgC z/(2R)` and `delta E_z=+kgC/(2R)` at leading order. The cylinder coefficient is measured below rather than assumed equal to the spherical value. The exact formula is the point-source fundamental solution, with `C=alpha(Qhat_+−Qhat_−)/(4 pi)` fixed by the B1 state; it is not an exact multipole completion for an extended source in a varying metric.

`gauss_bc="flat"` retains the old initializer, and is the default for old configs. `gauss_bc="curved_exact"` changes only the initial Dirichlet ghost potential to the expression above. The solve still uses the full variable coefficient and the sampled canonical charge density. There is one initial Gauss solve and no later projection, Coulomb solve, damping, retuning or extra term.

**Round-3 correction (B1-R2):** expanding the same exterior through second order gives

\[
\phi_{ext}=C/r+(kgC/2)(z/r-1)+(kg)^2 C(z-r)^2/(8r)+O(g^3).
\]

Its second-order term contains `−(kg)^2 C z/4`, giving a uniform interior field `E_z^(2)=+(kg)^2 C/4` independent of box radius. Thus `curved_exact` removes the leading `O(g C/R)` dipole mismatch but introduces an `R`-independent `O(g² C)` field. Its contribution to relative acceleration is

`delta[a/(−g)] = −(k/2)^2 g alpha Q_net²/(4 pi E_rest)`.

The flat Dirichlet boundary does not supply this uniform second-order boundary term. A common fixed-g intercept for the two BCs is therefore mis-specified. Section 7 gives the direct gradient test, separate fixed-g limits, and two routes to the zero-gradient continuum/domain limit. No physical intercept is fixed to zero or one.

### 6.2 Coverage and measured raw accelerations

The GR-like sequence has `g=2e-4`, `tau=12`, `Zhalf=Rrho+6`, five coarse boxes `Rrho=24,36,48,72,96` at `h=0.30`, and three fine boxes `24,36,48` at `h=0.15`, for neutral, charged and higher-EM states under both BCs. Lapse-only controls use both BCs at `Rrho=24,48`, `h=0.30`. Eleven compatible Round-1 cases are reused without replay; 49 new PDE runs supply the remaining cells. Time step remains `dt=h/10`. All tables display 12 significant digits; complete raw values are archived.

| state | metric | BC | Rrho | h | origin | raw a/(−g) | Pimp slope/(−g H0) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| neutral | gr | flat | 24 | 0.3 | round1_reused_no_replay | 0.997640863931 | 0.997907303934 |
| neutral | gr | flat | 36 | 0.3 | round2_new | 0.997640863931 | 0.997907303933 |
| neutral | gr | flat | 48 | 0.3 | round1_reused_no_replay | 0.997640863931 | 0.997907303933 |
| neutral | gr | flat | 72 | 0.3 | round2_new | 0.997640863931 | 0.997907303933 |
| neutral | gr | flat | 96 | 0.3 | round2_new | 0.997640863931 | 0.997907303933 |
| neutral | gr | flat | 24 | 0.15 | round1_reused_no_replay | 0.999408500909 | 0.999481356944 |
| neutral | gr | flat | 36 | 0.15 | round2_new | 0.999408500908 | 0.999481356943 |
| neutral | gr | flat | 48 | 0.15 | round1_reused_no_replay | 0.999408500908 | 0.999481356943 |
| neutral | lapse | flat | 24 | 0.3 | round2_new | 0.995497295297 | 0.99573150005 |
| neutral | lapse | flat | 48 | 0.3 | round2_new | 0.995497295297 | 0.99573150005 |
| neutral | gr | curved_exact | 24 | 0.3 | round2_new | 0.997640863931 | 0.997907303934 |
| neutral | gr | curved_exact | 36 | 0.3 | round2_new | 0.997640863931 | 0.997907303933 |
| neutral | gr | curved_exact | 48 | 0.3 | round2_new | 0.997640863931 | 0.997907303933 |
| neutral | gr | curved_exact | 72 | 0.3 | round2_new | 0.997640863931 | 0.997907303933 |
| neutral | gr | curved_exact | 96 | 0.3 | round2_new | 0.997640863931 | 0.997907303933 |
| neutral | gr | curved_exact | 24 | 0.15 | round2_new | 0.999408500909 | 0.999481356944 |
| neutral | gr | curved_exact | 36 | 0.15 | round2_new | 0.999408500908 | 0.999481356943 |
| neutral | gr | curved_exact | 48 | 0.15 | round2_new | 0.999408500908 | 0.999481356943 |
| neutral | lapse | curved_exact | 24 | 0.3 | round2_new | 0.995497295297 | 0.99573150005 |
| neutral | lapse | curved_exact | 48 | 0.3 | round2_new | 0.995497295297 | 0.99573150005 |
| charged | gr | flat | 24 | 0.3 | round1_reused_no_replay | 0.995167946925 | 0.995463857941 |
| charged | gr | flat | 36 | 0.3 | round2_new | 0.996006676099 | 0.996302167261 |
| charged | gr | flat | 48 | 0.3 | round1_reused_no_replay | 0.996450783617 | 0.996746063027 |
| charged | gr | flat | 72 | 0.3 | round2_new | 0.996919060038 | 0.997214124933 |
| charged | gr | flat | 96 | 0.3 | round2_new | 0.997164456948 | 0.997459413291 |
| charged | gr | flat | 24 | 0.15 | round1_reused_no_replay | 0.996682247458 | 0.99676312662 |
| charged | gr | flat | 36 | 0.15 | round2_new | 0.99752606274 | 0.99760685613 |
| charged | gr | flat | 48 | 0.15 | round1_reused_no_replay | 0.997972411705 | 0.99805316219 |
| charged | lapse | flat | 24 | 0.3 | round2_new | 0.996268626712 | 0.996497656005 |
| charged | lapse | flat | 48 | 0.3 | round2_new | 0.996117085744 | 0.996345655575 |
| charged | gr | curved_exact | 24 | 0.3 | round2_new | 1.00115520583 | 1.00145080224 |
| charged | gr | curved_exact | 36 | 0.3 | round2_new | 1.00011668368 | 1.00041196056 |
| charged | gr | curved_exact | 48 | 0.3 | round2_new | 0.999584130588 | 0.999879247341 |
| charged | gr | curved_exact | 72 | 0.3 | round2_new | 0.999041594394 | 0.999336550055 |
| charged | gr | curved_exact | 96 | 0.3 | round2_new | 0.998766241262 | 0.999061116084 |
| charged | gr | curved_exact | 24 | 0.15 | round2_new | 1.00269950209 | 1.00278038753 |
| charged | gr | curved_exact | 36 | 0.15 | round2_new | 1.0016528861 | 1.00173368409 |
| charged | gr | curved_exact | 48 | 0.15 | round2_new | 1.00111712915 | 1.00119788322 |
| charged | lapse | curved_exact | 24 | 0.3 | round2_new | 0.999271528626 | 0.999500369626 |
| charged | lapse | curved_exact | 48 | 0.3 | round2_new | 0.997692987893 | 0.997921459919 |
| high_em | gr | flat | 24 | 0.3 | round1_reused_no_replay | 0.991813659388 | 0.992063502713 |
| high_em | gr | flat | 36 | 0.3 | round2_new | 0.993845564849 | 0.994094613426 |
| high_em | gr | flat | 48 | 0.3 | round2_new | 0.994916620027 | 0.995165264684 |
| high_em | gr | flat | 72 | 0.3 | round2_new | 0.996042983988 | 0.996291217721 |
| high_em | gr | flat | 96 | 0.3 | round2_new | 0.996632201313 | 0.996880225965 |
| high_em | gr | flat | 24 | 0.15 | round1_reused_no_replay | 0.992879865244 | 0.992949616969 |
| high_em | gr | flat | 36 | 0.15 | round2_new | 0.994923172273 | 0.99499277271 |
| high_em | gr | flat | 48 | 0.15 | round1_reused_no_replay | 0.995999109187 | 0.996068633494 |
| high_em | lapse | flat | 24 | 0.3 | round2_new | 0.997567260076 | 0.997692736039 |
| high_em | lapse | flat | 48 | 0.3 | round2_new | 0.997207858835 | 0.997332697955 |
| high_em | gr | curved_exact | 24 | 0.3 | round2_new | 1.00620702911 | 1.00645636747 |
| high_em | gr | curved_exact | 36 | 0.3 | round2_new | 1.00371147065 | 1.00396017442 |
| high_em | gr | curved_exact | 48 | 0.3 | round2_new | 1.00243245064 | 1.00268083207 |
| high_em | gr | curved_exact | 72 | 0.3 | round2_new | 1.00113034699 | 1.00137840073 |
| high_em | gr | curved_exact | 96 | 0.3 | round2_new | 1.00046993638 | 1.00071782319 |
| high_em | gr | curved_exact | 24 | 0.15 | round2_new | 1.0073377028 | 1.00740753987 |
| high_em | gr | curved_exact | 36 | 0.15 | round2_new | 1.00482413156 | 1.00489379104 |
| high_em | gr | curved_exact | 48 | 0.15 | round2_new | 1.00353814775 | 1.00360771716 |
| high_em | lapse | curved_exact | 24 | 0.3 | round2_new | 1.004786237 | 1.00491138559 |
| high_em | lapse | curved_exact | 48 | 0.3 | round2_new | 1.00098791111 | 1.00111257896 |

Matched composition differences use total CoE, with no flat-control or target-value subtraction:

| state minus neutral | metric | BC | Rrho | h | (a_state−a_neutral)/(−g) |
| --- | --- | --- | --- | --- | --- |
| charged | gr | flat | 24 | 0.3 | -0.0024729170063 |
| charged | gr | flat | 36 | 0.3 | -0.00163418783174 |
| charged | gr | flat | 48 | 0.3 | -0.00119008031362 |
| charged | gr | flat | 72 | 0.3 | -0.000721803893069 |
| charged | gr | flat | 96 | 0.3 | -0.000476406982894 |
| charged | gr | flat | 24 | 0.15 | -0.00272625345096 |
| charged | gr | flat | 36 | 0.15 | -0.0018824381673 |
| charged | gr | flat | 48 | 0.15 | -0.00143608920276 |
| charged | lapse | flat | 24 | 0.3 | 0.000771331414473 |
| charged | lapse | flat | 48 | 0.3 | 0.000619790446878 |
| charged | gr | curved_exact | 24 | 0.3 | 0.00351434189445 |
| charged | gr | curved_exact | 36 | 0.3 | 0.00247581974824 |
| charged | gr | curved_exact | 48 | 0.3 | 0.00194326665713 |
| charged | gr | curved_exact | 72 | 0.3 | 0.001400730463 |
| charged | gr | curved_exact | 96 | 0.3 | 0.00112537733161 |
| charged | gr | curved_exact | 24 | 0.15 | 0.00329100118137 |
| charged | gr | curved_exact | 36 | 0.15 | 0.00224438519438 |
| charged | gr | curved_exact | 48 | 0.15 | 0.00170862823808 |
| charged | lapse | curved_exact | 24 | 0.3 | 0.00377423332844 |
| charged | lapse | curved_exact | 48 | 0.3 | 0.00219569259515 |
| high_em | gr | flat | 24 | 0.3 | -0.00582720454291 |
| high_em | gr | flat | 36 | 0.3 | -0.00379529908146 |
| high_em | gr | flat | 48 | 0.3 | -0.00272424390414 |
| high_em | gr | flat | 72 | 0.3 | -0.00159787994235 |
| high_em | gr | flat | 96 | 0.3 | -0.00100866261744 |
| high_em | gr | flat | 24 | 0.15 | -0.00652863566453 |
| high_em | gr | flat | 36 | 0.15 | -0.00448532863488 |
| high_em | gr | flat | 48 | 0.15 | -0.00340939172043 |
| high_em | lapse | flat | 24 | 0.3 | 0.00206996477886 |
| high_em | lapse | flat | 48 | 0.3 | 0.00171056353765 |
| high_em | gr | curved_exact | 24 | 0.3 | 0.0085661651781 |
| high_em | gr | curved_exact | 36 | 0.3 | 0.00607060671656 |
| high_em | gr | curved_exact | 48 | 0.3 | 0.00479158671235 |
| high_em | gr | curved_exact | 72 | 0.3 | 0.0034894830624 |
| high_em | gr | curved_exact | 96 | 0.3 | 0.00282907245202 |
| high_em | gr | curved_exact | 24 | 0.15 | 0.0079292018936 |
| high_em | gr | curved_exact | 36 | 0.15 | 0.00541563064739 |
| high_em | gr | curved_exact | 48 | 0.15 | 0.00412964683849 |
| high_em | lapse | curved_exact | 24 | 0.3 | 0.00928894169951 |
| high_em | lapse | curved_exact | 48 | 0.3 | 0.00549061581657 |

### 6.3 Core diagnostics, boundary mechanism and internal dipole motion (N5–N7)

The new cases save full time histories of matter-only, charge-number, `r<12` energy, chi, trapped-wave and EM centroids, as well as total CoE/momentum. The old compatible cases provide only saved initial/final core fields; those are reevaluated without initialization, Gauss solving or evolution. No missing core history is interpolated or manufactured. Their endpoint total-energy/CoE reconstruction residuals are retained.

| state | metric | Rrho | h | Ez core flat | Ez core curved | difference × R/(g C) |
| --- | --- | --- | --- | --- | --- | --- |
| neutral | gr | 24 | 0.3 | 5.91428688768e-22 | 5.97207630991e-22 | — |
| neutral | gr | 36 | 0.3 | 5.18362774857e-22 | 6.00478592177e-22 | — |
| neutral | gr | 48 | 0.3 | 5.33572071506e-22 | 5.44625621173e-22 | — |
| neutral | gr | 72 | 0.3 | 5.50787879483e-22 | 5.60287659016e-22 | — |
| neutral | gr | 96 | 0.3 | 5.61772103047e-22 | 5.69897766755e-22 | — |
| neutral | gr | 24 | 0.15 | 4.55203588669e-22 | 5.59045396163e-22 | — |
| neutral | gr | 36 | 0.15 | 4.88422149912e-22 | 5.05472731811e-22 | — |
| neutral | gr | 48 | 0.15 | 5.08570668216e-22 | 5.23632486621e-22 | — |
| neutral | lapse | 24 | 0.3 | 2.95715012e-22 | 2.98552568705e-22 | — |
| neutral | lapse | 48 | 0.3 | 2.66786265299e-22 | 2.72304476073e-22 | — |
| charged | gr | 24 | 0.3 | -9.85189406787e-06 | -1.09242498073e-05 | 0.775204040033 |
| charged | gr | 36 | 0.3 | -1.01902017127e-05 | -1.09271181929e-05 | 0.799073402067 |
| charged | gr | 48 | 0.3 | -1.03658896674e-05 | -1.09280008536e-05 | 0.812698335942 |
| charged | gr | 72 | 0.3 | -1.05476118416e-05 | -1.09286040137e-05 | 0.826255673021 |
| charged | gr | 96 | 0.3 | -1.06412169848e-05 | -1.09288237794e-05 | 0.831641742974 |
| charged | gr | 24 | 0.15 | -9.85305769736e-06 | -1.09284810668e-05 | 0.777421624257 |
| charged | gr | 36 | 0.15 | -1.01926518331e-05 | -1.09309984649e-05 | 0.800624183061 |
| charged | gr | 48 | 0.15 | -1.03687530118e-05 | -1.09316952479e-05 | 0.813899864985 |
| charged | lapse | 24 | 0.3 | -4.92595045734e-06 | -5.46378346978e-06 | 0.388798519727 |
| charged | lapse | 48 | 0.3 | -5.18295270841e-06 | -5.46565898405e-06 | 0.408735718881 |
| high_em | gr | 24 | 0.3 | -1.78364395057e-05 | -2.01059929156e-05 | 0.775203964382 |
| high_em | gr | 36 | 0.3 | -1.85535178598e-05 | -2.01131416278e-05 | 0.799073414195 |
| high_em | gr | 48 | 0.3 | -1.89255590199e-05 | -2.01152216327e-05 | 0.812698365854 |
| high_em | gr | 72 | 0.3 | -1.93102039426e-05 | -2.01165428973e-05 | 0.826255709469 |
| high_em | gr | 96 | 0.3 | -1.9508284471e-05 | -2.01169808675e-05 | 0.831641780475 |
| high_em | gr | 24 | 0.15 | -1.78369262017e-05 | -2.01129722467e-05 | 0.77742163264 |
| high_em | gr | 36 | 0.15 | -1.85569730342e-05 | -2.0119623639e-05 | 0.800624214346 |
| high_em | gr | 48 | 0.15 | -1.89300086169e-05 | -2.01214300891e-05 | 0.813899901647 |
| high_em | lapse | 24 | 0.3 | -8.9182266157e-06 | -1.00565062537e-05 | 0.388798467628 |
| high_em | lapse | 48 | 0.3 | -9.4627957611e-06 | -1.0061120582e-05 | 0.408735719691 |

Raw endpoint centroid displacements, before any component subtraction:

| state | metric | BC | Rrho | h | Δz total | Δz matter | Δz charge | Δz r<12 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| neutral | gr | flat | 24 | 0.3 | -0.0143605493868 | -0.0143605493868 | -0.0146467551297 | -0.0143607225283 |
| neutral | gr | flat | 36 | 0.3 | -0.0143605493868 | -0.0143605493868 | -0.0146467551297 | -0.0143607225285 |
| neutral | gr | flat | 48 | 0.3 | -0.0143605493868 | -0.0143605493868 | -0.0146467551297 | -0.0143607225285 |
| neutral | gr | flat | 72 | 0.3 | -0.0143605493868 | -0.0143605493868 | -0.0146467551297 | -0.0143607225285 |
| neutral | gr | flat | 96 | 0.3 | -0.0143605493868 | -0.0143605493868 | -0.0146467551297 | -0.0143607225285 |
| neutral | gr | flat | 24 | 0.15 | -0.0143901309469 | -0.0143901309469 | -0.0146809133142 | -0.0143902157725 |
| neutral | gr | flat | 36 | 0.15 | -0.0143901309469 | -0.0143901309469 | -0.0146809133142 | -0.0143902157726 |
| neutral | gr | flat | 48 | 0.15 | -0.0143901309469 | -0.0143901309469 | -0.0146809133142 | -0.0143902157726 |
| neutral | lapse | flat | 24 | 0.3 | -0.0143431470664 | -0.0143431470664 | -0.0143385597268 | -0.014342688303 |
| neutral | lapse | flat | 48 | 0.3 | -0.0143431470664 | -0.0143431470664 | -0.0143385597268 | -0.0143426883031 |
| neutral | gr | curved_exact | 24 | 0.3 | -0.0143605493868 | -0.0143605493868 | -0.0146467551297 | -0.0143607225283 |
| neutral | gr | curved_exact | 36 | 0.3 | -0.0143605493868 | -0.0143605493868 | -0.0146467551297 | -0.0143607225285 |
| neutral | gr | curved_exact | 48 | 0.3 | -0.0143605493868 | -0.0143605493868 | -0.0146467551297 | -0.0143607225285 |
| neutral | gr | curved_exact | 72 | 0.3 | -0.0143605493868 | -0.0143605493868 | -0.0146467551297 | -0.0143607225285 |
| neutral | gr | curved_exact | 96 | 0.3 | -0.0143605493868 | -0.0143605493868 | -0.0146467551297 | -0.0143607225285 |
| neutral | gr | curved_exact | 24 | 0.15 | -0.0143901309469 | -0.0143901309469 | -0.0146809133142 | -0.0143902157725 |
| neutral | gr | curved_exact | 36 | 0.15 | -0.0143901309469 | -0.0143901309469 | -0.0146809133142 | -0.0143902157726 |
| neutral | gr | curved_exact | 48 | 0.15 | -0.0143901309469 | -0.0143901309469 | -0.0146809133142 | -0.0143902157726 |
| neutral | lapse | curved_exact | 24 | 0.3 | -0.0143431470664 | -0.0143431470664 | -0.0143385597268 | -0.014342688303 |
| neutral | lapse | curved_exact | 48 | 0.3 | -0.0143431470664 | -0.0143431470664 | -0.0143385597268 | -0.0143426883031 |
| charged | gr | flat | 24 | 0.3 | -0.0143241999447 | -0.0145073761239 | -0.0147829955777 | -0.0143864513633 |
| charged | gr | flat | 36 | 0.3 | -0.0143362837708 | -0.0145349593378 | -0.014810633056 | -0.014413770791 |
| charged | gr | flat | 48 | 0.3 | -0.0143426821856 | -0.0145492831755 | -0.0148249850175 | -0.0144279578124 |
| charged | gr | flat | 72 | 0.3 | -0.0143494287369 | -0.0145640987927 | -0.0148398297013 | -0.0144426319836 |
| charged | gr | flat | 96 | 0.3 | -0.01435296417 | -0.0145717302807 | -0.0148474761561 | -0.0144501906291 |
| charged | gr | flat | 24 | 0.15 | -0.0143506983282 | -0.0145337425943 | -0.0148136096382 | -0.0144126671469 |
| charged | gr | flat | 36 | 0.15 | -0.0143628508899 | -0.0145614896048 | -0.0148414111807 | -0.0144401476234 |
| charged | gr | flat | 48 | 0.15 | -0.0143692791773 | -0.0145758780659 | -0.014855827906 | -0.0144543979097 |
| charged | lapse | flat | 24 | 0.3 | -0.0143520999372 | -0.014555905209 | -0.0145516574506 | -0.0144149864037 |
| charged | lapse | flat | 48 | 0.3 | -0.0143499081506 | -0.0145768596932 | -0.0145726531966 | -0.0144357401631 |
| charged | gr | curved_exact | 24 | 0.3 | -0.0144104164607 | -0.0145948044132 | -0.0148705952851 | -0.0144730453201 |
| charged | gr | curved_exact | 36 | 0.3 | -0.0143954679491 | -0.0145950390554 | -0.0148708305709 | -0.0144732771464 |
| charged | gr | curved_exact | 48 | 0.3 | -0.014387802445 | -0.0145951111852 | -0.0148709028817 | -0.014473348464 |
| charged | gr | curved_exact | 72 | 0.3 | -0.0143799932701 | -0.0145951604361 | -0.0148709522471 | -0.0144733971885 |
| charged | gr | curved_exact | 96 | 0.3 | -0.0143760298844 | -0.0145951783694 | -0.0148709702194 | -0.0144734149387 |
| charged | gr | curved_exact | 24 | 0.15 | -0.0144373471495 | -0.0146216105431 | -0.0149016501312 | -0.0144996914669 |
| charged | gr | curved_exact | 36 | 0.15 | -0.0144222774094 | -0.0146218164256 | -0.0149018564644 | -0.0144998952289 |
| charged | gr | curved_exact | 48 | 0.15 | -0.0144145633122 | -0.0146218733985 | -0.0149019135591 | -0.0144999516239 |
| charged | lapse | curved_exact | 24 | 0.3 | -0.0143953415661 | -0.0145997545008 | -0.0145955926924 | -0.0144584172992 |
| charged | lapse | curved_exact | 48 | 0.3 | -0.0143726010932 | -0.0145999083838 | -0.0145957470657 | -0.0144585689234 |
| high_em | gr | flat | 24 | 0.3 | -0.0142761670877 | -0.0147086263512 | -0.0152265987683 | -0.0144231428049 |
| high_em | gr | flat | 36 | 0.3 | -0.0143054368636 | -0.014776279148 | -0.0152945215391 | -0.0144893168388 |
| high_em | gr | flat | 48 | 0.3 | -0.0143208655604 | -0.0148113782897 | -0.0153297606287 | -0.0145236490572 |
| high_em | gr | flat | 72 | 0.3 | -0.0143370908427 | -0.014847666097 | -0.0153661930756 | -0.0145591440819 |
| high_em | gr | flat | 96 | 0.3 | -0.0143455784213 | -0.0148663531393 | -0.0153849545914 | -0.0145774228934 |
| high_em | gr | flat | 24 | 0.15 | -0.0142960105518 | -0.0147280553846 | -0.0152482740782 | -0.0144423448671 |
| high_em | gr | flat | 36 | 0.15 | -0.0143254370596 | -0.0147960953966 | -0.0153165913296 | -0.0145088967278 |
| high_em | gr | flat | 48 | 0.15 | -0.0143409320821 | -0.0148313446931 | -0.015351984225 | -0.0145433751244 |
| high_em | lapse | flat | 24 | 0.3 | -0.0143675447387 | -0.0148472246783 | -0.0148449441051 | -0.014519245888 |
| high_em | lapse | flat | 48 | 0.3 | -0.0143623559524 | -0.0148986026871 | -0.0148965273021 | -0.0145695002711 |
| high_em | gr | curved_exact | 24 | 0.3 | -0.0144834193498 | -0.0149227393727 | -0.0154415650236 | -0.0146325787576 |
| high_em | gr | curved_exact | 36 | 0.3 | -0.0144474976388 | -0.0149234151676 | -0.0154422438824 | -0.0146332387611 |
| high_em | gr | curved_exact | 48 | 0.3 | -0.0144290872286 | -0.0149236116887 | -0.0154424412661 | -0.0146334307687 |
| high_em | gr | curved_exact | 72 | 0.3 | -0.014410344576 | -0.0149237364698 | -0.0154425665807 | -0.0146335527236 |
| high_em | gr | curved_exact | 96 | 0.3 | -0.0144008385228 | -0.0149237778162 | -0.0154426080995 | -0.0146335931455 |
| high_em | gr | curved_exact | 24 | 0.15 | -0.0145042014776 | -0.0149431257289 | -0.0154642204582 | -0.0146527119581 |
| high_em | gr | curved_exact | 36 | 0.15 | -0.0144680095862 | -0.0149437545854 | -0.0154648519699 | -0.0146533268055 |
| high_em | gr | curved_exact | 48 | 0.15 | -0.0144494932633 | -0.0149439253552 | -0.0154650234554 | -0.0146534937858 |
| high_em | lapse | curved_exact | 24 | 0.3 | -0.0144714914788 | -0.014954612195 | -0.0149527595716 | -0.014624287773 |
| high_em | lapse | curved_exact | 48 | 0.3 | -0.0144167853424 | -0.0149550492504 | -0.0149531988063 | -0.0146247138617 |

Releasing a flat-space profile in the external metric can excite an internal EM–matter dipole oscillation. The component/core centroids measure this internal response; they need not share the instantaneous or fitted acceleration of the complete system. The archive gives relative-centroid ranges and sampled turning-point counts, not a claimed normal-mode frequency from this short window. The figure shows both core-relative motion and EM–matter displacement. Only **total CoE and total momentum** enter the global comparison.

The lapse-only table uses matched `h=0.30` at both boxes and both BCs. It is not compared to a different-resolution GR preparation without labeling that difference. Its smaller dipole coefficient (`k=1`) and measured boundary/box dependence are retained explicitly above.

### 6.4 Joint grid/domain extrapolation and uncertainty (B1)

Let `x=24/Rrho` and `q=(h/0.30)^2`. Each BC is first fit on the coarse grid to `a_h0+c1 x+c2 x²`. The primary joint-grid fit is

`y = a0 + c1 x + c2 x² + q(d0+d1 x)`.

For a common infinite-radius limit, `a0` and `d0` are shared between BCs while each BC has its own finite-radius `c1,c2,d1`. The coefficients are all free; neither unit acceleration nor zero composition difference is imposed. The primary composition results fit paired `(a_state−a_neutral)/(−g)` directly at matched grids/boxes/BCs. The archive also contains separate absolute-acceleration fits.

Measured second-order grid shifts and fixed-box Richardson values are:

| state | BC | Rrho | coarse a/(−g) | fine a/(−g) | measured h² coefficient | fixed-box h→0 |
| --- | --- | --- | --- | --- | --- | --- |
| neutral | flat | 24 | 0.997640863931 | 0.999408500909 | -0.0261872144817 | 0.999997713235 |
| neutral | flat | 36 | 0.997640863931 | 0.999408500908 | -0.0261872144751 | 0.999997713233 |
| neutral | flat | 48 | 0.997640863931 | 0.999408500908 | -0.0261872144751 | 0.999997713233 |
| neutral | curved_exact | 24 | 0.997640863931 | 0.999408500909 | -0.0261872144817 | 0.999997713235 |
| neutral | curved_exact | 36 | 0.997640863931 | 0.999408500908 | -0.0261872144751 | 0.999997713233 |
| neutral | curved_exact | 48 | 0.997640863931 | 0.999408500908 | -0.0261872144751 | 0.999997713233 |
| charged | flat | 24 | 0.995167946925 | 0.996682247458 | -0.0224340819682 | 0.997187014302 |
| charged | flat | 36 | 0.996006676099 | 0.99752606274 | -0.022509431726 | 0.998032524954 |
| charged | flat | 48 | 0.996450783617 | 0.997972411705 | -0.0225426383398 | 0.998479621068 |
| charged | curved_exact | 24 | 1.00115520583 | 1.00269950209 | -0.0228784631768 | 1.00321426751 |
| charged | curved_exact | 36 | 1.00011668368 | 1.0016528861 | -0.0227585544179 | 1.00216495358 |
| charged | curved_exact | 48 | 0.999584130588 | 1.00111712915 | -0.0227110897484 | 1.00162812867 |
| high_em | flat | 24 | 0.991813659388 | 0.992879865244 | -0.0157956423095 | 0.993235267196 |
| high_em | flat | 36 | 0.993845564849 | 0.994923172273 | -0.0159645544245 | 0.995282374747 |
| high_em | flat | 48 | 0.994916620027 | 0.995999109187 | -0.0160368764561 | 0.996359938908 |
| high_em | curved_exact | 24 | 1.00620702911 | 1.0073377028 | -0.016750721378 | 1.00771459403 |
| high_em | curved_exact | 36 | 1.00371147065 | 1.00482413156 | -0.0164838653022 | 1.00519501852 |
| high_em | curved_exact | 48 | 1.00243245064 | 1.00353814775 | -0.0163806978253 | 1.00390671345 |

The analysis policy was saved before inspecting the new PDE results. Sensitivity fits use inverse-radius/grid-shift degree pairs `(2,0),(2,1),(2,2),(3,1)`, all boxes, `Rmin=36`, each leave-one-box-out subset, and time windows `[0,12]`, `[2,12]`, `[0,10]`. Only deficient-rank or nonpositive-residual-dof fits are excluded. The expanded envelope is the union of each admissible fit’s intercept ± twice its residual-scaled fit SE; the unexpanded model/window range is also given. These are **deterministic numerical sensitivity ranges, not statistical confidence intervals**. No model is selected or rejected because its limit is near a desired physical value.

| target | BC fit | coarse R→∞ | joint h→0,R→∞ | fit SE | RMS residual | model/window range | expanded range | fits |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| neutral | flat | 0.997640863931 | 0.999997713233 | 5.38173399797e-13 | 6.36681808907e-14 | [0.999995093100164, 1.0000010320308037] | [0.9999950930964436, 1.000001032033272] | 60 |
| neutral | curved_exact | 0.997640863931 | 0.999997713233 | 5.3755324409e-13 | 6.35948138574e-14 | [0.9999950931001682, 1.0000010320308022] | [0.9999950930964709, 1.0000010320332702] | 60 |
| neutral | common | 0.997640863931 | 0.999997713233 | 3.2948184497e-13 | 6.36525883947e-14 | [0.9999950931001667, 1.0000010320308026] | [0.9999950930983126, 1.000001032032038] | 72 |
| charged | flat | 0.99791816283 | 0.999951750754 | 1.46775548629e-05 | 1.73641658691e-06 | [0.999902558889745, 0.9999964102676528] | [0.9997982207938867, 1.0000173077711145] | 60 |
| charged | curved_exact | 0.997927990427 | 0.999957794427 | 3.05367854647e-06 | 3.61263039295e-07 | [0.9999449409338707, 0.9999914871166886] | [0.9999328715957891, 1.00001996412914] | 60 |
| charged | common | 0.997923076628 | 0.999954772591 | 8.74643270604e-06 | 1.68972308932e-06 | [0.999935198313438, 0.999977441872402] | [0.9998764735488582, 1.0000160942308407] | 72 |
| high_em | flat | 0.998437502527 | 0.999890368118 | 3.55812545487e-05 | 4.20941234141e-06 | [0.9997755385764799, 0.9999922860330245] | [0.9995230706905474, 1.0000427595243182] | 60 |
| high_em | curved_exact | 0.998459711497 | 0.999902480384 | 6.59813445892e-06 | 7.80587108969e-07 | [0.9998785838416601, 0.9999721350711143] | [0.9998493728242794, 1.0000359458319936] | 60 |
| high_em | common | 0.998448607012 | 0.999896424251 | 2.08102424139e-05 | 4.02033014865e-06 | [0.9998523100784735, 0.9999459906663709] | [0.9997147819528656, 1.0000408053892744] | 72 |
| charged_minus_neutral | flat | 0.000277298898952 | -4.59624792042e-05 | 1.46775553183e-05 | 1.73641664079e-06 | [-9.253421524726683e-05, -4.621759464975227e-06] | [-0.0001968723127878823, 1.6275744225581087e-05] | 60 |
| charged_minus_neutral | curved_exact | 0.000287126496122 | -3.99188058855e-05 | 3.05367802623e-06 | 3.61262977749e-07 | [-5.015216629620195e-05, -9.544912573529314e-06] | [-6.222150068115805e-05, 1.8932099178344212e-05] | 60 |
| charged_minus_neutral | common | 0.000282212697537 | -4.29406425448e-05 | 8.74643281522e-06 | 1.68972311042e-06 | [-5.989479155282475e-05, -2.3590155946057296e-05] | [-0.00011861955624751206, 1.5062203059629918e-05] | 72 |
| high_em_minus_neutral | flat | 0.00079663859633 | -0.00010734511566 | 3.55812550048e-05 | 4.20941239537e-06 | [-0.0002203836197902542, -8.05243920013209e-06] | [-0.00047281694585228076, 4.241302423638695e-05] | 60 |
| high_em_minus_neutral | curved_exact | 0.000818847566519 | -9.52328492635e-05 | 6.5981339341e-06 | 7.8058704688e-07 | [-0.00011709179091143787, -2.8896958147819714e-05] | [-0.0001460287750571486, 3.491380203141399e-05] | 60 |
| high_em_minus_neutral | common | 0.000807743081424 | -0.000101288982462 | 2.08102425289e-05 | 4.02033017086e-06 | [-0.0001436188962144755, -5.4317722954417924e-05] | [-0.0002811767228457089, 4.051540223768837e-05] | 72 |

Every coefficient, singular value, residual, covariance, observation list and exclusion is retained in `analysis.json.gz` under `round2.fits`. The inverse-radius continuation is empirical over the prescribed weak-gradient sequence (`g Rrho<=0.0192`); it is not proof of a uniform large-`gR` limit of this non-asymptotically-flat external metric.

The common-limit expanded sensitivity ranges include zero for both compositions. These fits do not resolve a nonzero residual composition difference within that numerical sensitivity. Their central estimates and full envelopes remain reported without rounding them to zero. The leading `h²` correction is the assumed formal second-order discretization model, tested for box dependence by three matched coarse/fine pairs per BC and state; two resolutions alone do not independently measure an asymptotic convergence order. No tighter error bound follows from the primary fit SE alone.

### 6.5 Conservation and review dispositions

| state | metric | BC | Rrho | h | max |ΔH|/H | max |ΔQ+|/Q+ | max |ΔQ−|/Q− | max Gauss density |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| neutral | gr | flat | 24 | 0.3 | 1.35506689203e-07 | 3.33066907388e-16 | 5.55111512313e-16 | 4.08807752491e-15 |
| neutral | gr | flat | 36 | 0.3 | 1.35506689647e-07 | 4.4408920985e-16 | 4.4408920985e-16 | 4.08930953377e-15 |
| neutral | gr | flat | 48 | 0.3 | 1.35506689647e-07 | 4.4408920985e-16 | 4.4408920985e-16 | 4.08963532335e-15 |
| neutral | gr | flat | 72 | 0.3 | 1.35506689869e-07 | 4.4408920985e-16 | 3.33066907388e-16 | 4.08787531069e-15 |
| neutral | gr | flat | 96 | 0.3 | 1.35506690091e-07 | 5.55111512313e-16 | 6.66133814775e-16 | 4.08978511166e-15 |
| neutral | gr | flat | 24 | 0.15 | 8.48445580459e-09 | 4.4408920985e-16 | 4.4408920985e-16 | 8.52962301126e-15 |
| neutral | gr | flat | 36 | 0.15 | 8.48445669277e-09 | 6.66133814775e-16 | 4.4408920985e-16 | 8.52606411231e-15 |
| neutral | gr | flat | 48 | 0.15 | 8.48445647073e-09 | 6.66133814775e-16 | 6.66133814775e-16 | 8.53179529842e-15 |
| neutral | lapse | flat | 24 | 0.3 | 1.35514811817e-07 | 3.33066907388e-16 | 5.55111512313e-16 | 4.44816571365e-15 |
| neutral | lapse | flat | 48 | 0.3 | 1.35514811594e-07 | 4.4408920985e-16 | 3.33066907388e-16 | 4.45048347974e-15 |
| neutral | gr | curved_exact | 24 | 0.3 | 1.35506689203e-07 | 3.33066907388e-16 | 5.55111512313e-16 | 4.04448413327e-15 |
| neutral | gr | curved_exact | 36 | 0.3 | 1.35506689647e-07 | 4.4408920985e-16 | 4.4408920985e-16 | 4.0890499007e-15 |
| neutral | gr | curved_exact | 48 | 0.3 | 1.35506689647e-07 | 4.4408920985e-16 | 4.4408920985e-16 | 4.08955293978e-15 |
| neutral | gr | curved_exact | 72 | 0.3 | 1.35506689869e-07 | 4.4408920985e-16 | 3.33066907388e-16 | 4.08746339283e-15 |
| neutral | gr | curved_exact | 96 | 0.3 | 1.35506690091e-07 | 5.55111512313e-16 | 6.66133814775e-16 | 4.08837460506e-15 |
| neutral | gr | curved_exact | 24 | 0.15 | 8.48445580459e-09 | 4.4408920985e-16 | 4.4408920985e-16 | 8.53355031814e-15 |
| neutral | gr | curved_exact | 36 | 0.15 | 8.48445669277e-09 | 6.66133814775e-16 | 4.4408920985e-16 | 8.5278886766e-15 |
| neutral | gr | curved_exact | 48 | 0.15 | 8.48445647073e-09 | 6.66133814775e-16 | 6.66133814775e-16 | 8.5300770125e-15 |
| neutral | lapse | curved_exact | 24 | 0.3 | 1.35514811817e-07 | 3.33066907388e-16 | 5.55111512313e-16 | 4.45165245269e-15 |
| neutral | lapse | curved_exact | 48 | 0.3 | 1.35514811594e-07 | 4.4408920985e-16 | 3.33066907388e-16 | 4.44996879045e-15 |
| charged | gr | flat | 24 | 0.3 | 1.03519605998e-07 | 4.4408920985e-16 | — | 6.11600392815e-12 |
| charged | gr | flat | 36 | 0.3 | 1.03410514374e-07 | 2.22044604925e-16 | — | 5.02862915477e-12 |
| charged | gr | flat | 48 | 0.3 | 1.03354913294e-07 | 2.22044604925e-16 | — | 3.00102327972e-12 |
| charged | gr | flat | 72 | 0.3 | 1.03298442244e-07 | 4.4408920985e-16 | — | 3.54602490072e-12 |
| charged | gr | flat | 96 | 0.3 | 1.03269832463e-07 | 4.4408920985e-16 | — | 2.63819157606e-12 |
| charged | gr | flat | 24 | 0.15 | 6.48354614441e-09 | 4.4408920985e-16 | — | 2.85609175185e-11 |
| charged | gr | flat | 36 | 0.15 | 6.47667430798e-09 | 5.55111512313e-16 | — | 1.79109203438e-11 |
| charged | gr | flat | 48 | 0.15 | 6.47317821567e-09 | 4.4408920985e-16 | — | 1.46278166052e-11 |
| charged | lapse | flat | 24 | 0.3 | 1.03526796247e-07 | 2.22044604925e-16 | — | 6.64985977301e-12 |
| charged | lapse | flat | 48 | 0.3 | 1.03362158832e-07 | 2.22044604925e-16 | — | 3.60689578704e-12 |
| charged | gr | curved_exact | 24 | 0.3 | 1.03519428585e-07 | 2.22044604925e-16 | — | 4.10459086743e-12 |
| charged | gr | curved_exact | 36 | 0.3 | 1.03410390029e-07 | 4.4408920985e-16 | — | 3.66348479054e-12 |
| charged | gr | curved_exact | 48 | 0.3 | 1.03354815817e-07 | 4.4408920985e-16 | — | 4.38655078761e-12 |
| charged | gr | curved_exact | 72 | 0.3 | 1.0329837119e-07 | 2.22044604925e-16 | — | 3.46840643501e-12 |
| charged | gr | curved_exact | 96 | 0.3 | 1.03269773843e-07 | 4.4408920985e-16 | — | 3.2270019998e-12 |
| charged | gr | curved_exact | 24 | 0.15 | 6.48350217958e-09 | 4.4408920985e-16 | — | 2.11767024277e-11 |
| charged | gr | curved_exact | 36 | 0.15 | 6.47664410991e-09 | 4.4408920985e-16 | — | 2.83399856386e-11 |
| charged | gr | curved_exact | 48 | 0.15 | 6.47315512303e-09 | 4.4408920985e-16 | — | 2.49814246046e-11 |
| charged | lapse | curved_exact | 24 | 0.3 | 1.03526765605e-07 | 4.4408920985e-16 | — | 5.07978829212e-12 |
| charged | lapse | curved_exact | 48 | 0.3 | 1.03362141513e-07 | 2.22044604925e-16 | — | 4.45010768583e-12 |
| high_em | gr | flat | 24 | 0.3 | 5.36083806235e-08 | 2.22044604925e-16 | — | 1.37025138377e-11 |
| high_em | gr | flat | 36 | 0.3 | 5.34729265311e-08 | 3.33066907388e-16 | — | 1.12091038929e-11 |
| high_em | gr | flat | 48 | 0.3 | 5.34040420774e-08 | 2.22044604925e-16 | — | 7.5456324567e-12 |
| high_em | gr | flat | 72 | 0.3 | 5.33341850684e-08 | 3.33066907388e-16 | — | 6.21087304439e-12 |
| high_em | gr | flat | 96 | 0.3 | 5.32988340129e-08 | 4.4408920985e-16 | — | 4.43340527451e-12 |
| high_em | gr | flat | 24 | 0.15 | 3.3694893542e-09 | 6.66133814775e-16 | — | 6.04673773522e-11 |
| high_em | gr | flat | 36 | 0.15 | 3.36091865449e-09 | 5.55111512313e-16 | — | 3.44768674678e-11 |
| high_em | gr | flat | 48 | 0.15 | 3.35656769046e-09 | 4.4408920985e-16 | — | 3.26315684992e-11 |
| high_em | lapse | flat | 24 | 0.3 | 5.35953710301e-08 | 2.22044604925e-16 | — | 1.60331820622e-11 |
| high_em | lapse | flat | 48 | 0.3 | 5.33911834744e-08 | 2.22044604925e-16 | — | 7.46568486017e-12 |
| high_em | gr | curved_exact | 24 | 0.3 | 5.36080950742e-08 | 2.22044604925e-16 | — | 1.23416434006e-11 |
| high_em | gr | curved_exact | 36 | 0.3 | 5.34727275792e-08 | 3.33066907388e-16 | — | 6.95180543458e-12 |
| high_em | gr | curved_exact | 48 | 0.3 | 5.34038870903e-08 | 2.22044604925e-16 | — | 7.10931020817e-12 |
| high_em | gr | curved_exact | 72 | 0.3 | 5.3334073824e-08 | 2.22044604925e-16 | — | 7.67349719098e-12 |
| high_em | gr | curved_exact | 96 | 0.3 | 5.32987438628e-08 | 4.4408920985e-16 | — | 6.58626891621e-12 |
| high_em | gr | curved_exact | 24 | 0.15 | 3.36941807788e-09 | 4.4408920985e-16 | — | 5.29955015535e-11 |
| high_em | gr | curved_exact | 36 | 0.15 | 3.36086958264e-09 | 4.4408920985e-16 | — | 3.30658313697e-11 |
| high_em | gr | curved_exact | 48 | 0.15 | 3.35653016492e-09 | 4.4408920985e-16 | — | 4.79233021588e-11 |
| high_em | lapse | curved_exact | 24 | 0.3 | 5.35953064151e-08 | 2.22044604925e-16 | — | 1.00464298576e-11 |
| high_em | lapse | curved_exact | 48 | 0.3 | 5.33911483913e-08 | 2.22044604925e-16 | — | 9.16229618597e-12 |

| Finding | Author revision supplied for Round 2 |
|---|---|
| B2 | Exact weighted exterior and flux derived; configurable curved Dirichlet data; initial core-field mechanism measured and attribution corrected |
| B1 | Five coarse and three fine boxes, both BCs; separate and common free limits with explicit model/grid/window uncertainty for charged and higher-EM states |
| N1 | Repeated stationary box row deduplicated; its N=600 and N=1200 independent checks retained in one analysis entry |
| N2 | Potential-derivative and tensor-pullback routes replace the old tautological subtraction as magnetic-field evidence; old boost run retained |
| N3 | `p_R`, non-isotropic `s_sigma`, and isotropic Paper-4 `s_cov=−1/2` distinction made explicit |
| N4 | Komar/ADM equality identified as exact stationary consistency; no separate boosted self-gravitating `M_in` claim |
| N5–N6 | Flat-boost endpoint statement scoped; gravity core/EM–matter motion distinguished from global equivalence observables |
| N7 | Matched lapse-only box/BC controls tabulated |

![Visually inspected revised figure](figures/path_b_stage2_b2.png)

## 7. Targeted Round-3 gradient and resolution revision

The user reports literal independent Round-2 verdict **`REVISE`**, narrow and analysis-level, with earlier B2/N1–N7 and B1 in substance closed. These are attributed review statements. The stationary B2-A/B/C stack and all 110 prior run records/raw outputs are untouched. The axisymmetric evolution source is also unchanged from Round 2. New scripts read existing states and saved trajectories; none replay B1 or prior B2 runs.

### 7.1 Symbolic uniform-field term and independently computed coefficient

The guarded SymPy supplement expands the actual exponential, differentiates its linear-in-z term, substitutes `C=alpha Qnet/(4 pi)`, and divides the force `Qnet E_z` by `−g E_rest`. It also verifies a spherical interior polynomial that matches the curved-minus-flat boundary expansion through second order. Its weighted-Laplace residual begins at third order, establishing that the linear second-order field reaches the interior. The remaining even-in-z second-order terms are retained symbolically; the coefficient below identifies the uniform contribution, not every finite-box effect.

| state | metric | k | Qnet | Erest | predicted d[a/(−g)]/dg |
| --- | --- | --- | --- | --- | --- |
| neutral | gr | 2 | -1.42108547152e-14 | 144.803982813 | -1.1098135621e-33 |
| neutral | lapse | 1 | -1.42108547152e-14 | 144.803982813 | -2.77453390525e-34 |
| charged | gr | 2 | 208.599836265 | 186.882627036 | -0.185288784341 |
| charged | lapse | 1 | 208.599836265 | 186.882627036 | -0.0463221960852 |
| high_em | gr | 2 | 441.484573166 | 350.046788565 | -0.443093218756 |
| high_em | lapse | 1 | 441.484573166 | 350.046788565 | -0.110773304689 |

### 7.2 New controls, matched sampling and raw observations

There are 81 new PDE runs: the requested gradient and resolution controls, matched flat lapse-only controls, and a crossed gradient/resolution ladder at `Rrho=48` under both BCs. The crossed ladder samples all three gradients at `h=.30,.20,.15`; it identifies mixed `g h²` and `g h⁴` terms that the coarse-only gradient sweep cannot separate from an intercept shift. Before this addition the sampling obeyed `(q−1)(G−1)=0`, with `q=(h/.30)²` and `G=g/(2e-4)`. The additional preparation changes only the discretization and prescribed metric gradient.

All drops use `tau=12`, `Zhalf=Rrho+6`, `dt=h/10`. The finer reference-gradient curved ladder uses `h=.30,.20,.15` at R24/36/48 and adds `.10` at R24. Temporal fits select actual samples at common spacing `Delta tau=.30`, so changing the sample cadence at h=.20 does not change the fit times. They use quadratic CoE fits over `[0,12]`, `[2.1,12]` and `[0,9.9]`. Saved raw observations are emitted before fit-rank exclusions. No new elliptic solve or time step is used when reanalyzing a reused trajectory.

| state | metric | BC | Rrho | h | g | origin | raw a/(−g) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| neutral | gr | flat | 24 | 0.3 | 0.0002 | reused_without_replay | 0.997638782488 |
| neutral | gr | flat | 36 | 0.3 | 0.0002 | reused_without_replay | 0.997638782488 |
| neutral | gr | flat | 48 | 0.3 | 0.0002 | reused_without_replay | 0.997638782488 |
| neutral | gr | flat | 72 | 0.3 | 0.0002 | reused_without_replay | 0.997638782488 |
| neutral | gr | flat | 96 | 0.3 | 0.0002 | reused_without_replay | 0.997638782488 |
| neutral | gr | flat | 24 | 0.15 | 0.0002 | reused_without_replay | 0.999407936626 |
| neutral | gr | flat | 36 | 0.15 | 0.0002 | reused_without_replay | 0.999407936625 |
| neutral | gr | flat | 48 | 0.15 | 0.0002 | reused_without_replay | 0.999407936625 |
| neutral | lapse | flat | 24 | 0.3 | 0.0002 | reused_without_replay | 0.995504218462 |
| neutral | lapse | flat | 48 | 0.3 | 0.0002 | reused_without_replay | 0.995504218462 |
| neutral | gr | curved_exact | 24 | 0.3 | 0.0002 | reused_without_replay | 0.997638782488 |
| neutral | gr | curved_exact | 36 | 0.3 | 0.0002 | reused_without_replay | 0.997638782488 |
| neutral | gr | curved_exact | 48 | 0.3 | 0.0002 | reused_without_replay | 0.997638782488 |
| neutral | gr | curved_exact | 72 | 0.3 | 0.0002 | reused_without_replay | 0.997638782488 |
| neutral | gr | curved_exact | 96 | 0.3 | 0.0002 | reused_without_replay | 0.997638782488 |
| neutral | gr | curved_exact | 24 | 0.15 | 0.0002 | reused_without_replay | 0.999407936626 |
| neutral | gr | curved_exact | 36 | 0.15 | 0.0002 | reused_without_replay | 0.999407936625 |
| neutral | gr | curved_exact | 48 | 0.15 | 0.0002 | reused_without_replay | 0.999407936625 |
| neutral | lapse | curved_exact | 24 | 0.3 | 0.0002 | reused_without_replay | 0.995504218462 |
| neutral | lapse | curved_exact | 48 | 0.3 | 0.0002 | reused_without_replay | 0.995504218462 |
| charged | gr | flat | 24 | 0.3 | 0.0002 | reused_without_replay | 0.995165514395 |
| charged | gr | flat | 36 | 0.3 | 0.0002 | reused_without_replay | 0.996004246192 |
| charged | gr | flat | 48 | 0.3 | 0.0002 | reused_without_replay | 0.996448355128 |
| charged | gr | flat | 72 | 0.3 | 0.0002 | reused_without_replay | 0.996916633054 |
| charged | gr | flat | 96 | 0.3 | 0.0002 | reused_without_replay | 0.997162030774 |
| charged | gr | flat | 24 | 0.15 | 0.0002 | reused_without_replay | 0.996681595247 |
| charged | gr | flat | 36 | 0.15 | 0.0002 | reused_without_replay | 0.997525411104 |
| charged | gr | flat | 48 | 0.15 | 0.0002 | reused_without_replay | 0.997971760376 |
| charged | lapse | flat | 24 | 0.3 | 0.0002 | reused_without_replay | 0.996273549228 |
| charged | lapse | flat | 48 | 0.3 | 0.0002 | reused_without_replay | 0.996122000546 |
| charged | gr | curved_exact | 24 | 0.3 | 0.0002 | reused_without_replay | 1.00115277385 |
| charged | gr | curved_exact | 36 | 0.3 | 0.0002 | reused_without_replay | 1.0001142543 |
| charged | gr | curved_exact | 48 | 0.3 | 0.0002 | reused_without_replay | 0.999581702586 |
| charged | gr | curved_exact | 72 | 0.3 | 0.0002 | reused_without_replay | 0.99903916788 |
| charged | gr | curved_exact | 96 | 0.3 | 0.0002 | reused_without_replay | 0.998763815585 |
| charged | gr | curved_exact | 24 | 0.15 | 0.0002 | reused_without_replay | 1.00269884961 |
| charged | gr | curved_exact | 36 | 0.15 | 0.0002 | reused_without_replay | 1.00165223431 |
| charged | gr | curved_exact | 48 | 0.15 | 0.0002 | reused_without_replay | 1.0011164777 |
| charged | lapse | curved_exact | 24 | 0.3 | 0.0002 | reused_without_replay | 0.999276451483 |
| charged | lapse | curved_exact | 48 | 0.3 | 0.0002 | reused_without_replay | 0.997697902972 |
| high_em | gr | flat | 24 | 0.3 | 0.0002 | reused_without_replay | 0.991814365166 |
| high_em | gr | flat | 36 | 0.3 | 0.0002 | reused_without_replay | 0.993846267513 |
| high_em | gr | flat | 48 | 0.3 | 0.0002 | reused_without_replay | 0.994917321181 |
| high_em | gr | flat | 72 | 0.3 | 0.0002 | reused_without_replay | 0.996043683633 |
| high_em | gr | flat | 96 | 0.3 | 0.0002 | reused_without_replay | 0.996632900198 |
| high_em | gr | flat | 24 | 0.15 | 0.0002 | reused_without_replay | 0.992879991218 |
| high_em | gr | flat | 36 | 0.15 | 0.0002 | reused_without_replay | 0.994923297393 |
| high_em | gr | flat | 48 | 0.15 | 0.0002 | reused_without_replay | 0.995999233893 |
| high_em | lapse | flat | 24 | 0.3 | 0.0002 | reused_without_replay | 0.997568431367 |
| high_em | lapse | flat | 48 | 0.3 | 0.0002 | reused_without_replay | 0.997209024778 |
| high_em | gr | curved_exact | 24 | 0.3 | 0.0002 | reused_without_replay | 1.00620773113 |
| high_em | gr | curved_exact | 36 | 0.3 | 0.0002 | reused_without_replay | 1.00371217088 |
| high_em | gr | curved_exact | 48 | 0.3 | 0.0002 | reused_without_replay | 1.00243314997 |
| high_em | gr | curved_exact | 72 | 0.3 | 0.0002 | reused_without_replay | 1.00113104542 |
| high_em | gr | curved_exact | 96 | 0.3 | 0.0002 | reused_without_replay | 1.00047063436 |
| high_em | gr | curved_exact | 24 | 0.15 | 0.0002 | reused_without_replay | 1.00733782721 |
| high_em | gr | curved_exact | 36 | 0.15 | 0.0002 | reused_without_replay | 1.00482425564 |
| high_em | gr | curved_exact | 48 | 0.15 | 0.0002 | reused_without_replay | 1.00353827167 |
| high_em | lapse | curved_exact | 24 | 0.3 | 0.0002 | reused_without_replay | 1.00478740658 |
| high_em | lapse | curved_exact | 48 | 0.3 | 0.0002 | reused_without_replay | 1.00098907623 |
| neutral | gr | curved_exact | 24 | 0.3 | 0.0001 | round3_new | 0.997644958218 |
| neutral | gr | curved_exact | 48 | 0.3 | 0.0001 | round3_new | 0.997644958217 |
| neutral | gr | curved_exact | 96 | 0.3 | 0.0001 | round3_new | 0.997644958217 |
| neutral | gr | flat | 48 | 0.3 | 0.0001 | round3_new | 0.997644958217 |
| neutral | gr | flat | 96 | 0.3 | 0.0001 | round3_new | 0.997644958217 |
| neutral | lapse | curved_exact | 48 | 0.3 | 0.0001 | round3_new | 0.995507792326 |
| neutral | lapse | flat | 48 | 0.3 | 0.0001 | round3_new | 0.995507792326 |
| neutral | gr | curved_exact | 24 | 0.3 | 0.0004 | round3_new | 0.997614080089 |
| neutral | gr | curved_exact | 48 | 0.3 | 0.0004 | round3_new | 0.997614080088 |
| neutral | gr | curved_exact | 96 | 0.3 | 0.0004 | round3_new | 0.997614080088 |
| neutral | gr | flat | 48 | 0.3 | 0.0004 | round3_new | 0.997614080088 |
| neutral | gr | flat | 96 | 0.3 | 0.0004 | round3_new | 0.997614080088 |
| neutral | lapse | curved_exact | 48 | 0.3 | 0.0004 | round3_new | 0.995489923195 |
| neutral | lapse | flat | 48 | 0.3 | 0.0004 | round3_new | 0.995489923195 |
| neutral | gr | curved_exact | 24 | 0.2 | 0.0002 | round3_new | 0.99895178983 |
| neutral | gr | curved_exact | 36 | 0.2 | 0.0002 | round3_new | 0.998951789829 |
| neutral | gr | curved_exact | 48 | 0.2 | 0.0002 | round3_new | 0.998951789829 |
| neutral | gr | curved_exact | 24 | 0.1 | 0.0002 | round3_new | 0.999732678746 |
| charged | gr | curved_exact | 24 | 0.3 | 0.0001 | round3_new | 1.00117752189 |
| charged | gr | curved_exact | 48 | 0.3 | 0.0001 | round3_new | 0.999606410057 |
| charged | gr | curved_exact | 96 | 0.3 | 0.0001 | round3_new | 0.998788498657 |
| charged | gr | flat | 48 | 0.3 | 0.0001 | round3_new | 0.996454573678 |
| charged | gr | flat | 96 | 0.3 | 0.0001 | round3_new | 0.997168318392 |
| charged | lapse | curved_exact | 48 | 0.3 | 0.0001 | round3_new | 0.997706127368 |
| charged | lapse | flat | 48 | 0.3 | 0.0001 | round3_new | 0.996125588533 |
| charged | gr | curved_exact | 24 | 0.3 | 0.0004 | round3_new | 1.00109085895 |
| charged | gr | curved_exact | 48 | 0.3 | 0.0004 | round3_new | 0.999519894856 |
| charged | gr | curved_exact | 96 | 0.3 | 0.0004 | round3_new | 0.998702089581 |
| charged | gr | flat | 48 | 0.3 | 0.0004 | round3_new | 0.996423481455 |
| charged | gr | flat | 96 | 0.3 | 0.0004 | round3_new | 0.997136880885 |
| charged | lapse | curved_exact | 48 | 0.3 | 0.0004 | round3_new | 0.997674260064 |
| charged | lapse | flat | 48 | 0.3 | 0.0004 | round3_new | 0.996107648801 |
| charged | gr | curved_exact | 24 | 0.2 | 0.0002 | round3_new | 1.00229845231 |
| charged | gr | curved_exact | 36 | 0.2 | 0.0002 | round3_new | 1.00125440299 |
| charged | gr | curved_exact | 48 | 0.2 | 0.0002 | round3_new | 1.00071964466 |
| charged | gr | curved_exact | 24 | 0.1 | 0.0002 | round3_new | 1.00298539742 |
| high_em | gr | curved_exact | 24 | 0.3 | 0.0001 | round3_new | 1.00625852401 |
| high_em | gr | curved_exact | 48 | 0.3 | 0.0001 | round3_new | 1.00248374632 |
| high_em | gr | curved_exact | 96 | 0.3 | 0.0001 | round3_new | 1.00052112129 |
| high_em | gr | flat | 48 | 0.3 | 0.0001 | round3_new | 0.994923568473 |
| high_em | gr | flat | 96 | 0.3 | 0.0001 | round3_new | 0.996639313076 |
| high_em | lapse | curved_exact | 48 | 0.3 | 0.0001 | round3_new | 1.00100374356 |
| high_em | lapse | flat | 48 | 0.3 | 0.0001 | round3_new | 0.99721257114 |
| high_em | gr | curved_exact | 24 | 0.3 | 0.0004 | round3_new | 1.00609369267 |
| high_em | gr | curved_exact | 48 | 0.3 | 0.0004 | round3_new | 1.00231956737 |
| high_em | gr | curved_exact | 96 | 0.3 | 0.0004 | round3_new | 1.00035734978 |
| high_em | gr | flat | 48 | 0.3 | 0.0004 | round3_new | 0.994892332486 |
| high_em | gr | flat | 96 | 0.3 | 0.0004 | round3_new | 0.99660724929 |
| high_em | lapse | curved_exact | 48 | 0.3 | 0.0004 | round3_new | 1.00095260546 |
| high_em | lapse | flat | 48 | 0.3 | 0.0004 | round3_new | 0.997194839543 |
| high_em | gr | curved_exact | 24 | 0.2 | 0.0002 | round3_new | 1.00704358043 |
| high_em | gr | curved_exact | 36 | 0.2 | 0.0002 | round3_new | 1.00453580144 |
| high_em | gr | curved_exact | 48 | 0.2 | 0.0002 | round3_new | 1.00325202489 |
| high_em | gr | curved_exact | 24 | 0.1 | 0.0002 | round3_new | 1.00755031192 |
| neutral | gr | flat | 48 | 0.2 | 0.0001 | round3_crossed_grid | 0.998957939774 |
| neutral | gr | flat | 48 | 0.2 | 0.0004 | round3_crossed_grid | 0.998927190565 |
| neutral | gr | flat | 48 | 0.15 | 0.0001 | round3_crossed_grid | 0.999414077578 |
| neutral | gr | flat | 48 | 0.15 | 0.0004 | round3_crossed_grid | 0.999383373327 |
| neutral | gr | curved_exact | 48 | 0.2 | 0.0001 | round3_crossed_grid | 0.998957939774 |
| neutral | gr | curved_exact | 48 | 0.2 | 0.0004 | round3_crossed_grid | 0.998927190565 |
| neutral | gr | curved_exact | 48 | 0.15 | 0.0001 | round3_crossed_grid | 0.999414077578 |
| neutral | gr | curved_exact | 48 | 0.15 | 0.0004 | round3_crossed_grid | 0.999383373327 |
| neutral | gr | flat | 48 | 0.2 | 0.0002 | round3_crossed_grid | 0.998951789829 |
| charged | gr | flat | 48 | 0.2 | 0.0001 | round3_crossed_grid | 0.997584411236 |
| charged | gr | flat | 48 | 0.2 | 0.0004 | round3_crossed_grid | 0.997553438771 |
| charged | gr | flat | 48 | 0.15 | 0.0001 | round3_crossed_grid | 0.997977946609 |
| charged | gr | flat | 48 | 0.15 | 0.0004 | round3_crossed_grid | 0.997947015987 |
| charged | gr | curved_exact | 48 | 0.2 | 0.0001 | round3_crossed_grid | 1.00074435742 |
| charged | gr | curved_exact | 48 | 0.2 | 0.0004 | round3_crossed_grid | 1.00065787473 |
| charged | gr | curved_exact | 48 | 0.15 | 0.0001 | round3_crossed_grid | 1.00114119228 |
| charged | gr | curved_exact | 48 | 0.15 | 0.0004 | round3_crossed_grid | 1.00105472102 |
| charged | gr | flat | 48 | 0.2 | 0.0002 | round3_crossed_grid | 0.997578216636 |
| high_em | gr | flat | 48 | 0.2 | 0.0001 | round3_crossed_grid | 0.995726061486 |
| high_em | gr | flat | 48 | 0.2 | 0.0004 | round3_crossed_grid | 0.995694940278 |
| high_em | gr | flat | 48 | 0.15 | 0.0001 | round3_crossed_grid | 0.996005450194 |
| high_em | gr | flat | 48 | 0.15 | 0.0004 | round3_crossed_grid | 0.995974369202 |
| high_em | gr | curved_exact | 48 | 0.2 | 0.0001 | round3_crossed_grid | 1.0033026507 |
| high_em | gr | curved_exact | 48 | 0.2 | 0.0004 | round3_crossed_grid | 1.00313843015 |
| high_em | gr | curved_exact | 48 | 0.15 | 0.0001 | round3_crossed_grid | 1.00358890779 |
| high_em | gr | curved_exact | 48 | 0.15 | 0.0004 | round3_crossed_grid | 1.00342467266 |
| high_em | gr | flat | 48 | 0.2 | 0.0002 | round3_crossed_grid | 0.995719837145 |

### 7.3 Direct gradient slopes and boundary comparison

For the neutral target, y is `a_neutral/(−g)`; for the charged targets it is the matched composition difference. A free linear fit to the three gradients gives the slope below. A quadratic interpolant also reports its derivative at g=0; its three coefficients use exactly three values and carry no statistical error estimate. These are finite-box/grid slopes, compared to the independently derived uniform-field coefficient without forcing agreement.

| target | metric | BC | Rrho | h | linear g slope | quadratic g=0 slope | uniform-term prediction | linear minus prediction |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| neutral | gr | flat | 48 | 0.15 | -0.10527164443 | -2.57553367524e-06 | 0 | -0.10527164443 |
| neutral | gr | flat | 48 | 0.2 | -0.105425788323 | -2.58008725498e-06 | 0 | -0.105425788323 |
| neutral | gr | flat | 48 | 0.3 | -0.105867796183 | -2.59103460909e-06 | 0 | -0.105867796183 |
| neutral | gr | flat | 96 | 0.3 | -0.105867796169 | -2.59099408597e-06 | 0 | -0.105867796169 |
| neutral | gr | curved_exact | 24 | 0.3 | -0.105867796169 | -2.59093024813e-06 | -1.1098135621e-33 | -0.105867796169 |
| neutral | gr | curved_exact | 48 | 0.15 | -0.105271644428 | -2.57553589569e-06 | -1.1098135621e-33 | -0.105271644428 |
| neutral | gr | curved_exact | 48 | 0.2 | -0.105425788323 | -2.58008725498e-06 | -1.1098135621e-33 | -0.105425788323 |
| neutral | gr | curved_exact | 48 | 0.3 | -0.105867796183 | -2.59103460909e-06 | -1.1098135621e-33 | -0.105867796183 |
| neutral | gr | curved_exact | 96 | 0.3 | -0.105867796174 | -2.59098797975e-06 | -1.1098135621e-33 | -0.105867796174 |
| neutral | lapse | flat | 48 | 0.3 | -0.0612655646914 | -9.45407641062e-07 | 0 | -0.0612655646914 |
| neutral | lapse | curved_exact | 48 | 0.3 | -0.0612655646914 | -9.45407641062e-07 | -2.77453390525e-34 | -0.0612655646914 |
| charged_minus_neutral | gr | flat | 48 | 0.15 | -0.000776125267943 | -1.36601285838e-07 | 0 | -0.000776125267943 |
| charged_minus_neutral | gr | flat | 48 | 0.2 | -0.000765444634183 | -8.52640180682e-08 | 0 | -0.000765444634183 |
| charged_minus_neutral | gr | flat | 48 | 0.3 | -0.00073403845153 | -4.67031968656e-08 | 0 | -0.00073403845153 |
| charged_minus_neutral | gr | flat | 96 | 0.3 | -0.00191785885411 | -3.18268744693e-07 | 0 | -0.00191785885411 |
| charged_minus_neutral | gr | curved_exact | 24 | 0.3 | -0.185965540243 | -0.185383680318 | -0.185288784341 | -0.000676755902435 |
| charged_minus_neutral | gr | curved_exact | 48 | 0.15 | -0.185901029438 | -0.185505505654 | -0.185288784341 | -0.000612245097007 |
| charged_minus_neutral | gr | curved_exact | 48 | 0.2 | -0.185789006163 | -0.185402935321 | -0.185288784341 | -0.000500221821986 |
| charged_minus_neutral | gr | curved_exact | 48 | 0.3 | -0.185466868092 | -0.185108176629 | -0.185288784341 | -0.000178083751322 |
| charged_minus_neutral | gr | curved_exact | 96 | 0.3 | -0.185105283657 | -0.185028828057 | -0.185288784341 | 0.000183500684087 |
| charged_minus_neutral | lapse | flat | 48 | 0.3 | -0.000242060060012 | -6.95171697985e-08 | 0 | -0.000242060060012 |
| charged_minus_neutral | lapse | curved_exact | 48 | 0.3 | -0.046671666005 | -0.046272450766 | -0.0463221960852 | -0.000349469919771 |
| high_em_minus_neutral | gr | flat | 48 | 0.15 | -0.00129168032841 | 7.36743999106e-09 | 0 | -0.00129168032841 |
| high_em_minus_neutral | gr | flat | 48 | 0.2 | -0.00127542767586 | 1.01492148019e-07 | 0 | -0.00127542767586 |
| high_em_minus_neutral | gr | flat | 48 | 0.3 | -0.00122694673192 | 2.17075801778e-07 | 0 | -0.00122694673192 |
| high_em_minus_neutral | gr | flat | 96 | 0.3 | -0.00406509863898 | -4.39543956787e-07 | 0 | -0.00406509863898 |
| high_em_minus_neutral | gr | curved_exact | 24 | 0.3 | -0.446534943843 | -0.445662555658 | -0.443093218756 | -0.00344172508683 |
| high_em_minus_neutral | gr | curved_exact | 48 | 0.15 | -0.445113746052 | -0.444724737513 | -0.443093218756 | -0.0020205272958 |
| high_em_minus_neutral | gr | curved_exact | 48 | 0.2 | -0.444914910467 | -0.444539939713 | -0.443093218756 | -0.00182169171073 |
| high_em_minus_neutral | gr | curved_exact | 48 | 0.3 | -0.444345341283 | -0.444011364351 | -0.443093218756 | -0.00125212252709 |
| high_em_minus_neutral | gr | curved_exact | 96 | 0.3 | -0.442968365291 | -0.443312959822 | -0.443093218756 | 0.000124853465341 |
| high_em_minus_neutral | lapse | flat | 48 | 0.3 | 0.000471546985506 | -1.29204980048e-07 | 0 | 0.000471546985506 |
| high_em_minus_neutral | lapse | curved_exact | 48 | 0.3 | -0.110893837472 | -0.110991738297 | -0.110773304689 | -0.000120532782821 |

Matched curved-minus-flat slope comparisons isolate the boundary choice:

| target | metric | Rrho | h | curved−flat linear slope | quadratic g=0 difference | analytic uniform prediction |
| --- | --- | --- | --- | --- | --- | --- |
| neutral | gr | 48 | 0.15 | 1.3735262927e-12 | -2.22044604925e-12 | -1.1098135621e-33 |
| neutral | gr | 48 | 0.2 | 0 | 0 | -1.1098135621e-33 |
| neutral | gr | 48 | 0.3 | 0 | 0 | -1.1098135621e-33 |
| neutral | gr | 96 | 0.3 | -4.94475294044e-12 | 6.10622663544e-12 | -1.1098135621e-33 |
| neutral | lapse | 48 | 0.3 | 0 | 0 | -2.77453390525e-34 |
| charged_minus_neutral | gr | 48 | 0.15 | -0.18512490417 | -0.185505369052 | -0.185288784341 |
| charged_minus_neutral | gr | 48 | 0.2 | -0.185023561529 | -0.185402850057 | -0.185288784341 |
| charged_minus_neutral | gr | 48 | 0.3 | -0.184732829641 | -0.185108129926 | -0.185288784341 |
| charged_minus_neutral | gr | 96 | 0.3 | -0.183187424803 | -0.185028509788 | -0.185288784341 |
| charged_minus_neutral | lapse | 48 | 0.3 | -0.046429605945 | -0.0462723812489 | -0.0463221960852 |
| high_em_minus_neutral | gr | 48 | 0.15 | -0.443822065724 | -0.444724744881 | -0.443093218756 |
| high_em_minus_neutral | gr | 48 | 0.2 | -0.443639482791 | -0.444540041206 | -0.443093218756 |
| high_em_minus_neutral | gr | 48 | 0.3 | -0.443118394551 | -0.444011581426 | -0.443093218756 |
| high_em_minus_neutral | gr | 96 | 0.3 | -0.438903266652 | -0.443312520278 | -0.443093218756 |
| high_em_minus_neutral | lapse | 48 | 0.3 | -0.111365384457 | -0.110991609092 | -0.110773304689 |

### 7.4 Measured convergence order and fourth-order correction

For each three-level subset, solve `(y1−y2)/(y2−y3)=(h1^p−h2^p)/(h2^p−h3^p)` for p, retaining roots on the reported search interval `[-10,10]` without restricting them near two. Independently fit `y(h)=y0+d2 q+d4 q²`. R24 curved at reference g has four levels and multiple three-level estimates; other listed ladders have three. Exact three-point polynomial fits do not by themselves estimate an error. The joint fits below compare retaining/omitting h⁴ and mixed gradient-grid terms.

| target | BC | Rrho | g | h levels | p from each triple | y0 from h²+h⁴ | d4 for q² |
| --- | --- | --- | --- | --- | --- | --- | --- |
| neutral | curved_exact | 24 | 0.0002 | [0.3, 0.15, 0.2, 0.1] | [[2.020661393856891], [2.017683984099261], [2.0147109300077455], [2.009938484034274]] | 0.999991821949 | -2.33378187706e-05 |
| neutral | curved_exact | 36 | 0.0002 | [0.3, 0.15, 0.2] | [[2.0206613944429246]] | 0.999991816202 | -2.33538762927e-05 |
| neutral | curved_exact | 48 | 0.0001 | [0.3, 0.2, 0.15] | [[2.0206616033478277]] | 0.999997945619 | -2.33536529701e-05 |
| neutral | curved_exact | 48 | 0.0002 | [0.3, 0.15, 0.2] | [[2.020661394455148]] | 0.999991816202 | -2.33538763066e-05 |
| neutral | curved_exact | 48 | 0.0004 | [0.3, 0.2, 0.15] | [[2.0206605598775362]] | 0.999967299047 | -2.33547706398e-05 |
| neutral | flat | 48 | 0.0001 | [0.3, 0.2, 0.15] | [[2.0206616033478277]] | 0.999997945619 | -2.33536529701e-05 |
| neutral | flat | 48 | 0.0002 | [0.3, 0.15, 0.2] | [[2.020661394455148]] | 0.999991816202 | -2.33538763066e-05 |
| neutral | flat | 48 | 0.0004 | [0.3, 0.2, 0.15] | [[2.0206605598802403]] | 0.999967299047 | -2.33547706424e-05 |
| charged_minus_neutral | curved_exact | 24 | 0.0002 | [0.3, 0.15, 0.2, 0.1] | [[2.1367108158750576], [2.133613433561657], [2.1304402284704813], [2.1253353884656017]] | 0.00322238834336 | 2.21241553445e-05 |
| charged_minus_neutral | curved_exact | 36 | 0.0002 | [0.3, 0.15, 0.2] | [[2.1020965770273192]] | 0.00217098542565 | 1.49831452464e-05 |
| charged_minus_neutral | curved_exact | 48 | 0.0001 | [0.3, 0.2, 0.15] | [[2.0902152561424514]] | 0.00165236064477 | 1.34332863925e-05 |
| charged_minus_neutral | curved_exact | 48 | 0.0002 | [0.3, 0.15, 0.2] | [[2.090202131090094]] | 0.00163377317652 | 1.34337464722e-05 |
| charged_minus_neutral | curved_exact | 48 | 0.0004 | [0.3, 0.2, 0.15] | [[2.09017493280464]] | 0.00159655068918 | 1.34347705039e-05 |
| charged_minus_neutral | flat | 48 | 0.0001 | [0.3, 0.2, 0.15] | [[2.0656532329378585]] | -0.00151547849841 | 1.02717895966e-05 |
| charged_minus_neutral | flat | 48 | 0.0002 | [0.3, 0.15, 0.2] | [[2.0656533037784146]] | -0.00151552456923 | 1.0271903397e-05 |
| charged_minus_neutral | flat | 48 | 0.0004 | [0.3, 0.2, 0.15] | [[2.065653925360925]] | -0.00151570880621 | 1.02724104946e-05 |
| high_em_minus_neutral | curved_exact | 24 | 0.0002 | [0.3, 0.15, 0.2, 0.1] | [[2.0861835435518], [2.0870253145543014], [2.087880007861578], [2.0892530748996836]] | 0.00772805039878 | 4.17908424384e-05 |
| high_em_minus_neutral | curved_exact | 36 | 0.0002 | [0.3, 0.15, 0.2] | [[2.058803390996706]] | 0.00520344894083 | 2.46121950585e-05 |
| high_em_minus_neutral | curved_exact | 48 | 0.0001 | [0.3, 0.2, 0.15] | [[2.049353194048618]] | 0.00395873313007 | 2.08888638452e-05 |
| high_em_minus_neutral | curved_exact | 48 | 0.0002 | [0.3, 0.15, 0.2] | [[2.04934825707373]] | 0.0039142131809 | 2.08891274618e-05 |
| high_em_minus_neutral | curved_exact | 48 | 0.0004 | [0.3, 0.2, 0.15] | [[2.049338495788575]] | 0.00382512582011 | 2.08899027366e-05 |
| high_em_minus_neutral | flat | 48 | 0.0001 | [0.3, 0.2, 0.15] | [[2.030036529902358]] | -0.00363441192364 | 1.31786985078e-05 |
| high_em_minus_neutral | flat | 48 | 0.0002 | [0.3, 0.15, 0.2] | [[2.030036983053078]] | -0.00363448846524 | 1.31789694445e-05 |
| high_em_minus_neutral | flat | 48 | 0.0004 | [0.3, 0.2, 0.15] | [[2.030038965592858]] | -0.00363479460073 | 1.31801267966e-05 |

### 7.5 Separate fixed-g limits and corrected triple limits

The raw fixed-g primary model is `y=a0+c1 x+c2 x²+q(d0+d1 x)+e0 q²`, with `x=24/Rrho`; each BC has its own free a0. The following table compares this limit to the analytic boundary shift at g=2e-4. The subtracted fixed-g value still contains higher-order gradient effects and is not labeled the final zero-gradient limit.

| target | BC | fixed-g h→0,R→∞ | expanded range | analytic g=2e-4 term | after term subtraction | subtracted range |
| --- | --- | --- | --- | --- | --- | --- |
| neutral | flat | 0.999991816201 | [0.9999100031749513, 1.0001073393927682] | 0 | 0.999991816201 | [0.9999100031749513, 1.0001073393927682] |
| neutral | curved_exact | 0.999991817259 | [0.9999065364955932, 1.0001029847576122] | -2.2196271242e-37 | 0.999991817259 | [0.9999065364955932, 1.0001029847576122] |
| charged_minus_neutral | flat | -3.95202672924e-05 | [-8.655147299748863e-05, 3.803402125277353e-05] | 0 | -3.95202672924e-05 | [-8.655147299748863e-05, 3.803402125277353e-05] |
| charged_minus_neutral | curved_exact | -3.43343564408e-05 | [-0.000123189926586776, 1.425132367262662e-05] | -3.70577568682e-05 | 2.7234004274e-06 | [-8.613216971858274e-05, 5.1309080540819876e-05] |
| high_em_minus_neutral | flat | -9.4642250712e-05 | [-0.0002016584849471989, 5.2619261962046285e-05] | 0 | -9.4642250712e-05 | [-0.0002016584849471989, 5.2619261962046285e-05] |
| high_em_minus_neutral | curved_exact | -8.4872455994e-05 | [-0.0002547641728036914, -5.8278459415897645e-06] | -8.86186437513e-05 | 3.74618775721e-06 | [-0.00016614552905244045, 8.279079780966115e-05] |

The direct triple-limit model adds a free `G(b0+b1 x)+G(bq1 q+bq2 q²)` to the fixed-g spatial model and fits all measured gradients. Its intercept at G=q=x=0 is the numerical triple limit. The independent analytic-subtraction route first subtracts `beta g` from curved data, where beta is the SymPy/B1 coefficient; it then fits `G b1 x+G(bq1 q+bq2 q²)+b00 G²` plus the spatial model. Flat data have no uniform boundary subtraction. The analytic route fixes only that independently derived boundary coefficient, not a desired physical acceleration. Neither route pools the two BC intercepts.

Sensitivity models vary inverse-radius degree 2/3, include/exclude h⁴, allow its additional x dependence where identifiable, vary linear/quadratic g terms and finite-R interactions, and include/exclude mixed gq/gq² and G²q terms. They use all boxes or omit R24/R96, and all three time windows. Only rank-deficient or nonpositive-residual-dof fits are excluded. The expanded range is the union of each admissible intercept ± twice its residual-scaled fit SE. These deterministic sensitivity envelopes are not confidence intervals or rigorous bounds. Complete bases, coefficients, observations, singular values, residuals and exclusions are stored in `round3.fits`.

| target | BC | route | triple-limit estimate | primary fit SE | model range | expanded sensitivity range | admissible / excluded |
| --- | --- | --- | --- | --- | --- | --- | --- |
| neutral | flat | direct | 1.0000080974 | 1.90916068607e-05 | [0.9999442007939816, 1.0000256123405502] | [0.9997573811917837, 1.000131021089886] | 156 / 96 |
| neutral | flat | analytic | 1.00000006091 | 5.20494047761e-08 | [0.9999986372269812, 1.0000140174573313] | [0.9999460458627124, 1.0000792580053854] | 168 / 12 |
| neutral | curved_exact | direct | 1.00000046941 | 1.27227711002e-05 | [0.9999442005883042, 1.000074225414867] | [0.9997222625528365, 1.000166303426047] | 342 / 36 |
| neutral | curved_exact | analytic | 1.00000003194 | 4.1178817755e-08 | [0.9999972374692633, 1.000010783277678] | [0.9999403948877256, 1.0000794749546238] | 270 / 0 |
| charged_minus_neutral | flat | direct | -3.69885300403e-05 | 1.55233532331e-05 | [-6.227099907122608e-05, -6.955249660055078e-07] | [-7.937898390637076e-05, 2.1057546491022196e-05] | 156 / 96 |
| charged_minus_neutral | flat | analytic | -3.4873890635e-05 | 1.07705180696e-05 | [-6.00218433081371e-05, -6.627682527580011e-07] | [-8.402698144330019e-05, 2.314013142754798e-05] | 168 / 12 |
| charged_minus_neutral | curved_exact | direct | 2.03939136211e-06 | 2.977795425e-06 | [-1.68570053371811e-05, 5.576176094366611e-06] | [-5.6233827997479366e-05, 3.029592216741333e-05] | 342 / 36 |
| charged_minus_neutral | curved_exact | analytic | 7.1791924198e-07 | 2.32808033859e-06 | [-1.7298726836612066e-05, 4.662722728764968e-06] | [-5.730902464358441e-05, 3.245710054373174e-05] | 270 / 0 |
| high_em_minus_neutral | flat | direct | -8.86592342398e-05 | 3.76136484409e-05 | [-0.00014549943582308384, -1.2280318562457629e-06] | [-0.00019145222253363895, 2.971394290941435e-05] | 156 / 96 |
| high_em_minus_neutral | flat | analytic | -8.34673610339e-05 | 2.61091612363e-05 | [-0.0001394394258275782, -1.1580143720381495e-06] | [-0.00020271010362366828, 3.211817750902939e-05] | 168 / 12 |
| high_em_minus_neutral | curved_exact | direct | 2.37573556163e-06 | 6.7008831802e-06 | [-3.804928295394022e-05, 1.0071679571820707e-05] | [-0.00011045388382338673, 4.840214457767498e-05] | 342 / 36 |
| high_em_minus_neutral | curved_exact | analytic | -6.13374287386e-07 | 5.2339710804e-06 | [-3.762436251557804e-05, 8.066913564284933e-06] | [-0.00011052959854832841, 5.047162081744858e-05] | 270 / 0 |

The crossed grid exists at R48 only: further inverse-radius dependence of mixed gradient/grid coefficients and still higher polynomial terms are not independently measured. The finite weak-gradient domains support empirical extrapolation; they do not establish a uniform limit at arbitrarily large gR. Total CoE/momentum remain the global observables; component dipole motion is not substituted for them.

### 7.6 Conservation, preservation and review stop

| quantity | maximum over new runs |
| --- | --- |
| max_H_relative_drift | 1.35520013878e-07 |
| max_Qp_relative_drift | 6.66133814775e-16 |
| max_Gauss_density | 1.09681649062e-10 |

The PDE source, parent and material parameters are unchanged. All 110 prior records and raw outputs are preserved verbatim; original current-view artifacts replaced by this revision have explicit `(path, SHA-256)` historical resolutions. Every new CAS/PDE/analysis/plot/field-archive job uses the 2 GiB pooled guard, zero swap and no deadlines. The manifest records both sampled memory peaks and kernel HWM. All 880 B1 hashes and current/historical B2 hashes are checked at packaging. The updated figure was visually inspected; Panel H uses open charged circles and filled high-EM diamonds to expose overlapping curves.

![Round-3 gradient, resolution and extrapolation figure](figures/path_b_stage2_b2.png)

The gravity input remains supplied: these controls do not derive G_ind or two-mouth Newtonian attraction. **STOP uncommitted against `645cfd8639bcbb47b545465717b967dee47261d7` for orchestrator audit and fresh independent Claude Opus Round 3 review.** No preregistration read, commit, push or completed-run replay.
