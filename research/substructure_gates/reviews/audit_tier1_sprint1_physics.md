# Tier-1 Sprint 1 — Blind physics audit

**Overall verdict — PHYSICS SCOPED CLEAR.** I found no factor-of-two, operator-sign, or normalization error in the four reported calculations. There are important limits on the scientific conclusions, particularly S1B’s all-momentum stability claim and S1D’s gauge backreaction interpretation.

Read-only audit against `60035cd1b` and the supplied untracked Tier-1 scripts and outputs. No computations were rerun or files modified. Line references below use the requested filenames.

| Sprint | Physics verdict | Principal qualification |
|---|---|---|
| S1A | **PHYSICS SCOPED CLEAR** | Genuine finite-graph enhancement. Finite-volume dependence remains unresolved. |
| S1B | **PHYSICS SCOPED CLEAR** | Correct axial Hessian. All-momentum stability remains unproven. |
| S1C | **PHYSICS SCOPED CLEAR** | Correct Einstein-scalar shooting. Conditional hierarchy with a tuned vacuum offset. |
| S1D | **PHYSICS SCOPED CLEAR** | Correct Wilson-action algebra. Strong backreaction survives, photon localization remains unestablished. |

## S1A — Disordered phases and corrected fluctuation release

**Operator algebra checks out.**

- \(L=N^{1/5}\) gives \(V=N\). The Voronoi reconstruction assigns \(A_{ij}d_{ij}/10\) to each adjacent cell and independently checks total volume. The trace requires division by total volume only, since the matter operators already incorporate the cell-volume similarity transformation. (`s1a:248–260`, `probe58_optics_engine.py:774–796,966–982`)
- VR2 contributes exactly \(r_W\ell_W^3 B^2/4\). Subtracting it leaves the skew-Hermitian Dirac kinetic operator. (`s1a:53–61`, engine `974–989`)
- At constant \(\phi\), writing \(A=D-W_3\), \(J^2\) has diagonal blocks \(AA^\dagger+W_1^2\) and \(A^\dagger A+W_1^2\). Their spectra coincide, including on disordered graphs. Consequently **\(-\tfrac14\operatorname{Tr}_{8N}f(J^2)=-\tfrac12\operatorname{Tr}_{4N}f(Q_F)\)** exactly. The site gradient has the correct cross-term sign. (`s1a:78–94,153–170`)
- The corrected periodic \(L_{\rm neut}\) counts each undirected conductance once in the energy and annihilates constants. The AP5 matter boundary conditions remain intact. (`s1a_fluct_fix:35–50,70–78`)

**The enhancement is real within this preparation.** Against Probe 59A’s ordered \(\Delta_M=0.0012012505609827473\), the twelve graphs actually span:

| Preparation | Enhancement |
|---|---:|
| Raw | 19.19–22.34× |
| Relaxed | 29.44–31.98× |

The quoted 19–29.5× describes approximately the \(N=288\) subset. All twelve have three detected minima and both exterior phases below the middle phase. (`s1a.json:526–562`, `probe59a_discrete_grain_wall_mechanisms_results.json:160–174`)

**Qualifications.** The ordered calibration actually uses a hand-built AP \(2^5\) lattice, despite the \(4^5\) header (`s1a:182–225`). The tiny disordered boxes and AP5 finite-volume effects have no matched-size ordered control. The corrected release covers one seed in two preparations, with residual extensive gradient reaching \(0.0005088079166747626\) (`s1a_fluct_fix.json:28–42`). This establishes basin persistence under limited relaxation, without proving positive-definite site Hessians or thermodynamic-limit enhancement.

## S1B — Exact nonlocal transverse Hessian

**The axial operator and second variation are correct.** The common spectator Clifford basis preserves the relative spinor orientation between \(p_0\) and \(p_0+k\). The \(B_3\) orbit weights, \(1/M_\perp\) factor, Wilson square, scalar contact and bubble terms, and fermionic vertex
\[
\delta Q_{ab}=V_wH_b+H_a^\dagger V_w
\]
all have the correct multiplicities and signs. The fermion contact is correctly \(-(\alpha_f^2+y_f^2)\operatorname{tr}f'(Q)\). (`s1b:174–191,212–274`, `grain_lab.py:50–84,111–143`)

The real-space FD check is genuine. It uses periodic neutral perturbations, antiperiodic matter, and correctly normalized \(\sqrt2\cos(kx)\). It checks **one quadratic form** on \(6\times8\), despite the header claiming \(8\times10\). The reported \(3.876232002042457\times10^{-9}\) uses a unit-floor denominator. The ordinary relative error is approximately \(3.97\times10^{-9}\). (`s1b:277–354`, `s1b.json:5–11`)

**Important scientific overclaim — `NONLOCAL_TRANSVERSE_STABLE_ALL_KPAR`.**

- Only seven axial momenta were sampled. Off-axis modes are inequivalent on a hypercubic lattice.
- At \(M_\perp=8\), only \(0,\pi/2,\pi\) among those seven are allowed periodic external momenta. The remaining points are shifted-momentum quadratures.
- The stationary solution uses \(M_\perp=12\), while its ripple Hessian uses \(8\). The zero-momentum lowest eigenvalue changes from \(5.621576004209738\times10^{-5}\) to \(5.268431848977992\times10^{-5}\).

(`s1b:375–405,421–424`, `s1b.json:13–76`)

The negative-stiffness control works. The defensible result is **positive curvature at every sampled axial momentum on the specified profile**.

## S1C — Warped hierarchy and shooting

Both endpoint initializations are correct. Setting \(a^2=4K/(3M)\), the decaying branches satisfy the same quadratic
\[
4c_2^2+2a^2|P_{\rm end}|c_2-\tfrac12a^2U''_{\rm end}=0,
\]
with opposite signs for the quadratic displacement of \(P\). The positive root, ODE sign, and midpoint matching are correct. (`s1c:87–131`)

The tension relation follows directly from \(A''=-K\phi'^2/(3M)\). The reconstruction has the right factors and gives:

- \(C_*=0.04005298686769114\)
- \(T=0.17637932297938877\)
- Relative tension-identity error \(6.03946154183731\times10^{-7}\)
- \(\ell_s/H_{\rm grad}=6803.514465271428/11.70246636945404=\mathbf{581.3744086485963}\)

(`s1c:165–193`, `s1c.json:291–305`)

**Physics qualifications.** The 801-point cubic spline is a reasonable numerical approximation, although its advertised \(10^{-13}\) maximum error is unverified. The tension check does not independently validate the first moment defining \(H_{\rm grad}\). More importantly, S1C centers that moment at the warp maximum, whereas V2B centers at the scalar zero crossing (`s1c:178–188`, `mathematica/suiteV2B_B_numerical_bvp_and_modes.wl:342–346,460–466`). The asymmetric benchmark comparison therefore needs consistent centering.

The hierarchy crossing is credible for the assumed local constant-\(K\) Einstein-scalar model, with reduced \(\alpha_f\) and a selected vacuum offset. Microscopic gravitational coupling, vacuum-energy selection, and nonlocal corrections remain open.

## S1D — Compact U(1) and backreaction

**The action and observable normalizations are correct.**

- Eight staples per link, each weighted by \(\beta\) once. The Metropolis sign is correct, including backward interface couplings. Checkerboarding is valid for these even periodic dimensions. (`s1d:56–100,147–159`)
- The oriented principal-angle cube flux divided by \(2\pi\) gives the correct DeGrand–Toussaint charge for the selected spatial cubes. (`103–130`)
- The implemented transverse \(F_{12}\) polarization, spatial \(1/\sqrt{V_3}\), temporal \(1/L_0\), and ensemble symmetrization are correct. (`135–143,185–189`)
- For \(S=\beta\sum_p(1-\cos\theta_p)\), there are exactly \(\binom52=10\) plaquettes per site. Thus \(dF/d\beta=10(1-\langle\cos\theta_p\rangle)\). No extra factor of two occurs. (`213–252`)

The hardcoded stiffnesses are consistent with Probe 59A’s finite-momentum conversion \(\beta=Z_{\rm EM}[q/(2\sin(q/2))]^2\), \(q=2\pi/12\), to the quoted accuracy. The same left-bulk coupling is imposed on both exteriors despite their slightly different measured stiffnesses. (`s1d:44–46,278–285`, Probe 59A results `534–575`)

**The obstruction is particularly robust under the assumed Wilson action.** The saved estimate gives \(+6.6858\) against \(+0.46246\), a ratio of \(14.457\) (`s1d.json:228–238`). An independent analytic bound confirms the ordering: conditioning on one link gives concentration \(x\le8\beta\), with \(\langle\cos\theta\rangle_x=x\langle\sin^2\theta\rangle_x\le2x(1-\langle\cos\theta\rangle_x)\). Hence
\[
\Delta F_{\rm gauge}\ge
\frac{10}{16}\log\frac{1+16\beta_M}{1+16\beta_L}
\simeq1.3793>0.46246.
\]

The precise MC value remains preliminary. Thermodynamic integration actually uses \(4^5\), 35 thermalization sweeps and 30 measurements per coupling (`s1d:214–243`). The high-coupling hot-start control shows substantial apparent disequilibrium. The differing leading eigenvectors at successive times and finite periodic time extent also preclude interpreting their eigenvalue ratio as a reliable photon mass.

Finally, the positive free-energy shift **reinforces the bulk preference and increases the inward slab pressure**. Its absolute magnitude assumes the specified \(\beta\)-dependent Wilson vacuum normalization and a local compact completion of the induced stiffness. The microscopic determinant alone has yet to establish that completion.

**Bottom line:** Keep all four Tier-1 screens. Narrow S1B’s stability wording, qualify S1C’s benchmark comparison, and retain S1D’s backreaction obstruction explicitly conditional on the Wilson completion. No physics repair is required for the corrected S1A operator algebra.