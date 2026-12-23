VERDICT: ISSUES FOUND

**Scope:** Blind physics-only audit of the [S19A script](research/substructure_gates/tier1/s19a_proper_strain_breathing_and_chiral_cone.py), its [JSON results](research/substructure_gates/tier1/results/s19a_proper_strain_breathing_and_chiral_cone.json), and imported [S17A module](research/substructure_gates/tier1/s17a_relay_stability_and_step_mobility.py) (`b224671e3`). Both S19A files are presently uncommitted. I checked the mathematics and saved numerical evidence without rerunning the calculation.

## Major findings

**1. G2 — The reported negative tension mixes incompatible bulk-subtraction conventions.**  
[S19A lines 695–713](research/substructure_gates/tier1/s19a_proper_strain_breathing_and_chiral_cone.py#L695) use \(D=8\) bulk sites, whereas [S17A lines 266–280](research/substructure_gates/tier1/s17a_relay_stability_and_step_mobility.py#L266) subtract bulk energy weighted by \(\sum s\).

For this slab, \(\sum z=\sum s=7.75\). Consequently,

\[
\Delta T_D=3\beta(7.75+7.75-16)=-2.4,
\qquad
\Delta T_{\sum s}=0.
\]

The JSON numerical shift is correct under the first convention. Its explanatory note claiming \(-1.800\) is wrong. Applying \(-2.4\) directly to the S17A tension does not establish the claimed negative tension under S17A's prescription. The gravitational budget conclusion requires consistent subtraction and orbital bookkeeping.

**2. G2 — The microscopic radion exclusion exceeds the calculation.**  
The positive Hessian and \(K_{\rm relax}=0.2488431311932455\) are credible static results for the stipulated Hamiltonian. However, the expansion point has substantial unequal tractions, \(g_{\rm edge}=-0.7341870402642423\) and \(g_{\rm mid}=-0.8547015969627234\). Even uniform external pressure cannot equilibrate all seven bonds there.

The reported \(1.579050273515734\) is a static stiffness-to-assumed-mass estimate. Establishing a physical pole requires equilibrium and frequency-dependent response, including induced inertia, polarization, available decay channels, orbital conversion and gauge–fermion backreaction. `RULED_OUT_IN_BOTH_PRESCRIPTIONS` is too strong.

**3. G2 — The Wilson vacuum reference is mechanically consequential.**  
The \(1/h\) hopping and Wilson diagonal compensation correctly preserve the homogeneous signed zero-momentum mass. But the strain-dependent \(2\sum m_{\rm eff}\) reference at [line 407](research/substructure_gates/tier1/s19a_proper_strain_breathing_and_chiral_cone.py#L407) contributes \(4(6.875)/49\approx0.56122\) to uniform width curvature. Holding that reference fixed would reverse the combined curvature's sign. The chosen continuation needs an independent microscopic justification before claiming robust physical stiffness.

## Minor findings

- **G2:** The seven- and nine-bond combined excess curvatures are respectively \(-105.14240401514105\) and \(-162.9457295860664\) times \(K_D\). The headline \(-108\) and \(-211\) describe the gauge contribution alone. The finite-thickness subtraction is algebraically consistent but retains thickness-dependent interface interactions. The nine-bond Relay contribution additionally assumes the interior continuation remains applicable across source jumps.
- **G3:** Opposite-sign anisotropy holds for the stated polarization average. The registered-step photon speeds satisfy \(0.43254<0.44651<0.45569\), so the claim does not hold separately for both polarizations. Stepped photon convergence remains unestablished beyond the single transverse mesh and momentum increment.
- **G4:** C3 is tautological because \(B_{\rm el}=7K_D\) is defined from the desired doubling. C4 repeats G3's threshold. The four unstrained calibrations and C1–C2 are meaningful, although they cannot validate the strained constitutive assumptions.

## Scope notes and checks passed

- **G1:** The continuum contact, width normalization \(K_D=K_-/2\), residue \(2/K_-'\), compliance, interval composition, Schur response, odd-binding condition, fixed-load rescaling inequalities, single-oscillator ZPE bound and edge-inertia speed ceiling are mathematically consistent. The supplied historical constants remain inputs. The advertised \(3^3\times20\) neutral overlap is absent.
- **G2:** The SCHA site/bond metric factors, polarization multiplicities and positive magnetic Hamiltonian are consistent. The latter changes mechanical stresses when geometry varies. Uniform seven-bond finite-difference and transverse-mesh checks support the reported curvature signs.
- **G3:** The Wilson projection, opposite chirality, squared-energy slopes, Bloch phase and \(y\leftrightarrow z\) symmetrization are consistent. **No missing factor of \(\beta\) or two was found.** Electric \(1/\beta\) cancels magnetic \(\beta\) in \(\omega^2\). The analytic \(c_\gamma^2=\sum w_t/\sum a_t^{-1}\) agrees with the numerical speed to \(3.3753931591051847\times10^{-6}\) relative error.

The flat fermion–photon mismatch and stepped birefringence survive this audit within the pinned approximations. The gravitational speed is imposed, and the finite-width fermion quartet remains slightly gapped. The strongest unresolved conclusions concern microscopic mechanical stability and tension.