# Stable analytic formula and selector map

Author-written derivation notes. The formulas state the stipulated model and the additional identifications used by illustrative observational conversions. Numerical outputs, when generated, are selected from `analytic_results.json` at `/values/<key>/value`; `/full_precision_literal` retains the reduction's precision. These are not experimental uncertainties or independent review.

## Guide definitions and expansion

Use C=C_curl, rho_s=rho_(U,s), rho_b=rho_(U,b), I=I_b, H=H_slab, and harmonic convention exp(−i omega t). Let A be the peak real slab angular amplitude. The two bulk half-spaces have amplitude U=A exp(−beta|z−H/2|) to leading low frequency. This U normalization and the internal reference normalization are those of the stipulated Lagrangian, not a physical-unit calibration.

Define L=sqrt(rho_b I), D=rho_s H+2L, omega0=sqrt(C/I), r=omega/omega0, and g=gamma_b/(I omega0).

| Stable topic | Formula | Output key / scope |
|---|---|---|
| guide_low_frequency | v0²=C H/D; ell_b=sqrt(I/rho_b) | `guide_v0`, `guide_bulk_decay_length`, `guide_omega0`; symmetric pure-phase fundamental guide, r≪1 |
| guide_Hellmann_Feynman | alpha_H=H d ln(v0)/dH=L/D=f_b | `guide_alpha_H`; f_b is the total time-averaged bulk-energy fraction, not the total inertial loading fraction 2L/D |
| guide_energy_fraction | E_bulk=L omega² A²/2; E_total=D omega² A²/2 | The two half-spaces are both included. Their U kinetic energy and reference kinetic energy each give half the leading E_bulk. |
| guide_damping | P_loss=gamma_b omega² sqrt(rho_b/I) A²/2; Gamma=P_loss/E_total=f_b gamma_b/I | `guide_damping_loss_coefficient` is 2πf_b; energy decays as exp(−Gamma t), amplitude as exp(−Gamma t/2). |
| guide_wavelength_loss | Fractional loss per wavelength ≈2π f_b g/r, attenuation per distance ≈Gamma/v0 | `guide_damping_g_bound_at_r1e4`; both r≪1 and g/r≪1. Constant Gamma is the weak-loss expansion, not the strict fixed-gamma limit omega→0. |
| bulk_order_of_limits | M_b=C[1−C/(C−I omega²−i gamma_b omega)]; M_b/omega²→−I at gamma_b=0, whereas M_b/omega→−i gamma_b at fixed gamma_b>0 | Distinct orders of limits. Uniformly small loss per wavelength to arbitrarily low omega requires gamma_b=0 within this law. |
| guide_group_dispersion | k²=K2 omega²+B4 omega⁴+O(omega⁶); vg/v0=1−a_g r²+O(r⁴) | `guide_group_quadratic_coefficient`; analytic coefficient, not fitted data |

For the dispersion coefficient,

- A2=2L/(C H), K2=rho_s/C+A2;
- B4=A2[I/C+I(K2−rho_b/C)/(2rho_b)]+A2²H²/12;
- a_g=3B4 C/(2K2 I).

This follows by expanding C p tan(pH/2)=M_b beta with p²=rho_s omega²/C−k² and beta²=k²−rho_b omega²/M_b. On the loaded low-frequency branch p is imaginary; analytic continuation gives the hyperbolic profile and the same series. The theta kinetic term supplies the positive energy even though the harmonic effective modulus M_b is negative.

## Static-gradient Love control and critical layers

With the explicitly added static energy chi_B |grad U|²/2, M_chi=chi_B+M_b. For small omega with M_chi>0, a slow-slab Love branch requires **chi_B/rho_b>C/rho_s**, comparing the bulk speed to the bare slab speed. The weaker comparison to the originally loaded guide speed does not establish this branch.

The matching equation is C p tan(pH/2)=M_chi beta, where beta²=k²−rho_b omega²/M_chi>0 and p²=rho_s omega²/C−k²>0. At low frequency,

beta≈omega² H[rho_s−C rho_b/chi_B]/(2chi_B),

so its amplitude decay length grows as omega⁻² while the wavelength grows as omega⁻¹. The single configured root at chi_B=2.5, r=10⁻⁴ emits `Love_beta`, `Love_root_traction_residual`, `Love_amplitude_decay_length`, `Love_wavelength`, `Love_decay_length_in_wavelengths` and `Love_phase_speed`. It is a scalar dispersion calculation, not an evolved wave packet.

A real continuous local modulus connecting positive and negative values has a zero or a pole when continuity is interpreted on the extended real line. That coefficient statement alone is not a field-singularity theorem. For a simple zero in the normal principal coefficient, M(y)=a y, nonzero constant normal flux J gives U=(J/a)ln|y|. A zero-flux constant field is regular. A tangential coefficient crossing does not remove the normal highest derivative. A pole M=a/y can carry constant flux with the regular field U=J y²/(2a). The paired CAS checks all four local algebraic statements. A finite grid can straddle a zero without sampling its exact fraction.

## Electromagnetic and gravity conversions

| Stable topic | Formula | Output key / scope |
|---|---|---|
| Gaussian_self_energy | E_E=q_e²/(8π^(3/2) epsilon sigma), for rho=q_e exp[−x²/(2sigma²)]/(2πsigma²)^(3/2) | `E1_body1_Gaussian_EE`, etc.; open-space benchmark, not finite-torus self-energy |
| Gaussian_initial_ratio | a_initial/a_dressed=1+4E_E/(3 c_gamma² M_support) | `E1_body1_initial_acceleration_ratio`, etc.; prescribed support, self-field initially static |
| Laue_scaling | M c²=E0−R E0′/3; each E_n=A_n R^n has inertial weight 1−n/3 | Equal-speed imposed sector stress assignment; stationarity gives M=E0/c². Not automatic for arbitrary material stresses. |
| hierarchy_positivity | |Fe|/|Fg|=lambda_e(1+zeta) E_E/(E_neut+E_E+E_col)≤lambda_e(1+zeta) if E_neut+E_col≥0 and denominator>0 | `electron_electric_gravity_force_ratio`, `proton_electric_gravity_force_ratio` from external constants; negative collar defeats this bound. |
| WEP_binding_target | eta≈delta_EM Delta_f_EM, in the small anomalous-coupling limit | `MICROSCOPE_quadrature_uncertainty`, `WEP_EM_coupling_sensitivity`; quadrature uncertainty divided by imposed Delta_f_EM=0.002. Not a confidence limit or a measured composition fraction. |
| PPN_thickness | deltaH/H=−(1+gamma_PPN)|Phi|/(alpha_H c²) | `PPN_GR_thickness_coefficient` uses gamma_PPN=1. The factor 2 is the weak-field optical delay/deflection factor, not a clock statement. |
| dispersion_QG_target | hbar omega0≥sqrt(2a_g/3) E_QG,2 | `LHAASO_reference_energy_lower_GeV`, `LHAASO_reference_omega_lower_per_second`; 2024 subluminal quadratic bound, identification E=hbar omega imported. |
| transparency_target | Gamma≤H_cosm implies gamma_b/I_b≤H_cosm/f_b | `transparency_damping_upper_per_second`; H_cosm=2.2×10⁻¹⁸ s⁻¹ and order-unity allowed optical depth imposed for illustration, not measured universal opacity. |
| combined_quality_factor | Q=omega0 I_b/gamma_b | `reference_quality_factor_lower`; combines the preceding conditional conversions. |

The parent manuscript must keep c_s (compressional/drain sector), c_w (wall/collar sector), c_gamma (electromagnetic/guide sector) and c (an imposed equal-speed comparison or external measured light speed) distinct. H_slab is a length; H_cosm is an inverse time. D_mass is scalar drainage response; D_EM is electric displacement. gamma_b is the Rayleigh damping coefficient; Gamma is the total guide-energy decay rate. beta is a spatial evanescence rate, distinct from alpha_H, the logarithmic thickness sensitivity. Symbols named `load`, `den`, `A2`, `K2` and `B4` above are author algebra intermediates and need not enter manuscript prose.
