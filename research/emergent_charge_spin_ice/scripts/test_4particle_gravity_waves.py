#!/usr/bin/env python3
"""Direct mechanical test of Gravity + Trapped Standing Waves inside a 4-particle-ring brane medium.
(Revised after blind Codex audit: separates kinematic clock redshift from inertial mass M_in;
replaces the invalid single-frame Lorentz-boost PPN extraction with the true static-PV zero-current
PPN conditions (gamma=1, zeta_1=xi=0, V_i=W_i=0 -> alpha_1=-8, alpha_2=-1); fixes pulsar
attribution; and removes the incorrect zero-compressibility necessity claim.)"""

import json
import sympy as sp


def test_1_trapped_standing_wave_gravity():
    """Variable particle spacing a(r) = a0*(1 - beta*Phi) and ring hop rate w(r) = w0*(1 - alpha*Phi)."""
    Phi, alpha, beta, a0, w0, E0, M_in = sp.symbols('Phi alpha beta a_0 omega_0 E_0 M_in', positive=True, real=True)
    c0 = a0 * w0
    a_loc = a0 * (1 - beta * Phi)
    w_loc = w0 * (1 - alpha * Phi)

    c_coord = sp.series(a_loc * w_loc / c0, Phi, 0, 2).removeO()
    n_ref = sp.series(1 / c_coord, Phi, 0, 2).removeO()
    # First-order optical refractive index n(r) = 1 + 2*Phi reproduces GR 4*G*M/(b*c^2) bending:
    bending_over_GR = sp.simplify((n_ref - 1) / (2 * Phi))

    # Kinematic clock-frequency shift of a cavity spanning N particle rings:
    R_ratio = sp.simplify(a_loc / a0)
    T_ratio = sp.series((a_loc / a0) / c_coord, Phi, 0, 2).removeO()
    omega_ratio = sp.series(1 / T_ratio, Phi, 0, 2).removeO()
    clock_redshift_coeff = sp.simplify((1 - omega_ratio) / Phi)
    # Dynamical free-fall ratio a / g_N for H = E0*(1 - alpha*Phi) + p^2/(2*M_in) requires M_in = E0/c0^2!
    free_fall_ratio_general = sp.simplify(clock_redshift_coeff * E0 / (M_in * c0**2))

    # Local light speed measured using cavity rulers and clocks cancels identically by construction
    # because the same hop defines both ruler and clock:
    c_measured_over_c0 = sp.series(c_coord * T_ratio / R_ratio, Phi, 0, 2).removeO()

    # Simultaneous match to first-order gravitational redshift (= 1) and GR light bending (= 1):
    sol = sp.solve([clock_redshift_coeff - 1, bending_over_GR - 1], [alpha, beta])
    pure_slowdown_redshift = clock_redshift_coeff.subs({beta: 0, alpha: 2})

    return {
        'c_coord_over_c0': str(c_coord),
        'bending_over_Einstein_4GM_over_bc2': str(bending_over_GR),
        'clock_redshift_coeff_alpha': str(clock_redshift_coeff),
        'free_fall_over_1g_requires_Min_eq_E0_over_c0sq': str(free_fall_ratio_general),
        'local_measured_c_over_c0_by_construction': str(c_measured_over_c0),
        'simultaneous_redshift_and_bending_solution': {str(k): str(v) for k, v in sol.items()},
        'pure_slowdown_beta0_matched_to_bending_gives_redshift_coeff': str(pure_slowdown_redshift),
    }


def test_2_crystal_vs_repacking():
    """Compare rigid-crystal radial squeeze u_r = -C/r^2 vs. locally isotropic density repacking rho = rho0*(1 + 3 Phi)."""
    r, C, Phi = sp.symbols('r C Phi', positive=True, real=True)
    u_r = -C / r**2
    eps_rr = sp.simplify(sp.diff(u_r, r))
    eps_tt = sp.simplify(u_r / r)
    div_u = sp.simplify(eps_rr + 2 * eps_tt)

    a_iso = sp.series((1 + 3 * Phi)**(-sp.Rational(1, 3)), Phi, 0, 2).removeO()

    return {
        'rigid_crystal_radial_strain_eps_rr': str(eps_rr),
        'rigid_crystal_tangential_strain_eps_tt': str(eps_tt),
        'rigid_crystal_volume_strain_div_u': str(div_u),
        'rigid_crystal_verdict': 'Anisotropic (+2C/r^3 radial vs -C/r^3 tangential) and 1/r^3 instead of 1/r.',
        'repacking_isotropic_spacing_a_over_a0': str(a_iso),
        'repacking_scope_note': 'Inferring isotropic spacing from density assumes local isotropy; realizing a 1/r profile requires a separate source equation.',
    }


def test_3_ligo_plane_wave_strain():
    """Verify linear plane-wave displacement u(z,t) along z has ZERO '+' and 'x' transverse-traceless strain."""
    x, y, z, t = sp.symbols('x y z t', real=True)
    ux = sp.Function('u_x')(z, t)
    uy = sp.Function('u_y')(z, t)
    uz = sp.Function('u_z')(z, t)
    u = [ux, uy, uz]
    coords = [x, y, z]
    eps = [[sp.Rational(1, 2) * (sp.diff(u[i], coords[j]) + sp.diff(u[j], coords[i])) for j in range(3)] for i in range(3)]

    h_plus = sp.simplify(eps[0][0] - eps[1][1])
    h_cross = sp.simplify(eps[0][1])
    spin1_xz = sp.simplify(eps[0][2])
    spin1_yz = sp.simplify(eps[1][2])
    spin0_zz = sp.simplify(eps[2][2])

    return {
        'LIGO_plus_strain_exx_minus_eyy': str(h_plus),
        'LIGO_cross_strain_exy': str(h_cross),
        'spin1_shear_exz_eyz': [str(spin1_xz), str(spin1_yz)],
        'spin0_compression_ezz': str(spin0_zz),
        'verdict': 'Linear displacement wave u(z,t) has zero TT (+/x) strain; an internal cell-shape tensor Q_ij is one candidate (speed requires a dispersion law).',
    }


def test_4_zero_shift_scalar_pv_ppn():
    """Exact PPN preferred-frame parameters (alpha_1, alpha_2) for a zero-shift scalar PV ansatz
    that sets moving-source V_i and W_i metric coefficients to zero in standard PPN gauge
    (gamma = 1, zeta_1 = xi = 0)."""
    alpha_1, alpha_2, gamma = sp.symbols('alpha_1 alpha_2 gamma', real=True)
    # In standard PPN gauge (Will, Theory & Experiment in Gravitational Physics, Ch. 4):
    #   g_{0i} = -1/2 * (4*gamma + 3 + alpha_1 - alpha_2 + zeta_1) * V_i - 1/2 * (1 + alpha_2 - zeta_1 + 2*xi) * W_i
    # For a narrower scalar PV ansatz with gamma = 1, zeta_1 = 0, xi = 0 and ZERO moving-source shift (coeff(V_i) = 0, coeff(W_i) = 0):
    coeff_Vi = (4 * gamma + 3 + alpha_1 - alpha_2).subs(gamma, 1)
    coeff_Wi = (1 + alpha_2)
    sol = sp.solve([coeff_Vi, coeff_Wi], [alpha_1, alpha_2])
    return {
        'scope_note': 'Follows specifically for the zero-shift scalar PV ansatz (gamma=1, zeta_1=xi=0, vanishing V_i and W_i coefficients in standard PPN gauge); a static metric alone does not fix moving-source V_i, W_i.',
        'PPN_Vi_vanishing_eq': str(coeff_Vi) + ' = 0',
        'PPN_Wi_vanishing_eq': str(coeff_Wi) + ' = 0',
        'PPN_alpha_1': str(sol[alpha_1]),
        'PPN_alpha_2': str(sol[alpha_2]),
        'experimental_bounds': {
            'binary_pulsar_PSR_J1738p0333_95pct_CL': 'alpha_1_hat = (-0.4 +3.7/-3.1)e-5 (Shao & Wex 2012)',
            'solitary_millisecond_pulsars_95pct_CL': '|alpha_2_hat| < 1.6e-9 (Shao et al. 2013)',
            'solar_spin_alignment_historical': '|alpha_2| ~ O(1e-7) (Nordtvedt 1987)',
        },
    }


def main():
    out = {
        'test_1_trapped_standing_wave_gravity': test_1_trapped_standing_wave_gravity(),
        'test_2_crystal_vs_repacking': test_2_crystal_vs_repacking(),
        'test_3_ligo_plane_wave_strain': test_3_ligo_plane_wave_strain(),
        'test_4_zero_shift_scalar_pv_ppn': test_4_zero_shift_scalar_pv_ppn(),
    }
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
