#!/usr/bin/env python3
"""First-principles test of Hurdles 1, 2, and 3 on a deformable-cell action.
(Revised after blind Codex audit:
  1. Keeps full h_zz kinetic mixing in the scalar generalized eigenproblem, yielding the EXACT
     nonzero scalar dispersion omega^2 = ((1 - lam)/(3*lam - 1)) * k_z^2 (at lam = 1/2: +k_z^2;
     at lam = 0: -k_z^2 runaway; singular at lam = 1/3; degenerate zero at lam = 1).
  2. Fixes header sign of transverse shift equation (nabla^2 N_i^T = +16*pi*G*J_i^T) and keeps
     static ADM assumptions explicit without overclaiming dynamical ghost removal or full PPN.
  3. Adds the explicit unequal-speed (c_cell != c_light) dispersion & static-coupling check.)"""

import json
import sympy as sp


def test_1_3d_cell_incompatibility_modes():
    """Quadratic 3D Einstein-Hilbert potential V_EH,3D with FULL 6-component kinetic mixing (including h_zz!)."""
    kz = sp.symbols('k_z', positive=True, real=True)
    hp, hc, Psi, hxz, hyz, hzz, lam = sp.symbols('h_plus h_cross Psi h_xz h_yz h_zz lam', real=True)
    h = sp.Matrix([
        [2 * Psi + hp, hc, hxz],
        [hc, 2 * Psi - hp, hyz],
        [hxz, hyz, hzz],
    ])
    tr_h = sp.trace(h)
    sum_h2 = sum(h[i, j]**2 for i in range(3) for j in range(3))
    sum_hz2 = h[0, 2]**2 + h[1, 2]**2 + h[2, 2]**2
    v_pot = sp.expand(sp.Rational(1, 4) * kz**2 * (sum_h2 - 2 * sum_hz2 + 2 * h[2, 2] * tr_h - tr_h**2))

    # Full 6-component kinetic energy T = 1/4 * (sum h_dot_ij^2 - lam * (tr h_dot)^2):
    hp_d, hc_d, Psi_d, hxz_d, hyz_d, z_d = sp.symbols('hp_d hc_d Psi_d hxz_d hyz_d z_d', real=True)
    hd = sp.Matrix([
        [2 * Psi_d + hp_d, hc_d, hxz_d],
        [hc_d, 2 * Psi_d - hp_d, hyz_d],
        [hxz_d, hyz_d, z_d],
    ])
    T_full = sp.expand(sp.Rational(1, 4) * (sum(hd[i, j]**2 for i in range(3) for j in range(3)) - lam * sp.trace(hd)**2))

    # Decoupled scalar (Psi, z = h_zz) 2x2 kinetic Hessian M_T and potential Hessian M_V:
    # Note: T = 1/2 * q_dot^T M_T q_dot, V = 1/2 * q^T M_V q => det(M_V - w^2 M_T) = 0!
    T_scalar = sp.expand(T_full.subs({hp_d: 0, hc_d: 0, hxz_d: 0, hyz_d: 0}))
    V_scalar = sp.expand(v_pot.subs({hp: 0, hc: 0, hxz: 0, hyz: 0}))
    M_T = sp.hessian(T_scalar, (Psi_d, z_d))
    M_V = sp.hessian(V_scalar, (Psi, hzz))
    w2 = sp.Symbol('w2')
    char_poly = sp.factor(sp.det(M_V - w2 * M_T))
    w2_roots = sp.solve(char_poly, w2)
    # Also verify kinetic determinant det(M_T) to identify singular lam = 1/3 and degenerate lam = 1:
    det_MT = sp.factor(sp.det(M_T))

    # Check kinetic norm v^T M_T v of the nonzero scalar eigenvector at lam = 1/2!
    M_T_half = M_T.subs(lam, sp.Rational(1, 2))
    M_V_half = M_V
    w2_half = sp.simplify([r for r in w2_roots if r != 0][0].subs(lam, sp.Rational(1, 2)))
    v_half = (M_V_half - w2_half * M_T_half).nullspace()[0]
    v_half_scaled = sp.simplify(v_half / v_half[0])  # normalize first entry Psi = 1 -> (1, 4)
    kin_norm_half = sp.simplify((v_half_scaled.T * M_T_half * v_half_scaled)[0])

    # TT modes (+ and x):
    w2_plus = sp.simplify(sp.diff(v_pot, hp, 2) / sp.diff(T_full, hp_d, 2))
    w2_cross = sp.simplify(sp.diff(v_pot, hc, 2) / sp.diff(T_full, hc_d, 2))

    return {
        'V_EH_3D_plane_wave_along_z': str(v_pot),
        'sliding_modes_hxz_hyz_hzz_in_V': [str(sp.diff(v_pot, v)) for v in (hxz, hyz, hzz)],
        'T_scalar_Psi_hzz_full_mixing': str(T_scalar),
        'det_kinetic_Hessian_scalar': str(det_MT),
        'singular_kinetic_lambda': '1/3 (det M_T = 0: trace mode has zero kinetic eigenvalue)',
        'omega2_LIGO_plus': str(w2_plus),
        'omega2_LIGO_cross': str(w2_cross),
        'exact_scalar_generalized_eigenvalues_with_hzz_mixing': [str(sp.simplify(r)) for r in w2_roots],
        'scalar_nonzero_omega2_at_lam_0': str(sp.simplify([r for r in w2_roots if r != 0][0].subs(lam, 0))) + ' (exponential runaway)',
        'scalar_nonzero_omega2_at_lam_half': str(w2_half) + ' (real frequency, NEGATIVE-ENERGY GHOST!)',
        'scalar_eigenvector_at_lam_half_Psi_hzz': [str(c) for c in v_half_scaled],
        'scalar_kinetic_norm_vT_MT_v_at_lam_half': str(kin_norm_half) + ' (< 0: ghost mode!)',
        'scalar_nonzero_omega2_at_lam_1': str(sp.simplify([r for r in w2_roots if r != 0][0].subs(lam, 1))) + ' (zero-frequency degeneracy; full ADM removes via N constraint)',
    }


def test_2_static_adm_solution():
    """Static weak-field ADM Einstein-Hilbert action with supplied matter coupling (units c = 1):
    ds^2 = -N^2 dt^2 + gamma_ij (dx^i + N^i dt)(dx^j + N^j dt), N = 1 - Phi, gamma_ij = (1 + 2 Psi) delta_ij.
    Static variation yields Phi_k = Psi_k = 4*pi*G*rho_k/k^2 and N_k^T = -16*pi*G*J_k^T/k^2
    (in real space: nabla^2 N_i^T = +16*pi*G*J_i^T for transverse current J_i^T)."""
    x = sp.Symbol('x', real=True)
    eps = sp.Symbol('eps', real=True)
    Phi_f = sp.Function('Phi')(x)
    Psi_f = sp.Function('Psi')(x)

    A = 1 + 2 * eps * Psi_f
    Ap = sp.diff(A, x)
    g_inv = [1 / A, 1 / A, 1 / A]
    G = [[[sp.Integer(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for k in range(3):
        for i in range(3):
            for j in range(3):
                di = Ap if (i == 0 and j == k) else 0
                dj = Ap if (j == 0 and i == k) else 0
                dk = Ap if (k == 0 and i == j) else 0
                G[k][i][j] = sp.Rational(1, 2) * g_inv[k] * (di + dj - dk)
    R_ij = [[sp.Integer(0) for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            val = 0
            for k in range(3):
                d_k_G = sp.diff(G[k][i][j], x) if k == 0 else 0
                d_j_G = sp.diff(G[k][i][k], x) if j == 0 else 0
                term3 = sum(G[k][k][l] * G[l][i][j] - G[k][j][l] * G[l][i][k] for l in range(3))
                val += d_k_G - d_j_G + term3
            R_ij[i][j] = sp.simplify(val)
    R3 = sp.simplify(sum(g_inv[i] * R_ij[i][i] for i in range(3)))
    sqrt_gamma = A**sp.Rational(3, 2)
    N_lapse = 1 - eps * Phi_f
    integrand = sp.series(N_lapse * sqrt_gamma * R3, eps, 0, 3).removeO()
    quad_term = sp.expand(integrand.coeff(eps, 2))

    k2, Phi_k, Psi_k, Np_k, rho_k, J_k, G_N = sp.symbols('k2 Phi_k Psi_k Np_k rho_k J_k G_N', real=True)
    k_sym = sp.Symbol('k', positive=True, real=True)
    avg_quad = sp.simplify(
        sp.integrate(
            quad_term.subs({
                Psi_f: Psi_k * sp.cos(k_sym * x),
                Phi_f: Phi_k * sp.cos(k_sym * x),
            }).doit(),
            (x, 0, 2 * sp.pi / k_sym)
        ) / (2 * sp.pi / k_sym)
    )
    # Exact Fourier quadratic form of N * sqrt(gamma) * R^(3): +2*k^2*Psi^2 - 4*k^2*Phi*Psi!
    L_static_fourier = sp.simplify(2 * avg_quad).subs(k_sym**2, k2)

    # Supplied weak-field ADM Lagrangian + matter coupling (+rho*Phi + J_T . N_T):
    L_total = (1 / (16 * sp.pi * G_N)) * (L_static_fourier + sp.Rational(1, 2) * k2 * Np_k**2) + rho_k * Phi_k + J_k * Np_k
    sol = sp.solve([sp.diff(L_total, Phi_k), sp.diff(L_total, Psi_k), sp.diff(L_total, Np_k)], [Phi_k, Psi_k, Np_k])
    v = sp.Symbol('v', real=True)
    return {
        'scope_note': 'Static variation of supplied weak-field ADM action and matter coupling (transverse current J_T only; full dynamical constraint count and full PPN require time-dependent ADM and longitudinal current potentials).',
        'exact_R3_conformal': str(R3),
        'L_EH_static_Fourier_coeff': str(L_static_fourier),
        'solved_Phi_k': str(sp.simplify(sol[Phi_k])),
        'solved_Psi_k': str(sp.simplify(sol[Psi_k])),
        'solved_N_perp_k': str(sp.simplify(sol[Np_k])),
        'real_space_shift_PDE_sign': 'nabla^2 N_i^T = +16*pi*G*J_i^T (since -k^2 N_k^T = +16*pi*G*J_k^T)',
        'derived_Phi_over_Psi': str(sp.simplify(sol[Phi_k] / sol[Psi_k])),
        'derived_transverse_N_over_Phi_v': str(sp.simplify(sol[Np_k].subs(J_k, rho_k * v) / (sol[Phi_k] * v))),
    }


def test_3_unequal_speed_c_cell_vs_c_light():
    """Explicit test when cell tensor propagation speed c_g != light speed c_em in Lorentz-breaking ADM."""
    cg, cem, k, rho_k, J_k, G_N = sp.symbols('c_g c_em k rho_k J_k G_N', positive=True, real=True)
    Phi_k, Psi_k, Np_k = sp.symbols('Phi_k Psi_k Np_k', real=True)
    # In units c_em = 1, give spatial curvature coefficient c_g^2 relative to kinetic/extrinsic curvature (K_ij^2 - K^2):
    #   L = (1/(16*pi*G)) * [ 1/4 * (hdot_+^2 - c_g^2 k^2 h_+^2) + c_g^2*(2 k^2 Psi^2 - 4 k^2 Phi Psi) + (1/2) k^2 Np^2 ] + rho*Phi + J*Np
    # Look at what happens to static gravitational coupling G_stat vs gravitomagnetic shift N_perp!
    L_unequal = (1 / (16 * sp.pi * G_N)) * (
        cg**2 * (2 * k**2 * Psi_k**2 - 4 * k**2 * Phi_k * Psi_k) + sp.Rational(1, 2) * k**2 * Np_k**2
    ) + rho_k * Phi_k + J_k * Np_k
    sol = sp.solve([sp.diff(L_unequal, Phi_k), sp.diff(L_unequal, Psi_k), sp.diff(L_unequal, Np_k)], [Phi_k, Psi_k, Np_k])
    v = sp.Symbol('v', real=True)
    # Ratio N_perp / (Phi * v) scales as -4 * c_g^2 (breaks GR ratio -4 whenever c_g != c_em = 1!)
    ratio_grav_mag = sp.simplify(sol[Np_k].subs(J_k, rho_k * v) / (sol[Phi_k] * v))
    return {
        'tensor_wave_speed_squared_in_c_em_units': str(cg**2),
        'static_Phi_over_Psi': str(sp.simplify(sol[Phi_k] / sol[Psi_k])),
        'effective_Newton_G_eff': str(sp.simplify(sol[Phi_k] * k**2 / (4 * sp.pi * rho_k))),
        'transverse_frame_drag_N_over_Phi_v': str(ratio_grav_mag),
        'verdict': 'If c_g != c_em, the transverse shift ratio shifts to -4*(c_g/c_em)^2; GW170817 constrains (c_g - c_em)/c_em to [-3e-15, +7e-16] under standard analysis assumptions (full PPN requires longitudinal current potentials as well).',
    }


def main():
    out = {
        'test_1_3d_cell_incompatibility_modes': test_1_3d_cell_incompatibility_modes(),
        'test_2_static_adm_solution': test_2_static_adm_solution(),
        'test_3_unequal_speed_c_cell_vs_c_light': test_3_unequal_speed_c_cell_vs_c_light(),
    }
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
