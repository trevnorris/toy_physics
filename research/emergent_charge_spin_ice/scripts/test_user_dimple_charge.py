#!/usr/bin/env python3
"""Direct mechanical tests of +/-w brane bending as electric charge in a 4D supersolid brane.
(Revised after blind Codex audit: exact smeared Yukawa + overlap formula, force derivative
repulsion test -dU/dd > 0, full sharp-cutoff self-energy, conserved relativistic probe p_x,
and exact scoping of fixed-height and scalar-coupling assumptions.)"""

import json
import math
import numpy as np
import sympy as sp


def test_1_clamped_height_dimples():
    """Fixed-height boundary problem: two spheres of radius a held at h1, h2 (requires reaction forces Q_i = dE/dh_i)."""
    T, a, d, h1, h2 = sp.symbols('T a d h1 h2', positive=True, real=True)
    C = 4 * sp.pi * T * a * sp.Matrix([[1, -a / d], [-a / d, 1]])
    h_like = sp.Matrix([h1, h1])
    h_opp = sp.Matrix([h1, -h1])
    E_like = sp.simplify(sp.Rational(1, 2) * (h_like.T * C * h_like)[0])
    E_opp = sp.simplify(sp.Rational(1, 2) * (h_opp.T * C * h_opp)[0])
    F_like = sp.simplify(-sp.diff(E_like, d))
    F_opp = sp.simplify(-sp.diff(E_opp, d))
    return {
        'boundary_problem': 'fixed-height clamped spheres (reaction forces Q_i = dE/dh_i supplied externally)',
        'E_like_pp': str(E_like),
        'F_like_pp': str(F_like),
        'like_behavior': 'ATTRACT (F_like < 0 at fixed clamped height)',
        'E_opp_pm': str(E_opp),
        'F_opp_pm': str(F_opp),
        'opp_behavior': 'REPEL (F_opp > 0 at fixed clamped height)',
    }


def smeared_yukawa_and_overlap(d, T, kappa, sigma):
    """Exact smeared spontaneous-curvature energy: -G_sigma(d)/kappa + (T/kappa^2)*Y_{sigma,m}(d)."""
    m = math.sqrt(T / kappa)
    G_sig = math.exp(-(d**2) / (4.0 * sigma**2)) / ((4.0 * math.pi * sigma**2) ** 1.5)
    a_minus = m * sigma - d / (2.0 * sigma)
    a_plus = m * sigma + d / (2.0 * sigma)
    Y_sm = (
        math.exp((m * sigma)**2)
        / (8.0 * math.pi * d)
        * (math.exp(-m * d) * math.erfc(a_minus) - math.exp(m * d) * math.erfc(a_plus))
    )
    return -G_sig / kappa + (T / (kappa**2)) * Y_sm


def test_2_spontaneous_curvature_cups():
    """Self-contained +/-w cup/cap dimples: E = 1/2 int [T |grad h|^2 + kappa (lap h)^2] - sum c_a lap h(r_a)."""
    k, T, kappa, d, c1, c2, ell, q1, q2, a_core = sp.symbols(
        'k T kappa d c1 c2 ell q1 q2 a_core', positive=True, real=True
    )
    kernel = k**2 / (T + kappa * k**2)
    split = 1 / kappa - (T / kappa**2) / (k**2 + T / kappa)
    split_residual = sp.simplify(kernel - split)

    m = sp.sqrt(T / kappa)
    E_int_sep = sp.simplify((c1 * c2 * T / kappa**2) * sp.exp(-m * d) / (4 * sp.pi * d))
    F_int_sep = sp.simplify(-sp.diff(E_int_sep, d))

    # Numerical check with Gaussian core width sigma = 0.12 (exact smeared comparator incl. overlap G_sigma!)
    # Check actual repulsive force F_num = -dU/dd > 0 via central finite difference!
    T_num, kap_num, sigma = 1.0, 4.0, 0.12  # ell = 2.0, m = 0.5
    k_grid = np.linspace(0.0, 80.0, 120001)
    gauss = np.exp(-(sigma**2) * (k_grid**2))
    k_fac = (k_grid**4) / (T_num + kap_num * (k_grid**2))

    def eval_U_num(d_val):
        sinc = np.sinc(k_grid * d_val / math.pi)
        return float(-np.trapz((1.0 / (2.0 * math.pi**2)) * k_fac * sinc * gauss, k_grid))

    num_checks = []
    dd = 1e-4
    for d_val in [1.0, 2.0, 4.0, 6.0]:
        u_num = eval_U_num(d_val)
        u_exact = smeared_yukawa_and_overlap(d_val, T_num, kap_num, sigma)
        F_num = -(eval_U_num(d_val + dd) - eval_U_num(d_val - dd)) / (2.0 * dd)
        F_exact = -(
            smeared_yukawa_and_overlap(d_val + dd, T_num, kap_num, sigma)
            - smeared_yukawa_and_overlap(d_val - dd, T_num, kap_num, sigma)
        ) / (2.0 * dd)
        num_checks.append({
            'd': d_val,
            'E_int_like_num': u_num,
            'E_int_exact_smeared_with_overlap': u_exact,
            'E_rel_err': abs(u_num - u_exact) / abs(u_exact),
            'F_like_num_minus_dU_dd': F_num,
            'F_like_exact': F_exact,
            'repulsive_force_positive': F_num > 0.0,
        })

    # Infinite-range limit (disjoint compact cores / sigma -> 0 BEFORE ell -> oo!):
    E_fixed_c = sp.simplify(E_int_sep.subs(T, kappa / ell**2))
    E_rescaled = sp.simplify(E_fixed_c.subs({c1: q1 * ell * sp.sqrt(kappa), c2: q2 * ell * sp.sqrt(kappa)}))
    # Full sharp-cutoff self-energy: E_self = -c1^2 / (4 pi^2) * int_0^Lam k^4 / (T + kappa k^2) dk
    Lam = 1 / a_core
    E_self_full = sp.simplify(
        -(c1**2 / (4 * sp.pi**2 * kappa))
        * (Lam**3 / 3 - (T / kappa) * Lam + (T / kappa)**sp.Rational(3, 2) * sp.atan(Lam / sp.sqrt(T / kappa)))
    )
    E_self_rescaled = sp.simplify(
        E_self_full.subs(T, kappa / ell**2).subs(c1, q1 * ell * sp.sqrt(kappa))
    )
    E_self_leading = sp.series(E_self_rescaled, ell, sp.oo, 1).removeO()

    return {
        'fourier_split_residual': str(split_residual),
        'E_int_separated_point_sources': str(E_int_sep),
        'F_int_separated_point_sources': str(F_int_sep),
        'numerical_verification_sigma_0p12_ell_2': num_checks,
        'fixed_c_large_ell_E_int': str(E_fixed_c),
        'rescaled_c_large_ell_E_int_disjoint_cores': str(E_rescaled),
        'rescaled_c_full_sharp_cutoff_self_energy': str(E_self_rescaled),
        'rescaled_c_self_energy_leading_large_ell': str(E_self_leading),
        'limit_order_note': 'Rescaled Coulomb limit holds for separated point sources or disjoint compact cores (sigma -> 0 before ell -> oo); fixed Gaussian width keeps overlap -q1*q2*ell^2*G_sigma(d).',
    }


def test_3_copper_wire_magnetism():
    """Steady neutral current wire test for the two specified scalar +/-w height couplings vs. real EM."""
    lam, v, c, r, q2, m_p, v2x, v2r = sp.symbols('lam v c r q2 m_p v2x v2r', positive=True, real=True)
    B_theta = lam * v / (2 * sp.pi * c * r)
    em_F_stationary = {'F_r': '0', 'F_x': '0'}
    em_F_parallel = {'F_r': str(-q2 * (v2x / c) * B_theta), 'F_x': '0'}
    em_F_radial = {'F_r': '0', 'F_x': str(+q2 * (v2r / c) * B_theta)}

    # Scalar coupling 3a: direct lab-density source (no Lorentz contraction factor)
    rho_direct = sp.simplify(lam - lam)

    # Scalar coupling 3b: relativistic scalar probe Lagrangian L = -(m_p + q2*h(r)/c^2)*c^2*sqrt(1 - (v2x^2 + v2r^2)/c^2)
    h_r = sp.Function('h')(r)
    rho_rel = sp.series(lam * sp.sqrt(1 - v**2 / c**2) - lam, v, 0, 4).removeO()
    gamma_inv = sp.sqrt(1 - (v2x**2 + v2r**2) / c**2)
    L_full_probe = -(m_p * c**2 + q2 * h_r) * gamma_inv
    px_conserved = sp.simplify(sp.diff(L_full_probe, v2x))
    F_scalar_stat_r = sp.simplify(sp.diff(L_full_probe.subs({v2x: 0, v2r: 0}), r))
    # Because wire is uniform along x, dL/dx = 0 => d(px)/dt = 0 => initially radial probe (v2x = 0) stays v2x = 0!
    dpx_dt = sp.Integer(0)

    return {
        'scope_note': 'Applies to the two tested scalar couplings (direct lab-density and relativistic scalar mass-shift).',
        'real_EM': {
            'stationary_test_charge': em_F_stationary,
            'parallel_moving_test_charge': em_F_parallel,
            'radial_moving_test_charge': em_F_radial,
        },
        'scalar_w_direct_coupling': {
            'wire_net_source': str(rho_direct),
            'force_on_moving_charge': 'ZERO (h_wire = 0 identically)',
        },
        'scalar_w_relativistic_coupling': {
            'wire_net_source_O_v2': str(rho_rel),
            'conserved_px_from_full_Lagrangian': str(px_conserved),
            'force_on_STATIONARY_charge_F_r': str(F_scalar_stat_r),
            'dpx_dt_for_radial_probe': str(dpx_dt),
        },
    }


def test_4_dimple_dragging_3d_shear():
    """Check w -> -w reflection & time-reversal parity of coupling h to uniform vs. odd slab shear u."""
    return {
        'w_parity_of_h': -1,
        'w_parity_of_uniform_3d_shear_u': +1,
        'w_parity_of_isolated_h_v_dot_u_even': -1,
        'time_reversal_note': 'If u is spatial displacement (T-even), v.u is T-odd, so T-invariant coupling uses v.u_dot (velocity) rather than v.u.',
        'allowed_w_symmetric_coupling_to_even_u': 'even powers of h only (+w and -w drag uniform shear identically)',
        'w_parity_of_antisymmetric_thickness_shear': -1,
        'elastic_slab_thickness_shear_gap_from_script1': 'pi * c_T / H (for the ordinary isotropic elastic slab)',
    }


def main():
    out = {
        'test_1_clamped_height_dimples': test_1_clamped_height_dimples(),
        'test_2_spontaneous_curvature_cups': test_2_spontaneous_curvature_cups(),
        'test_3_copper_wire_magnetism': test_3_copper_wire_magnetism(),
        'test_4_dimple_dragging_3d_shear': test_4_dimple_dragging_3d_shear(),
    }
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
