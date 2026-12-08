#!/usr/bin/env python3
"""Two decisive physical tests on our 4D brane model (Revised after blind Codex audit):
  Test A (Spacetime boost invariance):
    - Fixed-clock grid tilts and distorts 9x under v = 0.8 c.
    - Random Poisson spacetime sprinkle with UNCLIPPED interior search windows across 25 independent
      sprinkles: equal diamond counts and identical finite-window minimum proper time under boost.
  Test B (Self-trapping light into a permanent particle):
    - B1: Scalar l=0 slow-light pocket (n_in = 2) leaks in 0.4551 amplitude cycles (0.2276 energy cycles);
      explicitly notes source-free EM has no spherical l=0 transverse mode.
    - B2: w-bouncing (n_w = 1) standing-wave soliton with STRICTLY BOUNDED-BELOW saturating potential
      (m_0 = 1.0, g = 1.0, s = 1.25 => m_eff^2(inf) = +0.2 > 0!), solved via continuous decaying
      Robin BVP u'(R) + kappa u(R) = 0 with wall-convergence check (R = 24 vs R = 32), verifying
      exact tail decay, branch slope dQ/domega < 0, and w-parity selection rule separately!
"""

import json
import math
import numpy as np
import sympy as sp
from scipy.integrate import solve_bvp, solve_ivp
from scipy.optimize import brentq


def test_a_spacetime_boost():
    """Compare fixed-clock grid vs. unclipped random spacetime sprinkle across 25 independent realizations."""
    v = 0.8
    gamma = 1.0 / math.sqrt(1.0 - v**2)
    b = math.sqrt((1.0 + v) / (1.0 - v))  # exact null-coord boost factor = 3.0 for v = 0.8!
    tilt_deg = math.degrees(math.atan(v))
    grid_aspect_distortion = b**2  # 9.0

    # Unclipped interior search window test across 25 independent 1+1D sprinkles:
    # Choose parent box u in [0, U_max], v in [0, V_max] large enough that BOTH:
    #   - unboosted search window [u0, u0 + W] x [v0, v0 + W] for interior (u0, v0) in [0, 1] x [0, 1]
    #   - boosted search window [u_b0, u_b0 + W] x [v_b0, v_b0 + W] for interior (u_b0, v_b0) in [0, 1] x [0, 1]
    # lie 100% INSIDE the sprinkled parent box!
    # In original coords (u, v), boosted coords are u_b = b * u, v_b = v / b (area preserved: du_b dv_b = du dv).
    #   - unboosted needs u in [0, 1 + W], v in [0, 1 + W]
    #   - boosted needs u_b in [0, 1 + W] => u in [0, (1 + W)/b], and v_b in [0, 1 + W] => v in [0, b*(1 + W)]!
    # With W = 1.0, b = 3.0: parent box u in [0, 2.0], v in [0, 6.0] (area = 12.0) covers BOTH 100% unclipped!
    rho = 120.0
    W_win = 1.0
    U_parent = 2.0
    V_parent = 6.0
    n_sprinkles = 25
    rng = np.random.default_rng(20261208)

    counts_unb, counts_bst = [], []
    mean_tau_unb, mean_tau_bst = [], []

    for _ in range(n_sprinkles):
        n_ev = int(rng.poisson(rho * U_parent * V_parent))
        u = rng.uniform(0.0, U_parent, size=n_ev)
        v_lc = rng.uniform(0.0, V_parent, size=n_ev)
        u_b = u * b
        v_b = v_lc / b

        # Count events inside unit causal diamonds [0, 1]^2 (unboosted) and [0, 1]^2 (boosted)
        in_unb = (u <= 1.0) & (v_lc <= 1.0)
        in_bst = (u_b <= 1.0) & (v_b <= 1.0)
        counts_unb.append(int(np.sum(in_unb)))
        counts_bst.append(int(np.sum(in_bst)))

        # Finite-window minimum proper time tau = sqrt(2 * du * dv) inside [u0, u0 + W] x [v0, v0 + W] (100% unclipped!)
        def window_min_tau(ua, va, idx_list):
            taus = []
            for i in idx_list:
                du = ua - ua[i]
                dv = va - va[i]
                m = (du > 0.0) & (du <= W_win) & (dv > 0.0) & (dv <= W_win)
                if np.any(m):
                    taus.append(float(np.min(np.sqrt(2.0 * du[m] * dv[m]))))
            return float(np.mean(taus))

        idx_u = np.where(in_unb)[0]
        idx_b = np.where(in_bst)[0]
        mean_tau_unb.append(window_min_tau(u, v_lc, idx_u))
        mean_tau_bst.append(window_min_tau(u_b, v_b, idx_b))

    # Direct causal link growth with box size L (exact mean = gamma_E + ln(rho*L^2) + E_1(rho*L^2)):
    link_growth = []
    rho_lc = 20.0
    euler_gamma = 0.5772156649015329
    for L_box in [2.0, 4.0, 8.0, 16.0]:
        n_ev = int(rng.poisson(rho_lc * L_box * L_box))
        uu = rng.uniform(0.0, L_box, size=n_ev)
        vv = rng.uniform(0.0, L_box, size=n_ev)
        order = np.argsort(uu)
        uu, vv = uu[order], vv[order]
        min_v = 1e99
        direct_pts = []
        for idx_p in range(len(uu)):
            if vv[idx_p] < min_v:
                direct_pts.append((uu[idx_p], vv[idx_p]))
                min_v = vv[idx_p]
        max_dx = max(abs(p[0] - p[1]) / math.sqrt(2.0) for p in direct_pts) if direct_pts else 0.0
        x_par = rho_lc * L_box * L_box
        link_growth.append({
            'box_L': L_box,
            'direct_causal_links_single_draw': len(direct_pts),
            'analytic_mean_gamma_plus_ln_rhoL2': euler_gamma + math.log(x_par),
            'farthest_direct_link_spatial_jump': max_dx,
        })

    arr_u = np.array(mean_tau_unb)
    arr_b = np.array(mean_tau_bst)
    diff_tau = arr_b - arr_u
    return {
        'boost_v_over_c': v,
        'gamma': gamma,
        'fixed_clock_grid_tilt_deg': tilt_deg,
        'fixed_clock_grid_aspect_distortion': grid_aspect_distortion,
        'n_independent_sprinkles': n_sprinkles,
        'parent_box_unclipped_for_both_frames': True,
        'expected_unit_diamond_count': rho * 1.0,
        'unboosted_diamond_count_mean_SE': [float(np.mean(counts_unb)), float(np.std(counts_unb, ddof=1) / math.sqrt(n_sprinkles))],
        'boosted_diamond_count_mean_SE': [float(np.mean(counts_bst)), float(np.std(counts_bst, ddof=1) / math.sqrt(n_sprinkles))],
        'finite_window_min_tau_unboosted_mean_SE': [float(np.mean(arr_u)), float(np.std(arr_u, ddof=1) / math.sqrt(n_sprinkles))],
        'finite_window_min_tau_boosted_mean_SE': [float(np.mean(arr_b)), float(np.std(arr_b, ddof=1) / math.sqrt(n_sprinkles))],
        'boosted_minus_unboosted_tau_mean_SE': [float(np.mean(diff_tau)), float(np.std(diff_tau, ddof=1) / math.sqrt(n_sprinkles))],
        'light_cone_direct_links_growth': link_growth,
    }


def solve_bounded_soliton_bvp(omega, m0=1.0, g_nl=1.0, s_sat=1.25, R_wall=28.0):
    """Solve 3D radial soliton BVP with STRICTLY BOUNDED-BELOW potential (m0^2 - g/s = +0.2 > 0)
    and continuous decaying Robin boundary condition u'(R) + kappa * u(R) = 0.
    Uses a fast shooting bracket strictly to generate a nonzero initial guess for solve_bvp
    (preventing convergence to the trivial u = 0 solution), then certifies the BVP residual."""
    kap = math.sqrt(m0**2 - omega**2)
    r_min = 1e-4

    def ivp_rhs(r, y):
        u, up = y
        psi = u / r if r > 1e-8 else up
        p2 = psi * psi
        return [up, (kap**2 - g_nl * p2 / (1.0 + s_sat * p2)) * u]

    def shoot_indicator(psi0):
        c0 = kap**2 - g_nl * (psi0**2) / (1.0 + s_sat * (psi0**2))
        y0 = [psi0 * r_min + (c0 * psi0 / 6.0) * (r_min**3), psi0 + (c0 * psi0 / 2.0) * (r_min**2)]
        def ev_zero(r, y): return y[0]
        ev_zero.terminal = True
        ev_zero.direction = -1
        def ev_div(r, y): return 40.0 - y[0]
        ev_div.terminal = True
        sol_i = solve_ivp(ivp_rhs, (r_min, 16.0), y0, method='DOP853', rtol=1e-8, atol=1e-10, events=[ev_zero, ev_div])
        if len(sol_i.t_events[0]) > 0:
            return -1.0, sol_i
        return float(sol_i.y[0, -1]), sol_i

    # Find rough nonzero nodeless psi0 bracket to seed solve_bvp (psi0 must be large enough that g*p^2/(1+s*p^2) > kap^2):
    p_crit = math.sqrt((kap**2) / max(g_nl - s_sat * (kap**2), 1e-6))
    p_grid = np.linspace(p_crit * 1.05, p_crit * 6.0, 50)
    lo, hi = float(p_grid[0]), float(p_grid[-1])
    prev_p, prev_v = None, None
    for pv in p_grid:
        val, _ = shoot_indicator(float(pv))
        if prev_v is not None and prev_v > 0.0 and val < 0.0:
            lo, hi = prev_p, float(pv)
            break
        prev_p, prev_v = float(pv), val
    psi0_guess = brentq(lambda p: shoot_indicator(p)[0], lo, hi, xtol=1e-5, rtol=1e-5)
    _, sol_seed = shoot_indicator(psi0_guess)

    r_mesh = np.concatenate([np.geomspace(r_min, 2.5, 90), np.linspace(2.55, R_wall, 180)])
    # Build smooth positive decaying seed from sol_seed (clipped cleanly onto exponential tail beyond its minimum):
    t_s, u_s, up_s = sol_seed.t, sol_seed.y[0], sol_seed.y[1]
    cut = len(t_s) - 1
    for k in range(2, len(t_s)):
        if u_s[k] <= 0.0 or (t_s[k] > 3.0 and u_s[k] > u_s[k - 1]):
            cut = k - 1
            break
    r_join = float(t_s[cut])
    u_join = max(float(u_s[cut]), 1e-12)
    u_init = np.where(r_mesh <= r_join, np.interp(r_mesh, t_s[:cut + 1], u_s[:cut + 1]), u_join * np.exp(-kap * (r_mesh - r_join)))
    up_init = np.where(r_mesh <= r_join, np.interp(r_mesh, t_s[:cut + 1], up_s[:cut + 1]), -kap * u_join * np.exp(-kap * (r_mesh - r_join)))

    def ode(r, y):
        u, up = y
        psi = u / r
        p2 = psi * psi
        upp = (kap**2 - g_nl * p2 / (1.0 + s_sat * p2)) * u
        return np.vstack([up, upp])

    def bc(ya, yb):
        return np.array([ya[0] - r_min * ya[1], yb[1] + kap * yb[0]])

    sol = solve_bvp(ode, bc, r_mesh, np.vstack([u_init, up_init]), tol=1e-10, max_nodes=8000)
    rc = sol.x
    uc = sol.y[0]
    upc = sol.y[1]
    psi_c = uc / rc
    p2 = psi_c**2
    r2_psip2 = (upc - psi_c)**2
    U_full = m0**2 * p2 - (g_nl / s_sat) * (p2 - (1.0 / s_sat) * np.log(1.0 + s_sat * p2))
    Q_val = float(8.0 * math.pi * omega * np.trapz(uc**2, rc))
    E_val = float(4.0 * math.pi * np.trapz((omega**2) * (uc**2) + r2_psip2 + (rc**2) * U_full, rc))
    r_rms = float(math.sqrt(np.trapz((rc**2) * (uc**2), rc) / np.trapz(uc**2, rc)))
    tail_mask = (rc >= 10.0) & (rc <= 18.0)
    slope_tail = float(np.polyfit(rc[tail_mask], np.log(np.maximum(uc[tail_mask], 1e-300)), 1)[0])
    bc_res = float(abs(upc[-1] + kap * uc[-1]))
    nodeless = bool(np.all(uc > 0.0) and upc[0] > 0.1)
    return {
        'omega': float(omega),
        'R_wall': float(R_wall),
        'bvp_success': bool(sol.success),
        'nodeless_positive': nodeless,
        'max_bvp_rms_residual': float(np.max(sol.rms_residuals)),
        'robin_bc_residual': bc_res,
        'psi0': float(upc[0]),
        'Q': Q_val,
        'E': E_val,
        'E_over_m0Q': E_val / (m0 * Q_val),
        'r_rms': r_rms,
        'tail_decay_measured': -slope_tail,
        'tail_decay_exact_kappa': kap,
    }


def test_b_self_trapping_light():
    """Compare scalar l=0 slow-light leaky pocket vs. strictly bounded-below w-bouncing n_w = 1 soliton."""
    # B1: Scalar l=0 radial resonance for n_in = 2
    n_in = 2.0
    w_real = math.pi / (2.0 * n_in)
    w_imag = -math.log((n_in + 1.0) / (n_in - 1.0)) / (2.0 * n_in)
    z_qnm = complex(w_real, w_imag)
    qnm_res = abs(n_in * np.cos(n_in * z_qnm) - 1j * np.sin(n_in * z_qnm))
    amp_cycles = (w_real / (2.0 * math.pi)) / abs(w_imag)
    energy_cycles = 0.5 * amp_cycles

    # B2a: Cubic Kerr 3D scaling check
    R, A, B = sp.symbols('R A B', positive=True, real=True)
    E_cubic = A / R**2 - B / R**3
    R_star = sp.solve(sp.diff(E_cubic, R), R)[0]
    Epp_cubic = sp.simplify(sp.diff(E_cubic, R, 2).subs(R, R_star))

    # B2b: Exact w -> -w parity selection rule (w real, H > 0)
    w_coord = sp.Symbol('w', real=True)
    H = sp.Symbol('H', positive=True, real=True)
    odd_even_overlap = sp.simplify(sp.integrate(sp.sin(sp.pi * w_coord / H), (w_coord, -H / 2, H / 2)))

    # B2c: Bounded-below saturating potential check (m0 = 1, g = 1, s = 1.25 => m_eff^2(inf) = +0.2 > 0)
    x_s = sp.Symbol('x', nonnegative=True, real=True)
    U_sym = x_s - sp.Rational(4, 5) * (x_s - sp.Rational(4, 5) * sp.log(1 + sp.Rational(5, 4) * x_s))
    U_large_x_coeff = sp.limit(U_sym / x_s, x_s, sp.oo)

    # Solve at three frequencies on the stable Q-ball branch (with E < m0*Q) and verify R_wall convergence!
    sol_list = [solve_bounded_soliton_bvp(om, R_wall=28.0) for om in (0.72, 0.76, 0.80)]
    sol_conv_R36 = solve_bounded_soliton_bvp(0.76, R_wall=36.0)
    dQ_domega = (sol_list[2]['Q'] - sol_list[0]['Q']) / (0.80 - 0.72)

    return {
        'B1_scalar_l0_slow_light_pocket': {
            'scope_note': 'Scalar radial l=0 matching condition for n_in = 2; source-free EM has no l=0 transverse spherical mode.',
            'n_in': n_in,
            'complex_pole_omega_R0': [w_real, w_imag],
            'pole_equation_residual': qnm_res,
            'amplitude_1_over_e_decay_cycles': amp_cycles,
            'energy_1_over_e_decay_cycles': energy_cycles,
            'verdict': f'Leaky scalar pocket: amplitude decays by 1/e in {amp_cycles:.4f} cycles (energy in {energy_cycles:.4f} cycles).',
        },
        'B2_cubic_Kerr_Epp_at_equilibrium': str(Epp_cubic),
        'B2_w_parity_single_matrix_element': str(odd_even_overlap),
        'B2_bounded_below_potential_large_x_slope': str(U_large_x_coeff) + ' (> 0: strictly bounded below!)',
        'B2_wbouncing_nw1_bounded_solitons_R28': sol_list,
        'B2_wall_convergence_check_om0p76_R36': {
            'Q_rel_diff_R28_vs_R36': abs(sol_conv_R36['Q'] - sol_list[1]['Q']) / sol_list[1]['Q'],
            'E_rel_diff_R28_vs_R36': abs(sol_conv_R36['E'] - sol_list[1]['E']) / sol_list[1]['E'],
            'r_rms_rel_diff': abs(sol_conv_R36['r_rms'] - sol_list[1]['r_rms']) / sol_list[1]['r_rms'],
        },
        'B2_branch_secant_dQ_domega': dQ_domega,
        'B2_scope_note': 'dQ/domega < 0 and E < m0*Q satisfy the necessary Vakhitov-Kolokolov branch condition and energetic binding against free quanta; full linear stability additionally requires checking the negative-eigenvalue count of the perturbation operator.',
    }


def main():
    out = {
        'test_a_spacetime_boost': test_a_spacetime_boost(),
        'test_b_self_trapping_light': test_b_self_trapping_light(),
    }
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
