#!/usr/bin/env python3
"""New Hypothesis Test N2 (repaired after Codex Round 2 audit):
Can a positive-stiffness brane-thickness scalar s(x) (escaping Wall 1's negative-energy V_EH,3D)
mediate universal 3D Newtonian 0PN attraction (1/r) AND pass the Weak Equivalence Principle?

Two sharp, falsifiable checks:
  Part A (Range & Bulk Leakage — Exact Tridiagonal Layer-Stack Elimination):
    Eliminates two 4D bulk half-spaces coupled to a central brane layer with positive in-brane
    stiffness b_3*k^2 and restoring stiffness K_0.
    - Cross-checks the banded solve against the exact finite-grid discrete formula
        chi_N^{-1}(k) = K_0 + b_3*k^2 + (2*b_4/h) * [1 - sinh(N*a) / sinh((N+1)*a)],
        cosh(a) = 1 + (k^2 + m_bulk^2)*h^2/2,
      to machine precision.
    - Separately varies grid spacing h (0.10 vs 0.05 at fixed depth L_w = 60) and physical depth
      L_w (60 vs 120 at fixed h = 0.10).
    - Demonstrates that (1) K_0 > 0 gives short-range Yukawa in the decoupled brane limit,
      (2) a massless coupled bulk gives 2*b_4*|k| leakage (1/r^2 long-range potential, with a 1/r
      window only where b_3*k^2 >> 2*b_4*|k|), and (3) a gapped coupled bulk (m_bulk > 0) induces
      an effective brane mass 2*b_4*m_bulk unless b_4 -> 0.
  Part B (Weak Equivalence Principle — Independent Inertial Mass M_A & Scalar Charge q_A):
    Varies ambient brane thickness H(s) = H_0 + s (H_0 = pi => m_0(0) = 1.0) and measures:
      - Scalar charge q_A = -dE_A/ds at fixed conserved occupation Q (with step-halving ds = 1e-3
        vs 5e-4, wall-radius convergence R_wall = 28 vs 36, full BVP solver diagnostics, and exact
        stationary Feynman-Hellmann cross-check H_0*q_A == m_0^2*Q/omega for fixed 3D couplings).
      - Independent inertial mass M_A extracted directly by integrating laboratory-frame energy
        E(v) and momentum P(v) of boosted moving solitons at v in {0.0, 0.02, 0.04} to measure
        M_inert = (d^2 E / dP^2)^{-1}|_{P=0} and dP/dv|_0 alongside the 3D Derrick virial residual!
    Tests BOTH:
      - Model I: fixed 3D nonlinear couplings (g, s constant),
      - Model II: uniform-profile thickness-scaling hypothesis (g_eff, s_eff propto 1/H),
    and compares against the free n_w = 1 quantum (H_0*q/M = +1) and an analytic thickness-integrated
    Skyrmion scaling comparator (E_B propto H => H_0*q/M = -1), reporting normalized scalar-response
    contrasts alongside MICROSCOPE (eta_{Ti,Pt} = [-1.5 +/- 2.3 (stat) +/- 1.5 (syst)] x 10^-15,
    PRL 129, 121102).
"""

import json
import math
import sys
import numpy as np
from scipy.integrate import solve_bvp, solve_ivp
from scipy.linalg import solve_banded
from scipy.optimize import brentq


def tridiagonal_brane_susceptibility(k_val, K0, b3, b4, m_bulk, N_side=300, dw=0.1):
    """Exact tridiagonal solve of brane layer coupled to two bulk half-spaces of N_side layers each
    (with Dirichlet ghost sites one spacing beyond the outer boundaries)."""
    if b4 == 0.0:
        return float(K0 + b3 * (k_val**2))
    N_tot = 2 * N_side + 1
    mid = N_side
    ab = np.zeros((3, N_tot))
    t_w = b4 / dw
    d_bulk = b4 * (k_val**2 + m_bulk**2) * dw

    diag = np.full(N_tot, d_bulk + 2.0 * t_w)
    diag[mid] = K0 + b3 * (k_val**2) + 2.0 * t_w

    ab[0, 1:] = -t_w
    ab[1, :] = diag
    ab[2, :-1] = -t_w

    rhs = np.zeros(N_tot)
    rhs[mid] = 1.0
    phi = solve_banded((1, 1), ab, rhs)
    return float(1.0 / phi[mid])


def chi_inv_discrete_exact(k_val, K0, b3, b4, m_bulk, N_side, dw):
    """Exact discrete finite-grid inverse susceptibility for the implemented Dirichlet-ghost stencil:
      chi_N^{-1} = K_0 + b_3*k^2 + (2*b_4/dw) * [1 - sinh(N*a) / sinh((N+1)*a)],
      cosh(a) = 1 + (k^2 + m_bulk^2) * dw^2 / 2."""
    if b4 == 0.0:
        return float(K0 + b3 * (k_val**2))
    arg = 1.0 + 0.5 * (k_val**2 + m_bulk**2) * (dw**2)
    a = math.acosh(arg)
    if a == 0.0:
        ratio = float(N_side) / float(N_side + 1)
    else:
        # Overflow-safe exact identity: sinh(N a) / sinh((N+1) a) = exp(-a) * (1 - exp(-2 N a)) / (1 - exp(-2 (N+1) a))
        e_m2na = math.exp(-2.0 * N_side * a) if (2.0 * N_side * a) < 700.0 else 0.0
        e_m2n1a = math.exp(-2.0 * (N_side + 1) * a) if (2.0 * (N_side + 1) * a) < 700.0 else 0.0
        ratio = math.exp(-a) * (1.0 - e_m2na) / (1.0 - e_m2n1a)
    return float(K0 + b3 * (k_val**2) + (2.0 * b4 / dw) * (1.0 - ratio))


def part_a_layer_stack_range():
    """Verify exact inverse brane susceptibility chi^{-1}(k) across 4 regimes, separating spacing h from depth L_w."""
    b3 = 1.0
    k_vals = [0.02, 0.05, 0.10, 0.25, 0.50, 1.00]

    def scan_regime(name, K0, m_bulk, b4_val):
        rows = []
        max_disc_err = 0.0
        for kv in k_vals:
            # Physical wall (Dirichlet ghost site) sits at L_wall = (N_side + 1) * dw!
            # (1) Fixed physical wall L_wall = 60.0, spacing h = 0.10 (N_side = 599 => (599+1)*0.10 = 60.0)
            c_L60_h01 = tridiagonal_brane_susceptibility(kv, K0, b3, b4_val, m_bulk, N_side=599, dw=0.10)
            ex_L60_h01 = chi_inv_discrete_exact(kv, K0, b3, b4_val, m_bulk, N_side=599, dw=0.10)
            # (2) EXACT SAME physical wall L_wall = 60.0, halved spacing h = 0.05 (N_side = 1199 => (1199+1)*0.05 = 60.0)!
            c_L60_h005 = tridiagonal_brane_susceptibility(kv, K0, b3, b4_val, m_bulk, N_side=1199, dw=0.05)
            ex_L60_h005 = chi_inv_discrete_exact(kv, K0, b3, b4_val, m_bulk, N_side=1199, dw=0.05)
            # (3) Doubled physical wall L_wall = 120.0, fixed spacing h = 0.10 (N_side = 1199 => (1199+1)*0.10 = 120.0)!
            c_L120_h01 = tridiagonal_brane_susceptibility(kv, K0, b3, b4_val, m_bulk, N_side=1199, dw=0.10)
            ex_L120_h01 = chi_inv_discrete_exact(kv, K0, b3, b4_val, m_bulk, N_side=1199, dw=0.10)

            max_disc_err = max(
                max_disc_err,
                abs(c_L60_h01 - ex_L60_h01),
                abs(c_L60_h005 - ex_L60_h005),
                abs(c_L120_h01 - ex_L120_h01),
            )
            chi_inv_cont = K0 + b3 * (kv**2) + 2.0 * b4_val * math.sqrt(kv**2 + m_bulk**2)
            rows.append({
                'k': kv,
                'chi_inv_L60_h0p10': c_L60_h01,
                'chi_inv_L60_h0p05': c_L60_h005,
                'chi_inv_L120_h0p10': c_L120_h01,
                'chi_inv_discrete_exact_L120_h0p10': ex_L120_h01,
                'chi_inv_infinite_continuum': chi_inv_cont,
                'spacing_diff_h0p10_vs_h0p05_at_L60': abs(c_L60_h01 - c_L60_h005),
                'depth_diff_L60_vs_L120_at_h0p10': abs(c_L60_h01 - c_L120_h01),
                'b3k2_fraction_of_continuum_chi_inv': (b3 * kv**2) / chi_inv_cont,
            })
        p_box_L120 = math.log(rows[1]['chi_inv_L120_h0p10'] / rows[0]['chi_inv_L120_h0p10']) / math.log(0.05 / 0.02)
        p_cont = math.log(rows[1]['chi_inv_infinite_continuum'] / rows[0]['chi_inv_infinite_continuum']) / math.log(0.05 / 0.02)
        return {
            'regime': name,
            'max_abs_err_banded_vs_exact_discrete_formula': max_disc_err,
            'finite_box_secant_exponent_k0p02_to_0p05_L120': p_box_L120,
            'infinite_continuum_secant_exponent_k0p02_to_0p05': p_cont,
            'k_scan': rows,
        }

    return {
        'regime_1_massive_brane_K0_1_decoupled_bulk': scan_regime('Massive decoupled brane (K0=1, b4=0)', 1.0, 0.0, 0.0),
        'regime_2_massless_brane_massless_bulk_K0_0': scan_regime('Massless brane + massless coupled bulk (K0=0, m_bulk=0, b4=1)', 0.0, 0.0, 1.0),
        'regime_3_massless_brane_gapped_bulk_m_1': scan_regime('Massless brane + gapped coupled bulk (K0=0, m_bulk=1, b4=1)', 0.0, 1.0, 1.0),
        'regime_4_decoupled_massless_brane_only': scan_regime('Strictly decoupled massless brane (K0=0, b4=0)', 0.0, 0.0, 0.0),
    }


def solve_soliton_profile_full(omega, m0=1.0, g_nl=1.0, s_sat=1.25, R_wall=28.0):
    """Solve radial Robin-BC soliton BVP and return BOTH summary scalars AND full converged profile (rc, uc, upc)
    for independent boosted energy-momentum integration and Derrick virial verification."""
    kap = math.sqrt(m0**2 - omega**2)
    r_min = 1e-4

    def ivp_rhs(r, y):
        u, up = y
        psi = u / r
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

    # Separate virial integrals (for independent Derrick identity check!)
    I2 = float(4.0 * math.pi * np.trapz(uc**2, rc))
    I_grad = float(4.0 * math.pi * np.trapz(r2_psip2, rc))
    I_U = float(4.0 * math.pi * np.trapz((rc**2) * U_full, rc))
    Q_val = float(2.0 * omega * I2)
    E_val = float((omega**2) * I2 + I_grad + I_U)
    derrick_rel_res = abs((I_U - (omega**2) * I2) + I_grad / 3.0) / max(E_val, 1e-30)

    return {
        'omega': float(omega),
        'm0': float(m0),
        'g_nl': float(g_nl),
        's_sat': float(s_sat),
        'R_wall': float(R_wall),
        'bvp_success': bool(sol.success),
        'nodeless_positive': bool(np.all(uc > 0.0) and upc[0] > 0.1),
        'max_bvp_rms_residual': float(np.max(sol.rms_residuals)),
        'Q': Q_val,
        'E': E_val,
        'I2': I2,
        'I_grad': I_grad,
        'I_U': I_U,
        'derrick_virial_rel_residual': derrick_rel_res,
        'rc': rc,
        'psi_c': psi_c,
        'psip_c': (upc - psi_c) / rc,
        'U_full': U_full,
    }


def measure_independent_inertial_mass(sol_full):
    """Independently measure moving-soliton energy E(v) and momentum P_x(v) by direct 2D (r', cos theta)
    quadrature of laboratory-frame densities |d_t psi|^2 + |grad psi|^2 + U and -(d_t psi* d_x psi + c.c.)
    for boosted profiles psi(x, rho, t) = f(sqrt(gamma^2 (x - v t)^2 + rho^2)) exp(-i omega gamma (t - v x))
    at v = 0.0, 0.02, 0.04, extracting M_inert = (d^2 E / dP^2)^{-1}|_0 and dP/dv|_0 independently of E_0!"""
    rc = sol_full['rc']
    f = sol_full['psi_c']
    fp = sol_full['psip_c']
    U = sol_full['U_full']
    om = sol_full['omega']

    # 32-point Gauss-Legendre quadrature over mu = cos(theta) in [-1, 1] (dx dy dz = (2*pi/gamma) * r'^2 dr' dmu):
    mu_nodes, mu_weights = np.polynomial.legendre.leggauss(32)
    mu2 = mu_nodes[:, None]**2
    sin2 = 1.0 - mu2
    r2 = rc[None, :]**2
    f2 = f[None, :]**2
    fp2 = fp[None, :]**2
    U_arr = U[None, :]

    def integrate_EP(v):
        gam = 1.0 / math.sqrt(1.0 - v * v)
        # Lab-frame energy density at t = 0:
        # |d_t psi|^2 = (v*gam*mu*fp)^2 + (om*gam*f)^2
        # |d_x psi|^2 = (gam*mu*fp)^2 + (om*gam*v*f)^2
        # |d_rho psi|^2 = sin^2(theta) * fp^2
        eps_den = (
            (v * gam)**2 * mu2 * fp2 + (om * gam)**2 * f2
            + (gam**2) * mu2 * fp2 + (om * gam * v)**2 * f2
            + sin2 * fp2 + U_arr
        )
        # Lab-frame momentum density P_x = -(d_t psi^* d_x psi + c.c.) = 2*v*gam^2*mu^2*fp^2 + 2*om^2*gam^2*v*f^2
        px_den = 2.0 * v * (gam**2) * (mu2 * fp2 + (om**2) * f2)

        # Integrate over mu (axis 0) then r' (axis 1), multiplying by 2*pi/gamma:
        E_rad = np.sum(mu_weights[:, None] * eps_den, axis=0) * (rc**2)
        P_rad = np.sum(mu_weights[:, None] * px_den, axis=0) * (rc**2)
        E_val = float((2.0 * math.pi / gam) * np.trapz(E_rad, rc))
        P_val = float((2.0 * math.pi / gam) * np.trapz(P_rad, rc))
        return E_val, P_val

    E0_num, P0_num = integrate_EP(0.0)
    E1, P1 = integrate_EP(0.02)
    E2, P2 = integrate_EP(0.04)

    # Extract inertial mass independently via TWO finite-velocity estimators:
    # (1) M_d2E_dP2 = 1 / [2*(E(v) - E(0)) / P(v)^2] (Richardson-extrapolated v=0.02, 0.04 -> v->0!)
    # Notice E(P) = E_0 + P^2/(2 M) - P^4/(8 M^3) + ... => 2*(E - E0)/P^2 = 1/M - P^2/(4 M^3) + ...
    invM_v1 = 2.0 * (E1 - E0_num) / (P1**2)
    invM_v2 = 2.0 * (E2 - E0_num) / (P2**2)
    # Linear extrapolation in P^2 to P = 0:
    invM_extrap = (invM_v1 * (P2**2) - invM_v2 * (P1**2)) / (P2**2 - P1**2)
    M_from_d2E_dP2 = 1.0 / invM_extrap

    # (2) M_dP_dv = dP/dv|_{v=0} via Richardson extrapolation of P(v)/v at v = 0.02 and 0.04:
    M_dP_dv = (4.0 * (P1 / 0.02) - (P2 / 0.04)) / 3.0

    return {
        'E_at_v0': E0_num,
        'E_at_v0p02': E1,
        'P_at_v0p02': P1,
        'E_at_v0p04': E2,
        'P_at_v0p04': P2,
        'M_inert_from_d2E_dP2_inv': M_from_d2E_dP2,
        'M_inert_from_dP_dv': M_dP_dv,
        'rel_diff_M_d2E_dP2_vs_E0': abs(M_from_d2E_dP2 - E0_num) / E0_num,
        'rel_diff_M_dP_dv_vs_E0': abs(M_dP_dv - E0_num) / E0_num,
        'derrick_virial_rel_residual': sol_full['derrick_virial_rel_residual'],
    }


def part_b_equivalence_principle():
    """Independently measure scalar charge q_A = -dE_A/ds (at fixed Q) and boosted inertial mass M_A."""
    H0 = math.pi

    def soliton_at_thickness(Q_fixed, om_guess, s_val, scale_nonlinear_with_H: bool, R_wall=28.0):
        H_loc = H0 + s_val
        m0_loc = math.pi / H_loc
        if scale_nonlinear_with_H:
            # Uniform-profile thickness-scaling hypothesis (Model II)
            g_loc = 1.0 * (H0 / H_loc)
            s_loc = 1.25 * (H0 / H_loc)
        else:
            # Fixed 3D couplings (Model I)
            g_loc = 1.0
            s_loc = 1.25

        def q_diff(om):
            return solve_soliton_profile_full(om, m0=m0_loc, g_nl=g_loc, s_sat=s_loc, R_wall=R_wall)['Q'] - Q_fixed

        om_c = om_guess * m0_loc
        om_star = brentq(q_diff, om_c - 0.03, om_c + 0.03, xtol=1e-10, rtol=1e-10)
        return solve_soliton_profile_full(om_star, m0=m0_loc, g_nl=g_loc, s_sat=s_loc, R_wall=R_wall)

    s_ref_strong = solve_soliton_profile_full(0.72, m0=1.0, g_nl=1.0, s_sat=1.25, R_wall=28.0)
    s_ref_mod = solve_soliton_profile_full(0.80, m0=1.0, g_nl=1.0, s_sat=1.25, R_wall=28.0)
    inert_strong = measure_independent_inertial_mass(s_ref_strong)
    inert_mod = measure_independent_inertial_mass(s_ref_mod)

    def measure_q_over_M(label, s_ref, inert_res, scale_nl, ds=1e-3, R_wall=28.0):
        Q_fix = s_ref['Q']
        om0 = s_ref['omega']
        sp_sol = soliton_at_thickness(Q_fix, om0, +ds, scale_nl, R_wall=R_wall)
        sm_sol = soliton_at_thickness(Q_fix, om0, -ds, scale_nl, R_wall=R_wall)
        q_A = -(sp_sol['E'] - sm_sol['E']) / (2.0 * ds)
        M_A = inert_res['M_inert_from_d2E_dP2_inv']
        rec = {
            'particle': label,
            'scale_nl_with_H': scale_nl,
            'ds': ds,
            'R_wall': R_wall,
            'Q_fixed': Q_fix,
            'M_inertial_measured': M_A,
            'q_scalar_minus_dE_ds': q_A,
            'q_over_M': q_A / M_A,
            'H0_q_over_M': (q_A / M_A) * H0,
            'Q_residual_max': max(abs(sp_sol['Q'] - Q_fix), abs(sm_sol['Q'] - Q_fix)),
            'all_bvp_success': bool(s_ref['bvp_success'] and sp_sol['bvp_success'] and sm_sol['bvp_success']),
            'all_nodeless_positive': bool(s_ref['nodeless_positive'] and sp_sol['nodeless_positive'] and sm_sol['nodeless_positive']),
            'max_bvp_rms_residual': max(s_ref['max_bvp_rms_residual'], sp_sol['max_bvp_rms_residual'], sm_sol['max_bvp_rms_residual']),
        }
        if not scale_nl:
            # Exact stationary Feynman-Hellmann cross-check: H_0 * q_A == m_0^2 * Q / omega!
            fh_exact = (s_ref['m0']**2) * Q_fix / om0
            rec['stationary_FH_H0_q_exact'] = fh_exact
            rec['H0_q_rel_err_vs_stationary_FH'] = abs(H0 * q_A - fh_exact) / fh_exact
        return rec

    A1_m1 = measure_q_over_M('A1_strong_soliton_om0p72', s_ref_strong, inert_strong, False, ds=1e-3, R_wall=28.0)
    A2_m1 = measure_q_over_M('A2_moderate_soliton_om0p80', s_ref_mod, inert_mod, False, ds=1e-3, R_wall=28.0)
    A1_m2 = measure_q_over_M('A1_strong_soliton_om0p72', s_ref_strong, inert_strong, True, ds=1e-3, R_wall=28.0)
    A2_m2 = measure_q_over_M('A2_moderate_soliton_om0p80', s_ref_mod, inert_mod, True, ds=1e-3, R_wall=28.0)

    # Step-halving (ds = 5e-4) AND larger wall-radius (R_wall = 36.0 at IDENTICAL FIXED Q_ref!) across ALL 4 soliton cases!
    def check_conv(label, s_ref_28, inert_28, base_rec, scale_nl):
        Q_fix = s_ref_28['Q']
        om0 = s_ref_28['omega']
        ds_half_rec = measure_q_over_M(label + '_ds5e-4', s_ref_28, inert_28, scale_nl, ds=5e-4, R_wall=28.0)
        # Solve R_wall = 36.0 at the EXACT SAME conserved charge Q_fix (not holding omega fixed!):
        s_ref_36 = soliton_at_thickness(Q_fix, om0, 0.0, scale_nl, R_wall=36.0)
        inert_36 = measure_independent_inertial_mass(s_ref_36)
        r36_rec = measure_q_over_M(label + '_R36', s_ref_36, inert_36, scale_nl, ds=1e-3, R_wall=36.0)
        return {
            'Q_fixed': Q_fix,
            'R36_Q_residual': abs(s_ref_36['Q'] - Q_fix),
            'step_halving_ds1e-3_vs_5e-4_H0qM_rel_diff': abs(base_rec['H0_q_over_M'] - ds_half_rec['H0_q_over_M']) / abs(base_rec['H0_q_over_M']),
            'wall_R28_vs_R36_fixedQ_H0qM_rel_diff': abs(base_rec['H0_q_over_M'] - r36_rec['H0_q_over_M']) / abs(base_rec['H0_q_over_M']),
            'wall_R28_vs_R36_fixedQ_E_rel_diff': abs(s_ref_28['E'] - s_ref_36['E']) / abs(s_ref_28['E']),
            'wall_R28_vs_R36_fixedQ_M_rel_diff': abs(inert_28['M_inert_from_d2E_dP2_inv'] - inert_36['M_inert_from_d2E_dP2_inv']) / abs(inert_28['M_inert_from_d2E_dP2_inv']),
            'all_bvp_success': bool(ds_half_rec['all_bvp_success'] and r36_rec['all_bvp_success']),
            'all_nodeless_positive': bool(ds_half_rec['all_nodeless_positive'] and r36_rec['all_nodeless_positive']),
        }

    conv_all4 = {
        'A1_Model_I': check_conv('A1_m1', s_ref_strong, inert_strong, A1_m1, False),
        'A2_Model_I': check_conv('A2_m1', s_ref_mod, inert_mod, A2_m1, False),
        'A1_Model_II': check_conv('A1_m2', s_ref_strong, inert_strong, A1_m2, True),
        'A2_Model_II': check_conv('A2_m2', s_ref_mod, inert_mod, A2_m2, True),
    }

    q_over_M_free = +1.0 / H0
    q_over_M_skyrmion_analytic = -1.0 / H0

    def norm_contrast(r1, r2):
        return 2.0 * abs(r1 - r2) / (abs(r1) + abs(r2))

    return {
        'H0': H0,
        'independent_boosted_inertial_mass_verification': {
            'A1_strong_soliton_om0p72': inert_strong,
            'A2_moderate_soliton_om0p80': inert_mod,
        },
        'convergence_checks_all4_fixedQ': conv_all4,
        'model_I_fixed_3D_nonlinearity': {
            'A1_strong_soliton': A1_m1,
            'A2_moderate_soliton': A2_m1,
            'A3_free_nw1_quantum_analytic_H0_q_over_M': q_over_M_free * H0,
            'normalized_scalar_response_contrast_A1_vs_A2': norm_contrast(A1_m1['q_over_M'], A2_m1['q_over_M']),
            'normalized_scalar_response_contrast_A1_vs_free': norm_contrast(A1_m1['q_over_M'], q_over_M_free),
        },
        'model_II_uniform_profile_thickness_scaling_hypothesis': {
            'A1_strong_soliton': A1_m2,
            'A2_moderate_soliton': A2_m2,
            'A3_free_nw1_quantum_analytic_H0_q_over_M': q_over_M_free * H0,
            'normalized_scalar_response_contrast_A1_vs_A2': norm_contrast(A1_m2['q_over_M'], A2_m2['q_over_M']),
            'normalized_scalar_response_contrast_A1_vs_free': norm_contrast(A1_m2['q_over_M'], q_over_M_free),
        },
        'analytic_scaling_comparator_Skyrmion_E_propto_H': {
            'note': 'Analytic scaling comparator assuming E_B propto H and relativistic inertia M_B = E_B; not a relaxed 4D Skyrmion BVP.',
            'Skyrmion_analytic_H0_q_over_M': q_over_M_skyrmion_analytic * H0,
            'soliton_A1_Model_II_H0_q_over_M': A1_m2['H0_q_over_M'],
            'normalized_scalar_response_contrast_Skyrmion_vs_soliton': norm_contrast(A1_m2['q_over_M'], q_over_M_skyrmion_analytic),
            'opposite_sign_scalar_coupling': bool(A1_m2['q_over_M'] * q_over_M_skyrmion_analytic < 0.0),
        },
        'experimental_reference_MICROSCOPE_PRL_129_121102': {
            'eta_Ti_Pt_central': -1.5e-15,
            'stat_uncertainty': 2.3e-15,
            'syst_uncertainty': 1.5e-15,
            'note': 'Direct comparison against MICROSCOPE requires a full source model and total accelerations; our contrast measures the pure scalar-channel sensitivity ratio.',
        },
    }


def main():
    out = {
        'part_a_layer_stack_range': part_a_layer_stack_range(),
        'part_b_equivalence_principle': part_b_equivalence_principle(),
    }
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
