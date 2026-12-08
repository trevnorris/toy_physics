#!/usr/bin/env python3
"""Gap 2 test (Revised after blind Codex audit):
  0. 3+1D Sorkin/Dowker-Glaser variance scaling & conditional Planck-scale ell_k benchmark:
     - Explicitly separates the leading near-cone independent-event coefficient C4 = 4.2255 from
       full correlated 4D Monte Carlo noise across varied (T_box, ell_k/a).
     - Labels fifth-root bounds conditional on off-shell/massive scale |Box phi| ~ |phi|/lam^2
       (noting free on-shell light has Box phi = 0).
  1. Test 2A — Weak-field kinematics of conformal density-only metric vs. full GR light bending:
     - Explicitly integrates leading null-ray deflection angle int (dn/db) dz -> 0 (conformal) vs 4GM/(b c^2) (GR).
     - Labels massive-particle expansion weak-field kinematics for a supplied Phi (not a source derivation).
  2. Test 2B — Discrete curvature from pure causal order (2D Benincasa-Dowker R_BD):
     - Fixes BD prefactor independently as -8 from R_BD = -2 B^(2)(1), then verifies it recovers R = +2 H^2.
     - Compares MC means against exact finite-domain flat target 4(1-Z)e^{-Z}/ell_k^2 and exact 1D curved target.
  3. Test 2C — Kleitman-Rothschild 3-layer posets (BOTH closure-only and Bernoulli direct-link models)
     vs. smooth 2D Minkowski sprinkles + conditional everpresent-Lambda scale comparison (3 Omega_Lambda).
"""

import json
import math
import numpy as np
import sympy as sp
from scipy.integrate import quad


def exact_curved_bd_2d_target(H_val, alpha, ell_k):
    """Exact 1D integral for finite-domain smeared 2D Benincasa-Dowker expectation on curved de Sitter diamond.
    Uses x = u/(1+u), y = w/(1+w), beta = 2/(H^2 ell_k^2), q = (alpha/(1+alpha))^2, Z = -beta*ln(1-q)."""
    beta = 2.0 / ((H_val**2) * (ell_k**2))
    q = (alpha / (1.0 + alpha)) ** 2
    Z = -beta * math.log(1.0 - q)

    def integrand(z):
        if z <= 0.0:
            return 0.0
        P_z = 1.0 - 2.0 * z + 0.5 * (z**2)
        one_minus_exp = -math.expm1(-z / beta)
        if one_minus_exp <= 0.0:
            return 0.0
        return P_z * math.exp(-(1.0 - 1.0 / beta) * z) * math.log(q / one_minus_exp)

    # Split near z = 0 where log(q / (z/beta)) has a mild integrable log singularity
    pts = [0.0, min(1e-3, 0.01 * Z), min(0.1, 0.1 * Z), min(2.0, 0.5 * Z), Z]
    pts = sorted(set(p for p in pts if 0.0 <= p <= Z))
    val_tot = 0.0
    err_tot = 0.0
    for a_i, b_i in zip(pts[:-1], pts[1:]):
        v, e = quad(integrand, a_i, b_i, epsabs=1e-13, epsrel=1e-12, limit=200)
        val_tot += v
        err_tot += e
    R_fin = (-8.0 / (ell_k**2)) * (val_tot - 0.5)
    R_err = (8.0 / (ell_k**2)) * err_tot
    return R_fin, R_err, Z


def test_0_planck_window_4d():
    """Verify exact 4D Sorkin kernel, measure correlated 4D MC noise, and report conditional Planck scale benchmarks."""
    v = sp.symbols('v', positive=True, real=True)
    f4 = (1 - 9 * v + 8 * v**2 - sp.Rational(4, 3) * v**3) * sp.exp(-v)
    int_vmhalf = sp.simplify(sp.integrate(v**(-sp.Rational(1, 2)) * f4, (v, 0, sp.oo)))
    int_v0 = sp.simplify(sp.integrate(f4, (v, 0, sp.oo)))
    int_vphalf = sp.simplify(sp.integrate(v**(sp.Rational(1, 2)) * f4, (v, 0, sp.oo)))
    int_sq_vmhalf = sp.simplify(sp.integrate(v**(-sp.Rational(1, 2)) * f4**2, (v, 0, sp.oo)))
    c4_sq = sp.simplify(sp.Rational(8, 3) * sp.sqrt(6 * sp.pi) * int_sq_vmhalf)
    c4_indep = float(sp.N(sp.sqrt(c4_sq)))

    rng = np.random.default_rng(202612080)
    mc_checks = []
    for T_box, scale_mult, n_trials in [(4.0, 1.0, 80), (4.0, 1.5, 80), (4.0, 2.0, 80), (5.0, 1.5, 80), (5.0, 2.0, 80)]:
        V_cone = (math.pi / 3.0) * (T_box**4)
        eps = 1.0 / (scale_mult**4)
        pref = 4.0 / (math.sqrt(6.0) * (scale_mult**2))
        vals = []
        for _ in range(n_trials):
            n_ev = int(rng.poisson(V_cone))
            t_ev = -T_box * (rng.random(n_ev) ** 0.25)
            r_ev = (-t_ev) * (rng.random(n_ev) ** (1.0 / 3.0))
            cos_th = rng.uniform(-1.0, 1.0, size=n_ev)
            sin_th = np.sqrt(np.maximum(0.0, 1.0 - cos_th**2))
            az = rng.uniform(0.0, 2.0 * math.pi, size=n_ev)
            x_ev = r_ev * sin_th * np.cos(az)
            y_ev = r_ev * sin_th * np.sin(az)
            z_ev = r_ev * cos_th
            dt = t_ev[None, :] - t_ev[:, None]
            dr2 = ((x_ev[None, :] - x_ev[:, None])**2
                   + (y_ev[None, :] - y_ev[:, None])**2
                   + (z_ev[None, :] - z_ev[:, None])**2)
            n_inter = np.sum((dt > 0.0) & (dt * dt > dr2), axis=1)
            if eps == 1.0:
                w = np.where(n_inter == 0, 1.0,
                    np.where(n_inter == 1, -9.0,
                    np.where(n_inter == 2, 16.0,
                    np.where(n_inter == 3, -8.0, 0.0))))
            else:
                q = 1.0 - eps
                r_q = eps / q
                n_f = n_inter.astype(float)
                w = (q ** n_inter) * (
                    1.0
                    - 9.0 * r_q * n_f
                    + 8.0 * (r_q**2) * n_f * (n_f - 1.0)
                    - (4.0 / 3.0) * (r_q**3) * n_f * (n_f - 1.0) * (n_f - 2.0)
                )
            b_val = pref * (-1.0 + eps * float(np.sum(w)))
            vals.append(b_val)
        arr = np.array(vals)
        analytic_indep = c4_indep * T_box / (scale_mult**5)
        mc_std = float(np.std(arr, ddof=1))
        mc_checks.append({
            'T_box_in_a': T_box,
            'ell_k_over_a': scale_mult,
            'mean_B4_const': float(np.mean(arr)),
            'mc_std_noise': mc_std,
            'independent_event_near_cone_pred': analytic_indep,
            'ratio_mc_to_indep_pred': mc_std / analytic_indep,
        })

    # Conditional scale benchmarks for an off-shell / massive field benchmark |Box phi| ~ |phi|/lam^2
    # (NOT free on-shell plane-wave light, which has Box phi = 0!).
    ell_pl = 1.616255e-35
    lhc_scale = 1.0e-19
    scenarios = [
        ('LHC off-shell/massive scale (R = lam = 1e-19 m)', 1.0e-19, 1.0e-19),
        ('Nuclear scale (R = lam = 1e-15 m)', 1.0e-15, 1.0e-15),
        ('Atomic scale (R = lam = 1e-10 m)', 1.0e-10, 1.0e-10),
        ('Meter-scale sourced optical benchmark (lam = 5e-7 m, R = 1 m)', 1.0, 5.0e-7),
        ('Meter-scale sourced radio benchmark (R = lam = 1 m)', 1.0, 1.0),
        ('Hubble-horizon benchmark (lam = 1 m, R = 1.37e26 m)', 1.37e26, 1.0),
    ]
    physical_bounds = []
    for label, R_m, lam_m in scenarios:
        ell_k_min = (c4_indep * (ell_pl**2) * R_m * (lam_m**2)) ** 0.2
        physical_bounds.append({
            'scenario': label,
            'R_m': R_m,
            'lam_m': lam_m,
            'conditional_ell_k_min_meters_indep_event_approx': ell_k_min,
            'ratio_to_LHC_1e-19m': ell_k_min / lhc_scale,
        })

    return {
        'scope_note': 'C4_indep = 4.2255 is the leading near-cone independent-event variance coefficient (omitting single-event conditional variance and two-event interval covariance; full MC ratios range from ~1.06 at 2a to ~11 at bare 1a). Fifth-root scales are conditional order-of-magnitude benchmarks for |Box phi| ~ |phi|/lam^2 (free on-shell light has Box phi = 0).',
        'sympy_4d_lightcone_cancellations': {
            'int_v_mhalf_f4': str(int_vmhalf),
            'int_v_0_f4': str(int_v0),
            'int_v_phalf_f4': str(int_vphalf),
            'int_v_mhalf_f4_sq': str(int_sq_vmhalf),
            'C4_independent_event_prefactor': c4_indep,
        },
        'mc_4d_noise_scaling_checks': mc_checks,
        'conditional_planck_scale_ell_k_benchmarks': physical_bounds,
    }


def test_2a_conformal_density_vs_causal_tilt():
    """Exact SymPy weak-field kinematics: conformal tick-density metric vs. GR light bending & Weyl waves."""
    t, x, y, z = sp.symbols('t x y z', real=True)
    coords = [t, x, y, z]
    Omega = sp.Function('Omega')(t, x, y, z)
    Phi = sp.Function('Phi')(x, y, z)
    eps = sp.symbols('eps', real=True)

    eta = sp.diag(-1, 1, 1, 1)
    g_conf = Omega**2 * eta
    g_conf_inv = g_conf.inv()
    sqrt_neg_g = Omega**4

    Ex, Ey, Ez, Bx, By, Bz = sp.symbols('E_x E_y E_z B_x B_y B_z', real=True)
    F = sp.Matrix([
        [0, -Ex, -Ey, -Ez],
        [Ex, 0, Bz, -By],
        [Ey, -Bz, 0, Bx],
        [Ez, By, -Bx, 0],
    ])
    L_conf = sp.Integer(0)
    L_flat = sp.Integer(0)
    for mu in range(4):
        for nu in range(4):
            for al in range(4):
                for be in range(4):
                    if g_conf_inv[mu, al] != 0 and g_conf_inv[nu, be] != 0:
                        L_conf += g_conf_inv[mu, al] * g_conf_inv[nu, be] * F[mu, nu] * F[al, be]
                        L_flat += eta[mu, al] * eta[nu, be] * F[mu, nu] * F[al, be]
    L_conf = sp.simplify(-sp.Rational(1, 4) * sqrt_neg_g * L_conf)
    L_flat = sp.simplify(-sp.Rational(1, 4) * L_flat)
    maxwell_diff = sp.simplify(L_conf - L_flat)

    # Weak-field kinematics for a SUPPLIED potential Phi (does not derive a source law!):
    v_sq = sp.symbols('v_sq', real=True)
    L_part_conf_weak = sp.series(-sp.sqrt((1 + 2 * eps * Phi) * (1 - eps * v_sq)), eps, 0, 2).removeO()
    L_part_GR_weak = sp.series(-sp.sqrt((1 + 2 * eps * Phi) - (1 - 2 * eps * Phi) * eps * v_sq), eps, 0, 2).removeO()

    # Explicit leading-order null-ray deflection integral Delta_theta = int_{-oo}^{oo} (-dn/db) dz for point mass M, impact parameter b:
    G_s, M_s, c_s, b_s, z_s = sp.symbols('G M c b z', positive=True, real=True)
    r_ray = sp.sqrt(b_s**2 + z_s**2)
    n_conformal = sp.Integer(1)
    n_GR = 1 + 2 * G_s * M_s / (r_ray * c_s**2)
    deflection_conformal = sp.simplify(sp.integrate(-sp.diff(n_conformal, b_s), (z_s, -sp.oo, sp.oo)))
    deflection_GR = sp.simplify(sp.integrate(-sp.diff(n_GR, b_s), (z_s, -sp.oo, sp.oo)))

    # Weyl tensor of conformally flat 4D metric exp(2*(a_c*x^2 + b_c*y^2)) * eta_uv:
    a_c, b_c = sp.symbols('a_c b_c', real=True)
    f_fn = a_c * x**2 + b_c * y**2
    g_test = sp.exp(2 * f_fn) * eta
    g_inv = g_test.inv()

    Gamma = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for rho_i in range(4):
        for mu in range(4):
            for nu in range(4):
                s = sp.Integer(0)
                for sig in range(4):
                    if g_inv[rho_i, sig] != 0:
                        s += sp.Rational(1, 2) * g_inv[rho_i, sig] * (
                            sp.diff(g_test[sig, mu], coords[nu])
                            + sp.diff(g_test[sig, nu], coords[mu])
                            - sp.diff(g_test[mu, nu], coords[sig])
                        )
                Gamma[rho_i][mu][nu] = sp.simplify(s)

    R_up = [[[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for r in range(4):
        for s in range(4):
            for m in range(4):
                for n in range(4):
                    val = sp.diff(Gamma[r][s][n], coords[m]) - sp.diff(Gamma[r][s][m], coords[n])
                    for l in range(4):
                        val += Gamma[r][l][m] * Gamma[l][s][n] - Gamma[r][l][n] * Gamma[l][s][m]
                    R_up[r][s][m][n] = sp.simplify(val)

    Ric = [[sp.simplify(sum(R_up[r][m][r][n] for r in range(4))) for n in range(4)] for m in range(4)]
    R_scalar = sp.simplify(sum(g_inv[m, n] * Ric[m][n] for m in range(4) for n in range(4)))

    max_weyl_nonzero = 0
    for a_i in range(4):
        for b_i in range(4):
            for c_i in range(4):
                for d_i in range(4):
                    R_abcd = sum(g_test[a_i, r] * R_up[r][b_i][c_i][d_i] for r in range(4))
                    C_abcd = (
                        R_abcd
                        - sp.Rational(1, 2) * (
                            g_test[a_i, c_i] * Ric[b_i][d_i] - g_test[a_i, d_i] * Ric[b_i][c_i]
                            - g_test[b_i, c_i] * Ric[a_i][d_i] + g_test[b_i, d_i] * Ric[a_i][c_i]
                        )
                        + sp.Rational(1, 6) * R_scalar * (
                            g_test[a_i, c_i] * g_test[b_i, d_i] - g_test[a_i, d_i] * g_test[b_i, c_i]
                        )
                    )
                    if sp.simplify(C_abcd) != 0:
                        max_weyl_nonzero += 1

    h_p = sp.symbols('h_plus', real=True)
    c_x_ligo = sp.series(1 / sp.sqrt(1 + eps * h_p), eps, 0, 2).removeO()
    c_y_ligo = sp.series(1 / sp.sqrt(1 - eps * h_p), eps, 0, 2).removeO()

    return {
        'scope_note': 'Weak-field kinematics for a supplied potential Phi (does not derive a source equation or two-body 0PN dynamics). Conformal scalar metrics still have nonzero Ricci tides, but zero Weyl tensor and zero null light bending.',
        'maxwell_conformal_difference': str(maxwell_diff),
        'weak_field_kinematics_L_conformal': str(L_part_conf_weak),
        'weak_field_kinematics_L_GR': str(L_part_GR_weak),
        'integrated_null_ray_deflection_conformal': str(deflection_conformal),
        'integrated_null_ray_deflection_GR': str(deflection_GR),
        'conformal_test_Ricci_scalar_nonzero': str(sp.factor(R_scalar)),
        'conformal_test_Weyl_nonzero_components_out_of_256': max_weyl_nonzero,
        'LIGO_plus_cone_slope_x': str(c_x_ligo),
        'LIGO_plus_cone_slope_y': str(c_y_ligo),
    }


def test_2b_benincasa_dowker_curvature():
    """2D Benincasa-Dowker R_BD = -2 B^(2)(1) = (-8/a^2)*(-1/2 + N_0 - 2 N_1 + N_2) fixed independently,
    verified against exact curved 2D de Sitter (R = +2 H^2) AND exact finite-domain targets."""
    U, W, lam_s, M = sp.symbols('U W lam_s M', positive=True, real=True)
    denom = 1 + (lam_s / sp.sqrt(2)) * (U + W)
    rho_dA_density = 1 / denom**2
    z = (2 / lam_s**2) * sp.log(1 + (lam_s**2 / 2) * U * W / denom)
    integrand = rho_dA_density * (1 - 2 * z + sp.Rational(1, 2) * z**2) * sp.exp(-z)
    series_int = sp.series(integrand, lam_s, 0, 3).removeO().expand()

    def integrate_diamond(expr):
        inner = sp.integrate(expr, (W, 0, M))
        outer = sp.integrate(inner, (U, 0, M))
        return sp.limit(outer, M, sp.oo)

    I0 = sp.simplify(integrate_diamond(sp.simplify(series_int.coeff(lam_s, 0))))
    I1 = sp.simplify(integrate_diamond(sp.simplify(series_int.coeff(lam_s, 1))))
    I2 = sp.simplify(integrate_diamond(sp.simplify(series_int.coeff(lam_s, 2))))
    # Independently fixed Benincasa-Dowker operator R_BD = -2 * B^(2)(1) => prefactor -8:
    BD_fixed_prefactor = -8
    predicted_R_over_H2 = sp.simplify(BD_fixed_prefactor * I2)  # predicts +2 (exact match to 2D de Sitter R = +2 H^2!)

    # MC check with exact finite-domain flat & curved targets!
    H_val = 1.0
    alpha = 1.0
    A_dS = (2.0 / (H_val**2)) * math.log(((1.0 + alpha)**2) / (1.0 + 2.0 * alpha))
    rho = 400.0
    a_sq = 1.0 / rho
    n_trials = 600
    rng = np.random.default_rng(202612082)
    L_flat = math.sqrt(A_dS)
    C_norm = ((1.0 + alpha)**2) / (1.0 + 2.0 * alpha)

    def eval_bd_2d_mc(curved: bool, scale_mult: float):
        eps = 1.0 / (scale_mult**2)
        ell_k = scale_mult * math.sqrt(a_sq)
        vals = []
        for _ in range(n_trials):
            n_ev = int(rng.poisson(rho * A_dS))
            if curved:
                U1 = rng.random(n_ev)
                U2 = rng.random(n_ev)
                c_u = (C_norm ** U1) / (1.0 + alpha)
                u = (c_u * alpha) / (1.0 - c_u) - 1.0
                inv_term = (1.0 - U2) / (1.0 + u) + U2 / (1.0 + u + alpha)
                w = (1.0 / inv_term) - (1.0 + u)
            else:
                u = rng.uniform(0.0, L_flat, size=n_ev)
                w = rng.uniform(0.0, L_flat, size=n_ev)
            n_inter = np.sum((u[None, :] < u[:, None]) & (w[None, :] < w[:, None]), axis=1)
            if eps == 1.0:
                wt = np.where(n_inter == 0, 1.0,
                     np.where(n_inter == 1, -2.0,
                     np.where(n_inter == 2, 1.0, 0.0)))
            else:
                q = 1.0 - eps
                r_q = eps / q
                n_f = n_inter.astype(float)
                wt = (q ** n_inter) * (1.0 - 2.0 * r_q * n_f + 0.5 * (r_q**2) * n_f * (n_f - 1.0))
            r_val = (BD_fixed_prefactor * eps / a_sq) * (-0.5 + eps * float(np.sum(wt)))
            vals.append(r_val)
        arr = np.array(vals)
        Z_flat = A_dS / (ell_k**2)
        if curved:
            fin_target, fin_err, _ = exact_curved_bd_2d_target(H_val, alpha, ell_k)
        else:
            # Exact flat equal-area square target: 4 * (1 - Z) * exp(-Z) / ell_k^2!
            fin_target = 4.0 * (1.0 - Z_flat) * math.exp(-Z_flat) / (ell_k**2)
            fin_err = 0.0
        return {
            'curved_de_Sitter': curved,
            'ell_k_over_a': scale_mult,
            'exact_local_R': 2.0 if curved else 0.0,
            'exact_finite_domain_smeared_target': fin_target,
            'finite_target_quad_err': fin_err,
            'mean_R_BD': float(np.mean(arr)),
            'SE_of_mean': float(np.std(arr, ddof=1) / math.sqrt(n_trials)),
            'single_realization_std': float(np.std(arr, ddof=1)),
        }

    mc_results = []
    for mult in [1.0, 4.0, 6.0]:
        f_res = eval_bd_2d_mc(False, mult)
        c_res = eval_bd_2d_mc(True, mult)
        mc_results.append({
            'ell_k_over_a': mult,
            'flat': f_res,
            'curved': c_res,
            'curved_minus_flat_mean_SE': [
                c_res['mean_R_BD'] - f_res['mean_R_BD'],
                math.sqrt(c_res['SE_of_mean']**2 + f_res['SE_of_mean']**2),
            ],
            'finite_target_contrast': c_res['exact_finite_domain_smeared_target'] - f_res['exact_finite_domain_smeared_target'],
        })

    return {
        'sympy_2d_de_Sitter_fixed_BD_operator': {
            'independently_fixed_BD_prefactor': BD_fixed_prefactor,
            'I0_flat_term': str(I0),
            'I1_linear_H_term': str(I1),
            'I2_Ricci_H2_term': str(I2),
            'predicted_R_over_H2_expected_2': str(predicted_R_over_H2),
            'asymptotic_note': 'Leading small-(H*a) formal series; finite-domain smeared expectations are computed directly via exact 1D quadrature below.',
        },
        'mc_2d_curvature_and_finite_targets': mc_results,
    }


def test_2c_kr_collapse_and_everpresent_lambda():
    """Compare BOTH closure-only and full Bernoulli 3-layer KR posets vs. smooth 2D Minkowski sprinkles,
    plus conditional everpresent-Lambda scale comparison."""
    rng = np.random.default_rng(202612083)

    def bd_action_2d(adj_strict):
        n = adj_strict.shape[0]
        A = adj_strict.astype(np.int32)
        inter = A @ A
        mask = adj_strict.astype(bool)
        inter_masked = inter[mask]
        n0 = int(np.sum(inter_masked == 0))
        n1 = int(np.sum(inter_masked == 1))
        n2 = int(np.sum(inter_masked == 2))
        s_bd = 2 * (n - 2 * n0 + 4 * n1 - 2 * n2)
        return {'N': n, 'N0_links': n0, 'N1': n1, 'N2': n2, 'S_BD_2d': s_bd}

    poset_comparisons = []
    for N in [40, 80, 160, 320]:
        nA = N // 4
        nB = N // 2
        nC = N - nA - nB
        ab = (rng.random((nA, nB)) < 0.5).astype(np.int8)
        bc = (rng.random((nB, nC)) < 0.5).astype(np.int8)
        ac_trans = ((ab.astype(np.int32) @ bc.astype(np.int32)) > 0).astype(np.int8)

        # Model 1: Closure-only 3-layer KR poset
        adj_kr_clos = np.zeros((N, N), dtype=np.int8)
        adj_kr_clos[:nA, nA:nA+nB] = ab
        adj_kr_clos[nA:nA+nB, nA+nB:] = bc
        adj_kr_clos[:nA, nA+nB:] = ac_trans
        kr_clos_stats = bd_action_2d(adj_kr_clos)

        # Model 2: Standard KR with independent p=0.5 direct A->C links whenever no middle path exists
        adj_kr_bern = adj_kr_clos.copy()
        ac_extra = (rng.random((nA, nC)) < 0.5).astype(np.int8)
        adj_kr_bern[:nA, nA+nB:] = np.maximum(ac_trans, ac_extra)
        kr_bern_stats = bd_action_2d(adj_kr_bern)

        # Smooth 2D Minkowski sprinkle of exact same N
        u = rng.uniform(0.0, 1.0, size=N)
        w = rng.uniform(0.0, 1.0, size=N)
        adj_mink = ((u[:, None] < u[None, :]) & (w[:, None] < w[None, :])).astype(np.int8)
        mink_stats = bd_action_2d(adj_mink)

        log10_kr_leading = (N**2 / 4.0) * math.log10(2.0)
        log10_2d_upper = 2.0 * math.lgamma(N + 1) / math.log(10.0)

        poset_comparisons.append({
            'N': N,
            'KR_closure_only': kr_clos_stats,
            'KR_with_direct_Bernoulli_AC': kr_bern_stats,
            'Minkowski_2D_sprinkle': mink_stats,
            'KR_bern_S_BD_over_N2': kr_bern_stats['S_BD_2d'] / (N**2),
            'log10_KR_leading_count': log10_kr_leading,
            'log10_2D_order_upper_bound': log10_2d_upper,
        })

    c = 2.99792458e8
    ell_pl = 1.616255e-35
    Mpc_m = 3.085677581491367e22
    H0_s = 67.4e3 / Mpc_m
    R_H = c / H0_s
    V4_hubble = R_H**4
    Lambda_fluct_m2 = 1.0 / math.sqrt(V4_hubble)
    Lambda_obs_m2 = 3.0 * 0.685 * ((H0_s / c)**2)

    return {
        'scope_note': 'Single poset realizations per N and leading entropy bounds; dynamical collapse or suppression depends on the chosen quantum/statistical path-integral measure. Everpresent-Lambda ratio equals 3*Omega_Lambda algebraically for supplied V_4 = (c/H_0)^4.',
        'KR_vs_Minkowski_posets': poset_comparisons,
        'conditional_everpresent_lambda_scale': {
            'Hubble_radius_m': R_H,
            'N_planck_ticks_in_supplied_RH4': V4_hubble / (ell_pl**4),
            'Lambda_fluct_in_Planck_units': Lambda_fluct_m2 * (ell_pl**2),
            'Lambda_obs_in_Planck_units': Lambda_obs_m2 * (ell_pl**2),
            'ratio_obs_to_fluct_equals_3_Omega_Lambda': Lambda_obs_m2 / Lambda_fluct_m2,
        },
    }


def main():
    out = {
        'test_0_planck_window_4d': test_0_planck_window_4d(),
        'test_2a_conformal_density_vs_causal_tilt': test_2a_conformal_density_vs_causal_tilt(),
        'test_2b_benincasa_dowker_curvature': test_2b_benincasa_dowker_curvature(),
        'test_2c_kr_collapse_and_everpresent_lambda': test_2c_kr_collapse_and_everpresent_lambda(),
    }
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
