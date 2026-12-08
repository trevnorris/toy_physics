#!/usr/bin/env python3
"""New Hypothesis Test N3 (polished after Codex Round 2 audit):
Finite-cone 8-probe covariance measurement for the 4D Sorkin/Benincasa-Dowker operator B_{ell_k}^{(4)}
inside a SINGLE shared 3+1D Poisson sprinkle.

Setup:
  - Places 8 probe events at the corners of a 3D spatial cube (+-W/2, +-W/2, +-W/2) at t = 0
    inside ONE shared 3+1D Poisson realization covering the exact union of all 8 past cones
    down to t = -T_cone (exact inverse-CDF sampling of bounding truncated cone r <= |t| + R_det).
  - Applies the exact 4D interval-count operator B_{ell_k}^{(4)} to:
      (A) smooth wave phi(t, x) = cos(omega * t) (omega = 0.6, continuum local Box phi(0) = +0.36),
      (B) constant field phi = 1.0 (omega = 0.0, continuum local Box phi(0) = 0.0).
  - Repeats over N_trials = 80 independent shared realizations per configuration.
  - Compares measured mean against BOTH the local continuum limit AND the exact finite-depth,
    finite-smearing Poisson expectation integral:
      E[B_ell^(4) phi(0)] = (4 / (sqrt(6) * ell^2)) * [-1 + (4*pi / ell^4) * int_0^T du cos(omega*u)
                             * int_0^u r^2 dr exp(-z) * (1 - 9z + 8z^2 - (4/3)z^3)],
      z = pi * (u^2 - r^2)^2 / (24 * ell^4).
  - Reports the full 8x8 covariance matrix C, single-probe variance, diagonal-only independent control,
    actual detector-averaged variance w^T C w, variance ratio, and whole-realization bootstrap SEs
    (500 bootstrap resamples).
"""

import json
import math
import numpy as np
from scipy.integrate import quad


def exact_finite_cone_expected_mean(T_cone, scale_mult, omega_field, n_gl=64):
    """Exact analytical Poisson expectation E[B_{ell}^{(4)} cos(omega*t)] on the finite past cone t in [-T_cone, 0]."""
    ell = float(scale_mult)
    ell4 = ell ** 4
    pref = 4.0 / (math.sqrt(6.0) * (ell ** 2))
    # Map y = r / u in [0, 1] using Gauss-Legendre nodes shifted to [0, 1]:
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_gl)
    y = 0.5 * (gl_x + 1.0)
    wy = 0.5 * gl_w
    y2 = y * y
    one_minus_y2_sq = (1.0 - y2) ** 2

    def integrand_u(u):
        if u <= 0.0:
            return 0.0
        z = (math.pi * (u ** 4) / (24.0 * ell4)) * one_minus_y2_sq
        f4 = np.exp(-z) * (1.0 - 9.0 * z + 8.0 * (z ** 2) - (4.0 / 3.0) * (z ** 3))
        inner = (u ** 3) * float(np.dot(wy, y2 * f4))
        return math.cos(omega_field * u) * inner

    val_int, err_int = quad(integrand_u, 0.0, T_cone, epsabs=1e-12, epsrel=1e-11, limit=200)
    mean_exact = pref * (-1.0 + (4.0 * math.pi / ell4) * val_int)
    return float(mean_exact), float(pref * (4.0 * math.pi / ell4) * err_int)


def eval_b4_at_probe(probe_xyz, ev_t, ev_xyz, omega_field, scale_mult):
    """Exact 4D Sorkin/Benincasa-Dowker operator B_{ell_k}^{(4)} phi(0, probe_xyz) with a = 1 (rho = 1)."""
    dx = ev_xyz[:, 0] - probe_xyz[0]
    dy = ev_xyz[:, 1] - probe_xyz[1]
    dz = ev_xyz[:, 2] - probe_xyz[2]
    in_cone = (ev_t < 0.0) & ((ev_t * ev_t) > (dx * dx + dy * dy + dz * dz))
    tc = ev_t[in_cone]
    xc = ev_xyz[in_cone, 0]
    yc = ev_xyz[in_cone, 1]
    zc = ev_xyz[in_cone, 2]
    n_c = len(tc)

    eps = 1.0 / (scale_mult ** 4)
    pref = 4.0 / (math.sqrt(6.0) * (scale_mult ** 2))
    phi_0 = 1.0

    if n_c == 0:
        return pref * (-phi_0), 0

    dt = tc[None, :] - tc[:, None]
    dr2 = (xc[None, :] - xc[:, None]) ** 2 + (yc[None, :] - yc[:, None]) ** 2 + (zc[None, :] - zc[:, None]) ** 2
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
            + 8.0 * (r_q ** 2) * n_f * (n_f - 1.0)
            - (4.0 / 3.0) * (r_q ** 3) * n_f * (n_f - 1.0) * (n_f - 2.0)
        )

    phi_ev = np.cos(omega_field * tc)
    val = pref * (-phi_0 + eps * float(np.dot(w, phi_ev)))
    return val, n_c


def run_shared_detector_config(W_det, T_cone, scale_mult, omega_field=0.6, n_trials=80, seed=20261208):
    """Run n_trials independent shared 3+1D sprinkles covering 8 cube-corner probes of width W_det."""
    rng = np.random.default_rng(seed)
    half = 0.5 * W_det
    probes = np.array([
        (sx * half, sy * half, sz * half)
        for sx in (-1.0, 1.0) for sy in (-1.0, 1.0) for sz in (-1.0, 1.0)
    ], dtype=float)
    n_probes = len(probes)
    R_det = math.sqrt(3.0) * half
    V_env = (math.pi / 3.0) * ((T_cone + R_det) ** 4 - R_det ** 4)

    samples = np.zeros((n_trials, n_probes), dtype=float)
    mean_cone_counts = []

    for tr in range(n_trials):
        n_ev = int(rng.poisson(V_env))
        s_rad = (R_det ** 4 + rng.random(n_ev) * ((T_cone + R_det) ** 4 - R_det ** 4)) ** 0.25
        ev_t = -(s_rad - R_det)
        r_ev = s_rad * (rng.random(n_ev) ** (1.0 / 3.0))
        cos_th = rng.uniform(-1.0, 1.0, size=n_ev)
        sin_th = np.sqrt(np.maximum(0.0, 1.0 - cos_th ** 2))
        az = rng.uniform(0.0, 2.0 * math.pi, size=n_ev)
        ev_xyz = np.column_stack([r_ev * sin_th * np.cos(az), r_ev * sin_th * np.sin(az), r_ev * cos_th])

        c_sum = 0
        for p_idx in range(n_probes):
            val, nc = eval_b4_at_probe(probes[p_idx], ev_t, ev_xyz, omega_field, scale_mult)
            samples[tr, p_idx] = val
            c_sum += nc
        mean_cone_counts.append(c_sum / float(n_probes))

    C = np.cov(samples, rowvar=False, ddof=1)
    w_eq = np.full(n_probes, 1.0 / n_probes)
    var_avg = float(w_eq @ C @ w_eq)
    var_single_mean = float(np.mean(np.diag(C)))
    var_indep_control = var_single_mean / float(n_probes)
    corr_amp_ratio = var_avg / max(var_indep_control, 1e-30)

    std_vec = np.sqrt(np.maximum(np.diag(C), 1e-30))
    corr_mat = C / np.outer(std_vec, std_vec)
    off_vals = [float(corr_mat[i, j]) for i in range(n_probes) for j in range(i + 1, n_probes)]
    edge_vals = []
    diag_vals = []
    for i in range(n_probes):
        for j in range(i + 1, n_probes):
            d_ij = float(np.linalg.norm(probes[i] - probes[j]))
            if abs(d_ij - W_det) < 1e-6:
                edge_vals.append(float(corr_mat[i, j]))
            elif abs(d_ij - math.sqrt(3.0) * W_det) < 1e-6:
                diag_vals.append(float(corr_mat[i, j]))

    # Whole-realization bootstrap uncertainty (500 resamples of the 8-probe trial rows):
    boot_rng = np.random.default_rng(seed + 10000)
    n_boot = 500
    b_var_avg = np.empty(n_boot)
    b_ratio = np.empty(n_boot)
    b_off = np.empty(n_boot)
    triu_i, triu_j = np.triu_indices(n_probes, k=1)
    for b in range(n_boot):
        idx = boot_rng.integers(0, n_trials, size=n_trials)
        Cb = np.cov(samples[idx], rowvar=False, ddof=1)
        va = float(w_eq @ Cb @ w_eq)
        vs = float(np.mean(np.diag(Cb)))
        b_var_avg[b] = va
        b_ratio[b] = va / max(vs / float(n_probes), 1e-30)
        sb = np.sqrt(np.maximum(np.diag(Cb), 1e-30))
        cm = Cb / np.outer(sb, sb)
        b_off[b] = float(np.mean(cm[triu_i, triu_j]))

    det_means = samples @ w_eq
    signal_mean = float(np.mean(det_means))
    signal_se = float(np.std(det_means, ddof=1) / math.sqrt(n_trials))

    # Exact finite-depth, finite-smearing analytical expectation + GL convergence check (64 vs 128):
    exact_mean_64, exact_quad_err = exact_finite_cone_expected_mean(T_cone, scale_mult, omega_field, n_gl=64)
    exact_mean_128, _ = exact_finite_cone_expected_mean(T_cone, scale_mult, omega_field, n_gl=128)
    z_score_vs_exact_finite = (signal_mean - exact_mean_64) / max(signal_se, 1e-30)

    return {
        'omega_field': omega_field,
        'W_det_in_a': W_det,
        'W_det_over_ell_k': W_det / scale_mult,
        'T_cone_in_a': T_cone,
        'ell_k_over_a': scale_mult,
        'n_trials': n_trials,
        'V_env_expected_events': V_env,
        'mean_events_per_probe_cone': float(np.mean(mean_cone_counts)),
        'local_continuum_Box_phi_target': omega_field ** 2,
        'exact_finite_cone_expected_mean': exact_mean_64,
        'exact_finite_cone_gl64_vs_128_diff': abs(exact_mean_64 - exact_mean_128),
        'exact_finite_cone_quad_err': exact_quad_err,
        'detector_filtered_signal_mean': signal_mean,
        'detector_filtered_signal_SE': signal_se,
        'z_score_measured_vs_exact_finite_mean': z_score_vs_exact_finite,
        'single_probe_var_mean': var_single_mean,
        'diagonal_only_indep_control_var': var_indep_control,
        'actual_detector_avg_var_wTCw': var_avg,
        'actual_detector_avg_var_bootstrap_SE': float(np.std(b_var_avg, ddof=1)),
        'variance_ratio_actual_over_indep': corr_amp_ratio,
        'variance_ratio_bootstrap_SE': float(np.std(b_ratio, ddof=1)),
        'noise_reduction_factor_std_single_over_std_avg': math.sqrt(var_single_mean / max(var_avg, 1e-30)),
        'mean_off_diag_correlation': float(np.mean(off_vals)),
        'mean_off_diag_corr_bootstrap_SE': float(np.std(b_off, ddof=1)),
        'nearest_edge_pair_mean_corr': float(np.mean(edge_vals)),
        'body_diagonal_pair_mean_corr': float(np.mean(diag_vals)),
        'covariance_matrix_8x8': C.tolist(),
    }


def main():
    configs = [
        (0.4, 3.5, 1.5, 0.6, 80, 101),
        (1.5, 3.5, 1.5, 0.6, 80, 102),
        (3.0, 3.5, 1.5, 0.6, 80, 103),
        (1.5, 4.5, 1.5, 0.6, 80, 104),
        (0.5, 4.0, 2.0, 0.6, 80, 105),
        (2.0, 4.0, 2.0, 0.6, 80, 106),
        (0.4, 3.5, 1.5, 0.0, 80, 201),
        (1.5, 3.5, 1.5, 0.0, 80, 202),
        (1.5, 4.5, 1.5, 0.0, 80, 203),
        (2.0, 4.0, 2.0, 0.0, 80, 204),
    ]
    results = [
        run_shared_detector_config(W_det=w, T_cone=tc, scale_mult=sm, omega_field=om, n_trials=nt, seed=sd)
        for (w, tc, sm, om, nt, sd) in configs
    ]
    out = {
        'n_probes_per_shared_sprinkle': 8,
        'n_trials_per_config': 80,
        'n_bootstrap_resamples': 500,
        'shared_sprinkle_detector_scan': results,
    }
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
