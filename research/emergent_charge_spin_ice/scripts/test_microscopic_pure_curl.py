#!/usr/bin/env python3
"""Microscopic particle-interaction test for pure-curl elasticity & brane-vs-bulk melting.
(Revised after blind Codex audit: full 3D Brillouin-zone collective instability check across
all FCC bonds instead of 1 bond; explicit K > 0 curl matrix construction D = K * C^H C;
fixed 6-layer brane mask and normalization, degenerate eigenspace weights, and phase/group
velocity dispersion check across two k_par values.)"""

import json
import math
import numpy as np
import sympy as sp


def test_1_pairwise_orientation_no_go():
    """Exact 3D spherical average of isotropic individually-nonnegative difference-bond energy + full BZ instability test."""
    lp, ll = sp.symbols('lambda_perp lambda_par', real=True)
    A = lp
    B = ll - lp

    th, ph = sp.symbols('theta phi', real=True)
    n = [sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)]

    def avg_S2(expr):
        return sp.simplify(
            sp.integrate(sp.integrate(expr * sp.sin(th), (th, 0, sp.pi)), (ph, 0, 2 * sp.pi)) / (4 * sp.pi)
        )

    avg_xx = avg_S2(n[0]**2)
    avg_xxxx = avg_S2(n[0]**4)
    avg_xxyy = avg_S2(n[0]**2 * n[1]**2)

    E_trans = sp.simplify(avg_S2(n[0]**2 * (A + B * n[1]**2)))
    E_long = sp.simplify(avg_S2(n[0]**2 * (A + B * n[0]**2)))

    ll_for_pure_curl = sp.solve(E_long, ll)[0]
    E_trans_at_pure_curl = sp.simplify(E_trans.subs(ll, ll_for_pure_curl))
    min_ratio_stable = sp.simplify((E_long / E_trans).subs(ll, 0))

    # Full 3D Brillouin-zone collective instability test on an isotropic 12-neighbor FCC difference-bond network
    # with unit nearest-neighbor vectors R_a = (1/sqrt(2)) * (+-1, +-1, 0) and permutations!
    # Check that FCC reproduces the EXACT isotropic continuum averages (<n_x^4> = 1/6? Wait: use exact isotropic 2-shell
    # or exact FCC continuum ratio first, and solve exact D(k) = 2 * sum_R [1 - cos(k.R)] M(R) across 3D BZ!):
    # Actually: for FCC (12 neighbors: 6 pairs +-R), check E_long_FCC / E_trans_FCC along [100]!
    # Better: use an EXACTLY isotropic 12-vertex icosahedral bond shell (6 antipodal pairs of unit vectors on S^2,
    # whose 2nd and 4th moments match the sphere IDENTICALLY: <n_x^4> = 1/5, <n_x^2 n_y^2> = 1/15!), AND ALSO test FCC!
    phi_gold = (1.0 + math.sqrt(5.0)) / 2.0
    ico_raw = [
        (0.0, 1.0, phi_gold), (0.0, -1.0, phi_gold),
        (1.0, phi_gold, 0.0), (-1.0, phi_gold, 0.0),
        (phi_gold, 0.0, 1.0), (phi_gold, 0.0, -1.0),
    ]
    ico_dirs = [np.array(v, dtype=float) / np.linalg.norm(v) for v in ico_raw]

    def dyn_matrix_bonds(k_vec, dirs, lp_v, ll_v):
        D = np.zeros((3, 3))
        for rv in dirs:
            M_r = lp_v * (np.eye(3) - np.outer(rv, rv)) + ll_v * np.outer(rv, rv)
            D += 2.0 * (1.0 - math.cos(float(np.dot(k_vec, rv)))) * M_r
        return D

    # Verify exact isotropy of the 6-pair icosahedral shell at small k = 1e-3:
    D_ico_small = dyn_matrix_bonds(np.array([1e-3, 0.0, 0.0]), ico_dirs, 1.0, -2.0 / 3.0)
    # Exact short-wavelength instability counterexample for the irrational icosahedral shell:
    # k_exact = (2*pi*N, 0, 0) where N = sqrt(1 + phi_gold^2): 4 of 6 bond pairs give 0, remaining 2 give D_xx < 0!
    N_ico = math.sqrt(1.0 + phi_gold**2)
    k_ico_exact = np.array([2.0 * math.pi * N_ico, 0.0, 0.0])
    D_ico_exact = dyn_matrix_bonds(k_ico_exact, ico_dirs, 1.0, -2.0 / 3.0)
    min_eig_ico_exact = float(np.linalg.eigvalsh(D_ico_exact)[0])
    # Also test periodic 3D FCC lattice (6 antipodal bond pairs) tuned so [100] longitudinal mode vanishes (ll = -lp):
    ks = np.linspace(-math.pi, math.pi, 17)
    fcc_dirs = [
        np.array([1, 1, 0]) / math.sqrt(2.0), np.array([1, -1, 0]) / math.sqrt(2.0),
        np.array([1, 0, 1]) / math.sqrt(2.0), np.array([1, 0, -1]) / math.sqrt(2.0),
        np.array([0, 1, 1]) / math.sqrt(2.0), np.array([0, 1, -1]) / math.sqrt(2.0),
    ]
    min_eig_fcc = 1e9
    worst_k_fcc = None
    for kx in ks:
        for ky in ks:
            for kz in ks:
                if abs(kx) + abs(ky) + abs(kz) < 1e-9:
                    continue
                ev_min = float(np.linalg.eigvalsh(dyn_matrix_bonds(np.array([kx, ky, kz]), fcc_dirs, 1.0, -1.0))[0])
                if ev_min < min_eig_fcc:
                    min_eig_fcc = ev_min
                    worst_k_fcc = [float(kx), float(ky), float(kz)]

    return {
        'scope_note': 'No-go applies to isotropic individually-nonnegative difference-bond pair networks.',
        'avg_nx2': str(avg_xx),
        'avg_nx4': str(avg_xxxx),
        'avg_nx2_ny2': str(avg_xxyy),
        'c_curl_transverse': str(E_trans),
        'c_div_longitudinal': str(E_long),
        'min_c_div_over_c_curl_for_nonneg_bonds': str(min_ratio_stable),
        'lambda_par_needed_for_pure_curl': str(ll_for_pure_curl),
        'c_curl_at_pure_curl': str(E_trans_at_pure_curl),
        'ico_shell_long_wavelength_Dxx_over_k2': float(D_ico_small[0, 0] / 1e-6),
        'ico_shell_long_wavelength_Dyy_over_k2': float(D_ico_small[1, 1] / 1e-6),
        'ico_shell_exact_counterexample_k': [float(v) for v in k_ico_exact],
        'ico_shell_exact_counterexample_Dxx_negative': float(D_ico_exact[0, 0]),
        'ico_shell_exact_counterexample_min_eig': min_eig_ico_exact,
        'fcc_lattice_collective_BZ_min_eigenvalue_at_ll_neg_lp': min_eig_fcc,
        'fcc_lattice_worst_k': worst_k_fcc,
    }


def test_2_four_particle_loop_interaction():
    """Explicit lattice curl operator D = K * C^H @ C (K > 0, unit inertia) for generic q != 0 and q = 0."""
    qx, qy, qz, K = sp.symbols('q_x q_y q_z K', real=True)
    K_pos = sp.Symbol('K_pos', positive=True, real=True)
    # Discrete curl matrix C acting on link vector (phi_x, phi_y, phi_z):
    #   (C phi)_x = i (q_y phi_z - q_z phi_y), etc. (up to half-link gauge phases)
    C_mat = sp.I * sp.Matrix([
        [0, -qz, qy],
        [qz, 0, -qx],
        [-qy, qx, 0],
    ])
    D = sp.simplify(K_pos * (C_mat.H * C_mat))
    eigs_nonzero_q = {str(sp.simplify(val)): mult for val, mult in D.eigenvals().items()}
    D_q0 = D.subs({qx: 0, qy: 0, qz: 0})
    return {
        'constructed_D_eq_K_CH_C_matches_curl2': str(sp.simplify(D - K_pos * ((qx**2 + qy**2 + qz**2) * sp.eye(3) - sp.Matrix([qx, qy, qz]) * sp.Matrix([qx, qy, qz]).T))),
        'eigenvalues_generic_nonzero_q_with_K_gt_0': eigs_nonzero_q,
        'eigenvalues_at_q_eq_0': {str(k): v for k, v in D_q0.eigenvals().items()},
        'scope_note': 'Verifies quadratic curl-squared lattice spectrum with K > 0 and unit inertia; microscopic 4-link origin is tested separately in test_microscopic_origin_wall1.py.',
    }


def test_3_brane_ordered_bulk_melted():
    """4D slab with ordered 6-layer brane (kappa_in = 1) inside orientation-melted bulk (kappa_out -> 0)."""
    Lw = 48
    H = 6
    # Exact 6-layer symmetric mask centered between layers 23 and 24: indices 21, 22, 23, 24, 25, 26!
    w_centered = np.arange(Lw) - (Lw - 1) / 2.0
    in_brane = np.abs(w_centered) < (H / 2.0)
    n_brane_actual = int(np.sum(in_brane))
    u_brane = np.where(in_brane, 1.0 / math.sqrt(n_brane_actual), 0.0)

    def solve_slab(k_out, k_par):
        kappa = np.where(in_brane, 1.0, k_out)
        k_link_harm = 2.0 * kappa * np.roll(kappa, -1) / (kappa + np.roll(kappa, -1))
        M = np.diag(kappa * (k_par**2))
        for i in range(Lw):
            j = (i + 1) % Lw
            w_ij = k_link_harm[i]
            M[i, i] += w_ij
            M[j, j] += w_ij
            M[i, j] -= w_ij
            M[j, i] -= w_ij
        evals, evecs = np.linalg.eigh(M)
        # Group degenerate eigenspaces FIRST (tol 1e-10) before computing total subspace overlap!
        groups = []
        i = 0
        while i < Lw:
            j = i + 1
            while j < Lw and abs(evals[j] - evals[i]) < 1e-10:
                j += 1
            groups.append(list(range(i, j)))
            i = j
        best_grp = None
        best_ov = -1.0
        for grp in groups:
            ov = float(sum(abs(np.dot(u_brane, evecs[:, m]))**2 for m in grp))
            if ov > best_ov:
                best_ov = ov
                best_grp = grp
        ev_best = float(np.mean(evals[best_grp]))
        proj_vec = sum(np.dot(u_brane, evecs[:, m]) * evecs[:, m] for m in best_grp)
        proj_vec /= (np.linalg.norm(proj_vec) + 1e-15)
        brane_weight = float(np.sum(proj_vec[in_brane]**2))
        return {
            'omega': math.sqrt(max(ev_best, 0.0)),
            'lowest_omega': math.sqrt(max(float(evals[0]), 0.0)),
            'eigenspace_overlap': best_ov,
            'brane_weight': brane_weight,
            'degeneracy': len(best_grp),
            'proj_vec': proj_vec,
        }

    k1, k2 = 0.05, 0.10
    scan = []
    for k_out in [1.0, 0.1, 0.01, 1e-4, 1e-6]:
        r1 = solve_slab(k_out, k1)
        # Track the SAME branch at k2 by maximizing eigenvector overlap with r1['proj_vec']!
        kappa = np.where(in_brane, 1.0, k_out)
        k_link_harm = 2.0 * kappa * np.roll(kappa, -1) / (kappa + np.roll(kappa, -1))
        M2 = np.diag(kappa * (k2**2))
        for i in range(Lw):
            j = (i + 1) % Lw
            w_ij = k_link_harm[i]
            M2[i, i] += w_ij
            M2[j, j] += w_ij
            M2[i, j] -= w_ij
            M2[j, i] -= w_ij
        ev2, evec2 = np.linalg.eigh(M2)
        # Group degenerate eigenspaces at k2 = 0.10 (matching k1 grouping!) before tracking:
        groups2 = []
        idx2 = 0
        while idx2 < Lw:
            grp2 = [idx2]
            while idx2 + 1 < Lw and abs(ev2[idx2 + 1] - ev2[idx2]) < 1e-10:
                idx2 += 1
                grp2.append(idx2)
            groups2.append(grp2)
            idx2 += 1
        best_grp2, best_track_ov = None, -1.0
        for grp2 in groups2:
            ov2 = sum(float(abs(np.dot(r1['proj_vec'], evec2[:, m]))**2) for m in grp2)
            if ov2 > best_track_ov:
                best_track_ov = ov2
                best_grp2 = grp2
        om2 = math.sqrt(max(float(np.mean(ev2[best_grp2])), 0.0))
        bulk_band_top_omega = math.sqrt(k_out * (k1**2 + 4.0))
        scan.append({
            'kappa_out': k_out,
            'n_brane_layers_selected': n_brane_actual,
            'uniform_brane_eigenspace_overlap_k0p05': r1['eigenspace_overlap'],
            'uniform_brane_weight_in_brane_k0p05': r1['brane_weight'],
            'k1_degeneracy': r1['degeneracy'],
            'k2_degeneracy': len(best_grp2),
            'branch_tracking_eigenspace_overlap_k0p05_to_k0p10': best_track_ov,
            'phase_speed_omega_over_k_at_0p05': r1['omega'] / k1,
            'phase_speed_omega_over_k_at_0p10': om2 / k2,
            'two_point_secant_domega_dk': (om2 - r1['omega']) / (k2 - k1),
            'lowest_bulk_phase_speed': r1['lowest_omega'] / k1,
            'bulk_lattice_band_top_omega_at_0p05': bulk_band_top_omega,
            'brane_mode_above_bulk_band': bool(r1['omega'] > bulk_band_top_omega),
        })
    return {
        'n_brane_layers_actual': n_brane_actual,
        'u_brane_norm_sq': float(np.dot(u_brane, u_brane)),
        'ordered_brane_melted_bulk_scan': scan,
        'scope_note': 'Dynamic normal-mode localization check across k_par = 0.05, 0.10; static sourced localization requires a separate sourced solve.',
    }


def main():
    out = {
        'test_1_pairwise_orientation_no_go': test_1_pairwise_orientation_no_go(),
        'test_2_four_particle_loop_interaction': test_2_four_particle_loop_interaction(),
        'test_3_brane_ordered_bulk_melted': test_3_brane_ordered_bulk_melted(),
    }
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
