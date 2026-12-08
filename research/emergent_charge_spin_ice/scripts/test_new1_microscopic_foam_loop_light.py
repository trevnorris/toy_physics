#!/usr/bin/env python3
"""New Hypothesis Test N1 (repaired after Codex Round 2 audit):
Does the microscopic 1-link-flip + 2-link-crowding rule actually produce extended 2-polarization
light on the disordered 3D Voronoi foam (mean perimeter = 5.22 links, p = 3..11), or do short
triangles dominate and shatter the light shell?

Crosses BOTH observables and BOTH ring-stiffness derivations on the exact same 300-seed
circumcentric Voronoi foam from Script 8:
  1. Ring-flip stiffness derivations for every observed perimeter p = 3..11:
       (A) Exact leading p-th order RS perturbation amplitude g_p^{lead} = c_p * t^p / U^{p-1}
           (via subset-DP, verified against closed form c_p = 2^{1-p} * C(2p-2, p-1)).
       (B) EXACT isolated-ring doublet half-splitting g_p^{exact}(t/U) = (E_1 - E_0) / 2 from
           exact diagonalization of the 2^p-state broken-corner ring Hamiltonian (cross-checked
           at p = 3 against Delta_3/U = 2x + sqrt(1-2x+4x^2) - sqrt(1+2x+4x^2)), PLUS the
           doublet isolation ratio (E_2 - E_0) / (E_1 - E_0).
  2. Electric stiffness choices:
       (I)  DEC geometric w1 = ell_vor / A_del,
       (II) Uniform microscopic w1 = 1.
  3. Plane-wave observables (both reported on every run):
       - Physical area-weighted electric flux probe: v_e = sqrt(w1_e) * A_del * (E . dir_e)
         (matches Script 8 identically when w1 = ell_vor / A_del, and becomes A_del * (E . dir_e)
         when w1 = 1).
       - Direction-only proxy: E . dir_e (retained explicitly under its own label for comparison).
  4. Executed coupling scan: t/U in {0.02, 0.10, 0.20, 0.35, 0.50}, plus full eigenpair residual
     checks, harmonic zero-mode verification, penalty-invariance test at t/U = 0.02, and dominant-
     edge sliver inspection of Control 2.
"""

import json
import math
import sys
import mpmath as mp
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh

sys.path.insert(0, '/var/projects/toy_physics/_scratch/charge_w_tilt')
from test_random_network_ice import generate_amorphous_fluid_points, build_periodic_delaunay_voronoi


def exact_loop_flip_amplitude_coeff(p):
    """Exact dimensionless coefficient c_p in g_p = c_p * t^p / U^(p-1) for a p-link cyclic plaquette
    with vertex crowding penalty +U per broken corner (bit_i != bit_{(i+1)%p}), via exact 2^p bitmask DP."""
    full = (1 << p) - 1
    dp = np.zeros(1 << p, dtype=np.float64)
    dp[0] = 1.0
    for mask in range(1, full):
        s = 0.0
        m = mask
        while m:
            lsb = m & -m
            s += dp[mask ^ lsb]
            m ^= lsb
        rot = ((mask << 1) & full) | (mask >> (p - 1))
        broken = int((mask ^ rot).bit_count())
        dp[mask] = s / float(broken)
    total = 0.0
    for i in range(p):
        total += dp[full ^ (1 << i)]
    return float(total)


def exact_isolated_ring_doublet(p, x_tu):
    """Exact diagonalization of the 2^p-state broken-corner ring Hamiltonian H/U = sum_i broken_i - x * sum_i sigma_i^x
    using global spin-flip parity reduction (X = prod sigma_i^x = +-1, half-dimension 2^(p-1) <= 1024 for p <= 11).
    Returns exact doublet splitting Delta = E_1 - E_0, half-splitting g_exact = Delta/2, and isolation ratio (E_2-E_0)/(E_1-E_0)."""
    full = (1 << p) - 1
    half = 1 << (p - 1)  # canonical reps with MSB = 0

    states = np.arange(half, dtype=np.int64)
    # Broken corners in each canonical state s:
    rot = ((states << 1) & full) | (states >> (p - 1))
    xor_bits = states ^ rot
    diag = np.array([int(int(v).bit_count()) for v in xor_bits], dtype=np.float64)

    rows = [states]
    cols = [states]
    vals_even = [diag]
    vals_odd = [diag]

    for bit in range(p):
        flipped = states ^ (1 << bit)
        same_msb = flipped < half
        # Stay in canonical half: coupling = -x in both parity sectors
        s_same = states[same_msb]
        f_same = flipped[same_msb]
        if len(s_same) > 0:
            rows.append(s_same)
            cols.append(f_same)
            v = np.full(len(s_same), -x_tu, dtype=np.float64)
            vals_even.append(v)
            vals_odd.append(v)
        # Crossed MSB = 1: map to full ^ flipped with coupling -sigma * x
        s_cross = states[~same_msb]
        f_cross = full ^ flipped[~same_msb]
        if len(s_cross) > 0:
            rows.append(s_cross)
            cols.append(f_cross)
            vals_even.append(np.full(len(s_cross), -x_tu, dtype=np.float64))
            vals_odd.append(np.full(len(s_cross), +x_tu, dtype=np.float64))

    r_all = np.concatenate(rows)
    c_all = np.concatenate(cols)
    H_even = sparse.coo_matrix((np.concatenate(vals_even), (r_all, c_all)), shape=(half, half)).tocsc()
    H_odd = sparse.coo_matrix((np.concatenate(vals_odd), (r_all, c_all)), shape=(half, half)).tocsc()

    if half <= 256:
        ev_e = np.linalg.eigvalsh(H_even.toarray())
        ev_o = np.linalg.eigvalsh(H_odd.toarray())
    else:
        ev_e = np.sort(np.real(eigsh(H_even, k=3, which='SA', return_eigenvectors=False, tol=1e-13)))
        ev_o = np.sort(np.real(eigsh(H_odd, k=3, which='SA', return_eigenvectors=False, tol=1e-13)))

    E0 = float(ev_e[0])
    E1 = float(ev_o[0])
    E2 = float(min(ev_e[1], ev_o[1]))
    delta = E1 - E0

    # Guard against float64 cancellation when doublet splitting Delta < 1e-11 (e.g., t/U = 0.02, p >= 8):
    # use 45-digit mpmath in the exact D_p (rotation + reflection) x Z_2 (spin-flip) symmetric sector (dim <= 63)!
    if delta < 1e-11:
        mp.mp.dps = 45
        def rot_l(s, k):
            return ((s << k) & full) | (s >> (p - k))
        def rev_bits(s):
            r = 0
            for i in range(p):
                if (s >> i) & 1:
                    r |= (1 << (p - 1 - i))
            return r
        def canon(s):
            best = s
            for k in range(p):
                v = rot_l(s, k)
                if v < best:
                    best = v
                vr = rev_bits(v)
                if vr < best:
                    best = vr
            return best
        orbits = {}
        for s in range(1 << p):
            orbits.setdefault(canon(s), []).append(s)
        even_basis, odd_basis = [], []
        seen = set()
        for c in sorted(orbits.keys()):
            if c in seen:
                continue
            cf = canon(full ^ c)
            seen.add(c)
            seen.add(cf)
            if cf == c:
                even_basis.append((c, None))
            else:
                even_basis.append((c, cf))
                odd_basis.append((c, cf))

        def build_H_mp(basis, sigma):
            n = len(basis)
            idx_map = {}
            orb_sz = []
            for idx, (c1, c2) in enumerate(basis):
                if c2 is None:
                    orb_sz.append(len(orbits[c1]))
                    for s in orbits[c1]:
                        idx_map[s] = (idx, 1)
                else:
                    orb_sz.append(2 * len(orbits[c1]))
                    for s in orbits[c1]:
                        idx_map[s] = (idx, 1)
                    for s in orbits[c2]:
                        idx_map[s] = (idx, sigma)
            H = mp.matrix(n, n)
            xm = mp.mpf(str(x_tu))
            for idx, (c1, c2) in enumerate(basis):
                rot1 = ((c1 << 1) & full) | (c1 >> (p - 1))
                H[idx, idx] = mp.mpf(int((c1 ^ rot1).bit_count()))
                reps = orbits[c1] if c2 is None else (orbits[c1] + orbits[c2])
                si = mp.sqrt(orb_sz[idx])
                for s in reps:
                    _, sgi = idx_map[s]
                    for bit in range(p):
                        sf = s ^ (1 << bit)
                        if sf in idx_map:
                            jdx, sgj = idx_map[sf]
                            H[jdx, idx] += (-xm * sgi * sgj) / (si * mp.sqrt(orb_sz[jdx]))
            return H

        ev_e_mp, _ = mp.eigh(build_H_mp(even_basis, +1))
        ev_o_mp, _ = mp.eigh(build_H_mp(odd_basis, -1))
        delta = float(ev_o_mp[0] - ev_e_mp[0])
        E0 = float(ev_e_mp[0])
        E1 = float(ev_o_mp[0])

    iso_ratio = (E2 - E0) / max(delta, 1e-300)
    return {
        'E0_over_U': E0,
        'E1_over_U': E1,
        'E2_over_U': E2,
        'Delta_exact_over_U': delta,
        'g_exact_over_U': 0.5 * delta,
        'doublet_isolation_ratio_E2mE0_over_E1mE0': iso_ratio,
    }


def build_pw_probes(mesh, w1, L=1.0):
    """Build BOTH:
      (1) Q_pw_flux: exact area-weighted electric flux probe v_e = sqrt(w1_e) * A_del * (E . dir_e)
      (2) Q_pw_dir:  direction-only proxy E . dir_e (kept explicitly under its own label)."""
    edge_mid = mesh['vor_edge_mid']
    dirs = mesh['vor_edge_dirs']
    A_del = mesh['del_tri_area']
    flux_wt = np.sqrt(w1) * A_del
    two_pi = 2.0 * math.pi / L

    cols_flux = []
    cols_dir = []
    for axis in range(3):
        kvec = np.zeros(3)
        kvec[axis] = two_pi
        pol_axes = [a for a in range(3) if a != axis]
        phase = edge_mid @ kvec
        for pa in pol_axes:
            e_dot_p = dirs[:, pa]
            for trig in (np.cos(phase), np.sin(phase)):
                cf = flux_wt * e_dot_p * trig
                cols_flux.append(cf / np.linalg.norm(cf))
                cd = e_dot_p * trig
                cols_dir.append(cd / np.linalg.norm(cd))
    Q_flux, _ = np.linalg.qr(np.column_stack(cols_flux))
    Q_dir, _ = np.linalg.qr(np.column_stack(cols_dir))
    return Q_flux, Q_dir


def analyze_spectrum(d0, d1, w1, w2, Q_flux, Q_dir, U_mult=100.0, U_floor=1e4, k_eigs=45,
                     inspect_slivers=False, mesh=None):
    """Solve low-lying curl-squared spectrum on ker(d0^T M_1^{-1/2}) with full eigenpair residuals,
    harmonic zero-mode verification, and BOTH physical flux and direction-proxy plane-wave overlaps."""
    nE = len(w1)
    med_w2 = float(np.median(w2[w2 > 0]))
    w2_scaled = w2 / med_w2

    s1_half = sparse.diags(np.sqrt(w1))
    s1_invhalf = sparse.diags(1.0 / np.sqrt(w1))
    M2 = sparse.diags(w2_scaled)

    L_curl = (s1_half @ d1.T @ M2 @ d1 @ s1_half).tocsc()
    max_diag = float(np.max(L_curl.diagonal()))
    U_eff = max(U_floor, U_mult * max_diag)
    L_crowd = (U_eff * (s1_invhalf @ d0 @ d0.T @ s1_invhalf)).tocsc()
    H_eff = (L_curl + L_crowd).tocsc()

    raw_ev, raw_vec = eigsh(H_eff, k=k_eigs, sigma=-1e-5, which='LM', tol=1e-12)
    order = np.argsort(np.real(raw_ev))
    evals = np.real(raw_ev[order])
    evecs = np.real(raw_vec[:, order])

    # Explicitly verify the 3 harmonic zero modes before slicing!
    ref_scale = max(float(evals[15]), 1e-15)
    n_near_zero = int(np.sum(evals < 1e-6 * ref_scale))
    harm_ev = [float(x) for x in evals[:3]]
    harm_max_abs = max(abs(x) for x in harm_ev)

    nonharm_ev = evals[3:]
    nonharm_vec = evecs[:, 3:]
    shell1_ev = nonharm_ev[:12]
    shell1_vec = nonharm_vec[:, :12]
    next_ev = float(nonharm_ev[12])

    # Explicit eigenpair residuals on the 12 shell-1 modes (relative to eigenvalue AND relative to mode spacings):
    res_abs = []
    res_rel = []
    for m in range(12):
        v = shell1_vec[:, m]
        lam = float(shell1_ev[m])
        r = float(np.linalg.norm(H_eff @ v - lam * v))
        res_abs.append(r)
        res_rel.append(r / max(abs(lam), 1e-15))
    spacings = np.diff(shell1_ev)
    med_spacing = float(np.median(spacings)) if len(spacings) > 0 else 1.0
    max_res_over_med_spacing = max(res_abs) / max(med_spacing, 1e-30)

    # Physical flux probe overlap AND direction-only proxy overlap:
    proj_flux = Q_flux.T @ shell1_vec
    ov_flux = np.sum(proj_flux**2, axis=0)
    proj_flux_36 = Q_flux.T @ nonharm_vec[:, :36]

    proj_dir = Q_dir.T @ shell1_vec
    ov_dir = np.sum(proj_dir**2, axis=0)

    iprs = [float(nE * np.sum(shell1_vec[:, m]**4)) for m in range(12)]
    rel_sq_freq_gap_12_13 = (next_ev - float(shell1_ev[-1])) / max(float(shell1_ev[-1]), 1e-30)
    pos_ev = np.maximum(shell1_ev, 0.0)
    c_vals = np.sqrt(pos_ev)
    c_spread = float(np.std(c_vals) / max(float(np.mean(c_vals)), 1e-30))
    max_div = max(float(np.linalg.norm(d0.T @ ((1.0 / np.sqrt(w1)) * shell1_vec[:, m]))) for m in range(12))

    res = {
        'med_w2_scale_removed': med_w2,
        'U_eff_penalty': U_eff,
        'harmonic_evals_3': harm_ev,
        'harmonic_max_abs': harm_max_abs,
        'first_nonharmonic_eval_scaled': float(shell1_ev[0]),
        'n_near_zero_modes_expected_3': n_near_zero,
        'w2_max_over_min_ratio': float(np.max(w2) / np.min(w2)),
        'max_eigenpair_rel_residual': max(res_rel),
        'max_eigenpair_abs_residual': max(res_abs),
        'max_residual_over_median_shell1_spacing': max_res_over_med_spacing,
        'rel_sq_freq_gap_after_mode_12': rel_sq_freq_gap_12_13,
        'speed_c_rel_spread_across_12_modes': c_spread,
        'physical_flux_PW_overlap_min_mean_max': [float(np.min(ov_flux)), float(np.mean(ov_flux)), float(np.max(ov_flux))],
        'physical_flux_12D_captured_in_lowest_12': float(np.sum(proj_flux**2) / 12.0),
        'physical_flux_12D_captured_in_lowest_36': float(np.sum(proj_flux_36**2) / 12.0),
        'dir_proxy_PW_overlap_min_mean_max': [float(np.min(ov_dir)), float(np.mean(ov_dir)), float(np.max(ov_dir))],
        'IPR_localization_median_max': [float(np.median(iprs)), float(np.max(iprs))],
        'max_2in2out_div_violation': max_div,
    }

    if inspect_slivers and mesh is not None:
        sliver_report = []
        ell_vor = mesh['vor_edge_len']
        A_del = mesh['del_tri_area']
        A_vor = mesh['vor_face_area']
        perims = mesh['loop_sizes']
        med_ell_vor = float(np.median(ell_vor))
        med_w1 = float(np.median(w1))
        for m in range(3):
            v = shell1_vec[:, m]
            wt = v**2
            top_e = np.argsort(wt)[::-1][:5]
            curl_vec = d1 @ (np.sqrt(w1) * v)
            face_E = w2_scaled * (curl_vec**2)
            top_f = np.argsort(face_E)[::-1][:5]
            sliver_report.append({
                'mode_index_in_shell1': m,
                'eval_scaled': float(shell1_ev[m]),
                'IPR': float(iprs[m]),
                'top_5_edges_weight_sum': float(np.sum(wt[top_e])),
                'top_5_edges': [
                    {
                        'edge_id': int(e),
                        'weight_v2': float(wt[e]),
                        'ell_vor': float(ell_vor[e]),
                        'ell_vor_over_median': float(ell_vor[e] / med_ell_vor),
                        'A_del': float(A_del[e]),
                        'w1': float(w1[e]),
                        'w1_over_median': float(w1[e] / med_w1),
                    }
                    for e in top_e
                ],
                'top_5_faces_curl_energy': [
                    {
                        'face_id': int(f),
                        'curl_energy': float(face_E[f]),
                        'perimeter': int(perims[f]),
                        'A_vor': float(A_vor[f]),
                    }
                    for f in top_f
                ],
            })
        res['sliver_mode_inspection_lowest_3'] = sliver_report

    return res


def main():
    L = 1.0
    pts = generate_amorphous_fluid_points(n_pts=300, L=L, seed=20261208, relax_steps=4)
    mesh = build_periodic_delaunay_voronoi(pts, L=L)
    d0, d1 = mesh['d0'], mesh['d1']
    w1_dec = mesh['vor_edge_len'] / mesh['del_tri_area']
    w1_unif = np.ones_like(w1_dec)
    w2_dec = mesh['del_edge_len'] / mesh['vor_face_area']
    perims = mesh['loop_sizes'].astype(int)

    unique_p, counts_p = np.unique(perims, return_counts=True)
    p_hist = {int(p): int(c) for p, c in zip(unique_p, counts_p)}
    mean_p = float(np.mean(perims))

    # Exact leading-order coefficients c_p and closed-form verification c_p = 2^(1-p) * C(2p-2, p-1):
    c_p_table = {}
    c_p_closed_err = 0.0
    for p in unique_p:
        p_int = int(p)
        cp = exact_loop_flip_amplitude_coeff(p_int)
        cp_closed = (2.0 ** (1 - p_int)) * math.comb(2 * p_int - 2, p_int - 1)
        c_p_table[p_int] = cp
        c_p_closed_err = max(c_p_closed_err, abs(cp - cp_closed))

    Q_flux_dec, Q_dir_dec = build_pw_probes(mesh, w1_dec, L=L)
    Q_flux_unif, Q_dir_unif = build_pw_probes(mesh, w1_unif, L=L)

    controls = {
        'control_1_DEC_w1_and_DEC_w2': analyze_spectrum(d0, d1, w1_dec, w2_dec, Q_flux_dec, Q_dir_dec),
        'control_2_DEC_w1_and_uniform_w2_sliver_inspection': analyze_spectrum(
            d0, d1, w1_dec, np.ones_like(w2_dec), Q_flux_dec, Q_dir_dec, inspect_slivers=True, mesh=mesh
        ),
        'control_3_uniform_w1_and_uniform_w2': analyze_spectrum(
            d0, d1, w1_unif, np.ones_like(w2_dec), Q_flux_unif, Q_dir_unif
        ),
    }

    tu_values = [0.02, 0.10, 0.20, 0.35, 0.50]
    exact_ring_tables = []
    p3_analytic_max_err = 0.0
    matrix_2x2_scan = []

    for tu in tu_values:
        # Compute exact isolated-ring doublet half-splittings for every observed perimeter p = 3..11:
        ring_rows = {}
        g_lead_by_p = {}
        g_exact_by_p = {}
        for p in unique_p:
            p_int = int(p)
            g_lead = c_p_table[p_int] * (tu ** p_int)
            ex = exact_isolated_ring_doublet(p_int, tu)
            g_ex = ex['g_exact_over_U']
            g_lead_by_p[p_int] = g_lead
            g_exact_by_p[p_int] = g_ex
            rel_err = (g_lead - g_ex) / max(g_ex, 1e-30)
            ring_rows[p_int] = {
                'g_leading_over_U': g_lead,
                'g_exact_over_U': g_ex,
                'leading_rel_error_vs_exact': rel_err,
                'doublet_isolation_ratio': ex['doublet_isolation_ratio_E2mE0_over_E1mE0'],
            }
            if p_int == 3:
                delta3_analytic = 2.0 * tu + math.sqrt(1.0 - 2.0 * tu + 4.0 * tu**2) - math.sqrt(1.0 + 2.0 * tu + 4.0 * tu**2)
                p3_analytic_max_err = max(p3_analytic_max_err, abs(ex['Delta_exact_over_U'] - delta3_analytic))

        exact_ring_tables.append({
            't_over_U': tu,
            'g_p3_over_g_p11_leading': g_lead_by_p[int(unique_p[0])] / g_lead_by_p[int(unique_p[-1])],
            'g_p3_over_g_p11_exact': g_exact_by_p[int(unique_p[0])] / g_exact_by_p[int(unique_p[-1])],
            'by_perimeter': ring_rows,
        })

        w2_lead = np.array([2.0 * g_lead_by_p[int(p)] for p in perims], dtype=np.float64)
        w2_exact = np.array([2.0 * g_exact_by_p[int(p)] for p in perims], dtype=np.float64)

        entry = {
            't_over_U': tu,
            'leading_w2__DEC_w1': analyze_spectrum(d0, d1, w1_dec, w2_lead, Q_flux_dec, Q_dir_dec),
            'exact_ring_w2__DEC_w1': analyze_spectrum(d0, d1, w1_dec, w2_exact, Q_flux_dec, Q_dir_dec),
            'leading_w2__uniform_w1': analyze_spectrum(d0, d1, w1_unif, w2_lead, Q_flux_unif, Q_dir_unif),
            'exact_ring_w2__uniform_w1': analyze_spectrum(d0, d1, w1_unif, w2_exact, Q_flux_unif, Q_dir_unif),
        }
        # Penalty-invariance cross-check at stiffest coupling t/U = 0.02:
        if tu == 0.02:
            alt = analyze_spectrum(d0, d1, w1_unif, w2_exact, Q_flux_unif, Q_dir_unif, U_mult=1000.0)
            base = entry['exact_ring_w2__uniform_w1']
            entry['penalty_10x_sensitivity_check_at_0p02'] = {
                'U_eff_base': base['U_eff_penalty'],
                'U_eff_10x': alt['U_eff_penalty'],
                'first_nonharm_eval_rel_diff': abs(alt['first_nonharmonic_eval_scaled'] - base['first_nonharmonic_eval_scaled'])
                    / max(abs(base['first_nonharmonic_eval_scaled']), 1e-30),
                'flux_PW_mean_diff': abs(alt['physical_flux_PW_overlap_min_mean_max'][1] - base['physical_flux_PW_overlap_min_mean_max'][1]),
                'IPR_median_rel_diff': abs(alt['IPR_localization_median_max'][0] - base['IPR_localization_median_max'][0])
                    / max(base['IPR_localization_median_max'][0], 1e-30),
            }
        matrix_2x2_scan.append(entry)

    out = {
        'mesh_face_perimeter_histogram': p_hist,
        'mean_face_perimeter': mean_p,
        'exact_RS_perturbation_coeff_c_p': c_p_table,
        'c_p_closed_form_max_abs_err': c_p_closed_err,
        'p3_exact_doublet_analytic_max_abs_err': p3_analytic_max_err,
        'isolated_ring_exact_vs_leading_tables': exact_ring_tables,
        'controls': controls,
        'matrix_2x2_scan': matrix_2x2_scan,
    }
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
