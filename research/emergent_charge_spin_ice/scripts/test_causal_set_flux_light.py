#!/usr/bin/env python3
"""Test putting the closed-loop flux/light rule directly onto a Lorentz-invariant
2+1D causal spacetime event network (Revised after blind Codex audit):
  1. Boost-invariant enumeration of ALL exact 4-element causal intervals ((C_int @ C_int)[u, z] == 2
     with mutually incomparable intermediate pair) across 10 independent sprinkles — ZERO time-order
     pair bias!
  2. Proper-size & endpoint-rapidity binning (matched proper size tau, multiple sprinkles -> rich
     counts in every bin, no 1-observation medians!), reporting BOTH relative and field-amplitude-
     normalized errors plus unconditional maximum phase span.
  3. Exact positive-weight Lorentzian sign obstruction (SymPy).
"""

import json
import math
import numpy as np
import sympy as sp


def test_1_and_2_causal_diamonds_2p1d():
    """Run 10 independent 2+1D Minkowski sprinkles; extract ALL exact 4-element intervals."""
    rng = np.random.default_rng(20261208)

    # Part 1a: Valency growth across 8 independent draws per box size L
    rho_2p1 = 15.0
    valency_2p1 = []
    for L in [1.5, 2.2, 3.0]:
        link_counts, max_jumps = [], []
        for _ in range(8):
            n_cyl = int(rng.poisson(rho_2p1 * 4.0 * L**3))
            t = rng.uniform(0.0, L, size=n_cyl)
            x = rng.uniform(-L, L, size=n_cyl)
            y = rng.uniform(-L, L, size=n_cyl)
            in_cone = t > np.sqrt(x**2 + y**2)
            pts = np.column_stack([t[in_cone], x[in_cone], y[in_cone]])
            pts = pts[np.argsort(pts[:, 0])]
            n_cone = len(pts)
            direct_idx = []
            for i in range(n_cone):
                if i == 0:
                    direct_idx.append(i)
                    continue
                dt = pts[i, 0] - pts[:i, 0]
                dx = pts[i, 1] - pts[:i, 1]
                dy = pts[i, 2] - pts[:i, 2]
                if not np.any((dt > 0.0) & (dt**2 > dx**2 + dy**2)):
                    direct_idx.append(i)
            dpts = pts[direct_idx]
            link_counts.append(len(direct_idx))
            max_jumps.append(float(np.max(np.sqrt(dpts[:, 1]**2 + dpts[:, 2]**2))) if len(dpts) > 0 else 0.0)
        valency_2p1.append({
            'L': L,
            'n_sprinkles': 8,
            'mean_direct_links_from_origin': float(np.mean(link_counts)),
            'std_direct_links': float(np.std(link_counts, ddof=1)),
            'mean_farthest_direct_link_r': float(np.mean(max_jumps)),
        })

    # Part 1b & 2: 10 independent sprinkles of N = 220 events; enumerate ALL exact 4-element causal intervals!
    n_sprinkles = 10
    n_ev = 220
    omega_wave = 3.0

    def line_integral_A(p1, p2):
        s1 = omega_wave * (p1[0] + p1[1])
        s2 = omega_wave * (p2[0] + p2[1])
        ds = s2 - s1
        dy_seg = p2[2] - p1[2]
        if abs(ds) < 1e-10:
            return math.cos(0.5 * (s1 + s2)) * dy_seg
        return (math.sin(s2) - math.sin(s1)) / ds * dy_seg

    total_4el_intervals = 0
    max_gauge_res = 0.0
    timelike_count = 0
    nonzero_mag_count = 0
    uncond_max_phase_span = 0.0

    # Binning by endpoint rapidity eta = atanh(r / dt) at MATCHED proper time tau in [0.25, 0.90]!
    # Compact-rapidity (eta < 0.6) vs boosted/stretched-rapidity (eta > 1.2), across all 10 sprinkles:
    compact_rel, stretched_rel = [], []
    compact_norm, stretched_norm = [], []
    # Also track phase-span bins directly without dropping small local flux (using amplitude-normalized error |C_disc-C_local| / (omega * |S|)):
    low_phase_norm, high_phase_norm = [], []

    for _ in range(n_sprinkles):
        t = rng.uniform(0.0, 3.0, size=n_ev)
        x = rng.uniform(-2.5, 2.5, size=n_ev)
        y = rng.uniform(-2.5, 2.5, size=n_ev)
        ev = np.column_stack([t, x, y])
        ev = ev[np.argsort(ev[:, 0])]

        dt = ev[None, :, 0] - ev[:, None, 0]
        dx = ev[None, :, 1] - ev[:, None, 1]
        dy = ev[None, :, 2] - ev[:, None, 2]
        C = (dt > 0.0) & (dt**2 > dx**2 + dy**2)
        C_int = C.astype(np.int32)
        n_inter_mat = C_int @ C_int  # number of elements strictly between u and z!

        # Exact 4-element causal intervals: u < z with n_inter == 2 AND the 2 middle events mutually incomparable!
        us, zs = np.where(C & (n_inter_mat == 2))
        chi = rng.normal(0.0, 1.0, size=n_ev)

        for u, z in zip(us, zs):
            mids = np.where(C[u] & C[:, z])[0]
            if len(mids) != 2:
                continue
            w1, w2 = int(mids[0]), int(mids[1])
            # Require mutually incomparable middle pair (so exact 4-link diamond, NOT a 4-chain!):
            if C[w1, w2] or C[w2, w1]:
                continue
            total_4el_intervals += 1
            g_loop = (chi[w1] - chi[u]) + (chi[z] - chi[w1]) - (chi[w2] - chi[u]) - (chi[z] - chi[w2])
            max_gauge_res = max(max_gauge_res, abs(g_loop))

            pu, pw1, pw2, pz = ev[u], ev[w1], ev[w2], ev[z]
            d1 = pw1 - pw2
            d2 = pz - pu
            S_tx = 0.5 * (d1[0] * d2[1] - d1[1] * d2[0])
            S_ty = 0.5 * (d1[0] * d2[2] - d1[2] * d2[0])
            S_xy = 0.5 * (d1[1] * d2[2] - d1[2] * d2[1])
            sig_inv = S_xy**2 - S_tx**2 - S_ty**2
            if sig_inv < 0:
                timelike_count += 1
            if abs(S_xy) > 1e-10:
                nonzero_mag_count += 1

            C_disc = (
                line_integral_A(pu, pw1) + line_integral_A(pw1, pz)
                - line_integral_A(pu, pw2) - line_integral_A(pw2, pz)
            )
            pmid = 0.25 * (pu + pw1 + pw2 + pz)
            F_ty = -omega_wave * math.sin(omega_wave * (pmid[0] + pmid[1]))
            F_xy = -omega_wave * math.sin(omega_wave * (pmid[0] + pmid[1]))
            C_local = F_ty * S_ty + F_xy * S_xy

            phases = [omega_wave * (p[0] + p[1]) for p in (pu, pw1, pw2, pz)]
            phase_span = max(phases) - min(phases)
            uncond_max_phase_span = max(uncond_max_phase_span, phase_span)

            dt_uz = pz[0] - pu[0]
            dr_uz = float(np.linalg.norm(pz[1:] - pu[1:]))
            tau_uz = math.sqrt(max(0.0, dt_uz**2 - dr_uz**2))
            beta_uz = min(dr_uz / dt_uz, 0.9999999)
            eta_uz = math.atanh(beta_uz)

            # Amplitude-normalized error (no C_local > 0.05 cutoff bias!):
            scale_flux = omega_wave * math.sqrt(S_ty**2 + S_xy**2) + 1e-15
            norm_err = abs(C_disc - C_local) / scale_flux

            if phase_span < 1.0:
                low_phase_norm.append(norm_err)
            elif phase_span > 3.0:
                high_phase_norm.append(norm_err)

            # Matched proper-time bin tau in [0.25, 0.90]: compare low-rapidity (compact) vs high-rapidity (stretched)!
            if 0.25 <= tau_uz <= 0.90:
                if eta_uz < 0.6:
                    compact_norm.append(norm_err)
                    if abs(C_local) > 0.05:
                        compact_rel.append(abs(C_disc - C_local) / abs(C_local))
                elif eta_uz > 1.2:
                    stretched_norm.append(norm_err)
                    if abs(C_local) > 0.05:
                        stretched_rel.append(abs(C_disc - C_local) / abs(C_local))

    return {
        'valency_growth_2p1D_8_sprinkles_each': valency_2p1,
        'n_sprinkles_diamond_census': n_sprinkles,
        'exact_4element_incomparable_intervals_total': total_4el_intervals,
        'max_gauge_invariance_residual': max_gauge_res,
        'fraction_timelike_signature': timelike_count / max(1, total_4el_intervals),
        'fraction_nonzero_magnetic_area': nonzero_mag_count / max(1, total_4el_intervals),
        'unconditional_max_phase_span_rad': uncond_max_phase_span,
        'matched_tau_0p25_0p90_low_rapidity_eta_lt_0p6': {
            'count': len(compact_norm),
            'median_amplitude_normalized_err': float(np.median(compact_norm)) if compact_norm else None,
            'count_rel_cut': len(compact_rel),
            'median_rel_err': float(np.median(compact_rel)) if compact_rel else None,
        },
        'matched_tau_0p25_0p90_high_rapidity_eta_gt_1p2': {
            'count': len(stretched_norm),
            'median_amplitude_normalized_err': float(np.median(stretched_norm)) if stretched_norm else None,
            'count_rel_cut': len(stretched_rel),
            'median_rel_err': float(np.median(stretched_rel)) if stretched_rel else None,
        },
        'phase_span_bins_amplitude_normalized': {
            'low_span_lt_1rad_count': len(low_phase_norm),
            'low_span_median_norm_err': float(np.median(low_phase_norm)) if low_phase_norm else None,
            'high_span_gt_3rad_count': len(high_phase_norm),
            'high_span_median_norm_err': float(np.median(high_phase_norm)) if high_phase_norm else None,
        },
    }


def test_3_positive_weight_lorentzian_sign_theorem():
    """Exact SymPy proof that positive-weighted sums of squared linear fluxes are positive semidefinite
    (cannot yield indefinite Lorentzian E^2 - B^2), illustrated on a uniformly weighted boost orbit."""
    eta, eta_max, E_y, B_z, a0 = sp.symbols('eta eta_max E_y B_z a0', positive=True, real=True)
    Phi_eta = a0 * (E_y * sp.cosh(eta) + B_z * sp.sinh(eta))
    I_pos = sp.simplify(sp.integrate(Phi_eta**2, (eta, -eta_max, eta_max)))
    coeff_Ey2 = sp.simplify(I_pos.subs({E_y: 1, B_z: 0}) / a0**2)
    coeff_Bz2 = sp.simplify(I_pos.subs({E_y: 0, B_z: 1}) / a0**2)
    return {
        'integrated_positive_squared_flux': str(I_pos),
        'E_y_squared_coeff': str(coeff_Ey2),
        'B_z_squared_coeff': str(coeff_Bz2),
        'at_eta_max_3_E2_coeff': float(coeff_Ey2.subs(eta_max, 3.0)),
        'at_eta_max_3_B2_coeff': float(coeff_Bz2.subs(eta_max, 3.0)),
        'obstruction_verdict': 'Any real sum of positive multiples of squared linear fluxes is positive semidefinite (cannot produce indefinite E^2 - B^2); uniform boost-orbit integration also diverges as sinh(2*eta_max)/2.',
    }


def main():
    out = {
        'test_1_and_2_causal_diamonds_2p1d': test_1_and_2_causal_diamonds_2p1d(),
        'test_3_positive_weight_lorentzian_sign_theorem': test_3_positive_weight_lorentzian_sign_theorem(),
    }
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
