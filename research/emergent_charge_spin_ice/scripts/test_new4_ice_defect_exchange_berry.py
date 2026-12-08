#!/usr/bin/env python3
"""New Hypothesis Test N4 (final all-6-link S_4-symmetric K_4 experiment, after Codex Round 2 audit):
Can ONE purely real, time-reversal-invariant, all-6-link local hopping + 4-triangle ring-flip
Hamiltonian on the 64-state tetrahedral spin-ice cluster K_4 (4 fixed incoming external arrows =>
sum_v q_v = +4 identically, 24 minimum-crowding two-defect 3-in/1-out ice states) simultaneously deliver:
  1. Exact S_4 vertex-permutation symmetry up to a local diagonal sign gauge across ALL 24 permutations,
  2. Fermionic (-1) two-defect exchange through ALL FOUR vertices (junctions v = 0, 1, 2, 3),
  3. Zero spurious magnetic flux (+1) on ALL FOUR NON-RETRACING spectator triangles (both forward and reverse),
  4. Topological stability (-1) under a genuinely displaced exchange path in R^4 pin-weight space, AND
  5. Strictly positive rigorous continuous adiabatic gap bound min_j [gap_j - 2 * ||H_{j+1} - H_j||_op]?

Key construction and controls compared at the exact same parameters (t_hop=0.5, g_ring=0.35, U_crowd=20.0):
  - Model A (Bosonic 6-link control): T_e = sigma_e^x on all 6 links, bare directed-cycle ring flips.
    Gives +1 on all 4 exchanges and all 4 non-retracing spectator triangles.
  - Model B (Exact S_4-symmetric purely real fermionic 6-link ice):
      * Local Pauli-dressed single-link hopping T_e = sigma_e^x * prod_{e' < e, adj} sigma_{e'}^z on all 6 links,
        so ALL 12 adjacent edge pairs anticommute and ALL 4 vertices satisfy (T_b T_c T_a)^2 = -I.
      * Consistent directed-cycle 3-link ring flips on all 4 triangles:
          B_f^{directed} = P_{CW,f} (T_c T_b T_a) P_{CCW,f} + P_{CCW,f} (T_a T_b T_c) P_{CW,f}.
        Because CW and CCW are distinct directed orientations in U(1) spin ice, this escapes the undirected
        (ABC)^dag = -ABC obstruction cleanly while remaining 100% real, strictly Hermitian, charge-conserving
        ([B_f, Q_v] = 0), involutive on directed cycles (B_f^2 = P_{dir,f}), and exactly invariant under all
        24 S_4 vertex permutations up to a diagonal sign gauge!
      * Also records honestly the exact perturbative subtlety on an odd-sided triangle: the unweighted sum
        over all 6 permutations of (T_a, T_b, T_c) vanishes identically (0.0), so on a 3-link triangle
        B_f^{directed} is supplied as an explicit local cooperative loop-flip interaction (not generated at
        leading 3rd order by unweighted single-link hopping alone).
  - Model C (Failure Control 1 — Naive undirected real rings with col-sums (2,2,0,0)):
      Shows directly that forcing undirected Hermitian triangles W_f = T_c T_b T_a forces at least one
      incident hop to anticommute with W_f ([T_2, W_{123}] != 0), binding a pi-flux to the hop that
      cancels the exchange sign back to +1 at all 4 vertices.
  - Model D (Failure Control 2 — All-12-anticommuting hops + un-dressed bare rings):
      Shows directly what breaks if ring flips are not dressed consistently with the hopping signs.
"""

import itertools
import json
import math
import numpy as np


EDGES = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
EDGE_TO_IDX = {(u, v): i for i, (u, v) in enumerate(EDGES)}
for (u, v), i in list(EDGE_TO_IDX.items()):
    EDGE_TO_IDX[(v, u)] = i

TRIANGLES = [
    {'name': 'tri_123_spec_0', 'verts': (1, 2, 3), 'spectator': 0, 'directed_edges': [(3, 1), (5, 1), (4, 0)]},
    {'name': 'tri_023_spec_1', 'verts': (0, 2, 3), 'spectator': 1, 'directed_edges': [(1, 1), (5, 1), (2, 0)]},
    {'name': 'tri_013_spec_2', 'verts': (0, 1, 3), 'spectator': 2, 'directed_edges': [(0, 1), (4, 1), (2, 0)]},
    {'name': 'tri_012_spec_3', 'verts': (0, 1, 2), 'spectator': 3, 'directed_edges': [(0, 1), (3, 1), (1, 0)]},
]


def vertex_charges(state_bits):
    """Exact vertex divergence q_v = in - out with 1 fixed incoming external link per vertex (sum q_v == +4)."""
    q = [1, 1, 1, 1]
    for e_idx, (u, v) in enumerate(EDGES):
        if (state_bits >> e_idx) & 1:
            q[u] -= 1
            q[v] += 1
        else:
            q[u] += 1
            q[v] -= 1
    return q


def build_hop_ops(mode):
    """Build exact 64x64 local real symmetric hopping operators T_0..T_5 on all 6 edges of K_4.
      mode == 'bosonic':  T_e = X_e
      mode == 'all12':    T_e = X_e * prod_{e'<e, adj} Z_{e'} (all 12 adjacent pairs anticommute)
      mode == 'four_pair': only 4 adjacent pairs anticommute (row sums 1, col sums (2,2,0,0))."""
    dim = 64
    if mode == 'bosonic':
        z_deps = {e: [] for e in range(6)}
    elif mode == 'all12':
        z_deps = {}
        for e in range(6):
            u, v = EDGES[e]
            z_deps[e] = [ep for ep in range(e) if len({u, v} & set(EDGES[ep])) == 1]
    elif mode == 'four_pair':
        z_deps = {0: [], 1: [], 2: [1], 3: [], 4: [3], 5: [2, 3]}
    else:
        raise ValueError(f'Unknown hop mode: {mode}')

    T_ops = []
    for e in range(6):
        M = np.zeros((dim, dim), dtype=np.float64)
        for s in range(dim):
            sgn = 1.0
            for dep in z_deps[e]:
                sgn *= 1.0 if ((s >> dep) & 1) else -1.0
            M[s ^ (1 << e), s] = sgn
        T_ops.append(M)
    return T_ops


def directed_cycle_projectors(directed_edges):
    """Return orthogonal diagonal projectors (P_CW, P_CCW, P_dir = P_CW + P_CCW) on 64-state space."""
    dim = 64
    p_cw = np.diag([1.0 if all(((s >> e) & 1) == d for (e, d) in directed_edges) else 0.0 for s in range(dim)])
    p_ccw = np.diag([1.0 if all(((s >> e) & 1) == (1 - d) for (e, d) in directed_edges) else 0.0 for s in range(dim)])
    return p_cw, p_ccw, p_cw + p_ccw


def check_s4_diagonal_gauge_symmetry(H0):
    """Check across ALL 24 vertex permutations pi in S_4 whether P_pi H_0 P_pi^T is exactly gauge-equivalent
    to H_0 via a diagonal sign matrix D_pi in {+1, -1}^64 (preserving all physical observables)."""
    dim = 64
    n_exact = 0
    max_err_exact = 0.0
    for perm in itertools.permutations(range(4)):
        P = np.zeros((dim, dim), dtype=np.float64)
        for s in range(dim):
            sp = 0
            for e, (u, v) in enumerate(EDGES):
                bit = (s >> e) & 1
                pu, pv = perm[u], perm[v]
                if pu < pv:
                    ep = EDGE_TO_IDX[(pu, pv)]
                    b_new = bit
                else:
                    ep = EDGE_TO_IDX[(pv, pu)]
                    b_new = 1 - bit
                if b_new:
                    sp |= (1 << ep)
            P[sp, s] = 1.0
        H_p = P @ H0 @ P.T
        # BFS to solve D_pi H_p D_pi == H0 with D_pi[i] in {+1, -1}:
        d_sign = {0: 1.0}
        queue = [0]
        ok = True
        while queue and ok:
            i = queue.pop(0)
            for j in range(dim):
                if i != j and abs(H0[j, i]) > 1e-12:
                    if abs(H_p[j, i]) < 1e-12:
                        ok = False
                        break
                    ratio = H0[j, i] / H_p[j, i]
                    if abs(abs(ratio) - 1.0) > 1e-9:
                        ok = False
                        break
                    want = d_sign[i] * (1.0 if ratio > 0.0 else -1.0)
                    if j not in d_sign:
                        d_sign[j] = want
                        queue.append(j)
                    elif abs(d_sign[j] - want) > 1e-9:
                        ok = False
                        break
        if ok and len(d_sign) == dim:
            D = np.diag([d_sign[i] for i in range(dim)])
            err = float(np.max(np.abs(D @ H_p @ D - H0)))
            if err < 1e-10:
                n_exact += 1
                max_err_exact = max(max_err_exact, err)
    return n_exact, max_err_exact


def build_k4_model(hop_mode, ring_mode, g_ring=0.35, t_hop=0.5, U_crowd=20.0):
    """Build exact 64x64 purely real 6-link K_4 Hamiltonian H_0 = H_crowd - t_hop * sum T_e - g_ring * sum B_f.
      ring_mode == 'directed':   B_f = P_CW (T_c T_b T_a) P_CCW + h.c.  (consistent for any hop_mode!)
      ring_mode == 'undirected': B_f = P_dir (T_c T_b T_a) P_dir        (valid only when T_c T_b T_a is symmetric)
      ring_mode == 'bare':       B_f = P_dir (X_c X_b X_a) P_dir        (un-dressed bare ring flip)."""
    dim = 64
    charges = [vertex_charges(s) for s in range(dim)]
    Q_ops = [np.diag([float(charges[s][v]) for s in range(dim)]) for v in range(4)]

    H_crowd = np.diag([(U_crowd / 8.0) * (sum(qv * qv for qv in charges[s]) - 8.0) for s in range(dim)])
    T_ops = build_hop_ops(hop_mode)
    T_bare = build_hop_ops('bosonic')

    vertex_algebra = {}
    for v in range(4):
        inc = [e_idx for e_idx, (a, b) in enumerate(EDGES) if a == v or b == v]
        prod3 = T_ops[inc[1]] @ T_ops[inc[2]] @ T_ops[inc[0]]
        sq = prod3 @ prod3
        vertex_algebra[f'vertex_{v}'] = {
            'incident_edges': inc,
            'sq_err_vs_minus_I': float(np.max(np.abs(sq + np.eye(dim)))),
            'sq_err_vs_plus_I': float(np.max(np.abs(sq - np.eye(dim)))),
        }

    B_ops = []
    ring_charge_comm_err = 0.0
    ring_involution_err = 0.0
    six_perm_sum_max = 0.0
    for tri in TRIANGLES:
        es = [e for (e, _) in tri['directed_edges']]
        W_f = T_ops[es[2]] @ T_ops[es[1]] @ T_ops[es[0]]
        W_bare_f = T_bare[es[2]] @ T_bare[es[1]] @ T_bare[es[0]]
        p_cw, p_ccw, p_dir = directed_cycle_projectors(tri['directed_edges'])

        # Check unweighted 3rd-order perturbative sum over all 6 permutations of the 3 triangle edges:
        s6 = sum(T_ops[p[0]] @ T_ops[p[1]] @ T_ops[p[2]] for p in itertools.permutations(es))
        six_perm_sum_max = max(six_perm_sum_max, float(np.max(np.abs(s6))))

        if ring_mode == 'directed':
            M = p_cw @ W_f @ p_ccw
            B_f = M + M.T
        elif ring_mode == 'undirected':
            B_f = p_dir @ W_f @ p_dir
        elif ring_mode == 'bare':
            B_f = p_dir @ W_bare_f @ p_dir
        else:
            raise ValueError(f'Unknown ring mode: {ring_mode}')

        B_ops.append(B_f)
        ring_involution_err = max(ring_involution_err, float(np.max(np.abs(B_f @ B_f - p_dir))))
        for Qv in Q_ops:
            ring_charge_comm_err = max(ring_charge_comm_err, float(np.max(np.abs(B_f @ Qv - Qv @ B_f))))

    H0 = H_crowd - t_hop * sum(T_ops) - g_ring * sum(B_ops)
    herm_err = float(np.max(np.abs(H0 - H0.T)))
    Q_tot = sum(Q_ops)
    q_tot_comm_err = float(np.max(np.abs(H0 @ Q_tot - Q_tot @ H0)))
    ice_mask = np.array([sum(v * v for v in q) == 8 for q in charges])
    hop_leaves_ice_max = float(np.max(np.abs(sum(T_ops)[~ice_mask][:, ice_mask])))

    n_s4_exact, max_s4_err = check_s4_diagonal_gauge_symmetry(H0)

    # Check pinned ground energies & gaps across all 6 defect pairs {a, b}:
    q_mat = np.array(charges, dtype=float) / 2.0
    pair_E0, pair_gap = {}, {}
    for a, b in EDGES:
        w = np.zeros(4)
        w[a] = 1.0
        w[b] = 1.0
        ev = np.linalg.eigvalsh(H0 + np.diag(-4.0 * (q_mat @ w)))
        pair_E0[f'{a}_{b}'] = float(ev[0])
        pair_gap[f'{a}_{b}'] = float(ev[1] - ev[0])
    e0_vals = list(pair_E0.values())
    gap_vals = list(pair_gap.values())

    # Check g_ring = 0 splitting at pinned {0, 1} for transparency on perturbative generation:
    H_no_ring = H_crowd - t_hop * sum(T_ops)
    ev_nr = np.linalg.eigvalsh(H_no_ring + np.diag(-4.0 * (q_mat @ np.array([1.0, 1.0, 0.0, 0.0]))))

    algebra = {
        'n_states_total': dim,
        'n_states_qtot_eq_4': int(sum(1 for q in charges if sum(q) == 4)),
        'n_states_min_crowding_2defects': int(np.sum(ice_mask)),
        'H0_purely_real_hermiticity_err': herm_err,
        'total_charge_commutator_err': q_tot_comm_err,
        'ring_flip_vertex_charge_commutator_err': ring_charge_comm_err,
        'ring_flip_involution_B2_minus_Pdir_err': ring_involution_err,
        'single_hop_leaves_min_crowding_max_amp': hop_leaves_ice_max,
        'unweighted_6_perm_3rd_order_triangle_sum_max_abs': six_perm_sum_max,
        'g_ring_0_pinned_01_gap': float(ev_nr[1] - ev_nr[0]),
        'S4_exact_diagonal_gauge_symmetries_out_of_24': n_s4_exact,
        'S4_diagonal_gauge_max_abs_err': max_s4_err,
        'vertex_exchange_algebra_all4': vertex_algebra,
        'pinned_pair_E0_min_max_spread': [min(e0_vals), max(e0_vals), max(e0_vals) - min(e0_vals)],
        'pinned_pair_gap_min_max_spread': [min(gap_vals), max(gap_vals), max(gap_vals) - min(gap_vals)],
    }
    return H0, charges, algebra


def build_weight_path(waypoints, steps_per_leg=200, displaced_mode=False):
    """Build smooth pin-weight path w(step) in R^4 along waypoints.
    When displaced_mode=True, applies distinct non-linear leg ramps AND a smooth nonzero bump on the
    unused 4th vertex so the R^4 curve is genuinely displaced from BOTH the standard curve and its reverse."""
    w_path = []
    for leg_idx in range(len(waypoints) - 1):
        p_start = waypoints[leg_idx]
        p_end = waypoints[leg_idx + 1]
        unused = sorted(set(range(4)) - (set(p_start) | set(p_end)))
        for k in range(steps_per_leg):
            frac = k / float(steps_per_leg)
            s_f = ((frac ** 1.25) if (leg_idx % 2 == 0) else (frac ** 0.80)) if displaced_mode else frac
            w = np.zeros(4, dtype=np.float64)
            w[p_start[0]] += (1.0 - s_f)
            w[p_end[0]] += s_f
            w[p_start[1]] += (1.0 - s_f)
            w[p_end[1]] += s_f
            if displaced_mode and len(unused) > 0:
                amp = 0.22 if (leg_idx % 2 == 0) else -0.18
                w[unused[0]] += amp * math.sin(math.pi * frac)
            w_path.append(w)
    return w_path


def measure_loop_adiabatic(H0, charges, w_path, V_pin=4.0):
    """Exact 64-state adiabatic transport along w_path with rigorous Weyl continuous gap bound:
      certified_gap = min_j [min(gap_j, gap_{j+1}) - 2 * ||H(s_{j+1}) - H(s_j)||_op],
    explicit zero-overlap guard, virtual non-ice weight, and transported pin-charge check."""
    dim = H0.shape[0]
    q_mat = np.array(charges, dtype=np.float64) / 2.0
    ice_mask = np.array([sum(qv * qv for qv in charges[s]) == 8 for s in range(dim)])

    ground_states = []
    gaps = []
    pin_diags = []
    max_non_ice = 0.0
    min_pin_charge = 1e99
    max_pin_charge = -1e99

    for w in w_path:
        pin_diag = -V_pin * (q_mat @ w)
        pin_diags.append(pin_diag)
        evals, evecs = np.linalg.eigh(H0 + np.diag(pin_diag))
        gaps.append(float(evals[1] - evals[0]))
        psi = evecs[:, 0]
        prob = np.abs(psi) ** 2
        max_non_ice = max(max_non_ice, float(np.sum(prob[~ice_mask])))
        pin_q_sum = float(np.dot(prob @ q_mat, w))
        min_pin_charge = min(min_pin_charge, pin_q_sum)
        max_pin_charge = max(max_pin_charge, pin_q_sum)
        ground_states.append(psi)

    n_steps = len(w_path)
    step_norms = []
    cert_gaps = []
    for k in range(n_steps):
        k_next = (k + 1) % n_steps
        d_norm = float(np.max(np.abs(pin_diags[k_next] - pin_diags[k])))
        step_norms.append(d_norm)
        cert_gaps.append(min(gaps[k], gaps[k_next]) - 2.0 * d_norm)

    prod_overlap = 1.0 + 0.0j
    min_step_ov = 1.0
    zero_overlap_hit = False
    for k in range(n_steps):
        ov = complex(np.vdot(ground_states[k], ground_states[(k + 1) % n_steps]))
        a_ov = abs(ov)
        min_step_ov = min(min_step_ov, a_ov)
        if a_ov < 1e-12:
            zero_overlap_hit = True
            break
        prod_overlap *= (ov / a_ov)

    return {
        'n_steps': n_steps,
        'min_sampled_gap': float(min(gaps)),
        'max_step_H_op_norm': float(max(step_norms)),
        'certified_continuous_gap_lower_bound': float(min(cert_gaps)),
        'min_step_overlap_abs': float(min_step_ov),
        'zero_overlap_hit': zero_overlap_hit,
        'max_virtual_non_ice_weight': float(max_non_ice),
        'weighted_pin_defect_occupation_min_max_ideal_2': [float(min_pin_charge), float(max_pin_charge)],
        'berry_factor_real': None if zero_overlap_hit else float(prod_overlap.real),
        'berry_factor_imag': None if zero_overlap_hit else float(prod_overlap.imag),
        'berry_phase_rad': None if zero_overlap_hit else float(math.atan2(prod_overlap.imag, prod_overlap.real)),
    }


def make_vertex_exchange_waypoints(v_junc):
    others = [u for u in range(4) if u != v_junc]
    a, b, c = others[0], others[1], others[2]
    return [(a, b), (v_junc, b), (c, b), (c, v_junc), (c, a), (v_junc, a), (b, a)]


def make_spectator_triangle_waypoints(tri_verts, spec_vert):
    v0, v1, v2 = tri_verts
    return [(v0, spec_vert), (v1, spec_vert), (v2, spec_vert), (v0, spec_vert)]


def run_full_suite_on_model(label, hop_mode, ring_mode, g_ring=0.35, t_hop=0.5,
                            U_crowd=20.0, V_pin=4.0, steps_per_leg=200):
    H0, charges, alg = build_k4_model(
        hop_mode=hop_mode, ring_mode=ring_mode, g_ring=g_ring, t_hop=t_hop, U_crowd=U_crowd
    )

    exchanges = {}
    for v in range(4):
        wp = make_vertex_exchange_waypoints(v)
        exchanges[f'exchange_via_vertex_{v}'] = measure_loop_adiabatic(
            H0, charges, build_weight_path(wp, steps_per_leg=steps_per_leg), V_pin=V_pin
        )

    spectator_triangles = {}
    for tri in TRIANGLES:
        wp = make_spectator_triangle_waypoints(tri['verts'], tri['spectator'])
        spectator_triangles[tri['name']] = measure_loop_adiabatic(
            H0, charges, build_weight_path(wp, steps_per_leg=steps_per_leg), V_pin=V_pin
        )

    # Also test reversed non-retracing spectator triangle (tri_123_spec_0 reversed):
    wp_tri0_rev = list(reversed(make_spectator_triangle_waypoints(TRIANGLES[0]['verts'], TRIANGLES[0]['spectator'])))
    rev_tri0 = measure_loop_adiabatic(
        H0, charges, build_weight_path(wp_tri0_rev, steps_per_leg=steps_per_leg), V_pin=V_pin
    )

    # Genuinely displaced exchange path through vertex 0 (verify R^4 distance from BOTH forward & reverse standard curve):
    wp_0 = make_vertex_exchange_waypoints(0)
    w_std = np.array(build_weight_path(wp_0, steps_per_leg=steps_per_leg, displaced_mode=False))
    w_disp = np.array(build_weight_path(wp_0, steps_per_leg=steps_per_leg, displaced_mode=True))
    dists = np.linalg.norm(w_disp[:, None, :] - w_std[None, :, :], axis=2)
    max_displacement = float(np.max(np.min(dists, axis=1)))
    disp_res = measure_loop_adiabatic(H0, charges, list(w_disp), V_pin=V_pin)
    disp_res['max_R4_distance_from_standard_curve_fwd_or_rev'] = max_displacement

    return {
        'model': label,
        'params': {'hop_mode': hop_mode, 'ring_mode': ring_mode, 't_hop': t_hop,
                   'g_ring': g_ring, 'U_crowd': U_crowd, 'V_pin': V_pin, 'steps_per_leg': steps_per_leg},
        'operator_algebra_and_symmetry': alg,
        'all_4_vertex_exchanges': exchanges,
        'all_4_non_retracing_spectator_triangles': spectator_triangles,
        'reversed_spectator_triangle_tri_123': rev_tri0,
        'genuinely_displaced_exchange_via_vertex_0': disp_res,
    }


def main():
    out = {
        'model_A_bosonic_6link_control': run_full_suite_on_model(
            'Bosonic 6-link control (bare hops + bare rings)', hop_mode='bosonic', ring_mode='bare'
        ),
        'model_B_S4_symmetric_fermionic_6link_directed_rings': run_full_suite_on_model(
            'Exact S4-symmetric purely real fermionic 6-link hops + consistent directed rings',
            hop_mode='all12', ring_mode='directed'
        ),
        'model_C_failure_control_undirected_real_rings_bound_flux': run_full_suite_on_model(
            'Failure control 1: 4-pair signed hops + undirected real rings (bound pi-flux cancels exchange to +1)',
            hop_mode='four_pair', ring_mode='undirected'
        ),
        'model_D_failure_control_all12_hops_bare_rings_mismatch': run_full_suite_on_model(
            'Failure control 2: all-12 signed hops + un-dressed bare rings (flux/symmetry mismatch)',
            hop_mode='all12', ring_mode='bare'
        ),
    }
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
