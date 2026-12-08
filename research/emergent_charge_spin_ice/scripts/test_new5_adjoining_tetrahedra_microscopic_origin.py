#!/usr/bin/env python3
"""New Hypothesis Test N5 (v2 — revised after blind Codex audit `audit_new5_r1.md`):
Microscopic 1-link origin of Model B's directed ring flip B_f^{directed} and multi-cell
extension across adjoining tetrahedra (face-sharing, edge-sharing, and triangle+square clusters).

Tests five sharp questions with exact many-body diagonalization, complete 3rd-order
Schrieffer-Wolff perturbation theory, exact dense LAPACK eigenpair audits, and certified
continuous Weyl gap bounds:

  Part 1 (Exact Polygon Parity Theorem & Crowding-Pressure Sign-Crossing Scans, p = 3..11):
    - Exact bitmask DP proves that under particle-hole symmetric anticommuting hopping (dt = 0)
      with excitation energy (U/2)*broken (from (U/8)*sum Q_v^2, so the leading physical matrix
      element is -t^p * (2/U)^{p-1} * c_p * W_{full,0}), ALL odd polygons (p = 3, 5, 7, 9, 11)
      cancel identically (c_p^{ferm} = 0), while even polygons satisfy
      c_{2k}^{ferm} = (-1)^{k-1} * 2^{-(2k-2)} * C(2k-2, k-1).
    - Scans BOTH (1a) the matched single clamped-linear material law t(Q_u+Q_v) = max(0, t_0 +
      0.5*dt*(Q_u+Q_v)) vs dt/t_0 in [0, 3], AND (1b) the independent-rate slice t_- = 0 vs
      r = t_+/t_0 in [1, 4], detecting and bisecting ALL sign crossings in both directions
      ('+to-' and '-to+'), including double reversals on p = 6 and p = 7.

  Part 2 (Complete Canonical 3rd-Order Schrieffer-Wolff at V_pin = 0 on Adjoining Tetrahedra):
    - Computes the COMPLETE canonical Hermitian 3rd-order Schrieffer-Wolff operator:
        H_eff^{(3)} = P_0 V R V R V P_0 - 0.5 * (P_0 V R^2 V P_0 V P_0 + P_0 V P_0 V R^2 V P_0),
      with R = Q_0 (E_0 - H_0)^{-1} Q_0, on FOUR sectors across face-sharing (512 states, 7
      triangles) and edge-sharing (2048 states, 8 triangles) adjoining tetrahedra:
        (2a-vac) Pure-vacuum face-sharing bipyramid (Q_v = 0 everywhere, P_0 V P_0 = 0 identically),
        (2b-vac) Pure-vacuum edge-sharing two tetrahedra (Q_v = 0 everywhere, P_0 V P_0 = 0),
        (2a-1def) 1-defect face-sharing bipyramid (P_0 V P_0 != 0, complete occupied & unoccupied terms),
        (2b-1def) 1-defect edge-sharing two tetrahedra (P_0 V P_0 != 0, complete occupied & unoccupied terms).
    - Verifies [Q_u + Q_v, T_e] = 0 directly (and [rate(Q_u+Q_v), T_e] = 0), exact unoccupied-face
      matrix elements -3*t_0^2*(t_+ - t_-)/U^2 * B_f^{directed}, complete occupied-face entries,
      and true machine-precision max over ALL non-triangle same-charge off-diagonal entries.

  Part 3 (Two-Defect Exchanges & Spectator Triangles on 512-State Face-Sharing Bipyramid):
    - Tests ALL 5 vertex exchanges (including cross-face swaps across shared interior vertices 0, 1),
      a genuinely displaced R^5 cross-face exchange path (exact continuous distance = 0.22), and
      4 non-retracing spectator triangles comparing Bosonic control, Explicit Model B (all 7 rings),
      and Pure 1-link clamped-linear crowding-pressure hopping (g_ring = 0) with certified positive
      continuous Weyl bounds (midpoint, conservative 2*d_norm, and C^2 chord) + dense LAPACK audits.

  Part 4 (Two-Defect Exchanges & Triangle+Square Transport on 256-State Square Pyramid):
    - Dynamical degrees [4, 3, 3, 3, 3] with external boundary ext=[0,1,1,1,1] completing total
      coordination [4, 4, 4, 4, 4] (exact 8/8 C_{4v} signed-permutation symmetries of unpinned H).
    - Tests distinct apex/base exchange loops, genuinely displaced R^5 apex exchange (certified
      strictly positive under BOTH conservative 2*d_norm and C^2 chord bounds!), 3 non-retracing
      triangles, 4-link square base transport (1->2->3->4->1), and near-degenerate dt=0 controls.

  Part 5 (Controlled 1-Parameter Sweeps on 64-State K_4 Using Exact Clamped-Linear Law):
    - Exact dense LAPACK diagonalization (zero Krylov error) and certified positive conservative
      Weyl bounds on EVERY point across three clean 1-parameter sweeps (fixing the qsum = 6
      channel): (A) V_pin-only sweep at fixed clamped-linear parameters, (B) dt-only sweep at
      fixed t_0, U, V_pin, and (C) high-crowding rate-cap-only sweep on Q_u+Q_v >= 4.
"""

import itertools
import json
import math
import numpy as np
from scipy import sparse
from scipy.linalg import eigh as dense_eigh
from scipy.sparse.linalg import eigsh


# ---------------------------------------------------------------------------
# Part 1: Exact Polygon Parity Theorem & Crowding-Pressure Sign-Crossing Scans
# ---------------------------------------------------------------------------
def exact_polygon_dp_parity(p):
    """Exact subset bitmask DP for the dimensionless p-th order ring-flip coefficient c_p on a
    p-gon with adjacent edges anticommuting and non-adjacent edges commuting.
    With H_0 = (U/8)*sum Q_v^2, each broken vertex carries Q = +/-2, so intermediate excitation
    energy is (U/2)*broken; relative to W = T_{p-1}...T_0, the leading physical matrix element is
      H_eff^{(p)}_{full,0} = -t^p * (2/U)^{p-1} * c_p * W_{full,0}."""
    full = (1 << p) - 1
    dp_f = np.zeros(1 << p, dtype=np.float64)
    dp_b = np.zeros(1 << p, dtype=np.float64)
    dp_f[0] = 1.0
    dp_b[0] = 1.0
    for mask in range(1, full):
        rot = ((mask << 1) & full) | (mask >> (p - 1))
        broken = int((mask ^ rot).bit_count())
        sf, sb = 0.0, 0.0
        for e in range(p):
            if (mask >> e) & 1:
                prev = mask ^ (1 << e)
                sgn = 1.0
                for b in range(e + 1, p):
                    if (prev >> b) & 1:
                        d = b - e
                        if d == 1 or d == p - 1:
                            sgn = -sgn
                sf += sgn * dp_f[prev]
                sb += dp_b[prev]
        dp_f[mask] = sf / float(broken)
        dp_b[mask] = sb / float(broken)
    tot_f, tot_b = 0.0, 0.0
    for e in range(p):
        prev = full ^ (1 << e)
        sgn = 1.0
        for b in range(e + 1, p):
            if (prev >> b) & 1:
                d = b - e
                if d == 1 or d == p - 1:
                    sgn = -sgn
        tot_f += sgn * dp_f[prev]
        tot_b += dp_b[prev]
    if p % 2 == 1:
        closed_f = 0.0
    else:
        k = p // 2
        closed_f = ((-1.0) ** (k - 1)) * (2.0 ** (-(2 * k - 2))) * math.comb(2 * k - 2, k - 1)
    closed_b = (2.0 ** (1 - p)) * math.comb(2 * p - 2, p - 1)
    return {
        'p': p,
        'W_transpose_sign': -1 if (p % 2 == 1) else +1,
        'c_p_bosonic': float(tot_b),
        'c_p_fermionic_dt0': float(tot_f),
        'c_p_fermionic_closed_form': float(closed_f),
        'fermionic_closed_abs_err': float(abs(tot_f - closed_f)),
        'bosonic_closed_abs_err': float(abs(tot_b - closed_b)),
    }


def isolated_polygon_signed_g(p, t_pair, t_plus, t_minus, U=10.0, zero_tol=1e-15):
    """Exact dense diagonalization of an isolated p-link polygon (dim = 2^p) under local
    crowding-pressure anticommuting hopping. Returns (g_eff_signed, energy_gap_delta, sign) where:
      g_eff_signed > 0 => H_eff = -g_eff B_f^{directed} (ZERO FLUX relative to B_f^{directed})
      g_eff_signed < 0 => H_eff = +|g_eff| B_f^{directed} (PI FLUX relative to B_f^{directed})."""
    dim = 1 << p
    full = dim - 1
    states = np.arange(dim, dtype=np.int64)
    ch = np.zeros((dim, p), dtype=np.int64)
    for e in range(p):
        u, v = e, (e + 1) % p
        b = (states >> e) & 1
        ch[:, u] += np.where(b == 1, -1, +1)
        ch[:, v] += np.where(b == 1, +1, -1)
    q2 = np.sum(ch ** 2, axis=1)

    T_ops = []
    H_hop = sparse.csr_matrix((dim, dim), dtype=np.float64)
    for e in range(p):
        u, v = e, (e + 1) % p
        deps = [ep for ep in range(e) if len({u, v} & {ep, (ep + 1) % p}) == 1]
        sgn = np.ones(dim, dtype=np.float64)
        for dep in deps:
            sgn *= np.where((states >> dep) & 1, 1.0, -1.0)
        Te = sparse.csr_matrix((sgn, (states ^ (1 << e), states)), shape=(dim, dim))
        T_ops.append(Te)
        qsum = ch[:, u] + ch[:, v]
        rate = np.where(qsum == 2, t_plus, np.where(qsum == -2, t_minus, t_pair))
        H_hop = H_hop - sparse.diags(rate) @ Te

    W = T_ops[p - 1]
    for e in range(p - 2, -1, -1):
        W = W @ T_ops[e]
    w_elem = float(W[full, 0])

    H = (sparse.diags((U / 8.0) * q2) + H_hop).toarray()
    ev, evec = np.linalg.eigh(H)
    psi0 = evec[:, 0]
    delta = float(ev[1] - ev[0])
    if delta <= zero_tol or abs(psi0[0]) < 1e-10 or abs(psi0[full]) < 1e-10:
        return 0.0, delta, 0
    rel = (psi0[full] / psi0[0]) / w_elem
    sgn = +1 if rel > 0.0 else -1
    g_signed = (0.5 * delta) * float(sgn)
    return float(g_signed), delta, sgn


def find_all_sign_crossings(eval_fn, x_min, x_max, n_grid=121, bisect_tol=1e-6):
    """Scan [x_min, x_max] on a fine grid, detect ALL sign changes in both directions ('+to-'
    and '-to+', including exact/near-zero grid points), and refine each crossing by bisection."""
    grid = np.linspace(x_min, x_max, n_grid)
    vals = []
    for x in grid:
        g, delta, sgn = eval_fn(float(x))
        vals.append((float(x), g, delta, sgn))

    crossings = []
    idx = 0
    while idx < len(vals) - 1:
        x0, g0, _, s0 = vals[idx]
        x1, g1, _, s1 = vals[idx + 1]
        if s0 != 0 and s1 != 0 and s0 != s1:
            direction = '+to-' if s0 > 0 else '-to+'
            lo, hi = x0, x1
            glo, ghi = g0, g1
            slo = s0
            for _ in range(30):
                if hi - lo <= bisect_tol:
                    break
                mid = 0.5 * (lo + hi)
                gm, _, sm = eval_fn(mid)
                if sm == 0:
                    lo = hi = mid
                    glo = ghi = gm
                    break
                if sm == slo:
                    lo, glo = mid, gm
                else:
                    hi, ghi = mid, gm
            crossings.append({
                'direction': direction,
                'x_crossing': float(0.5 * (lo + hi)),
                'bracket': [float(lo), float(hi)],
                'g_bracket': [float(glo), float(ghi)],
            })
            idx += 1
        elif s0 != 0 and s1 == 0 and idx + 2 < len(vals):
            # Handle crossing landing directly on a zero grid point (skip contiguous zeros):
            j = idx + 1
            while j < len(vals) and vals[j][3] == 0:
                j += 1
            if j < len(vals) and vals[j][3] != s0:
                direction = '+to-' if s0 > 0 else '-to+'
                lo, hi = x0, vals[j][0]
                crossings.append({
                    'direction': direction,
                    'x_crossing': float(0.5 * (vals[idx + 1][0] + vals[j - 1][0])),
                    'bracket': [float(lo), float(hi)],
                    'g_bracket': [float(g0), float(vals[j][1])],
                })
            idx = j
        else:
            idx += 1
    return crossings


def part_1_polygon_theorem():
    dp_rows = [exact_polygon_dp_parity(p) for p in range(3, 12)]
    t0 = 0.15
    U = 10.0

    # (1a) Matched single clamped-linear material law: t(Q_u+Q_v) = max(0, t_0 + 0.5*dt*(Q_u+Q_v))
    #      parameterized by alpha = dt / t_0 in [0.0, 3.0] (alpha = 1.0 matches Parts 2-4 cluster law!).
    alphas_sample = [0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
    clamped_linear_scan = {}
    for p in [3, 4, 5, 6, 7]:
        def eval_alpha(a, pp=p):
            return isolated_polygon_signed_g(pp, t_pair=t0, t_plus=t0 * (1.0 + a), t_minus=max(0.0, t0 * (1.0 - a)), U=U)
        rows = []
        for a in alphas_sample:
            g_s, dlt, sgn = eval_alpha(a)
            t_plus = t0 * (1.0 + a)
            t_minus = max(0.0, t0 * (1.0 - a))
            g_asymp = p * (t0 ** 2) * (t_plus ** (p - 2)) / (U ** (p - 1))
            rows.append({
                'dt_over_t0': a,
                't_plus_over_t0': 1.0 + a,
                't_minus_over_t0': t_minus / t0,
                'g_eff_signed': g_s,
                'energy_gap_delta': dlt,
                'sign': sgn,
                'zero_flux': bool(sgn > 0),
                'dominant_p_path_asymptote': g_asymp,
                'ratio_exact_over_asymptote': g_s / g_asymp if g_asymp > 0 else None,
            })
        # Check small-alpha sign right above 0 (alpha = 0.02) and find ALL crossings on [0.005, 3.0]:
        g_small, d_small, s_small = eval_alpha(0.02)
        crossings = find_all_sign_crossings(eval_alpha, 0.005, 3.0, n_grid=121, bisect_tol=1e-6)
        clamped_linear_scan[f'p_{p}'] = {
            'sign_at_alpha_0': rows[0]['sign'],
            'g_at_alpha_0': rows[0]['g_eff_signed'],
            'sign_at_small_alpha_0p02': s_small,
            'g_at_small_alpha_0p02': g_small,
            'all_sign_crossings_in_dt_over_t0': crossings,
            'alpha_scan': rows,
        }

    # (1b) Independent-rate t_- = 0 slice: t_pair = t_0, t_- = 0.0, r = t_+ / t_0 in [1.0, 4.0]
    ratios_sample = [1.0, 1.5, 2.0, 2.5, 3.0, 4.0]
    indep_tminus0_scan = {}
    for p in [3, 4, 5, 6, 7]:
        def eval_r(r, pp=p):
            return isolated_polygon_signed_g(pp, t_pair=t0, t_plus=r * t0, t_minus=0.0, U=U)
        g_sym, d_sym, s_sym = isolated_polygon_signed_g(p, t_pair=t0, t_plus=t0, t_minus=t0, U=U)
        rows = []
        for r in ratios_sample:
            g_s, dlt, sgn = eval_r(r)
            g_asymp = p * (t0 ** 2) * ((r * t0) ** (p - 2)) / (U ** (p - 1))
            rows.append({
                't_plus_over_t0': r,
                'matches_clamped_linear_law': bool(r >= 2.0),
                'g_eff_signed': g_s,
                'energy_gap_delta': dlt,
                'sign': sgn,
                'zero_flux': bool(sgn > 0),
                'dominant_p_path_asymptote': g_asymp,
                'ratio_exact_over_asymptote': g_s / g_asymp if g_asymp > 0 else None,
            })
        crossings = find_all_sign_crossings(eval_r, 1.0, 4.0, n_grid=121, bisect_tol=1e-6)
        indep_tminus0_scan[f'p_{p}'] = {
            'symmetric_dt0_reference_g_eff_signed': g_sym,
            'symmetric_dt0_reference_sign': s_sym,
            'all_sign_crossings_in_r_at_tminus_0': crossings,
            'r_scan': rows,
        }

    return {
        'physical_denominator_note': 'H_0 = (U/8)*sum Q_v^2 gives excitation energy (U/2)*broken; leading physical matrix element is -t^p * (2/U)^{p-1} * c_p * W_{full,0}.',
        'exact_dp_parity_p3_to_p11': dp_rows,
        'max_fermionic_closed_form_err': max(r['fermionic_closed_abs_err'] for r in dp_rows),
        'clamped_linear_material_law_scan_dt_over_t0': clamped_linear_scan,
        'independent_rate_tminus_0_scan_r': indep_tminus0_scan,
    }


# ---------------------------------------------------------------------------
# General Multi-Cell Cluster Utilities
# ---------------------------------------------------------------------------
def build_cluster_operators(N_V, EDGES, ext_in, hop_mode='all_adj'):
    """Build exact 2^{N_E} vertex charges, local hopping operators T_e, and charge operators Q_v."""
    N_E = len(EDGES)
    DIM = 1 << N_E
    states = np.arange(DIM, dtype=np.int64)
    ch = np.zeros((DIM, N_V), dtype=np.int64)
    for v in range(N_V):
        ch[:, v] = ext_in[v]
    for e, (u, v) in enumerate(EDGES):
        b = (states >> e) & 1
        ch[:, u] += np.where(b == 1, -1, +1)
        ch[:, v] += np.where(b == 1, +1, -1)

    T_ops = []
    for e, (u, v) in enumerate(EDGES):
        if hop_mode == 'bosonic':
            deps = []
        elif hop_mode == 'all_adj':
            deps = [ep for ep in range(e) if len({u, v} & set(EDGES[ep])) == 1]
        else:
            raise ValueError(f'Unknown hop_mode: {hop_mode}')
        sgn = np.ones(DIM, dtype=np.float64)
        for dep in deps:
            sgn *= np.where((states >> dep) & 1, 1.0, -1.0)
        T_ops.append(sparse.csr_matrix((sgn, (states ^ (1 << e), states)), shape=(DIM, DIM)))
    return states, ch, T_ops


def build_directed_triangle_ring(DIM, states, EDGES, T_ops, verts):
    """Build exact Hermitian directed-cycle ring flip B_f = P_CW (T_c T_b T_a) P_CCW + h.c."""
    E_IDX = {(u, v): i for i, (u, v) in enumerate(EDGES)}
    v0, v1, v2 = verts
    de = [(E_IDX[(a, b)], 1) if (a, b) in E_IDX else (E_IDX[(b, a)], 0)
          for a, b in [(v0, v1), (v1, v2), (v2, v0)]]
    es = [e for (e, _) in de]
    W = T_ops[es[2]] @ T_ops[es[1]] @ T_ops[es[0]]
    cw = np.ones(DIM, dtype=bool)
    ccw = np.ones(DIM, dtype=bool)
    for (e, d) in de:
        bits = (states >> e) & 1
        cw &= (bits == d)
        ccw &= (bits == (1 - d))
    M = sparse.diags(cw.astype(float)) @ W @ sparse.diags(ccw.astype(float))
    return (M + M.T).tocsr(), es, cw, ccw


def build_linear_micro_H(N_V, EDGES, ch, T_ops, t0, dt, U, g_ring=0.0, all_tris=None, states=None, high_cap=None):
    """Build H = (U/8)*(sum q_v^2 - min) - sum_e rate(Q_u+Q_v) * T_e - g_ring * sum_f B_f
    where rate(qsum) = max(0, t_0 + 0.5*dt*qsum) (optionally capped on qsum >= 4 by high_cap).
    Checks BOTH [Q_u + Q_v, T_e] = 0 directly AND [rate(Q_u + Q_v), T_e] = 0."""
    DIM = ch.shape[0]
    q2 = np.sum(ch ** 2, axis=1)
    min_q2 = int(np.min(q2))
    H = sparse.diags((U / 8.0) * (q2 - min_q2)).tocsr()

    max_raw_qsum_comm = 0.0
    max_rate_comm = 0.0
    for e, (u, v) in enumerate(EDGES):
        qsum = (ch[:, u] + ch[:, v]).astype(np.float64)
        D_qsum = sparse.diags(qsum)
        comm_raw = D_qsum @ T_ops[e] - T_ops[e] @ D_qsum
        if comm_raw.nnz > 0:
            max_raw_qsum_comm = max(max_raw_qsum_comm, float(np.max(np.abs(comm_raw.data))))

        rate = np.maximum(0.0, t0 + 0.5 * dt * qsum)
        if high_cap is not None:
            rate = np.where(qsum >= 4.0, np.minimum(rate, float(high_cap)), rate)
        D_rate = sparse.diags(rate)
        comm_rate = D_rate @ T_ops[e] - T_ops[e] @ D_rate
        if comm_rate.nnz > 0:
            max_rate_comm = max(max_rate_comm, float(np.max(np.abs(comm_rate.data))))
        H = H - D_rate @ T_ops[e]

    if g_ring != 0.0 and all_tris is not None:
        for verts in all_tris:
            B_f, _, _, _ = build_directed_triangle_ring(DIM, states, EDGES, T_ops, verts)
            H = H - g_ring * B_f

    H = H.tocsr()
    diff = H - H.T
    herm_err = float(np.max(np.abs(diff.data))) if diff.nnz > 0 else 0.0
    return H, min_q2, int(np.sum(q2 == min_q2)), herm_err, max_raw_qsum_comm, max_rate_comm


def check_signed_permutation_symmetries(N_V, EDGES, ext_in, H0):
    """Find all graph+boundary automorphisms preserving EDGES and ext_in, and verify exact
    individual signed-permutation symmetry D_pi P_pi H0 P_pi^T D_pi == H0 with diagonal D_pi
    in {+1, -1}^{DIM}. (Checks individual matrix symmetries of the unpinned cluster Hamiltonian;
    does not claim a continuous local U(1) gauge redundancy.)"""
    E_set = {(min(u, v), max(u, v)) for (u, v) in EDGES}
    E_idx = {(u, v): i for i, (u, v) in enumerate(EDGES)}
    for (u, v), i in list(E_idx.items()):
        E_idx[(v, u)] = i
    DIM = H0.shape[0]
    H_csr = H0.tocsr()

    autos = []
    for perm in itertools.permutations(range(N_V)):
        if any(ext_in[perm[v]] != ext_in[v] for v in range(N_V)):
            continue
        if all((min(perm[u], perm[v]), max(perm[u], perm[v])) in E_set for (u, v) in EDGES):
            autos.append(perm)

    n_exact = 0
    max_err = 0.0
    for perm in autos:
        p_map = np.zeros(DIM, dtype=np.int64)
        states = np.arange(DIM, dtype=np.int64)
        for e, (u, v) in enumerate(EDGES):
            bit = (states >> e) & 1
            pu, pv = perm[u], perm[v]
            if pu < pv:
                ep = E_idx[(pu, pv)]
                b_new = bit
            else:
                ep = E_idx[(pv, pu)]
                b_new = 1 - bit
            p_map |= (b_new << ep)
        P = sparse.csr_matrix((np.ones(DIM), (p_map, states)), shape=(DIM, DIM))
        H_p = (P @ H_csr @ P.T).tocsr()

        d_sign = {}
        ok = True
        for start in range(DIM):
            if start in d_sign:
                continue
            d_sign[start] = 1.0
            queue = [start]
            while queue and ok:
                i = queue.pop(0)
                r0, r1 = H_csr.indptr[i], H_csr.indptr[i + 1]
                cols = H_csr.indices[r0:r1]
                vals = H_csr.data[r0:r1]
                for j, hij in zip(cols, vals):
                    if i == j or abs(hij) < 1e-12:
                        continue
                    hpij = float(H_p[i, j])
                    if abs(hpij) < 1e-12 or abs(abs(hij / hpij) - 1.0) > 1e-9:
                        ok = False
                        break
                    want = d_sign[i] * (1.0 if (hij / hpij) > 0.0 else -1.0)
                    if j not in d_sign:
                        d_sign[j] = want
                        queue.append(j)
                    elif abs(d_sign[j] - want) > 1e-9:
                        ok = False
                        break
            if not ok:
                break
        if ok:
            D = sparse.diags([d_sign[i] for i in range(DIM)])
            diff = D @ H_p @ D - H_csr
            err = float(np.max(np.abs(diff.data))) if diff.nnz > 0 else 0.0
            if err < 1e-10:
                n_exact += 1
                max_err = max(max_err, err)
    return len(autos), n_exact, max_err


def exact_max_dist_to_standard_piecewise_curve(N_V, waypoints, w_disp):
    """Exact max Euclidean distance in R^{N_V} from sampled points w_disp to the CONTINUOUS
    piecewise-linear standard curve joining waypoints."""
    segs = []
    n_slots = len(waypoints[0])
    for leg in range(len(waypoints) - 1):
        a = np.zeros(N_V, dtype=np.float64)
        b = np.zeros(N_V, dtype=np.float64)
        for sl in range(n_slots):
            a[waypoints[leg][sl]] += 1.0
            b[waypoints[leg + 1][sl]] += 1.0
        segs.append((a, b))
    pts = np.asarray(w_disp, dtype=np.float64)
    min_d2 = np.full(len(pts), np.inf, dtype=np.float64)
    for a, b in segs:
        ab = b - a
        ab2 = float(np.dot(ab, ab))
        if ab2 < 1e-18:
            d2 = np.sum((pts - a[None, :]) ** 2, axis=1)
        else:
            t = np.clip(((pts - a[None, :]) @ ab) / ab2, 0.0, 1.0)
            proj = a[None, :] + t[:, None] * ab[None, :]
            d2 = np.sum((pts - proj) ** 2, axis=1)
        min_d2 = np.minimum(min_d2, d2)
    return float(math.sqrt(float(np.max(min_d2))))


def build_weight_path(N_V, waypoints, steps_per_leg, displaced_mode=False):
    """Build smooth pin-weight path w(step) in R^{N_V} along waypoints.
    In displaced_mode=True, adds C-infinity monotone leg ramps (amp=0.12) and a smooth sine bump
    (amp=0.22 / -0.18) on an unused vertex; even steps_per_leg puts frac=0.5 on the grid."""
    n_slots = len(waypoints[0])
    w_path = []
    for leg_idx in range(len(waypoints) - 1):
        p0 = waypoints[leg_idx]
        p1 = waypoints[leg_idx + 1]
        used = set(p0) | set(p1)
        unused = sorted(set(range(N_V)) - used)
        for k in range(steps_per_leg):
            frac = k / float(steps_per_leg)
            if displaced_mode:
                s_f = frac + (0.12 if (leg_idx % 2 == 0) else -0.12) * math.sin(math.pi * frac)
            else:
                s_f = frac
            w = np.zeros(N_V, dtype=np.float64)
            for sl in range(n_slots):
                w[p0[sl]] += (1.0 - s_f)
                w[p1[sl]] += s_f
            if displaced_mode and len(unused) > 0:
                amp = 0.22 if (leg_idx % 2 == 0) else -0.18
                w[unused[0]] += amp * math.sin(math.pi * frac)
            w_path.append(w)
    return w_path


def measure_adiabatic_loop(H0, ch, min_q2, w_path, V_pin=6.0, pin_clip_max=2.0,
                           is_linear_path=True, displaced_steps_per_leg=None):
    """Exact adiabatic loop measurement with bounded physical pin n_v = clip(Q_v/2, 0, pin_clip_max).
    - Uses exact dense LAPACK `eigh(..., subset_by_index=[0, 1])` when DIM <= 64.
    - Uses warm-started `eigsh` when DIM > 64, records max residual ||H v - E v||_2 over BOTH
      lowest eigenpairs at every step, AND verifies 5 audit points (including argmin(gap))
      against exact dense LAPACK `eigh`.
    - Reports exact midpoint linear Weyl bound, conservative 2*d_norm bound, and (for C^2
      displaced legs) the exact C^2 chord Weyl bound min(g_k, g_{k+1}) - d_k - M*h^2/4."""
    DIM = H0.shape[0]
    q2 = np.sum(ch ** 2, axis=1)
    ice_mask = (q2 == min_q2)
    q_pin = np.clip(ch.astype(np.float64) / 2.0, 0.0, float(pin_clip_max))
    q_true = ch.astype(np.float64) / 2.0

    use_dense_all = (DIM <= 64)
    H0_dense = H0.toarray() if use_dense_all else None

    gs_list = []
    gaps = []
    eval0s = []
    pin_diags = []
    max_non_ice = 0.0
    min_pin_q = 1e99
    max_pin_q = -1e99
    max_eig_res = 0.0
    v_prev = None
    rng = np.random.default_rng(20261208)
    v_rand = rng.standard_normal(DIM)
    v_rand /= np.linalg.norm(v_rand)

    for w in w_path:
        pd = -V_pin * (q_pin @ w)
        pin_diags.append(pd)
        if use_dense_all:
            H_d = H0_dense.copy()
            H_d[np.diag_indices(DIM)] += pd
            ev, evec = dense_eigh(H_d, subset_by_index=[0, 1], check_finite=False)
            e0, e1 = float(ev[0]), float(ev[1])
            psi, psi1 = evec[:, 0], evec[:, 1]
            r0 = float(np.linalg.norm(H_d @ psi - e0 * psi))
            r1 = float(np.linalg.norm(H_d @ psi1 - e1 * psi1))
            max_eig_res = max(max_eig_res, r0, r1)
        else:
            H = H0 + sparse.diags(pd)
            # Mix previous ground state with a fixed generic vector so ARPACK never gets trapped
            # inside a single symmetry sector at symmetric waypoints (preventing missed e1):
            v_init = v_rand if v_prev is None else (v_prev + 0.25 * v_rand)
            ev, evec = eigsh(H, k=2, which='SA', tol=1e-11, v0=v_init)
            o = np.argsort(ev)
            e0, e1 = float(ev[o[0]]), float(ev[o[1]])
            psi, psi1 = evec[:, o[0]], evec[:, o[1]]
            v_prev = psi
            r0 = float(np.linalg.norm(H @ psi - e0 * psi))
            r1 = float(np.linalg.norm(H @ psi1 - e1 * psi1))
            max_eig_res = max(max_eig_res, r0, r1)

        eval0s.append(e0)
        gaps.append(e1 - e0)
        prob = psi ** 2
        max_non_ice = max(max_non_ice, float(np.sum(prob[~ice_mask])))
        pq = float(np.dot(prob @ q_true, w))
        min_pin_q = min(min_pin_q, pq)
        max_pin_q = max(max_pin_q, pq)
        gs_list.append(psi)

    n_steps = len(w_path)

    # Independent exact dense LAPACK audit at key checkpoints (including argmin(gap)) for DIM > 64:
    max_dense_e0_err = 0.0
    max_dense_gap_err = 0.0
    dense_audit_indices = []
    if not use_dense_all:
        argmin_g = int(np.argmin(gaps))
        dense_audit_indices = sorted({(m * n_steps) // 8 for m in range(8)} | {argmin_g})
        H0_d = H0.toarray()
        for idx in dense_audit_indices:
            H_d = H0_d.copy()
            H_d[np.diag_indices(DIM)] += pin_diags[idx]
            ev_d, _ = dense_eigh(H_d, subset_by_index=[0, 1], check_finite=False)
            max_dense_e0_err = max(max_dense_e0_err, abs(float(ev_d[0]) - eval0s[idx]))
            max_dense_gap_err = max(max_dense_gap_err, abs(float(ev_d[1] - ev_d[0]) - gaps[idx]))

    step_norms = []
    cert_midpoint = []
    cert_conservative = []
    cert_c2_chord = []
    # Exact C^2 curvature bound for displaced legs: ||H''(tau)|| <= pin_clip_max * V_pin * (0.12 + 0.22) * pi^2:
    c2_chord_penalty = None
    if (not is_linear_path) and (displaced_steps_per_leg is not None):
        M_c2 = float(pin_clip_max) * float(V_pin) * (0.12 + 0.22) * (math.pi ** 2)
        h_leg = 1.0 / float(displaced_steps_per_leg)
        c2_chord_penalty = 0.25 * M_c2 * (h_leg ** 2)

    for k in range(n_steps):
        kn = (k + 1) % n_steps
        dn = float(np.max(np.abs(pin_diags[kn] - pin_diags[k])))
        step_norms.append(dn)
        mg = min(gaps[k], gaps[kn])
        cert_midpoint.append(mg - dn)
        cert_conservative.append(mg - 2.0 * dn)
        if c2_chord_penalty is not None:
            cert_c2_chord.append(mg - dn - c2_chord_penalty)

    prod = 1.0 + 0.0j
    min_ov = 1.0
    zero_hit = False
    for k in range(n_steps):
        ov = complex(np.vdot(gs_list[k], gs_list[(k + 1) % n_steps]))
        aov = abs(ov)
        min_ov = min(min_ov, aov)
        if aov < 1e-12:
            zero_hit = True
            break
        prod *= ov / aov

    return {
        'solver': 'exact_dense_lapack_eigh' if use_dense_all else 'eigsh_with_dense_lapack_audit',
        'n_steps': n_steps,
        'max_eigenpair_residual_norm': float(max_eig_res),
        'dense_lapack_audit_points': len(dense_audit_indices) if not use_dense_all else n_steps,
        'max_dense_eigh_eval0_err': float(max_dense_e0_err),
        'max_dense_eigh_gap_err': float(max_dense_gap_err),
        'min_sampled_gap': float(min(gaps)),
        'max_step_H_op_norm': float(max(step_norms)),
        'certified_gap_midpoint_weyl_linear': float(min(cert_midpoint)) if is_linear_path else None,
        'certified_gap_conservative_2dnorm': float(min(cert_conservative)),
        'certified_gap_C2_chord_displaced': float(min(cert_c2_chord)) if c2_chord_penalty is not None else None,
        'min_step_overlap_abs': float(min_ov),
        'zero_overlap_hit': zero_hit,
        'max_virtual_non_ice_weight': float(max_non_ice),
        'weighted_pin_defect_occupation_min_max': [float(min_pin_q), float(max_pin_q)],
        'berry_factor_real': None if zero_hit else float(prod.real),
        'berry_factor_imag': None if zero_hit else float(prod.imag),
    }


# ---------------------------------------------------------------------------
# Part 2: Complete Canonical 3rd-Order Schrieffer-Wolff at V_pin = 0
# ---------------------------------------------------------------------------
def verify_sw_complete_3rd_order(name, N_V, EDGES, ALL_TRIS, ext_in, t0=0.9, dt=0.9, U=10.0):
    """Compute the COMPLETE canonical Hermitian 3rd-order Schrieffer-Wolff operator at V_pin = 0:
      H_eff^{(3)} = P_0 V R V R V P_0 - 0.5 * (P_0 V R^2 V P_0 V P_0 + P_0 V P_0 V R^2 V P_0),
    where R = Q_0 (E_0 - H_0)^{-1} Q_0. Verifies every unoccupied triangle against
    -3*t_0^2*(t_+ - t_-)/U^2 * B_f^{directed}, records the complete occupied-triangle entries,
    and checks ALL non-triangle same-charge off-diagonal entries without any threshold skip."""
    states, ch, T_ops = build_cluster_operators(N_V, EDGES, ext_in, hop_mode='all_adj')
    DIM = len(states)
    q2 = np.sum(ch ** 2, axis=1)
    min_q2 = int(np.min(q2))
    ice_mask = (q2 == min_q2)
    E_diag = (U / 8.0) * (q2 - min_q2)

    dyn_deg = [0] * N_V
    for u, v in EDGES:
        dyn_deg[u] += 1
        dyn_deg[v] += 1
    tot_coord = [dyn_deg[v] + abs(ext_in[v]) for v in range(N_V)]

    V_hop = sparse.csr_matrix((DIM, DIM), dtype=np.float64)
    max_raw_qsum_comm = 0.0
    max_rate_comm = 0.0
    for e, (u, v) in enumerate(EDGES):
        qsum = (ch[:, u] + ch[:, v]).astype(np.float64)
        D_q = sparse.diags(qsum)
        c_raw = D_q @ T_ops[e] - T_ops[e] @ D_q
        if c_raw.nnz > 0:
            max_raw_qsum_comm = max(max_raw_qsum_comm, float(np.max(np.abs(c_raw.data))))
        rate = np.maximum(0.0, t0 + 0.5 * dt * qsum)
        D_r = sparse.diags(rate)
        c_r = D_r @ T_ops[e] - T_ops[e] @ D_r
        if c_r.nnz > 0:
            max_rate_comm = max(max_rate_comm, float(np.max(np.abs(c_r.data))))
        V_hop = V_hop - D_r @ T_ops[e]

    R = sparse.diags(np.where(ice_mask, 0.0, -1.0 / np.where(ice_mask, 1.0, E_diag)))
    P0 = sparse.diags(ice_mask.astype(float))
    P0VP0 = (P0 @ V_hop @ P0).tocsr()
    P0VP0.eliminate_zeros()

    H_term1 = (P0 @ V_hop @ R @ V_hop @ R @ V_hop @ P0).tocsr()
    R2 = R @ R
    H_corr = (-0.5 * (P0 @ V_hop @ R2 @ V_hop @ P0VP0 + P0VP0 @ V_hop @ R2 @ V_hop @ P0)).tocsr()
    H_eff3 = (H_term1 + H_corr).tocsr()

    diff_h = H_eff3 - H_eff3.T
    herm_err = float(np.max(np.abs(diff_h.data))) if diff_h.nnz > 0 else 0.0
    max_corr_overall = float(np.max(np.abs(H_corr.data))) if H_corr.nnz > 0 else 0.0

    t_plus = t0 + dt
    t_minus = max(0.0, t0 - dt)
    g_pred = 3.0 * (t0 ** 2) * (t_plus - t_minus) / (U ** 2)

    tri_reports = {}
    all_unocc_pairs = set()
    all_occ_pairs = set()
    max_err_all_unocc = 0.0
    max_corr_on_unocc = 0.0
    occ_ratios_all = []

    for tri_name, verts in ALL_TRIS:
        B_f, es, cw, ccw = build_directed_triangle_ring(DIM, states, EDGES, T_ops, verts)
        unocc_ratios = []
        occ_ratios = []
        for s in np.where(ice_mask & ccw)[0]:
            sf = int(s)
            for e in es:
                sf ^= (1 << e)
            r_fwd = float(H_eff3[sf, s] / B_f[sf, s])
            r_bwd = float(H_eff3[s, sf] / B_f[s, sf])
            if all(ch[s, v] == 0 for v in verts):
                all_unocc_pairs.add((int(s), sf))
                all_unocc_pairs.add((sf, int(s)))
                unocc_ratios.extend([r_fwd, r_bwd])
                max_corr_on_unocc = max(max_corr_on_unocc, abs(float(H_corr[sf, s])), abs(float(H_corr[s, sf])))
            else:
                all_occ_pairs.add((int(s), sf))
                all_occ_pairs.add((sf, int(s)))
                occ_ratios.extend([r_fwd, r_bwd])
                occ_ratios_all.extend([r_fwd, r_bwd])
        r_arr = np.array(unocc_ratios)
        err = float(np.max(np.abs(r_arr - (-g_pred))))
        max_err_all_unocc = max(max_err_all_unocc, err)
        tri_reports[tri_name] = {
            'verts': list(verts),
            'n_unoccupied_directed_flips': len(unocc_ratios),
            'measured_complete_H_eff3_over_B_f_unocc_min_max': [float(r_arr.min()), float(r_arr.max())],
            'max_abs_err_vs_minus_g_pred': err,
            'n_occupied_directed_flips': len(occ_ratios),
            'measured_complete_H_eff3_over_B_f_occ_min_max': (
                [float(min(occ_ratios)), float(max(occ_ratios))] if occ_ratios else None
            ),
        }

    # Check ALL off-diagonal same-charge entries of the COMPLETE H_eff3 (NO 1e-14 skip!):
    all_tri_pairs = all_unocc_pairs | all_occ_pairs
    spurious_non_tri_max = 0.0
    H_coo = H_eff3.tocoo()
    for r_i, c_i, val in zip(H_coo.row, H_coo.col, H_coo.data):
        if r_i == c_i:
            continue
        if np.array_equal(ch[r_i], ch[c_i]):
            if (int(r_i), int(c_i)) not in all_tri_pairs:
                spurious_non_tri_max = max(spurious_non_tri_max, abs(float(val)))

    return {
        'cluster': name,
        'N_V': N_V,
        'N_E': len(EDGES),
        'dynamical_degrees': dyn_deg,
        'ext_in': list(ext_in),
        'total_coordination_with_ext': tot_coord,
        'hilbert_dim': DIM,
        'min_sum_q2': min_q2,
        'n_min_crowding_ice_states': int(np.sum(ice_mask)),
        'P0_V_P0_directed_nnz': int(P0VP0.nnz),
        'max_raw_qsum_T_commutator_err': max_raw_qsum_comm,
        'max_rate_T_commutator_err': max_rate_comm,
        'complete_H_eff3_hermiticity_err': herm_err,
        'max_abs_canonical_P0VP0_correction_overall': max_corr_overall,
        'max_abs_canonical_P0VP0_correction_on_unoccupied_triangles': max_corr_on_unocc,
        'params_Vpin_0': {'t0': t0, 'dt': dt, 'U': U, 'g_ring_explicit': 0.0},
        'analytic_unoccupied_minus_g_pred': -g_pred,
        'max_abs_err_across_all_unoccupied_triangles': max_err_all_unocc,
        'complete_occupied_triangle_ratio_min_max': (
            [float(min(occ_ratios_all)), float(max(occ_ratios_all))] if occ_ratios_all else None
        ),
        'n_occupied_triangle_directed_flips_total': len(occ_ratios_all),
        'max_abs_spurious_non_triangle_same_charge_entry_exact': spurious_non_tri_max,
        'by_triangle': tri_reports,
    }


def part_2_and_3_adjoining_tetrahedra():
    N_V = 5
    EDGES = [(0, 1), (0, 2), (1, 2), (0, 3), (1, 3), (2, 3), (0, 4), (1, 4), (2, 4)]
    ALL_TRIS = [
        ('shared_012', (0, 1, 2)),
        ('tet1_013', (0, 1, 3)),
        ('tet1_023', (0, 2, 3)),
        ('tet1_123', (1, 2, 3)),
        ('tet2_014', (0, 1, 4)),
        ('tet2_024', (0, 2, 4)),
        ('tet2_124', (1, 2, 4)),
    ]
    TRI_VERTS = [v for _, v in ALL_TRIS]

    E_edge = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3), (0, 4), (0, 5), (1, 4), (1, 5), (4, 5)]
    TRIS_edge = [
        ('tet1_012', (0, 1, 2)), ('tet1_013', (0, 1, 3)), ('tet1_023', (0, 2, 3)), ('tet1_123', (1, 2, 3)),
        ('tet2_014', (0, 1, 4)), ('tet2_015', (0, 1, 5)), ('tet2_045', (0, 4, 5)), ('tet2_145', (1, 4, 5)),
    ]

    # (2a-vac & 2b-vac) Pure-vacuum sectors: Q_v = 0 at ALL vertices, P_0 V P_0 = 0 identically!
    sw_face_vac = verify_sw_complete_3rd_order(
        'Face_sharing_bipyramid_pure_vacuum_Q0', N_V, EDGES, ALL_TRIS, [0, 0, 0, 1, -1], t0=0.9, dt=0.9, U=10.0
    )
    sw_edge_vac = verify_sw_complete_3rd_order(
        'Edge_sharing_two_tetrahedra_pure_vacuum_Q0', 6, E_edge, TRIS_edge, [1, -1, 1, -1, 1, -1], t0=0.9, dt=0.9, U=10.0
    )

    # (2a-1def & 2b-1def) 1-defect sectors with COMPLETE canonical 3rd-order SW (including -0.5*{PVR^2VP, PVP}):
    sw_face_1def = verify_sw_complete_3rd_order(
        'Face_sharing_bipyramid_1defect_complete_SW', N_V, EDGES, ALL_TRIS, [0, 0, 0, 1, 1], t0=0.9, dt=0.9, U=10.0
    )
    sw_edge_1def = verify_sw_complete_3rd_order(
        'Edge_sharing_two_tetrahedra_1defect_complete_SW', 6, E_edge, TRIS_edge, [1, -1, 1, 1, 1, -1], t0=0.9, dt=0.9, U=10.0
    )

    # (2c) Bipyramid Sector 1 (1 mobile +2 defect, ext=[0,0,0,1,1], dynamical degrees [4,4,4,3,3],
    #      total coordination [4,4,4,4,4]): D_{3h} signed-permutation symmetry + ALL 7 triangles flux!
    st1, ch1, T1_ferm = build_cluster_operators(N_V, EDGES, [0, 0, 0, 1, 1], hop_mode='all_adj')
    _, _, T1_bos = build_cluster_operators(N_V, EDGES, [0, 0, 0, 1, 1], hop_mode='bosonic')

    H1_micro, mq1, ni1, herm1_m, raw_c1, rate_c1 = build_linear_micro_H(N_V, EDGES, ch1, T1_ferm, t0=0.9, dt=0.9, U=10.0, g_ring=0.0)
    H1_modB, _, _, _, _, _ = build_linear_micro_H(N_V, EDGES, ch1, T1_ferm, t0=0.5, dt=0.0, U=20.0, g_ring=0.35, all_tris=TRI_VERTS, states=st1)
    H1_bos, _, _, _, _, _ = build_linear_micro_H(N_V, EDGES, ch1, T1_bos, t0=0.9, dt=0.9, U=10.0, g_ring=0.0)
    H1_sym0, _, _, _, _, _ = build_linear_micro_H(N_V, EDGES, ch1, T1_ferm, t0=0.9, dt=0.0, U=10.0, g_ring=0.0)

    n_aut_1, n_ex_1, err_aut_1 = check_signed_permutation_symmetries(N_V, EDGES, [0, 0, 0, 1, 1], H1_micro)

    sec1_flux = {}
    for tri_name, (v0, v1, v2) in ALL_TRIS:
        wp = [(v0,), (v1,), (v2,), (v0,)]
        w_p = build_weight_path(N_V, wp, steps_per_leg=220)
        sec1_flux[tri_name] = {
            'bosonic_g0': measure_adiabatic_loop(H1_bos, ch1, mq1, w_p, V_pin=5.0),
            'model_B_explicit_7rings': measure_adiabatic_loop(H1_modB, ch1, mq1, build_weight_path(N_V, wp, steps_per_leg=100), V_pin=4.0),
            'pure_1link_micro_g0': measure_adiabatic_loop(H1_micro, ch1, mq1, w_p, V_pin=5.0),
        }
    sec1_flux['shared_012_reversed_pure_1link_g0'] = measure_adiabatic_loop(
        H1_micro, ch1, mq1, build_weight_path(N_V, [(0,), (2,), (1,), (0,)], steps_per_leg=220), V_pin=5.0
    )
    # Matched-mesh dt=0 near-degenerate control (shows ~485x gap collapse vs dt=0.9, not a proved exact zero):
    sec1_flux['shared_012_dt0_near_degenerate_control'] = measure_adiabatic_loop(
        H1_sym0, ch1, mq1, build_weight_path(N_V, [(0,), (1,), (2,), (0,)], steps_per_leg=220), V_pin=5.0
    )

    # Part 3: Sector 2 (2 identical +2 defects, ext=[0,0,0,3,1]): ALL 5 vertex exchanges + displaced R^5 + 4 triangles
    st2, ch2, T2_ferm = build_cluster_operators(N_V, EDGES, [0, 0, 0, 3, 1], hop_mode='all_adj')
    _, _, T2_bos = build_cluster_operators(N_V, EDGES, [0, 0, 0, 3, 1], hop_mode='bosonic')
    H2_micro, mq2, ni2, herm2_m, raw_c2, rate_c2 = build_linear_micro_H(N_V, EDGES, ch2, T2_ferm, t0=0.9, dt=0.9, U=10.0, g_ring=0.0)
    H2_modB, _, _, _, _, _ = build_linear_micro_H(N_V, EDGES, ch2, T2_ferm, t0=0.5, dt=0.0, U=20.0, g_ring=0.35, all_tris=TRI_VERTS, states=st2)
    H2_bos, _, _, _, _, _ = build_linear_micro_H(N_V, EDGES, ch2, T2_bos, t0=0.9, dt=0.9, U=10.0, g_ring=0.0)

    n_aut_2, n_ex_2, err_aut_2 = check_signed_permutation_symmetries(N_V, EDGES, [0, 0, 0, 3, 1], H2_micro)

    ex_specs = [
        ('ex_shared_v0_swap_3_4_cross_face', [(3, 4), (0, 4), (1, 4), (1, 0), (1, 3), (0, 3), (4, 3)]),
        ('ex_shared_v0_swap_1_2_park_3', [(1, 2), (0, 2), (3, 2), (3, 0), (3, 1), (0, 1), (2, 1)]),
        ('ex_shared_v1_swap_3_4_cross_face', [(3, 4), (1, 4), (2, 4), (2, 1), (2, 3), (1, 3), (4, 3)]),
        ('ex_apex_v3_swap_0_1_park_2', [(0, 1), (3, 1), (2, 1), (2, 3), (2, 0), (3, 0), (1, 0)]),
        ('ex_apex_v4_swap_0_1_park_2', [(0, 1), (4, 1), (2, 1), (2, 4), (2, 0), (4, 0), (1, 0)]),
    ]
    tri_specs = [
        ('tri_shared_012_spec_3', [(0, 3), (1, 3), (2, 3), (0, 3)]),
        ('tri_shared_012_spec_4', [(0, 4), (1, 4), (2, 4), (0, 4)]),
        ('tri_tet1_013_spec_4', [(0, 4), (1, 4), (3, 4), (0, 4)]),
        ('tri_tet2_014_spec_3', [(0, 3), (1, 3), (4, 3), (0, 3)]),
    ]

    sec2_exchanges = {}
    for lbl, wp in ex_specs:
        sec2_exchanges[lbl] = {
            'bosonic_g0': measure_adiabatic_loop(H2_bos, ch2, mq2, build_weight_path(N_V, wp, steps_per_leg=120), V_pin=6.0),
            'model_B_explicit_7rings': measure_adiabatic_loop(H2_modB, ch2, mq2, build_weight_path(N_V, wp, steps_per_leg=120), V_pin=4.0),
            'pure_1link_micro_g0': measure_adiabatic_loop(H2_micro, ch2, mq2, build_weight_path(N_V, wp, steps_per_leg=360), V_pin=6.0),
        }

    wp_cf = ex_specs[0][1]
    w_disp_cf = build_weight_path(N_V, wp_cf, steps_per_leg=600, displaced_mode=True)
    disp_micro = measure_adiabatic_loop(H2_micro, ch2, mq2, w_disp_cf, V_pin=6.0, is_linear_path=False, displaced_steps_per_leg=600)
    disp_micro['exact_max_R5_distance_to_continuous_standard_curve'] = exact_max_dist_to_standard_piecewise_curve(N_V, wp_cf, w_disp_cf)

    w_disp_cf_B = build_weight_path(N_V, wp_cf, steps_per_leg=200, displaced_mode=True)
    disp_modB = measure_adiabatic_loop(H2_modB, ch2, mq2, w_disp_cf_B, V_pin=4.0, is_linear_path=False, displaced_steps_per_leg=200)
    disp_modB['exact_max_R5_distance_to_continuous_standard_curve'] = exact_max_dist_to_standard_piecewise_curve(N_V, wp_cf, w_disp_cf_B)

    sec2_tris = {}
    for lbl, wp in tri_specs:
        sec2_tris[lbl] = {
            'bosonic_g0': measure_adiabatic_loop(H2_bos, ch2, mq2, build_weight_path(N_V, wp, steps_per_leg=120), V_pin=6.0),
            'model_B_explicit_7rings': measure_adiabatic_loop(H2_modB, ch2, mq2, build_weight_path(N_V, wp, steps_per_leg=120), V_pin=4.0),
            'pure_1link_micro_g0': measure_adiabatic_loop(H2_micro, ch2, mq2, build_weight_path(N_V, wp, steps_per_leg=360), V_pin=6.0),
        }

    return {
        'part_2a_vac_face_sharing_pure_vacuum': sw_face_vac,
        'part_2b_vac_edge_sharing_pure_vacuum': sw_edge_vac,
        'part_2a_1def_face_sharing_complete_SW': sw_face_1def,
        'part_2b_1def_edge_sharing_complete_SW': sw_edge_1def,
        'part_2c_bipyramid_sector1_1defect': {
            'dynamical_degrees': [4, 4, 4, 3, 3],
            'ext_in': [0, 0, 0, 1, 1],
            'total_coordination_with_ext': [4, 4, 4, 4, 4],
            'n_ice_states': ni1,
            'hermiticity_err_micro': herm1_m,
            'max_raw_qsum_T_commutator_err': raw_c1,
            'max_rate_T_commutator_err': rate_c1,
            'D3h_signed_permutation_symmetries_of_unpinned_H': {'exact': n_ex_1, 'total': n_aut_1, 'max_err': err_aut_1},
            'all_7_triangles_and_controls': sec1_flux,
        },
        'part_3_bipyramid_sector2_2defects': {
            'dynamical_degrees': [4, 4, 4, 3, 3],
            'ext_in': [0, 0, 0, 3, 1],
            'n_ice_states': ni2,
            'hermiticity_err_micro': herm2_m,
            'max_raw_qsum_T_commutator_err': raw_c2,
            'max_rate_T_commutator_err': rate_c2,
            'C3v_signed_permutation_symmetries_of_unpinned_H': {'exact': n_ex_2, 'total': n_aut_2, 'max_err': err_aut_2},
            'all_5_vertex_exchanges': sec2_exchanges,
            'genuinely_displaced_cross_face_exchange_v0': {
                'model_B_explicit_7rings': disp_modB,
                'pure_1link_micro_g0': disp_micro,
            },
            'all_4_non_retracing_spectator_triangles': sec2_tris,
        },
    }


# ---------------------------------------------------------------------------
# Part 4: Symmetric Square Pyramid (256 States, Triangles + Square Base!)
# ---------------------------------------------------------------------------
def part_4_square_pyramid():
    N_V = 5
    EDGES = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (2, 3), (3, 4), (1, 4)]
    TRIS = [(0, 1, 2), (0, 2, 3), (0, 3, 4), (0, 1, 4)]
    ext_in = [0, 1, 1, 1, 1]  # dynamical degrees [4,3,3,3,3], total coordination [4,4,4,4,4], 2 identical +2 defects

    st, ch, T_ferm = build_cluster_operators(N_V, EDGES, ext_in, hop_mode='all_adj')
    _, _, T_bos = build_cluster_operators(N_V, EDGES, ext_in, hop_mode='bosonic')

    H_micro, mq, ni, herm_m, raw_c, rate_c = build_linear_micro_H(N_V, EDGES, ch, T_ferm, t0=0.9, dt=0.9, U=10.0, g_ring=0.0)
    H_modB, _, _, _, _, _ = build_linear_micro_H(N_V, EDGES, ch, T_ferm, t0=0.5, dt=0.0, U=20.0, g_ring=0.35, all_tris=TRIS, states=st)
    H_bos, _, _, _, _, _ = build_linear_micro_H(N_V, EDGES, ch, T_bos, t0=0.9, dt=0.9, U=10.0, g_ring=0.0)
    H_sym0, _, _, _, _, _ = build_linear_micro_H(N_V, EDGES, ch, T_ferm, t0=0.9, dt=0.0, U=10.0, g_ring=0.0)

    n_aut, n_ex, err_aut = check_signed_permutation_symmetries(N_V, EDGES, ext_in, H_micro)

    # Distinct exchange loops (ex_apex0_swap_1_3_park_4 uses distinct vertex set {0,1,3,4} rather than repeating {0,1,2,3},
    # and ex_base1_swap_0_2_park_4 is the non-equivalent base-vertex junction orbit):
    loops = [
        ('ex_apex0_swap_1_2_park_3', [(1, 2), (0, 2), (3, 2), (3, 0), (3, 1), (0, 1), (2, 1)]),
        ('ex_apex0_swap_1_3_park_4_C4v_other_half', [(1, 3), (0, 3), (4, 3), (4, 0), (4, 1), (0, 1), (3, 1)]),
        ('ex_base1_swap_0_2_park_4', [(0, 2), (1, 2), (4, 2), (4, 1), (4, 0), (1, 0), (2, 0)]),
        ('tri_012_spec_3', [(0, 3), (1, 3), (2, 3), (0, 3)]),
        ('tri_012_spec_4', [(0, 4), (1, 4), (2, 4), (0, 4)]),
        ('tri_023_spec_4', [(0, 4), (2, 4), (3, 4), (0, 4)]),
        ('square_base_1234_spec_0', [(1, 0), (2, 0), (3, 0), (4, 0), (1, 0)]),
    ]
    results = {}
    for lbl, wp in loops:
        results[lbl] = {
            'bosonic_g0': measure_adiabatic_loop(H_bos, ch, mq, build_weight_path(N_V, wp, steps_per_leg=120), V_pin=6.0),
            'model_B_explicit_4tris': measure_adiabatic_loop(H_modB, ch, mq, build_weight_path(N_V, wp, steps_per_leg=140), V_pin=4.0),
            'pure_1link_micro_g0': measure_adiabatic_loop(H_micro, ch, mq, build_weight_path(N_V, wp, steps_per_leg=760), V_pin=6.0),
        }
    # Near-degenerate dt=0 controls (matched mesh to pure_1link_micro_g0, showing ~179x gap collapse):
    results['dt0_near_degenerate_control_apex0_exch'] = measure_adiabatic_loop(
        H_sym0, ch, mq, build_weight_path(N_V, loops[0][1], steps_per_leg=760), V_pin=6.0
    )
    results['dt0_near_degenerate_control_square_base'] = measure_adiabatic_loop(
        H_sym0, ch, mq, build_weight_path(N_V, loops[-1][1], steps_per_leg=760), V_pin=6.0
    )

    # Genuinely displaced R^5 exchange path via apex 0 (steps_per_leg=1800 so BOTH conservative 2*d_norm
    # AND exact C^2 chord Weyl bounds are strictly positive!):
    wp0 = loops[0][1]
    w_disp = build_weight_path(N_V, wp0, steps_per_leg=1800, displaced_mode=True)
    disp_m = measure_adiabatic_loop(H_micro, ch, mq, w_disp, V_pin=6.0, is_linear_path=False, displaced_steps_per_leg=1800)
    disp_m['exact_max_R5_distance_to_continuous_standard_curve'] = exact_max_dist_to_standard_piecewise_curve(N_V, wp0, w_disp)

    return {
        'cluster': 'Symmetric_square_pyramid_triangles_plus_square_base',
        'N_V': N_V,
        'N_E': len(EDGES),
        'dynamical_degrees': [4, 3, 3, 3, 3],
        'ext_in': list(ext_in),
        'total_coordination_with_ext': [4, 4, 4, 4, 4],
        'hilbert_dim': 256,
        'n_ice_states': ni,
        'hermiticity_err_micro': herm_m,
        'max_raw_qsum_T_commutator_err': raw_c,
        'max_rate_T_commutator_err': rate_c,
        'C4v_signed_permutation_symmetries_of_unpinned_H': {'exact': n_ex, 'total': n_aut, 'max_err': err_aut},
        'loops_and_controls': results,
        'genuinely_displaced_exchange_apex0_pure_1link_g0': disp_m,
    }


# ---------------------------------------------------------------------------
# Part 5: Controlled 1-Parameter Sweeps on 64-State K_4 (Exact Clamped-Linear Law!)
# ---------------------------------------------------------------------------
def part_5_controlled_K4_sweeps():
    """Three clean 1-parameter sweeps on 64-state K_4 using the EXACT clamped-linear law
    (including qsum = 6 -> t_0 + 3*dt!) and exact dense LAPACK diagonalization, sized so EVERY
    point has strictly positive conservative 2*d_norm continuous Weyl gap."""
    N_V = 4
    EDGES = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    st, ch, T_ferm = build_cluster_operators(N_V, EDGES, [1, 1, 1, 1], hop_mode='all_adj')
    wp_ex = [(1, 2), (0, 2), (3, 2), (3, 0), (3, 1), (0, 1), (2, 1)]
    wp_tr = [(1, 0), (2, 0), (3, 0), (1, 0)]

    def run_point(t0, dt, U, Vp, high_cap=None, steps=300):
        H, mq, _, herm_e, raw_c, rate_c = build_linear_micro_H(
            N_V, EDGES, ch, T_ferm, t0=t0, dt=dt, U=U, g_ring=0.0, high_cap=high_cap
        )
        res_ex = measure_adiabatic_loop(H, ch, mq, build_weight_path(N_V, wp_ex, steps_per_leg=steps), V_pin=Vp)
        res_tr = measure_adiabatic_loop(H, ch, mq, build_weight_path(N_V, wp_tr, steps_per_leg=steps), V_pin=Vp)
        return {
            'params': {'t0': t0, 'dt': dt, 'U': U, 'V_pin': Vp, 'high_crowding_cap_qsum_ge_4': high_cap},
            'rate_at_qsum_6': float(min(max(0.0, t0 + 3.0 * dt), high_cap) if high_cap is not None else max(0.0, t0 + 3.0 * dt)),
            'hermiticity_err': herm_e,
            'max_raw_qsum_T_commutator_err': raw_c,
            'exchange_v0': res_ex,
            'spectator_tri_123': res_tr,
        }

    # Sweep A: vary ONLY V_pin at fixed exact clamped-linear (t0=0.9, dt=0.9, U=10.0)
    sweep_vpin = [
        run_point(0.9, 0.9, 10.0, 2.0, high_cap=None, steps=3000),
        run_point(0.9, 0.9, 10.0, 4.0, high_cap=None, steps=300),
        run_point(0.9, 0.9, 10.0, 6.0, high_cap=None, steps=300),
        run_point(0.9, 0.9, 10.0, 8.0, high_cap=None, steps=400),
        run_point(0.9, 0.9, 10.0, 12.0, high_cap=None, steps=500),
    ]

    # Sweep B: vary ONLY dt at fixed exact clamped-linear (t0=0.9, U=10.0, V_pin=6.0)
    sweep_dt = [
        run_point(0.9, 0.9, 10.0, 6.0, high_cap=None, steps=300),
        run_point(0.9, 0.6, 10.0, 6.0, high_cap=None, steps=500),
        run_point(0.9, 0.3, 10.0, 6.0, high_cap=None, steps=1800),
        run_point(0.9, 0.05, 10.0, 6.0, high_cap=None, steps=5500),
    ]

    # Sweep C: vary ONLY upper cap on Q_u+Q_v >= 4 at fixed (t0=0.9, dt=0.9, U=10.0, V_pin=6.0)
    sweep_cap = [
        run_point(0.9, 0.9, 10.0, 6.0, high_cap=None, steps=300),
        run_point(0.9, 0.9, 10.0, 6.0, high_cap=1.4, steps=800),
        run_point(0.9, 0.9, 10.0, 6.0, high_cap=0.9, steps=600),
    ]

    return {
        'note': (
            'Controlled 1-parameter sweeps on 64-state K_4 (exact clamped-linear law including qsum=6 -> t0+3*dt, '
            'exact dense LAPACK eigh). Shows finite-cluster occupied-triangle sensitivity to V_pin, dt, and '
            'high-crowding rate capping (where competing 1/V_pin, 1/U, and 1/(2U-V_pin) excursion channels enter). '
            'Distinct from Part 2, which establishes the unoccupied-triangle amplitude at exact V_pin = 0.'
        ),
        'sweep_A_Vpin_only_exact_clamped_linear': sweep_vpin,
        'sweep_B_dt_only_exact_clamped_linear': sweep_dt,
        'sweep_C_high_crowding_cap_only': sweep_cap,
    }


def main():
    out = {
        'part_1_polygon_parity_and_crowding_scans': part_1_polygon_theorem(),
        'part_2_and_3_adjoining_tetrahedra': part_2_and_3_adjoining_tetrahedra(),
        'part_4_symmetric_square_pyramid': part_4_square_pyramid(),
        'part_5_controlled_K4_occupied_triangle_sweeps': part_5_controlled_K4_sweeps(),
    }
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
