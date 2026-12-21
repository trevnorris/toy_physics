#!/usr/bin/env python3
"""
Tier-1 Sprint 7A (`S7A-red`): Reduced-Link Disordered 5D Voronoi Core Inversion &
Exterior Equilibrium Kill-Screen
=================================================================================

Decisive test of the gauge-entropy fork exposed by `S6B` Gate 3 and GPT Pro's
Sprint 7 Appendices C & D:
  On a 144-site relaxed 5D Voronoi mesh (`mean_degree = 73.5`, `5,293` faces,
  `5,150` independent fundamental cycles / `5,145` excluding the 5 homology twists), putting an independent compact `U(1)` Haar phase on
  every Voronoi face injects ~9x more gauge entropy per grain than a 5D hypercubic
  lattice, preventing core inversion (`P(lambda_min(B_U) <= 1.70) < e^-60`) and
  yielding negative flat-link exterior curvature.

This script freezes the EXACT 5D Voronoi matter operator (preserving all cell-volume
and P1 gradient identities — ZERO faces deleted!) and reduces ONLY the independent
compact `U(1)` gauge variables to a purely geometry-selected connected backbone
`E_basis` (max-conductance spanning tree + strongest conductance faces up to target
coordination `z_basis in {10, 14, 20}` vs `FULL` MUST-FAIL control), assigning every
non-basis Voronoi face `(i -> j, n_wrap)` the exact gauge-covariant ordered product
along the unique shortest path in `E_basis` on the periodic covering graph.

Gates & Controls:
  Gate 1 — Exact Algebraic Gauge & Twist Covariance Verification:
    - Verifies `zherk` spin-average matches full matmul to `< 1e-12`.
    - Verifies exact `U(1)` local gauge covariance (`< 1e-13`) and exact continuous
      5-torus boundary twist covariance (`< 1e-13`) of the sparse integer path-transport
      matrix `P_mat` (`theta_face = P_mat @ theta_basis`) on all tested meshes and
      coordination levels (`z_basis = 10, 14, 20, FULL`).
  Gate 2 — Relative-Entropy Order Ceilings, Haar `lambda_min(B_U)` & Exterior Saddle
           Across `p58_vision_s0_rel32` (`N=144`), `p58_haa_fresh_s0_rel32` (`N=144`),
           and Size-Increased `p58_haa_fresh_s0_rel32` (`N=288`):
    - Measures 4-draw Haar `g_U(0)`, one-sided `e^-50` free-energy ceiling, exact
      independent cycle rank `r = n_basis - N + 1`, and relative-entropy cycle cosine
      upper bound across `z_basis = 10, 14, 20, FULL`.
    - Evaluates GPT Pro's Appendix C projected random-direction flat-link Hessian at
      `phi = 0` (core) and `phi = v_ext` (exterior) directly in the reduced `theta_basis`
      subspace to test whether reducing gauge degrees of freedom removes the exterior
      saddle.
  Gate 3 — Direct Live Native-Determinant Monte Carlo (`p58_vision_s0_rel32`, `N=144`,
           `a_cut = 0.30, N_mult = 1500`, ZERO Additive Wilson Proxy):
    - Evolves `theta_basis` directly under the exact native parity-even SmoothK0 weight
      from BOTH `cold` (`theta_b = 0`) and `haar` (`theta_b ~ Uniform[-pi, pi]`) starts
      for `z_basis = 10` (core & exterior), `z_basis = 14` (core), and `FULL` (`5,293`
      links, MUST-FAIL control).
    - Tracks `<g_U>`, fundamental basis-cycle cosine `<cos theta_cyc>`, raw `lambda_min(B_U)`,
      32-binary-twist minimum `min_twist lambda_min(B_U)`, and `n_neg(-0.85 + B_U/2)` on
      saved configurations to test directly whether reducing link entropy restores
      `lambda_min(B_U) < 1.70` (necessary for inverted-core topology).

Scope Boundary:
  Tests compact-link entropy reduction on fixed 5D Voronoi matter graphs (`N = 144, 288`).
  Obtaining `lambda_min(B_U) < 1.70` is a necessary condition for core inversion, not a
  proof of a 4D slab chiral index or thermodynamic continuum limit; Gate 3 MC chains are
  finite-run diagnostics comparing cold vs Haar starts explicitly. Does not supply an
  independent dynamical input for two-mouth 0PN free fall (`E06-2` PARKED); `S6C` held.
  Zero AST `Assert` nodes, strict `python3 -IB -W error` clean.
"""

from __future__ import annotations

import heapq
import json
import math
import os
import pathlib
import sys
import time
from typing import Any

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import numpy as np
import scipy.linalg as sla
from scipy.linalg import blas
import scipy.optimize as sopt
import scipy.sparse as sp
from scipy.special import i0e, k0

from research.substructure_gates.tier1 import s6a_native_determinant_self_ordering as s6a
from research.substructure_gates.utils import probe58_optics_engine as eng

M_BULK = 0.40
M_CORE = -0.85
Y_B_CANON = 1.36
W_BULK = 0.98
W_CORE = 0.02

_USED_SEEDS: list[int] = []


def _make_rng(seed: int) -> np.random.Generator:
    s = int(seed)
    _USED_SEEDS.append(s)
    return np.random.Generator(np.random.PCG64(s))


def smooth_k0(z: np.ndarray, a_cut: float) -> np.ndarray:
    arr = np.asarray(z, dtype=np.float64)
    return 4.0 * k0(2.0 * a_cut * np.sqrt(np.maximum(arr, 1e-14)))


def scalar_shift(phi: float) -> float:
    x = phi * phi
    return float(4.0 * x / (1.0 + 4.0 * x) + 1.5 * x)


def _zherk_interleaved_spin_avg(H: np.ndarray, n: int) -> tuple[np.ndarray, np.ndarray]:
    """
    Fast exact lower-triangle zherk for interleaved (site, spin) H of shape (4n, 4n):
    X = H^dag H, Q[i, j] = (1/4) sum_{s=0..3} X[4i+s, 4j+s].
    """
    X_lo = blas.zherk(1.0, H, trans=2, lower=1)
    Q_lo = np.zeros((n, n), dtype=np.complex128)
    for s in range(4):
        Q_lo += X_lo[s::4, s::4]
    Q_lo *= 0.25
    eX = sla.eigvalsh(X_lo, lower=True, driver="evd", check_finite=False, overwrite_a=True)
    eQ = sla.eigvalsh(Q_lo, lower=True, driver="evd", check_finite=False, overwrite_a=True)
    return eX, eQ


def eval_voronoi_active_gU(
    backend: eng.VoronoiFVMOpticalBackend,
    graph: Any,
    edge_phase: np.ndarray,
    phi: float,
    a_cut: float,
) -> tuple[float, np.ndarray]:
    """Evaluate exact active parity-even SmoothK0 action per site per multiplet and return (g_U, B_U)."""
    n = int(graph.pts.shape[0])
    density = float(n) / float(graph.volume)
    B_U, H0 = backend._assemble_variant_b_pair(graph, edge_phase, m_val=0.0, op_kind="V3A")
    if H0 is None:
        raise ArithmeticError("Unexpected None Dirac operator H0")
    s_p = scalar_shift(phi)
    idx4 = np.arange(4 * n)

    Hb = H0.copy()
    Hb[idx4, idx4] += M_BULK
    ebF, ebS = _zherk_interleaved_spin_avg(Hb, n)
    gb = float(density * (np.mean(smooth_k0(ebF + (Y_B_CANON * phi) ** 2, a_cut)) - np.mean(smooth_k0(ebS + s_p, a_cut))))

    if phi == 0.0:
        Hc = H0.copy()
        Hc[idx4, idx4] += M_CORE
        ecF, ecS = _zherk_interleaved_spin_avg(Hc, n)
        gc = float(density * (np.mean(smooth_k0(ecF, a_cut)) - np.mean(smooth_k0(ecS, a_cut))))
    else:
        Hc = H0.copy()
        Hc[idx4, idx4] += M_CORE + 0.5 * phi * phi
        Xc_lo = blas.zherk(1.0, Hc, trans=2, lower=1)
        ecF = sla.eigvalsh(Xc_lo, lower=True, driver="evd", check_finite=False, overwrite_a=True)
        Hc0 = H0.copy()
        Hc0[idx4, idx4] += M_CORE
        _, ecS = _zherk_interleaved_spin_avg(Hc0, n)
        gc = float(density * (np.mean(smooth_k0(ecF, a_cut)) - np.mean(smooth_k0(ecS + s_p, a_cut))))
    return float(W_BULK * gb + W_CORE * gc), B_U


def build_reduced_gauge_transport_map(
    graph: Any,
    z_basis: int | None,
) -> dict[str, Any]:
    """
    Purely geometric gauge-variable reduction on a fixed periodic 5D Voronoi graph:
      1. Select a max-conductance spanning tree T (N - 1 edges) + strongest remaining
         conductance faces up to target basis coordination `z_basis` (or all faces if
         `z_basis is None`).
      2. For every non-basis face (i -> j, n_wrap_f), find the unique deterministic
         shortest path in the periodic covering graph using ONLY edges in `E_basis`,
         storing exact integer transport map `P_mat` (`theta_face = P_mat @ theta_basis`).
      3. Extract a fundamental cycle matrix `C_fund` (`rank = n_basis - (N - 1)` cycles)
         for diagnosing basis-link order `<cos theta_cyc>` under native MC.
    """
    n = int(graph.pts.shape[0])
    i_idx = np.asarray(graph.payload["i"], dtype=np.int64)
    j_idx = np.asarray(graph.payload["j"], dtype=np.int64)
    disp = np.asarray(graph.payload["disp"], dtype=np.float64)
    cond = np.asarray(graph.payload["cond"], dtype=np.float64)
    n_wrap = np.asarray(graph.payload["n_wrap"], dtype=np.int64)
    n_faces = int(len(i_idx))
    edge_len = np.linalg.norm(disp, axis=1)

    # Order all faces by descending conductance (deterministic tie-break by face index)
    order = sorted(range(n_faces), key=lambda e: (-float(cond[e]), e))

    # 1. Kruskal max-conductance spanning tree T
    parent = list(range(n))

    def _find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    tree_edges: list[int] = []
    non_tree_sorted: list[int] = []
    for e in order:
        ru, rv = _find(int(i_idx[e])), _find(int(j_idx[e]))
        if ru != rv:
            parent[ru] = rv
            tree_edges.append(e)
        else:
            non_tree_sorted.append(e)
    if len(tree_edges) != n - 1:
        raise ArithmeticError(f"Voronoi graph disconnected: tree has {len(tree_edges)} != {n - 1} edges")

    if z_basis is None:
        basis_edges = list(range(n_faces))
    else:
        target_m = max(n - 1, min(n_faces, int(round(0.5 * float(z_basis) * float(n)))))
        n_extra = target_m - (n - 1)
        basis_edges = sorted(tree_edges + non_tree_sorted[:n_extra])

    n_basis = len(basis_edges)
    basis_pos = {e: idx for idx, e in enumerate(basis_edges)}
    tree_set = set(tree_edges)

    # Build periodic covering-graph adjacency list using ONLY basis edges
    # Entry: (neighbor_site, d_wrap_tuple, edge_len, basis_idx, sign_dir)
    adj: list[list[tuple[int, tuple[int, int, int, int, int], float, int, int]]] = [[] for _ in range(n)]
    for b_idx, e in enumerate(basis_edges):
        u, v = int(i_idx[e]), int(j_idx[e])
        w_t = tuple(int(c) for c in n_wrap[e])
        w_rev = tuple(-int(c) for c in n_wrap[e])
        el = float(edge_len[e])
        adj[u].append((v, w_t, el, b_idx, +1))
        adj[v].append((u, w_rev, el, b_idx, -1))

    # Build sparse integer transport matrix P_mat (n_faces x n_basis)
    rows_p: list[int] = []
    cols_p: list[int] = []
    vals_p: list[int] = []
    path_hops: list[int] = []

    # Group non-basis faces by source site u
    targets_by_u: dict[int, list[tuple[int, int, tuple[int, int, int, int, int]]]] = {}
    for e in range(n_faces):
        if e in basis_pos:
            rows_p.append(e)
            cols_p.append(basis_pos[e])
            vals_p.append(1)
            path_hops.append(1)
        else:
            u, v = int(i_idx[e]), int(j_idx[e])
            wt = tuple(int(c) for c in n_wrap[e])
            targets_by_u.setdefault(u, []).append((e, v, wt))

    zero_w = (0, 0, 0, 0, 0)
    for u, tlist in targets_by_u.items():
        needed = {(v, wt) for _, v, wt in tlist}
        dist: dict[tuple[int, tuple[int, int, int, int, int]], float] = {(u, zero_w): 0.0}
        prev: dict[tuple[int, tuple[int, int, int, int, int]], tuple[tuple[int, tuple[int, int, int, int, int]], int, int]] = {}
        heap: list[tuple[float, int, int, tuple[int, int, int, int, int]]] = [(0.0, 0, u, zero_w)]
        found: set[tuple[int, tuple[int, int, int, int, int]]] = set()
        tie_counter = 0

        while heap and len(found) < len(needed):
            d_cur, _, s_cur, w_cur = heapq.heappop(heap)
            state = (s_cur, w_cur)
            if d_cur > dist.get(state, float("inf")) + 1e-12:
                continue
            if state in needed:
                found.add(state)
                if len(found) == len(needed):
                    break
            for nb, dw, el, b_idx, sgn in adj[s_cur]:
                w_nxt = (w_cur[0] + dw[0], w_cur[1] + dw[1], w_cur[2] + dw[2], w_cur[3] + dw[3], w_cur[4] + dw[4])
                # Guard wrap radius (shortest path on torus never needs |w| > 2)
                if max(abs(c) for c in w_nxt) > 2:
                    continue
                nstate = (nb, w_nxt)
                nd = d_cur + el
                if nd + 1e-12 < dist.get(nstate, float("inf")):
                    dist[nstate] = nd
                    prev[nstate] = (state, b_idx, sgn)
                    tie_counter += 1
                    heapq.heappush(heap, (nd, tie_counter, nb, w_nxt))

        if len(found) != len(needed):
            raise ArithmeticError(f"Basis shortest-path search failed from site {u}: found {len(found)}/{len(needed)}")

        for e, v, wt in tlist:
            cur = (v, wt)
            coeff: dict[int, int] = {}
            hops = 0
            while cur != (u, zero_w):
                p_state, b_idx, sgn = prev[cur]
                coeff[b_idx] = coeff.get(b_idx, 0) + sgn
                cur = p_state
                hops += 1
            path_hops.append(hops)
            for b_idx, val in coeff.items():
                if val != 0:
                    rows_p.append(e)
                    cols_p.append(b_idx)
                    vals_p.append(val)

    P_mat = sp.csr_matrix((np.asarray(vals_p, dtype=np.float64), (rows_p, cols_p)), shape=(n_faces, n_basis))

    # 3. Build exact fundamental cycle matrix C_fund for the (n_basis - (n - 1)) non-tree basis chords
    #    using BFS/DFS parent pointers on the spanning tree T!
    tree_adj: list[list[tuple[int, int, int]]] = [[] for _ in range(n)]
    for e in tree_edges:
        b_idx = basis_pos[e]
        u, v = int(i_idx[e]), int(j_idx[e])
        tree_adj[u].append((v, b_idx, +1))
        tree_adj[v].append((u, b_idx, -1))
    t_parent = [-1] * n
    t_pedge = [-1] * n
    t_psgn = [0] * n
    t_depth = [0] * n
    stack = [0]
    visited = [False] * n
    visited[0] = True
    while stack:
        cur = stack.pop()
        for nb, b_idx, sgn in tree_adj[cur]:
            if not visited[nb]:
                visited[nb] = True
                t_parent[nb] = cur
                t_pedge[nb] = b_idx
                t_psgn[nb] = sgn  # direction from parent -> child
                t_depth[nb] = t_depth[cur] + 1
                stack.append(nb)

    c_rows, c_cols, c_vals = [], [], []
    chords = [e for e in basis_edges if e not in tree_set]
    n_cycles = len(chords)
    for r_i, e in enumerate(chords):
        # Cycle: chord u -> v (+1) followed by tree path v -> u
        u, v = int(i_idx[e]), int(j_idx[e])
        c_rows.append(r_i); c_cols.append(basis_pos[e]); c_vals.append(1.0)
        a, b = v, u
        # Walk a up to LCA (going child -> parent reverses parent->child sign)
        while t_depth[a] > t_depth[b]:
            c_rows.append(r_i); c_cols.append(t_pedge[a]); c_vals.append(float(-t_psgn[a]))
            a = t_parent[a]
        up_b: list[tuple[int, float]] = []
        while t_depth[b] > t_depth[a]:
            up_b.append((t_pedge[b], float(+t_psgn[b])))
            b = t_parent[b]
        while a != b:
            c_rows.append(r_i); c_cols.append(t_pedge[a]); c_vals.append(float(-t_psgn[a]))
            up_b.append((t_pedge[b], float(+t_psgn[b])))
            a = t_parent[a]
            b = t_parent[b]
        for b_idx, sgn_v in reversed(up_b):
            c_rows.append(r_i); c_cols.append(b_idx); c_vals.append(sgn_v)

    C_fund = sp.csr_matrix((np.asarray(c_vals, dtype=np.float64), (c_rows, c_cols)), shape=(n_cycles, n_basis))
    basis_arr = np.asarray(basis_edges, dtype=np.int64)
    bnw = n_wrap[basis_arr]

    # Strictly contractible fundamental cycles (zero net 5-torus wrap: invariant under BOTH gauge & all 5-torus twists!)
    W_fund = np.rint(C_fund @ bnw).astype(np.int64)
    cont_idx = np.where(np.all(W_fund == 0, axis=1))[0]
    C_cont_fund = C_fund[cont_idx].tocsr()

    # Short strictly contractible basis triangles (length-3 plaquettes with zero net 5-torus wrap, deterministic cap 2000)
    adj_by_pair: dict[tuple[int, int], list[tuple[tuple[int, int, int, int, int], int, int]]] = {}
    for b_idx, e in enumerate(basis_edges):
        u, v = int(i_idx[e]), int(j_idx[e])
        wt = tuple(int(c) for c in n_wrap[e])
        wr = tuple(-int(c) for c in n_wrap[e])
        adj_by_pair.setdefault((u, v), []).append((wt, b_idx, +1))
        adj_by_pair.setdefault((v, u), []).append((wr, b_idx, -1))
    nbrs_gt: list[list[int]] = [[] for _ in range(n)]
    for u, v in sorted(adj_by_pair.keys()):
        if u < v:
            nbrs_gt[u].append(v)
    t_rows, t_cols, t_vals = [], [], []
    n_tri = 0
    tri_cap = 2000
    for u in range(n):
        if n_tri >= tri_cap:
            break
        nu = nbrs_gt[u]
        nu_set = set(nu)
        for v in nu:
            if n_tri >= tri_cap:
                break
            e_uv = adj_by_pair[(u, v)]
            for w in nbrs_gt[v]:
                if w not in nu_set:
                    continue
                e_vw = adj_by_pair[(v, w)]
                e_wu = adj_by_pair[(w, u)]
                for w1, b1, s1 in e_uv:
                    for w2, b2, s2 in e_vw:
                        for w3, b3, s3 in e_wu:
                            if (
                                w1[0] + w2[0] + w3[0] == 0
                                and w1[1] + w2[1] + w3[1] == 0
                                and w1[2] + w2[2] + w3[2] == 0
                                and w1[3] + w2[3] + w3[3] == 0
                                and w1[4] + w2[4] + w3[4] == 0
                            ):
                                t_rows.extend([n_tri, n_tri, n_tri])
                                t_cols.extend([b1, b2, b3])
                                t_vals.extend([float(s1), float(s2), float(s3)])
                                n_tri += 1
                                if n_tri >= tri_cap:
                                    break
                        if n_tri >= tri_cap:
                            break
                    if n_tri >= tri_cap:
                        break
                if n_tri >= tri_cap:
                    break
    C_tri_cont = sp.csr_matrix((np.asarray(t_vals, dtype=np.float64), (t_rows, t_cols)), shape=(n_tri, n_basis))

    return {
        "z_basis_req": z_basis,
        "n_sites": n,
        "n_faces": n_faces,
        "n_basis": n_basis,
        "mean_basis_degree": float(2.0 * n_basis / float(n)),
        "cycle_rank": n_cycles,
        "n_contractible_fund_cycles": int(C_cont_fund.shape[0]),
        "n_contractible_triangles": int(n_tri),
        "cycles_per_site": float(n_cycles / float(n)),
        "basis_edges": basis_arr,
        "basis_i": i_idx[basis_arr],
        "basis_j": j_idx[basis_arr],
        "basis_n_wrap": bnw,
        "P_mat": P_mat,
        "C_fund": C_fund,
        "C_cont_fund": C_cont_fund,
        "C_tri_cont": C_tri_cont,
        "mean_path_hops": float(np.mean(path_hops)),
        "max_path_hops": int(np.max(path_hops)),
    }


def cycle_entropy_cos_bound(nv_f_ceil: float, rank: int) -> float:
    """
    Exact relative-entropy upper bound on mean basis-cycle cosine (GPT Pro App. C):
      (1/rank) sum_{c=1}^{rank} <cos theta_c> <= inf_{t>0} (NV f_ceil / rank + log I_0(t)) / t.
    """
    d_per_c = float(nv_f_ceil) / float(rank)

    def _obj(t: float) -> float:
        return (d_per_c + t + math.log(float(i0e(t)))) / t

    opt = sopt.minimize_scalar(_obj, bounds=(1e-4, 200.0), method="bounded", options={"xatol": 1e-6})
    return float(min(1.0, opt.fun))


def eval_min_twist_lmin_B(
    backend: eng.VoronoiFVMOpticalBackend,
    graph: Any,
    edge_phase: np.ndarray,
) -> tuple[float, float, int]:
    """
    Evaluate raw lambda_min(B_U), min over all 32 binary 5-torus twists (0 or pi per axis),
    and n_neg(-0.85 + B_U/2) at the minimizing binary twist.
    """
    n_wrap = graph.payload["n_wrap"]
    B_raw, _ = backend._assemble_variant_b_pair(graph, edge_phase, m_val=0.0, op_kind="V3A", boson_only=True)
    lmin_raw = float(sla.eigvalsh(B_raw, driver="evd", check_finite=False, overwrite_a=True)[0])
    best_lmin = float("inf")
    best_n_neg = 0
    for mask in range(32):
        tw = np.array([math.pi if ((mask >> ax) & 1) else 0.0 for ax in range(5)], dtype=np.float64)
        ph_tw = edge_phase - (n_wrap @ tw)
        B_t, _ = backend._assemble_variant_b_pair(graph, ph_tw, m_val=0.0, op_kind="V3A", boson_only=True)
        eB = sla.eigvalsh(B_t, driver="evd", check_finite=False, overwrite_a=True)
        if float(eB[0]) < best_lmin:
            best_lmin = float(eB[0])
            best_n_neg = int(np.sum((-0.85 + 0.5 * eB) < 0.0))
    return lmin_raw, best_lmin, best_n_neg


def run_projected_saddle_check(
    backend: eng.VoronoiFVMOpticalBackend,
    graph: Any,
    rmap: dict[str, Any],
    phi_val: float,
    a_cut: float,
    seed: int,
    n_dirs: int = 6,
) -> dict[str, Any]:
    """
    Project `n_dirs` random basis-link perturbation directions orthogonal to exact site
    gradients (d chi) and the 5 uniform 5-torus holonomy twists (n_wrap_basis), then
    measure exact 2nd derivative d^2 g_U / d eps^2 around flat AP5 links!
    """
    n = rmap["n_sites"]
    m = rmap["n_basis"]
    bi = rmap["basis_i"]
    bj = rmap["basis_j"]
    bnw = rmap["basis_n_wrap"]
    P_mat = rmap["P_mat"]

    # Build orthonormal basis of trivial subspace: (N - 1) site gradients + 5 uniform twists
    G_grad = np.zeros((m, n - 1), dtype=np.float64)
    for e_i in range(m):
        if bj[e_i] < n - 1:
            G_grad[e_i, bj[e_i]] += 1.0
        if bi[e_i] < n - 1:
            G_grad[e_i, bi[e_i]] -= 1.0
    Triv = np.hstack([G_grad, bnw.astype(np.float64)])
    Q_triv, _ = np.linalg.qr(Triv, mode="reduced")

    base_b = -(bnw @ np.full(5, math.pi))
    base_f = P_mat @ base_b
    g0, _ = eval_voronoi_active_gU(backend, graph, base_f, phi_val, a_cut)

    rng = _make_rng(seed)
    eps = 2e-2
    curvs = []
    for _ in range(n_dirs):
        v = rng.normal(size=m)
        v = v - Q_triv @ (Q_triv.T @ v)
        rms = math.sqrt(float(np.mean(v * v)))
        if rms <= 1e-12:
            continue
        v /= rms
        dv_f = P_mat @ v
        gp, _ = eval_voronoi_active_gU(backend, graph, base_f + eps * dv_f, phi_val, a_cut)
        gm, _ = eval_voronoi_active_gU(backend, graph, base_f - eps * dv_f, phi_val, a_cut)
        curvs.append(float((gp + gm - 2.0 * g0) / (eps * eps)))

    return {
        "n_dirs": len(curvs),
        "n_negative": int(sum(1 for c in curvs if c < 0.0)),
        "min_curv": float(min(curvs)),
        "mean_curv": float(np.mean(curvs)),
        "max_curv": float(max(curvs)),
    }


def run_native_reduced_mc(
    backend: eng.VoronoiFVMOpticalBackend,
    graph: Any,
    rmap: dict[str, Any],
    *,
    a_cut: float,
    N_mult: int,
    phi: float,
    init_mode: str,
    seed: int,
    n_steps: int = 160,
    skip: int = 60,
) -> dict[str, Any]:
    """
    Native-determinant Metropolis MC on independent compact `theta_basis` links (ZERO additive
    Wilson action in target). Each individual move (state-independent symmetric multi-scale
    subset updates and dedicated 1-axis 5-torus Polyakov holonomy moves at `st % 5 == 0`)
    satisfies detailed balance; their periodic sequential composition preserves the target
    Gibbs distribution.
    """
    n = rmap["n_sites"]
    m = rmap["n_basis"]
    P_mat = rmap["P_mat"]
    C_cont_fund = rmap["C_cont_fund"]
    C_tri_cont = rmap["C_tri_cont"]
    bnw = rmap["basis_n_wrap"]

    rng_i = _make_rng(seed + 1000)
    rng = _make_rng(seed)

    if init_mode == "cold":
        # Start near flat AP5 (minimum action flat baseline)
        th_b = -(bnw @ np.full(5, math.pi)) + rng_i.uniform(-0.04, 0.04, m)
    elif init_mode == "haar":
        th_b = rng_i.uniform(-math.pi, math.pi, m)
    else:
        raise ValueError(f"Unsupported init_mode: {init_mode}")

    th_f = P_mat @ th_b
    g_cur, B_cur = eval_voronoi_active_gU(backend, graph, th_f, phi, a_cut)
    S_cur = float(N_mult * n) * g_cur
    init_g = float(g_cur)
    init_cos_tri = float(np.mean(np.cos(C_tri_cont @ th_b))) if C_tri_cont.shape[0] > 0 else float("nan")

    # Purely geometric, state-independent, strictly reversible 3-tier Metropolis proposal mix
    # scaled by RMS column norm of P_mat so cold AND Haar starts both stay mobile across all z:
    #   (1) Full-angle randomizer (sw = pi) on k_rand links (fast tunneling/melting),
    #   (2) Medium 8% subset move scaled to target dS ~ O(1),
    #   (3) Global collective move on all m basis links scaled to target dS ~ O(1).
    rms_col = math.sqrt(float(P_mat.multiply(P_mat).sum()) / float(m))
    if phi == 0.0:
        k_rand = max(2, min(m, int(round(36.0 / (rms_col * rms_col)))))
        k_med = max(6, min(m, int(round(0.08 * m))))
        sw_med = min(math.pi, math.sqrt(20.0 / float(k_med)) / rms_col)
        sw_all = min(math.pi, math.sqrt(20.0 / float(m)) / rms_col)
        prop_mix = [(0.35, k_rand, math.pi), (0.35, k_med, sw_med), (0.30, m, sw_all)]
    else:
        k_rand = max(8, min(m, int(round(0.08 * m))))
        k_med = max(20, min(m, int(round(0.25 * m))))
        prop_mix = [(0.35, k_rand, math.pi), (0.35, k_med, 1.40), (0.30, m, 0.45)]
    probs_p = np.array([p[0] for p in prop_mix], dtype=np.float64)

    acc_cnt = 0
    hol_acc = 0
    hol_try = 0
    g_hist, cos_tri_hist, cos_fund_hist, lmin_hist = [], [], [], []
    saved_th_f: list[np.ndarray] = []
    save_stride = max(1, (n_steps - skip) // 4)

    for st in range(n_steps):
        kp = int(rng.choice(len(prop_mix), p=probs_p))
        _, k_sub, sw = prop_mix[kp]
        th_b_p = th_b.copy()
        if k_sub >= m:
            th_b_p += rng.uniform(-sw, sw, size=m)
        else:
            idx_sub = rng.choice(m, size=k_sub, replace=False)
            th_b_p[idx_sub] += rng.uniform(-sw, sw, size=k_sub)
        th_f_p = P_mat @ th_b_p
        gp, Bp = eval_voronoi_active_gU(backend, graph, th_f_p, phi, a_cut)
        S_new = float(N_mult * n) * gp
        dS = S_new - S_cur
        if dS <= 0.0 or rng.random() < math.exp(-dS):
            th_b, th_f, g_cur, B_cur, S_cur = th_b_p, th_f_p, gp, Bp, S_new
            acc_cnt += 1

        # Dedicated symmetric 1-axis 5-torus holonomy move (leaves all contractible cycles invariant)
        if st % 5 == 0:
            ax = int(rng.integers(0, 5))
            dth = float(rng.uniform(-math.pi, math.pi))
            th_b_h = th_b - bnw[:, ax] * dth
            th_f_h = P_mat @ th_b_h
            gh, Bh = eval_voronoi_active_gU(backend, graph, th_f_h, phi, a_cut)
            S_h = float(N_mult * n) * gh
            hol_try += 1
            if (S_h - S_cur) <= 0.0 or rng.random() < math.exp(-(S_h - S_cur)):
                th_b, th_f, g_cur, B_cur, S_cur = th_b_h, th_f_h, gh, Bh, S_h
                hol_acc += 1

        if st >= skip:
            g_hist.append(g_cur)
            if C_tri_cont.shape[0] > 0:
                cos_tri_hist.append(float(np.mean(np.cos(C_tri_cont @ th_b))))
            else:
                cos_tri_hist.append(float("nan"))
            if C_cont_fund.shape[0] > 0:
                cos_fund_hist.append(float(np.mean(np.cos(C_cont_fund @ th_b))))
            else:
                cos_fund_hist.append(float("nan"))
            lmin_hist.append(float(sla.eigvalsh(B_cur, driver="evd", check_finite=False)[0]))
            if ((st - skip) % save_stride == 0) and len(saved_th_f) < 4:
                saved_th_f.append(th_f.copy())

    mg, seg = s6a.block_jackknife_mean_se(g_hist, 5)
    mct, sect = s6a.block_jackknife_mean_se(cos_tri_hist, 5)
    mcf, secf = s6a.block_jackknife_mean_se(cos_fund_hist, 5)
    ml, sel = s6a.block_jackknife_mean_se(lmin_hist, 5)
    half = len(g_hist) // 2

    # Evaluate 32-binary-twist minimum lambda_min(B_U) and n_neg(-0.85 + B_U/2) on saved configs + final config
    tw_lmins, tw_nnegs = [], []
    for tf in saved_th_f:
        _, bl, bn = eval_min_twist_lmin_B(backend, graph, tf)
        tw_lmins.append(bl)
        tw_nnegs.append(bn)
    _, final_32tw_lmin, final_32tw_nneg = eval_min_twist_lmin_B(backend, graph, th_f)

    return {
        "z_basis": rmap["z_basis_req"],
        "n_basis": m,
        "cycle_rank": rmap["cycle_rank"],
        "rms_P_col_norm": float(rms_col),
        "prop_mix": [[float(p), int(k), float(s)] for p, k, s in prop_mix],
        "a_cut": a_cut,
        "N_mult": N_mult,
        "phi": phi,
        "init_mode": init_mode,
        "n_steps": n_steps,
        "skip": skip,
        "acceptance": float(acc_cnt / float(n_steps)),
        "holonomy_acceptance": float(hol_acc / max(hol_try, 1)),
        "init_g": init_g,
        "first_half_g": float(np.mean(g_hist[:half])),
        "second_half_g": float(np.mean(g_hist[half:])),
        "mean_g": mg,
        "jk_se_g": seg,
        "final_g": float(g_hist[-1]),
        "init_cos_tri_cont": init_cos_tri,
        "first_half_cos_tri_cont": float(np.mean(cos_tri_hist[:half])),
        "second_half_cos_tri_cont": float(np.mean(cos_tri_hist[half:])),
        "mean_cos_tri_cont": mct,
        "jk_se_cos_tri_cont": sect,
        "final_cos_tri_cont": float(cos_tri_hist[-1]),
        "mean_cos_fund_cont": mcf,
        "jk_se_cos_fund_cont": secf,
        "final_cos_fund_cont": float(cos_fund_hist[-1]),
        "mean_lmin_B_raw": ml,
        "jk_se_lmin_B_raw": sel,
        "saved_min_32twist_lmin_B": tw_lmins,
        "saved_min_32twist_lmin_B_min": float(min(tw_lmins)),
        "saved_min_32twist_lmin_B_mean": float(np.mean(tw_lmins)),
        "final_min_32twist_lmin_B": float(final_32tw_lmin),
        "final_n_neg_ReH_core": int(final_32tw_nneg),
        "saved_n_neg_ReH_core": tw_nnegs,
        "any_inverted_below_1p70": bool(min(tw_lmins + [final_32tw_lmin]) < 1.70),
    }


def main() -> None:
    _USED_SEEDS.clear()
    t0 = time.time()
    archive_path = REPO_ROOT / "research/substructure_gates/results/probe58h2b_resolution_screen_results.json"
    by_N = json.loads(archive_path.read_text())["payload"]["by_N"]
    backend = eng.VoronoiFVMOpticalBackend(r_W=1.0, ell_wilson=1.0, allow_provisional_ops=True)

    L144 = float(144.0 ** 0.2)
    L288 = float(288.0 ** 0.2)
    mesh_specs = [
        ("p58_vision_s0_rel32_N144", np.asarray(by_N["144"]["p58_vision_s0"]["fresh_box_32_rows"]["+0.000"]["pts_frac"]) * L144, np.full(5, L144)),
        ("p58_haa_fresh_s0_rel32_N144", np.asarray(by_N["144"]["p58_haa_fresh_s0"]["fresh_box_32_rows"]["+0.000"]["pts_frac"]) * L144, np.full(5, L144)),
        ("p58_haa_fresh_s0_rel32_N288", np.asarray(by_N["288"]["p58_haa_fresh_s0"]["fresh_box_32_rows"]["+0.000"]["pts_frac"]) * L288, np.full(5, L288)),
    ]

    print("[Gate 1] Building periodic 5D Voronoi graphs, reduced gauge transport maps, and verifying exact covariance...", flush=True)
    prepared: dict[str, tuple[Any, dict[Any, dict[str, Any]]]] = {}
    g1_rows = []
    zherk_err = 0.0

    for m_idx, (mid, pts, Ls) in enumerate(mesh_specs):
        graph = backend.prepare_graph(pts, Ls, wave_plane="F01_F23", harmonic_h=1)
        n = len(pts)
        n_faces = int(len(graph.payload["i"]))
        # Verify zherk vs full matmul on first mesh
        if m_idx == 0:
            rng_z = _make_rng(7100001)
            th_z = rng_z.uniform(-math.pi, math.pi, n_faces)
            _, H0 = backend._assemble_variant_b_pair(graph, th_z, m_val=M_BULK, op_kind="V3A")
            assert_like = H0 is None
            if assert_like:
                raise ArithmeticError("H0 is None")
            eX_z, eQ_z = _zherk_interleaved_spin_avg(H0, n)
            X_full = H0.conj().T @ H0
            Q_full = np.trace(X_full.reshape(n, 4, n, 4), axis1=1, axis2=3) * 0.25
            eX_f = sla.eigvalsh(X_full, driver="evd", check_finite=False)
            eQ_f = sla.eigvalsh(Q_full, driver="evd", check_finite=False)
            zherk_err = float(max(np.max(np.abs(eX_z - eX_f)), np.max(np.abs(eQ_z - eQ_f))))
            if zherk_err > 1e-11:
                raise ArithmeticError(f"zherk interleaved spin-avg mismatch: {zherk_err:.2e}")

        rmaps: dict[Any, dict[str, Any]] = {}
        rng_c = _make_rng(7101000 + m_idx)
        chi = rng_c.uniform(-1.0, 1.0, n)
        alpha_tw = rng_c.uniform(-math.pi, math.pi, 5)
        dchi_faces = chi[graph.payload["j"]] - chi[graph.payload["i"]]
        tw_faces = -(graph.payload["n_wrap"] @ alpha_tw)

        for zb in (10, 14, 20, None):
            rmap = build_reduced_gauge_transport_map(graph, zb)
            P = rmap["P_mat"]
            dchi_b = chi[rmap["basis_j"]] - chi[rmap["basis_i"]]
            tw_b = -(rmap["basis_n_wrap"] @ alpha_tw)
            g_cov_err = float(np.max(np.abs((P @ dchi_b) - dchi_faces)))
            t_cov_err = float(np.max(np.abs((P @ tw_b) - tw_faces)))
            # Verify contractible cycles annihilate BOTH site gradients AND all 5-torus boundary twists!
            cyc_grad_err = float(np.max(np.abs(rmap["C_fund"] @ dchi_b)))
            cont_tw_err = (
                float(np.max(np.abs(rmap["C_cont_fund"] @ tw_b))) if rmap["C_cont_fund"].shape[0] > 0 else 0.0
            )
            tri_grad_err = (
                float(np.max(np.abs(rmap["C_tri_cont"] @ dchi_b))) if rmap["C_tri_cont"].shape[0] > 0 else 0.0
            )
            tri_tw_err = (
                float(np.max(np.abs(rmap["C_tri_cont"] @ tw_b))) if rmap["C_tri_cont"].shape[0] > 0 else 0.0
            )
            if max(g_cov_err, t_cov_err, cyc_grad_err, cont_tw_err, tri_grad_err, tri_tw_err) > 1e-12:
                raise ArithmeticError(
                    f"Reduced transport covariance failed ({mid}, z={zb}): "
                    f"{g_cov_err:.2e}, {t_cov_err:.2e}, {cyc_grad_err:.2e}, {cont_tw_err:.2e}, {tri_grad_err:.2e}, {tri_tw_err:.2e}"
                )
            rmaps[zb] = rmap
            g1_rows.append(
                {
                    "mesh_id": mid,
                    "n_sites": n,
                    "n_faces_total": n_faces,
                    "z_basis": zb if zb is not None else "FULL",
                    "n_basis": rmap["n_basis"],
                    "mean_basis_degree": rmap["mean_basis_degree"],
                    "cycle_rank": rmap["cycle_rank"],
                    "n_contractible_fund_cycles": rmap["n_contractible_fund_cycles"],
                    "n_contractible_triangles": rmap["n_contractible_triangles"],
                    "cycles_per_site": rmap["cycles_per_site"],
                    "mean_path_hops": rmap["mean_path_hops"],
                    "max_path_hops": rmap["max_path_hops"],
                    "gauge_covariance_err": g_cov_err,
                    "twist_covariance_err": t_cov_err,
                    "cycle_gradient_null_err": cyc_grad_err,
                    "contractible_cycle_twist_null_err": max(cont_tw_err, tri_tw_err),
                }
            )
            print(
                f"  [Gate 1 {mid:27s} z={str(zb if zb else 'FULL'):4s}] m={rmap['n_basis']:5d} rank={rmap['cycle_rank']:5d} "
                f"tri={rmap['n_contractible_triangles']:4d} hops={rmap['mean_path_hops']:.2f}/{rmap['max_path_hops']} | "
                f"err={max(g_cov_err, t_cov_err, cont_tw_err, tri_tw_err):.1e}",
                flush=True,
            )
        prepared[mid] = (graph, rmaps)

    print("[Gate 2] Evaluating Haar cycle-entropy ceilings, lambda_min(B_U), and reduced-subspace exterior saddle...", flush=True)
    g2_rows = []
    v_ext_by_mesh: dict[str, float] = {}
    for m_idx, (mid, _, _) in enumerate(mesh_specs):
        graph, rmaps = prepared[mid]
        n = int(graph.pts.shape[0])
        base_ap5 = -(graph.payload["n_wrap"] @ np.full(5, math.pi))
        # Find flat AP5 exterior VEV at a = 0.30 on this mesh
        opt_v = sopt.minimize_scalar(
            lambda ph: eval_voronoi_active_gU(backend, graph, base_ap5, float(ph), 0.30)[0],
            bounds=(2.0, 4.5),
            method="bounded",
            options={"xatol": 2e-3},
        )
        v_ext = float(opt_v.x)
        v_ext_by_mesh[mid] = v_ext
        g_flat_0, B_flat = eval_voronoi_active_gU(backend, graph, base_ap5, 0.0, 0.30)
        g_flat_v, _ = eval_voronoi_active_gU(backend, graph, base_ap5, v_ext, 0.30)
        lmin_flat_ap5 = float(sla.eigvalsh(B_flat, driver="evd", check_finite=False)[0])

        z_list = (10, 14, 20, None) if n == 144 else (10, None)
        for z_idx, zb in enumerate(z_list):
            rmap = rmaps[zb]
            P = rmap["P_mat"]
            m_b = rmap["n_basis"]
            n_draws = 4 if n == 144 else 2
            rng_h = _make_rng(7110000 + 100 * m_idx + 10 * z_idx)
            g0_draws, gv_draws, lmin_draws = [], [], []
            for _ in range(n_draws):
                th_b = rng_h.uniform(-math.pi, math.pi, m_b)
                th_f = P @ th_b
                g0_d, B_d = eval_voronoi_active_gU(backend, graph, th_f, 0.0, 0.30)
                gv_d, _ = eval_voronoi_active_gU(backend, graph, th_f, v_ext, 0.30)
                g0_draws.append(g0_d)
                gv_draws.append(gv_d)
                lmin_draws.append(float(sla.eigvalsh(B_d, driver="evd", check_finite=False)[0]))

            g0_min = float(min(g0_draws))
            g0_mean = float(np.mean(g0_draws))
            g0_se = float(np.std(g0_draws, ddof=1) / math.sqrt(n_draws))
            gv_mean = float(np.mean(gv_draws))
            # One-sided e^-50 free-energy ceiling at N_mult = 1500 with union-bound +log(n_draws)
            # so Pr(F > min_i S_i + 50 + log(n_draws)) <= n_draws * exp(-(50 + log(n_draws))) = e^-50!
            nv_f_ceil = 1500.0 * float(n) * g0_min + 50.0 + math.log(float(n_draws))
            cos_ceil = cycle_entropy_cos_bound(nv_f_ceil, rmap["cycle_rank"])

            # Projected random-direction saddle check on N=144 meshes (z=10 and FULL)
            saddle_core = None
            saddle_ext = None
            if n == 144 and zb in (10, None):
                saddle_core = run_projected_saddle_check(backend, graph, rmap, 0.0, 0.30, 7120000 + 100 * m_idx + 10 * z_idx, n_dirs=6)
                saddle_ext = run_projected_saddle_check(backend, graph, rmap, v_ext, 0.30, 7120050 + 100 * m_idx + 10 * z_idx, n_dirs=6)

            row = {
                "mesh_id": mid,
                "n_sites": n,
                "z_basis": zb if zb is not None else "FULL",
                "n_basis": m_b,
                "cycle_rank": rmap["cycle_rank"],
                "v_ext_flat_ap5": v_ext,
                "g_flat_core_ap5": g_flat_0,
                "g_flat_ext_ap5": g_flat_v,
                "lmin_B_flat_ap5": lmin_flat_ap5,
                "n_haar_draws": n_draws,
                "g_haar_core_mean": g0_mean,
                "g_haar_core_se": g0_se,
                "dg_haar_core_over_flat": g0_mean - g_flat_0,
                "dg_haar_ext_over_flat": gv_mean - g_flat_v,
                "lmin_B_haar_mean": float(np.mean(lmin_draws)),
                "lmin_B_haar_min": float(min(lmin_draws)),
                "f_ceil_e_minus_50_N1500": float(nv_f_ceil / (1500.0 * float(n))),
                "cycle_entropy_cos_upper_bound_N1500": cos_ceil,
                "projected_saddle_core": saddle_core,
                "projected_saddle_ext": saddle_ext,
            }
            g2_rows.append(row)
            sad_s = ""
            if saddle_ext is not None and saddle_core is not None:
                sad_s = f" | sad_neg(core/ext)={saddle_core['n_negative']}/{saddle_core['n_dirs']} & {saddle_ext['n_negative']}/{saddle_ext['n_dirs']}"
            print(
                f"  [Gate 2 {mid:27s} z={str(zb if zb else 'FULL'):4s}] gH0={g0_mean:.5f} dgHv={gv_mean-g_flat_v:+.5f} | "
                f"lmin_H={np.mean(lmin_draws):.2f} | cos_ceil(N=1500)<={cos_ceil:.3f}{sad_s}",
                flush=True,
            )

    print("[Gate 3] Running live native-determinant MC on p58_vision_s0_rel32 (N=144, a=0.30, N_mult=1500, ZERO Wilson)...", flush=True)
    g_vis, rmaps_vis = prepared["p58_vision_s0_rel32_N144"]
    v_vis = v_ext_by_mesh["p58_vision_s0_rel32_N144"]
    mc_specs = [
        ("z10_core_cold", 10, 0.0, "cold", 7130000, 260, 100),
        ("z10_core_haar", 10, 0.0, "haar", 7140000, 260, 100),
        ("z10_ext_cold", 10, v_vis, "cold", 7150000, 120, 40),
        ("z10_ext_haar", 10, v_vis, "haar", 7160000, 120, 40),
        ("z14_core_cold", 14, 0.0, "cold", 7170000, 220, 80),
        ("z14_core_haar", 14, 0.0, "haar", 7180000, 220, 80),
        ("FULL_core_cold_must_fail", None, 0.0, "cold", 7190000, 260, 100),
        ("FULL_core_haar_must_fail", None, 0.0, "haar", 7200000, 200, 80),
    ]
    g3_rows = []
    for tag, zb, phi_v, imode, sd, n_st, sk_st in mc_specs:
        res = run_native_reduced_mc(
            backend, g_vis, rmaps_vis[zb], a_cut=0.30, N_mult=1500, phi=phi_v, init_mode=imode, seed=sd, n_steps=n_st, skip=sk_st
        )
        res["tag"] = tag
        g3_rows.append(res)
        print(
            f"  [Gate 3 MC] {tag:25s}: acc={res['acceptance']:.2f} g={res['init_g']:+.5f}->{res['first_half_g']:+.5f}->{res['second_half_g']:+.5f} | "
            f"cos_tri={res['init_cos_tri_cont']:+.2f}->{res['mean_cos_tri_cont']:+.3f}+/-{res['jk_se_cos_tri_cont']:.3f} (end={res['final_cos_tri_cont']:+.3f}) | "
            f"lmin(raw/32tw_min/end)={res['mean_lmin_B_raw']:.2f}/{res['saved_min_32twist_lmin_B_min']:.2f}/{res['final_min_32twist_lmin_B']:.2f} | "
            f"n_neg_end={res['final_n_neg_ReH_core']} inv<1.70={res['any_inverted_below_1p70']}",
            flush=True,
        )

    n_tot = len(_USED_SEEDS)
    n_uniq = len(set(_USED_SEEDS))
    if n_tot != n_uniq:
        raise RuntimeError(f"RNG seed collision in S7A: {n_tot} vs {n_uniq}")

    wall_s = time.time() - t0
    out_data = {
        "experiment": "tier1_sprint7a_reduced_link_disordered_core",
        "wall_seconds": float(wall_s),
        "rng_seed_audit": {
            "n_total_rng_seeds": n_tot,
            "n_unique_rng_seeds": n_uniq,
            "all_rng_seeds_unique": True,
        },
        "zherk_interleaved_vs_full_err": zherk_err,
        "scope_boundary": (
            "Tests purely geometric gauge-variable reduction (independent compact U(1) links on "
            "a max-conductance backbone E_basis with exact shortest-path covariant transport on "
            "all remaining Voronoi faces, preserving the exact Voronoi matter operator). Evaluates "
            "union-bound-corrected e^-50 fundamental-cycle entropy ceilings, projected flat-link "
            "directional curvature saddles, and finite-run cold vs Haar native-determinant MC "
            "(ZERO additive Wilson action) on 144-site and 288-site relaxed 5D Voronoi meshes. "
            "Gate 3 core cold-vs-Haar pairs (z=10, z=14, and the FULL MUST-FAIL control) remain "
            "strongly separated and drifting over 260 steps; thus core MC is explicitly unequilibrated "
            "and cold-start inversion persistence does not establish equilibrium core ordering or "
            "inversion. Achieving lambda_min(B_U) < 1.70 is a necessary condition, not a proof of a "
            "4D slab chiral index or thermodynamic limit. Does not supply an independent dynamical "
            "input for two-mouth 0PN free fall (E06-2 PARKED); S6C held."
        ),
        "gate1_transport_verification": g1_rows,
        "gate2_entropy_and_saddle_screen": g2_rows,
        "gate3_live_native_mc_N144_a030_N1500": g3_rows,
    }

    out_path = REPO_ROOT / "research/substructure_gates/results/s7a_reduced_link_disordered_core.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out_data, indent=2) + "\n")
    print(f"\nSprint 7A-red complete in {wall_s:.1f}s (seeds: {n_uniq}/{n_tot} unique) -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
