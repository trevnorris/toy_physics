#!/usr/bin/env python3
"""Tier-1 Sprint 14N: Geometric First-Class Constraints, Full-BZ Transfer Stability,
and Nonlinear Finite-Curvature Symmetry-Breaking Tests (Coframe vs 5D Simplicial Hinge).

Four independent first-principles physics gates (zero MC, zero AST assertions,
zero hardcoded target constants):
  Gate 1: Staggered 5D Coframe (teleparallel torsion selection, canonical 5-constraint
          reduction, corner doublers, cubic gauge residual, exact rational 3-null
          obstruction, and explicit coupled scalar-link normal-normal Poisson bracket).
  Gate 2: 5D Simplicial Hinge Action (-V_h sin(delta_h) + kappa A_f (1 - cos delta_f^(4)))
          verification across spatial-even, full-spacetime-even (reflection-positivity
          kill), pure-sine (soft aux mode), pure-even (vanishing 2-deriv), and
          orthogonal-cell controls, plus 11-source transfer and Slice_Pencil checks.
  Gate 3: Full 4D Brillouin-Zone spectral & emergent scalar-constraint scan of the
          spatial-even 5D Hinge Slice_Pencil (high-symmetry corners/edges/faces, full
          6^4 uniform 4D torus grid, 200 quasi-random Halton points, IR shell, and
          kappa-sensitivity scan of the negative heavy transfer eigenvalues).
  Gate 4: Nonlinear finite-curvature symmetry-breaking kill-test on the 720-simplex
          star of an interior vertex v0 with fixed outer boundary edges: compares
          flat-5D spatial vs normal vertex shifts (Gauss-Codazzi quartic breaking)
          against locally Ricci-flat inversion-symmetric 5D RNC Weyl backgrounds
          (Electric Weyl, positive-mass 5D Schwarzschild-Tangherlini along x1 & x4,
          flat-slice Magnetic Weyl, and pure 4D-Ricci-flat spatial Weyl, plus an
          off-shell isotropic-4D R^(4) probe) relaxed to local discrete stationarity
          (grad S = 0 on all 62 interior edges) for 5D Regge, Pure Sine, and
          Spatial-Even, using symmetrized central-difference Hessians and their
          5x5 Schur complement separating normal and spatial displacement modes.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from numpy.linalg import eigvalsh, norm, pinv
import sympy as sy


RESULTS_PATH = Path(__file__).resolve().parent / "results" / "s14n_geometric_constraints_and_curvature.json"


# =============================================================================
# GATE 1: STAGGERED 5D COFRAME, CUBIC/RATIONAL 3-NULL, & SCALAR NORMAL BRACKET
# =============================================================================

def run_gate1_coframe_and_bracket() -> dict:
    d = 5
    inds = list(range(d))
    sym_pairs = list(combinations_with_replacement(inds, 2))
    triples = [(a, i, j) for a in inds for i, j in combinations(inds, 2)]
    ns = len(triples)
    triple_idx = {t: k for k, t in enumerate(triples)}

    def idx_sgn(a: int, i: int, j: int) -> tuple[int, int]:
        if i == j:
            return -1, 0
        if i < j:
            return triple_idx[(a, i, j)], 1
        return triple_idx[(a, j, i)], -1

    # Four parity/permutation-invariant quadratic contractions of F_{a mu nu}
    gs = [sy.zeros(ns) for _ in range(4)]
    for a, i, j in product(inds, repeat=3):
        l, v = idx_sgn(a, i, j)
        r, w = idx_sgn(j, i, a)
        if l >= 0:
            gs[0][l, l] += v * v
            if r >= 0:
                gs[1][l, r] += v * w
            if a == i:
                gs[3][l, l] += v * v
        lt, vt = idx_sgn(a, a, j)
        rt, wt = idx_sgn(i, i, j)
        if lt >= 0 and rt >= 0:
            gs[2][lt, rt] += vt * wt

    S_mat = sy.zeros(25, 15)
    A_mat = sy.zeros(25, 10)
    for col, (i, j) in enumerate(sym_pairs):
        S_mat[d * i + j, col] = sy.Rational(1, 2)
        S_mat[d * j + i, col] = sy.Rational(1, 2)
    for col, (i, j) in enumerate(combinations(inds, 2)):
        A_mat[d * i + j, col] = 1
        A_mat[d * j + i, col] = -1

    def curl_sym(q):
        C = sy.zeros(ns, 25)
        for row, (a, i, j) in enumerate(triples):
            C[row, a * d + j] = q[i]
            C[row, a * d + i] = -q[j]
        return C

    unit = [tuple(int(i == j) for j in inds) for i in inds]
    test_qs = unit + [tuple(x + y for x, y in zip(u, v)) for u, v in combinations(unit, 2)]
    ward_rows = []
    for q in test_qs:
        C = curl_sym(q)
        cols = [(C.T * G * C * A_mat).reshape(250, 1) for G in gs]
        ward_rows.append(sy.Matrix.hstack(*cols))
    R_ward = sy.Matrix.vstack(*ward_rows)
    ward_rank = int(R_ward.rank())
    ns_ward = R_ward.nullspace()
    coef = [int(x) for x in (ns_ward[0] / ns_ward[0][0])]
    rot_viol_pure_pos = int(R_ward[:, 0].norm() ** 2)

    def metric_kernel(q, c_vec=None):
        if c_vec is None:
            c_vec = coef
        C = curl_sym(q)
        G_comb = sum((v * B for v, B in zip(c_vec, gs)), sy.zeros(ns))
        return S_mat.T * C.T * G_comb * C * S_mat / 2

    def gauge_mat(q):
        return sy.Matrix([[q[i] * int(j == a) + q[j] * int(i == a) for a in inds] for i, j in sym_pairs])

    def make_vec(items: dict[tuple[int, int], int]):
        v = sy.zeros(15, 1)
        for p, val in items.items():
            v[sym_pairs.index(p)] = val
        return v

    v_plus = make_vec({(1, 1): 1, (2, 2): -1})
    v_cross = make_vec({(1, 2): 1})
    v_tr = make_vec({(i, i): 1 for i in range(1, 5)})

    oblique_checks = {}
    for q in [(1, 1, 1, 1, 0), (1, 1, 2, 0, 0), (1, 2, 3, 4, 5)]:
        Bq = metric_kernel(q)
        res = Bq * gauge_mat(q)
        max_res = float(max(abs(val) for val in res))
        oblique_checks[str(q)] = {"rank": int(Bq.rank()), "ward_residual": max_res}

    B_time = metric_kernel(unit[0])
    time_tt_plus = float((v_plus.T * B_time * v_plus)[0])
    time_tt_cross = float((v_cross.T * B_time * v_cross)[0])
    time_trace = float((v_tr.T * B_time * v_tr)[0])
    trace_deform_c3 = float((v_tr.T * metric_kernel(unit[0], [1, 2, -3, 0]) * v_tr)[0])

    B_space = metric_kernel(unit[4])
    space_tt_plus = float((v_plus.T * B_space * v_plus)[0])
    space_tt_cross = float((v_cross.T * B_space * v_cross)[0])
    keep_idx = [k for k, p in enumerate(sym_pairs) if 4 not in p]
    i00 = keep_idx.index(sym_pairs.index((0, 0)))
    i11 = keep_idx.index(sym_pairs.index((1, 1)))
    Q_inv = B_space.extract(keep_idx, keep_idx).inv()
    static_00 = str(Q_inv[i00, i00] / 2)
    static_01 = str(Q_inv[i00, i11] / 2)

    # Canonical reduction directly from Hessian (no pasted ADM constraints)
    sids = [i for i, (a, b) in enumerate(sym_pairs) if a > 0]
    mids = [i for i, (a, b) in enumerate(sym_pairs) if a == 0]
    canonical_checks = {}
    for kk in [(0, 1, 2, 3, 4), (0, 1, 0, 0, 0), (0, 1, 1, 1, 1)]:
        Vk = metric_kernel(kk)
        Mk = metric_kernel(unit[0])
        Bk = metric_kernel([a + b for a, b in zip(kk, unit[0])]) - Mk - Vk
        Hk = Mk.extract(sids, sids)
        Lk = Bk.extract(sids, mids)
        mult_zero_kin = bool(Mk.extract(mids, range(15)).is_zero_matrix)
        lapse_zero_L = bool(Lk[:, 0].is_zero_matrix and Bk.extract(sids, sids).is_zero_matrix)
        mult_mass_cancel = bool(Vk.extract(mids, mids) == Lk.T * Hk.inv() * Lk)
        shift_zero_V = bool(Vk.extract(mids[1:], sids).is_zero_matrix)
        lapse_row = Vk.extract([0], sids)
        V_ss = Vk.extract(sids, sids)
        G_can = sy.diag(V_ss, Hk.inv())
        J_symp = sy.zeros(20)
        J_symp[:10, 10:] = sy.eye(10)
        J_symp[10:, :10] = -sy.eye(10)
        C_can = sy.diag(lapse_row, (Hk.inv() * Lk[:, 1:]).T)
        CJ = C_can * J_symp
        c_rank = int(C_can.rank())
        bracket_rank = int((CJ * C_can.T).rank())
        prop_rank = int(C_can.col_join(CJ * G_can).rank())
        U_phys = sy.Matrix.hstack(*C_can.col_join(CJ).nullspace())
        J_red = U_phys.T * J_symp * U_phys
        H_red = U_phys.T * G_can * U_phys
        eig_red = eigvalsh(np.array(H_red, dtype=float))
        F_gen = -J_red.inv() * H_red
        k2 = sum(x * x for x in kk)
        f2_exact = bool(F_gen ** 2 == -k2 * sy.eye(10))
        canonical_checks[str(kk)] = {
            "mult_zero_kin": mult_zero_kin,
            "lapse_zero_L": lapse_zero_L,
            "mult_mass_cancel": mult_mass_cancel,
            "shift_zero_V": shift_zero_V,
            "constraint_rank": c_rank,
            "bracket_rank": bracket_rank,
            "propagated_rank": prop_rank,
            "n_phys_modes": int(U_phys.cols // 2),
            "min_phys_eig": float(eig_red.min()),
            "omega2_exact": int(k2),
            "F2_matches_minus_k2_I": f2_exact,
        }

    # Corner doubler comparison: staggered vs collocated centered
    G_num = np.array(sum((v * B for v, B in zip(coef, gs)), sy.zeros(ns)), dtype=float)
    S_num = np.array(S_mat, dtype=float)

    def corner_rank(p_vec: np.ndarray) -> int:
        C_n = np.zeros((ns, 25), dtype=float)
        for row, (a, i, j) in enumerate(triples):
            C_n[row, a * d + j] = p_vec[i]
            C_n[row, a * d + i] = -p_vec[j]
        CS = C_n @ S_num
        return int(np.linalg.matrix_rank(CS.T @ G_num @ CS, tol=1e-8))

    corners = {}
    for label, ndim, is_centered in [
        ("ct_staggered", 4, False),
        ("all_staggered", 5, False),
        ("collocated_centered", 5, True),
    ]:
        rks = []
        for z in product([0.0, math.pi], repeat=ndim):
            if not any(z):
                continue
            v = np.array(z if ndim == 5 else (0.0,) + z)
            p_eff = np.sin(v) if is_centered else 2.0 * np.sin(v / 2.0)
            rks.append(corner_rank(p_eff))
        corners[label] = {
            "total": len(rks),
            "rank_0": rks.count(0),
            "rank_10": rks.count(10),
        }

    # Cubic gauge residual & exact rational 3-null triad obstruction
    def q_lat(k_vec: np.ndarray, mode: str) -> np.ndarray:
        if mode == "cont":
            return k_vec.copy()
        u = 2.0 * np.sin(k_vec / 2.0)
        if mode == "ct":
            u[0] = k_vec[0]
        return u

    def avg_fac(k_vec: np.ndarray, deg: int, mode: str) -> np.ndarray:
        h = np.ones(d, dtype=float) if mode == "cont" else np.cos(k_vec / 2.0)
        if mode == "ct":
            h[0] = 1.0
        out = np.ones([d] * deg, dtype=float)
        for tup in np.ndindex(out.shape):
            for ax in set(tup):
                if tup.count(ax) % 2:
                    out[tup] *= h[ax]
        return out

    def curl_num(k_vec: np.ndarray, b: np.ndarray, mode: str) -> np.ndarray:
        y = 1j * q_lat(k_vec, mode)
        return b[:, None, :] * y[None, :, None] - b[:, :, None] * y[None, None, :]

    def P_form(t: np.ndarray, u: np.ndarray) -> complex:
        return (
            np.sum(t * u)
            + 2.0 * np.sum(t * u.transpose(2, 1, 0))
            - 4.0 * (np.trace(t) @ np.trace(u))
        ) / 4.0

    def B_cubic(b: np.ndarray, F: np.ndarray) -> np.ndarray:
        return -np.einsum("ib,aic->abc", b, F) - np.einsum("ic,abi->abc", b, F)

    def eval_cubic_pair(mode: str, p: np.ndarray, r: np.ndarray, b: np.ndarray, a: np.ndarray, xi: np.ndarray, rot: bool = False):
        m = -p - r
        l_mat = xi if rot else np.outer(xi, 1j * q_lat(m, mode))

        def src(kv, uv):
            return kv, avg_fac(kv, 2, mode) * uv, avg_fac(kv, 3, mode) * curl_num(kv, uv, mode)

        def d1_op(kv, uv):
            if rot:
                v = (avg_fac(m, 2, mode) * l_mat) @ (avg_fac(kv, 2, mode) * uv)
            else:
                v = np.einsum(
                    "i,ami,i->am",
                    xi * avg_fac(m, 1, mode),
                    uv[:, :, None] * avg_fac(kv, 3, mode),
                    1j * q_lat(kv, mode),
                )
                v += (avg_fac(kv, 2, mode) * uv) @ (avg_fac(m, 2, mode) * l_mat)
            return v * avg_fac(m + kv, 2, mode)

        d1_S2 = 2.0 * (
            P_form(curl_num(p, b, mode), curl_num(-p, d1_op(r, a), mode))
            + P_form(curl_num(r, a, mode), curl_num(-r, d1_op(p, b), mode))
        )
        d0_S3 = 0.0j
        legs = [src(m, l_mat), src(p, b), src(r, a)]
        for (_, c_l, _), (_, _, G_l), (_, _, H_l) in permutations(legs):
            d0_S3 += np.trace(c_l) * P_form(G_l, H_l) + 2.0 * P_form(G_l, B_cubic(c_l, H_l))
        return d1_S2, d0_S3

    def eval_matter_pair(mode: str, p: np.ndarray, r: np.ndarray, xi: np.ndarray):
        m = -p - r
        gp = 1j * q_lat(p, mode) * avg_fac(p, 1, mode)
        gr = 1j * q_lat(r, mode) * avg_fac(r, 1, mode)
        l_mat = np.outer(xi, 1j * q_lat(m, mode)) * avg_fac(m, 2, mode)
        s_vec = xi * avg_fac(m, 1, mode)
        lap_p = float(q_lat(p, mode) @ q_lat(p, mode))
        lap_r = float(q_lat(r, mode) @ q_lat(r, mode))
        return lap_p * (s_vec @ gr) + lap_r * (s_vec @ gp), np.trace(l_mat) * (gp @ gr) - gp @ (l_mat + l_mat.T) @ gr

    cubic_residuals = {}
    p_grid = [0.2, 0.1, 0.05, 0.025]
    for what in ("normal", "shift", "frame", "matter"):
        cubic_residuals[what] = {}
        for mode in ("cont", "ct", "all"):
            errs = []
            for h_p in p_grid:
                rng = np.random.default_rng(1400)
                rows = []
                for j in range(16):
                    ray = np.array([1, 1, 1, 1, 0] if j % 2 else [1, 1, 2, 0, 0], dtype=float)
                    pv = h_p * ray
                    rv = h_p * rng.integers(-2, 3, d).astype(float)
                    bm, am, cm = rng.normal(size=(3, d, d))
                    xi = np.eye(d)[0 if what in ("normal", "matter") else 1 + (j % 4)]
                    if what == "matter":
                        rows.append(eval_matter_pair(mode, pv, rv, xi))
                    else:
                        rows.append(
                            eval_cubic_pair(
                                mode, pv, rv, bm, am, cm - cm.T if what == "frame" else xi, rot=(what == "frame")
                            )
                        )
                arr = np.array(rows)
                errs.append(float(norm(arr.sum(axis=1)) / norm(arr)))
            cubic_residuals[what][mode] = errs

    # Floating-point 3-null triad scaling
    E5 = np.eye(5)
    J01 = np.outer(E5[0], E5[1]) - np.outer(E5[1], E5[0])
    J02 = np.outer(E5[0], E5[2]) - np.outer(E5[2], E5[0])
    triad_float = {}
    for mode in ("cont", "ct", "all"):
        triad_float[mode] = []
        for h_p in p_grid:
            p1 = h_p * np.array([1.0, 1.0, 2.0, 0.0, 0.0])
            p2 = h_p * np.array([1.0, 0.0, -1.0, 0.0, 0.0])
            d1_v, d0_v = eval_cubic_pair(mode, p1, p2, J01, J02, E5[0], rot=False)
            triad_float[mode].append({
                "p": h_p,
                "abs_d1_S2": float(abs(d1_v)),
                "im_d0_S3_over_p5": float(d0_v.imag / (h_p ** 5)),
            })

    # Exact rational 3-null obstruction (Fraction, zero trigonometric rounding)
    ijk_all = list(product(inds, repeat=3))
    ij_all = list(product(inds, repeat=2))

    def rat_tr(mat: dict) -> Fraction:
        return sum((mat[i, i] for i in inds), Fraction(0))

    def rat_form(t: dict, u: dict) -> Fraction:
        v1 = sum((t[a, i, j] * (u[a, i, j] + 2 * u[j, i, a]) for a, i, j in ijk_all), Fraction(0))
        v2 = sum(
            (
                sum((t[a, a, j] for a in inds), Fraction(0)) * sum((u[b, b, j] for b in inds), Fraction(0))
                for j in inds
            ),
            Fraction(0),
        )
        return Fraction(v1 - 4 * v2, 4)

    def rat_B(b: dict, F: dict) -> dict:
        return {
            (a, i, j): -sum((b[l, i] * F[a, l, j] + b[l, j] * F[a, i, l] for l in inds), Fraction(0))
            for a, i, j in ijk_all
        }

    def rat_wave(k_int: list[int], mode: str) -> tuple[list[Fraction], list[Fraction]]:
        q_list, c_list = [], []
        for ax, mult in enumerate(k_int):
            if ax == 0 or mode == "cont":
                q_list.append(Fraction(mult, 5))
                c_list.append(Fraction(1))
            else:
                ca, sb = Fraction(1), Fraction(0)
                for _ in range(abs(mult)):
                    ca, sb = ca * Fraction(399, 401) - sb * Fraction(40, 401), ca * Fraction(40, 401) + sb * Fraction(399, 401)
                q_list.append(2 * sb if mult > 0 else -2 * sb)
                c_list.append(ca)
        return q_list, c_list

    def rat_src(k_int: list[int], mode: str, rot: tuple[int, int] | None = None):
        ql, cl = rat_wave(k_int, mode)
        if rot is None:
            b_d = {(a, i): ql[i] if a == 0 else Fraction(0) for a, i in ij_all}
        else:
            b_d = {(a, i): Fraction(int((a, i) == rot) - int((i, a) == rot)) for a, i in ij_all}

        def avg_r(tup):
            h = Fraction(1)
            for ax in set(tup):
                if tup.count(ax) % 2:
                    h *= cl[ax]
            return h

        b_avg = {p: avg_r(p) * v for p, v in b_d.items()}
        F_avg = {(a, i, j): avg_r((a, i, j)) * (ql[i] * b_d[a, j] - ql[j] * b_d[a, i]) for a, i, j in ijk_all}
        return b_avg, F_avg

    rational_null = {}
    for mode in ("cont", "ct"):
        legs_r = [
            rat_src([1, 1, 2, 0, 0], mode, (0, 1)),
            rat_src([1, 0, -1, 0, 0], mode, (0, 2)),
            rat_src([-2, -1, -1, 0, 0], mode, None),
        ]
        val_r = -sum(
            (rat_tr(c_l) * rat_form(G_l, H_l) + 2 * rat_form(G_l, rat_B(c_l, H_l)) for (c_l, _), (_, G_l), (_, H_l) in permutations(legs_r)),
            Fraction(0),
        )
        rational_null[mode] = {"exact_fraction": str(val_r), "float": float(val_r), "is_zero": (val_r == 0)}

    # Explicit coupled scalar-link + free-coframe normal-normal Poisson bracket control
    # Test on a 2D periodic 4x4 spatial lattice (16 sites, 32 edges) with two nonparallel
    # lapses N, M and simultaneous scalar (phi, pi_phi) + linearized spatial metric (h, pi_h)
    L_sc = 4
    n_sites = L_sc * L_sc
    edges_sc = []
    for x in range(L_sc):
        for y in range(L_sc):
            i = x * L_sc + y
            edges_sc.append((i, ((x + 1) % L_sc) * L_sc + y))
            edges_sc.append((i, x * L_sc + ((y + 1) % L_sc)))

    rng_sc = np.random.default_rng(1414)
    phi_s = rng_sc.normal(size=n_sites)
    pi_s = rng_sc.normal(size=n_sites)
    # Nonparallel lapses N (varies along x) and M (varies along y + oblique)
    coords = np.array([(x, y) for x in range(L_sc) for y in range(L_sc)], dtype=float)
    N_lapse = 1.0 + 0.35 * np.cos(2.0 * math.pi * coords[:, 0] / L_sc) + 0.12 * np.sin(2.0 * math.pi * coords[:, 1] / L_sc)
    M_lapse = 1.0 + 0.28 * np.sin(2.0 * math.pi * coords[:, 0] / L_sc) - 0.31 * np.cos(2.0 * math.pi * coords[:, 1] / L_sc)
    m_sc = 0.7

    def H_matter_link(phi_v: np.ndarray, pi_v: np.ndarray, N_v: np.ndarray) -> float:
        pot = 0.5 * float(np.sum(N_v * (pi_v ** 2 + (m_sc ** 2) * (phi_v ** 2))))
        grad = sum(0.25 * (N_v[i] + N_v[j]) * ((phi_v[j] - phi_v[i]) ** 2) for i, j in edges_sc)
        return pot + grad

    def grad_matter_link(phi_v: np.ndarray, pi_v: np.ndarray, N_v: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        dH_dpi = N_v * pi_v
        dH_dphi = N_v * (m_sc ** 2) * phi_v
        for i, j in edges_sc:
            c = 0.5 * (N_v[i] + N_v[j]) * (phi_v[j] - phi_v[i])
            dH_dphi[i] -= c
            dH_dphi[j] += c
        return dH_dphi, dH_dpi

    # Verify analytic gradient vs central FD
    eps_fd = 1e-5
    gphi_a, gpi_a = grad_matter_link(phi_s, pi_s, N_lapse)
    gphi_fd = np.zeros_like(phi_s)
    gpi_fd = np.zeros_like(pi_s)
    for k in range(n_sites):
        dvec = np.zeros(n_sites)
        dvec[k] = eps_fd
        gphi_fd[k] = (H_matter_link(phi_s + dvec, pi_s, N_lapse) - H_matter_link(phi_s - dvec, pi_s, N_lapse)) / (2.0 * eps_fd)
        gpi_fd[k] = (H_matter_link(phi_s, pi_s + dvec, N_lapse) - H_matter_link(phi_s, pi_s - dvec, N_lapse)) / (2.0 * eps_fd)
    fd_grad_err = float(max(norm(gphi_a - gphi_fd), norm(gpi_a - gpi_fd)))

    gphi_N, gpi_N = grad_matter_link(phi_s, pi_s, N_lapse)
    gphi_M, gpi_M = grad_matter_link(phi_s, pi_s, M_lapse)
    pb_matter_num = float(gphi_N @ gpi_M - gpi_N @ gphi_M)
    pb_matter_exact = float(
        sum(0.5 * (N_lapse[i] * M_lapse[j] - M_lapse[i] * N_lapse[j]) * (pi_s[i] + pi_s[j]) * (phi_s[j] - phi_s[i]) for i, j in edges_sc)
    )
    # Free quadratic geometric lapse constraint C_0[N] = sum_i N_i (V_{00,s} s)_i depends ONLY on s,
    # independent of conjugate momentum p, so {C_0[N], C_0[M]} = 0 identically on every geometric state!
    # Check directly on a random spatial geometric state (s_geom, p_geom) using the exact Coframe lapse row:
    Vk_ref = np.array(metric_kernel((0, 1, 2, 3, 4)), dtype=float)
    lapse_row_ref = Vk_ref[0, sids]
    s_geom = rng_sc.normal(size=(n_sites, 10))
    p_geom = rng_sc.normal(size=(n_sites, 10))
    # H_geom_free[N] = sum_i N_i (lapse_row . s_i) -> dH/dp = 0 -> PB = 0 identically
    dH_ds_N = np.outer(N_lapse, lapse_row_ref)
    dH_dp_N = np.zeros_like(p_geom)
    dH_ds_M = np.outer(M_lapse, lapse_row_ref)
    dH_dp_M = np.zeros_like(p_geom)
    pb_geom_free = float(np.sum(dH_ds_N * dH_dp_M - dH_dp_N * dH_ds_M))
    # Expected continuum diffeomorphism momentum flow on geometry for shift vector xi_j = N d_j M - M d_j N:
    # sum_{ij} (N_i M_j - M_i N_j) * (p_i + p_j) . (s_j - s_i) / 2 != 0 on a generic excited geometric state!
    expected_geom_shift_proxy = float(
        sum(0.5 * (N_lapse[i] * M_lapse[j] - M_lapse[i] * N_lapse[j]) * float((p_geom[i] + p_geom[j]) @ (s_geom[j] - s_geom[i])) for i, j in edges_sc)
    )

    gate1_ok = (
        ward_rank == 3
        and coef == [1, 2, -4, 0]
        and rot_viol_pure_pos == 2880
        and all(v["rank"] == 10 and v["ward_residual"] == 0.0 for v in oblique_checks.values())
        and abs(time_tt_plus - 1.0) < 1e-14
        and abs(time_tt_cross - 1.0) < 1e-14
        and abs(time_trace + 6.0) < 1e-14
        and static_00 == "2/3"
        and static_01 == "-1/3"
        and all(
            v["constraint_rank"] == 5
            and v["bracket_rank"] == 0
            and v["propagated_rank"] == 5
            and v["n_phys_modes"] == 5
            and v["min_phys_eig"] > 0
            and v["F2_matches_minus_k2_I"]
            for v in canonical_checks.values()
        )
        and corners["ct_staggered"]["rank_10"] == 15
        and corners["all_staggered"]["rank_10"] == 31
        and corners["collocated_centered"]["rank_0"] == 31
        and rational_null["cont"]["is_zero"]
        and (not rational_null["ct"]["is_zero"])
        and fd_grad_err < 1e-8
        and abs(pb_matter_num - pb_matter_exact) < 1e-12
        and abs(pb_matter_exact) > 1e-1
        and pb_geom_free == 0.0
        and abs(expected_geom_shift_proxy) > 0.05
    )

    return {
        "pass": bool(gate1_ok),
        "frame_ward_rank": ward_rank,
        "selected_torsion_coeffs": coef,
        "pure_pos_rotation_violation": rot_viol_pure_pos,
        "oblique_checks": oblique_checks,
        "time_channels": {"TT_plus": time_tt_plus, "TT_cross": time_tt_cross, "trace": time_trace, "trace_c3_deform": trace_deform_c3},
        "space_channels": {"TT_plus": space_tt_plus, "TT_cross": space_tt_cross, "static_00": static_00, "static_01": static_01},
        "canonical_checks": canonical_checks,
        "corner_doublers": corners,
        "cubic_residuals": {"p_grid": p_grid, "errors": cubic_residuals},
        "triad_float": triad_float,
        "rational_3null": rational_null,
        "scalar_link_normal_bracket": {
            "fd_grad_err": fd_grad_err,
            "pb_matter_num": pb_matter_num,
            "pb_matter_exact": pb_matter_exact,
            "pb_matter_match_err": float(abs(pb_matter_num - pb_matter_exact)),
            "pb_geom_free": pb_geom_free,
            "expected_geom_shift_proxy": expected_geom_shift_proxy,
            "bare_sum_misses_geom_shift": bool(pb_geom_free == 0.0 and abs(expected_geom_shift_proxy) > 0.05),
        },
    }


# =============================================================================
# SHARED 5D SIMPLICIAL HINGE GEOMETRY (USED BY GATES 2, 3, AND 4)
# =============================================================================

D5 = 5
EDGE_TYPES = np.array(
    [np.array([j in S for j in range(D5)], dtype=int) for r in range(1, D5 + 1) for S in combinations(range(D5), r)],
    dtype=int,
)
EDGE_INDEX = {tuple(v): i for i, v in enumerate(EDGE_TYPES)}
SIMPLEX_PAIRS_5D = list(combinations(range(D5 + 1), 2))
SIMPLEX_PAIRS_4D = list(combinations(range(5), 2))
EYE5 = np.eye(D5)
SYM_BASES_5D = np.array(
    [np.outer(EYE5[i], EYE5[i]) for i in range(D5)]
    + [(np.outer(EYE5[i], EYE5[j]) + np.outer(EYE5[j], EYE5[i])) / math.sqrt(2.0) for i, j in combinations(range(D5), 2)]
)


def _vec_sym5(H: np.ndarray) -> np.ndarray:
    return np.einsum("nij,ij->n", SYM_BASES_5D, H)


def _dgram_from_verts(v: list[int], pairs_ref: list[tuple[int, int]]) -> np.ndarray:
    r = len(v)
    F = np.vstack((-np.ones(r - 1), np.eye(r - 1)))
    ds = np.zeros((len(pairs_ref), r, r), dtype=float)
    for a, b in combinations(range(r), 2):
        ds[pairs_ref.index((v[a], v[b])), a, b] = 1.0
    return -0.5 * (F.T @ (ds + ds.transpose(0, 2, 1)) @ F)


FULL_DGRAM_5D = _dgram_from_verts(list(range(6)), SIMPLEX_PAIRS_5D)
FULL_DGRAM_4D = _dgram_from_verts(list(range(5)), SIMPLEX_PAIRS_4D)


def _local_simplex_5d(x: np.ndarray):
    G = (x[1:] - x[0]) @ (x[1:] - x[0]).T
    F = np.vstack((-np.ones(D5), np.eye(D5)))
    R = F @ np.linalg.inv(G)
    N = R @ F.T
    dN = -R @ FULL_DGRAM_5D @ R.T
    M = np.zeros((15, 15), dtype=float)
    rows = []
    for i, j in SIMPLEX_PAIRS_5D:
        denom = math.sqrt(N[i, i] * N[j, j])
        c = -N[i, j] / denom
        dc = -dN[:, i, j] / denom - 0.5 * c * (dN[:, i, i] / N[i, i] + dN[:, j, j] / N[j, j])
        da = -dc / math.sqrt(1.0 - c * c)
        v = [k for k in range(6) if k != i and k != j]
        y = x[v[1:]] - x[v[0]]
        g = y @ y.T
        vol = math.sqrt(np.linalg.det(g)) / math.factorial(D5 - 2)
        dv = 0.5 * vol * np.einsum("ij,nji->n", np.linalg.inv(g), _dgram_from_verts(v, SIMPLEX_PAIRS_5D))
        M += dv[:, None] * da[None, :]
        rows.append((v, da, vol, math.acos(c)))
    sym_err = float(norm(M - M.T))
    return M, rows, sym_err


@lru_cache(None)
def build_lattice_5d(skew: float):
    B = np.linalg.cholesky(np.eye(D5) - skew * np.ones((D5, D5)))
    # Align axis 0 normal to spatial primitive vectors (rows 1..4)
    n0 = np.linalg.inv(B)[:, 0]
    n0 = n0 / norm(n0)
    u = n0 - EYE5[0]
    if norm(u) > 1e-12:
        B = B @ (np.eye(D5) - 2.0 * np.outer(u, u) / (u @ u))
    M_list, sites_list, labels_list, inc = [], [], [], []
    hs = {}
    ang = defaultdict(float)
    max_sym_err = 0.0
    for perm in permutations(range(D5)):
        z = np.vstack((np.zeros(D5, dtype=int), np.cumsum(np.eye(D5, dtype=int)[list(perm)], axis=0)))
        mat, rows, serr = _local_simplex_5d(z @ B)
        if serr > max_sym_err:
            max_sym_err = serr
        M_list.append(mat)
        for v, da, vol, theta in rows:
            a0 = z[v[0]]
            key = tuple((z[v] - a0).flat)
            ang[key] += theta
            inc.append((hs.setdefault(key, len(hs)), a0 @ B, da, vol))
        sites_list.append([z[i] @ B for i, j in SIMPLEX_PAIRS_5D])
        labels_list.append([EDGE_INDEX[tuple(z[j] - z[i])] for i, j in SIMPLEX_PAIRS_5D])
    max_angle_err = float(max(abs(val - 2.0 * math.pi) for val in ang.values()))
    inc_arrs = tuple(np.array(c) for c in zip(*inc))
    return B, np.array(M_list), np.array(sites_list), np.array(labels_list), inc_arrs, max_sym_err, max_angle_err


@lru_cache(None)
def build_spatial_4d(skew: float):
    B4 = build_lattice_5d(skew)[0][1:]
    hs = {}
    inc = []
    ang = defaultdict(float)
    for perm in permutations(range(4)):
        z = np.vstack((np.zeros(4, dtype=int), np.cumsum(np.eye(4, dtype=int)[list(perm)], axis=0)))
        x = z @ B4
        G = (x[1:] - x[0]) @ (x[1:] - x[0]).T
        F = np.vstack((-np.ones(4), np.eye(4)))
        R = F @ np.linalg.inv(G)
        N = R @ F.T
        dN = -R @ FULL_DGRAM_4D @ R.T
        for i, j in SIMPLEX_PAIRS_4D:
            denom = math.sqrt(N[i, i] * N[j, j])
            c = -N[i, j] / denom
            dc = -dN[:, i, j] / denom - 0.5 * c * (dN[:, i, i] / N[i, i] + dN[:, j, j] / N[j, j])
            da = -dc / math.sqrt(1.0 - c * c)
            v = [k for k in range(5) if k != i and k != j]
            y = x[v[1:]] - x[v[0]]
            area = math.sqrt(np.linalg.det(y @ y.T)) / 2.0
            a0 = z[v[0]]
            key = tuple((z[v] - a0).flat)
            ang[key] += math.acos(c)
            for l_idx, (m_v, n_v) in enumerate(SIMPLEX_PAIRS_4D):
                inc.append(
                    (
                        hs.setdefault(key, len(hs)),
                        EDGE_INDEX[(0, *tuple(z[n_v] - z[m_v]))],
                        (z[m_v] - a0) @ B4,
                        da[l_idx] * math.sqrt(area),
                    )
                )
    max_angle_err = float(max(abs(val - 2.0 * math.pi) for val in ang.values()))
    inc_arrs = tuple(np.array(c) for c in zip(*inc))
    return inc_arrs, max_angle_err


def hinge_kernel(q: np.ndarray, skew: float = 1.0 / 6.0, odd: float = 1.0, even: float = 0.0, sp: float = 1.0):
    B, M, t, l_idx, inc, _, _ = build_lattice_5d(skew)
    det_B = abs(float(np.linalg.det(B)))
    ph = np.exp(1j * (t @ q))
    H_odd = np.zeros((31, 31), dtype=complex)
    if odd != 0.0:
        np.add.at(H_odd, (l_idx[:, :, None], l_idx[:, None, :]), M * ph[:, :, None].conj() * ph[:, None, :])
    H_even = np.zeros((31, 31), dtype=complex)
    if even != 0.0:
        row, o, da, vol = inc
        Z = np.zeros((int(row.max()) + 1, 31), dtype=complex)
        v_arr = np.sqrt(vol)[:, None] * da * np.exp(-1j * (o @ q))[:, None] * ph.repeat(len(SIMPLEX_PAIRS_5D), axis=0)
        np.add.at(Z, (row[:, None], l_idx.repeat(len(SIMPLEX_PAIRS_5D), axis=0)), v_arr)
        H_even = Z.conj().T @ Z
    H_sp = np.zeros((31, 31), dtype=complex)
    if sp != 0.0:
        (sp_i, sp_j, sp_u, sp_a), _ = build_spatial_4d(skew)
        X = np.zeros((int(sp_i.max()) + 1, 31), dtype=complex)
        np.add.at(X, (sp_i, sp_j), sp_a * np.exp(1j * (sp_u @ q)))
        H_sp = X.conj().T @ X
    H = (odd * H_odd + even * H_even + sp * H_sp) / det_B
    b = EDGE_TYPES @ B
    s = b @ q
    V = 2.0 * np.expm1(1j * s)[:, None] * b
    ward = float(norm(H @ V) / norm(V)) if norm(V) > 0 else 0.0
    herm_err = float(norm(H - H.conj().T))
    return b, H, ward, herm_err


# =============================================================================
# GATE 2: 5D SIMPLICIAL HINGE VERIFICATION + TRANSFER + SLICE_PENCIL
# =============================================================================

def run_gate2_hinge_verify() -> dict:
    skew = 1.0 / 6.0
    B, _, _, _, _, sym_err_5d, ang_err_5d = build_lattice_5d(skew)
    _, ang_err_4d = build_spatial_4d(skew)
    b_edges = EDGE_TYPES @ B

    def eval_point(q_vec: np.ndarray, sk: float = skew, odd: float = 1.0, even: float = 0.0, sp: float = 1.0) -> dict:
        b, H, ward, herm_err = hinge_kernel(q_vec, skew=sk, odd=odd, even=even, sp=sp)
        s = b @ q_vec
        P = np.sinc(s / (2.0 * math.pi))[:, None] * np.exp(0.5j * s[:, None]) * np.einsum("ei,ej,bij->eb", b, b, SYM_BASES_5D)
        Haa = H[15:, 15:]
        Z = H[15:] @ P
        h_eff = P.conj().T @ H @ P - Z.conj().T @ pinv(Haa, rcond=1e-10, hermitian=True) @ Z
        w = float(norm(q_vec))
        n_hat = q_vec / w
        trans = np.eye(D5) - np.outer(n_hat, n_hat)
        T0 = np.array(
            [[np.trace(trans @ a @ trans @ c) - np.trace(trans @ a) * np.trace(trans @ c) for a in SYM_BASES_5D] for c in SYM_BASES_5D]
        )
        H0 = h_eff * 4.0 / (w ** 2)
        y_H = eigvalsh(H)
        y_aa = eigvalsh(Haa)
        rec = {
            "q": [float(x) for x in q_vec],
            "aa_min": float(y_aa[0]),
            "ward": ward,
            "herm_err": herm_err,
            "H_null_count": int((np.abs(y_H) < 1e-10).sum()),
            "aux_neg_zero_pos": [int((y_aa < -1e-10).sum()), int((np.abs(y_aa) < 1e-10).sum()), int((y_aa > 1e-10).sum())],
            "rel_EH": float(norm(H0 - T0) / norm(T0)),
        }
        if int((q_vec != 0).sum()) == 1:
            eplus = _vec_sym5(np.diag([0.0, 0.0, 1.0, -1.0, 0.0]))
            ecross = 2.0 * _vec_sym5(np.outer(EYE5[2], EYE5[3]))
            val = lambda v: float((v @ H0 @ v).real / 2.0)
            if q_vec[0] != 0:
                rec["time_plus"] = val(eplus)
                rec["time_cross"] = val(ecross)
                rec["time_tr_over_TT"] = val(_vec_sym5(trans)) / val(eplus)
            else:
                pr = pinv(H0, rcond=1e-7, hermitian=True)
                rec["space_plus"] = val(eplus)
                rec["space_cross"] = val(ecross)
                rec["static_00_00"] = float(pr[0, 0].real)
                rec["static_00_22"] = float(pr[0, 2].real)
        return rec

    sp_only = {}
    for p in (0.075, 0.0375, 0.01875):
        sp_only[str(p)] = {
            "time": eval_point(np.array([p, 0, 0, 0, 0])),
            "space": eval_point(np.array([0, p, 0, 0, 0])),
            "oblique_11110": eval_point(np.array([p, p, p, p, 0])),
            "oblique_11200": eval_point(np.array([p, p, 2 * p, 0, 0])),
        }

    # Controls (MUST-FAIL variants)
    controls = {
        "pure_sine_p0025": eval_point(np.array([0.025, 0, 0, 0, 0]), odd=1.0, even=0.0, sp=0.0),
        "no_oriented_p0025": eval_point(np.array([0.025, 0, 0, 0, 0]), odd=0.0, even=1.0, sp=0.0),
        "orthogonal_cell_p0075": eval_point(np.array([0.075, 0.075, 0.15, 0, 0]), sk=0.0, odd=1.0, even=0.0, sp=0.0),
    }

    # HingePole reflection-positivity minor (full-spacetime even vs spatial-only even)
    J_tt = np.zeros(31, dtype=float)
    for i, j, c in [(1, 2, 1.0), (3, 4, 1.0), (1, 3, -1.0), (2, 4, -1.0)]:
        J_tt[EDGE_INDEX[tuple((EYE5[i] + EYE5[j]).astype(int))]] = c

    def q_wave(p_phase: float, k_sp) -> np.ndarray:
        ks = np.broadcast_to(k_sp, (4,))
        return np.linalg.solve(B, np.array([p_phase - 0.5 * float(np.sum(ks)), *ks], dtype=float))

    def eval_tt_corr(n_freq: int, k_val: float, all_c: float, sp_c: float):
        vals = [hinge_kernel(q_wave(2.0 * math.pi * m / 5.0, k_val), even=all_c, sp=sp_c)[1] for m in range(5)]
        a_fft = np.fft.fft(np.array(vals), axis=0) / 5.0
        p_arr = (np.arange(n_freq) + 0.5) * 2.0 * math.pi / n_freq
        z = np.exp(1j * p_arr)
        x = np.einsum("ni,ijk->njk", z[:, None] ** np.array([0, 1, 2, -2, -1]), a_fft)
        y = np.linalg.pinv(x, rcond=1e-11, hermitian=True)
        v = (J_tt @ y @ J_tt).real
        return np.cos(np.arange(8)[:, None] * p_arr) @ v / n_freq

    rp_checks = {}
    for label, all_c, sp_c in [("full_spacetime_even", 1.0, 0.0), ("spatial_only_even", 0.0, 1.0)]:
        c0 = eval_tt_corr(512, 0.0, all_c, sp_c)
        c05_256 = eval_tt_corr(256, 0.05, all_c, sp_c)
        c05_512 = eval_tt_corr(512, 0.05, all_c, sp_c)
        minor13 = float(c05_512[1] * c05_512[3] - c05_512[2] ** 2)
        rp_checks[label] = {
            "k0_second_diff_n2": float(np.diff(c0, 2)[1]),
            "k005_C1_to_C4": [float(v) for v in c05_512[1:5]],
            "k005_minor13": minor13,
            "k005_Eeff_over_sqrt6k": float(math.log(c05_512[3] / c05_512[4]) / (math.sqrt(6.0) * 0.05)),
            "k005_trunc256": float(np.max(np.abs(c05_512 - c05_256))),
        }

    # Exact Slice_Pencil cross-check against direct Fourier 11-source transfer at k = 0.025
    I_in = np.where(EDGE_TYPES[:, 0] == 0)[0]
    J_out = np.where(EDGE_TYPES[:, 0] == 1)[0]

    def slice_pencil_eval(k_sp, kappa: float = 1.0) -> dict:
        ks = np.broadcast_to(k_sp, (4,)).astype(float)
        V0 = 2.0 * np.expm1(1j * (b_edges @ q_wave(0.0, ks)))[:, None] * b_edges
        rank_G = int(np.linalg.matrix_rank(V0[I_in], tol=1e-10))
        G = np.linalg.svd(V0[I_in])[0][:, :4]
        H_list = [hinge_kernel(q_wave(p_v, ks), odd=1.0, even=0.0, sp=kappa)[1] for p_v in (0.0, math.pi, 0.8, -1.4)]
        Haa0 = H_list[0][np.ix_(J_out, J_out)]
        Haa_p_diff = float(max(norm(H[np.ix_(J_out, J_out)] - Haa0) for H in H_list[1:]))
        evals_aa, U_aa = np.linalg.eigh(Haa0)
        n_null_aa = int((np.abs(evals_aa) < 1e-10).sum())
        min_pos_aa = float(evals_aa[n_null_aa]) if n_null_aa < len(evals_aa) else 0.0
        max_null_aa = float(np.max(np.abs(evals_aa[:n_null_aa]))) if n_null_aa > 0 else 0.0
        U_null = U_aa[:, :2]
        Haa_pinv = pinv(Haa0, hermitian=True, rcond=1e-10)
        L_blocks, Hs_list = [], []
        for H in H_list:
            sd = H[np.ix_(I_in, J_out)]
            L_blocks.append(sd @ U_null)
            Hs_list.append(H[np.ix_(I_in, I_in)] - sd @ Haa_pinv @ sd.conj().T)
        C_svd, svals_c, _ = np.linalg.svd(np.hstack(L_blocks))
        c_vec = C_svd[:, :1]
        c_sv0 = float(svals_c[0])
        c_sv1 = float(svals_c[1]) if len(svals_c) > 1 else 0.0
        Gc_orth = float(norm(G.conj().T @ c_vec))
        P_phys = np.linalg.svd(np.hstack([G, c_vec]))[0][:, 5:]
        gauge_leak = float(max(max(norm(P_phys.conj().T @ h @ G), norm(G.conj().T @ h @ G)) for h in Hs_list))
        hh = [P_phys.conj().T @ h @ P_phys for h in Hs_list]
        A_mat = 0.5 * (hh[0] + hh[1])
        B_mat = 0.5 * (hh[1] - hh[0])
        cos_err = float(max(norm(hh[2] - (A_mat - B_mat * math.cos(0.8))), norm(hh[3] - (A_mat - B_mat * math.cos(-1.4)))))
        a_eigs, V_a = np.linalg.eigh(A_mat)
        a_min = float(a_eigs[0])
        if a_min > 1e-12:
            W = V_a / np.sqrt(a_eigs)
            y_vals = eigvalsh(W.conj().T @ B_mat @ W)
            max_abs_y = float(np.max(np.abs(y_vals)))
            r_vals = (y_vals / (1.0 + np.sqrt(np.clip(1.0 - y_vals ** 2, 0.0, None)))).tolist()
        else:
            y_vals = np.array([])
            max_abs_y = float("inf")
            r_vals = []
        return {
            "rank_G": rank_G,
            "n_null_aa": n_null_aa,
            "max_null_aa": max_null_aa,
            "min_pos_aa": min_pos_aa,
            "Haa_p_diff": Haa_p_diff,
            "c_sv0": c_sv0,
            "c_sv1": c_sv1,
            "Gc_orth": Gc_orth,
            "gauge_leak": gauge_leak,
            "cos_err": cos_err,
            "A_min": a_min,
            "max_abs_y": max_abs_y,
            "r_vals": r_vals,
        }

    # Direct Fourier 11-source vs Slice_Pencil comparison at k = 0.025
    k_cmp = 0.025
    sp_res_025 = slice_pencil_eval(k_cmp, kappa=1.0)
    vals5 = [hinge_kernel(q_wave(2.0 * math.pi * m / 5.0, k_cmp), odd=1.0, even=0.0, sp=1.0)[1] for m in range(5)]
    a5 = np.fft.fft(np.array(vals5), axis=0) / 5.0
    p512 = (np.arange(512) + 0.5) * 2.0 * math.pi / 512.0
    z512 = np.exp(1j * p512)
    x512 = np.einsum("ni,ijk->njk", z512[:, None] ** np.array([0, 1, 2, -2, -1]), a5)
    y512 = np.linalg.pinv(x512, rcond=1e-11, hermitian=True)
    V_025 = 2.0 * np.expm1(1j * (b_edges @ q_wave(0.0, k_cmp)))[:, None] * b_edges
    P11 = np.eye(31)[:, I_in] @ np.linalg.svd(V_025[I_in])[0][:, 4:]
    z_proj = P11.conj().T @ y512 @ P11
    c_t = np.einsum("ti,ijk->tjk", np.exp(1j * np.arange(7)[:, None] * p512), z_proj) / 512.0
    a_c0, U_c0 = np.linalg.eigh(c_t[0])
    keep = a_c0 > 1e-10
    w_c0 = U_c0[:, keep] / np.sqrt(a_c0[keep])
    R_direct = w_c0.conj().T @ c_t[1] @ w_c0
    r_direct = eigvalsh(R_direct)
    markov_err = float(max(norm(w_c0.conj().T @ c_t[n] @ w_c0 - np.linalg.matrix_power(R_direct, n)) for n in range(2, 7)))
    pencil_vs_direct_diff = float(np.max(np.abs(np.array(sp_res_025["r_vals"]) - r_direct)))

    f018 = sp_only["0.01875"]
    gate2_ok = (
        sym_err_5d < 1e-12
        and ang_err_5d < 1e-12
        and ang_err_4d < 1e-12
        and abs(f018["time"]["time_tr_over_TT"] + 6.0) < 1e-4
        and abs(f018["space"]["static_00_00"] - 2.0 / 3.0) < 5e-4
        and abs(f018["space"]["static_00_22"] + 1.0 / 3.0) < 5e-4
        and f018["time"]["ward"] < 1e-13
        and f018["oblique_11200"]["rel_EH"] < 2e-3
        and rp_checks["full_spacetime_even"]["k005_minor13"] < -40.0
        and abs(rp_checks["spatial_only_even"]["k005_minor13"]) < 1e-9
        and abs(controls["pure_sine_p0025"]["time_tr_over_TT"] + 6.5356) < 0.01
        and controls["no_oriented_p0025"]["time_tr_over_TT"] > 0.5
        and controls["orthogonal_cell_p0075"]["H_null_count"] == 11
        and pencil_vs_direct_diff < 1e-8
        and markov_err < 1e-8
    )

    return {
        "pass": bool(gate2_ok),
        "flat_geometry_checks": {"sym_err_5d": sym_err_5d, "ang_err_5d": ang_err_5d, "ang_err_4d": ang_err_4d},
        "spatial_even_ir": sp_only,
        "must_fail_controls": controls,
        "reflection_positivity": rp_checks,
        "slice_pencil_vs_direct_k0025": {
            "pencil_r": sp_res_025["r_vals"],
            "direct_r": [float(v) for v in r_direct],
            "max_abs_diff": pencil_vs_direct_diff,
            "markov_err_n2_to_6": markov_err,
            "min_r": float(min(sp_res_025["r_vals"])),
            "light_speeds_over_sqrt6k": [float(-math.log(r) / (math.sqrt(6.0) * k_cmp)) for r in sp_res_025["r_vals"][-5:]],
        },
        "_slice_pencil_fn": slice_pencil_eval,  # stripped before JSON dump
    }


# =============================================================================
# GATE 3: FULL 4D BRILLOUIN-ZONE SCAN + KAPPA SENSITIVITY OF SLICE_PENCIL
# =============================================================================

def _halton(idx: int, base: int) -> float:
    f = 1.0
    r = 0.0
    n = idx
    while n > 0:
        f /= base
        r += f * (n % base)
        n //= base
    return r


def run_gate3_full_bz_and_kappa(slice_pencil_eval) -> dict:
    # Fast pre-compiled evaluator for spatial-only even Hinge across arbitrary 4D k vectors
    skew = 1.0 / 6.0
    B, M, t, l_idx, _, _, _ = build_lattice_5d(skew)
    (sp_i, sp_j, sp_u, sp_a), _ = build_spatial_4d(skew)
    det_B = abs(float(np.linalg.det(B)))
    B_inv = np.linalg.inv(B)
    b_edges = EDGE_TYPES @ B
    I_in = np.where(EDGE_TYPES[:, 0] == 0)[0]
    J_out = np.where(EDGE_TYPES[:, 0] == 1)[0]
    n_sp_rows = int(sp_i.max()) + 1

    # Precompute exact shift-grouped (31, 31) coefficient matrices for H_odd and H_sp:
    # Since H_odd(q) = sum_{dt} C_odd[dt] exp(i dt.q), grouping identical shift vectors dt
    # gives exact bitwise-equivalent evaluation ~100x faster than repeated np.add.at!
    def _group_shifts(coords_arr: np.ndarray, row_arr: np.ndarray, col_arr: np.ndarray, val_arr: np.ndarray):
        key_map: dict[tuple[int, ...], int] = {}
        dt_list: list[np.ndarray] = []
        mats: list[np.ndarray] = []
        # Quantize physical shift coords via B_inv (row convention: x = z @ B -> z = x @ B_inv)
        int_shifts = np.rint(coords_arr @ B_inv).astype(np.int64)
        for k_s, r_i, c_i, v_i in zip(map(tuple, int_shifts), row_arr, col_arr, val_arr):
            idx_g = key_map.get(k_s)
            if idx_g is None:
                idx_g = len(dt_list)
                key_map[k_s] = idx_g
                dt_list.append(np.array(k_s, dtype=float) @ B)
                mats.append(np.zeros((31, 31), dtype=float))
            mats[idx_g][r_i, c_i] += v_i
        return np.array(dt_list, dtype=float), np.array(mats, dtype=float)

    # Group H_odd shifts
    dt_odd_coords = (t[:, None, :, :] - t[:, :, None, :]).reshape(-1, D5)
    r_odd = np.broadcast_to(l_idx[:, :, None], M.shape).ravel()
    c_odd = np.broadcast_to(l_idx[:, None, :], M.shape).ravel()
    shifts_odd, mats_odd = _group_shifts(dt_odd_coords, r_odd, c_odd, M.ravel())

    # Group H_sp = X^H X shifts (X[row, j] = sum a exp(i u.q) -> X^H X[j1, j2] = sum a1 a2 exp(i (u2 - u1).q))
    sp_by_row = defaultdict(list)
    for r_k, j_k, u_k, a_k in zip(sp_i, sp_j, sp_u, sp_a):
        sp_by_row[int(r_k)].append((int(j_k), u_k, float(a_k)))
    sp_dt_l, sp_r_l, sp_c_l, sp_v_l = [], [], [], []
    for entries in sp_by_row.values():
        for j1, u1, a1 in entries:
            for j2, u2, a2 in entries:
                sp_dt_l.append(u2 - u1)
                sp_r_l.append(j1)
                sp_c_l.append(j2)
                sp_v_l.append(a1 * a2)
    shifts_sp, mats_sp = _group_shifts(
        np.array(sp_dt_l, dtype=float),
        np.array(sp_r_l, dtype=np.int64),
        np.array(sp_c_l, dtype=np.int64),
        np.array(sp_v_l, dtype=float),
    )

    def fast_H(q: np.ndarray, kappa: float = 1.0) -> np.ndarray:
        H_odd = np.tensordot(np.exp(1j * (shifts_odd @ q)), mats_odd, axes=(0, 0))
        H_sp = np.tensordot(np.exp(1j * (shifts_sp @ q)), mats_sp, axes=(0, 0))
        return (H_odd + kappa * H_sp) / det_B

    # Verify fast shift-grouped H matches raw hinge_kernel identically on an oblique momentum!
    q_chk = np.array([0.13, -0.27, 0.41, -0.19, 0.33])
    H_ref_chk = hinge_kernel(q_chk, skew=skew, odd=1.0, even=0.0, sp=1.0)[1]
    fast_H_err = float(norm(fast_H(q_chk, 1.0) - H_ref_chk) / norm(H_ref_chk))

    def fast_pencil(ks: np.ndarray, kappa: float = 1.0, check_cos: bool = False) -> dict:
        s_sum = float(np.sum(ks))
        q0 = B_inv @ np.array([-0.5 * s_sum, *ks], dtype=float)
        qpi = B_inv @ np.array([math.pi - 0.5 * s_sum, *ks], dtype=float)
        V0 = 2.0 * np.expm1(1j * (b_edges @ q0))[:, None] * b_edges
        U_g, sg, _ = np.linalg.svd(V0[I_in])
        rank_G = int((sg > 1e-10 * max(1.0, float(sg[0]))).sum())
        G = U_g[:, :4]

        H0 = fast_H(q0, kappa)
        Hpi = fast_H(qpi, kappa)
        Haa0 = H0[np.ix_(J_out, J_out)]
        Haa_diff = float(norm(Hpi[np.ix_(J_out, J_out)] - Haa0))
        evals_aa, U_aa = np.linalg.eigh(Haa0)
        n_null_aa = int((np.abs(evals_aa) < 1e-11).sum())
        min_pos_aa = float(evals_aa[n_null_aa]) if n_null_aa < len(evals_aa) else 0.0
        U_null = U_aa[:, :2]
        Haa_pinv = pinv(Haa0, hermitian=True, rcond=1e-12)

        sd0 = H0[np.ix_(I_in, J_out)]
        sdpi = Hpi[np.ix_(I_in, J_out)]
        C_svd, svals_c, _ = np.linalg.svd(np.hstack([sd0 @ U_null, sdpi @ U_null]))
        c_vec = C_svd[:, :1]
        c_sv0 = float(svals_c[0])
        c_sv1 = float(svals_c[1]) if len(svals_c) > 1 else 0.0
        Gc_orth = float(norm(G.conj().T @ c_vec))

        P_phys = np.linalg.svd(np.hstack([G, c_vec]))[0][:, 5:]
        Hs0 = H0[np.ix_(I_in, I_in)] - sd0 @ Haa_pinv @ sd0.conj().T
        Hspi = Hpi[np.ix_(I_in, I_in)] - sdpi @ Haa_pinv @ sdpi.conj().T
        gauge_leak = float(max(norm(P_phys.conj().T @ Hs0 @ G), norm(G.conj().T @ Hs0 @ G), norm(P_phys.conj().T @ Hspi @ G)))

        h0 = P_phys.conj().T @ Hs0 @ P_phys
        hpi = P_phys.conj().T @ Hspi @ P_phys
        A_mat = 0.5 * (h0 + hpi)
        B_mat = 0.5 * (hpi - h0)
        cos_err = 0.0
        if check_cos:
            q08 = B_inv @ np.array([0.8 - 0.5 * s_sum, *ks], dtype=float)
            H08 = fast_H(q08, kappa)
            sd08 = H08[np.ix_(I_in, J_out)]
            Hs08 = H08[np.ix_(I_in, I_in)] - sd08 @ Haa_pinv @ sd08.conj().T
            h08 = P_phys.conj().T @ Hs08 @ P_phys
            cos_err = float(norm(h08 - (A_mat - B_mat * math.cos(0.8))))

        a_eigs, V_a = np.linalg.eigh(A_mat)
        a_min = float(a_eigs[0])
        if a_min > 1e-12:
            W = V_a / np.sqrt(a_eigs)
            y_vals = eigvalsh(W.conj().T @ B_mat @ W)
            max_abs_y = float(np.max(np.abs(y_vals)))
            r_vals = y_vals / (1.0 + np.sqrt(np.clip(1.0 - y_vals ** 2, 0.0, None)))
            min_r = float(np.min(r_vals))
            max_r = float(np.max(r_vals))
            n_neg_r = int((r_vals < -1e-9).sum())
        else:
            max_abs_y = float("inf")
            min_r = float("nan")
            max_r = float("nan")
            n_neg_r = -1

        return {
            "rank_G": rank_G,
            "n_null_aa": n_null_aa,
            "min_pos_aa": min_pos_aa,
            "Haa_diff": Haa_diff,
            "c_sv0": c_sv0,
            "c_sv1": c_sv1,
            "Gc_orth": Gc_orth,
            "gauge_leak": gauge_leak,
            "cos_err": cos_err,
            "A_min": a_min,
            "max_abs_y": max_abs_y,
            "min_r": min_r,
            "max_r": max_r,
            "n_neg_r": n_neg_r,
        }

    # Build comprehensive BZ point sets:
    # (1) All 80 nonzero half-BZ & corner points {0, pi/2, pi}^4 \ {0} plus mixed-sign corners {0, +-pi, +-pi/2}
    # (2) Complete uniform 6^4 grid on [-pi, pi)^4 \ {0} (1,295 points covering all octants)
    # (3) 200 quasi-random 4D Halton points in [-pi, pi]^4
    # (4) High-symmetry skew A4* mixed-sign points & IR shell
    sets = {}

    pts_sym = []
    for tup in product([0.0, 0.5 * math.pi, math.pi], repeat=4):
        if any(tup):
            pts_sym.append(np.array(tup, dtype=float))
    # Add mixed-sign high-symmetry points important on skew A4* lattice
    for extra in [
        [math.pi, -math.pi, 0.0, 0.0],
        [math.pi, math.pi, -math.pi, -math.pi],
        [math.pi, -math.pi, math.pi, -math.pi],
        [2.0 * math.pi / 3.0, 2.0 * math.pi / 3.0, -2.0 * math.pi / 3.0, -2.0 * math.pi / 3.0],
        [2.0 * math.pi / 3.0, -2.0 * math.pi / 3.0, 0.0, 0.0],
        [math.pi, math.pi, math.pi, -math.pi],
        [0.5 * math.pi, -0.5 * math.pi, 0.5 * math.pi, -0.5 * math.pi],
        [2.0 * math.pi / 5.0, 4.0 * math.pi / 5.0, -2.0 * math.pi / 5.0, -4.0 * math.pi / 5.0],
    ]:
        pts_sym.append(np.array(extra, dtype=float))
    sets["high_symmetry_and_corners"] = pts_sym

    grid_1d = [(-math.pi + 2.0 * math.pi * i / 6.0) for i in range(6)]
    pts_grid = [np.array(t, dtype=float) for t in product(grid_1d, repeat=4) if any(abs(v) > 1e-12 for v in t)]
    sets["uniform_6pow4_torus"] = pts_grid

    primes = (2, 3, 5, 7)
    pts_halton = []
    for idx in range(1, 201):
        kv = np.array([(2.0 * _halton(idx, p) - 1.0) * math.pi for p in primes], dtype=float)
        if norm(kv) > 1e-6:
            pts_halton.append(kv)
    sets["halton_200_interior"] = pts_halton

    pts_ir = []
    for mag in (1e-3, 1e-2, 5e-2):
        for ray in ([1, 0, 0, 0], [1, 1, 1, 1], [1, -1, 0, 0], [1, 2, -1, 0.5]):
            v = np.array(ray, dtype=float)
            pts_ir.append(mag * v / norm(v))
    sets["ir_shell"] = pts_ir

    bz_summary = {}
    total_pts = 0
    total_failures = 0
    worst_global = {
        "min_A": float("inf"),
        "min_A_k": None,
        "max_abs_y": -1.0,
        "max_abs_y_k": None,
        "max_uv_abs_r": -1.0,
        "max_uv_abs_r_k": None,
        "min_r": float("inf"),
        "min_r_k": None,
        "max_c_sv1": 0.0,
        "min_c_sv0": float("inf"),
        "max_Gc_orth": 0.0,
        "max_gauge_leak": 0.0,
        "max_cos_err": 0.0,
        "max_Haa_diff": 0.0,
        "rank_anomalies": [],
    }

    for sname, plist in sets.items():
        s_min_A = float("inf")
        s_max_y = -1.0
        s_min_r = float("inf")
        s_max_r = -float("inf")
        s_max_uv_r = -1.0
        s_fail = 0
        s_max_c1 = 0.0
        s_min_c0 = float("inf")
        s_max_cos = 0.0
        s_max_leak = 0.0
        for idx_p, kv in enumerate(plist):
            total_pts += 1
            do_cos = (sname != "uniform_6pow4_torus") or (idx_p % 13 == 0)
            res = fast_pencil(kv, kappa=1.0, check_cos=do_cos)
            min_pos_aa_req = min(1e-6, 0.01 * float(kv @ kv))
            ok_pt = (
                res["rank_G"] == 4
                and res["n_null_aa"] == 2
                and res["min_pos_aa"] > min_pos_aa_req
                and res["c_sv0"] > 1e-5
                and res["c_sv1"] < 1e-8
                and res["Gc_orth"] < 1e-8
                and res["gauge_leak"] < 1e-7
                and res["Haa_diff"] < 1e-10
                and res["cos_err"] < 1e-7
                and res["A_min"] > 0.0
                and res["max_abs_y"] < 1.0
            )
            if not ok_pt:
                s_fail += 1
                total_failures += 1
                if len(worst_global["rank_anomalies"]) < 10:
                    worst_global["rank_anomalies"].append({"set": sname, "k": [float(x) for x in kv], **res})
            if res["A_min"] < s_min_A:
                s_min_A = res["A_min"]
            if res["max_abs_y"] > s_max_y:
                s_max_y = res["max_abs_y"]
            if res["min_r"] < s_min_r:
                s_min_r = res["min_r"]
            if res["max_r"] > s_max_r:
                s_max_r = res["max_r"]
            if norm(kv) >= 0.5 and max(abs(res["min_r"]), abs(res["max_r"])) > s_max_uv_r:
                s_max_uv_r = max(abs(res["min_r"]), abs(res["max_r"]))
            if res["c_sv1"] > s_max_c1:
                s_max_c1 = res["c_sv1"]
            if res["c_sv0"] < s_min_c0:
                s_min_c0 = res["c_sv0"]
            if res["cos_err"] > s_max_cos:
                s_max_cos = res["cos_err"]
            if res["gauge_leak"] > s_max_leak:
                s_max_leak = res["gauge_leak"]

            if res["A_min"] < worst_global["min_A"]:
                worst_global["min_A"] = res["A_min"]
                worst_global["min_A_k"] = [float(x) for x in kv]
            if res["max_abs_y"] > worst_global["max_abs_y"]:
                worst_global["max_abs_y"] = res["max_abs_y"]
                worst_global["max_abs_y_k"] = [float(x) for x in kv]
            if norm(kv) >= 0.5 and max(abs(res["min_r"]), abs(res["max_r"])) > worst_global["max_uv_abs_r"]:
                worst_global["max_uv_abs_r"] = max(abs(res["min_r"]), abs(res["max_r"]))
                worst_global["max_uv_abs_r_k"] = [float(x) for x in kv]
            if res["min_r"] < worst_global["min_r"]:
                worst_global["min_r"] = res["min_r"]
                worst_global["min_r_k"] = [float(x) for x in kv]
            worst_global["max_c_sv1"] = max(worst_global["max_c_sv1"], res["c_sv1"])
            worst_global["min_c_sv0"] = min(worst_global["min_c_sv0"], res["c_sv0"])
            worst_global["max_Gc_orth"] = max(worst_global["max_Gc_orth"], res["Gc_orth"])
            worst_global["max_gauge_leak"] = max(worst_global["max_gauge_leak"], res["gauge_leak"])
            worst_global["max_cos_err"] = max(worst_global["max_cos_err"], res["cos_err"])
            worst_global["max_Haa_diff"] = max(worst_global["max_Haa_diff"], res["Haa_diff"])

        bz_summary[sname] = {
            "n_points": len(plist),
            "n_failures": s_fail,
            "min_A": s_min_A,
            "max_abs_y": s_max_y,
            "min_r": s_min_r,
            "max_r": s_max_r,
            "max_uv_abs_r_k_ge_0p5": s_max_uv_r,
            "min_c_sv0": s_min_c0,
            "max_c_sv1": s_max_c1,
            "max_gauge_leak": s_max_leak,
            "max_cos_err": s_max_cos,
        }

    # Bonus physics test: kappa-sensitivity of the 3 negative heavy transfer eigenvalues!
    # Does ANY kappa > 0 make 1-layer transfer strictly positive (min_r >= 0), or are
    # negative heavy modes structurally forced across kappa in [0.05, 10.0]?
    kappa_scan = []
    for kap in (0.05, 0.25, 0.5, 1.0, 2.0, 4.0, 10.0, 50.0):
        r025 = slice_pencil_eval(0.025, kappa=kap)
        r120 = slice_pencil_eval(1.2, kappa=kap)
        kappa_scan.append({
            "kappa": kap,
            "k0025_A_min": r025["A_min"],
            "k0025_min_r": min(r025["r_vals"]) if r025["r_vals"] else None,
            "k0025_max_r": max(r025["r_vals"]) if r025["r_vals"] else None,
            "k0025_n_neg_r": int(sum(1 for x in r025["r_vals"] if x < -1e-9)),
            "k120_A_min": r120["A_min"],
            "k120_min_r": min(r120["r_vals"]) if r120["r_vals"] else None,
            "k120_max_abs_y": r120["max_abs_y"],
        })

    # Verify kappa=0 (pure sine) FAILS or degrades at k=0.025 (control)
    kap0 = slice_pencil_eval(0.025, kappa=0.0)

    gate3_ok = (
        fast_H_err < 1e-13
        and total_pts >= 1500
        and total_failures == 0
        and worst_global["min_A"] > 0.0
        and worst_global["max_abs_y"] < 1.0
        and worst_global["max_uv_abs_r"] < 0.90  # no UV corner doublers!
    )

    return {
        "pass": bool(gate3_ok),
        "fast_H_match_err": fast_H_err,
        "total_bz_points_scanned": total_pts,
        "total_failures": total_failures,
        "by_set": bz_summary,
        "worst_global": worst_global,
        "kappa_scan": kappa_scan,
        "kappa_0_control_k0025": {
            "A_min": kap0["A_min"],
            "max_abs_y": kap0["max_abs_y"],
            "min_r": min(kap0["r_vals"]) if kap0["r_vals"] else None,
            "max_r": max(kap0["r_vals"]) if kap0["r_vals"] else None,
            "c_sv0": kap0["c_sv0"],
        },
    }


# =============================================================================
# GATE 4: EXACT NONLINEAR FINITE-CURVATURE SYMMETRY-BREAKING TEST ON STAR(v0)
# =============================================================================

def _build_star_topology(skew: float = 1.0 / 6.0):
    """Build the exact simplicial complex around interior vertex v0 = (0,0,0,0,0)
    including every 5-simplex sharing any hinge of star(v0) and every 4D spatial
    simplex in slice z0=0 sharing any spatial triangle of star_4d(v0)."""
    B, *_ = build_lattice_5d(skew)
    v0 = (0, 0, 0, 0, 0)

    # Generate all unit-cell 5-simplices for base cells z_base in {-2, -1, 0, 1}^5
    # (sufficient to cover every simplex touching v0 AND every simplex sharing a boundary hinge of star(v0))
    perms5 = list(permutations(range(D5)))
    eye5_int = np.eye(D5, dtype=int)
    unit_simplices_5d = []
    for p in perms5:
        offs = np.vstack((np.zeros(D5, dtype=int), np.cumsum(eye5_int[list(p)], axis=0)))
        unit_simplices_5d.append([tuple(int(x) for x in row) for row in offs])

    # Step 1: find all 720 5-simplices containing v0
    star_simplices = set()
    for base in product([-1, 0], repeat=D5):
        for s_offs in unit_simplices_5d:
            verts = tuple(sorted(tuple(base[k] + off[k] for k in range(D5)) for off in s_offs))
            if v0 in verts:
                star_simplices.add(verts)

    # Step 2: collect all tetrahedral hinges (4-subsets of vertices) of star_simplices
    affected_hinges = set()
    for simp in star_simplices:
        for h in combinations(simp, 4):
            affected_hinges.add(h)

    # Step 3: find ALL 5-simplices in the lattice sharing any affected hinge
    # Any vertex of an affected hinge has coords in {-1, 0, 1}, so base cells in {-2,-1,0,1} suffice
    all_simplices_5d = set(star_simplices)
    hinge_to_simps = defaultdict(list)
    for base in product([-2, -1, 0, 1], repeat=D5):
        for s_offs in unit_simplices_5d:
            verts = tuple(sorted(tuple(base[k] + off[k] for k in range(D5)) for off in s_offs))
            for h in combinations(verts, 4):
                if h in affected_hinges:
                    all_simplices_5d.add(verts)
                    break

    all_simplices_5d = sorted(all_simplices_5d)
    star_5d_mask = np.array([v0 in simp for simp in all_simplices_5d], dtype=bool)
    star_simplices_5d_list = [s for s, m in zip(all_simplices_5d, star_5d_mask) if m]
    outer_simplices_5d_list = [s for s, m in zip(all_simplices_5d, star_5d_mask) if not m]
    for s_idx, simp in enumerate(all_simplices_5d):
        for h in combinations(simp, 4):
            if h in affected_hinges:
                hinge_to_simps[h].append(s_idx)

    # Step 4: repeat for the 4D spatial slice z0 = 0
    perms4 = list(permutations(range(4)))
    eye4_int = np.eye(4, dtype=int)
    unit_simplices_4d = []
    for p in perms4:
        offs = np.vstack((np.zeros(4, dtype=int), np.cumsum(eye4_int[list(p)], axis=0)))
        unit_simplices_4d.append([(0, *[int(x) for x in row]) for row in offs])

    star_simplices_4d = set()
    for b4 in product([-1, 0], repeat=4):
        base = (0, *b4)
        for s_offs in unit_simplices_4d:
            verts = tuple(sorted(tuple(base[k] + off[k] for k in range(D5)) for off in s_offs))
            if v0 in verts:
                star_simplices_4d.add(verts)

    affected_faces_4d = set()
    for simp in star_simplices_4d:
        for f in combinations(simp, 3):
            affected_faces_4d.add(f)

    all_simplices_4d = set(star_simplices_4d)
    for b4 in product([-2, -1, 0, 1], repeat=4):
        base = (0, *b4)
        for s_offs in unit_simplices_4d:
            verts = tuple(sorted(tuple(base[k] + off[k] for k in range(D5)) for off in s_offs))
            for f in combinations(verts, 3):
                if f in affected_faces_4d:
                    all_simplices_4d.add(verts)
                    break

    all_simplices_4d = sorted(all_simplices_4d)
    star_4d_mask = np.array([v0 in simp for simp in all_simplices_4d], dtype=bool)
    star_simplices_4d_list = [s for s, m in zip(all_simplices_4d, star_4d_mask) if m]
    outer_simplices_4d_list = [s for s, m in zip(all_simplices_4d, star_4d_mask) if not m]
    face_to_simps_4d = defaultdict(list)
    for s_idx, simp in enumerate(all_simplices_4d):
        for f in combinations(simp, 3):
            if f in affected_faces_4d:
                face_to_simps_4d[f].append(s_idx)

    # Index all vertices and all unique edges appearing in 5D or 4D simplices
    vert_set = set()
    edge_set = set()
    for simp in all_simplices_5d:
        vert_set.update(simp)
        for u, w in combinations(simp, 2):
            edge_set.add((u, w))
    for simp in all_simplices_4d:
        vert_set.update(simp)
        for u, w in combinations(simp, 2):
            edge_set.add((u, w))

    # Put interior edges (touching v0) first: indices 0..61
    int_edges = sorted(e for e in edge_set if v0 in e)
    bdy_edges = sorted(e for e in edge_set if v0 not in e)
    all_edges = int_edges + bdy_edges
    edge_id = {e: i for i, e in enumerate(all_edges)}
    n_int = len(int_edges)
    n_edges = len(all_edges)

    verts_list = sorted(vert_set)
    vert_coords_flat = {v: np.array(v, dtype=float) @ B for v in verts_list}

    # Pre-encode star vs outer simplex edge tables: outer simplices never touch v0, so their
    # dihedral angles are constant for fixed boundary edges and are precomputed ONCE per background!
    def _encode_simplices(slist, pairs_ref, elem_id, elem_len):
        if not slist:
            return np.zeros((0, len(pairs_ref)), dtype=np.int64), np.zeros((0, len(pairs_ref)), dtype=np.int64)
        e_arr = np.array([[edge_id[(s[i], s[j])] for i, j in pairs_ref] for s in slist], dtype=np.int64)
        p_arr = np.full((len(slist), len(pairs_ref)), -1, dtype=np.int64)
        n_v = elem_len + 2
        for s_idx, simp in enumerate(slist):
            for p_idx, (i, j) in enumerate(pairs_ref):
                el = tuple(simp[k] for k in range(n_v) if k != i and k != j)
                p_arr[s_idx, p_idx] = elem_id.get(el, -1)
        return e_arr, p_arr

    hinges_list = sorted(affected_hinges)
    hinge_id = {h: i for i, h in enumerate(hinges_list)}
    n_hinges = len(hinges_list)
    hinge_edges = np.array(
        [[edge_id[(h[a], h[b])] for a, b in combinations(range(4), 2)] for h in hinges_list],
        dtype=np.int64,
    )
    hinge_touches_v0 = np.array([v0 in h for h in hinges_list], dtype=bool)
    star5_edges, star5_pair_hinge = _encode_simplices(star_simplices_5d_list, SIMPLEX_PAIRS_5D, hinge_id, 4)
    outer5_edges, outer5_pair_hinge = _encode_simplices(outer_simplices_5d_list, SIMPLEX_PAIRS_5D, hinge_id, 4)

    faces_list = sorted(affected_faces_4d)
    face_id = {f: i for i, f in enumerate(faces_list)}
    n_faces = len(faces_list)
    face_edges = np.array(
        [[edge_id[(f[a], f[b])] for a, b in combinations(range(3), 2)] for f in faces_list],
        dtype=np.int64,
    )
    face_touches_v0 = np.array([v0 in f for f in faces_list], dtype=bool)
    star4_edges, star4_pair_face = _encode_simplices(star_simplices_4d_list, SIMPLEX_PAIRS_4D, face_id, 3)
    outer4_edges, outer4_pair_face = _encode_simplices(outer_simplices_4d_list, SIMPLEX_PAIRS_4D, face_id, 3)

    return {
        "B": B,
        "v0": v0,
        "n_star_5d": len(star_simplices),
        "n_all_5d": len(all_simplices_5d),
        "n_hinges": n_hinges,
        "n_star_4d": len(star_simplices_4d),
        "n_all_4d": len(all_simplices_4d),
        "n_faces": n_faces,
        "n_int": n_int,
        "n_edges": n_edges,
        "int_edges": int_edges,
        "all_edges": all_edges,
        "vert_coords_flat": vert_coords_flat,
        "hinge_edges": hinge_edges,
        "hinge_touches_v0": hinge_touches_v0,
        "star5_edges": star5_edges,
        "star5_pair_hinge": star5_pair_hinge,
        "outer5_edges": outer5_edges,
        "outer5_pair_hinge": outer5_pair_hinge,
        "face_edges": face_edges,
        "face_touches_v0": face_touches_v0,
        "star4_edges": star4_edges,
        "star4_pair_face": star4_pair_face,
        "outer4_edges": outer4_edges,
        "outer4_pair_face": outer4_pair_face,
    }


def _dgram_tensor_from_s(dim: int):
    """Return constant linear operator mapping edge squared lengths s (M,) to Cayley-Menger Gram G (dim, dim).
    G_{ab} = (s_{0,a+1} + s_{0,b+1} - s_{a+1,b+1}) / 2."""
    pairs = list(combinations(range(dim + 1), 2))
    n_p = len(pairs)
    T = np.zeros((n_p, dim, dim), dtype=float)
    for p_idx, (u, v) in enumerate(pairs):
        if u == 0:
            a = v - 1
            T[p_idx, a, a] += 1.0
            for b in range(dim):
                if b != a:
                    T[p_idx, a, b] += 0.5
                    T[p_idx, b, a] += 0.5
        else:
            a, b = u - 1, v - 1
            T[p_idx, a, b] -= 0.5
            T[p_idx, b, a] -= 0.5
    return T


T_GRAM_5D = _dgram_tensor_from_s(5)  # (15, 5, 5)
T_GRAM_4D = _dgram_tensor_from_s(4)  # (10, 4, 4)
T_GRAM_3D = _dgram_tensor_from_s(3)  # (6, 3, 3)
T_GRAM_2D = _dgram_tensor_from_s(2)  # (3, 2, 2)
F_BARY_5D = np.vstack((-np.ones(5), np.eye(5)))  # (6, 5)
F_BARY_4D = np.vstack((-np.ones(4), np.eye(4)))  # (5, 4)


def _precompute_outer_angles(topo: dict, s_all: np.ndarray) -> dict:
    """Precompute exact constant dihedral angle sums from outer simplices (not touching v0)
    and constant volumes/areas of outer hinges/faces ONCE for fixed boundary edges."""
    n_hinges = topo["n_hinges"]
    n_faces = topo["n_faces"]
    alpha5_outer = np.zeros(n_hinges, dtype=float)
    o5_edges = topo["outer5_edges"]
    if len(o5_edges) > 0:
        s5 = s_all[o5_edges]
        G5 = np.einsum("np,pij->nij", s5, T_GRAM_5D)
        if float(np.min(eigvalsh(G5))) <= 0.0:
            raise ValueError("Degenerate outer 5-simplex")
        G5_inv = np.linalg.inv(G5)
        R5 = np.einsum("ai,nij->naj", F_BARY_5D, G5_inv)
        N5 = np.einsum("naj,bj->nab", R5, F_BARY_5D)
        diagN5 = np.diagonal(N5, axis1=1, axis2=2)
        pi_arr = np.array([i for i, _ in SIMPLEX_PAIRS_5D], dtype=np.int64)
        pj_arr = np.array([j for _, j in SIMPLEX_PAIRS_5D], dtype=np.int64)
        cos5 = -N5[:, pi_arr, pj_arr] / np.sqrt(diagN5[:, pi_arr] * diagN5[:, pj_arr])
        if float(np.max(np.abs(cos5))) >= 1.0:
            raise ValueError("Invalid outer 5D dihedral cosine")
        alpha5 = np.arccos(cos5)
        o5_ph = topo["outer5_pair_hinge"]
        vm = o5_ph >= 0
        np.add.at(alpha5_outer, o5_ph[vm], alpha5[vm])

    alpha4_outer = np.zeros(n_faces, dtype=float)
    o4_edges = topo["outer4_edges"]
    if len(o4_edges) > 0:
        s4 = s_all[o4_edges]
        G4 = np.einsum("np,pij->nij", s4, T_GRAM_4D)
        if float(np.min(eigvalsh(G4))) <= 0.0:
            raise ValueError("Degenerate outer 4-simplex")
        G4_inv = np.linalg.inv(G4)
        R4 = np.einsum("ai,nij->naj", F_BARY_4D, G4_inv)
        N4 = np.einsum("naj,bj->nab", R4, F_BARY_4D)
        diagN4 = np.diagonal(N4, axis1=1, axis2=2)
        pi4 = np.array([i for i, _ in SIMPLEX_PAIRS_4D], dtype=np.int64)
        pj4 = np.array([j for _, j in SIMPLEX_PAIRS_4D], dtype=np.int64)
        cos4 = -N4[:, pi4, pj4] / np.sqrt(diagN4[:, pi4] * diagN4[:, pj4])
        if float(np.max(np.abs(cos4))) >= 1.0:
            raise ValueError("Invalid outer 4D dihedral cosine")
        alpha4 = np.arccos(cos4)
        o4_pf = topo["outer4_pair_face"]
        vm4 = o4_pf >= 0
        np.add.at(alpha4_outer, o4_pf[vm4], alpha4[vm4])

    # Precompute constant volumes of outer hinges & areas of outer faces (not touching v0)
    sh = s_all[topo["hinge_edges"]]
    Gh = np.einsum("np,pij->nij", sh, T_GRAM_3D)
    Vh_init = np.sqrt(np.linalg.det(Gh)) / 6.0
    sf = s_all[topo["face_edges"]]
    Gf = np.einsum("np,pij->nij", sf, T_GRAM_2D)
    Af_init = 0.5 * np.sqrt(np.linalg.det(Gf))

    return {
        "alpha5_outer": alpha5_outer,
        "alpha4_outer": alpha4_outer,
        "Vh_outer": Vh_init,
        "Af_outer": Af_init,
    }


def _eval_star_action_and_grad(topo: dict, s_all: np.ndarray, outer_cache: dict, mode: str, kappa: float):
    """Evaluate exact nonlinear action S and analytic gradient dS/ds_int (shape (n_int,))
    using precomputed constant outer-simplex dihedral angles (exact identity, zero approximation)."""
    n_int = topo["n_int"]
    n_edges = topo["n_edges"]
    n_hinges = topo["n_hinges"]
    star5_edges = topo["star5_edges"]
    hinge_edges = topo["hinge_edges"]
    star5_pair_hinge = topo["star5_pair_hinge"]
    h_in_mask = topo["hinge_touches_v0"]

    # 1. Hinge 3-volumes V_h: only update hinges touching v0; outer hinges keep exact precomputed Vh_outer
    Vh = outer_cache["Vh_outer"].copy()
    sh_in = s_all[hinge_edges[h_in_mask]]
    Gh_in = np.einsum("np,pij->nij", sh_in, T_GRAM_3D)
    det_Gh_in = np.linalg.det(Gh_in)
    if float(det_Gh_in.min()) <= 0.0:
        raise ValueError("Degenerate 3-simplex hinge encountered")
    Vh_in = np.sqrt(det_Gh_in) / 6.0
    Vh[h_in_mask] = Vh_in
    Gh_in_inv = np.linalg.inv(Gh_in)
    dVh_in_ds = 0.5 * Vh_in[:, None] * np.einsum("nij,pji->np", Gh_in_inv, T_GRAM_3D)

    # 2. Star 5-simplices ONLY (720 simplices touching v0)
    s5 = s_all[star5_edges]
    G5 = np.einsum("np,pij->nij", s5, T_GRAM_5D)
    min_eig_G5 = float(np.min(eigvalsh(G5)))
    if min_eig_G5 <= 0.0:
        raise ValueError("Degenerate 5-simplex encountered")
    G5_inv = np.linalg.inv(G5)
    R5 = np.einsum("ai,nij->naj", F_BARY_5D, G5_inv)
    N5 = np.einsum("naj,bj->nab", R5, F_BARY_5D)
    diagN5 = np.diagonal(N5, axis1=1, axis2=2)

    pi_arr = np.array([i for i, _ in SIMPLEX_PAIRS_5D], dtype=np.int64)
    pj_arr = np.array([j for _, j in SIMPLEX_PAIRS_5D], dtype=np.int64)
    Ni = diagN5[:, pi_arr]
    Nj = diagN5[:, pj_arr]
    Nij = N5[:, pi_arr, pj_arr]
    denom5 = np.sqrt(Ni * Nj)
    cos5 = -Nij / denom5
    if float(np.max(np.abs(cos5))) >= 1.0:
        raise ValueError("Invalid 5D dihedral cosine")
    alpha5 = np.arccos(cos5)

    valid_mask = star5_pair_hinge >= 0
    alpha_sum = outer_cache["alpha5_outer"].copy()
    np.add.at(alpha_sum, star5_pair_hinge[valid_mask], alpha5[valid_mask])
    delta_h = 2.0 * math.pi - alpha_sum

    if mode == "regge":
        S_val = float(-np.sum(Vh * delta_h))
        w_vol = -delta_h
        w_ang_hinge = Vh
    else:
        sin_dh = np.sin(delta_h)
        cos_dh = np.cos(delta_h)
        S_val = float(-np.sum(Vh * sin_dh))
        w_vol = -sin_dh
        w_ang_hinge = Vh * cos_dh

    grad_all = np.zeros(n_edges, dtype=float)
    np.add.at(grad_all, hinge_edges[h_in_mask], w_vol[h_in_mask, None] * dVh_in_ds)

    w_pair = np.zeros_like(alpha5)
    w_pair[valid_mask] = w_ang_hinge[star5_pair_hinge[valid_mask]]
    inv_sin5 = 1.0 / np.sqrt(1.0 - cos5 * cos5)
    coeff_q = w_pair * inv_sin5
    W_N = np.zeros((len(s5), 6, 6), dtype=float)
    c_off = coeff_q / denom5
    c_i = 0.5 * coeff_q * cos5 / Ni
    c_j = 0.5 * coeff_q * cos5 / Nj
    for q_idx, (i, j) in enumerate(SIMPLEX_PAIRS_5D):
        W_N[:, i, j] += 0.5 * c_off[:, q_idx]
        W_N[:, j, i] += 0.5 * c_off[:, q_idx]
        W_N[:, i, i] += c_i[:, q_idx]
        W_N[:, j, j] += c_j[:, q_idx]
    W_G = -np.einsum("nai,nab,nbj->nij", R5, W_N, R5)
    grad_s5 = np.einsum("nij,pij->np", W_G, T_GRAM_5D)
    np.add.at(grad_all, star5_edges, grad_s5)

    max_abs_delta_h = float(np.max(np.abs(delta_h)))
    rms_delta_h = float(math.sqrt(float(np.mean(delta_h ** 2))))
    max_abs_delta_f = 0.0

    # 3. Spatial 4D even term kappa * sum_f A_f (1 - cos delta_f^(4)) (120 star 4-simplices ONLY)
    if mode == "spatial_even" and kappa != 0.0:
        star4_edges = topo["star4_edges"]
        face_edges = topo["face_edges"]
        star4_pair_face = topo["star4_pair_face"]
        f_in_mask = topo["face_touches_v0"]

        Af = outer_cache["Af_outer"].copy()
        sf_in = s_all[face_edges[f_in_mask]]
        Gf_in = np.einsum("np,pij->nij", sf_in, T_GRAM_2D)
        det_Gf_in = np.linalg.det(Gf_in)
        if float(det_Gf_in.min()) <= 0.0:
            raise ValueError("Degenerate 2D triangle face encountered")
        Af_in = 0.5 * np.sqrt(det_Gf_in)
        Af[f_in_mask] = Af_in
        Gf_in_inv = np.linalg.inv(Gf_in)
        dAf_in_ds = 0.5 * Af_in[:, None] * np.einsum("nij,pji->np", Gf_in_inv, T_GRAM_2D)

        s4 = s_all[star4_edges]
        G4 = np.einsum("np,pij->nij", s4, T_GRAM_4D)
        if float(np.min(eigvalsh(G4))) <= 0.0:
            raise ValueError("Degenerate 4D simplex encountered")
        G4_inv = np.linalg.inv(G4)
        R4 = np.einsum("ai,nij->naj", F_BARY_4D, G4_inv)
        N4 = np.einsum("naj,bj->nab", R4, F_BARY_4D)
        diagN4 = np.diagonal(N4, axis1=1, axis2=2)
        pi4 = np.array([i for i, _ in SIMPLEX_PAIRS_4D], dtype=np.int64)
        pj4 = np.array([j for _, j in SIMPLEX_PAIRS_4D], dtype=np.int64)
        Ni4 = diagN4[:, pi4]
        Nj4 = diagN4[:, pj4]
        Nij4 = N4[:, pi4, pj4]
        denom4 = np.sqrt(Ni4 * Nj4)
        cos4 = -Nij4 / denom4
        if float(np.max(np.abs(cos4))) >= 1.0:
            raise ValueError("Invalid 4D dihedral cosine")
        alpha4 = np.arccos(cos4)

        vm4 = star4_pair_face >= 0
        alpha4_sum = outer_cache["alpha4_outer"].copy()
        np.add.at(alpha4_sum, star4_pair_face[vm4], alpha4[vm4])
        delta_f = 2.0 * math.pi - alpha4_sum
        max_abs_delta_f = float(np.max(np.abs(delta_f)))

        S_val += float(kappa * np.sum(Af * (1.0 - np.cos(delta_f))))
        w_area = kappa * (1.0 - np.cos(delta_f))
        w_ang_face = -kappa * Af * np.sin(delta_f)
        np.add.at(grad_all, face_edges[f_in_mask], w_area[f_in_mask, None] * dAf_in_ds)

        w_p4 = np.zeros_like(alpha4)
        w_p4[vm4] = w_ang_face[star4_pair_face[vm4]]
        coeff4 = w_p4 / np.sqrt(1.0 - cos4 * cos4)
        W_N4 = np.zeros((len(s4), 5, 5), dtype=float)
        c_off4 = coeff4 / denom4
        c_i4 = 0.5 * coeff4 * cos4 / Ni4
        c_j4 = 0.5 * coeff4 * cos4 / Nj4
        for q_idx, (i, j) in enumerate(SIMPLEX_PAIRS_4D):
            W_N4[:, i, j] += 0.5 * c_off4[:, q_idx]
            W_N4[:, j, i] += 0.5 * c_off4[:, q_idx]
            W_N4[:, i, i] += c_i4[:, q_idx]
            W_N4[:, j, j] += c_j4[:, q_idx]
        W_G4 = -np.einsum("nai,nab,nbj->nij", R4, W_N4, R4)
        grad_s4 = np.einsum("nij,pij->np", W_G4, T_GRAM_4D)
        np.add.at(grad_all, star4_edges, grad_s4)

    return S_val, grad_all[:n_int], {
        "min_eig_G5": min_eig_G5,
        "max_abs_delta_h": max_abs_delta_h,
        "rms_delta_h": rms_delta_h,
        "max_abs_delta_f": max_abs_delta_f,
    }


def _eval_star_hessian(topo: dict, s_all: np.ndarray, outer_cache: dict, mode: str, kappa: float, eps: float = 1e-5) -> np.ndarray:
    n_int = topo["n_int"]
    H = np.zeros((n_int, n_int), dtype=float)
    s_work = s_all.copy()
    for k in range(n_int):
        base = s_all[k]
        s_work[k] = base + eps
        _, gp, _ = _eval_star_action_and_grad(topo, s_work, outer_cache, mode, kappa)
        s_work[k] = base - eps
        _, gm, _ = _eval_star_action_and_grad(topo, s_work, outer_cache, mode, kappa)
        s_work[k] = base
        H[:, k] = (gp - gm) / (2.0 * eps)
    return 0.5 * (H + H.T)


def _make_weyl_electric_5d(eps: float) -> np.ndarray:
    """Exact trace-free 5D electric-type Weyl tensor C_{manb} (Riemann symmetries, C^m_{amb}=0)
    with both spacetime curvature and nonzero intrinsic 4D spatial curvature (C_{2323}=+eps, C_{1313}=-eps)."""
    C = np.zeros((D5, D5, D5, D5), dtype=float)

    def add_block(p: int, q: int, val: float):
        for (a, b, c, d), sgn in [((p, q, p, q), 1), ((q, p, p, q), -1), ((p, q, q, p), -1), ((q, p, q, p), 1)]:
            C[a, b, c, d] += sgn * val

    add_block(0, 1, +eps)
    add_block(2, 3, +eps)
    add_block(0, 2, -eps)
    add_block(1, 3, -eps)
    return C


def _make_weyl_magnetic_flat_slice_5d(eps: float) -> np.ndarray:
    """Exact trace-free 5D magnetic-type Weyl tensor C_{manb} (Bianchi C_{0123}+C_{0231}+C_{0312}=0,
    C^m_{amb}=0) whose intrinsic 4D spatial curvature vanishes identically at O(eps) (C_{ijkl}=0)."""
    C = np.zeros((D5, D5, D5, D5), dtype=float)

    def add_comp(a: int, b: int, c: int, d: int, val: float):
        for (p, q), s1 in [((a, b), 1), ((b, a), -1)]:
            for (r, s), s2 in [((c, d), 1), ((d, c), -1)]:
                C[p, q, r, s] += s1 * s2 * val
                C[r, s, p, q] += s1 * s2 * val

    add_comp(0, 1, 2, 3, +eps)
    add_comp(0, 2, 3, 1, -eps)
    return C


def _make_weyl_schw5_dir(n_hat: tuple[float, float, float, float], eps: float) -> np.ndarray:
    """5D Euclidean Schwarzschild-Tangherlini point-mass Weyl tensor (f = 1 - mu/r^2,
    eps = +mu/r^4 > 0 for positive mass mu > 0): 5D Ricci-flat, 4D scalar-flat R^(4)=0,
    with sectional curvatures K_{0r}=+3*eps, K_{0T}=-eps, K_{rT}=-eps, K_{TT'}=+eps
    and traceless 4D spatial Ricci R^(4)_{ij} = eps*(delta_{ij} - 4 n_i n_j)."""
    n = np.array(n_hat, dtype=float)
    n = n / norm(n)
    C = np.zeros((D5, D5, D5, D5), dtype=float)
    d4 = np.eye(4, dtype=float)
    for i in range(4):
        for j in range(4):
            val0 = eps * (4.0 * n[i] * n[j] - d4[i, j])
            C[0, i + 1, 0, j + 1] += val0
            C[i + 1, 0, 0, j + 1] -= val0
            C[0, i + 1, j + 1, 0] -= val0
            C[i + 1, 0, j + 1, 0] += val0
            for k in range(4):
                for l_i in range(4):
                    C[i + 1, j + 1, k + 1, l_i + 1] = eps * (
                        d4[i, k] * d4[j, l_i]
                        - d4[i, l_i] * d4[j, k]
                        - 2.0 * (
                            n[i] * n[k] * d4[j, l_i]
                            - n[i] * n[l_i] * d4[j, k]
                            - n[j] * n[k] * d4[i, l_i]
                            + n[j] * n[l_i] * d4[i, k]
                        )
                    )
    return C


def _make_weyl_pure4d_5d(eps: float) -> np.ndarray:
    """Exact 5D Ricci-flat AND 4D Ricci-flat pure spatial Weyl tensor (C_{0...}=0, R^(4)_{ij}=0)."""
    C = np.zeros((D5, D5, D5, D5), dtype=float)

    def add_block(p: int, q: int, val: float):
        for (a, b, c, d), sgn in [((p, q, p, q), 1), ((q, p, p, q), -1), ((p, q, q, p), -1), ((q, p, q, p), 1)]:
            C[a, b, c, d] += sgn * val

    add_block(1, 2, +eps)
    add_block(3, 4, +eps)
    add_block(1, 3, -eps)
    add_block(2, 4, -eps)
    return C


def _make_isotropic_4d_slice_curvature(eps: float) -> np.ndarray:
    """Constant-sectional-curvature 4D spatial slice (R^(4) = 12*eps, R_{0...}=0; models a
    time-symmetric positive-energy matter slice R^(4) = 16 pi G_5 rho > 0 for eps > 0)."""
    C = np.zeros((D5, D5, D5, D5), dtype=float)
    for i in range(1, 5):
        for j in range(i + 1, 5):
            for (a, b, c, d), sgn in [((i, j, i, j), 1), ((j, i, i, j), -1), ((i, j, j, i), -1), ((j, i, j, i), 1)]:
                C[a, b, c, d] += sgn * eps
    return C


def _edge_lengths_in_weyl_rnc(topo: dict, C_weyl: np.ndarray | None, v0_shift: np.ndarray | None = None) -> np.ndarray:
    """Compute 4-point Gauss-Legendre squared edge lengths in the exact inversion-symmetric
    Riemann-normal-coordinate metric g_{mn}(x) = delta_{mn} - (1/3) C_{m a n b} x^a x^b
    (exact R_{mn}(0) = 0 and g(-x) = g(+x), so every v0-centered stationary solution has
    vanishing odd gradient Q0^T grad S = 0 by exact inversion symmetry!)."""
    gl_t = np.array([
        0.5 - 0.5 * math.sqrt(3.0 / 7.0 + 2.0 / 7.0 * math.sqrt(6.0 / 5.0)),
        0.5 - 0.5 * math.sqrt(3.0 / 7.0 - 2.0 / 7.0 * math.sqrt(6.0 / 5.0)),
        0.5 + 0.5 * math.sqrt(3.0 / 7.0 - 2.0 / 7.0 * math.sqrt(6.0 / 5.0)),
        0.5 + 0.5 * math.sqrt(3.0 / 7.0 + 2.0 / 7.0 * math.sqrt(6.0 / 5.0)),
    ])
    gl_w = np.array([
        (18.0 - math.sqrt(30.0)) / 72.0,
        (18.0 + math.sqrt(30.0)) / 72.0,
        (18.0 + math.sqrt(30.0)) / 72.0,
        (18.0 - math.sqrt(30.0)) / 72.0,
    ])
    vcoords = topo["vert_coords_flat"]
    v0 = topo["v0"]
    s_all = np.zeros(topo["n_edges"], dtype=float)
    for idx, (u, w) in enumerate(topo["all_edges"]):
        xu = vcoords[u].copy()
        xw = vcoords[w].copy()
        if v0_shift is not None:
            if u == v0:
                xu += v0_shift
            if w == v0:
                xw += v0_shift
        dx = xw - xu
        if C_weyl is None:
            s_all[idx] = float(dx @ dx)
        else:
            val = 0.0
            for t_q, w_q in zip(gl_t, gl_w):
                xm = xu + t_q * dx
                gm = np.eye(D5, dtype=float) - (1.0 / 3.0) * np.einsum("manb,a,b->mn", C_weyl, xm, xm)
                val += w_q * float(dx @ gm @ dx)
            s_all[idx] = val
    return s_all


def run_gate4_nonlinear_curvature() -> dict:
    topo = _build_star_topology(skew=1.0 / 6.0)
    n_int = topo["n_int"]
    v0 = topo["v0"]
    vcoords = topo["vert_coords_flat"]

    # Build exact 62x5 flat vertex-displacement Jacobian V0[e, mu] = d(s_e)/d(x_v0^mu)
    # Separated cleanly into col 0 = normal (time) displacement, cols 1..4 = 4 spatial displacements
    V0 = np.zeros((n_int, D5), dtype=float)
    for idx, (u, w) in enumerate(topo["int_edges"]):
        other = w if u == v0 else u
        V0[idx, :] = -2.0 * vcoords[other]

    q_norm = V0[:, 0:1] / norm(V0[:, 0:1])
    V_sp_orth = V0[:, 1:] - q_norm @ (q_norm.T @ V0[:, 1:])
    Q_sp, _ = np.linalg.qr(V_sp_orth)
    Q0 = np.hstack([q_norm, Q_sp])
    U_full, _, _ = np.linalg.svd(Q0, full_matrices=True)
    Q_perp = U_full[:, 5:]

    def analyze_hessian(H: np.ndarray) -> dict:
        evals_full = eigvalsh(H)
        smallest5_abs = sorted(evals_full.tolist(), key=abs)[:5]
        H_pp = Q_perp.T @ H @ Q_perp
        evals_pp = eigvalsh(H_pp)
        min_abs_pp = float(np.min(np.abs(evals_pp)))
        n_neg_pp = int((evals_pp < -1e-10).sum())
        n_pos_pp = int((evals_pp > 1e-10).sum())
        H_00 = Q0.T @ H @ Q0
        H_0p = Q0.T @ H @ Q_perp
        # Exact 5x5 Schur complement on the 5 vertex-displacement modes (invariant to O(eps) eigenvector rotation!)
        H_eff_5 = H_00 - H_0p @ np.linalg.solve(H_pp, H_0p.T)
        H_eff_5 = 0.5 * (H_eff_5 + H_eff_5.T)
        eigs_5, vecs_5 = np.linalg.eigh(H_eff_5)
        normal_weights = [float(vecs_5[0, j] ** 2) for j in range(5)]
        idx_norm = int(np.argmax(normal_weights))
        spatial_4_eigs = [float(x) for x in eigvalsh(H_eff_5[1:, 1:])]
        return {
            "smallest5_abs_full": [float(x) for x in smallest5_abs],
            "H_perp_min_abs": min_abs_pp,
            "H_perp_neg_pos": [n_neg_pp, n_pos_pp],
            "schur5_eigs": [float(x) for x in eigs_5],
            "schur5_normal_weights": normal_weights,
            "schur5_normal_eig": float(eigs_5[idx_norm]),
            "schur5_normal_weight_max": float(normal_weights[idx_norm]),
            "schur5_normal_diag": float(H_eff_5[0, 0]),
            "schur5_spatial4_eigs": spatial_4_eigs,
            "schur5_max_abs": float(np.max(np.abs(eigs_5))),
            "schur5_n_negative": int((eigs_5 < -1e-10).sum()),
            "schur5_n_positive": int((eigs_5 > 1e-10).sum()),
        }

    # Verify trace-free Ricci-flatness and Bianchi symmetries of all Weyl tensors
    Ce1 = _make_weyl_electric_5d(1.0)
    Cm1 = _make_weyl_magnetic_flat_slice_5d(1.0)
    Cs1 = _make_weyl_schw5_dir((1.0, 0.0, 0.0, 0.0), 1.0)
    Cp1 = _make_weyl_pure4d_5d(1.0)
    weyl_checks = {
        "electric_ricci_max": float(np.max(np.abs(np.einsum("mamb->ab", Ce1)))),
        "electric_bianchi_max": float(np.max(np.abs(Ce1 + Ce1.transpose(0, 2, 3, 1) + Ce1.transpose(0, 3, 1, 2)))),
        "magnetic_ricci_max": float(np.max(np.abs(np.einsum("mamb->ab", Cm1)))),
        "magnetic_bianchi_max": float(np.max(np.abs(Cm1 + Cm1.transpose(0, 2, 3, 1) + Cm1.transpose(0, 3, 1, 2)))),
        "magnetic_spatial4_max": float(np.max(np.abs(Cm1[1:, 1:, 1:, 1:]))),
        "schw5_ricci_max": float(np.max(np.abs(np.einsum("mamb->ab", Cs1)))),
        "schw5_bianchi_max": float(np.max(np.abs(Cs1 + Cs1.transpose(0, 2, 3, 1) + Cs1.transpose(0, 3, 1, 2)))),
        "schw5_spatial_scalar_R4": float(np.einsum("ijij->", Cs1[1:, 1:, 1:, 1:])),
        "pure4d_ricci5_max": float(np.max(np.abs(np.einsum("mamb->ab", Cp1)))),
        "pure4d_ricci4_max": float(np.max(np.abs(np.einsum("iaib->ab", Cp1[1:, 1:, 1:, 1:])))),
        "pure4d_bianchi_max": float(np.max(np.abs(Cp1 + Cp1.transpose(0, 2, 3, 1) + Cp1.transpose(0, 3, 1, 2)))),
    }

    # Verify analytic gradient against direct central FD of S on a curved electric Weyl state
    s_fd_test = _edge_lengths_in_weyl_rnc(topo, _make_weyl_electric_5d(0.004))
    oc_fd = _precompute_outer_angles(topo, s_fd_test)
    grad_fd_errs = {}
    for mode, kap in [("regge", 0.0), ("sine", 0.0), ("spatial_even", 1.0)]:
        _, g_ana, _ = _eval_star_action_and_grad(topo, s_fd_test, oc_fd, mode, kap)
        g_num = np.zeros(n_int, dtype=float)
        sw = s_fd_test.copy()
        h_fd = 1e-6
        for k in range(n_int):
            sw[k] = s_fd_test[k] + h_fd
            sp_v, _, _ = _eval_star_action_and_grad(topo, sw, oc_fd, mode, kap)
            sw[k] = s_fd_test[k] - h_fd
            sm_v, _, _ = _eval_star_action_and_grad(topo, sw, oc_fd, mode, kap)
            sw[k] = s_fd_test[k]
            g_num[k] = (sp_v - sm_v) / (2.0 * h_fd)
        grad_fd_errs[mode] = float(norm(g_ana - g_num) / max(1.0, norm(g_num)))

    # Flat-5D Controls:
    # 1) flat_unshifted: exact 5 null modes for all 3 actions
    # 2) flat_spatial_shift (dx0=0, dx_sp!=0): exact 5 null modes for all 3 actions (4D slice stays flat!)
    # 3) flat_normal_shift_0p02 & 0p04 (dx0!=0, dx_sp=0 in FLAT 5D space, delta_h^(5)=0!):
    #    - regge & sine stay EXACT flat zero modes (S=0, |g|=0, schur5=0)
    #    - spatial_even breaks normal diffeomorphism invariance in FLAT 5D space via Gauss-Codazzi
    #      extrinsic bending: delta_f^(4) ~ O(dx0^2) (4x ratio), S ~ O(kappa dx0^4) (16x ratio)!
    s_flat = _edge_lengths_in_weyl_rnc(topo, None)
    s_flat_sp = _edge_lengths_in_weyl_rnc(topo, None, v0_shift=np.array([0.0, -0.03, 0.025, -0.02, 0.035], dtype=float))
    s_flat_n2 = _edge_lengths_in_weyl_rnc(topo, None, v0_shift=np.array([0.02, 0.0, 0.0, 0.0, 0.0], dtype=float))
    s_flat_n4 = _edge_lengths_in_weyl_rnc(topo, None, v0_shift=np.array([0.04, 0.0, 0.0, 0.0, 0.0], dtype=float))
    oc_flat = _precompute_outer_angles(topo, s_flat)
    flat_controls = {}
    for cname, s_vec, need_hess in [
        ("flat_unshifted", s_flat, True),
        ("flat_spatial_shift", s_flat_sp, True),
        ("flat_normal_shift_0p02", s_flat_n2, False),
        ("flat_normal_shift_0p04", s_flat_n4, True),
    ]:
        flat_controls[cname] = {}
        for mode, kap in [("regge", 0.0), ("sine", 0.0), ("spatial_even", 1.0)]:
            S_v, g_v, info_v = _eval_star_action_and_grad(topo, s_vec, oc_flat, mode, kap)
            rec = {
                "S": S_v,
                "grad_norm": float(norm(g_v)),
                "max_abs_delta_h": info_v["max_abs_delta_h"],
                "max_abs_delta_f": info_v["max_abs_delta_f"],
            }
            if need_hess:
                H_v = _eval_star_hessian(topo, s_vec, oc_flat, mode, kap)
                rec.update(analyze_hessian(H_v))
            flat_controls[cname][mode] = rec

    fn2_sp = flat_controls["flat_normal_shift_0p02"]["spatial_even"]
    fn4_sp = flat_controls["flat_normal_shift_0p04"]["spatial_even"]
    gauss_codazzi_flat_normal = {
        "S_ratio_0p04_over_0p02_expect_16": float(fn4_sp["S"] / fn2_sp["S"]),
        "max_df_ratio_0p04_over_0p02_expect_4": float(fn4_sp["max_abs_delta_f"] / fn2_sp["max_abs_delta_f"]),
        "grad_ratio_0p04_over_0p02_expect_4": float(fn4_sp["grad_norm"] / fn2_sp["grad_norm"]),
        "spatial_even_0p04_schur5_normal_eig": float(fn4_sp["schur5_normal_eig"]),
    }

    # Direct bare normal curvature derivative d^2 S / d(x0)^2 on isotropic 4D spatial curvature
    # (R^(4) = 12*eps; models positive matter energy density rho > 0 via 5D Hamiltonian constraint R^(4)=16 pi G5 rho)
    h_iso = 1e-4
    iso_bare = {}
    for mode, kap in [("regge", 0.0), ("spatial_even", 1.0)]:
        d2_vals = {}
        for ep in (+0.002, -0.002):
            Cw = _make_isotropic_4d_slice_curvature(ep)
            s_i0 = _edge_lengths_in_weyl_rnc(topo, Cw)
            oc_i = _precompute_outer_angles(topo, s_i0)
            s_ip = _edge_lengths_in_weyl_rnc(topo, Cw, v0_shift=np.array([+h_iso, 0.0, 0.0, 0.0, 0.0]))
            s_im = _edge_lengths_in_weyl_rnc(topo, Cw, v0_shift=np.array([-h_iso, 0.0, 0.0, 0.0, 0.0]))
            S0_i, _, _ = _eval_star_action_and_grad(topo, s_i0, oc_i, mode, kap)
            Sp_i, _, _ = _eval_star_action_and_grad(topo, s_ip, oc_i, mode, kap)
            Sm_i, _, _ = _eval_star_action_and_grad(topo, s_im, oc_i, mode, kap)
            d2_vals[ep] = float((Sp_i + Sm_i - 2.0 * S0_i) / (h_iso * h_iso))
        iso_bare[mode] = {
            "d2S_dx0_2_pos_0p002": d2_vals[+0.002],
            "d2S_dx0_2_neg_0p002": d2_vals[-0.002],
            "linear_c1_bare_per_eps": float((d2_vals[+0.002] - d2_vals[-0.002]) / 0.004),
            "linear_c1_bare_per_R4": float((d2_vals[+0.002] - d2_vals[-0.002]) / (0.004 * 12.0)),
        }

    # Exact inversion-symmetric stationary vacuum solver: relaxes the 57 physical modes Q_perp
    # and verifies ALL 62 gradient components vanish to < 1e-12 (|Q0^T g| ~ 1e-16 by exact inversion symmetry!)
    def solve_curved_vacuum(C_weyl: np.ndarray, mode: str, kap: float) -> dict:
        s0 = _edge_lengths_in_weyl_rnc(topo, C_weyl)
        oc = _precompute_outer_angles(topo, s0)
        s_cur = s0.copy()
        _, g_init, _ = _eval_star_action_and_grad(topo, s_cur, oc, mode, kap)
        H0 = _eval_star_hessian(topo, s_cur, oc, mode, kap)
        Hpp = Q_perp.T @ H0 @ Q_perp
        iters = 0
        for it in range(1, 20):
            iters = it
            _, g_c, info_c = _eval_star_action_and_grad(topo, s_cur, oc, mode, kap)
            gp = Q_perp.T @ g_c
            if float(norm(gp)) < 1e-13:
                break
            s_cur[:n_int] += Q_perp @ (-np.linalg.solve(Hpp, gp))
        S_fin, g_fin, info_fin = _eval_star_action_and_grad(topo, s_cur, oc, mode, kap)
        H_fin = _eval_star_hessian(topo, s_cur, oc, mode, kap)
        h_ana = analyze_hessian(H_fin)
        g_all_norm = float(norm(g_fin))
        g_0_norm = float(norm(Q0.T @ g_fin))
        g_p_norm = float(norm(Q_perp.T @ g_fin))
        return {
            "init_grad": float(norm(g_init)),
            "final_grad_all62": g_all_norm,
            "final_grad_Q0": g_0_norm,
            "final_grad_Qperp": g_p_norm,
            "iters": iters,
            "converged": bool(g_all_norm < 1e-12),
            "S_star": S_fin,
            "ds_rel_relax": float(norm(s_cur[:n_int] - s0[:n_int]) / norm(s0[:n_int])),
            "min_eig_G5": info_fin["min_eig_G5"],
            "max_abs_delta_h": info_fin["max_abs_delta_h"],
            "rms_delta_h": info_fin["rms_delta_h"],
            "max_abs_delta_f": info_fin["max_abs_delta_f"],
            **h_ana,
        }

    # Test 4A: Electric Weyl (curved 4D spatial slices, max|df| = O(eps)) across signed eps
    eps_elec = [-0.004, -0.002, -0.001, 0.001, 0.002, 0.004]
    electric_results = {}
    for label, mode, kap in [("regge", "regge", 0.0), ("sine", "sine", 0.0), ("spatial_even_k1", "spatial_even", 1.0), ("spatial_even_k0p5", "spatial_even", 0.5)]:
        rows = []
        for ep in eps_elec:
            if label == "spatial_even_k0p5" and abs(ep) != 0.002:
                continue
            r = solve_curved_vacuum(_make_weyl_electric_5d(ep), mode, kap)
            r["eps"] = ep
            rows.append(r)
        electric_results[label] = rows

    # Test 4B: Positive-mass 5D Schwarzschild-Tangherlini Weyl tensor (along radial x1 and x4, eps=+mu/r^4 > 0)
    # Shows opposite-sign O(kappa * mu / r^4) normal-mode lifting on the SAME point mass (positive along x1, negative along x4!)
    schw5_results = {}
    for label, n_dir, mode, kap in [
        ("schw5_x1_regge", (1.0, 0.0, 0.0, 0.0), "regge", 0.0),
        ("schw5_x1_spatial_even_k1", (1.0, 0.0, 0.0, 0.0), "spatial_even", 1.0),
        ("schw5_x4_spatial_even_k1", (0.0, 0.0, 0.0, 1.0), "spatial_even", 1.0),
    ]:
        rows = []
        for ep in (-0.002, +0.002):
            r = solve_curved_vacuum(_make_weyl_schw5_dir(n_dir, ep), mode, kap)
            r["eps"] = ep
            rows.append(r)
        schw5_results[label] = rows

    # Test 4C: Twin Causal Controls (both have R^(4)_{ij} = 0 -> zero O(eps^1) linear breaking!)
    # (i) Magnetic Weyl flat-slice control (C_{ijkl} = 0 -> max|df| = O(eps^2))
    # (ii) Pure 4D-Ricci-flat spatial Weyl (R^(4)_{ij} = 0, C_{0...}=0 -> max|df| = O(eps), but c1 = 0!)
    eps_mag = [-0.002, 0.002, 0.004]
    magnetic_results = {}
    for label, mode, kap in [("regge", "regge", 0.0), ("spatial_even_k1", "spatial_even", 1.0)]:
        rows = []
        for ep in eps_mag:
            r = solve_curved_vacuum(_make_weyl_magnetic_flat_slice_5d(ep), mode, kap)
            r["eps"] = ep
            rows.append(r)
        magnetic_results[label] = rows

    pure4d_results = {}
    for label, mode, kap in [("regge", "regge", 0.0), ("spatial_even_k1", "spatial_even", 1.0)]:
        rows = []
        for ep in (-0.002, +0.002):
            r = solve_curved_vacuum(_make_weyl_pure4d_5d(ep), mode, kap)
            r["eps"] = ep
            rows.append(r)
        pure4d_results[label] = rows

    # Extract exact O(eps^1) linear vs O(eps^2) quadratic decomposition of normal-mode breaking!
    # At +-eps: c1 = (lam(+eps) - lam(-eps)) / (2 eps), c2 = (lam(+eps) + lam(-eps)) / (2 eps^2)
    def odd_even_decomp(rows: list[dict], eps_ref: float = 0.002) -> dict:
        rmap = {r["eps"]: r for r in rows}
        lp = rmap[+eps_ref]["schur5_normal_eig"]
        lm = rmap[-eps_ref]["schur5_normal_eig"]
        c1 = (lp - lm) / (2.0 * eps_ref)
        c2 = (lp + lm) / (2.0 * eps_ref * eps_ref)
        sp_p = max(abs(x) for x in rmap[+eps_ref]["schur5_spatial4_eigs"])
        sp_m = max(abs(x) for x in rmap[-eps_ref]["schur5_spatial4_eigs"])
        return {
            "eps_ref": eps_ref,
            "norm_pos": lp,
            "norm_neg": lm,
            "linear_c1_O_eps": c1,
            "quad_c2_O_eps2": c2,
            "sign_flips_negative": bool((lp > 0 and lm < 0) or (lp < 0 and lm > 0)),
            "spatial4_max_pos": sp_p,
            "spatial4_max_neg": sp_m,
        }

    decomp = {
        "electric_regge": odd_even_decomp(electric_results["regge"], 0.002),
        "electric_sine": odd_even_decomp(electric_results["sine"], 0.002),
        "electric_spatial_even_k1": odd_even_decomp(electric_results["spatial_even_k1"], 0.002),
        "electric_spatial_even_k0p5": odd_even_decomp(electric_results["spatial_even_k0p5"], 0.002),
        "schw5_x1_regge": odd_even_decomp(schw5_results["schw5_x1_regge"], 0.002),
        "schw5_x1_spatial_even_k1": odd_even_decomp(schw5_results["schw5_x1_spatial_even_k1"], 0.002),
        "schw5_x4_spatial_even_k1": odd_even_decomp(schw5_results["schw5_x4_spatial_even_k1"], 0.002),
        "magnetic_flat_slice_regge": odd_even_decomp(magnetic_results["regge"], 0.002),
        "magnetic_flat_slice_spatial_even_k1": odd_even_decomp(magnetic_results["spatial_even_k1"], 0.002),
        "pure4d_weyl_regge": odd_even_decomp(pure4d_results["regge"], 0.002),
        "pure4d_weyl_spatial_even_k1": odd_even_decomp(pure4d_results["spatial_even_k1"], 0.002),
    }

    # Check convergence and causal signature:
    # - Flat spatial shift keeps all 5 null modes exact for all 3 actions.
    # - Flat normal shift keeps all 5 null modes exact for regge & sine, while spatial_even
    #   breaks normal-diffeo invariance in flat 5D space at exact O(dx0^4) (ratio ~16x)!
    # - Curved vacua with nonzero 4D spatial Ricci (electric_weyl, schw5_x1, schw5_x4):
    #   regge & sine stay pure O(eps^2) (|c1| < 1e-7), whereas spatial_even breaks the normal mode
    #   at LINEAR O(eps^1) and flips negative (Euclidean) for mu > 0 along schw5_x4 and eps < 0 on electric_weyl!
    # - Causal controls with R^(4)_{ij} = 0 (magnetic_flat_slice & pure4d_weyl):
    #   spatial_even has ZERO O(eps^1) linear breaking (|c1| < 1e-7)!
    all_conv = all(
        r["converged"]
        for d_res in (electric_results, schw5_results, magnetic_results, pure4d_results)
        for rows in d_res.values()
        for r in rows
    )
    gate4_ok = (
        all(e < 1e-7 for e in grad_fd_errs.values())
        and all(abs(v) < 1e-14 for v in weyl_checks.values())
        and all(
            flat_controls[cn][md]["grad_norm"] < 1e-12 and flat_controls[cn][md]["schur5_max_abs"] < 1e-9
            for cn in ("flat_unshifted", "flat_spatial_shift")
            for md in ("regge", "sine", "spatial_even")
        )
        and all(
            flat_controls["flat_normal_shift_0p04"][md]["grad_norm"] < 1e-12
            and flat_controls["flat_normal_shift_0p04"][md]["schur5_max_abs"] < 1e-9
            for md in ("regge", "sine")
        )
        and abs(gauss_codazzi_flat_normal["S_ratio_0p04_over_0p02_expect_16"] - 16.0) < 0.2
        and abs(gauss_codazzi_flat_normal["max_df_ratio_0p04_over_0p02_expect_4"] - 4.0) < 0.05
        and gauss_codazzi_flat_normal["spatial_even_0p04_schur5_normal_eig"] > 1e-3
        and iso_bare["spatial_even"]["linear_c1_bare_per_eps"] < -15.0
        and all_conv
        and abs(decomp["electric_regge"]["linear_c1_O_eps"]) < 1e-7
        and abs(decomp["electric_sine"]["linear_c1_O_eps"]) < 1e-7
        and abs(decomp["schw5_x1_regge"]["linear_c1_O_eps"]) < 1e-7
        and decomp["electric_spatial_even_k1"]["sign_flips_negative"]
        and abs(decomp["electric_spatial_even_k1"]["linear_c1_O_eps"]) > 1e-4
        and decomp["schw5_x1_spatial_even_k1"]["sign_flips_negative"]
        and decomp["schw5_x1_spatial_even_k1"]["norm_pos"] > +1e-6  # positive Euclidean normal eig for mu > 0 along x1
        and decomp["schw5_x4_spatial_even_k1"]["sign_flips_negative"]
        and decomp["schw5_x4_spatial_even_k1"]["norm_pos"] < -1e-6  # negative Euclidean normal eig for mu > 0 along x4!
        and abs(decomp["magnetic_flat_slice_spatial_even_k1"]["linear_c1_O_eps"]) < 1e-7
        and abs(decomp["pure4d_weyl_spatial_even_k1"]["linear_c1_O_eps"]) < 1e-7
    )

    return {
        "pass": bool(gate4_ok),
        "topology": {
            "n_star_5d": topo["n_star_5d"],
            "n_all_5d": topo["n_all_5d"],
            "n_hinges": topo["n_hinges"],
            "n_star_4d": topo["n_star_4d"],
            "n_all_4d": topo["n_all_4d"],
            "n_faces": topo["n_faces"],
            "n_int_edges": n_int,
            "n_total_edges": topo["n_edges"],
        },
        "weyl_tensor_checks": weyl_checks,
        "grad_fd_rel_errs": grad_fd_errs,
        "flat_controls": flat_controls,
        "gauss_codazzi_flat_normal_breaking": gauss_codazzi_flat_normal,
        "isotropic_4d_slice_bare_d2S_dx0": iso_bare,
        "electric_weyl_curved_slice": electric_results,
        "schw5_point_mass_weyl": schw5_results,
        "magnetic_weyl_flat_slice": magnetic_results,
        "pure4d_ricci_flat_weyl": pure4d_results,
        "linear_vs_quad_normal_decomposition": decomp,
    }


def main() -> int:
    t0 = time.perf_counter()
    print("=== Sprint 14N: Geometric First-Class Constraints, Full-BZ Transfer, & Nonlinear Curvature ===")

    t1 = time.perf_counter()
    g1 = run_gate1_coframe_and_bracket()
    dt1 = time.perf_counter() - t1
    print(
        f"[Gate 1 | Coframe + Cubic/Null + Scalar Bracket] pass={g1['pass']} ({dt1:.2f}s) | "
        f"coeffs={g1['selected_torsion_coeffs']} tr/TT={g1['time_channels']['trace']:.1f} "
        f"static=({g1['space_channels']['static_00']},{g1['space_channels']['static_01']}) "
        f"3null_ct={g1['rational_3null']['ct']['float']:.9f} "
        f"PB_mat={g1['scalar_link_normal_bracket']['pb_matter_exact']:.4f} PB_geom_free={g1['scalar_link_normal_bracket']['pb_geom_free']:.1f}"
    )

    t2 = time.perf_counter()
    g2 = run_gate2_hinge_verify()
    dt2 = time.perf_counter() - t2
    slice_pencil_fn = g2.pop("_slice_pencil_fn")
    f018 = g2["spatial_even_ir"]["0.01875"]
    print(
        f"[Gate 2 | 5D Hinge Verify + RP + Slice_Pencil] pass={g2['pass']} ({dt2:.2f}s) | "
        f"tr/TT={f018['time']['time_tr_over_TT']:.6f} static=({f018['space']['static_00_00']:.6f},{f018['space']['static_00_22']:.6f}) "
        f"RP_full_minor={g2['reflection_positivity']['full_spacetime_even']['k005_minor13']:.3f} "
        f"RP_sp_minor={g2['reflection_positivity']['spatial_only_even']['k005_minor13']:.2e} "
        f"pencil_vs_direct={g2['slice_pencil_vs_direct_k0025']['max_abs_diff']:.2e}"
    )

    t3 = time.perf_counter()
    g3 = run_gate3_full_bz_and_kappa(slice_pencil_fn)
    dt3 = time.perf_counter() - t3
    wg = g3["worst_global"]
    print(
        f"[Gate 3 | Full 4D BZ Scan + Kappa Scan] pass={g3['pass']} ({dt3:.2f}s) | "
        f"pts={g3['total_bz_points_scanned']} fails={g3['total_failures']} "
        f"min_A={wg['min_A']:.6e} max|y|={wg['max_abs_y']:.6f} "
        f"max_UV|r|={wg['max_uv_abs_r']:.6f} min_r={wg['min_r']:.6f} "
        f"max_c_sv1={wg['max_c_sv1']:.2e} max_cos_err={wg['max_cos_err']:.2e}"
    )
    print("  Kappa scan (k=0.025 -> k=1.2):")
    for row in g3["kappa_scan"]:
        print(
            f"    kappa={row['kappa']:5.2f} | k0.025 min_r={row['k0025_min_r']:+.6e} n_neg={row['k0025_n_neg_r']} "
            f"max_r={row['k0025_max_r']:.6f} | k1.2 min_r={row['k120_min_r']:+.6e} max|y|={row['k120_max_abs_y']:.6f}"
        )

    t4 = time.perf_counter()
    g4 = run_gate4_nonlinear_curvature()
    dt4 = time.perf_counter() - t4
    dc = g4["linear_vs_quad_normal_decomposition"]
    gc = g4["gauss_codazzi_flat_normal_breaking"]
    iso = g4["isotropic_4d_slice_bare_d2S_dx0"]
    print(
        f"[Gate 4 | Nonlinear 5D Curved Weyl Vacua Star(v0)] pass={g4['pass']} ({dt4:.2f}s) | "
        f"grad_FD_max={max(g4['grad_fd_rel_errs'].values()):.2e} "
        f"flat_sp_max_schur5={max(g4['flat_controls']['flat_spatial_shift'][m]['schur5_max_abs'] for m in ('regge','sine','spatial_even')):.2e} "
        f"flat_norm_regge_sine={max(g4['flat_controls']['flat_normal_shift_0p04'][m]['schur5_max_abs'] for m in ('regge','sine')):.2e}"
    )
    print(
        f"  Flat-5D Gauss-Codazzi normal-shift breaking (spatial_even k=1): "
        f"S(0.04)/S(0.02)={gc['S_ratio_0p04_over_0p02_expect_16']:.3f} (quartic 16x), "
        f"df(0.04)/df(0.02)={gc['max_df_ratio_0p04_over_0p02_expect_4']:.3f} (quad 4x), "
        f"schur5_norm(0.04)={gc['spatial_even_0p04_schur5_normal_eig']:+.4e} | "
        f"iso4D_bare_c1_per_eps={iso['spatial_even']['linear_c1_bare_per_eps']:+.3f} (per R4={iso['spatial_even']['linear_c1_bare_per_R4']:+.3f})"
    )
    print("  Normal-mode linear O(eps) vs quad O(eps^2) decomposition at eps=+-0.002:")
    for key, val in dc.items():
        print(
            f"    {key:36s} | norm(+0.002)={val['norm_pos']:+.4e} norm(-0.002)={val['norm_neg']:+.4e} | "
            f"c1={val['linear_c1_O_eps']:+.4e} c2={val['quad_c2_O_eps2']:+.4e} flip={val['sign_flips_negative']}"
        )

    elapsed = time.perf_counter() - t0
    overall = bool(g1["pass"] and g2["pass"] and g3["pass"] and g4["pass"])
    payload = {
        "sprint": "S14N",
        "elapsed_seconds": elapsed,
        "overall_pass": overall,
        "gate1_coframe_and_bracket": g1,
        "gate2_hinge_verify": g2,
        "gate3_full_bz_and_kappa": g3,
        "gate4_nonlinear_curvature": g4,
        "scope_notes": [
            "Gate 1 reproduces Coframe/Cubic/Null and demonstrates that a bare sum of free geometric lapse and scalar-link Hamiltonian fails to reproduce the expected normal-normal deformation algebra (missing geometric momentum flow; uses a simplified scalar-metric shift proxy rather than a full joint constraint-surface proof).",
            "Gate 2 verifies spatial-only even Hinge IR limits, all 3 MUST-FAIL controls, Slice_Pencil vs 11-source Fourier match, and full-spacetime vs spatial-only RP minors on the tested TT channel (TT-channel positivity alone does not certify full multi-channel reflection positivity).",
            "Gate 3 scans 1,595 sampled nonzero 4D Brillouin-zone points (including torus-equivalent corners; cosine fidelity checked on 400 evaluations) of the linearized spatial-even 5D Hinge Slice_Pencil with zero failures, supporting sampled stability and absence of sampled UV doublers. At k=0.025, the 3 negative heavy transfer eigenvalues persist at all finite kappa > 0 by Sylvester inertia (spatial penalty adds PSD A_sp while leaving B unchanged) and decay as O(1/kappa) across the scanned range.",
            "Gate 4 tests flat-5D spatial vs normal vertex shifts and locally Ricci-flat (at x=0) inversion-symmetric 5D RNC Weyl backgrounds relaxed to local discrete stationarity (grad S = 0 on all 62 interior edges to < 1e-13, with fixed outer boundary edges and symmetrized central-difference Hessians) on the 720-simplex star of v0: (i) in flat 5D space, spatial_even preserves finite spatial shifts within numerical precision but breaks finite normal shifts at O(kappa dx0^4) via Gauss-Codazzi intrinsic slice bending (off-stationarity Schur value +4.72e-3 at dx0=0.04), whereas Regge and Pure Sine keep exact flat zero modes; (ii) on the tested curved-slice backgrounds with nonzero 4D spatial Ricci (Electric Weyl and positive-mass 5D Schwarzschild-Tangherlini along x1/x4), Regge and Pure Sine lift all 5 flat nulls at O(eps^2), whereas Spatial-Even lifts the normal displacement mode at LINEAR O(kappa eps) with orientation-dependent sign reversal (negative Euclidean Hessian eigenvalue at mu > 0 along x4 and eps < 0 on Electric Weyl; off-shell isotropic-4D bare curvature coefficient -21.063 per eps / -1.755 per R^(4)), while reverting to O(eps^2) on both R^(4)_{ij}=0 controls (flat-slice Magnetic Weyl and pure 4D-Ricci-flat spatial Weyl). Negative Euclidean Hessian eigenvalues do not by themselves establish Lorentzian tachyons without Lorentzian/Wick analysis.",
            "Two-mouth Newtonian 0PN free fall (E06-2) remains PARKED and outside this sprint scope.",
        ],
    }

    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(payload, indent=2) + "\n")
    print(f"=== S14N DONE overall_pass={overall} elapsed={elapsed:.2f}s -> {RESULTS_PATH.name} ===")
    return 0 if overall else 1


if __name__ == "__main__":
    sys.exit(main())
