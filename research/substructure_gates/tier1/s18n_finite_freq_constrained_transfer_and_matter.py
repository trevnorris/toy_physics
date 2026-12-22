#!/usr/bin/env python3
"""Tier-1 Sprint 18N: Neutral Sector — Independent Verification of Local/Tangent/Square/
Select/Load/Backreaction/Curvature/Multiplier; Finite-Frequency (q != 0) Covariant
Finite-Element Scalar Matter Exchange & Multi-Column Width Scaling (1-col, 2-col, 2x2);
and Constrained-Transfer 1-Slab-vs-2-Slab Composition with Gaussian Multiplier Determinants.

Four independent first-principles physics gates (zero MC, zero AST assertions,
zero _scratch/ reads; imports committed sibling S16N and S17N builders):
  Gate 1: Independent verification of all Sprint 18 neutral companions:
          - 1A (Local + Tangent + Square): Fast analytic + batched-complex-step
            62 x nc StarFanMesh Hessian verified against 5 complex-step directional
            derivatives (<1e-12); unpinned symmetry-projected curved pure-spatial
            Weyl strip across 1..4 columns (122, 240, 358, 476 edges, s_1 =
            0.2145 -> 0.3211 -> 0.3475 -> 0.3554 vs flat 0.0633 -> 0.0876) plus
            2x2 compact squares (1,2) and (1,3) (468 edges, flat 0.10630, curved
            0.36163 vs 0.41401).
          - 1B (Select + Recentered Frame): Purely flat-manifold O(eps^2) reduced-
            action stationarity predicts |t| = 0.0033173 a (max|dL| = 0.00696356),
            matching nonlinear curved sequence 0.007035 -> 0.006999 -> 0.006981;
            recentered flat frame drops 1/eps^2 projected inverse (45.7 -> 760.9)
            to constant 3.39 -> 3.38.
          - 1C (Load + Backreaction): Covariant finite-element massless scalar
            action on 1,200 periodic 5-simplices (flat Ward <1e-13, scalar EOM
            <1e-13, analytic Hessian vs FD <1e-8) reproduces finite static soft
            compliance 5.49e-5 (0.64% of hard 8.56e-3) and smooth nonlinear
            coupled S_g + j S_m compliance chi = 0.00862..0.00865 across
            j/eps in [0, 0.4].
          - 1D (Curvature): Kills positive shared hinge-square +c sum V_h delta_h^2
            (c_crit = 0.827624) via exact 2-state site mirror reflection positivity
            violation (min_eig = -0.002555 < 0, det = -0.005116 < 0 on a flat
            mirror plane with both amp=0 and amp=0.05 adjacent-layer corrugation).
          - 1E (Multiplier): Verifies the 2-sharp O(1/eps) + 2-finite O(1) split
            of the 4 negative crossing modes C^{-1/2} B at q in {0, 0.83, pi}
            across eps in {0.004, 0.002, 0.001, -0.002}.
  Gate 2: Decisive Neutral Kill-Test #1 — Finite-Frequency (q != 0) Covariant
          Scalar Matter Exchange, Species/Channel Universality, & Multi-Column
          Interior Scaling:
          - 2A (1-col across q in {0, 0.20, 0.83, pi}, eps in {0.004, 0.002, 0.001,
            -0.002}, and 4 Bloch-conforming covariant stress channels x1-x1, x1-x2,
            x0-x1, and Bloch plane-wave x0-x0): Exact boundary-driven on-shell
            Bloch scalar stress J(q) satisfies flat recentered Ward
            ||V_f(q)^H J_f(q)|| < 1e-13 at every q. Decomposes E_full(q, eps) -
            E_flat_shift(q) into (i) negative broken-lapse E_neg(2*nc) (verified
            >=99.9% subspace overlap on 1-col and >=99.4% on 2-col/sq_12 with flat
            lapse V_f[:, 0::5]), (ii) positive broken-tangential E_pos(8*nc)
            (>=99.95% on 1-col, >=99.89% on 2-col/sq_12 with flat spatial tangent),
            (iii) stiff graviton E_hard - E_flat (shrinking smoothly with eps,
            while all four channels — including x0-x0 at ~+1.08e-6/+5.34e-7 —
            retain persistent O(1) soft-sector remnants), and two separated
            multiplier adverse controls: (iv-a) pure coupling-only deletion of the
            2*nc finite O(1) multiplier singular values (fixed source: vanishes at
            q=0, shifts T_01/T_11 by O(3e-5) at q=pi) vs (iv-b) dropping the full
            2*nc small-SV multiplier sector (coupling + source: shifts T_01 by
            -3.06e-4 at q=0).
          - 2B (Width & Compact-Shape Scaling): Extends exact finite-frequency
            covariant scalar stress J(q) (x1-x1 and x0-x1, flat Ward < 1e-13) and
            soft-mode overlap identification to 2-col (240 edges) and 2x2 compact
            square (1,2) (468 edges) at eps = 0.004, 0.002, documenting the
            channel-dependent finite-tube width response (+0.69% -> +6.33% ->
            +8.06% on x1-x1 vs -0.48% -> -0.051% -> -0.070% on x0-x1 at q=0).
  Gate 3: Decisive Neutral Kill-Test #2 — Constrained-Transfer Composition &
          Gaussian Multiplier Determinant Accounting:
          - Builds the single-slab constrained Gaussian kernel integrating positive
            crossing modes then negative multiplier modes along y = i*ell, verifies
            algebraic 1-slab-then-compose == joint-2-slab exponent and relative
            log-determinant composition of the float64 assembled blocks in 40-digit
            mpmath (<1e-10) on open 3-slice (x_0, x_1, x_2) with strictly positive
            spatial kernel, measures finite-range |eps|-scaling exponents (4.00,
            6.00, -7.00 over eps = 0.004..0.001), and runs separated dropped-
            determinant controls (1-slab negative 4.00x, middle-slice 8.00x,
            2-slab total 128.0x).
  Gate 4: Paired consistency, calibration, and MUST-FAIL controls (analytic Hessian
          vs complex-step FD, Select flat-vs-curved match, exact flat Ward across
          1-col/2-col/2x2 and all q, Bloch x0-x0 hard-convergence + tangential-
          remnant check and soft-subspace overlaps, 1-slab-vs-2-slab composition
          identity, shared-hinge-square RP MUST-FAIL, separated coupling-only vs
          full-sector multiplier controls, and separated determinant ratios).
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from itertools import combinations, permutations
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

import mpmath as mp
import numpy as np
from numpy.linalg import eigh, eigvalsh, norm, solve
from scipy.linalg import null_space
from scipy.optimize import least_squares
from scipy.sparse import bsr_matrix, coo_matrix, vstack

import s16n_linear_regge_fan_mirror_and_response as s16n

RESULTS_PATH = THIS_DIR / "results" / "s18n_finite_freq_constrained_transfer_and_matter.json"

UNIT_VEC = np.array([1, 0, 0, 0, 0], dtype=int)
PERIOD_VEC = np.array([2, 1, 1, 1, 1], dtype=int)
WEYL_COEFFS = [(1, 3, 1), (2, 4, 1), (2, 3, -1), (1, 4, -1)]


def _sym(A: np.ndarray) -> np.ndarray:
    return 0.5 * (A + A.conj().T)


# =============================================================================
# FAST ANALYTIC STAR HESSIAN & MULTI-COLUMN PERIODIC WEYL TUBE ENGINE
# =============================================================================


def _dihedral_jacobian_sparse(m: s16n.StarFanMesh, s: np.ndarray, d: int, cols: np.ndarray):
    n = len(m.allE)
    ii = m.ix[d]
    flag = np.zeros(n, dtype=bool)
    flag[cols] = True
    mask = np.where(flag[ii].any(1))[0]
    ix = ii[mask]
    F, T = m.dd[d]
    g = np.linalg.inv((s[ix] @ T.reshape(-1, d * d)).reshape(-1, d, d))
    N = F @ g @ F.T
    i, j = np.array(list(combinations(range(d + 1), 2)), dtype=int).T
    a = N[:, i, i, None]
    b = N[:, j, j, None]
    p = np.sqrt(a * b)
    c = -N[:, i, j, None] / p
    ii1 = N[:, i[:, None], i]
    ij = N[:, i[:, None], j]
    ji = N[:, j[:, None], i]
    jj = N[:, j[:, None], j]
    h = ((ii1 * jj + ij * ji) / p + c * (ii1 * ij / a + ji * jj / b)) / (2.0 * np.sqrt(1.0 - c * c))
    sp = coo_matrix(
        (
            h.ravel(),
            (
                np.repeat((mask[:, None] * len(i) + np.arange(len(i))).ravel(), len(i)),
                np.broadcast_to(ix[:, None, :], h.shape).ravel(),
            ),
        ),
        shape=(len(ii) * len(i), n),
    ).tocsr()
    return sp[:, cols]


def _fan_cost_and_grad(th: np.ndarray, be: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    k = len(th[0])
    x = np.ones(len(th), dtype=th.dtype)
    y = np.zeros_like(x)
    z = np.zeros_like(x)
    states = []
    for i in range(k - 1):
        c, s_t = np.cos(th[:, i]), np.sin(th[:, i])
        cb, sb = np.cos(be[:, i]), np.sin(be[:, i])
        u = cb * y + sb * z
        z = -sb * y + cb * z
        x, y = c * x + s_t * u, -s_t * x + c * u
        states.append((x, y, z, c, s_t, cb, sb, u))
    df = np.arccos(x) - th[:, -1]
    cost = 2.0 * np.sin(0.5 * df) ** 2 / (2.0 * k)
    wd = np.sin(df) / (2.0 * k)
    X_a = -wd / np.sqrt(1.0 - x * x)
    Y_a = np.zeros_like(X_a)
    Z_a = np.zeros_like(X_a)
    gt = np.zeros_like(th)
    gb = np.zeros_like(be)
    gt[:, -1] = -wd
    for i in range(k - 2, -1, -1):
        x, y, z, c, s_t, cb, sb, u = states[i]
        gt[:, i] = X_a * y - Y_a * x
        X_a, U_a = c * X_a - s_t * Y_a, s_t * X_a + c * Y_a
        gb[:, i] = U_a * z - Z_a * u
        Y_a, Z_a = cb * U_a - sb * Z_a, sb * U_a + cb * Z_a
    return cost, np.hstack((gt, gb))


def local_star_grad_and_hess(m: s16n.StarFanMesh, s: np.ndarray, cols: np.ndarray, kap: float = 0.5) -> tuple[np.ndarray, np.ndarray]:
    """Exact 62-spoke gradient and 62 x len(cols) Hessian of (S_regge + kap * S_fan)
    on StarFanMesh, with cols starting with the 62 spokes in order."""
    n = len(m.allE)
    nc = len(cols)
    Y: dict[int, np.ndarray] = {}
    P: dict[int, object] = {}
    for d in (2, 3, 4, 5):
        Y[d], _ = m.local(s, d)
        _, P[d] = m.local(s, d, 0, m.nt[d])
    A, V, alpha, theta = Y[2], Y[3], Y[4], Y[5]
    dt = _dihedral_jacobian_sparse(m, s, 5, cols)
    da = _dihedral_jacobian_sparse(m, s, 4, cols)

    def _sum_rows(ix_arr: np.ndarray, num: int):
        L_sp = coo_matrix(
            (np.ones(ix_arr.size), (ix_arr.ravel() + 1, np.arange(ix_arr.size))),
            shape=(num + 1, ix_arr.size),
        ).tocsr()[1:]
        return L_sp @ theta.ravel(), L_sp @ dt

    td, dtd = _sum_rows(m.hidx, len(V))
    tb, dtb = _sum_rows(m.cidx, 2 * len(V))
    Wa = np.zeros_like(A)
    Wth = np.zeros(alpha.size)
    Wb = np.zeros_like(tb)
    dr = np.zeros((62, nc))

    def _vol_jac(d: int):
        if d == 2:
            _, pull = m.local(s, d)
            z = pull(np.ones(len(A)))
            c = coo_matrix(
                (z.ravel(), (np.repeat(np.arange(len(z)), z.shape[1]), m.ix[d].ravel())),
                shape=(len(A), n),
            ).tocsr()
        else:
            z = P[d](np.ones(m.nt[d]))
            c = coo_matrix(
                (z.ravel(), (np.repeat(np.arange(len(z)), z.shape[1]), m.ix[d][: len(z)].ravel())),
                shape=(len(Y[d]), n),
            ).tocsr()
        return c[:, cols]

    dA = _vol_jac(2)
    dV = _vol_jac(3)
    dr += (dV[:, :62].T @ dtd).toarray()
    h_cs = 1e-19
    for k_g, (ii_g, ia_g, ib_g) in m.groups.items():
        th_g = alpha.ravel()[ia_g]
        be_g = math.pi - tb[ib_g]
        cost_g, g_g = _fan_cost_and_grad(th_g, be_g)
        np.add.at(Wa, ii_g, cost_g)
        np.add.at(Wth, ia_g, g_g[:, :k_g] * A[ii_g, None])
        np.add.at(Wb, ib_g, -g_g[:, k_g:] * A[ii_g, None])
        u_g = len(ii_g)
        w_g = 2 * k_g + 1
        J_sp = vstack((da[ia_g.ravel()], -dtb[ib_g.ravel()], dA[ii_g])).tocsr()
        perm = np.column_stack(
            (
                np.arange(u_g * k_g).reshape(u_g, k_g),
                u_g * k_g + np.arange(u_g * k_g).reshape(u_g, k_g),
                2 * u_g * k_g + np.arange(u_g),
            )
        ).ravel()
        J_sp = J_sp[perm]
        H_blk = np.zeros((u_g, w_g, w_g))
        H_blk[:, :-1, -1] = g_g
        H_blk[:, -1, :-1] = g_g
        for i_v in range(w_g - 1):
            T_c = th_g.astype(complex)
            B_c = be_g.astype(complex)
            (T_c if i_v < k_g else B_c)[:, i_v % k_g] += 1j * h_cs
            H_blk[:, :-1, i_v] = _fan_cost_and_grad(T_c, B_c)[1].imag * (A[ii_g, None] / h_cs)
        S_blk = bsr_matrix((H_blk, np.arange(u_g), np.arange(u_g + 1)), shape=(u_g * w_g, u_g * w_g))
        dr += kap * (J_sp[:, :62].T @ (S_blk @ J_sp)).toarray()

    W_list = [None, None, kap * Wa, td - 2.0 * math.pi, kap * Wth.reshape(alpha.shape), kap * np.r_[Wb, 0.0][m.cidx]]
    grad = np.zeros(n)
    colmap = np.full(n, -1, dtype=int)
    colmap[cols] = np.arange(nc)
    for d in (2, 3, 4, 5):
        if d == 5 and kap == 0.0:
            continue
        ix = m.ix[d][: m.nt[d]]
        w_d = W_list[d][: len(ix)]
        np.add.at(grad, ix, P[d](w_d))
        F_d, T_d = m.dd[d]
        G_base = (s[ix] @ T_d.reshape(-1, d * d)).reshape(-1, d, d)
        det_real = np.linalg.det(G_base) if d < 4 else None
        i1, i2 = (np.array(list(combinations(range(d + 1), 2)), dtype=int).T) if d >= 4 else (None, None)
        for j_e in range(ix.shape[1]):
            G_c = G_base + 1j * h_cs * T_d[j_e]
            g_inv = np.linalg.inv(G_c)
            if d < 4:
                f_c = Y[d][: len(ix)] * np.sqrt(np.linalg.det(G_c) / det_real)
                p_c = (0.5 * w_d * f_c)[:, None] * (g_inv.reshape(len(g_inv), -1) @ T_d.reshape(-1, d * d).T)
            else:
                R_c = F_d @ g_inv
                N_c = R_c @ F_d.T
                a1 = N_c[:, i1, i1]
                a2 = N_c[:, i2, i2]
                p_n = np.sqrt(a1 * a2)
                c_n = -N_c[:, i1, i2] / p_n
                z_n = w_d / np.sqrt(1.0 - c_n * c_n)
                D_c = np.zeros_like(N_c)
                D_c[:, i1, i2] = z_n / p_n
                for l_i, (ia1, ib1) in enumerate(zip(i1, i2)):
                    D_c[:, ia1, ia1] += z_n[:, l_i] * c_n[:, l_i] / (2.0 * a1[:, l_i])
                    D_c[:, ib1, ib1] += z_n[:, l_i] * c_n[:, l_i] / (2.0 * a2[:, l_i])
                p_c = (-R_c.transpose(0, 2, 1) @ D_c @ R_c).reshape(len(g_inv), -1) @ T_d.reshape(-1, d * d).T
            cm = colmap[ix[:, j_e]]
            r_i, c_i = np.where((ix < 62) & (cm[:, None] >= 0))
            np.add.at(dr, (ix[r_i, c_i], cm[r_i]), p_c[r_i, c_i].imag / h_cs)
    return grad[:62], dr


def _edge_key(p: np.ndarray, q: np.ndarray) -> tuple[tuple[tuple[int, ...], tuple[int, ...]], int]:
    h = int(min(p[0], q[0])) // 2
    return tuple(sorted((tuple(int(x) for x in (p - h * PERIOD_VEC)), tuple(int(x) for x in (q - h * PERIOD_VEC))))), h


def _vertex_mod(z: np.ndarray) -> tuple[int, ...]:
    sh = int(z[0]) // 2
    return tuple(int(x) for x in (z - sh * PERIOD_VEC))


class PeriodicWeylTube:
    """Inversion- and time-reflection-symmetric periodic pure-spatial Weyl tube
    with arbitrary free interior vertex centers on the even slice t=0."""

    def __init__(self, m: s16n.StarFanMesh, centers: list[np.ndarray], kap: float = 0.5):
        self.m = m
        self.kap = kap
        self.centers = [np.array(c, dtype=int) for c in centers]
        self.nc = len(self.centers)
        self.mid = UNIT_VEC + self.centers[-1] + self.centers[0]
        pts = np.array([[s16n._decode_vertex(i) for i in e] for e in m.allE], dtype=int)
        self.stars = [p + pts for p in self.centers] + [self.mid - p - pts for p in self.centers]
        self.sites = np.array([*self.centers, *[self.mid - p for p in self.centers]], dtype=int)
        self.site_idx = {tuple(int(x) for x in p): i for i, p in enumerate(self.sites)}
        keys = sorted({_edge_key(a, b)[0] for star in self.stars for a, b in star[:62]})
        self.keys_list = keys
        self.keys = np.array(keys, dtype=int)
        self.n = len(keys)
        self.idx = {k: i for i, k in enumerate(keys)}
        self.E = np.array([[self.site_idx.get(_vertex_mod(p), -1) for p in edge] for edge in self.keys], dtype=int)
        self.maps = []
        self.cnt = np.zeros(self.n)
        for star in self.stars:
            pr = []
            for i, (p, q) in enumerate(star):
                if _vertex_mod(p) in self.site_idx or _vertex_mod(q) in self.site_idx:
                    k, h = _edge_key(p, q)
                    pr.append((i, self.idx[k], h))
            mp = np.array(pr, dtype=int).T
            self.maps.append(mp)
            np.add.at(self.cnt, mp[1, :62], 1.0)
        self.inv = np.array([self.idx[_edge_key(self.mid - p, self.mid - q)[0]] for p, q in self.keys], dtype=int)
        self.rt = np.array(
            [self.idx[_edge_key(p - int(p[0]) * PERIOD_VEC, q - int(q[0]) * PERIOD_VEC)[0]] for p, q in self.keys],
            dtype=int,
        )
        same = self.keys[:, 0, 0] == self.keys[:, 1, 0]
        t_l = self.keys[:, 0, 0]
        self.same = same
        self.X = np.eye(self.n)[:, same & (t_l == 0)]
        self.Y = np.eye(self.n)[:, same & (t_l == 1)]
        self.C = np.eye(self.n)[:, (~same) & (t_l == 0)]
        self.F = np.eye(self.n)[:, (~same) & (t_l == 1)]
        self.Pxy = np.column_stack((self.X, self.Y))
        self.PC = np.column_stack((self.C, self.F))
        self.zero = np.sum(((self.keys[:, 0] - self.keys[:, 1]) @ m.B) ** 2, axis=1)
        self.flat = m.lengths()

        def _weyl(arr: np.ndarray) -> np.ndarray:
            p, q = ((arr - self.mid / 2.0) @ m.B).transpose(1, 0, 2)
            return -sum(w * (p[:, i] * q[:, j] - p[:, j] * q[:, i]) ** 2 for i, j, w in WEYL_COEFFS) / 3.0

        self.curv = np.array([_weyl(star) for star in self.stars[: self.nc]])
        self.W = _weyl(self.keys)
        # Precompute unique incident 5-simplices for exact covariant finite-element scalar matter!
        self._build_period_simplices()

    def _build_period_simplices(self) -> None:
        m = self.m
        F5, T5 = m.dd[5]
        pairs = list(combinations(range(6), 2))
        simp_set = set()
        star5_base = [np.array([s16n._decode_vertex(i) for i in row], dtype=int) for row in s16n._star_simplices_around_zero(5)]
        for site in self.sites:
            for a in star5_base:
                b = a + site
                sh = int(min(b[:, 0])) // 2
                canon = tuple(sorted(tuple(int(x) for x in v) for v in (b - sh * PERIOD_VEC)))
                simp_set.add(canon)
        pos = np.array(sorted(simp_set), dtype=int)
        ns = len(pos)
        edge_idx = np.full((ns, 15), self.n, dtype=int)
        edge_sh = np.zeros((ns, 15), dtype=int)
        for si, a in enumerate(pos):
            for pi, (i, j) in enumerate(pairs):
                k_e, sh_e = _edge_key(a[i], a[j])
                if k_e in self.idx:
                    edge_idx[si, pi] = self.idx[k_e]
                    edge_sh[si, pi] = sh_e
        raw = (pos - self.mid / 2.0) @ m.B
        y_e = raw[:, [i for i, _ in pairs]]
        z_e = raw[:, [j for _, j in pairs]]
        flat_lens = ((y_e - z_e) ** 2).sum(-1)
        weyl_lens = -sum(w * (y_e[:, :, i] * z_e[:, :, j] - y_e[:, :, j] * z_e[:, :, i]) ** 2 for i, j, w in WEYL_COEFFS) / 3.0
        v_site = np.full((ns, 6), -1, dtype=int)
        v_sh = np.zeros((ns, 6), dtype=int)
        for si, a in enumerate(pos):
            for vi, y in enumerate(a):
                vm = _vertex_mod(y)
                v_sh[si, vi] = int(y[0]) // 2
                if vm in self.site_idx:
                    v_site[si, vi] = self.site_idx[vm]
        self.simp_pos = pos
        self.simp_edge_idx = edge_idx
        self.simp_edge_sh = edge_sh
        self.simp_raw = raw
        self.simp_flat_lens = flat_lens
        self.simp_weyl_lens = weyl_lens
        self.simp_v_site = v_site
        self.simp_v_sh = v_sh
        self.F5 = F5
        self.T5 = T5

    def embed(self, v: np.ndarray | None = None, z: complex = 1.0) -> tuple[np.ndarray, np.ndarray]:
        r = np.zeros((2 * self.nc + 1, 5))
        if v is not None:
            r[:-1, 1:] = v.reshape(-1, 4)
        dx = (self.keys[:, 0] - self.keys[:, 1]) @ self.m.B + r[self.E[:, 0]] - r[self.E[:, 1]]
        d = np.zeros((self.n, 2 * self.nc + 1, 5), dtype=np.result_type(z, 1.0))
        for i, sign in enumerate((1.0, -1.0)):
            d[np.arange(self.n), self.E[:, i]] += sign * 2.0 * dx * (z ** (self.keys[:, i, 0, None] // 2))
        return (dx * dx).sum(1), d[:, :-1].reshape(self.n, -1)

    def symm(self, L: np.ndarray) -> np.ndarray:
        x = 0.5 * (L + L[self.inv])
        return 0.5 * (x + x[self.rt])

    def blocks(self, L: np.ndarray, eps: float, do_h: bool = True):
        n, nc = self.n, self.nc
        g = np.zeros(n, dtype=np.result_type(L, eps))
        H = [np.zeros((n, n)) for _ in range(3)]
        for i in range(nc):
            s = self.flat + self.curv[i] * eps
            if np.iscomplexobj(L) or np.iscomplexobj(eps):
                s = s.astype(complex)
            mp = self.maps[i]
            s[mp[0]] = L[mp[1]]
            span = self.stars[i][mp[0], :, 0]
            cols = np.where((span.min(1) >= -1) & (span.max(1) <= 1))[0]
            if do_h:
                ga, D = local_star_grad_and_hess(self.m, s, mp[0, cols], kap=self.kap)
            else:
                self.m.freeze(s)
                ga = self.m.actions_and_grad(s, kappa=self.kap)["grad"]
            for j in (i, i + nc):
                _, a_m, t_m = self.maps[j]
                np.add.at(g, a_m[:62], ga)
                if not do_h:
                    continue
                dh = t_m[cols] - t_m[:62, None]
                for off in (-1, 0, 1):
                    r_i, c_i = np.where(dh == off)
                    np.add.at(H[off + 1], (a_m[r_i], a_m[cols[c_i]]), D[r_i, c_i])
        g /= self.cnt
        if not do_h:
            return g
        H = [h / self.cnt[:, None] for h in H]
        asym = max(float(norm(H[0] - H[2].T)), float(norm(H[1] - H[1].T)))
        if asym > 1e-10:
            raise RuntimeError(f"Tube Hessian asymmetry {asym:.3e}")
        S_off = 0.5 * (H[0] + H[2].T)
        return g, [S_off, _sym(H[1]), S_off.T], asym

    def spatial_decomp(self, H: np.ndarray, V: np.ndarray | None = None) -> tuple[float, float, float]:
        X, Y, C = self.X, self.Y, self.C
        val, U = eigh(_sym(C.T @ H @ C))
        if V is not None:
            V_t = V[:, np.arange(V.shape[1]) % 5 != 0]
            Z_c = U[:, np.abs(val) < 1e-9].T @ C.T @ H
            X = X @ null_space(np.vstack((Z_c, V_t.T)) @ X, rcond=1e-9)
            Y = Y @ null_space(np.vstack((Z_c, V_t.T)) @ Y, rcond=1e-9)
            G_inv = np.linalg.pinv(C.T @ H @ C, hermitian=True, rcond=1e-10)
        else:
            G_inv = np.linalg.inv(_sym(C.T @ H @ C))
        TX = X.T @ H @ C
        TY = Y.T @ H @ C
        A = _sym(0.5 * X.T @ H @ X - TX @ G_inv @ TX.T)
        B = _sym(0.5 * Y.T @ H @ Y - TY @ G_inv @ TY.T)
        D = X.T @ H @ Y - TX @ G_inv @ TY.T
        ev_slab = float(eigvalsh(_sym(np.block([[A, D], [D.T, B]])))[0])
        P_c = np.linalg.inv(np.linalg.cholesky(A))
        Q_c = np.linalg.inv(np.linalg.cholesky(B))
        sv = np.linalg.svd(P_c @ D @ Q_c.T, compute_uv=False)
        return float(sv[0]), float(sv[1]), ev_slab

    def solve_free(self, eps: float, P_init: np.ndarray):
        a = self.zero + eps * self.W
        for _ in range(20):
            g = self.blocks(a, eps, do_h=False)
            d = self.symm(-P_init @ g)
            a = a + d
            if float(norm(d)) < 1e-13:
                break
        pin = a.copy()
        Z = None
        asym = 0.0
        for _ in range(10):
            g, Z, asym = self.blocks(a, eps, do_h=True)
            if float(norm(g)) < 1e-13:
                break
            d = self.symm(solve(sum(Z), -g))
            if float(np.max(np.abs(d))) > 0.1:
                raise RuntimeError("Newton step too large")
            a = a + d
        g_fin = float(norm(self.blocks(a, eps, do_h=False)))
        if g_fin > 1e-11:
            raise RuntimeError(f"Unpinned Newton failed: ||g||={g_fin:.3e}")
        return a, pin, Z, g_fin, asym

    def fit_flat_recentered(self, L_curv: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        fit = least_squares(
            lambda v: self.embed(v)[0] - L_curv,
            np.zeros(8 * self.nc),
            jac=lambda v: self.embed(v)[1][:, np.arange(10 * self.nc) % 5 != 0],
            gtol=1e-13,
        )
        L_fl, V_fl = self.embed(fit.x)
        return fit.x, L_fl, V_fl

    def scalar_stress_bloch(self, L_vec: np.ndarray, eps: float, q: float, ch0: int, ch1: int) -> dict:
        """Exact finite-element massless scalar cross-stress J(q) between static on-shell
        affine mode ch0 and Bloch-conforming boundary-driven wave (q, ch1):
        - For spatial ch1 in {1,2,3,4}: x_{ch1}(v+P) = x_{ch1}(v), so z_q^{sh} * x_{ch1} is strictly Bloch-conforming.
        - For time ch1 == 0: at q=0 use static affine-plus-periodic x_0 (exact match to ch0=0);
          at q != 0 use Bloch plane wave (L_0 / (i q)) * exp(i q x_0 / L_0), where L_0 = (PERIOD_VEC @ B)[0] = sqrt(2),
          which satisfies phi_1(v + P) = z_q * phi_1(v) identically with zero seam mismatch."""
        z_q = np.exp(1j * q)
        L_0 = float((PERIOD_VEC @ self.m.B)[0])
        ns = len(self.simp_pos)
        n_v = 2 * self.nc
        lens = self.simp_flat_lens + eps * self.simp_weyl_lens
        mask = self.simp_edge_idx < self.n
        lens[mask] = L_vec[self.simp_edge_idx[mask]]
        G = (lens @ self.T5.reshape(15, 25)).reshape(ns, 5, 5)
        V = np.sqrt(np.linalg.det(G)) / 120.0
        W = np.linalg.inv(G)

        Z0 = np.zeros((ns, 6, n_v))
        Zq = np.zeros((ns, 6, n_v), dtype=complex)
        b0 = self.simp_raw[:, :, ch0].copy()
        ph_v = z_q ** self.simp_v_sh
        is_int = self.simp_v_site >= 0
        si_i, vi_i = np.where(is_int)
        Z0[si_i, vi_i, self.simp_v_site[si_i, vi_i]] = 1.0
        Zq[si_i, vi_i, self.simp_v_site[si_i, vi_i]] = ph_v[si_i, vi_i]
        if ch1 == 0 and abs(q) < 1e-14:
            # Static affine-plus-periodic time leg (u1 periodic, affine gradient 1 along x_0)
            b1 = self.simp_raw[:, :, 0].astype(complex)
        elif ch1 == 0:
            # Strictly Bloch-conforming plane wave along time: b1(v + P) = z_q * b1(v) identically
            b1 = np.zeros((ns, 6), dtype=complex)
            si_b, vi_b = np.where(~is_int)
            b1[si_b, vi_b] = (L_0 / (1j * q)) * np.exp(1j * q * self.simp_raw[si_b, vi_b, 0] / L_0)
        else:
            b1 = np.zeros((ns, 6), dtype=complex)
            si_b, vi_b = np.where(~is_int)
            b1[si_b, vi_b] = ph_v[si_b, vi_b] * self.simp_raw[si_b, vi_b, ch1]

        def _dotc(U: np.ndarray, Y_a: np.ndarray) -> np.ndarray:
            return ((U.conj().swapaxes(1, 2) @ W @ Y_a) * V[:, None, None]).sum(0)

        Z0_f = self.F5.T @ Z0
        Zq_f = self.F5.T @ Zq
        X0 = self.F5.T @ b0[:, :, None]
        X1 = self.F5.T @ b1[:, :, None]
        u0 = -solve(_dotc(Z0_f, Z0_f).real, _dotc(Z0_f, X0).real)
        u1 = -solve(_dotc(Zq_f, Zq_f), _dotc(Zq_f, X1))
        R0 = X0 + Z0_f @ u0
        R1 = X1 + Zq_f @ u1
        eom_err = max(float(norm(_dotc(Z0_f, R0))), float(norm(_dotc(Zq_f, R1))))
        Y0 = W @ R0
        Y1 = W @ R1
        C01 = (R0.swapaxes(1, 2) @ Y1)[:, 0, 0]
        dV = 0.5 * (W.reshape(ns, 25) @ self.T5.reshape(15, 25).T)
        quad = (Y0[:, None, :, 0] * (self.T5[None] @ Y1[:, None])[..., 0]).sum(-1)
        M = (0.5 * V)[:, None] * (dV * C01[:, None] - quad) * (z_q ** (-self.simp_edge_sh))
        Jq = np.zeros(self.n + 1, dtype=complex)
        np.add.at(Jq, self.simp_edge_idx, M)
        return {"Jq": Jq[:-1], "eom_err": eom_err, "R0": R0, "R1": R1, "V": V, "W": W}

    def scalar_static_single_action_grad_hess(self, L_vec: np.ndarray, eps: float, ch: int = 1) -> tuple[float, np.ndarray, np.ndarray]:
        """Exact static single-scalar action S_m, gradient g_m, and on-shell Schur Hessian D_m
        for affine boundary coordinate ch (used in Load/Backreaction verification)."""
        ns = len(self.simp_pos)
        n_v = 2 * self.nc
        lens = self.simp_flat_lens + eps * self.simp_weyl_lens
        mask = self.simp_edge_idx < self.n
        lens[mask] = L_vec[self.simp_edge_idx[mask]]
        G = (lens @ self.T5.reshape(15, 25)).reshape(ns, 5, 5)
        V = np.sqrt(np.linalg.det(G)) / 120.0
        W = np.linalg.inv(G)
        Z0 = np.zeros((ns, 6, n_v))
        si_i, vi_i = np.where(self.simp_v_site >= 0)
        Z0[si_i, vi_i, self.simp_v_site[si_i, vi_i]] = 1.0
        Z_f = self.F5.T @ Z0
        X_f = self.F5.T @ self.simp_raw[:, :, ch : ch + 1]

        def _dot(U: np.ndarray, Y_a: np.ndarray) -> np.ndarray:
            return ((U.swapaxes(1, 2) @ W @ Y_a) * V[:, None, None]).sum(0)

        h_m = _dot(Z_f, Z_f)
        r = X_f - Z_f @ solve(h_m, _dot(Z_f, X_f))
        y = W @ r
        c = (r.swapaxes(1, 2) @ y).reshape(-1)
        t_v = 0.5 * (W.reshape(ns, 25) @ self.T5.reshape(15, 25).T)
        d_m = (self.T5[None] @ y[:, None])[..., 0]
        f_m = (d_m @ y)[:, :, 0]
        w_m = W @ d_m.swapaxes(1, 2)
        l_m = (W[:, None] @ self.T5[None]).reshape(ns, 15, 25)
        v_m = -0.5 * (l_m @ (W[:, None] @ self.T5[None]).swapaxes(-1, -2).reshape(ns, 15, 25).swapaxes(1, 2))
        d2 = 0.5 * V[:, None, None] * (
            2.0 * (d_m @ w_m)
            - t_v[:, :, None] * f_m[:, None, :]
            - f_m[:, :, None] * t_v[:, None, :]
            + c[:, None, None] * (v_m + t_v[:, :, None] * t_v[:, None, :])
        )
        g_loc = 0.5 * V[:, None] * (c[:, None] * t_v - f_m)
        mix = V[:, None, None] * (t_v[:, :, None] * (Z_f.swapaxes(1, 2) @ y).swapaxes(1, 2) - w_m.swapaxes(1, 2) @ Z_f)
        m_mat = np.zeros((self.n + 1, n_v))
        np.add.at(m_mat, self.simp_edge_idx, mix)
        H_mat = coo_matrix(
            (d2.ravel(), (np.repeat(self.simp_edge_idx, 15, axis=1).ravel(), np.tile(self.simp_edge_idx, (1, 15)).ravel())),
            shape=(self.n + 1, self.n + 1),
        ).toarray()
        g_vec = np.bincount(self.simp_edge_idx.ravel(), weights=g_loc.ravel(), minlength=self.n + 1)
        H_mat = H_mat - m_mat @ solve(h_m, m_mat.T)
        return float(0.5 * V @ c), g_vec[:-1], _sym(H_mat[:-1, :-1])


# =============================================================================
# GATE 1: INDEPENDENT VERIFICATION OF SPRINT 18 NEUTRAL COMPANIONS
# =============================================================================


def run_gate1_companions(m: s16n.StarFanMesh) -> tuple[dict, dict]:
    """Gate 1A (Local + Tangent 1..4 cols + Square), 1B (Select + Recentered),
    1C (Load + Backreaction), 1D (Curvature hinge-square RP kill), 1E (Multiplier)."""
    # 1A: Fast analytic star Hessian vs 5 complex-step directional derivatives
    s_test = m.lengths(curv="x1", eps=0.004)
    cols_test = np.arange(400)
    g_an, H_an = local_star_grad_and_hess(m, s_test, cols_test, kap=0.5)
    m.freeze(s_test)
    g_ref = m.actions_and_grad(s_test, kappa=0.5)["grad"]
    grad_err = float(norm(g_an - g_ref))
    hess_dir_errs = []
    for k_d in range(5):
        v_d = np.sin(cols_test * 1.37351 * (k_d + 1))
        sc = s_test.astype(complex)
        sc[cols_test] += 1j * 1e-16 * v_d
        m.freeze(sc)
        h_cs = m.actions_and_grad(sc, kappa=0.5)["grad"].imag / 1e-16
        hess_dir_errs.append(float(norm(h_cs - H_an @ v_d)))
    max_hess_err = max(hess_dir_errs)

    # Strip 1..4 cols + 2x2 compact squares (1,2) and (1,3)
    eye5 = np.eye(5, dtype=int)
    strip_rows = {}
    cache: dict[str, dict] = {}
    for nc in (1, 2, 3, 4):
        centers = [eye5[1] * i for i in range(nc)]
        tb = PeriodicWeylTube(m, centers, kap=0.5)
        _, V0 = tb.embed()
        _, Z0, _ = tb.blocks(tb.zero, 0.0)
        P0 = null_space(V0.T)
        P_init = P0 @ np.linalg.inv(P0.T @ sum(Z0) @ P0) @ P0.T
        flat_ward = float(norm(sum(Z0) @ V0))
        fs1, fs2, fmin = tb.spatial_decomp(Z0[1], V0)
        eps_list = (0.004, 0.002, 0.001, -0.002) if nc == 1 else ((0.004, 0.002) if nc == 2 else (0.004,))
        by_eps = {}
        solved_cache = {}
        for eps in eps_list:
            L_c, L_pin, Z_c, g_fin, asym = tb.solve_free(eps, P_init)
            d_fit, L_fl, V_fl = tb.fit_flat_recentered(L_c)
            cs1, cs2, cmin = tb.spatial_decomp(Z_c[1])
            row = {
                "grad_norm": g_fin,
                "raw_asym": asym,
                "slide_Lmax": float(np.max(np.abs(L_c - L_pin))),
                "max_vertex_disp": float(np.max(norm(d_fit.reshape(-1, 4), axis=1))),
                "fit_residual_over_eps": float(np.max(np.abs(L_fl - L_c)) / abs(eps)),
                "s1": cs1,
                "s2": cs2,
                "slab_min_eig": cmin,
                "E_cell": float(2.0 * math.acosh(1.0 / cs1)),
            }
            if nc == 1 and eps in (0.004, 0.002, 0.001):
                z83 = np.exp(1j * 0.83)
                H83 = _sym(Z_c[1] + Z_c[0] / z83 + Z_c[2] * z83)
                _, R0 = tb.embed(None, z83)
                _, Rf = tb.embed(d_fit, z83)

                def _proj_resp(W_m):
                    Q_m = np.linalg.qr(W_m)[0]
                    M_m = null_space(Q_m.conj().T)
                    X_m = solve(H83, M_m)
                    return float(norm(M_m.conj().T @ X_m, 2)), float(norm(Q_m.conj().T @ X_m, 2))

                row["q083_old_proj_inv"], row["q083_old_leak"] = _proj_resp(R0)
                row["q083_recentered_proj_inv"], row["q083_recentered_leak"] = _proj_resp(Rf)
            by_eps[str(eps)] = row
            solved_cache[str(eps)] = (L_c, L_fl, d_fit, Z_c)
        strip_rows[f"col_{nc}"] = {
            "nc": nc,
            "n_edges": tb.n,
            "flat_ward": flat_ward,
            "flat_s1": fs1,
            "flat_s2": fs2,
            "flat_slab_min": fmin,
            "by_eps": by_eps,
        }
        if nc in (1, 2):
            cache[f"col_{nc}"] = {"tb": tb, "P_init": P_init, "solved": solved_cache}

    square_rows = {}
    for pair_lbl, (ia, ib) in (("sq_12", (1, 2)), ("sq_13", (1, 3))):
        centers = [np.zeros(5, dtype=int), eye5[ia], eye5[ib], eye5[ia] + eye5[ib]]
        tb = PeriodicWeylTube(m, centers, kap=0.5)
        _, V0 = tb.embed()
        _, Z0, _ = tb.blocks(tb.zero, 0.0)
        P0 = null_space(V0.T)
        P_init = P0 @ np.linalg.inv(P0.T @ sum(Z0) @ P0) @ P0.T
        fs1, fs2, fmin = tb.spatial_decomp(Z0[1], V0)
        eps_sq = (0.004, 0.002) if pair_lbl == "sq_12" else (0.004,)
        by_e = {}
        scache = {}
        for eps in eps_sq:
            L_c, L_pin, Z_c, g_fin, asym = tb.solve_free(eps, P_init)
            d_fit, L_fl, _ = tb.fit_flat_recentered(L_c)
            cs1, cs2, cmin = tb.spatial_decomp(Z_c[1])
            by_e[str(eps)] = {
                "grad_norm": g_fin,
                "raw_asym": asym,
                "slide_Lmax": float(np.max(np.abs(L_c - L_pin))),
                "s1": cs1,
                "s2": cs2,
                "slab_min_eig": cmin,
                "E_cell": float(2.0 * math.acosh(1.0 / cs1)),
            }
            scache[str(eps)] = (L_c, L_fl, d_fit, Z_c)
        square_rows[pair_lbl] = {
            "n_edges": tb.n,
            "flat_ward": float(norm(sum(Z0) @ V0)),
            "flat_s1": fs1,
            "by_eps": by_e,
        }
        if pair_lbl == "sq_12":
            cache["sq_12"] = {"tb": tb, "P_init": P_init, "solved": scache}

    # 1B: Select — pure flat-manifold O(eps^2) degenerate perturbation prediction of limiting slide
    tb1 = cache["col_1"]["tb"]

    def _select_force(t_v: np.ndarray, eta: float) -> np.ndarray:
        F_v, V_v = tb1.embed(np.r_[t_v, -t_v])
        g_v, Z_v, _ = tb1.blocks(F_v, 0.0)
        VP = V_v[:, 1:5] - V_v[:, 6:10]
        P_v = null_space(V_v.T)
        H_v = sum(Z_v)
        src = tb1.blocks(F_v, 1e-16j, do_h=False).imag / 1e-16
        y_v = -P_v @ solve(P_v.T @ H_v @ P_v, P_v.T @ src)
        if max(float(norm(src + H_v @ y_v)), float(norm(H_v @ V_v))) > 1e-10:
            raise RuntimeError("Flat perturbation solvability residual too large")

        def _proj(h_v: float) -> np.ndarray:
            j_v = tb1.blocks(F_v + 1j * h_v * y_v, 1j * h_v, do_h=False)
            return VP.T @ (g_v - j_v.real) / (h_v * h_v)

        return (4.0 * _proj(0.5 * eta) - _proj(eta)) / 3.0

    def _solve_select(eta: float) -> tuple[np.ndarray, float, list[float]]:
        t_v = np.zeros(4)
        f_v = _select_force(t_v, eta)
        step = 2e-4
        D_v = np.column_stack([(_select_force(t_v + step * e_k, eta) - _select_force(t_v - step * e_k, eta)) / (2.0 * step) for e_k in np.eye(4)])
        eigs_D = [float(x) for x in eigvalsh(_sym(D_v))]
        for _ in range(7):
            t_v = t_v - solve(D_v, f_v)
            f_v = _select_force(t_v, eta)
            if float(norm(f_v)) < 2e-8:
                break
        F_sel, _ = tb1.embed(np.r_[t_v, -t_v])
        return t_v, float(np.max(np.abs(F_sel - tb1.zero))), eigs_D

    t_sel_002, dL_sel_002, D_eigs = _solve_select(0.002)
    t_sel_001, dL_sel_001, _ = _solve_select(0.001)
    select_info = {
        "eta_0p002_t_norm": float(norm(t_sel_002)),
        "eta_0p001_t_norm": float(norm(t_sel_001)),
        "t_step_diff": float(norm(t_sel_001 - t_sel_002)),
        "predicted_slide_Lmax": dL_sel_001,
        "curved_eps0p001_slide_Lmax": strip_rows["col_1"]["by_eps"]["0.001"]["slide_Lmax"],
        "initial_scaled_hess_eigs": D_eigs,
    }

    # 1C: Load + Backreaction (static nonlinear coupled S_g + j S_m on 1-col)
    back_rows = {}
    for eps in (0.004, 0.002, 0.001):
        L_c, _, _, Z_c = cache["col_1"]["solved"][str(eps)]
        y0, g0, D0 = tb1.scalar_static_single_action_grad_hess(L_c, eps, ch=1)
        w_dir = np.sin(np.arange(tb1.n) * 1.1)
        _, gp, _ = tb1.scalar_static_single_action_grad_hess(L_c + 1e-6 * w_dir, eps, ch=1)
        _, gm, _ = tb1.scalar_static_single_action_grad_hess(L_c - 1e-6 * w_dir, eps, ch=1)
        fd_err = float(norm(D0 @ w_dir - (gp - gm) / 2e-6))
        # Soft-mode static feedback check
        H_sum = _sym(sum(Z_c))
        ew, U_e = eigh(H_sum)
        ord_e = np.argsort(np.abs(ew))
        U_s, w_s = U_e[:, ord_e[:10]], ew[ord_e[:10]]
        U_h, w_h = U_e[:, ord_e[10:]], ew[ord_e[10:]]
        c_s = U_s.T @ g0
        c_h = U_h.T @ g0
        soft_comp = float(np.sum((c_s ** 2) / w_s))
        hard_comp = float(np.sum((c_h ** 2) / w_h))
        # Nonlinear coupled extremization S_g + j S_m at j/eps in (0.0, 0.1, 0.4)
        x_cur = L_c.copy()
        j_rows = {}
        for ratio in (0.0, 0.1, 0.4):
            j_v = ratio * eps
            for _ in range(15):
                f_m, g_m, D_m = tb1.scalar_static_single_action_grad_hess(x_cur, eps, ch=1)
                g_g, Z_g, _ = tb1.blocks(x_cur, eps, do_h=True)
                H_tot = sum(Z_g) + j_v * D_m
                res = float(norm(g_g + j_v * g_m))
                if res < 1e-13:
                    break
                step_x = -tb1.symm(solve(H_tot, g_g + j_v * g_m))
                x_cur = x_cur + step_x
            sol_t = solve(H_tot, g_m)
            j_rows[str(ratio)] = {
                "eom_res": res,
                "dL_l2": float(norm(x_cur - L_c)),
                "secant_chi": float((y0 - f_m) / j_v) if j_v > 0.0 else float(g_m @ sol_t),
                "tangent_chi": float(g_m @ sol_t),
                "tangent_edge_norm_times_eps": float(norm(sol_t) * eps),
            }
        back_rows[str(eps)] = {
            "scalar_hess_fd_err": fd_err,
            "soft_compliance_x1": soft_comp,
            "hard_compliance_x1": hard_comp,
            "by_j_over_eps": j_rows,
        }

    # 1D: Curvature — shared hinge-square +c sum V_h delta_h^2 mirror RP kill
    # Exact link geometry of star(0) deleting the central vertex (edges idx >= m.N):
    s0 = m.lengths()
    m.freeze(s0)

    def _link_local(d: int) -> np.ndarray:
        n_t = m.nt[d]
        e_d = np.array(list(combinations(range(d + 1), 2)), dtype=int)
        F_l, T_l = s16n._dgram_operator(d - 1)
        out = np.full((n_t, len(e_d)), np.nan) if d >= 4 else np.empty(n_t)
        j_l, k_l = np.array(list(combinations(range(d), 2)), dtype=int).T if d >= 4 else (None, None)
        for i_s, ix_s in enumerate(m.ix[d][:n_t]):
            keep = ix_s >= m.N
            G_l = np.tensordot(s0[ix_s[keep]], T_l, axes=1)
            if d <= 3:
                out[i_s] = math.sqrt(float(np.linalg.det(G_l))) / math.factorial(d)
            else:
                W_l = F_l @ np.linalg.inv(G_l) @ F_l.T
                out[i_s, keep] = np.arccos(-W_l[j_l, k_l] / np.sqrt(W_l[j_l, j_l] * W_l[k_l, k_l]))
        return out

    A_link, V_link, al_link, th_link = (_link_local(d) for d in (2, 3, 4, 5))
    D_link = np.full(len(V_link), 2.0 * math.pi)
    B_link = np.full(2 * len(V_link), math.pi)
    for ix_m, arr_t in ((m.hidx, D_link), (m.cidx, B_link)):
        ix_c = ix_m[: len(th_link)]
        msk = (ix_c >= 0) & (ix_c < len(arr_t))
        np.add.at(arr_t, ix_c[msk], -th_link[msk])
    F_link = np.zeros_like(A_link)
    for k_g, (ii_g, ia_g, ib_g) in m.groups.items():
        sel = ii_g < len(A_link)
        th_g = al_link.ravel()[ia_g[sel]]
        be_g = B_link[ib_g[sel]]
        xv = np.ones(len(th_g))
        yv = np.zeros(len(th_g))
        zv = np.zeros(len(th_g))
        for i_s in range(k_g - 1):
            t_a = th_g[:, i_s]
            b_a = be_g[:, i_s] if i_s > 0 else np.zeros(len(th_g))
            c_t, s_t = np.cos(t_a), np.sin(t_a)
            c_b, s_b = np.cos(b_a), np.sin(b_a)
            u_v = c_b * yv + s_b * zv
            zv = -s_b * yv + c_b * zv
            xv, yv = c_t * xv + s_t * u_v, -s_t * xv + c_t * u_v
        cost_f = 1.0 - xv * np.cos(th_g[:, -1]) - np.sqrt(1.0 - xv * xv) * np.sin(th_g[:, -1])
        np.add.at(F_link, ii_g[sel], cost_f / (2.0 * k_g))
    r_slope_link = float(-V_link @ D_link)
    f_slope_est = float(A_link @ F_link)
    sq_slope_link = float(V_link @ (D_link ** 2))
    c_crit_sq = float(-(r_slope_link + 0.5 * f_slope_est) / sq_slope_link)

    # 2-state site mirror Gram test on periodic 2-vertex spatial mirror plane (amp=0 and amp=0.05)
    B_m = np.linalg.cholesky(np.eye(5) - np.ones((5, 5)) / 6.0)
    n_vec = np.linalg.inv(B_m)[:, 0]
    n_vec = n_vec / norm(n_vec)

    def _half_mirror_deficits(amp: float, t_shift: float) -> tuple[np.ndarray, np.ndarray, float]:
        sectors: dict[tuple, list[float]] = {}
        ev_lo = 10.0
        F_m = np.vstack((-np.ones(5), np.eye(5)))
        for j_v in (0, 1):
            for perm_5 in permutations(range(5)):
                if perm_5.index(0) < 3:
                    continue
                z_v = np.vstack((eye5[1] * j_v, eye5[1] * j_v + np.cumsum(eye5[list(perm_5)], axis=0)))
                x_v = z_v @ B_m + amp * (z_v[:, 0] * ((-1.0) ** z_v[:, 1]))[:, None] * n_vec
                d_v = z_v[None, :, :] - z_v[:, None, :]
                s_v = ((x_v[None, :, :] - x_v[:, None, :]) ** 2).sum(-1)
                mask_t = (np.abs(d_v) == eye5[0]).all(axis=-1)
                s_v = s_v + t_shift * mask_t
                G_v = 0.5 * (s_v[1:, 0, None] + s_v[0, None, 1:] - s_v[1:, 1:])
                ev_lo = min(ev_lo, float(eigvalsh(G_v)[0]))
                N_v = F_m @ np.linalg.inv(G_v) @ F_m.T
                for a_i, b_i in combinations(range(6), 2):
                    h_v = [i for i in range(6) if i != a_i and i != b_i]
                    if z_v[h_v[-1], 0] != 0:
                        continue
                    key_h = (int(z_v[h_v[0], 1] % 2), tuple(int(u) for u in (z_v[h_v] - z_v[h_v[0]]).flat))
                    v_h = x_v[h_v[1:]] - x_v[h_v[0]]
                    V_h = math.sqrt(float(np.linalg.det(v_h @ v_h.T))) / 6.0
                    al_h = math.acos(float(-N_v[a_i, b_i] / math.sqrt(N_v[a_i, a_i] * N_v[b_i, b_i])))
                    if key_h not in sectors:
                        sectors[key_h] = [V_h, math.pi]
                    sectors[key_h][1] -= al_h
        arr = np.array(list(sectors.values())).T
        return arr[0], arr[1], ev_lo

    curv_rp_rows = {}
    for amp in (0.0, 0.05):
        v_0, p_0, _ = _half_mirror_deficits(amp, 0.0)
        sub = {}
        for t_s in (-0.02, -0.01, 0.01, 0.02):
            v_t, p_t, ev_lo = _half_mirror_deficits(amp, t_s)
            if float(np.max(np.abs(v_0 - v_t))) > 1e-12:
                raise RuntimeError("Mirror hinge volume drifted")
            d2_sum = float(v_0 @ ((p_t - p_0) ** 2))
            y_exp = 2.0 * c_crit_sq * d2_sum
            sub[str(t_s)] = {
                "min_simplex_gram": ev_lo,
                "sum_V_dp2": d2_sum,
                "norm_min_eig": float(-math.expm1(0.5 * y_exp)),
                "norm_det": float(-math.expm1(y_exp)),
            }
        curv_rp_rows[f"amp_{amp}"] = sub

    # 1E: Multiplier — 2-sharp O(1/eps) + 2-finite O(1) split across q and eps
    mult_rows = {}
    for eps in (0.004, 0.002, 0.001, -0.002):
        L_c, L_fl, d_fit, Z_c = cache["col_1"]["solved"][str(eps)]
        _, der_fl = tb1.embed(d_fit)
        G_tan = tb1.Pxy.T @ der_fl[:, np.arange(10) % 5 != 0]
        spin_tan = np.linalg.qr(G_tan)[0]
        # 1-slab crossing block
        l1, U1 = eigh(_sym(tb1.C.T @ Z_c[1] @ tb1.C))
        if max(l1[:2]) >= 0.0 or min(l1[2:]) <= 0.0:
            raise RuntimeError("Unexpected 1-slab crossing inertia")
        X1 = U1[:, :2].T @ tb1.C.T @ Z_c[1] @ tb1.Pxy
        sv1_raw = [float(x) for x in np.linalg.svd(X1, compute_uv=False)]
        sv1_wh = [float(x) for x in np.linalg.svd(X1 / np.sqrt(-l1[:2, None]), compute_uv=False)]
        by_q = {}
        for q_lbl, q_v in (("0", 0.0), ("0.83", 0.83), ("pi", math.pi)):
            z_q = np.exp(1j * q_v)
            Hq = _sym(Z_c[1] + Z_c[0] / z_q + Z_c[2] * z_q)
            l2, U2 = eigh(_sym(tb1.PC.T @ Hq @ tb1.PC))
            if max(l2[:4]) >= 0.0 or min(l2[4:]) <= 0.0:
                raise RuntimeError("Unexpected 2-slab crossing inertia")
            R2 = U2[:, :4].conj().T @ tb1.PC.T @ Hq @ tb1.Pxy
            A2 = R2 / np.sqrt(-l2[:4, None])
            _, sv2, vh2 = np.linalg.svd(A2, full_matrices=False)
            V_weak = sv2[2:, None] * vh2[2:]
            valid_orth = null_space(np.vstack((vh2[:2], spin_tan.T)))
            by_q[q_lbl] = {
                "sv4": [float(x) for x in sv2],
                "prod_large_times_eps2": float(sv2[0] * sv2[1] * eps * eps),
                "weak_on_tangent_sv": [float(x) for x in np.linalg.svd(V_weak @ spin_tan, compute_uv=False)],
                "weak_on_orth_allowed_sv": [float(x) for x in np.linalg.svd(V_weak @ valid_orth, compute_uv=False)],
            }
        mult_rows[str(eps)] = {
            "slab1_neg_over_eps2": [float(x / (eps * eps)) for x in l1[:2]],
            "slab1_raw_sv": sv1_raw,
            "slab1_whitened_sv": sv1_wh,
            "by_q": by_q,
        }

    ok = bool(
        grad_err < 1e-12
        and max_hess_err < 1e-12
        and abs(strip_rows["col_3"]["by_eps"]["0.004"]["s1"] - 0.34745) < 5e-4
        and abs(strip_rows["col_4"]["by_eps"]["0.004"]["s1"] - 0.35541) < 5e-4
        and abs(square_rows["sq_12"]["by_eps"]["0.004"]["s1"] - 0.36163) < 5e-4
        and abs(square_rows["sq_13"]["by_eps"]["0.004"]["s1"] - 0.41401) < 5e-4
        and abs(select_info["predicted_slide_Lmax"] - 0.00696356) < 2e-5
        and strip_rows["col_1"]["by_eps"]["0.001"]["q083_recentered_proj_inv"] < 3.5
        and all(r["scalar_hess_fd_err"] < 1e-8 for r in back_rows.values())
        and abs(c_crit_sq - 0.827624) < 1e-4
        and curv_rp_rows["amp_0.0"]["-0.02"]["norm_min_eig"] < -0.002
        and curv_rp_rows["amp_0.05"]["-0.02"]["norm_min_eig"] < -0.002
        and mult_rows["0.001"]["by_q"]["0"]["sv4"][2] < 1e-10
        and abs(mult_rows["0.001"]["by_q"]["0.83"]["sv4"][2] - 0.09926) < 5e-4
        and abs(mult_rows["0.001"]["by_q"]["pi"]["sv4"][2] - 0.22771) < 5e-4
    )
    g1 = {
        "pass": ok,
        "gate1a_local_tangent_square": {
            "analytic_grad_err": grad_err,
            "analytic_hess_max_dir_err": max_hess_err,
            "strip_1_to_4_cols": strip_rows,
            "squares_2x2": square_rows,
        },
        "gate1b_select_and_recenter": select_info,
        "gate1c_load_and_backreaction": back_rows,
        "gate1d_curvature_hinge_square_kill": {
            "link_R_slope": r_slope_link,
            "link_Fan_slope_est": f_slope_est,
            "link_V_D2_slope": sq_slope_link,
            "c_crit_ray_cancellation": c_crit_sq,
            "two_state_mirror_rp_kill": curv_rp_rows,
        },
        "gate1e_multiplier_split": mult_rows,
    }
    return g1, cache


# =============================================================================
# GATE 2: FINITE-FREQUENCY (q != 0) COVARIANT MATTER EXCHANGE & WIDTH SCALING
# =============================================================================


def _analyze_finite_freq_exchange(tb: PeriodicWeylTube, L_c: np.ndarray, L_fl: np.ndarray, d_fit: np.ndarray, Z_c: list[np.ndarray], Z_fl: list[np.ndarray], eps: float, q: float, ch0: int, ch1: int) -> dict:
    z_q = np.exp(1j * q)
    nc = tb.nc
    n_soft = 10 * nc
    n_neg_c = 4 * nc
    res_c = tb.scalar_stress_bloch(L_c, eps, q, ch0, ch1)
    res_f = tb.scalar_stress_bloch(L_fl, 0.0, q, ch0, ch1)
    Jq_c = res_c["Jq"]
    Jq_f = res_f["Jq"]
    _, Vf = tb.embed(d_fit, z_q)
    flat_ward_err = float(norm(Vf.conj().T @ Jq_f))

    Hq = _sym(Z_c[1] + Z_c[0] / z_q + Z_c[2] * z_q)
    Hf = _sym(Z_fl[1] + Z_fl[0] / z_q + Z_fl[2] * z_q)
    # Full curved exchange decomposed by eigenmode sector (negative lapse vs positive tangent vs hard stiff)
    w_e, U_e = eigh(Hq)
    ord_e = np.argsort(np.abs(w_e))
    w_s, U_s = w_e[ord_e[:n_soft]], U_e[:, ord_e[:n_soft]]
    w_h, U_h = w_e[ord_e[n_soft:]], U_e[:, ord_e[n_soft:]]
    neg_mask = w_s < 0.0
    pos_mask = w_s > 0.0
    if int(np.sum(neg_mask)) != 2 * nc or int(np.sum(pos_mask)) != 8 * nc:
        raise RuntimeError(f"Unexpected soft-mode inertia at nc={nc}, eps={eps}, q={q}")
    # Quantitative eigenvector subspace identification against flat recentered lapse (0::5) vs spatial tangent (non-0::5)
    Q_lap, _ = np.linalg.qr(Vf[:, 0::5])
    Q_tan, _ = np.linalg.qr(Vf[:, np.arange(n_soft) % 5 != 0])
    neg_lapse_overlap = float((norm(Q_lap.conj().T @ U_s[:, neg_mask], "fro") ** 2) / (2.0 * nc))
    pos_tangent_overlap = float((norm(Q_tan.conj().T @ U_s[:, pos_mask], "fro") ** 2) / (8.0 * nc))
    c_neg = U_s[:, neg_mask].conj().T @ Jq_c
    c_pos = U_s[:, pos_mask].conj().T @ Jq_c
    c_hard = U_h.conj().T @ Jq_c
    E_neg = float(np.sum((np.abs(c_neg) ** 2) / w_s[neg_mask]).real)
    E_pos = float(np.sum((np.abs(c_pos) ** 2) / w_s[pos_mask]).real)
    E_hard = float(np.sum((np.abs(c_hard) ** 2) / w_h).real)
    E_full = E_neg + E_pos + E_hard

    # Recentered flat constrained-first reference
    Pf = null_space(Vf.conj().T)
    E_flat = float(np.vdot(Pf.conj().T @ Jq_f, solve(_sym(Pf.conj().T @ Hf @ Pf), Pf.conj().T @ Jq_f)).real)

    # Separated multiplier adverse controls via exact crossing-block Schur reduction:
    # (a) E_zero_small_coupling: delete ONLY the 2*nc small singular values sA[n_big:] in A_m -> A_big, keeping FULL source jn_scaled & c_full intact!
    # (b) E_drop_small_mult_sector: delete BOTH coupling sA[n_big:] AND source projection along uA[:, n_big:] (removing direct crossing-source contribution).
    H_cc = _sym(tb.PC.T @ Hq @ tb.PC)
    lc, Uc = eigh(H_cc)
    if max(lc[:n_neg_c]) >= 0.0 or min(lc[n_neg_c:]) <= 0.0:
        raise RuntimeError("Unexpected crossing inertia in exchange audit")
    H_cx = tb.PC.T @ Hq @ tb.Pxy
    H_xx = _sym(tb.Pxy.T @ Hq @ tb.Pxy)
    Jx = tb.Pxy.T @ Jq_c
    Jc = tb.PC.T @ Jq_c
    Up, lp = Uc[:, n_neg_c:], lc[n_neg_c:]
    Un, ln = Uc[:, :n_neg_c], lc[:n_neg_c]
    Mp = _sym(H_xx - (H_cx.conj().T @ Up) @ ((Up.conj().T @ H_cx) / lp[:, None]))
    Rn = Un.conj().T @ H_cx
    A_m = Rn / np.sqrt(-ln[:, None])
    uA, sA, vhA = np.linalg.svd(A_m, full_matrices=False)
    n_big = 2 * nc
    A_big = (uA[:, :n_big] * sA[:n_big]) @ vhA[:n_big, :]
    jp_eff = Jx - (H_cx.conj().T @ Up) @ ((Up.conj().T @ Jc) / lp)
    jn_eff = Un.conj().T @ Jc
    jn_scaled = jn_eff / np.sqrt(-ln)
    j_full_x = jp_eff + (A_m.conj().T @ jn_scaled)
    c_full = float(-np.vdot(jn_scaled, jn_scaled).real + np.vdot(Up.conj().T @ Jc, (Up.conj().T @ Jc) / lp).real)
    E_schur_chk = float(np.vdot(j_full_x, solve(_sym(Mp + A_m.conj().T @ A_m), j_full_x)).real) + c_full

    # Control (a): pure coupling-only deletion (source jn_scaled and direct crossing term c_full UNCHANGED)
    K_big = _sym(Mp + A_big.conj().T @ A_big)
    j_coup_x = jp_eff + (A_big.conj().T @ jn_scaled)
    E_zero_small_coupling = float(np.vdot(j_coup_x, solve(K_big, j_coup_x)).real) + c_full

    # Control (b): full 2*nc small-SV multiplier sector deletion (both coupling and source along uA[:, n_big:] removed)
    P_big = uA[:, :n_big] @ uA[:, :n_big].conj().T
    jn_big = P_big @ jn_scaled
    j_big_x = jp_eff + A_big.conj().T @ jn_big
    c_big = float(-np.vdot(jn_big, jn_big).real + np.vdot(Up.conj().T @ Jc, (Up.conj().T @ Jc) / lp).real)
    E_drop_small_sector = float(np.vdot(j_big_x, solve(K_big, j_big_x)).real) + c_big

    return {
        "flat_ward_err": flat_ward_err,
        "scalar_eom_err": max(res_c["eom_err"], res_f["eom_err"]),
        "neg_lapse_subspace_overlap": neg_lapse_overlap,
        "pos_tangent_subspace_overlap": pos_tangent_overlap,
        "E_full": E_full,
        "E_flat_recentered": E_flat,
        "E_zero_small_coupling": E_zero_small_coupling,
        "E_drop_small_mult_sector": E_drop_small_sector,
        "schur_recon_err": float(abs(E_full - E_schur_chk)),
        "E_neg_lapse": E_neg,
        "E_pos_tangent": E_pos,
        "E_hard_minus_flat": E_hard - E_flat,
        "diff_full_minus_flat": E_full - E_flat,
        "rel_diff_full_vs_flat": float((E_full - E_flat) / abs(E_flat)),
        "diff_coupling_only_deletion": E_full - E_zero_small_coupling,
        "diff_drop_small_mult_sector": E_full - E_drop_small_sector,
        "mult_small_svs": [float(x) for x in sA[n_big:]],
    }


def run_gate2_finite_freq_exchange(cache: dict) -> dict:
    """Gate 2A: 1-col across 4 frequencies, 4 curvatures (+-eps), and 4 covariant channels;
    Gate 2B: Multi-column & compact-square width scaling (2-col and 2x2 sq_12)."""
    tb1 = cache["col_1"]["tb"]
    # Cache shifted flat blocks per eps for 1-col
    g2a = {}
    max_ward_1 = 0.0
    max_schur_1 = 0.0
    for eps in (0.004, 0.002, 0.001, -0.002):
        L_c, L_fl, d_fit, Z_c = cache["col_1"]["solved"][str(eps)]
        _, Z_fl, _ = tb1.blocks(L_fl, 0.0)
        by_ch = {}
        for ch_lbl, c0, c1 in (("x1_x1", 1, 1), ("x1_x2", 1, 2), ("x0_x1", 0, 1), ("x0_x0", 0, 0)):
            by_q = {}
            q_list = (("0", 0.0), ("0.20", 0.20), ("0.83", 0.83), ("pi", math.pi)) if ch_lbl in ("x1_x1", "x0_x1") else (("0", 0.0), ("0.83", 0.83), ("pi", math.pi))
            for q_lbl, q_v in q_list:
                r = _analyze_finite_freq_exchange(tb1, L_c, L_fl, d_fit, Z_c, Z_fl, eps, q_v, c0, c1)
                max_ward_1 = max(max_ward_1, r["flat_ward_err"])
                max_schur_1 = max(max_schur_1, r["schur_recon_err"])
                by_q[q_lbl] = r
            by_ch[ch_lbl] = by_q
        g2a[str(eps)] = by_ch

    # Gate 2B: Width & Compact-Shape Scaling (2-col & 2x2 sq_12 at eps=0.004, 0.002)
    g2b = {}
    max_ward_wide = 0.0
    for geom_lbl in ("col_2", "sq_12"):
        tb = cache[geom_lbl]["tb"]
        by_e = {}
        for eps in (0.004, 0.002):
            L_c, L_fl, d_fit, Z_c = cache[geom_lbl]["solved"][str(eps)]
            _, Z_fl, _ = tb.blocks(L_fl, 0.0)
            by_ch = {}
            for ch_lbl, c0, c1 in (("x1_x1", 1, 1), ("x0_x1", 0, 1)):
                by_q = {}
                for q_lbl, q_v in (("0", 0.0), ("0.83", 0.83), ("pi", math.pi)):
                    r = _analyze_finite_freq_exchange(tb, L_c, L_fl, d_fit, Z_c, Z_fl, eps, q_v, c0, c1)
                    max_ward_wide = max(max_ward_wide, r["flat_ward_err"])
                    by_q[q_lbl] = r
                by_ch[ch_lbl] = by_q
            by_e[str(eps)] = by_ch
        g2b[geom_lbl] = {"nc": tb.nc, "n_edges": tb.n, "by_eps": by_e}

    # Check key physical facts cleanly (exact Bloch conservation, subspace identification, separated multiplier controls, & sign/scaling)
    r_x0x1_0 = g2a["0.001"]["x0_x1"]["0"]
    r_x0x1_pi = g2a["0.001"]["x0_x1"]["pi"]
    r_x1x1_0 = g2a["0.001"]["x1_x1"]["0"]
    r_x1x1_pi = g2a["0.001"]["x1_x1"]["pi"]
    r_x0x0_0_004 = g2a["0.004"]["x0_x0"]["0"]
    r_x0x0_0 = g2a["0.001"]["x0_x0"]["0"]
    r_x0x0_pi = g2a["0.001"]["x0_x0"]["pi"]
    r_x0x0_neg = g2a["-0.002"]["x0_x0"]["0"]
    r_x0x1_neg = g2a["-0.002"]["x0_x1"]["0"]
    ok = bool(
        max_ward_1 < 1e-12
        and max_ward_wide < 1e-12
        and max_schur_1 < 1e-6
        and r_x0x1_0["neg_lapse_subspace_overlap"] > 0.998
        and r_x0x1_pi["neg_lapse_subspace_overlap"] > 0.998
        and r_x0x1_pi["pos_tangent_subspace_overlap"] > 0.998
        # Hard sector shrinks smoothly with eps (e.g. >10x drop from eps=0.004 to 0.001 on x0_x0), while ALL four
        # channels — including Bloch x0_x0 (~+1.08e-6 tangential remnant, zero lapse) — retain persistent O(1) soft remnants!
        and abs(r_x0x1_0["E_hard_minus_flat"]) < 1e-5
        and abs(r_x0x0_0["E_hard_minus_flat"]) < 0.1 * abs(r_x0x0_0_004["E_hard_minus_flat"])
        and abs(r_x0x0_0["E_neg_lapse"]) < 1e-15
        and r_x0x0_0["E_pos_tangent"] > 8e-7
        and r_x0x0_neg["E_pos_tangent"] > 8e-7
        and r_x0x0_pi["E_pos_tangent"] > 4e-7
        and r_x0x1_0["E_neg_lapse"] < -2e-4
        and r_x0x1_neg["E_neg_lapse"] < -2e-4
        and r_x1x1_0["E_pos_tangent"] > +4e-5
        and r_x0x1_pi["diff_full_minus_flat"] > +2e-4
        # Separated adverse controls: pure coupling deletion vanishes at q=0 and turns on O(3e-5) at q=pi;
        # full small-SV sector deletion removes the direct negative crossing source (-3.06e-4) at q=0!
        and abs(r_x0x1_0["diff_coupling_only_deletion"]) < 1e-8
        and abs(r_x0x1_pi["diff_coupling_only_deletion"]) > 2e-5
        and abs(r_x1x1_pi["diff_coupling_only_deletion"]) > 2e-5
        and abs(r_x0x1_0["diff_drop_small_mult_sector"]) > 2e-4
    )
    return {
        "pass": ok,
        "scope_note": (
            "Exact boundary-driven Bloch-conforming on-shell finite-element massless scalar stress (including Bloch "
            "plane-wave x0_x0 = (L_0/(iq)) exp(iq x_0/L_0)) on finite clamped 1-col (1,200 simplices), 2-col, and "
            "2x2 sq_12 curved pure-spatial Weyl tubes (fixed exterior, zero MC). Width scaling is explicitly "
            "channel-dependent on these finite tubes and does not claim continuum/unclamped universality."
        ),
        "max_flat_ward_1col": max_ward_1,
        "max_flat_ward_wide": max_ward_wide,
        "max_schur_recon_err_1col": max_schur_1,
        "gate2a_1col_finite_freq": g2a,
        "gate2b_wide_and_square": g2b,
    }


# =============================================================================
# GATE 3: CONSTRAINED-TRANSFER COMPOSITION & GAUSSIAN DETERMINANT ACCOUNTING
# =============================================================================


def run_gate3_constrained_transfer_and_determinants(cache: dict) -> dict:
    """Compare sequential 1-slab constrained reduction + middle-slice composition vs
    joint 2-slab constrained reduction (both exponent and log-determinant normalization)
    on open 3-slice (x_0, x_1, x_2) and periodic 2-slab tubes across eps=0.004..0.001."""
    tb1 = cache["col_1"]["tb"]
    X, Y, C, F = tb1.X, tb1.Y, tb1.C, tb1.F
    nX = X.shape[1]  # 30 spatial edges per slice
    nC = C.shape[1]  # 31 crossing edges per slab

    by_eps = {}
    for eps in (0.004, 0.002, 0.001, -0.002):
        L_c, _, _, Z_c = cache["col_1"]["solved"][str(eps)]
        H0 = Z_c[1]
        # Verify exact cross-slab crossing decoupling (E^T H F == 0 and U^T Z[0] U == 0)
        cross_EF = float(norm(C.T @ H0 @ F))
        cross_Z0 = float(norm(tb1.PC.T @ Z_c[0] @ tb1.PC))

        # 1. Single-slab [0, 1] block on (x_0, x_1, y_E):
        # Diagonal slice blocks split equally between the two adjacent slabs: H_xx_slab = (X^T H0 X)/2, H_yy_slab = (Y^T H0 Y)/2
        H_x0x0 = _sym(0.5 * X.T @ H0 @ X)
        H_x1x1 = _sym(0.5 * Y.T @ H0 @ Y)
        H_x0x1 = X.T @ H0 @ Y
        H_EE = _sym(C.T @ H0 @ C)
        H_Ex0 = C.T @ H0 @ X
        H_Ex1 = C.T @ H0 @ Y
        # Split H_EE into 2 negative multiplier modes (integrated along y = i*ell) and 29 positive modes (real contour)
        lE, UE = eigh(H_EE)
        if max(lE[:2]) >= 0.0 or min(lE[2:]) <= 0.0:
            raise RuntimeError("Unexpected 1-slab crossing inertia in Gate 3")
        # Exact Gaussian integral over y_E (29 real + 2 imaginary):
        # Exponent Schur complement: S_1(x_0, x_1) = 1/2 [x_0, x_1]^T M_1 [x_0, x_1]
        # Note: for BOTH positive and negative eigenvalues, stationary Schur complement is H_ss - H_sE H_EE^{-1} H_Es!
        # For l < 0 on y = i*ell: exp(-(1/2 |l| ell^2 + i ell^T r)) -> exp(-1/2 r^T |l|^{-1} r) = exp(-1/2 (-r^T l^{-1} r)),
        # which ADDS +|l|^{-1} r^T r to the real positive spatial exponent!
        H_EE_inv = (UE / lE) @ UE.T
        W1 = np.hstack((H_Ex0, H_Ex1))
        H_s1 = _sym(np.block([[H_x0x0, H_x0x1], [H_x0x1.T, H_x1x1]]))
        M1 = _sym(H_s1 - W1.T @ H_EE_inv @ W1)
        A1 = M1[:nX, :nX]
        D1 = M1[:nX, nX:]
        B1 = M1[nX:, nX:]
        ev_M1_min = float(eigvalsh(M1)[0])
        # Exact log-normalization of 1-slab constrained integral (dropping common 2*pi constants):
        # -0.5 * sum log|lE| = -0.5 * log|det H_EE| = log_norm_pos + log_norm_neg_mult
        log_det_neg_1 = float(np.sum(np.log(-lE[:2])))
        log_det_pos_1 = float(np.sum(np.log(lE[2:])))
        log_norm_1slab = -0.5 * (log_det_neg_1 + log_det_pos_1)

        # 2. SEQUENTIAL vs JOINT 2-slab constrained composition evaluated in high-precision mpmath (dps=40)
        # on the exact assembled float64 blocks so O(1/eps^4) Schur condition-number squaring in K_mid_seq
        # (cond ~ 1.2e14 at eps=0.001) does not obscure the exact algebraic composition & determinant identity!
        H_FF = _sym(F.T @ H0 @ F)
        H_Fx1 = F.T @ H0 @ Y
        H_Fx2 = F.T @ Z_c[2] @ X  # F in cell 0 couples to X in cell +1 (dh = +1 -> Z_c[2])
        H_x1x2 = Y.T @ Z_c[2] @ X
        lF = eigvalsh(H_FF)
        H_out_out = _sym(np.block([[H_x0x0, np.zeros((nX, nX))], [np.zeros((nX, nX)), H_x0x0]]))
        H_in_in = _sym(
            np.block(
                [
                    [2.0 * H_x1x1, H_Ex1.T, H_Fx1.T],
                    [H_Ex1, H_EE, C.T @ H0 @ F],
                    [H_Fx1, F.T @ H0 @ C, H_FF],
                ]
            )
        )
        H_out_in = np.block(
            [
                [H_x0x1, H_Ex0.T, np.zeros((nX, nC))],
                [H_x1x2.T, np.zeros((nX, nC)), H_Fx2.T],
            ]
        )
        l_in = eigvalsh(H_in_in)
        n_neg_in = int(np.sum(l_in < 0.0))
        # Float64 condition number of middle-slice Schur block (scales as O(1/eps^4)!)
        K_mid_f64 = _sym(M1[nX:, nX:] + _sym(H_x1x1 - H_Fx1.T @ np.linalg.solve(H_FF, H_Fx1)))
        ev_mid_f64 = eigvalsh(K_mid_f64)
        cond_mid_f64 = float(ev_mid_f64[-1] / ev_mid_f64[0])

        with mp.workdps(40):
            def _to_mp(arr: np.ndarray) -> mp.matrix:
                return mp.matrix([[mp.mpf(float(v)) for v in row] for row in arr])

            def _mp_logabsdet(M_mp: mp.matrix) -> mp.mpf:
                return mp.log(abs(mp.det(M_mp)))

            def _mp_to_np(M_mp: mp.matrix) -> np.ndarray:
                nr, nc_m = M_mp.rows, M_mp.cols
                return np.array([[float(M_mp[i, j]) for j in range(nc_m)] for i in range(nr)], dtype=float)

            def _mp_solve_mat(A_mp: mp.matrix, B_mp: mp.matrix) -> mp.matrix:
                return (A_mp ** -1) * B_mp

            m_HEE = _to_mp(H_EE)
            m_HFF = _to_mp(H_FF)
            m_W1 = _to_mp(W1)
            m_W2 = _to_mp(np.hstack((H_Fx1, H_Fx2)))
            m_Hs1 = _to_mp(H_s1)
            m_Hs2 = _to_mp(_sym(np.block([[H_x1x1, H_x1x2], [H_x1x2.T, H_x0x0]])))
            m_M1 = m_Hs1 - m_W1.T * _mp_solve_mat(m_HEE, m_W1)
            m_M2 = m_Hs2 - m_W2.T * _mp_solve_mat(m_HFF, m_W2)
            m_Kmid = m_M1[nX:, nX:] + m_M2[:nX, :nX]
            m_Kout = mp.zeros(2 * nX, 2 * nX)
            for i_r in range(nX):
                for j_c in range(nX):
                    m_Kout[i_r, j_c] = m_M1[i_r, j_c]
                    m_Kout[nX + i_r, nX + j_c] = m_M2[nX + i_r, nX + j_c]
            m_Cout = mp.zeros(2 * nX, nX)
            for i_r in range(nX):
                for j_c in range(nX):
                    m_Cout[i_r, j_c] = m_M1[i_r, nX + j_c]
                    m_Cout[nX + i_r, j_c] = m_M2[nX + i_r, j_c]
            m_M2_seq = m_Kout - m_Cout * _mp_solve_mat(m_Kmid, m_Cout.T)

            m_Hoo = _to_mp(H_out_out)
            m_Hii = _to_mp(H_in_in)
            m_Hoi = _to_mp(H_out_in)
            m_M2_joint = m_Hoo - m_Hoi * _mp_solve_mat(m_Hii, m_Hoi.T)

            m_ld_E = _mp_logabsdet(m_HEE)
            m_ld_F = _mp_logabsdet(m_HFF)
            m_ld_mid = _mp_logabsdet(m_Kmid)
            m_ld_in = _mp_logabsdet(m_Hii)
            m_ln_seq = -mp.mpf("0.5") * (m_ld_E + m_ld_F + m_ld_mid)
            m_ln_joint = -mp.mpf("0.5") * m_ld_in

            # Sourced 2-slab composition identity in mpmath
            rng_src = np.sin(np.arange(1, nX + 2 * nC + 1) * 1.13)
            m_jx1 = mp.matrix([mp.mpf(float(v)) for v in rng_src[:nX]])
            m_jE = mp.matrix([mp.mpf(float(v)) for v in rng_src[nX : nX + nC]])
            m_jF = mp.matrix([mp.mpf(float(v)) for v in rng_src[nX + nC :]])
            m_jin = mp.matrix([mp.mpf(float(v)) for v in rng_src])
            m_src_joint = mp.mpf("0.5") * (m_jin.T * mp.lu_solve(m_Hii, m_jin))[0]
            m_invE_jE = mp.lu_solve(m_HEE, m_jE)
            m_invF_jF = mp.lu_solve(m_HFF, m_jF)
            m_jx1_eff = m_jx1 - _to_mp(H_Ex1).T * m_invE_jE - _to_mp(H_Fx1).T * m_invF_jF
            m_src_seq = mp.mpf("0.5") * (
                (m_jE.T * m_invE_jE)[0]
                + (m_jF.T * m_invF_jF)[0]
                + (m_jx1_eff.T * mp.lu_solve(m_Kmid, m_jx1_eff))[0]
            )
            diff_M2 = m_M2_seq - m_M2_joint
            exp_comp_err = float(mp.mnorm(diff_M2, "F") / mp.mnorm(m_M2_joint, "F"))
            log_det_comp_err = float(abs(m_ln_seq - m_ln_joint))
            src_comp_err = float(abs(m_src_seq - m_src_joint) / abs(m_src_joint))
            M_2slab_seq_np = _sym(_mp_to_np(m_M2_seq))
            K_mid_np = _sym(_mp_to_np(m_Kmid))
            log_det_mid = float(m_ld_mid)
            log_norm_2slab_seq = float(m_ln_seq)

        ev_mid = eigvalsh(K_mid_np)
        ev_2slab_min = float(eigvalsh(M_2slab_seq_np)[0])

        by_eps[str(eps)] = {
            "cross_EF_norm": cross_EF,
            "cross_Z0_norm": cross_Z0,
            "slab1_spatial_min_eig": ev_M1_min,
            "slab2_composed_min_eig": ev_2slab_min,
            "mid_slice_min_eig": float(ev_mid[0]),
            "mid_slice_cond_f64": cond_mid_f64,
            "mid_slice_n_soft_lt_1e-4": int(np.sum(ev_mid < 1e-4)),
            "joint_inner_n_neg": n_neg_in,
            "seq_vs_joint_exponent_rel_err": exp_comp_err,
            "seq_vs_joint_log_norm_err": log_det_comp_err,
            "seq_vs_joint_sourced_rel_err": src_comp_err,
            "log_det_neg_1slab": log_det_neg_1,
            "log_det_mid_slice": log_det_mid,
            "log_norm_1slab": log_norm_1slab,
            "log_norm_2slab_seq": log_norm_2slab_seq,
        }

    # Measure exact |eps|-scaling slopes of log|det C_E| and log|det(2A_mid)| between eps=0.004 and eps=0.001!
    dlog_eps = math.log(0.004 / 0.001)
    slope_neg_det_1slab = (by_eps["0.004"]["log_det_neg_1slab"] - by_eps["0.001"]["log_det_neg_1slab"]) / dlog_eps
    slope_mid_det = (by_eps["0.004"]["log_det_mid_slice"] - by_eps["0.001"]["log_det_mid_slice"]) / dlog_eps
    slope_2slab_log_norm = (by_eps["0.004"]["log_norm_2slab_seq"] - by_eps["0.001"]["log_norm_2slab_seq"]) / dlog_eps
    # Dropped-determinant adverse controls (kept strictly separated):
    # - single-slab negative-multiplier factor |det C_E|^{-1/2} ~ |eps|^{-2} -> 4.00x (2 slabs alone: 16.0x)
    # - middle-slice determinant |det(2A_mid)|^{-1/2} ~ |eps|^{-3} -> 8.00x
    # - combined 2-slab total Gaussian normalization |det H_in|^{-1/2} ~ |eps|^{-7} -> 128.0x
    dropped_det_1slab_ratio_004_vs_002 = math.exp(-0.5 * (by_eps["0.002"]["log_det_neg_1slab"] - by_eps["0.004"]["log_det_neg_1slab"]))
    dropped_det_mid_ratio_004_vs_002 = math.exp(-0.5 * (by_eps["0.002"]["log_det_mid_slice"] - by_eps["0.004"]["log_det_mid_slice"]))
    dropped_det_2slab_ratio_004_vs_002 = math.exp(by_eps["0.002"]["log_norm_2slab_seq"] - by_eps["0.004"]["log_norm_2slab_seq"])

    ok = bool(
        all(
            r["cross_EF_norm"] < 1e-13
            and r["cross_Z0_norm"] < 1e-13
            and r["slab1_spatial_min_eig"] > 0.0
            and r["slab2_composed_min_eig"] > 0.0
            and r["joint_inner_n_neg"] == 4
            and r["seq_vs_joint_exponent_rel_err"] < 1e-10
            and r["seq_vs_joint_log_norm_err"] < 1e-9
            and r["seq_vs_joint_sourced_rel_err"] < 1e-10
            for r in by_eps.values()
        )
        and abs(slope_neg_det_1slab - 4.0) < 0.02
        and abs(dropped_det_1slab_ratio_004_vs_002 - 4.0) < 0.02
        and abs(dropped_det_mid_ratio_004_vs_002 - 8.0) < 0.05
        and abs(dropped_det_2slab_ratio_004_vs_002 - 128.0) < 0.5
    )
    return {
        "pass": ok,
        "scope_note": (
            "Open 3-slice (x_0, x_1, x_2) Gaussian constrained-transfer composition on the 1-col curved pure-spatial "
            "Weyl tube (2 negative multiplier modes integrated along y = i*ell per slab and real middle-slice x_1). "
            "Forty-digit mpmath verifies exact algebraic composition of the float64 assembled blocks and measures "
            "finite-range |eps| determinant scaling exponents (4.00, 6.00, -7.00); does not verify absolute contour "
            "normalization, the full source-dependent boundary kernel, or a non-perturbative FP measure."
        ),
        "by_eps": by_eps,
        "eps_scaling_exponents_0p004_to_0p001": {
            "dlog_det_neg_1slab_over_dlog_eps": slope_neg_det_1slab,
            "dlog_det_mid_slice_over_dlog_eps": slope_mid_det,
            "dlog_norm_2slab_over_dlog_eps": slope_2slab_log_norm,
        },
        "dropped_det_adverse_control": {
            "slab1_neg_mult_norm_ratio_002_over_004": dropped_det_1slab_ratio_004_vs_002,
            "slab2_neg_mult_only_ratio_002_over_004": dropped_det_1slab_ratio_004_vs_002 ** 2,
            "mid_slice_norm_ratio_002_over_004": dropped_det_mid_ratio_004_vs_002,
            "slab2_total_norm_ratio_002_over_004": dropped_det_2slab_ratio_004_vs_002,
        },
    }


# =============================================================================
# GATE 4: PAIRED CONSISTENCY, SENSITIVITY, & MUST-FAIL CONTROLS
# =============================================================================


def run_gate4_controls(g1: dict, g2: dict, g3: dict) -> dict:
    r01_0 = g2["gate2a_1col_finite_freq"]["0.001"]["x0_x1"]["0"]
    r01_pi = g2["gate2a_1col_finite_freq"]["0.001"]["x0_x1"]["pi"]
    r11_pi = g2["gate2a_1col_finite_freq"]["0.001"]["x1_x1"]["pi"]
    r00_0_004 = g2["gate2a_1col_finite_freq"]["0.004"]["x0_x0"]["0"]
    r00_0 = g2["gate2a_1col_finite_freq"]["0.001"]["x0_x0"]["0"]
    r00_pi = g2["gate2a_1col_finite_freq"]["0.001"]["x0_x0"]["pi"]
    r00_neg = g2["gate2a_1col_finite_freq"]["-0.002"]["x0_x0"]["0"]
    dc = g3["dropped_det_adverse_control"]
    checks = {
        "calib_analytic_star_hessian_ok": (
            g1["gate1a_local_tangent_square"]["analytic_grad_err"] < 1e-12
            and g1["gate1a_local_tangent_square"]["analytic_hess_max_dir_err"] < 1e-12
        ),
        "calib_select_flat_predicts_curved_slide": (
            abs(g1["gate1b_select_and_recenter"]["predicted_slide_Lmax"] - g1["gate1b_select_and_recenter"]["curved_eps0p001_slide_Lmax"]) < 5e-5
        ),
        "calib_exact_flat_ward_all_q_and_geoms": (
            g2["max_flat_ward_1col"] < 1e-12 and g2["max_flat_ward_wide"] < 1e-12
        ),
        "calib_bloch_x0x0_hard_shrinks_with_small_tangential_remnant_and_overlaps": (
            abs(r00_0["E_hard_minus_flat"]) < 0.1 * abs(r00_0_004["E_hard_minus_flat"])
            and abs(r00_0["E_neg_lapse"]) < 1e-15
            and r00_0["E_pos_tangent"] > 8e-7
            and r00_neg["E_pos_tangent"] > 8e-7
            and r00_pi["E_pos_tangent"] > 4e-7
            and r01_pi["neg_lapse_subspace_overlap"] > 0.998
            and r01_pi["pos_tangent_subspace_overlap"] > 0.998
        ),
        "calib_1slab_vs_2slab_exact_composition": all(
            r["seq_vs_joint_exponent_rel_err"] < 1e-10 and r["seq_vs_joint_log_norm_err"] < 1e-9
            for r in g3["by_eps"].values()
        ),
        "must_fail_shared_hinge_square_breaks_site_rp": (
            g1["gate1d_curvature_hinge_square_kill"]["two_state_mirror_rp_kill"]["amp_0.0"]["-0.02"]["norm_min_eig"] < -0.002
            and g1["gate1d_curvature_hinge_square_kill"]["two_state_mirror_rp_kill"]["amp_0.05"]["-0.02"]["norm_min_eig"] < -0.002
        ),
        "adverse_pure_coupling_deletion_vanishes_q0_shifts_qpi": (
            abs(r01_0["diff_coupling_only_deletion"]) < 1e-8
            and abs(r01_pi["diff_coupling_only_deletion"]) > 2e-5
            and abs(r11_pi["diff_coupling_only_deletion"]) > 2e-5
        ),
        "adverse_full_small_sector_deletion_shifts_T01_q0": (
            abs(r01_0["diff_drop_small_mult_sector"]) > 2e-4
        ),
        "must_fail_dropped_determinant_separate_1slab_mid_2slab": (
            abs(dc["slab1_neg_mult_norm_ratio_002_over_004"] - 4.0) < 0.02
            and abs(dc["mid_slice_norm_ratio_002_over_004"] - 8.0) < 0.05
            and abs(dc["slab2_total_norm_ratio_002_over_004"] - 128.0) < 0.5
        ),
    }
    return {"pass": all(checks.values()), "checks": checks}


def main() -> None:
    t0 = time.time()
    mesh = s16n.StarFanMesh()
    g1, cache = run_gate1_companions(mesh)
    t1 = time.time()
    g2 = run_gate2_finite_freq_exchange(cache)
    t2 = time.time()
    g3 = run_gate3_constrained_transfer_and_determinants(cache)
    t3 = time.time()
    g4 = run_gate4_controls(g1, g2, g3)
    t4 = time.time()

    all_pass = bool(g1["pass"] and g2["pass"] and g3["pass"] and g4["pass"])
    report = {
        "sprint": "Tier-1 Sprint 18N",
        "elapsed_s": t4 - t0,
        "timings_s": {
            "gate1_companions": t1 - t0,
            "gate2_finite_freq_exchange": t2 - t1,
            "gate3_constrained_transfer_and_determinants": t3 - t2,
            "gate4_controls": t4 - t3,
        },
        "all_pass": all_pass,
        "gate1_companions": g1,
        "gate2_finite_freq_exchange": g2,
        "gate3_constrained_transfer": g3,
        "gate4_controls": g4,
    }
    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(report, indent=2) + "\n")
    r01_0 = g2["gate2a_1col_finite_freq"]["0.001"]["x0_x1"]["0"]
    r01_pi = g2["gate2a_1col_finite_freq"]["0.001"]["x0_x1"]["pi"]
    r11_0 = g2["gate2a_1col_finite_freq"]["0.001"]["x1_x1"]["0"]
    r2c_01 = g2["gate2b_wide_and_square"]["col_2"]["by_eps"]["0.002"]["x0_x1"]["0"]
    rsq_01 = g2["gate2b_wide_and_square"]["sq_12"]["by_eps"]["0.002"]["x0_x1"]["0"]
    print(f"S18N ALL_PASS={all_pass} elapsed={t4 - t0:.2f}s")
    print(
        f"  G1={g1['pass']} (s1_34={g1['gate1a_local_tangent_square']['strip_1_to_4_cols']['col_3']['by_eps']['0.004']['s1']:.4f},"
        f"{g1['gate1a_local_tangent_square']['strip_1_to_4_cols']['col_4']['by_eps']['0.004']['s1']:.4f};"
        f" select={g1['gate1b_select_and_recenter']['predicted_slide_Lmax']:.6f};"
        f" sq_RP={g1['gate1d_curvature_hinge_square_kill']['two_state_mirror_rp_kill']['amp_0.0']['-0.02']['norm_min_eig']:+.5f})"
    )
    print(
        f"  G2={g2['pass']} (1col T11_0={r11_0['diff_full_minus_flat']:+.2e},"
        f" T01_0={r01_0['diff_full_minus_flat']:+.2e}, T01_pi={r01_pi['diff_full_minus_flat']:+.2e};"
        f" 2col_T01_0={r2c_01['rel_diff_full_vs_flat']:+.4%}, sq12_T01_0={rsq_01['rel_diff_full_vs_flat']:+.4%})"
    )
    print(
        f"  G3={g3['pass']} (comp_exp={g3['by_eps']['0.001']['seq_vs_joint_exponent_rel_err']:.2e},"
        f" comp_det={g3['by_eps']['0.001']['seq_vs_joint_log_norm_err']:.2e},"
        f" slope_neg={g3['eps_scaling_exponents_0p004_to_0p001']['dlog_det_neg_1slab_over_dlog_eps']:.3f},"
        f" slope_2slab_norm={g3['eps_scaling_exponents_0p004_to_0p001']['dlog_norm_2slab_over_dlog_eps']:.3f})"
        f" G4={g4['pass']}"
    )
    if not all_pass:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
