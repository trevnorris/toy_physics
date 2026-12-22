#!/usr/bin/env python3
"""Tier-1 Sprint 15N: Single-Slice No-Go, One-Slab Extrinsic Fan Stabilizer,
Displaced-Flat Boundary Predictor (Fan vs Regge/Sine), Non-Planar Corrugated
Flat-5D 1-Slab Bloch Transfer Test, & Curved-Background IR Refinement Scaling.

Four independent first-principles physics gates (zero MC, zero AST assertions,
zero hardcoded target constants, standalone without importing companion scripts):
  Gate 1: Independent verification of the single-slice intrinsic no-go polarization
          theorem, the 720-simplex / 610-face one-slab spherical-fan compensator
          (Fan), and the displaced-flat boundary predictor (Boundary) comparing
          Fan directly against 5D Regge and Pure Sine (plus 3x3 polarized boundary
          matrix C2(w_a, w_b) and curved stationary solutions at eps=+-0.002, +-0.001).
  Gate 2: Non-planar corrugated flat-5D slice test (X(z) = z@B + A0*(-1)^z1 e_0,
          A0 = 0.05; exact S=0, grad=0, live dihedral turns |psi| up to 0.244 rad,
          live Fan interslice coupling ||H_fan[out,out]|| ~ 0.453): computes the exact
          62x62 Bloch Hessian (same-origin 31x31 block cross-checked against star
          Hessian to ~1e-15), verifies zero 2-step e^(+-2ip) harmonics in the
          in-slice Schur complement Hs(p), exact 1-slab Markov transfer ||C(n) - R1^n||,
          positive C(0), five isolated light decay modes approaching unit speed along
          two sampled spatial-ray momenta, and close finite-momentum agreement with
          the 5D Einstein-Hilbert kernel (rel_EH ~ 7.6e-7 temporal, 4.7e-5 spatial,
          5.3e-5 oblique) — paired against the MUST-FAIL averaged-side 2-slab control
          (which generates 2-step e^(+-2ip) harmonics and breaks Markov transfer) and
          Pure Sine (indefinite C(0)). Explicitly discloses that the corrugated
          background breaks origin-centered inversion (leaving shifted inversion
          z -> e_1 - z), producing non-Hermitian R1 and complex UV transfer
          eigenvalues that obstruct an ordinary positive self-adjoint one-step
          transfer / reflection-positivity interpretation on this tested space.
  Gate 3: Curved-background refinement ladder at fixed lattice-unit coupling
          (eps in {0.004, 0.002, 0.001, 0.0005}; at fixed curvature R, halving a
          quarters eps, so eps = 0.004 -> 0.001 tests a -> a/2, giving ~16x
          O(eps^2) scaling; physical continuum scaling depends additionally on how
          kappa scales with a since 5D Regge hinge volume scales as a^3 while Fan
          triangle area scales as a^2) and sampled lattice-unit kappa sensitivity of
          Fan's Electric Weyl c2 (positive for kappa in {0.05, 0.25, 0.50},
          negative for kappa in {1.0, 2.0}; Regge positive, plus Magnetic Weyl
          flat-slice and Pure 4D Weyl controls).
  Gate 4: Paired MUST-FAIL controls (single-slice polarization positivity, old
          spatial_even breaking flat normal shifts & curved O(eps) lifting, averaged
          2-slab fan breaking 1-slab Markov transfer, and off-shell curved analytic
          gradient & complex-step Hessian FD cross-checks).
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from collections import defaultdict
from functools import lru_cache
from itertools import accumulate, combinations, permutations, product
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from numpy.linalg import eigvalsh, norm

RESULTS_PATH = Path(__file__).resolve().parent / "results" / "s15n_fan_stabilizer_and_bent_rp.json"

D5 = 5
EYE5 = np.eye(D5, dtype=float)
EDGE_TYPES = np.array([v for v in product((0, 1), repeat=D5) if any(v)], dtype=int)
EDGE_INDEX = {tuple(v): i for i, v in enumerate(EDGE_TYPES)}
PAIRS_5D = list(combinations(range(6), 2))
PAIRS_4D = list(combinations(range(5), 2))
PAIRS_3D = list(combinations(range(4), 2))
PAIRS_2D = list(combinations(range(3), 2))

SYM_BASES_5D = np.array(
    [
        np.diag([1.0 if k == i else 0.0 for k in range(D5)])
        if i == j
        else (np.outer(EYE5[i], EYE5[j]) + np.outer(EYE5[j], EYE5[i])) / math.sqrt(2.0)
        for i in range(D5)
        for j in range(i, D5)
    ],
    dtype=float,
)


def _skew_basis_5d(skew: float = 1.0 / 6.0) -> np.ndarray:
    """Build A5* skew basis with axis 0 orthogonal to spatial primitive vectors rows 1..4."""
    B = np.linalg.cholesky(np.eye(D5) - skew * np.ones((D5, D5)))
    n0 = np.linalg.inv(B)[:, 0]
    n0 = n0 / norm(n0)
    u = n0 - EYE5[0]
    if norm(u) > 1e-12:
        B = B @ (np.eye(D5) - 2.0 * np.outer(u, u) / (u @ u))
    return B


def _dgram_operator(dim: int) -> tuple[np.ndarray, np.ndarray]:
    """Return barycentric difference matrix F (dim+1, dim) and linear squared-length-to-Gram
    tensor T (n_pairs, dim, dim) such that G = sum_p s_p T[p]."""
    pairs = list(combinations(range(dim + 1), 2))
    D = np.zeros((len(pairs), dim + 1, dim + 1), dtype=float)
    for n_i, (i, j) in enumerate(pairs):
        D[n_i, i, j] = 1.0
        D[n_i, j, i] = 1.0
    F = np.vstack((-np.ones(dim, dtype=float), np.eye(dim, dtype=float)))
    return F, -0.5 * F.T @ D @ F


# =============================================================================
# STANDALONE 720-SIMPLEX / 610-FACE STAR MESH FOR REGGE, SINE, OLD, AND FAN
# =============================================================================

_ENC_AXES = [31 ** i for i in range(D5)]


def _decode_vertex(code: int) -> tuple[int, int, int, int, int]:
    out = []
    val = int(code)
    for _ in range(D5):
        j = (val + 15) % 31 - 15
        out.append(j)
        val = (val - j) // 31
    if val != 0:
        raise ValueError(f"Vertex code overflow: {code}")
    return (out[0], out[1], out[2], out[3], out[4])


def _encode_vertex(z: tuple[int, ...]) -> int:
    return sum(int(z[k]) * _ENC_AXES[k] for k in range(D5))


def _layer_of(code: int) -> int:
    return (int(code) + 15) % 31 - 15


@lru_cache(None)
def _star_simplices_around_zero(dim: int) -> list[tuple[int, ...]]:
    return [
        tuple(y - x for y in s)
        for p in permutations(_ENC_AXES[-dim:])
        for s in [list(accumulate(p, initial=0))]
        for x in s
    ]


@lru_cache(None)
def _members_of(dim: int, face_rel: tuple[int, ...]) -> tuple[tuple[int, ...], ...]:
    fset = set(face_rel)
    return tuple(s for s in _star_simplices_around_zero(dim) if fset.issubset(s))


def _fan_of(dim: int, face: tuple[int, ...]) -> list[tuple[int, ...]]:
    f0 = face[0]
    rel = tuple(x - f0 for x in face)
    return [tuple(y + f0 for y in s) for s in _members_of(dim, rel)]


class StarFanMesh:
    """720-simplex 5D vertex star with all 610 affected spatial triangles (central and
    adjacent slices) supporting 5D Regge, Pure Sine, Old Spatial-Even, and One-Slab Fan."""

    def __init__(self, skew: float = 1.0 / 6.0):
        self.B = _skew_basis_5d(skew)
        star5 = _star_simplices_around_zero(5)
        h5 = {h for s in star5 for h in combinations(s, 4)}
        f4 = {f for h in h5 if _layer_of(h[0]) == _layer_of(h[-1]) for f in combinations(h, 3)}
        self.F = sorted(f4, key=lambda h: (0 not in h, h))
        s4 = {s for f in self.F for s in _fan_of(4, f)}
        caps = {tuple(sorted(f + (u,))) for f in self.F for s in _fan_of(4, f) for u in s if u not in f}
        h5 = h5 | caps
        self.H = sorted(h5, key=lambda h: (0 not in h, h))
        planes = {h: idx for idx, h in enumerate(self.H)}
        s5 = {s for h in self.H for s in _fan_of(5, h)}

        allS: dict[int, list[tuple[int, ...]]] = {
            5: sorted(s5, key=lambda s: (0 not in s, s)),
            4: sorted(s4, key=lambda s: (0 not in s, s)),
            3: self.H,
            2: self.F,
        }
        p4_map = {s: i for i, s in enumerate(allS[4])}
        pairs4 = list(combinations(range(5), 2))
        groups_raw: dict[int, list] = defaultdict(list)
        for i, f in enumerate(self.F):
            a_simps = _fan_of(4, f)
            ring = [tuple(x for x in s if x not in f) for s in a_simps]
            v_ord = [ring[0][0]]
            p_ord = []
            while ring:
                j = next(idx_r for idx_r, t in enumerate(ring) if v_ord[-1] in t)
                t = ring.pop(j)
                p_ord.append(tuple(sorted(f + t)))
                v_ord.append(next(u for u in t if u != v_ord[-1]))
            if v_ord[-1] != v_ord[0] or (len(v_ord) - 1) not in (4, 6):
                raise RuntimeError("Unexpected spatial triangle link topology")
            groups_raw[len(p_ord)].append((i, p_ord, [planes[tuple(sorted(f + (u,)))] for u in v_ord[:-1]]))

        self.groups: dict[int, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
        for k, items in groups_raw.items():
            ii, ia, ib = [], [], []
            for f_idx, p_ord, cap_ids in items:
                fmask = set(self.F[f_idx])
                a_ids = [
                    10 * p4_map[s] + pairs4.index(tuple(a for a, z in enumerate(s) if z not in fmask))
                    for s in p_ord
                ]
                for cut in range(k):
                    for side in (0, 1):
                        ii.append(f_idx)
                        ia.append(a_ids[cut:] + a_ids[:cut])
                        ib.append([2 * h_id + side for h_id in (cap_ids[cut:] + cap_ids[:cut])])
            self.groups[k] = (
                np.array(ii, dtype=np.int64),
                np.array(ia, dtype=np.int64),
                np.array(ib, dtype=np.int64),
            )

        self.allE = sorted({e for s in s5 | s4 for e in combinations(s, 2)}, key=lambda e: (0 not in e, e))
        eidx = {e: i for i, e in enumerate(self.allE)}
        self.dd: dict[int, tuple[np.ndarray, np.ndarray]] = {}
        self.nt: dict[int, int] = {}
        self.ix: dict[int, np.ndarray] = {}
        for d in (2, 3, 4, 5):
            self.dd[d] = _dgram_operator(d)
            self.nt[d] = sum(0 in s for s in allS[d])
            self.ix[d] = np.array([[eidx[e] for e in combinations(s, 2)] for s in allS[d]], dtype=np.int64)

        self.hidx = np.full((len(allS[5]), 15), -1, dtype=np.int64)
        self.cidx = np.full_like(self.hidx, -1)
        pairs5 = list(combinations(range(6), 2))
        for i, s in enumerate(allS[5]):
            for j, (u, w) in enumerate(pairs5):
                h = tuple(z for a, z in enumerate(s) if a != u and a != w)
                if h in planes:
                    self.hidx[i, j] = planes[h]
                    if h in caps:
                        self.cidx[i, j] = 2 * planes[h] + int(_layer_of(s[-1]) > _layer_of(h[0]))

        self.N = sum(0 in e for e in self.allE)
        self.X = np.array([[list(_decode_vertex(v)) for v in e] for e in self.allE], dtype=float) @ self.B
        self.V = -2.0 * self.X[: self.N].sum(axis=1)
        # Orthonormalize flat displacement basis Q = [q_norm, Q_sp] and transverse complement P (62x57)
        q_norm = self.V[:, 0:1] / norm(self.V[:, 0:1])
        v_sp = self.V[:, 1:] - q_norm @ (q_norm.T @ self.V[:, 1:])
        q_sp, _ = np.linalg.qr(v_sp)
        self.Q = np.hstack([q_norm, q_sp])
        self.P = np.linalg.svd(self.Q, full_matrices=True)[0][:, 5:]
        self.base: dict[int, np.ndarray] = {}

    def lengths(self, shift: np.ndarray | None = None, curv: str | None = None, eps: float = 0.0) -> np.ndarray:
        """Exact straight-edge RNC squared lengths g_{mn}(x) = delta_{mn} - (1/3) C_{m a n b} x^a x^b.
        For any straight edge connecting u and v, C_{m a n b} (v-u)^m (v-u)^n x(t)^a x(t)^b
        equals C_{m a n b} u^m v^a u^n v^b (constant along t by Riemann antisymmetry)."""
        p = self.X.copy()
        if shift is not None:
            for a, e in enumerate(self.allE[: self.N]):
                p[a, e.index(0)] += shift
        dx = p[:, 1] - p[:, 0]
        s = (dx ** 2).sum(axis=1)
        if curv is not None and eps != 0.0:
            u, v = p[:, 0], p[:, 1]
            Q_acc = np.zeros(len(s), dtype=float)
            if curv == "electric":
                C_planes = {(0, 1): 1.0, (0, 2): -1.0, (1, 3): -1.0, (2, 3): 1.0}
            elif curv in ("x1", "x4"):
                # Positive-mass 5D Euclidean Schwarzschild-Tangherlini: f = 1 - mu/r^2, eps = +mu/r^4 > 0
                # K_{0r} = +3*eps, K_{0T} = -eps, K_{rT} = -eps, K_{TT'} = +eps
                r_ax = int(curv[-1])
                C_planes = {
                    (i, j): 3.0 if (i == 0 and j == r_ax) else (-1.0 if (i == 0 or r_ax in (i, j)) else 1.0)
                    for i, j in combinations(range(D5), 2)
                }
            elif curv == "pure4d":
                C_planes = {(1, 2): 1.0, (3, 4): 1.0, (1, 3): -1.0, (2, 4): -1.0}
            elif curv == "magnetic":
                # C_{0123} = +eps, C_{0231} = -eps (5D Ricci-flat, C_{ijkl} = 0 flat 4D spatial slice!)
                # Contribution to C_{manb} u^m v^a u^n v^b = sum_{a<b, c<d} 2 C_{abcd} (u_a v_b - u_b v_a)(u_c v_d - u_d v_c)
                def biv(i_a: int, j_a: int) -> np.ndarray:
                    return u[:, i_a] * v[:, j_a] - u[:, j_a] * v[:, i_a]

                Q_acc = 2.0 * (biv(0, 1) * biv(2, 3) - biv(0, 2) * biv(3, 1))
                C_planes = {}
            else:
                raise ValueError(f"Unknown curvature background: {curv}")
            for (i_a, j_a), wt in C_planes.items():
                Q_acc += wt * (u[:, i_a] * v[:, j_a] - u[:, j_a] * v[:, i_a]) ** 2
            s = s - eps * Q_acc / 3.0
        return s

    def local(self, s: np.ndarray, dim: int, start: int = 0, end: int | None = None):
        F, T = self.dd[dim]
        T_flat = T.reshape(-1, dim * dim)
        G = (s[self.ix[dim][start:end]] @ T_flat).reshape(-1, dim, dim)
        g = np.linalg.inv(G)
        if dim < 4:
            f = np.sqrt(np.linalg.det(G)) / math.factorial(dim)

            def pull(w: np.ndarray) -> np.ndarray:
                return (0.5 * w * f)[:, None] * (g.reshape(len(g), -1) @ T_flat.T)

            return f, pull
        R = F @ g
        N = R @ F.T
        ij = np.array(list(combinations(range(dim + 1), 2)), dtype=np.int64)
        i_a, j_a = ij.T
        a = N[:, i_a, i_a]
        b = N[:, j_a, j_a]
        p = np.sqrt(a * b)
        c = -N[:, i_a, j_a] / p

        def pull(w: np.ndarray) -> np.ndarray:
            z = w / np.sqrt(1.0 - c * c)
            D_mat = np.zeros_like(N)
            D_mat[:, i_a, j_a] = z / p
            for k_i, (a1, b1) in enumerate(ij):
                D_mat[:, a1, a1] += z[:, k_i] * c[:, k_i] / (2.0 * a[:, k_i])
                D_mat[:, b1, b1] += z[:, k_i] * c[:, k_i] / (2.0 * b[:, k_i])
            dg = -R.transpose(0, 2, 1) @ D_mat @ R
            return dg.reshape(len(g), -1) @ T_flat.T

        return np.arccos(c), pull

    def freeze(self, s: np.ndarray) -> None:
        self.base = {d: self.local(s, d, self.nt[d])[0] for d in (2, 3, 4, 5)}

    def act(self, s: np.ndarray, kind: str = "fan", kappa: float = 1.0):
        """Evaluate exact nonlinear action (S5, S4) and analytic gradient wrt the 62 interior edges.
        kind in ('regge', 'sine', 'old', 'fan')."""
        yy = {}
        pp = {}
        W = {}
        for d in (2, 3, 4, 5):
            v, pp[d] = self.local(s, d, 0, self.nt[d])
            yy[d] = np.concatenate((v, self.base[d]))
        A, V, alpha, theta = yy[2], yy[3], yy[4], yy[5]

        H_sum = np.zeros(len(V) + 1, dtype=s.dtype)
        np.add.at(H_sum, self.hidx, theta)
        D_def = 2.0 * math.pi - H_sum[:-1]

        if kind == "regge":
            S5 = -V @ D_def
            W[3] = -D_def
            W[5] = np.r_[V, 0.0][self.hidx[: self.nt[5]]]
        else:
            S5 = -V @ np.sin(D_def)
            W[3] = -np.sin(D_def)
            W[5] = np.r_[V * np.cos(D_def), 0.0][self.hidx[: self.nt[5]]]

        W[2] = np.zeros(A.shape, dtype=s.dtype)
        W4_flat = np.zeros(alpha.size, dtype=s.dtype)
        peak4 = 0.0
        S4 = s.dtype.type(0.0)

        if kind in ("old", "fan") and kappa != 0.0:
            K_sum = np.zeros(2 * len(V) + 1, dtype=s.dtype)
            np.add.at(K_sum, self.cidx, theta)
            bend = math.pi - K_sum[:-1]
            dK = np.zeros_like(K_sum)
            for k, (ii, ia, ib) in self.groups.items():
                th = alpha.ravel()[ia]
                be = bend[ib]
                if kind == "fan":
                    x = np.ones(len(ii), dtype=s.dtype)
                    y = np.zeros_like(x)
                    z = np.zeros_like(x)
                    states = []
                    for i_s in range(k - 1):
                        t_a = th[:, i_s]
                        b_a = be[:, i_s] if i_s > 0 else np.zeros_like(t_a)
                        c_t = np.cos(t_a)
                        s_t = np.sin(t_a)
                        c_b = np.cos(b_a)
                        s_b = np.sin(b_a)
                        u_v = c_b * y + s_b * z
                        z = -s_b * y + c_b * z
                        x, y = c_t * x + s_t * u_v, -s_t * x + c_t * u_v
                        states.append((x, y, z, c_t, s_t, c_b, s_b, u_v))
                    df = np.arccos(x) - th[:, -1]
                else:
                    df = 2.0 * math.pi - th.sum(axis=1)
                peak4 = max(peak4, float(np.max(np.abs(df))))
                val = kappa * 2.0 * (np.sin(df / 2.0) ** 2) / (2.0 * k)
                np.add.at(W[2], ii, val)
                wd = kappa * A[ii] * np.sin(df) / (2.0 * k)
                if kind == "fan":
                    X_a = -wd / np.sqrt(1.0 - x * x)
                    Y_a = np.zeros_like(X_a)
                    Z_a = np.zeros_like(X_a)
                    np.add.at(W4_flat, ia[:, -1], -wd)
                    for i_s in reversed(range(k - 1)):
                        x, y, z, c_t, s_t, c_b, s_b, u_v = states[i_s]
                        np.add.at(W4_flat, ia[:, i_s], X_a * y - Y_a * x)
                        X_a, U_a = c_t * X_a - s_t * Y_a, s_t * X_a + c_t * Y_a
                        if i_s > 0:
                            np.add.at(dK, ib[:, i_s], -U_a * z + Z_a * u_v)
                        Y_a, Z_a = c_b * U_a - s_b * Z_a, s_b * U_a + c_b * Z_a
                else:
                    np.add.at(W4_flat, ia, -wd[:, None])
            W[5] = W[5] + dK[self.cidx[: self.nt[5]]]
            S4 = A @ W[2]
        W[4] = W4_flat.reshape(alpha.shape)

        grad = np.zeros(len(s), dtype=s.dtype)
        for d in (2, 3, 4, 5):
            n_d = self.nt[d]
            if d in (2, 4) and (kind not in ("old", "fan") or kappa == 0.0):
                continue
            np.add.at(grad, self.ix[d][:n_d], pp[d](W[d][:n_d]))
        return S5, S4, grad[: self.N], peak4, float(np.max(np.abs(D_def)))

    def hv(self, s: np.ndarray, v: np.ndarray, kind: str = "fan", kappa: float = 1.0) -> np.ndarray:
        """Exact Hessian-vector product via complex-step differentiation of the analytic gradient."""
        h = s.astype(complex)
        h[: self.N] += 1e-16j * v
        return self.act(h, kind=kind, kappa=kappa)[2].imag / 1e-16

    def hessian(self, s: np.ndarray, kind: str = "fan", kappa: float = 1.0) -> tuple[np.ndarray, float]:
        G = np.array([self.hv(s, v, kind=kind, kappa=kappa) for v in np.eye(self.N)], dtype=float)
        sym_err = float(norm(G - G.T))
        return 0.5 * (G + G.T), sym_err


# =============================================================================
# GATE 1: SINGLE-SLICE NO-GO + FAN + BOUNDARY (FAN vs REGGE vs SINE)
# =============================================================================

def _verify_single_slice_nogo() -> dict:
    """Verify the 3-line algebraic polarization no-go on the 15-edge A4* spatial star:
    d(e_i + e_j) - d(e_i) - d(e_j) = -2 * 1_{ij} spans all spatial edges, forcing B = 0."""
    # Vertices of the spatial 4D star around v0=(0,0,0,0) in slice z0=0:
    # edges e = (u, v) among vertices touching the 4D spatial star around 0
    s4 = _star_simplices_around_zero(4)
    verts = sorted({v for s in s4 for v in s})
    v_id = {v: i for i, v in enumerate(verts)}
    edges_sp = sorted({(u, v) for s in s4 for u, v in combinations(s, 2)})
    n_e = len(edges_sp)
    n_v = len(verts)

    def d_vec(f: np.ndarray) -> np.ndarray:
        return np.array([(f[v_id[u]] - f[v_id[v]]) ** 2 for u, v in edges_sp], dtype=float)

    # Check exact polarization identity for every edge!
    max_pol_err = 0.0
    pol_cols = []
    for k_e, (u, v) in enumerate(edges_sp):
        ei = np.zeros(n_v)
        ej = np.zeros(n_v)
        ei[v_id[u]] = 1.0
        ej[v_id[v]] = 1.0
        lhs = d_vec(ei + ej) - d_vec(ei) - d_vec(ej)
        rhs = np.zeros(n_e)
        rhs[k_e] = -2.0
        max_pol_err = max(max_pol_err, float(norm(lhs - rhs)))
        pol_cols.append(lhs)
    rank_pol = int(np.linalg.matrix_rank(np.column_stack(pol_cols)))
    return {
        "n_spatial_star_verts": n_v,
        "n_spatial_star_edges": n_e,
        "polarization_rank": rank_pol,
        "full_edge_span": bool(rank_pol == n_e),
        "max_polarization_identity_err": max_pol_err,
    }


def _solve_stationary_star(mesh: StarFanMesh, Hpp_ref: np.ndarray, curv: str, eps: float, kind: str, kappa: float = 1.0) -> dict:
    s_cur = mesh.lengths(curv=curv, eps=eps)
    mesh.freeze(s_cur)
    iters = 0
    g_cur = np.zeros(mesh.N)
    peak4 = 0.0
    peak5 = 0.0
    for it in range(1, 71):
        iters = it
        _, _, g_cur, peak4, peak5 = mesh.act(s_cur, kind=kind, kappa=kappa)
        if float(norm(g_cur)) < 2e-13:
            break
        s_cur[: mesh.N] -= mesh.P @ np.linalg.solve(Hpp_ref, mesh.P.T @ g_cur)
    g_norm = float(norm(g_cur))
    g_q0 = float(norm(mesh.Q.T @ g_cur))
    G_h, sym_err = mesh.hessian(s_cur, kind=kind, kappa=kappa)
    H_pp = mesh.P.T @ G_h @ mesh.P
    H_qp = mesh.Q.T @ G_h @ mesh.P
    R5 = mesh.Q.T @ G_h @ mesh.Q - H_qp @ np.linalg.solve(H_pp, H_qp.T)
    R5 = 0.5 * (R5 + R5.T)
    eigs5, vecs5 = np.linalg.eigh(R5)
    full5 = sorted(eigvalsh(G_h).tolist(), key=abs)[:5]
    full_vs_schur = float(np.max(np.abs(np.sort(full5) - np.sort(eigs5))))
    norm_weights = [float(vecs5[0, j] ** 2) for j in range(5)]
    idx_n = int(np.argmax(norm_weights))
    return {
        "eps": eps,
        "iters": iters,
        "converged": bool(g_norm < 1e-12),
        "grad_norm": g_norm,
        "grad_Q0": g_q0,
        "hess_sym_err": sym_err,
        "max_abs_df4": peak4,
        "max_abs_dh5": peak5,
        "schur5_R00": float(R5[0, 0]),
        "schur5_normal_eig": float(eigs5[idx_n]),
        "schur5_normal_weight": float(norm_weights[idx_n]),
        "schur5_eigs": [float(x) for x in eigs5],
        "schur5_spatial4_eigs": [float(x) for x in eigvalsh(R5[1:, 1:])],
        "schur5_n_negative": int((eigs5 < -1e-10).sum()),
        "schur5_norm2": float(norm(R5, 2)),
        "full_vs_schur5_err": full_vs_schur,
        "R5": R5,  # stripped before JSON dump
    }


def _boundary_flat_predictor(mesh: StarFanMesh, kind: str, kappa: float = 1.0) -> dict:
    """Compute displaced-flat star boundary Hessian D(g) and Richardson c2 prediction for
    electric, x1, x4 AND the 3x3 polarized boundary matrix C2(w_a, w_b) using ONLY flat Hessians."""
    P = mesh.P
    scale = float(norm(mesh.V[:, 0]) ** 2)
    s0 = mesh.lengths()
    keys = ["electric", "x1", "x4"]
    weights = {c: mesh.lengths(curv=c, eps=1.0) - s0 for c in keys}
    # Add pairwise sums for full 3x3 polarized boundary matrix!
    pair_keys = [("electric", "x1"), ("electric", "x4"), ("x1", "x4")]
    all_w = list(weights.items()) + [(f"{a}+{b}", weights[a] + weights[b]) for a, b in pair_keys]

    def directional(s_flat: np.ndarray, w_vec: np.ndarray):
        h = 1e-7
        t = s_flat + 1j * h * w_vec
        mesh.freeze(t)
        a_s5, b_s4, grad_t, _, _ = mesh.act(t, kind=kind, kappa=kappa)
        V_3 = mesh.local(t, 3)[0]
        th_5 = mesh.local(t, 5, 0, mesh.nt[5])[0]
        dangles = np.zeros(len(V_3) + 1, dtype=float)
        np.add.at(dangles, mesh.hidx[: mesh.nt[5]], th_5.imag / h)
        # Schlafli flat-embedding Hessian for both Regge (-V delta) and Sine (-V sin delta):
        # at flat delta=0, both have identical quadratic directional derivative sum V' * alpha' !
        odd_d2 = float(V_3.imag @ dangles[:-1] / h)
        even_d2 = float(-2.0 * b_s4.real / (h * h)) if kind == "fan" else 0.0
        return odd_d2 + even_d2, grad_t.imag / h, float((a_s5 + b_s4).imag / h)

    def eval_D(g_val: float):
        s_g = mesh.lengths(EYE5[0] * g_val)
        mesh.freeze(s_g)
        _, _, g_check, _, _ = mesh.act(s_g, kind=kind, kappa=kappa)
        H_g, _ = mesh.hessian(s_g, kind=kind, kappa=kappa)
        Hpp = P.T @ H_g @ P
        min_hpp = float(np.min(np.abs(eigvalsh(Hpp))))
        out = []
        for _, wv in all_w:
            d2, f_b, lin_r = directional(s_g, wv)
            v_p = P.T @ f_b
            schur = float(d2 - v_p @ np.linalg.solve(Hpp, v_p))
            out.append([schur, lin_r])
        return np.array(out, dtype=float), float(norm(g_check)), min_hpp

    D0, g0_norm, min_hpp0 = eval_D(0.0)
    prev = None
    max_reac_shift = 0.0
    max_parity_err = 0.0
    step_rows = []
    extrap = None
    for g_val in (0.04, 0.02, 0.01, 0.005):
        pp, gp_n, mhp = eval_D(+g_val)
        mm, gm_n, _ = eval_D(-g_val)
        coeff = (pp + mm - 2.0 * D0) / (2.0 * g_val * g_val * scale)
        r_shift = float(np.max(np.abs((pp - D0)[:, 1])))
        p_err = float(np.max(np.abs(pp - mm)))
        max_reac_shift = max(max_reac_shift, r_shift)
        max_parity_err = max(max_parity_err, p_err)
        if prev is not None:
            extrap = (4.0 * coeff[:, 0] - prev) / 3.0
        prev = coeff[:, 0]
        step_rows.append(
            {
                "g": g_val,
                "min_abs_Hpp": mhp,
                "grad_norm_pos": gp_n,
                "max_reaction_shift": r_shift,
                "max_parity_err": p_err,
                "c2_diag": {keys[i]: float(coeff[i, 0]) for i in range(3)},
                "richardson_diag": ({keys[i]: float(extrap[i]) for i in range(3)} if extrap is not None else None),
            }
        )

    # Reconstruct 3x3 symmetric polarized boundary matrix C2_{ab} = (c2(wa+wb) - c2(wa) - c2(wb)) / 2
    C2_mat = np.zeros((3, 3), dtype=float)
    for i in range(3):
        C2_mat[i, i] = float(extrap[i])
    pair_map = {(0, 1): 3, (0, 2): 4, (1, 2): 5}
    for (i, j), idx_p in pair_map.items():
        val_ij = 0.5 * (float(extrap[idx_p]) - float(extrap[i]) - float(extrap[j]))
        C2_mat[i, j] = val_ij
        C2_mat[j, i] = val_ij
    c2_eigs = eigvalsh(C2_mat)

    return {
        "kind": kind,
        "kappa": kappa,
        "normal_disp_scale_sq": scale,
        "g0_grad_norm": g0_norm,
        "g0_min_abs_Hpp": min_hpp0,
        "boundary_reactions_g0": {keys[i]: float(D0[i, 1]) for i in range(3)},
        "max_reaction_shift": max_reac_shift,
        "max_parity_err": max_parity_err,
        "richardson_c2": {keys[i]: float(extrap[i]) for i in range(3)},
        "polarized_3x3_C2_matrix": C2_mat.tolist(),
        "polarized_3x3_C2_eigs": [float(x) for x in c2_eigs],
        "steps": step_rows,
    }


def run_gate1_fan_and_boundary(mesh: StarFanMesh) -> dict:
    nogo = _verify_single_slice_nogo()
    s_flat = mesh.lengths()
    mesh.freeze(s_flat)

    # Flat planar Hessian equality (Fan vs Old Spatial-Even) and Ward check
    H_fan0, sym_fan0 = mesh.hessian(s_flat, kind="fan", kappa=1.0)
    H_old0, sym_old0 = mesh.hessian(s_flat, kind="old", kappa=1.0)
    H_reg0, _ = mesh.hessian(s_flat, kind="regge", kappa=0.0)
    H_sin0, _ = mesh.hessian(s_flat, kind="sine", kappa=0.0)
    hess_planar_diff = float(norm(H_fan0 - H_old0))
    ward_flat_fan = float(norm(H_fan0 @ mesh.V))
    Hpp_fan0 = mesh.P.T @ H_fan0 @ mesh.P
    Hpp_reg0 = mesh.P.T @ H_reg0 @ mesh.P

    # Flat normal-shift test (dx0 = 0, 0.02, 0.04) + arbitrary random 5D flat non-planar embedding
    flat_shifts = {}
    for dx0 in (0.0, 0.02, 0.04):
        sx = mesh.lengths(EYE5[0] * dx0)
        flat_shifts[str(dx0)] = {}
        for kd in ("old", "fan", "regge"):
            s5_v, s4_v, g_v, p4, p5 = mesh.act(sx, kind=kd, kappa=1.0)
            flat_shifts[str(dx0)][kd] = {
                "S5": float(s5_v),
                "S4": float(s4_v),
                "grad_norm": float(norm(g_v)),
                "max_df4": p4,
                "max_dh5": p5,
            }

    # Generic random 5D displaced flat embedding (all vertices including outer boundary shifted!)
    rng = np.random.default_rng(1501)
    pts_all = sorted({v for e in mesh.allE for v in e})
    du = {v: 0.02 * rng.normal(size=D5) for v in pts_all}
    E_disp = mesh.X + np.array([[du[v] for v in e] for e in mesh.allE], dtype=float)
    s_nonplanar = ((E_disp[:, 0] - E_disp[:, 1]) ** 2).sum(axis=-1)
    mesh.freeze(s_nonplanar)
    nonplanar = {}
    for kd in ("old", "fan", "regge"):
        s5_v, s4_v, g_v, p4, p5 = mesh.act(s_nonplanar, kind=kd, kappa=1.0)
        rec = {"S5": float(s5_v), "S4": float(s4_v), "grad_norm": float(norm(g_v)), "max_df4": p4, "max_dh5": p5}
        if kd == "fan":
            vv_np = np.empty_like(mesh.V)
            for j_e, e in enumerate(mesh.allE[: mesh.N]):
                i_0 = e.index(0)
                vv_np[j_e] = 2.0 * (E_disp[j_e, i_0] - E_disp[j_e, 1 - i_0])
            H_np, _ = mesh.hessian(s_nonplanar, kind="fan", kappa=1.0)
            rec["nonplanar_HV_norm"] = float(norm(H_np @ vv_np))
        nonplanar[kd] = rec

    # Off-shell curved analytic gradient & complex-step Hessian FD cross-check
    s_off = s_nonplanar + 1e-3 * rng.normal(size=len(s_nonplanar))
    mesh.freeze(s_off)
    d_dir = rng.normal(size=mesh.N)
    d_dir /= norm(d_dir)
    _, _, g_off, _, _ = mesh.act(s_off, kind="fan", kappa=1.0)
    hv_off = mesh.hv(s_off, d_dir, kind="fan", kappa=1.0)
    fd_checks = {}
    for delta_fd in (1e-4, 1e-5):
        u_p = s_off.copy()
        u_p[: mesh.N] += delta_fd * d_dir
        a_p, b_p, gp_fd, _, _ = mesh.act(u_p, kind="fan", kappa=1.0)
        u_m = s_off.copy()
        u_m[: mesh.N] -= delta_fd * d_dir
        a_m, b_m, gm_fd, _, _ = mesh.act(u_m, kind="fan", kappa=1.0)
        fd_checks[str(delta_fd)] = {
            "grad_fd_abs_err": float(abs((a_p + b_p - a_m - b_m) / (2.0 * delta_fd) - float(d_dir @ g_off))),
            "hv_fd_abs_err": float(norm((gp_fd - gm_fd) / (2.0 * delta_fd) - hv_off)),
        }

    # Curved stationary solutions for Fan, Old, Regge, and Sine at eps = +-0.002 (+ +-0.001 for Fan)
    curved = {}
    for curv in ("electric", "x1", "x4"):
        curved[curv] = {}
        for kd, Hpp_use, eps_list in [
            ("old", Hpp_fan0, (0.002, -0.002)),
            ("fan", Hpp_fan0, (0.002, -0.002, 0.001, -0.001)),
            ("regge", Hpp_reg0, (0.002, -0.002)),
            ("sine", Hpp_reg0, (0.002, -0.002)),
        ]:
            rows_raw = [_solve_stationary_star(mesh, Hpp_use, curv, ep, kd, kappa=1.0) for ep in eps_list]
            rmap = {r["eps"]: r for r in rows_raw}
            decomps = {}
            for ep_ref in (0.002, 0.001):
                if ep_ref in rmap and (-ep_ref) in rmap:
                    Rp = rmap[+ep_ref]["R5"]
                    Rm = rmap[-ep_ref]["R5"]
                    odd = (Rp - Rm) / (2.0 * ep_ref)
                    even = (Rp + Rm) / (2.0 * ep_ref * ep_ref)
                    decomps[str(ep_ref)] = {
                        "R00_pos": float(Rp[0, 0]),
                        "R00_neg": float(Rm[0, 0]),
                        "c1_R00": float(odd[0, 0]),
                        "c2_R00": float(even[0, 0]),
                        "odd_norm2": float(norm(odd, 2)),
                    }
            rows_clean = [{k: v for k, v in r.items() if k != "R5"} for r in rows_raw]
            curved[curv][kd] = {"rows": rows_clean, "decomps": decomps}

    # Displaced-flat Boundary predictor for Fan AND Regge (and Sine)!
    bdy_fan = _boundary_flat_predictor(mesh, kind="fan", kappa=1.0)
    bdy_regge = _boundary_flat_predictor(mesh, kind="regge", kappa=0.0)
    bdy_sine = _boundary_flat_predictor(mesh, kind="sine", kappa=0.0)

    # Compare Boundary Richardson c2 against direct curved solves at eps=0.001 (Fan) and eps=0.002 (Regge/Sine)
    bdy_fan_vs_curved = {
        c: abs(bdy_fan["richardson_c2"][c] - curved[c]["fan"]["decomps"]["0.001"]["c2_R00"])
        for c in ("electric", "x1", "x4")
    }
    bdy_regge_vs_curved = {
        c: abs(bdy_regge["richardson_c2"][c] - curved[c]["regge"]["decomps"]["0.002"]["c2_R00"])
        for c in ("electric", "x1", "x4")
    }

    # Check 4x reduction of Fan odd slope when halving eps=0.002 -> 0.001 (pure O(eps^3) residual!)
    fan_odd_halving = {
        c: abs(curved[c]["fan"]["decomps"]["0.002"]["c1_R00"] / curved[c]["fan"]["decomps"]["0.001"]["c1_R00"])
        for c in ("electric", "x1", "x4")
    }

    all_conv = all(
        r["converged"]
        for c_d in curved.values()
        for kd_d in c_d.values()
        for r in kd_d["rows"]
    )
    gate1_ok = (
        nogo["full_edge_span"]
        and nogo["max_polarization_identity_err"] < 1e-14
        and hess_planar_diff < 1e-12
        and ward_flat_fan < 1e-12
        and flat_shifts["0.04"]["fan"]["S4"] < 1e-24
        and flat_shifts["0.04"]["fan"]["grad_norm"] < 1e-12
        and flat_shifts["0.04"]["old"]["S4"] > 1e-5
        and nonplanar["fan"]["S4"] < 1e-24
        and nonplanar["fan"]["grad_norm"] < 1e-12
        and nonplanar["fan"]["nonplanar_HV_norm"] < 1e-11
        and nonplanar["old"]["S4"] > 1e-4
        and fd_checks["1e-05"]["grad_fd_abs_err"] < 1e-8
        and fd_checks["1e-05"]["hv_fd_abs_err"] < 1e-8
        and all_conv
        and all(v < 5e-6 for v in bdy_fan_vs_curved.values())
        and all(v < 5e-5 for v in bdy_regge_vs_curved.values())
        and all(3.8 < ratio < 4.2 for ratio in fan_odd_halving.values())
        and all(abs(bdy_regge["richardson_c2"][c]) > 1e-3 for c in ("electric", "x1", "x4"))
    )

    return {
        "pass": bool(gate1_ok),
        "topology": {
            "n_star_5d": mesh.nt[5],
            "n_star_4d": mesh.nt[4],
            "n_faces_610": len(mesh.F),
            "n_total_edges": len(mesh.allE),
            "n_int_edges": mesh.N,
        },
        "single_slice_nogo": nogo,
        "planar_checks": {
            "hess_fan_vs_old_frobenius": hess_planar_diff,
            "ward_HV_norm": ward_flat_fan,
            "sym_err_fan": sym_fan0,
            "sym_err_old": sym_old0,
        },
        "flat_normal_shifts": flat_shifts,
        "nonplanar_random_flat_embedding": nonplanar,
        "offshell_fd_checks": fd_checks,
        "curved_stationary_solutions": curved,
        "fan_odd_slope_halving_ratios_002_over_001": fan_odd_halving,
        "boundary_predictor_fan": bdy_fan,
        "boundary_predictor_regge": bdy_regge,
        "boundary_predictor_sine": bdy_sine,
        "boundary_vs_curved_err_fan": bdy_fan_vs_curved,
        "boundary_vs_curved_err_regge": bdy_regge_vs_curved,
    }


# =============================================================================
# GATE 2: CORRUGATED FLAT-5D SLICE (LIVE PSI != 0) 62x62 BLOCH TRANSFER TEST
# =============================================================================

def _build_corrugated_bloch_terms(B: np.ndarray, A0: float) -> dict:
    """Build exact 62x62 Bloch shift-grouped Hessians for the 2-vertex corrugated flat-5D
    supercell X(z) = z@B + A0*(-1)^z1 e_0: odd (5D Sine/Regge), fan (1-slab separate-side
    cost), and avg_control (MUST-FAIL 2-slab averaged-side turn)."""
    F5, T5 = _dgram_operator(5)
    F4, T4 = _dgram_operator(4)
    F3 = np.vstack((-np.ones(3), np.eye(3)))

    def pos_c(z: tuple[int, ...]) -> np.ndarray:
        p = np.asarray(z, dtype=float) @ B
        p[0] += A0 * (1.0 if (z[1] % 2 == 0) else -1.0)
        return p

    def edge_key(u: tuple[int, ...], v: tuple[int, ...]):
        if u > v:
            u, v = v, u
        diff = tuple(v[k] - u[k] for k in range(D5))
        return 31 * (u[1] & 1) + EDGE_INDEX[diff], (u[0], u[1] >> 1, u[2], u[3], u[4])

    odd_t: dict[tuple[int, ...], np.ndarray] = defaultdict(lambda: np.zeros((62, 62), dtype=float))
    fan_t: dict[tuple[int, ...], np.ndarray] = defaultdict(lambda: np.zeros((62, 62), dtype=float))
    avg_t: dict[tuple[int, ...], np.ndarray] = defaultdict(lambda: np.zeros((62, 62), dtype=float))
    perms5 = list(permutations(range(5)))
    perms4 = list(permutations(range(4)))
    eye5_i = np.eye(5, dtype=int)
    eye4_i = np.eye(4, dtype=int)
    max_schlafli_sym = 0.0

    def local_5(verts):
        nonlocal max_schlafli_sym
        verts = sorted(verts)
        x = np.array([pos_c(v) for v in verts])
        G = (x[1:] - x[0]) @ (x[1:] - x[0]).T
        R = F5 @ np.linalg.inv(G)
        N = R @ F5.T
        dN = -R @ T5 @ R.T
        M = np.zeros((15, 15), dtype=float)
        da_map = {}
        for i, j in PAIRS_5D:
            denom = math.sqrt(N[i, i] * N[j, j])
            c = -N[i, j] / denom
            dc = -dN[:, i, j] / denom - 0.5 * c * (dN[:, i, i] / N[i, i] + dN[:, j, j] / N[j, j])
            da = -dc / math.sqrt(1.0 - c * c)
            v = [k for k in range(6) if k != i and k != j]
            y = x[v[1:]] - x[v[0]]
            g = y @ y.T
            vol = math.sqrt(np.linalg.det(g)) / 6.0
            vpos = {vk: pi for pi, vk in enumerate(v)}
            dvol = np.zeros(15, dtype=float)
            g_inv = np.linalg.inv(g)
            for p_idx, (a_i, b_i) in enumerate(PAIRS_5D):
                if a_i in vpos and b_i in vpos:
                    D3 = np.zeros((4, 4))
                    D3[vpos[a_i], vpos[b_i]] = 1.0
                    D3[vpos[b_i], vpos[a_i]] = 1.0
                    dvol[p_idx] = 0.5 * vol * float(np.sum(g_inv * (-0.5 * F3.T @ D3 @ F3)))
            M += dvol[:, None] * da[None, :]
            da_map[tuple(verts[k] for k in v)] = (math.acos(c), da)
        max_schlafli_sym = max(max_schlafli_sym, float(norm(M - M.T)))
        return M, da_map, [edge_key(verts[i], verts[j]) for i, j in PAIRS_5D]

    for b1 in (0, 1):
        for p in perms5:
            offs = np.vstack((np.zeros(5, dtype=int), np.cumsum(eye5_i[list(p)], axis=0)))
            verts = [tuple((0, b1, 0, 0, 0)[k] + int(off[k]) for k in range(5)) for off in offs]
            M, _, e_keys = local_5(verts)
            for r in range(15):
                er, cr = e_keys[r]
                for c in range(15):
                    ec, cc = e_keys[c]
                    odd_t[tuple(cc[k] - cr[k] for k in range(5))][er, ec] += M[r, c]

    unit_4d = [
        [(0, *[int(x) for x in row]) for row in np.vstack((np.zeros(4, dtype=int), np.cumsum(eye4_i[list(p)], axis=0)))]
        for p in perms4
    ]
    unit_5d = [
        [tuple(int(x) for x in row) for row in np.vstack((np.zeros(5, dtype=int), np.cumsum(eye5_i[list(p)], axis=0)))]
        for p in perms5
    ]

    canon_faces_set = set()
    for b4 in product([-1, 0, 1], repeat=4):
        for s_off in unit_4d:
            vs = tuple(sorted(tuple((0, *b4)[k] + off[k] for k in range(5)) for off in s_off))
            for f in combinations(vs, 3):
                v0 = f[0]
                sh = (0, (v0[1] >> 1) * 2, v0[2], v0[3], v0[4])
                fc = tuple(tuple(v[k] - sh[k] for k in range(5)) for v in f)
                if fc[0][1] in (0, 1) and fc[0][2] == 0 and fc[0][3] == 0 and fc[0][4] == 0:
                    canon_faces_set.add(fc)
    canon_faces = sorted(canon_faces_set)

    all_4d = set()
    for b4 in product([-2, -1, 0, 1, 2], repeat=4):
        for s_off in unit_4d:
            vs = tuple(sorted(tuple((0, *b4)[k] + off[k] for k in range(5)) for off in s_off))
            for f in combinations(vs, 3):
                if f in canon_faces_set:
                    all_4d.add(vs)
                    break

    face_to_4d = defaultdict(list)
    caps_3d = set()
    for s4 in all_4d:
        for f in combinations(s4, 3):
            if f in canon_faces_set:
                face_to_4d[f].append(s4)
                for u in s4:
                    if u not in f:
                        caps_3d.add(tuple(sorted(f + (u,))))

    cap_to_5d = defaultdict(list)
    for b0 in (-1, 0):
        for b4 in product([-2, -1, 0, 1, 2], repeat=4):
            base = (b0, *b4)
            for s_off in unit_5d:
                vs = tuple(sorted(tuple(base[k] + off[k] for k in range(5)) for off in s_off))
                for h in combinations(vs, 4):
                    if h in caps_3d:
                        cap_to_5d[(h, 1 if vs[-1][0] > h[0][0] else 0)].append(vs)

    def local_4(verts):
        verts = sorted(verts)
        x = np.array([pos_c(v) for v in verts])
        G = (x[1:] - x[0]) @ (x[1:] - x[0]).T
        R = F4 @ np.linalg.inv(G)
        N = R @ F4.T
        dN = -R @ T4 @ R.T
        da_map = {}
        for i, j in PAIRS_4D:
            denom = math.sqrt(N[i, i] * N[j, j])
            c = -N[i, j] / denom
            dc = -dN[:, i, j] / denom - 0.5 * c * (dN[:, i, i] / N[i, i] + dN[:, j, j] / N[j, j])
            da = -dc / math.sqrt(1.0 - c * c)
            da_map[tuple(verts[k] for k in range(5) if k != i and k != j)] = (math.acos(c), da)
        return da_map, [edge_key(verts[i], verts[j]) for i, j in PAIRS_4D]

    cache_4 = {s4: local_4(s4) for s4 in all_4d}
    cache_5 = {s5: local_5(s5) for s5 in {s5 for sl in cap_to_5d.values() for s5 in sl}}
    max_df_err = 0.0
    max_abs_psi = 0.0

    for f in canon_faces:
        xf = np.array([pos_c(v) for v in f])
        yf = xf[1:] - xf[0]
        Af = 0.5 * math.sqrt(np.linalg.det(yf @ yf.T))
        ring = [tuple(x for x in s if x not in f) for s in face_to_4d[f]]
        v_ord = [ring[0][0]]
        p_ord = []
        while ring:
            j = next(idx_r for idx_r, t in enumerate(ring) if v_ord[-1] in t)
            t = ring.pop(j)
            p_ord.append(tuple(sorted(f + t)))
            v_ord.append(next(u for u in t if u != v_ord[-1]))
        k = len(p_ord)
        caps_ord = [tuple(sorted(f + (u,))) for u in v_ord[:-1]]
        th_vals = [cache_4[s4][0][f][0] for s4 in p_ord]
        th_grads = [(cache_4[s4][0][f][1], cache_4[s4][1]) for s4 in p_ord]
        be_vals: list[list[float]] = [[], []]
        be_grads: list[list[dict]] = [[], []]
        for side in (0, 1):
            for h in caps_ord:
                ang_sum = 0.0
                g_dict: dict = defaultdict(float)
                for s5 in cap_to_5d[(h, side)]:
                    ang, da = cache_5[s5][1][h]
                    ang_sum += ang
                    for dv, ek in zip(da, cache_5[s5][2]):
                        g_dict[ek] -= dv
                psi_v = math.pi - ang_sum
                max_abs_psi = max(max_abs_psi, abs(psi_v))
                be_vals[side].append(psi_v)
                be_grads[side].append(g_dict)

        for cut in range(k):
            idx_c = [(cut + m) % k for m in range(k)]
            g_sides = []
            for side in (0, 1):
                x, y, z = 1.0, 0.0, 0.0
                states = []
                for i_s in range(k - 1):
                    t_a = th_vals[idx_c[i_s]]
                    b_a = be_vals[side][idx_c[i_s]] if i_s > 0 else 0.0
                    c_t, s_t = math.cos(t_a), math.sin(t_a)
                    c_b, s_b = math.cos(b_a), math.sin(b_a)
                    u_v = c_b * y + s_b * z
                    z = -s_b * y + c_b * z
                    x, y = c_t * x + s_t * u_v, -s_t * x + c_t * u_v
                    states.append((x, y, z, c_t, s_t, c_b, s_b, u_v))
                df = math.acos(max(-1.0, min(1.0, x))) - th_vals[idx_c[-1]]
                max_df_err = max(max_df_err, abs(df))
                X_a, Y_a, Z_a = -1.0 / math.sqrt(1.0 - x * x), 0.0, 0.0
                gd: dict = defaultdict(float)
                for dv, ek in zip(*th_grads[idx_c[-1]]):
                    gd[ek] -= dv
                for i_s in reversed(range(k - 1)):
                    x, y, z, c_t, s_t, c_b, s_b, u_v = states[i_s]
                    w_th = X_a * y - Y_a * x
                    for dv, ek in zip(*th_grads[idx_c[i_s]]):
                        gd[ek] += w_th * dv
                    X_a, U_a = c_t * X_a - s_t * Y_a, s_t * X_a + c_t * Y_a
                    if i_s > 0:
                        w_be = U_a * z - Z_a * u_v
                        for ek, dv in be_grads[side][idx_c[i_s]].items():
                            gd[ek] += w_be * dv
                    Y_a, Z_a = c_b * U_a - s_b * Z_a, s_b * U_a + c_b * Z_a
                g_sides.append(gd)
                wt = Af / (2.0 * k)
                items = list(gd.items())
                for (er, cr), vr in items:
                    for (ec, cc), vc in items:
                        fan_t[tuple(cc[m] - cr[m] for m in range(5))][er, ec] += wt * vr * vc
            gd_avg: dict = defaultdict(float)
            for ek, v in g_sides[0].items():
                gd_avg[ek] += 0.5 * v
            for ek, v in g_sides[1].items():
                gd_avg[ek] += 0.5 * v
            wt_a = Af / k
            items_a = list(gd_avg.items())
            for (er, cr), vr in items_a:
                for (ec, cc), vc in items_a:
                    avg_t[tuple(cc[m] - cr[m] for m in range(5))][er, ec] += wt_a * vr * vc

    return {
        "odd_t": dict(odd_t),
        "fan_t": dict(fan_t),
        "avg_t": dict(avg_t),
        "max_schlafli_sym": max_schlafli_sym,
        "max_df_err": max_df_err,
        "max_abs_psi": max_abs_psi,
        "pos_fn": pos_c,
    }


def run_gate2_corrugated_flat_bloch(mesh: StarFanMesh) -> dict:
    B = mesh.B
    B_inv = np.linalg.inv(B)
    B_sc = B.copy()
    B_sc[1] *= 2.0
    det_sc = abs(float(np.linalg.det(B_sc)))
    I_in = [31 * a + i for a in (0, 1) for i in range(31) if EDGE_TYPES[i, 0] == 0]
    J_out = [31 * a + i for a in (0, 1) for i in range(31) if EDGE_TYPES[i, 0] == 1]

    A0 = 0.05
    bloch = _build_corrugated_bloch_terms(B, A0)
    odd_t, fan_t, avg_t = bloch["odd_t"], bloch["fan_t"], bloch["avg_t"]
    pos_c = bloch["pos_fn"]

    # Cross-check exact 31x31 star diagonal block against StarFanMesh Hessian on the corrugated slice!
    X_c = np.zeros_like(mesh.X)
    for idx_e, (u_e, w_e) in enumerate(mesh.allE):
        X_c[idx_e, 0] = pos_c(_decode_vertex(u_e))
        X_c[idx_e, 1] = pos_c(_decode_vertex(w_e))
    s_c = ((X_c[:, 1] - X_c[:, 0]) ** 2).sum(axis=1)
    mesh.freeze(s_c)
    H_star_c, _ = mesh.hessian(s_c, kind="fan", kappa=1.0)
    pos_ids = [mesh.allE[: mesh.N].index((0, _encode_vertex(tuple(EDGE_TYPES[i])))) for i in range(31)]
    H_star_31 = H_star_c[np.ix_(pos_ids, pos_ids)]
    H_bloch_31 = (odd_t[(0, 0, 0, 0, 0)] + fan_t[(0, 0, 0, 0, 0)])[:31, :31]
    bloch_vs_star_err = float(norm(H_star_31 - H_bloch_31) / norm(H_star_31))

    # Measure live Fan interslice coupling on the corrugated slice
    H_fan0_mat = fan_t[(0, 0, 0, 0, 0)]
    live_fan_out_out = float(norm(H_fan0_mat[np.ix_(J_out, J_out)]))
    live_fan_in_out = float(norm(H_fan0_mat[np.ix_(I_in, J_out)]))

    # Check time-shift support |dz0| <= 1 for Fan vs |dz0| == 2 for avg_control!
    fan_z0_supp = sorted({sh[0] for sh, m in fan_t.items() if float(np.max(np.abs(m))) > 1e-12})
    avg_z0_supp = sorted({sh[0] for sh, m in avg_t.items() if float(np.max(np.abs(m))) > 1e-12})
    fan_max_z2 = max((float(norm(m)) for sh, m in fan_t.items() if abs(sh[0]) >= 2), default=0.0)
    avg_max_z2 = max((float(norm(m)) for sh, m in avg_t.items() if abs(sh[0]) >= 2), default=0.0)

    def eval_H(terms_o, terms_f, phi_vec: np.ndarray, kap: float = 1.0) -> np.ndarray:
        H = np.zeros((62, 62), dtype=complex)
        for sh, mat in terms_o.items():
            H += mat * np.exp(1j * float(np.dot(sh, phi_vec)))
        if terms_f is not None and kap != 0.0:
            for sh, mat in terms_f.items():
                H += kap * mat * np.exp(1j * float(np.dot(sh, phi_vec)))
        return H

    def build_V_gauge(phi_vec: np.ndarray) -> np.ndarray:
        V = np.zeros((62, 10), dtype=complex)
        for a in (0, 1):
            z_u = (0, a, 0, 0, 0)
            xu = pos_c(z_u)
            for i in range(31):
                z_v = tuple(z_u[m] + int(EDGE_TYPES[i, m]) for m in range(5))
                dx = pos_c(z_v) - xu
                b_v = z_v[1] & 1
                cell_v = (z_v[0], z_v[1] >> 1, z_v[2], z_v[3], z_v[4])
                row = 31 * a + i
                V[row, 5 * b_v : 5 * b_v + 5] += 2.0 * np.exp(1j * float(np.dot(cell_v, phi_vec))) * dx
                V[row, 5 * a : 5 * a + 5] -= 2.0 * dx
        return V

    # Ward check & exact 1-slab Schur Hs(p) harmonics at k = (0.05, 0.05, 0.05, 0.05)
    ks05 = np.array([0.05] * 4)
    phi08 = np.array([0.8 - 0.5 * np.sum(ks05), 2.0 * ks05[0], ks05[1], ks05[2], ks05[3]])
    H08 = eval_H(odd_t, fan_t, phi08, kap=1.0)
    V08 = build_V_gauge(phi08)
    ward_corr = float(norm(H08 @ V08) / norm(V08))
    herm_corr = float(norm(H08 - H08.conj().T))

    # In-slice Schur Hs(p) = Hss(p) - Hsa(p) Haa^-1 Has(p) harmonic test (5-point FFT)
    def eval_Hs(terms_f, p_ph: float, ks_v: np.ndarray) -> np.ndarray:
        phi_v = np.array([p_ph - 0.5 * np.sum(ks_v), 2.0 * ks_v[0], ks_v[1], ks_v[2], ks_v[3]])
        H = eval_H(odd_t, terms_f, phi_v, kap=1.0)
        Hss = H[np.ix_(I_in, I_in)]
        Hsa = H[np.ix_(I_in, J_out)]
        Haa = H[np.ix_(J_out, J_out)]
        return Hss - Hsa @ np.linalg.solve(Haa, Hsa.conj().T)

    hs_fan_5 = np.fft.fft(np.array([eval_Hs(fan_t, 2.0 * math.pi * m / 5.0, ks05) for m in range(5)]), axis=0) / 5.0
    hs_avg_5 = np.fft.fft(np.array([eval_Hs(avg_t, 2.0 * math.pi * m / 5.0, ks05) for m in range(5)]), axis=0) / 5.0
    hs_fan_z2 = float(max(norm(hs_fan_5[2]), norm(hs_fan_5[3])))
    hs_avg_z2 = float(max(norm(hs_avg_5[2]), norm(hs_avg_5[3])))
    hs_fan_sin_norm = float(norm(hs_fan_5[1] - hs_fan_5[1].conj().T))

    # Exact 512-pt Fourier transfer matrix R1 on the 20-dim physical in-slice source space
    def transfer_check(label: str, terms_f, k_val: float, n_harm: int, kap: float = 1.0) -> dict:
        ks = np.array([k_val] * 4)
        q_sp = B_inv @ np.array([-0.5 * np.sum(ks), *ks])
        scale_q = float(B[0, 0] * norm(q_sp))
        phi0 = np.array([-0.5 * np.sum(ks), 2.0 * ks[0], ks[1], ks[2], ks[3]])
        V_in = build_V_gauge(phi0)[I_in]
        U_in, s_in, _ = np.linalg.svd(V_in)
        rk_in = int((s_in > 1e-10).sum())
        P_phys = np.eye(62)[:, I_in] @ U_in[:, rk_in:]

        vals = [
            eval_H(odd_t, terms_f, np.array([2.0 * math.pi * m / n_harm - 0.5 * np.sum(ks), 2.0 * ks[0], ks[1], ks[2], ks[3]]), kap=kap)
            for m in range(n_harm)
        ]
        ah = np.fft.fft(np.array(vals), axis=0) / n_harm
        exps = np.array([0, 1, -1] if n_harm == 3 else [0, 1, 2, -2, -1])
        p512 = (np.arange(512) + 0.5) * 2.0 * math.pi / 512.0
        H512 = np.einsum("ni,ijk->njk", np.exp(1j * p512)[:, None] ** exps, ah)
        Y512 = np.linalg.pinv(H512, rcond=1e-11, hermitian=True)
        Z512 = P_phys.conj().T @ Y512 @ P_phys
        c_t = np.einsum("ti,ijk->tjk", np.exp(1j * np.arange(7)[:, None] * p512), Z512) / 512.0
        e_c0, U_c0 = np.linalg.eigh(c_t[0])
        min_c0 = float(e_c0[0])
        if min_c0 <= 0.0:
            return {"label": label, "k": k_val, "kappa": kap, "min_C0": min_c0, "positive_C0": False}
        W = U_c0 / np.sqrt(e_c0)
        R1 = W.conj().T @ c_t[1] @ W
        markov_errs = [float(norm(W.conj().T @ c_t[n] @ W - np.linalg.matrix_power(R1, n))) for n in range(2, 7)]
        ev_true = np.linalg.eigvals(R1)
        idx_top = np.argsort(np.abs(ev_true))[-5:]
        top5 = ev_true[idx_top]
        speeds = [-math.log(abs(r)) / scale_q for r in top5]
        phases = [math.atan2(r.imag, r.real) for r in top5]
        heavy_max_abs = float(np.max(np.abs(ev_true[np.argsort(np.abs(ev_true))[:-5]])))
        return {
            "label": label,
            "k": k_val,
            "kappa": kap,
            "phys_dim": int(30 - rk_in),
            "min_C0": min_c0,
            "positive_C0": True,
            "R1_nonherm_norm": float(norm(R1 - R1.conj().T)),
            "max_markov_err_n2_to_6": float(max(markov_errs)),
            "light5_speeds": [float(s) for s in speeds],
            "light5_phases": [float(ph) for ph in phases],
            "heavy15_max_abs_r": heavy_max_abs,
            "max_abs_imag_r": float(np.max(np.abs(ev_true.imag))),
        }

    tr_fan_025 = transfer_check("fan_1slab", fan_t, 0.025, n_harm=3, kap=1.0)
    tr_fan_050 = transfer_check("fan_1slab", fan_t, 0.050, n_harm=3, kap=1.0)
    tr_avg_025 = transfer_check("avg_2slab_control", avg_t, 0.025, n_harm=5, kap=1.0)
    tr_odd_025 = transfer_check("odd_only_control", None, 0.025, n_harm=3, kap=0.0)

    # Finite-momentum 15x15 Einstein-Hilbert Schur comparison on the corrugated flat-5D slice
    def ir_continuum_check(qv: np.ndarray, kap: float) -> dict:
        phi = B_sc @ qv
        H = eval_H(odd_t, fan_t, phi, kap=kap) / det_sc
        P_met = np.zeros((62, 15), dtype=complex)
        for a in (0, 1):
            z_u = (0, a, 0, 0, 0)
            xu = pos_c(z_u)
            for i in range(31):
                z_v = tuple(z_u[m] + int(EDGE_TYPES[i, m]) for m in range(5))
                dx = pos_c(z_v) - xu
                s_q = float(dx @ qv)
                fac = np.exp(1j * float(xu @ qv)) * np.sinc(s_q / (2.0 * math.pi)) * np.exp(0.5j * s_q)
                P_met[31 * a + i, :] = fac * np.einsum("i,j,bij->b", dx, dx, SYM_BASES_5D)
        V_g = build_V_gauge(phi)
        U_all, svs, _ = np.linalg.svd(np.hstack([P_met, V_g]))
        rk_pv = int((svs > 1e-10).sum())
        U_mass = U_all[:, rk_pv:]
        H_mm = U_mass.conj().T @ H @ U_mass
        Z_mp = U_mass.conj().T @ H @ P_met
        h_eff = P_met.conj().T @ H @ P_met - Z_mp.conj().T @ np.linalg.solve(H_mm, Z_mp)
        w = float(norm(qv))
        n_hat = qv / w
        trans = np.eye(D5) - np.outer(n_hat, n_hat)
        T0 = np.array(
            [[np.trace(trans @ a @ trans @ c) - np.trace(trans @ a) * np.trace(trans @ c) for a in SYM_BASES_5D] for c in SYM_BASES_5D]
        )
        H0 = h_eff * 4.0 / (w ** 2)
        ev_H0 = eigvalsh(H0)
        return {
            "q": [float(x) for x in qv],
            "kappa": kap,
            "rel_EH": float(norm(H0 - T0) / norm(T0)),
            "min_abs_Hmass": float(np.min(np.abs(eigvalsh(H_mm)))),
            "trace_eig": float(ev_H0[0]),
            "tt_eigs_min_max": [float(ev_H0[6]), float(ev_H0[-1])],
        }

    ir_checks = {
        "time_0005_fan": ir_continuum_check(np.array([0.005, 0.0, 0.0, 0.0, 0.0]), kap=1.0),
        "space_x1_001_fan": ir_continuum_check(np.array([0.0, 0.01, 0.0, 0.0, 0.0]), kap=1.0),
        "oblique_0005_fan": ir_continuum_check(np.array([0.005, 0.005, 0.01, 0.0, 0.0]), kap=1.0),
        "time_0005_odd": ir_continuum_check(np.array([0.005, 0.0, 0.0, 0.0, 0.0]), kap=0.0),
    }

    gate2_ok = (
        bloch["max_schlafli_sym"] < 1e-13
        and bloch["max_df_err"] < 1e-13
        and bloch["max_abs_psi"] > 0.2
        and bloch_vs_star_err < 1e-12
        and live_fan_out_out > 0.3
        and fan_z0_supp == [-1, 0, 1]
        and fan_max_z2 == 0.0
        and avg_max_z2 > 1e-2
        and ward_corr < 1e-12
        and herm_corr < 1e-12
        and hs_fan_z2 < 1e-9
        and hs_avg_z2 > 1e-2
        and tr_fan_025["positive_C0"]
        and tr_fan_025["max_markov_err_n2_to_6"] < 1e-10
        and all(abs(s - 1.0) < 0.015 for s in tr_fan_025["light5_speeds"])
        and tr_fan_025["heavy15_max_abs_r"] < 0.10
        and tr_avg_025["max_markov_err_n2_to_6"] > 1e-2
        and (not tr_odd_025["positive_C0"])
        and ir_checks["time_0005_fan"]["rel_EH"] < 1e-5
        and ir_checks["oblique_0005_fan"]["rel_EH"] < 1e-4
    )

    return {
        "pass": bool(gate2_ok),
        "corrugation_A0": A0,
        "max_abs_psi_rad": bloch["max_abs_psi"],
        "max_df_err": bloch["max_df_err"],
        "max_schlafli_sym": bloch["max_schlafli_sym"],
        "bloch_vs_star_31x31_rel_err": bloch_vs_star_err,
        "live_fan_interslice_norms": {"out_out": live_fan_out_out, "in_out": live_fan_in_out},
        "time_shift_support": {
            "fan_z0": fan_z0_supp,
            "avg_control_z0": avg_z0_supp,
            "fan_max_z2_norm": fan_max_z2,
            "avg_control_max_z2_norm": avg_max_z2,
        },
        "ward_err": ward_corr,
        "herm_err": herm_corr,
        "in_slice_schur_harmonics": {
            "fan_z2_harmonic_norm": hs_fan_z2,
            "avg_control_z2_harmonic_norm": hs_avg_z2,
            "fan_sin_p_odd_norm_from_even_corrugation": hs_fan_sin_norm,
        },
        "transfer_checks": {
            "fan_k0025": tr_fan_025,
            "fan_k0050": tr_fan_050,
            "avg_2slab_control_k0025": tr_avg_025,
            "odd_only_control_k0025": tr_odd_025,
        },
        "ir_continuum_EH_checks": ir_checks,
    }


# =============================================================================
# GATE 3: CURVED REFINEMENT SCALING, KAPPA SENSITIVITY, & TWIN R4=0 CONTROLS
# =============================================================================

def run_gate3_curved_scaling_and_kappa(mesh: StarFanMesh) -> dict:
    s_flat = mesh.lengths()
    mesh.freeze(s_flat)
    H_fan0, _ = mesh.hessian(s_flat, kind="fan", kappa=1.0)
    H_reg0, _ = mesh.hessian(s_flat, kind="regge", kappa=0.0)
    Hpp_fan0 = mesh.P.T @ H_fan0 @ mesh.P
    Hpp_reg0 = mesh.P.T @ H_reg0 @ mesh.P

    # 3A: Fixed-curvature refinement ladder a -> a/2 (eps = R a^2 drops 4x: 0.004 -> 0.001 -> 0.0005)
    # on Electric Weyl for Fan (kappa=1) vs Regge!
    refinement_ladder = {}
    for kd, Hpp_u in [("fan", Hpp_fan0), ("regge", Hpp_reg0)]:
        rows = []
        for ep in (0.004, 0.002, 0.001, 0.0005):
            r_p = _solve_stationary_star(mesh, Hpp_u, "electric", +ep, kd, kappa=1.0)
            r_m = _solve_stationary_star(mesh, Hpp_u, "electric", -ep, kd, kappa=1.0)
            c1 = (r_p["schur5_R00"] - r_m["schur5_R00"]) / (2.0 * ep)
            c2 = (r_p["schur5_R00"] + r_m["schur5_R00"]) / (2.0 * ep * ep)
            rows.append(
                {
                    "eps": ep,
                    "converged": bool(r_p["converged"] and r_m["converged"]),
                    "R00_pos": r_p["schur5_R00"],
                    "R00_neg": r_m["schur5_R00"],
                    "c1_R00": float(c1),
                    "c2_R00": float(c2),
                    "schur5_eigs_pos": r_p["schur5_eigs"],
                    "n_neg_schur5_pos": r_p["schur5_n_negative"],
                }
            )
        refinement_ladder[kd] = rows

    # Check exact 16x scaling of |R00| on a -> a/2 (eps = 0.004 -> 0.001) and 4x on 0.002 -> 0.001
    fan_r = {r["eps"]: r for r in refinement_ladder["fan"]}
    reg_r = {r["eps"]: r for r in refinement_ladder["regge"]}
    fan_ratio_a_half = abs(fan_r[0.004]["R00_pos"] / fan_r[0.001]["R00_pos"])
    reg_ratio_a_half = abs(reg_r[0.004]["R00_pos"] / reg_r[0.001]["R00_pos"])

    # 3B: Kappa sensitivity of Fan's Electric Weyl c2 (does negative c2 flip sign as kappa -> 0?)
    kappa_electric = []
    for kap in (0.05, 0.25, 0.5, 1.0, 2.0):
        mesh.freeze(s_flat)
        Hk, _ = mesh.hessian(s_flat, kind="fan", kappa=kap)
        Hpp_k = mesh.P.T @ Hk @ mesh.P
        rp = _solve_stationary_star(mesh, Hpp_k, "electric", +0.002, "fan", kappa=kap)
        rm = _solve_stationary_star(mesh, Hpp_k, "electric", -0.002, "fan", kappa=kap)
        kappa_electric.append(
            {
                "kappa": kap,
                "converged": bool(rp["converged"] and rm["converged"]),
                "R00_pos": rp["schur5_R00"],
                "R00_neg": rm["schur5_R00"],
                "c1_R00": float((rp["schur5_R00"] - rm["schur5_R00"]) / 0.004),
                "c2_R00": float((rp["schur5_R00"] + rm["schur5_R00"]) / (2.0 * 0.002 ** 2)),
                "n_neg_schur5_pos": rp["schur5_n_negative"],
                "schur5_eigs_pos": rp["schur5_eigs"],
            }
        )

    # 3C: Twin R^(4)_{ij}=0 curved controls (Magnetic Weyl flat-slice & Pure 4D Weyl) for Fan vs Regge
    controls_r4_zero = {}
    for curv in ("magnetic", "pure4d"):
        controls_r4_zero[curv] = {}
        for kd, Hpp_u in [("regge", Hpp_reg0), ("fan", Hpp_fan0)]:
            rp = _solve_stationary_star(mesh, Hpp_u, curv, +0.002, kd, kappa=1.0)
            rm = _solve_stationary_star(mesh, Hpp_u, curv, -0.002, kd, kappa=1.0)
            controls_r4_zero[curv][kd] = {
                "converged": bool(rp["converged"] and rm["converged"]),
                "R00_pos": rp["schur5_R00"],
                "R00_neg": rm["schur5_R00"],
                "c1_R00": float((rp["schur5_R00"] - rm["schur5_R00"]) / 0.004),
                "c2_R00": float((rp["schur5_R00"] + rm["schur5_R00"]) / (2.0 * 0.002 ** 2)),
                "schur5_eigs_pos": rp["schur5_eigs"],
            }

    all_conv = (
        all(r["converged"] for rows in refinement_ladder.values() for r in rows)
        and all(r["converged"] for r in kappa_electric)
        and all(v["converged"] for d in controls_r4_zero.values() for v in d.values())
    )
    gate3_ok = (
        all_conv
        and 15.8 < fan_ratio_a_half < 16.2
        and 15.8 < reg_ratio_a_half < 16.2
        and kappa_electric[0]["c2_R00"] > 0.0  # positive (Regge-like) at small kappa=0.05!
        and kappa_electric[3]["c2_R00"] < 0.0  # negative at kappa=1.0!
        and abs(controls_r4_zero["magnetic"]["fan"]["c1_R00"]) < 1e-7
        and abs(controls_r4_zero["pure4d"]["fan"]["c1_R00"]) < 1e-7
    )

    return {
        "pass": bool(gate3_ok),
        "refinement_ladder_electric": refinement_ladder,
        "a_to_a_half_ratio_eps004_over_001_expect_16": {"fan": fan_ratio_a_half, "regge": reg_ratio_a_half},
        "kappa_electric_c2_crossover": kappa_electric,
        "r4_zero_curved_controls": controls_r4_zero,
    }


def main() -> int:
    t0 = time.perf_counter()
    print("=== Sprint 15N: Single-Slice No-Go, Fan Stabilizer, Boundary Predictor, & Corrugated 1-Slab Transfer ===")

    mesh = StarFanMesh(skew=1.0 / 6.0)

    t1 = time.perf_counter()
    g1 = run_gate1_fan_and_boundary(mesh)
    dt1 = time.perf_counter() - t1
    bf = g1["boundary_predictor_fan"]["richardson_c2"]
    br = g1["boundary_predictor_regge"]["richardson_c2"]
    print(
        f"[Gate 1 | No-Go + Fan + Boundary (Fan vs Regge)] pass={g1['pass']} ({dt1:.2f}s) | "
        f"nogo_rank={g1['single_slice_nogo']['polarization_rank']}/{g1['single_slice_nogo']['n_spatial_star_edges']} "
        f"planar_H_diff={g1['planar_checks']['hess_fan_vs_old_frobenius']:.2e} "
        f"flat004_S4(old/fan)={g1['flat_normal_shifts']['0.04']['old']['S4']:.3e}/{g1['flat_normal_shifts']['0.04']['fan']['S4']:.2e} "
        f"nonplanar_HV={g1['nonplanar_random_flat_embedding']['fan']['nonplanar_HV_norm']:.2e}"
    )
    print(
        f"  Boundary c2 Richardson (Fan vs Regge): "
        f"elec=({bf['electric']:+.6f} vs {br['electric']:+.6f}), "
        f"x1=({bf['x1']:+.6f} vs {br['x1']:+.6f}), "
        f"x4=({bf['x4']:+.6f} vs {br['x4']:+.6f}) | "
        f"max|bdy-curved|_fan={max(g1['boundary_vs_curved_err_fan'].values()):.2e}, "
        f"C2_3x3_eigs_fan={[round(x, 5) for x in g1['boundary_predictor_fan']['polarized_3x3_C2_eigs']]}"
    )
    print("  Curved stationary normal R00 (eps=+0.002 -> c1 / c2, old vs fan vs regge):")
    for c_name in ("electric", "x1", "x4"):
        do = g1["curved_stationary_solutions"][c_name]["old"]["decomps"]["0.002"]
        df = g1["curved_stationary_solutions"][c_name]["fan"]["decomps"]["0.002"]
        dr = g1["curved_stationary_solutions"][c_name]["regge"]["decomps"]["0.002"]
        print(
            f"    {c_name:8s} | old c1={do['c1_R00']:+.3e} | "
            f"fan c1={df['c1_R00']:+.3e} (halv={g1['fan_odd_slope_halving_ratios_002_over_001'][c_name]:.2f}x) c2={df['c2_R00']:+.6f} | "
            f"regge c1={dr['c1_R00']:+.3e} c2={dr['c2_R00']:+.6f}"
        )

    t2 = time.perf_counter()
    g2 = run_gate2_corrugated_flat_bloch(mesh)
    dt2 = time.perf_counter() - t2
    tf = g2["transfer_checks"]["fan_k0025"]
    ta = g2["transfer_checks"]["avg_2slab_control_k0025"]
    print(
        f"[Gate 2 | Corrugated Flat-5D 62x62 Bloch Fan (A0={g2['corrugation_A0']})] pass={g2['pass']} ({dt2:.2f}s) | "
        f"max|psi|={g2['max_abs_psi_rad']:.4f}rad star_err={g2['bloch_vs_star_31x31_rel_err']:.2e} "
        f"live_fan_out={g2['live_fan_interslice_norms']['out_out']:.3f} "
        f"Hs_z2(fan/avg)={g2['in_slice_schur_harmonics']['fan_z2_harmonic_norm']:.2e}/{g2['in_slice_schur_harmonics']['avg_control_z2_harmonic_norm']:.2e}"
    )
    print(
        f"  Transfer k=0.025 (Fan vs Avg2Slab vs Odd): "
        f"Fan markov={tf['max_markov_err_n2_to_6']:.2e} speeds5={[round(s, 5) for s in tf['light5_speeds']]} heavy_max={tf['heavy15_max_abs_r']:.4f} | "
        f"Avg2Slab markov={ta['max_markov_err_n2_to_6']:.2e} | "
        f"Odd minC0={g2['transfer_checks']['odd_only_control_k0025']['min_C0']:+.2e} | "
        f"IR_rel_EH(time/oblique)={g2['ir_continuum_EH_checks']['time_0005_fan']['rel_EH']:.2e}/{g2['ir_continuum_EH_checks']['oblique_0005_fan']['rel_EH']:.2e}"
    )

    t3 = time.perf_counter()
    g3 = run_gate3_curved_scaling_and_kappa(mesh)
    dt3 = time.perf_counter() - t3
    print(
        f"[Gate 3 | Curved IR Refinement & Kappa Crossover] pass={g3['pass']} ({dt3:.2f}s) | "
        f"a->a/2 ratio(0.004/0.001, expect 16x): fan={g3['a_to_a_half_ratio_eps004_over_001_expect_16']['fan']:.3f}, "
        f"regge={g3['a_to_a_half_ratio_eps004_over_001_expect_16']['regge']:.3f}"
    )
    print("  Fan Electric Weyl c2 vs kappa (negative crossover!):")
    for row in g3["kappa_electric_c2_crossover"]:
        print(
            f"    kappa={row['kappa']:4.2f} | c2_R00={row['c2_R00']:+.6f} | c1_R00={row['c1_R00']:+.3e} | n_neg_schur5={row['n_neg_schur5_pos']}"
        )
    print(
        f"  R4=0 controls (eps=+-0.002): "
        f"magnetic fan c2={g3['r4_zero_curved_controls']['magnetic']['fan']['c2_R00']:+.6f} (regge {g3['r4_zero_curved_controls']['magnetic']['regge']['c2_R00']:+.6f}), "
        f"pure4d fan c2={g3['r4_zero_curved_controls']['pure4d']['fan']['c2_R00']:+.6f} (regge {g3['r4_zero_curved_controls']['pure4d']['regge']['c2_R00']:+.6f})"
    )

    # Gate 4 summary aggregates all paired MUST-FAIL controls verified above
    g4 = {
        "pass": bool(
            g1["single_slice_nogo"]["full_edge_span"]
            and g1["flat_normal_shifts"]["0.04"]["old"]["S4"] > 1e-5
            and g1["nonplanar_random_flat_embedding"]["old"]["S4"] > 1e-4
            and abs(g1["curved_stationary_solutions"]["x4"]["old"]["decomps"]["0.002"]["c1_R00"]) > 1e-2
            and g2["in_slice_schur_harmonics"]["avg_control_z2_harmonic_norm"] > 1e-2
            and g2["transfer_checks"]["avg_2slab_control_k0025"]["max_markov_err_n2_to_6"] > 1e-2
            and (not g2["transfer_checks"]["odd_only_control_k0025"]["positive_C0"])
            and g1["offshell_fd_checks"]["1e-05"]["grad_fd_abs_err"] < 1e-8
            and g1["offshell_fd_checks"]["1e-05"]["hv_fd_abs_err"] < 1e-8
        ),
        "controls_summary": {
            "single_slice_nogo_full_span": g1["single_slice_nogo"]["full_edge_span"],
            "old_spatial_even_flat004_S4": g1["flat_normal_shifts"]["0.04"]["old"]["S4"],
            "old_spatial_even_nonplanar_S4": g1["nonplanar_random_flat_embedding"]["old"]["S4"],
            "old_spatial_even_x4_c1": g1["curved_stationary_solutions"]["x4"]["old"]["decomps"]["0.002"]["c1_R00"],
            "avg_2slab_control_z2_harmonic": g2["in_slice_schur_harmonics"]["avg_control_z2_harmonic_norm"],
            "avg_2slab_control_markov_err": g2["transfer_checks"]["avg_2slab_control_k0025"]["max_markov_err_n2_to_6"],
            "odd_only_control_min_C0": g2["transfer_checks"]["odd_only_control_k0025"]["min_C0"],
            "offshell_fd_1e-5_grad_hv_err": g1["offshell_fd_checks"]["1e-05"],
        },
    }
    print(
        f"[Gate 4 | Paired MUST-FAIL Controls] pass={g4['pass']} | "
        f"old_x4_c1={g4['controls_summary']['old_spatial_even_x4_c1']:+.3e} "
        f"avg2slab_markov={g4['controls_summary']['avg_2slab_control_markov_err']:.2e} "
        f"odd_minC0={g4['controls_summary']['odd_only_control_min_C0']:+.2e}"
    )

    elapsed = time.perf_counter() - t0
    overall = bool(g1["pass"] and g2["pass"] and g3["pass"] and g4["pass"])
    payload = {
        "sprint": "S15N",
        "elapsed_seconds": elapsed,
        "overall_pass": overall,
        "gate1_fan_and_boundary": g1,
        "gate2_corrugated_flat_bloch": g2,
        "gate3_curved_scaling_and_kappa": g3,
        "gate4_paired_controls": g4,
        "scope_notes": [
            "Gate 1 independently verifies the single-slice intrinsic no-go polarization theorem (for linear annihilation B d(f)=0 or positive-semidefinite quadratic penalties), the one-slab spherical-fan compensator (Fan) cancelling flat-5D normal breaking and curved O(eps) linear lifting while preserving planar Hessian equality, and the displaced-flat Boundary predictor comparing Fan directly against 5D Regge and Pure Sine (showing Regge also has nonzero O(eps^2) displaced-flat boundary dependence; off-diagonal entries of the 3x3 polarized matrix C2_{ab} are derived by flat polarization without an independent curved mixed-preparation solve).",
            "Gate 2 tests Fan on a finitely corrugated flat-5D slice (A0=0.05, max|psi|=0.244 rad, live interslice Fan coupling ||H_fan[out,out]||~0.453; same-origin 31x31 block matches StarFanMesh to 1.27e-15): Fan preserves strictly 1-slab locality (zero e^(+-2ip) harmonics in Hs(p)), whitened-covariance 1-slab Markov factorization ||W^H C(n) W - R1^n||_F <= 2.1e-12 across tested separations n=2..6 (measured 2.021e-12 at k=0.025, 8.79e-13 at k=0.050), positive C(0), five isolated light decay modes approaching unit speed along the two sampled spatial-ray momenta k=0.025 and k=0.050 (two ray points do not establish complete polarization content or exclude extra light scalars in every direction), and close finite-momentum agreement with the 5D Einstein-Hilbert kernel (rel_EH = 7.59e-7 temporal, 4.68e-5 spatial, 5.32e-5 oblique), whereas the averaged-side 2-slab control breaks Markov factorization and Pure Sine exits early with indefinite C(0). CRITICAL LINEAR TRANSFER OBSTRUCTION: because the (-1)^z1 corrugation breaks origin-centered inversion (while preserving shifted inversion z -> e_1 - z), the measured Fan one-step transfer matrix R1 is non-Hermitian (||R1 - R1^H||_F = 0.330 at k=0.025, 0.440 at k=0.050) with complex UV eigenvalues (max|Im(r)| = 4.73e-3 and 7.39e-3); positive C(0) and Markov factorization therefore do NOT establish reflection positivity, and complex transfer eigenvalues already obstruct an ordinary positive self-adjoint one-step transfer interpretation on this tested space.",
            "Gate 3 confirms leading O(eps^2) refinement scaling at fixed lattice-unit coupling (a -> a/2 ratio = 16.000 for Fan, 15.997 for Regge on Electric Weyl; physical continuum scaling additionally depends on how kappa scales with lattice spacing since 5D Regge hinge volume scales as a^3 while Fan triangle area scales as a^2), and finds a sign change of Fan's Electric Weyl c2 across the five sampled couplings from positive (n_neg=0) at kappa in {0.05, 0.25, 0.50} to negative (n_neg=1) at kappa in {1.0, 2.0} (monotonicity/uniqueness outside the five sampled points is not proved, and a negative Euclidean reduced Hessian eigenvalue alone does not establish a Lorentzian instability).",
            "Two-mouth Newtonian 0PN free fall (E06-2) remains PARKED and outside this sprint scope.",
        ],
    }

    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(payload, indent=2) + "\n")
    print(f"=== S15N DONE overall_pass={overall} elapsed={elapsed:.2f}s -> {RESULTS_PATH.name} ===")
    return 0 if overall else 1


if __name__ == "__main__":
    sys.exit(main())
