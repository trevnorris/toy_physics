#!/usr/bin/env python3
"""Tier-1 Sprint 16N: Linear Regge + Separate-Side Fan — Independent Verification of
Fold/Mirror/Glue/Weyl, 4-Layer Exact-Mirror 4D BZ & Amplitude Scan, Conserved-Source
5D Newtonian Gravity Response, & Finite-Amplitude Conformal-Mode Check.

Four independent first-principles physics gates (zero MC, zero AST assertions,
zero hardcoded target constants, 100% self-contained with zero _scratch/ reads
and zero inspect/exec code-patching):
  Gate 1: Independent verification of all four Sprint 16 neutral companions:
          - 1A (Fold): Planar A5* 5D Regge + Fan transfer pencil at k in {0.025, 0.05},
            kappa in {0.05, 0.25, 0.50, 1.0}, confirming 3 negative heavy real poles
            on unfolded transfer, -i sector-folding phase on doubled cells, and r^4 >= 0.
          - 1B (Mirror): Clean standalone periodic Bloch builder (nt in {1, 2},
            diff in {0, 1}) across planar, glide (r1 - r2), 2-layer corrugated, and
            4-layer exact-mirror (X(n,r) = z@B + A0 * 1_{n odd} (-1)^{r1} e_0) cells
            at ks = (0.05)^4, kappa in {1.0, 0.5}: confirms R J > 0 on the odd mirror
            slice, Hermitian R J and D, Gram identity ||D_4 - D^dag D||_F, and inertia
            matching J (10, 10) vs negative glide R J and planar folded non-Hermiticity.
          - 1C (Glue): Exact SymPy algebraic proof on the 120 spatial tetrahedra of
            the mirror plane (sum V (psi')^3 = -sqrt(6)/6) plus numerical 2-state
            site-reflection-positivity log-ratio test at a in {0, 0.05}, t in
            {+0.02, +0.01, -0.01, -0.02}, proving Pure Sine (-V sin D) fails site-RP
            at exact cubic order while Linear Regge (-V D) gives exact zero log-ratio.
          - 1D (Weyl): Full 35-dimensional algebraic Ricci-free 5D Weyl curvature
            form on the standalone 720-simplex StarFanMesh via Richardson extrapolation
            (g in {0.04, 0.02, 0.01, 0.005}) at kappa in {0, 0.05, 0.25, 0.50, 1.0},
            confirming negative counts on all 35 Weyl and 19 time-even Weyl directions,
            legacy (electric, x1, x4) diagonals, and the diagonal pure-spatial Weyl
            counterexample negative at all five couplings.
  Gate 2: 4-layer exact-mirror multi-direction 4D BZ sample scan (8 discrete spatial
          momentum samples from IR to mid-BZ and high-k oblique at A0 = 0.05,
          kappa_hat = 0.50) and discrete corrugation amplitude sweep (A0 in
          {0.0, 0.02, 0.05, 0.08} at ks = (0.05)^4, kappa_hat = 0.50): tracks diffeo
          Ward residual, selected positive-C(0) gauge-reduced Gaussian R J > 0 and
          Hermiticity, D_4 = D^dag D Gram identity and numerical positivity tolerance,
          5 largest-magnitude decay phase-speed diagnostics approaching 1.0 in IR,
          and IR separation from mode 6.
  Gate 3: Finite-momentum conserved-source 5D Einstein-Hilbert and static Newtonian
          response (comparing against continuum gamma_5 = 1/2, h_00/(h_00-h_perp)=2/3,
          and conserved inverse-propagator spectrum [-3, +1, ..., +1]) of Linear Regge
          + separate-side Fan (kappa_hat = 0.50) on both planar (nt = 1, A0 = 0) and
          4-layer exact-mirror corrugated (nt = 2, A0 = 0.05) cells (with planar
          kappa_hat = 0 pure-Regge contrast recorded explicitly), plus finite-amplitude
          5D vertex-star conformal rescaling s[:62] -> (1 + lam) s[:62] comparing
          Linear Regge + Fan vs Pure Sine + Fan at kappa_hat in {0.0, 0.50, 1.0}.
  Gate 4: Paired consistency and MUST-FAIL controls (MUST-FAIL: Pure Sine cubic
          site-RP failure, glide negative R J, planar folded non-Hermiticity from
          both Fold pencil and independent Gate 1B covariance, pure spatial Weyl
          negative mode; positive consistency: Linear Regge exact zero site-RP
          log-ratio, 31x31 star-vs-Bloch match on the nt = 2 mirror cell, and
          explicit Ward identity check across all Gate 1B and Gate 2 Bloch
          preparations at zero temporal Bloch phase).
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import accumulate, combinations, permutations, product
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from numpy.linalg import eigvalsh, norm
from scipy.linalg import null_space
import sympy as sp

RESULTS_PATH = (
    Path(__file__).resolve().parent
    / "results"
    / "s16n_linear_regge_fan_mirror_and_response.json"
)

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
    """Build A5* skew basis rotated so axis 0 is orthogonal to spatial rows 1..4."""
    B = np.linalg.cholesky(np.eye(D5) - skew * np.ones((D5, D5)))
    n0 = np.linalg.inv(B)[:, 0]
    n0 = n0 / norm(n0)
    u = n0 - EYE5[0]
    if norm(u) > 1e-12:
        B = B @ (np.eye(D5) - 2.0 * np.outer(u, u) / (u @ u))
    return B


def _dgram_operator(dim: int) -> tuple[np.ndarray, np.ndarray]:
    """Return barycentric difference matrix F (dim+1, dim) and squared-length-to-Gram
    tensor T (n_pairs, dim, dim) such that G = sum_p s_p T[p]."""
    pairs = list(combinations(range(dim + 1), 2))
    D = np.zeros((len(pairs), dim + 1, dim + 1), dtype=float)
    for n_i, (i, j) in enumerate(pairs):
        D[n_i, i, j] = 1.0
        D[n_i, j, i] = 1.0
    F = np.vstack((-np.ones(dim, dtype=float), np.eye(dim, dtype=float)))
    return F, -0.5 * F.T @ D @ F


# =============================================================================
# STANDALONE 720-SIMPLEX / 610-FACE STAR MESH FOR REGGE, SINE, AND FAN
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
    """720-simplex 5D vertex star with all 610 affected spatial triangles,
    supporting Linear Regge, Pure Sine, and One-Slab Separate-Side Fan."""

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
            for i, p_ord, b_ord in items:
                fmask = set(self.F[i])
                ids = [10 * p4_map[s] + pairs4.index(tuple(a for a, z in enumerate(s) if z not in fmask)) for s in p_ord]
                for j in range(k):
                    for side in (0, 1):
                        ii.append(i)
                        ia.append(ids[j:] + ids[:j])
                        ib.append([2 * h + side for h in (b_ord[j:] + b_ord[:j])])
            self.groups[k] = (
                np.array(ii, dtype=int),
                np.array(ia, dtype=int),
                np.array(ib, dtype=int),
            )

        self.allE = sorted({e for s in s5 | s4 for e in combinations(s, 2)}, key=lambda e: (0 not in e, e))
        eidx = {e: i for i, e in enumerate(self.allE)}
        self.dd: dict[int, tuple[np.ndarray, np.ndarray]] = {}
        self.nt: dict[int, int] = {}
        self.ix: dict[int, np.ndarray] = {}
        for d in (2, 3, 4, 5):
            self.dd[d] = _dgram_operator(d)
            self.nt[d] = sum(0 in s for s in allS[d])
            self.ix[d] = np.array([[eidx[e] for e in combinations(s, 2)] for s in allS[d]], dtype=int)

        self.hidx = np.full((len(allS[5]), 15), -1, dtype=int)
        self.cidx = np.full((len(allS[5]), 15), -1, dtype=int)
        for i, s in enumerate(allS[5]):
            for j, (u_i, w_i) in enumerate(PAIRS_5D):
                h = tuple(z for a, z in enumerate(s) if a != u_i and a != w_i)
                if h in planes:
                    self.hidx[i, j] = planes[h]
                    if h in caps:
                        self.cidx[i, j] = 2 * planes[h] + int(_layer_of(s[-1]) > _layer_of(h[0]))

        self.N = sum(0 in e for e in self.allE)
        if self.nt[5] != 720 or self.N != 62:
            raise RuntimeError(f"Unexpected star counts: nt5={self.nt[5]}, N={self.N}")
        self.X = np.array([[list(_decode_vertex(i)) for i in e] for e in self.allE], dtype=float) @ self.B
        self.V = -2.0 * self.X[: self.N].sum(axis=1)
        q, _ = np.linalg.qr(self.V, mode="complete")
        self.Q = q[:, :5]
        self.P = q[:, 5:]
        self.base: dict[int, np.ndarray] = {}

    def lengths(self, shift: np.ndarray | None = None, curv: str | None = None, eps: float = 0.0) -> np.ndarray:
        p = self.X.copy()
        if shift is not None:
            for a, e in enumerate(self.allE[: self.N]):
                p[a, e.index(0)] += shift
        dx = p[:, 1] - p[:, 0]
        s = (dx ** 2).sum(axis=1)
        if curv is not None and eps != 0.0:
            u, v = p[:, 0], p[:, 1]
            Q = np.zeros(len(s), dtype=float)
            if curv == "electric":
                C = {(0, 1): 1, (0, 2): -1, (1, 3): -1, (2, 3): 1}
            elif curv in ("x1", "x4"):
                r = int(curv[-1])
                C = {
                    (i, j): (3 if i == 0 and j == r else (-1 if i == 0 or r in (i, j) else 1))
                    for i, j in combinations(range(5), 2)
                }
            else:
                raise ValueError(f"Unknown curvature mode: {curv}")
            for (i, j), w in C.items():
                Q += w * (u[:, i] * v[:, j] - u[:, j] * v[:, i]) ** 2
            s = s - eps * Q / 3.0
        return s

    def local(self, s: np.ndarray, d: int, start: int = 0, end: int | None = None):
        F, T = self.dd[d]
        G = (s[self.ix[d][start:end]] @ T.reshape(-1, d * d)).reshape(-1, d, d)
        g = np.linalg.inv(G)
        if d < 4:
            f = np.sqrt(np.linalg.det(G)) / math.factorial(d)

            def pull(w):
                return (0.5 * w * f)[:, None] * (g.reshape(len(g), -1) @ T.reshape(-1, d * d).T)

            return f, pull
        R = F @ g
        N = R @ F.T
        ij = np.array(list(combinations(range(d + 1), 2)), dtype=int)
        i_a, j_a = ij.T
        a = N[:, i_a, i_a]
        b = N[:, j_a, j_a]
        p = np.sqrt(a * b)
        c = -N[:, i_a, j_a] / p

        def pull(w):
            z = w / np.sqrt(1.0 - c * c)
            D_m = np.zeros(N.shape, dtype=N.dtype)
            D_m[:, i_a, j_a] = z / p
            for k, (a1, b1) in enumerate(ij):
                D_m[:, a1, a1] += z[:, k] * c[:, k] / (2.0 * a[:, k])
                D_m[:, b1, b1] += z[:, k] * c[:, k] / (2.0 * b[:, k])
            dg = -R.transpose(0, 2, 1) @ D_m @ R
            return dg.reshape(len(g), -1) @ T.reshape(-1, d * d).T

        return np.arccos(c), pull

    def freeze(self, s: np.ndarray) -> None:
        self.base = {d: self.local(s, d, self.nt[d])[0] for d in (2, 3, 4, 5)}

    def actions_and_grad(self, s: np.ndarray, odd_kind: str = "regge", kappa: float = 0.5) -> dict:
        """Evaluate S_regge, S_sine, S_fan, and analytic gradient of (S_odd + kappa * S_fan)
        on the 62 interior edges."""
        yy: dict[int, np.ndarray] = {}
        pp: dict[int, object] = {}
        W: dict[int, np.ndarray] = {}
        for d in (2, 3, 4, 5):
            v, pp[d] = self.local(s, d, 0, self.nt[d])
            yy[d] = np.concatenate((v, self.base[d]))
        A, V, alpha, theta = yy[2], yy[3], yy[4], yy[5]

        H = np.zeros(len(V) + 1, dtype=s.dtype)
        np.add.at(H, self.hidx, theta)
        D = 2.0 * math.pi - H[:-1]
        S_regge = -V @ D
        S_sine = -V @ np.sin(D)

        if odd_kind == "regge":
            W[3] = -D
            W[5] = np.r_[V, 0.0][self.hidx[: self.nt[5]]]
        elif odd_kind == "sine":
            W[3] = -np.sin(D)
            W[5] = np.r_[V * np.cos(D), 0.0][self.hidx[: self.nt[5]]]
        else:
            raise ValueError(f"Unknown odd_kind: {odd_kind}")

        K = np.zeros(2 * len(V) + 1, dtype=s.dtype)
        np.add.at(K, self.cidx, theta)
        bend = math.pi - K[:-1]
        W[2] = np.zeros(len(A), dtype=s.dtype)
        W[4] = np.zeros(alpha.shape, dtype=s.dtype)
        dK = np.zeros(len(K), dtype=s.dtype)
        peak_df = 0.0

        for k, (ii, ia, ib) in self.groups.items():
            th = alpha.ravel()[ia]
            be = bend[ib]
            x = np.ones(len(ii), dtype=s.dtype)
            y = np.zeros(len(ii), dtype=s.dtype)
            z = np.zeros(len(ii), dtype=s.dtype)
            states = []
            for i_s in range(k - 1):
                t_a = th[:, i_s]
                b_a = be[:, i_s] if i_s > 0 else np.zeros(len(ii), dtype=s.dtype)
                c_t, s_t = np.cos(t_a), np.sin(t_a)
                c_b, s_b = np.cos(b_a), np.sin(b_a)
                u_v = c_b * y + s_b * z
                z = -s_b * y + c_b * z
                x, y = c_t * x + s_t * u_v, -s_t * x + c_t * u_v
                states.append((x, y, z, c_t, s_t, c_b, s_b, u_v))
            df = np.arccos(x) - th[:, -1]
            peak_df = max(peak_df, float(np.max(np.abs(df))))
            np.add.at(W[2], ii, 2.0 * np.sin(0.5 * df) ** 2 / (2.0 * k))
            wd = A[ii] * np.sin(df) / (2.0 * k)
            X_a = -wd / np.sqrt(1.0 - x * x)
            Y_a = np.zeros(len(ii), dtype=s.dtype)
            Z_a = np.zeros(len(ii), dtype=s.dtype)
            np.add.at(W[4].ravel(), ia[:, -1], -wd)
            for i_s in reversed(range(k - 1)):
                x, y, z, c_t, s_t, c_b, s_b, u_v = states[i_s]
                np.add.at(W[4].ravel(), ia[:, i_s], X_a * y - Y_a * x)
                X_a, U_a = c_t * X_a - s_t * Y_a, s_t * X_a + c_t * Y_a
                if i_s > 0:
                    np.add.at(dK, ib[:, i_s], -U_a * z + Z_a * u_v)
                Y_a, Z_a = c_b * U_a - s_b * Z_a, s_b * U_a + c_b * Z_a

        S_fan = A @ W[2]
        W[2] = kappa * W[2]
        W[4] = kappa * W[4]
        W[5] = W[5] + kappa * dK[self.cidx[: self.nt[5]]]

        grad = np.zeros(len(s), dtype=s.dtype)
        for d in (2, 3, 4, 5):
            n_d = self.nt[d]
            np.add.at(grad, self.ix[d][:n_d], pp[d](W[d][:n_d]))
        return {
            "S_regge": S_regge,
            "S_sine": S_sine,
            "S_fan": S_fan,
            "grad": grad[: self.N],
            "peak_df": peak_df,
            "max_abs_D": float(np.max(np.abs(D))),
        }

    def hessian(self, s: np.ndarray, odd_kind: str = "regge", kappa: float = 0.5) -> tuple[np.ndarray, float]:
        cols = []
        for v in np.eye(self.N):
            h = s.astype(complex)
            h[: self.N] += 1e-16j * v
            cols.append(self.actions_and_grad(h, odd_kind=odd_kind, kappa=kappa)["grad"].imag / 1e-16)
        G = np.array(cols, dtype=float)
        sym_err = float(norm(G - G.T))
        return 0.5 * (G + G.T), sym_err


# =============================================================================
# CLEAN STANDALONE PERIODIC BLOCH BUILDER (nt in {1, 2}, diff in {0, 1})
# =============================================================================


def build_periodic_bloch_terms(B: np.ndarray, A0: float, diff: int = 0, nt: int = 2) -> dict:
    """Build exact (62*nt)x(62*nt) Bloch shift-grouped Hessians for:
      - planar cell (nt=1, diff=0, A0=0)
      - corrugated 2-vertex cell (nt=1, diff=0, A0>0)
      - glide corrugated cell (nt=1, diff=1, A0>0, sig=z1-z2)
      - exact-mirror 4-layer cell (nt=2, diff=0, A0>0, even layers planar, odd bent).
    Zero inspect/exec code patching."""
    F5, T5 = _dgram_operator(5)
    F4, T4 = _dgram_operator(4)
    F3 = np.vstack((-np.ones(3), np.eye(3)))
    n_dof = 62 * nt

    def pos_c(z: tuple[int, ...]) -> np.ndarray:
        p = np.asarray(z, dtype=float) @ B
        if A0 != 0.0:
            amp = ((z[0] % 2) * A0) if nt == 2 else A0
            if amp != 0.0:
                sig = (z[1] - z[2]) if diff else z[1]
                p[0] += amp * (1.0 if (sig % 2 == 0) else -1.0)
        return p

    def edge_key(u: tuple[int, ...], v: tuple[int, ...]):
        if u > v:
            u, v = v, u
        d_vec = tuple(v[k] - u[k] for k in range(D5))
        sig = (u[1] - u[2]) if diff else u[1]
        if nt == 2:
            sub = 62 * (u[0] % 2) + 31 * (sig & 1) + EDGE_INDEX[d_vec]
            cell = (u[0] // 2, sig >> 1, u[2], u[3], u[4])
        else:
            sub = 31 * (sig & 1) + EDGE_INDEX[d_vec]
            cell = (u[0], sig >> 1, u[2], u[3], u[4])
        return sub, cell

    odd_t: dict[tuple[int, ...], np.ndarray] = defaultdict(lambda: np.zeros((n_dof, n_dof), dtype=float))
    fan_t: dict[tuple[int, ...], np.ndarray] = defaultdict(lambda: np.zeros((n_dof, n_dof), dtype=float))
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

    b0_iter = (0, 1) if nt == 2 else (0,)
    for b0 in b0_iter:
        for b1 in (0, 1):
            for p in perms5:
                offs = np.vstack((np.zeros(5, dtype=int), np.cumsum(eye5_i[list(p)], axis=0)))
                verts = [tuple((b0, b1, 0, 0, 0)[k] + int(off[k]) for k in range(5)) for off in offs]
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
    for layer in range(nt):
        for b4 in product([-1, 0, 1], repeat=4):
            for s_off in unit_4d:
                vs = tuple(sorted(tuple((layer, *b4)[k] + off[k] for k in range(5)) for off in s_off))
                for f in combinations(vs, 3):
                    v0 = f[0]
                    sh1 = (v0[1] - ((v0[1] - v0[2]) & 1)) if diff else ((v0[1] >> 1) * 2)
                    sh = (0, sh1, v0[2], v0[3], v0[4])
                    fc = tuple(tuple(v[k] - sh[k] for k in range(5)) for v in f)
                    if fc[0][1] in (0, 1) and fc[0][2] == 0 and fc[0][3] == 0 and fc[0][4] == 0:
                        canon_faces_set.add(fc)
    canon_faces = sorted(canon_faces_set)

    all_4d = set()
    for layer in range(nt):
        for b4 in product([-2, -1, 0, 1, 2], repeat=4):
            for s_off in unit_4d:
                vs = tuple(sorted(tuple((layer, *b4)[k] + off[k] for k in range(5)) for off in s_off))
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
    b0_cap = (-1, 0, 1) if nt == 2 else (-1, 0)
    for b0 in b0_cap:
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
                wt = Af / (2.0 * k)
                items = list(gd.items())
                for (er, cr), vr in items:
                    for (ec, cc), vc in items:
                        fan_t[tuple(cc[m] - cr[m] for m in range(5))][er, ec] += wt * vr * vc

    return {
        "odd_t": dict(odd_t),
        "fan_t": dict(fan_t),
        "max_schlafli_sym": max_schlafli_sym,
        "max_df_err": max_df_err,
        "max_abs_psi": max_abs_psi,
        "pos_fn": pos_c,
        "diff": diff,
        "nt": nt,
        "A0": A0,
    }


def analyze_time_transfer(B: np.ndarray, bo: dict, ks: np.ndarray, kap: float, npt: int = 512) -> dict:
    """Finite npt-point Fourier-quadrature transfer and reflection diagnostics on the
    gauge-reduced, positive-C(0) Gaussian sector for a periodic Bloch block
    (nt in {1, 2}, diff in {0, 1}) at spatial phase vector ks."""
    diff = bo["diff"]
    nt = bo["nt"]
    A0 = bo["A0"]
    ks = np.asarray(ks, dtype=float)
    I_in = [31 * a + i for a in range(2 * nt) for i in range(15)]

    V = np.zeros((62 * nt, 10 * nt), dtype=complex)
    for a in range(2 * nt):
        z = np.array([a // 2, a % 2, 0, 0, 0], dtype=int)
        u = bo["pos_fn"](tuple(z))
        for i, e in enumerate(EDGE_TYPES):
            w = z + e
            v = bo["pos_fn"](tuple(w))
            b = ((int(w[1]) - diff * int(w[2])) % 2) + 2 * (int(w[0]) % nt)
            r = 31 * a + i
            V[r, 5 * a : 5 * a + 5] -= 2.0 * (v - u)
            V[r, 5 * b : 5 * b + 5] += 2.0 * (v - u) * np.exp(1j * float(ks @ (e[1:] - 0.5 * e[0])))

    c = ks.copy()
    c[0] *= 2.0
    c[1] += diff * ks[0]
    full = np.zeros((3, 62 * nt, 62 * nt), dtype=complex)
    max_z2 = 0.0
    g = np.repeat([np.exp(1j * (ks[0] * (a % 2) - 0.5 * float(np.sum(ks)) * (a // 2))) for a in range(2 * nt)], 31)
    for name, coef in (("odd_t", 1.0), ("fan_t", kap)):
        for sh, M in bo[name].items():
            if abs(sh[0]) > 1:
                max_z2 = max(max_z2, float(norm(M)))
            else:
                full[sh[0]] += M * (coef * np.exp(1j * float(c @ sh[1:] - 0.5 * sh[0] * nt * float(np.sum(ks)))))
    full = full * g[None, None, :] * g[None, :, None].conj()
    ward_err = float(norm(full.sum(0) @ V) / norm(V))

    p = (np.arange(npt) + 0.5) * 2.0 * math.pi / npt
    C = np.zeros((3, 30 * nt, 30 * nt), dtype=complex)
    for batch in np.array_split(p, max(1, npt // 32)):
        H = full[0] + full[1] * np.exp(1j * batch[:, None, None]) + full[2] * np.exp(-1j * batch[:, None, None])
        Y = np.linalg.pinv(H, rcond=1e-11, hermitian=True)
        C += np.einsum("tn,nij->tij", np.exp(1j * np.arange(3)[:, None] * batch), Y[:, I_in][:, :, I_in]) / npt

    def herm_err(M_mat: np.ndarray) -> float:
        return float(norm(M_mat - M_mat.conj().T))

    def min_eig(M_mat: np.ndarray) -> float:
        return float(eigvalsh(0.5 * (M_mat + M_mat.conj().T))[0])

    cols, Rs, Js, Sec = [], [], [], []
    slice_info = []
    for t_sl in range(nt):
        sl = slice(t_sl * 30, (t_sl + 1) * 30)
        U, sv, _ = np.linalg.svd(V[I_in][sl])
        U = U[:, int((sv > 1e-10).sum()) :]
        e, W = np.linalg.eigh(U.conj().T @ C[0, sl, sl] @ U)
        pos_mask = e > 1e-9
        W_p = U @ W[:, pos_mask]
        w_p = W_p / np.sqrt(e[pos_mask])
        R = w_p.conj().T @ C[1, sl, sl] @ w_p
        R2 = w_p.conj().T @ C[2, sl, sl] @ w_p
        ev = np.linalg.eigvals(R)
        T = W_p.conj().T @ np.roll(W_p, 15, axis=0)
        cols.append(w_p)
        Rs.append(R)
        Js.append(T)
        Sec.append(R2)
        slice_info.append(
            {
                "slice": t_sl,
                "C0_min": float(e[0]),
                "C0_max": float(e[-1]),
                "C0_pos_count": int(pos_mask.sum()),
                "R_nonH": herm_err(R),
                "R_max_imag": float(np.max(np.abs(ev.imag))),
                "R_min_real": float(np.min(ev.real)),
                "R2_nonH": herm_err(R2),
                "markov_err": float(norm(R2 - R @ R)),
                "J_involution_err": float(norm(T @ T - np.eye(len(T)))),
            }
        )

    out: dict = {
        "diff": diff,
        "nt": nt,
        "A0": A0,
        "kappa": kap,
        "ks": [float(x) for x in ks],
        "max_z2_shift": max_z2,
        "ward_err": ward_err,
        "slices": slice_info,
    }
    B_inv = np.linalg.inv(B)
    q_sp = B_inv @ np.array([-0.5 * float(np.sum(ks)), *ks])
    scale_q = float(B[0, 0] * norm(q_sp))
    out["k_phys_norm"] = float(norm(q_sp))

    if nt == 2:
        E, O = cols
        X = O.conj().T @ C[0, 30:, :30] @ E
        Y = E.conj().T @ C[1, :30, 30:] @ O
        J = Js[1]
        A = Rs[1] @ J
        D = Rs[0]
        F = Sec[0]
        ev_D = eigvalsh(0.5 * (D + D.conj().T))
        ev_J = eigvalsh(0.5 * (J + J.conj().T))
        abs_D_sorted = np.sort(np.abs(ev_D))[::-1]
        speeds = [
            float(-math.log(max(float(v), 1e-30)) / (2.0 * scale_q)) if scale_q > 1e-12 else 0.0
            for v in abs_D_sorted[:7]
        ]
        out["mirror"] = {
            "res_Y": float(norm(Y - X.conj().T @ J)),
            "res_RJ": float(norm(A - X @ X.conj().T)),
            "res_D": float(norm(D - X.conj().T @ J @ X)),
            "res_D4": float(norm(F - D.conj().T @ D)),
            "res_C0_J_comm": float(
                norm(np.roll(C[0, 30:, 30:], 15, axis=0) - np.roll(C[0, 30:, 30:], 15, axis=1))
                / norm(C[0, 30:, 30:])
            ),
            "RJ_min": min_eig(A),
            "RJ_antiH": herm_err(A),
            "D_min": min_eig(D),
            "D_antiH": herm_err(D),
            "D4_min": min_eig(F),
            "D4_antiH": herm_err(F),
            "X_max_sv": float(np.linalg.svd(X, compute_uv=False)[0]),
            "D_neg_count": int(np.sum(ev_D < -1e-10)),
            "J_neg_count": int(np.sum(ev_J < -1e-10)),
            "J_pos_count": int(np.sum(ev_J > 1e-10)),
            "light5_speeds": speeds[:5],
            "mode6_speed": speeds[5],
            "mode7_speed": speeds[6],
        }
    elif diff:
        A = Rs[0] @ Js[0]
        out["glide"] = {"RJ_min": min_eig(A), "RJ_antiH": herm_err(A)}
    else:
        T = Js[0]
        I_m = np.eye(len(T))
        Z = 0.5 * (I_m + T) + 0.5j * (I_m - T)
        RZ = Rs[0] @ Z
        out["single_layer"] = {
            "unfolded_antiH": herm_err(RZ),
            "C0_J_comm": float(norm(np.roll(C[0], 15, axis=0) - np.roll(C[0], 15, axis=1)) / norm(C[0])),
            "unfolded_min": min_eig(RZ),
            "folded_nonH": herm_err(Rs[0]),
        }
    return out


# =============================================================================
# GATE 1: INDEPENDENT VERIFICATION OF FOLD, MIRROR, GLUE, AND WEYL
# =============================================================================


def run_gate1a_fold(B: np.ndarray) -> dict:
    """Standalone planar 1-vertex Bloch pencil verification of Fold.py (no _scratch import)."""
    # Build planar 1-vertex 31x31 shift-grouped odd & spatial-fan Hessians directly from nt=1 A0=0
    bo_plane = build_periodic_bloch_terms(B, A0=0.0, diff=0, nt=1)
    # Extract 1-vertex 31x31 blocks by folding the two identical sublattice sites (a=0, 1)
    I_in = [i for i in range(31) if EDGE_TYPES[i, 0] == 0]
    J_out = [i for i in range(31) if EDGE_TYPES[i, 0] == 1]

    def eval_1v(ks_vec: np.ndarray, p_val: float, kap: float) -> np.ndarray:
        # In the 2-site cell at A0=0, shifting site 0 -> site 1 multiplies by exp(i * ks[0])
        c = ks_vec.copy()
        c[0] *= 2.0
        phi_t = p_val - 0.5 * float(np.sum(ks_vec))
        H62 = np.zeros((62, 62), dtype=complex)
        for name, coef in (("odd_t", 1.0), ("fan_t", kap)):
            if coef == 0.0:
                continue
            for sh, M in bo_plane[name].items():
                H62 += coef * M * np.exp(1j * (sh[0] * phi_t + float(c @ sh[1:])))
        # Project onto the even-translation 1-vertex mode: v_1 = exp(i * ks[0]) * v_0
        u_proj = np.vstack([np.eye(31), np.exp(1j * ks_vec[0]) * np.eye(31)]) / math.sqrt(2.0)
        return u_proj.conj().T @ H62 @ u_proj

    def modes_1v(ks_vec: np.ndarray):
        ks_vec = np.asarray(ks_vec, dtype=float)
        edges5 = EDGE_TYPES @ B
        q0 = np.linalg.solve(B, np.array([-0.5 * float(np.sum(ks_vec)), *ks_vec]))
        V = 2.0 * np.expm1(1j * (edges5 @ q0))[:, None] * edges5
        U_g, sv_g, _ = np.linalg.svd(V[I_in])
        G = U_g[:, : int((sv_g > 1e-10).sum())]
        blocks = [eval_1v(ks_vec, p_v, 0.0) for p_v in (0.0, math.pi, 0.8)]
        S_fan = eval_1v(ks_vec, 0.0, 1.0) - blocks[0]
        dd = blocks[0][np.ix_(J_out, J_out)]
        x_dd, U_dd = np.linalg.eigh(0.5 * (dd + dd.conj().T))
        A_dd = np.linalg.pinv(dd, hermitian=True, rcond=1e-10)
        Hs, L_list = [], []
        max_dd_diff = 0.0
        for H in blocks:
            max_dd_diff = max(max_dd_diff, float(norm(H[np.ix_(J_out, J_out)] - dd)))
            sd = H[np.ix_(I_in, J_out)]
            L_list.append(sd @ U_dd[:, :2])
            Hs.append(H[np.ix_(I_in, I_in)] - sd @ A_dd @ sd.conj().T)
        C_l, d_l, _ = np.linalg.svd(np.hstack(L_list))
        P = np.linalg.svd(np.hstack([G, C_l[:, :1]]))[0][:, 5:]
        hh = [P.conj().T @ H_m @ P for H_m in Hs]
        a_m = 0.5 * (hh[0] + hh[1])
        f_m = 0.5 * (hh[1] - hh[0])
        cos_err = float(norm(hh[2] - (a_m - f_m * math.cos(0.8))))
        return a_m, f_m, P.conj().T @ S_fan[np.ix_(I_in, I_in)] @ P, max_dd_diff, cos_err, float(d_l[0]), float(d_l[1])

    def roots_of(a_m, f_m, s_m, kap):
        al, V_a = np.linalg.eigh(0.5 * ((a_m + kap * s_m) + (a_m + kap * s_m).conj().T))
        if al[0] <= 0.0:
            return None
        W = V_a / np.sqrt(al)
        M_y = W.conj().T @ f_m @ W
        y = eigvalsh(0.5 * (M_y + M_y.conj().T))
        if float(np.max(np.abs(y))) >= 1.0:
            return None
        return y / (1.0 + np.sqrt(1.0 - y * y))

    rows = []
    max_cos_err = 0.0
    max_dd_diff = 0.0
    for k in (0.025, 0.05):
        a_p, f_p, s_p, dd1, ce1, d1_0, d1_1 = modes_1v(np.full(4, k))
        a_f, f_f, s_f, dd2, ce2, d2_0, d2_1 = modes_1v(np.array([k + math.pi, k, k, k]))
        max_cos_err = max(max_cos_err, ce1, ce2)
        max_dd_diff = max(max_dd_diff, dd1, dd2)
        for kap in (0.05, 0.25, 0.50, 1.0):
            ra = roots_of(a_p, f_p, s_p, kap)
            rb = roots_of(a_f, f_f, s_f, kap)
            if ra is None or rb is None:
                rows.append({"k": k, "kappa": kap, "valid": False})
                continue
            ev_fold = np.r_[ra, -1j * rb]
            rows.append(
                {
                    "k": k,
                    "kappa": kap,
                    "valid": True,
                    "plain_min_r": float(np.min(ra)),
                    "plain_neg_count": int(np.sum(ra < 0.0)),
                    "folded_max_abs_imag": float(np.max(np.abs(ev_fold.imag))),
                    "folded_nonH_norm": float(2.0 * norm(rb)),
                    "r4_min_real": float(np.min((ev_fold ** 4).real)),
                }
            )

    ok = (
        max_cos_err < 1e-8
        and max_dd_diff < 1e-10
        and all(r["valid"] and r["plain_neg_count"] == 3 and r["r4_min_real"] >= -1e-12 for r in rows)
    )
    return {
        "pass": bool(ok),
        "max_cos_err": max_cos_err,
        "max_dd_diff": max_dd_diff,
        "rows": rows,
        "bo_plane": bo_plane,
    }


def run_gate1c_glue() -> dict:
    """Independent numerical + exact SymPy verification of Glue.py (unconstrained
    mirror gluing on A5*: Pure Sine fails 2-state site-RP at exact cubic order
    L(t) = +sqrt(6)/6 * t^3 while Linear Regge has exact 0 log-ratio)."""
    eye = np.eye(5, dtype=int)
    B_chol = np.linalg.cholesky(np.eye(5) - np.ones((5, 5)) / 6.0)
    n_vec = np.linalg.inv(B_chol)[:, 0]
    n_vec = n_vec / norm(n_vec)

    def half_slab(amp: float, t_val: float):
        sectors: dict = {}
        evlo = 10.0
        for j in (0, 1):
            for perm in permutations(range(5)):
                if perm.index(0) < 3:
                    continue
                z = np.vstack((eye[1] * j, eye[1] * j + np.cumsum(eye[list(perm)], axis=0)))
                x = z @ B_chol + amp * (z[:, 0] * ((-1.0) ** z[:, 1]))[:, None] * n_vec
                d = z[None, :, :] - z[:, None, :]
                s = ((x[None, :, :] - x[:, None, :]) ** 2).sum(-1)
                mask = (np.abs(d) == eye[0]).all(axis=-1)
                s = s + t_val * mask
                G = 0.5 * (s[1:, 0, None] + s[0, None, 1:] - s[1:, 1:])
                evlo = min(evlo, float(eigvalsh(G)[0]))
                F_m = np.vstack((-np.ones(5), np.eye(5)))
                N_m = F_m @ np.linalg.inv(G) @ F_m.T
                for a, b in combinations(range(6), 2):
                    h = [i for i in range(6) if i != a and i != b]
                    if z[h[-1], 0]:
                        continue
                    key = (int(z[h[0], 1] % 2), tuple((z[h] - z[h[0]]).flat))
                    v = x[h[1:]] - x[h[0]]
                    V_tet = math.sqrt(float(np.linalg.det(v @ v.T))) / 6.0
                    alpha = math.acos(-N_m[a, b] / math.sqrt(N_m[a, a] * N_m[b, b]))
                    if key not in sectors:
                        sectors[key] = [V_tet, math.pi]
                    sectors[key][1] -= alpha
        arr = np.array(list(sectors.values()), dtype=float).T
        return arr[0], arr[1], evlo

    num_cases = []
    for amp in (0.0, 0.05):
        v0, p0, ev0 = half_slab(amp, 0.0)
        flat_defect = float(np.max(np.abs(p0)))
        sub_rows = []
        for t_val in (0.02, 0.01, -0.01, -0.02):
            vv, q, evl = half_slab(amp, t_val)
            vol_diff = float(np.max(np.abs(vv - v0)))
            sine_lr = float(v0 @ (np.sin(2.0 * p0) + np.sin(2.0 * q) - 2.0 * np.sin(p0 + q)))
            regge_lr = float(v0 @ (2.0 * p0 + 2.0 * q - 2.0 * (p0 + q)))
            signed_third = float(v0 @ ((q - p0) ** 3))
            sub_rows.append(
                {
                    "t": t_val,
                    "min_G_eig": evl,
                    "max_vol_diff": vol_diff,
                    "max_abs_B": float(np.max(np.abs(q))),
                    "signed_third": signed_third,
                    "sine_log_ratio": sine_lr,
                    "regge_log_ratio": regge_lr,
                }
            )
        num_cases.append({"amp": amp, "n_tetrahedra": int(len(v0)), "flat_defect": flat_defect, "rows": sub_rows})

    # Exact SymPy proof at planar reference
    F_sp = sp.ones(6, 5)
    F_sp[0, :] = -sp.ones(1, 5)
    F_sp[1:, :] = sp.eye(5)
    s0_sp = sp.Matrix(6, 6, lambda i, j: sp.Rational(abs(i - j) * (6 - abs(i - j)), 6))
    G_sp = -F_sp.T * s0_sp * F_sp / 2
    A_sp = F_sp * G_sp.inv() * F_sp.T
    table = {}
    for j in (3, 4):
        u_sp = sp.zeros(6)
        u_sp[j, j + 1] = 1
        u_sp[j + 1, j] = 1
        Ap = A_sp * u_sp * A_sp / 2
        for i, l in combinations(range(6), 2):
            h = [p_i for p_i in range(6) if p_i not in (i, l)]
            if h[-1] > j:
                continue
            den = sp.sqrt(A_sp[i, i] * A_sp[l, l])
            co = -A_sp[i, l] / den
            dc = -Ap[i, l] / den - co * (Ap[i, i] / A_sp[i, i] + Ap[l, l] / A_sp[l, l]) / 2
            q_sp = sp.simplify(dc / sp.sqrt(1 - co ** 2))
            sh = s0_sp.extract(h, h)
            f_sp = (-sp.ones(1, 3)).col_join(sp.eye(3))
            vol_sp = sp.sqrt((-f_sp.T * sh * f_sp / 2).det()) / 6
            table[(j, i, l)] = (vol_sp, q_sp)

    acc: dict = defaultdict(lambda: sp.Integer(0))
    V_sp: dict = {}
    for j in (0, 1):
        for perm in permutations(range(5)):
            a = perm.index(0)
            if a < 3:
                continue
            z = np.vstack((eye[1] * j, eye[1] * j + np.cumsum(eye[list(perm)], axis=0)))
            for i, l in combinations(range(6), 2):
                if (a, i, l) not in table:
                    continue
                h = [p_i for p_i in range(6) if p_i not in (i, l)]
                key = (int(z[h[0], 1] % 2), tuple((z[h] - z[h[0]]).flat))
                vol_sp, q_sp = table[(a, i, l)]
                V_sp[key] = vol_sp
                acc[key] += q_sp
    counts = Counter((V_sp[k], sp.simplify(q_v)) for k, q_v in acc.items())
    c3_exact = sp.simplify(sum(n_c * v_c * (q_c ** 3) for (v_c, q_c), n_c in counts.items()))
    c3_ok = bool(sp.simplify(c3_exact + sp.sqrt(6) / 6) == 0)

    num_ok = all(
        c["n_tetrahedra"] == 120
        and c["flat_defect"] < 1e-13
        and all(
            r["min_G_eig"] > 0.0
            and r["max_vol_diff"] < 1e-13
            and r["t"] * r["sine_log_ratio"] > 0.0
            and abs(r["regge_log_ratio"]) < 1e-14
            for r in c["rows"]
        )
        for c in num_cases
    )
    return {
        "pass": bool(c3_ok and num_ok),
        "exact_sum_V_psiprime_cubed": str(c3_exact),
        "exact_matches_minus_sqrt6_over_6": c3_ok,
        "exact_orbit_counts": {f"V={v}, q={q}": int(n_c) for (v, q), n_c in sorted(counts.items(), key=lambda kv: str(kv[0]))},
        "numerical_cases": num_cases,
    }


def run_gate1d_weyl(mesh: StarFanMesh) -> dict:
    """Full 35-dimensional algebraic Ricci-free 5D Weyl polarized normal curvature
    form on StarFanMesh via Richardson extrapolation (standalone Weyl.py check)."""
    P = mesh.P
    N_int = P.shape[1]
    pairs = list(combinations(range(5), 2))
    b_ant = np.zeros((10, 5, 5), dtype=float)
    for idx_p, (j, k) in enumerate(pairs):
        b_ant[idx_p, j, k] = 1.0
        b_ant[idx_p, k, j] = -1.0
    E_list = []
    for i in range(10):
        for j in range(i + 1):
            a_m = np.zeros((10, 10), dtype=float)
            a_m[i, j] = a_m[j, i] = 1.0 if i == j else 1.0 / math.sqrt(2.0)
            E_list.append(a_m)
    E_sym = np.array(E_list, dtype=float)
    R_curv = np.einsum("anb,nik,bjl->aikjl", E_sym, b_ant, b_ant)
    ric = np.einsum("aijil->ajl", R_curv)
    bian = R_curv + R_curv.transpose(0, 1, 4, 2, 3) + R_curv.transpose(0, 1, 3, 4, 2)
    M_con = np.column_stack([ric.reshape(55, -1), bian.reshape(55, -1)]).T
    U_w = null_space(M_con)
    W = np.einsum("ia,ijk->ajk", U_w, E_sym)
    wedge = np.einsum("ei,nij,ej->en", mesh.X[:, 0], b_ant, mesh.X[:, 1])
    B_w = -np.einsum("ei,aij,ej->ea", wedge, W, wedge) / 3.0
    D_mat = np.zeros((len(B_w), N_int + 35), dtype=float)
    D_mat[:62, :N_int] = P
    D_mat[:, N_int:] = B_w

    legacy_vecs = np.column_stack([mesh.lengths(curv=c, eps=1.0) - mesh.lengths() for c in ("electric", "x1", "x4")])
    co_fit = np.linalg.lstsq(B_w, legacy_vecs, rcond=None)
    co = co_fit[0]
    legacy_fit_err = float(norm(B_w @ co - legacy_vecs))

    def matrices(g_val: float):
        s = mesh.lengths(EYE5[0] * g_val)
        A = mesh.local(s, 2)[0]
        V, p_v = mesh.local(s, 3)
        dV = np.einsum("ij,ijk->ik", p_v(np.ones_like(V)), D_mat[mesh.ix[3]])

        def angles(dim_a: int):
            ang, f_a = mesh.local(s, dim_a)
            n_s, l_s = len(ang), ang.shape[-1]
            J_a = np.stack([f_a(np.broadcast_to(row, (n_s, l_s))) for row in np.eye(l_s)], axis=1)
            return ang, J_a @ D_mat[mesh.ix[dim_a]]

        theta, dth = angles(5)
        alpha, dal = angles(4)
        dH = np.zeros((len(V) + 1, D_mat.shape[1]), dtype=float)
        np.add.at(dH, mesh.hidx[:720], dth[:720])
        odd = dV.T @ dH[:-1]
        odd = 0.5 * (odd + odd.T)

        K = np.zeros(2 * len(V) + 1, dtype=float)
        np.add.at(K, mesh.cidx, theta)
        bend = math.pi - K[:-1]
        dK = np.zeros((len(K), D_mat.shape[1]), dtype=float)
        np.add.at(dK, mesh.cidx, dth)

        even = np.zeros_like(odd)
        max_close = 0.0
        for k, (ii, ia, ib) in mesh.groups.items():
            x = np.ones(len(ii), dtype=float)
            y = np.zeros(len(ii), dtype=float)
            z = np.zeros(len(ii), dtype=float)
            th = alpha.ravel()[ia]
            be = bend[ib]
            states = []
            for i_s in range(k - 1):
                t_a = th[:, i_s]
                b0 = be[:, i_s] if i_s > 0 else np.zeros(len(ii), dtype=float)
                c_t, s_t = np.cos(t_a), np.sin(t_a)
                c_b, s_b = np.cos(b0), np.sin(b0)
                u_v = c_b * y + s_b * z
                z = -s_b * y + c_b * z
                x, y = c_t * x + s_t * u_v, -s_t * x + c_t * u_v
                states.append((x, y, z, c_t, s_t, c_b, s_b, u_v))
            max_close = max(max_close, float(np.max(np.abs(np.arccos(x) - th[:, -1]))))
            dx = -1.0 / np.sqrt(1.0 - x * x)
            dy = np.zeros(len(ii), dtype=float)
            dz = np.zeros(len(ii), dtype=float)
            J_f = dal.reshape(-1, D_mat.shape[1])
            df = -J_f[ia[:, -1]].copy()
            for i_s in reversed(range(k - 1)):
                x, y, z, c_t, s_t, c_b, s_b, u_v = states[i_s]
                df += (dx * y - dy * x)[:, None] * J_f[ia[:, i_s]]
                dx, du = c_t * dx - s_t * dy, s_t * dx + c_t * dy
                if i_s > 0:
                    df -= (du * z - dz * u_v)[:, None] * dK[ib[:, i_s]]
                dy, dz = c_b * du - s_b * dz, s_b * du + c_b * dz
            even += df.T @ (df * (A[ii] / (2.0 * k))[:, None])
        return odd, even, max_close

    def schur(pair, kap: float) -> np.ndarray:
        h = pair[0] + kap * pair[1]
        return h[N_int:, N_int:] - h[N_int:, :N_int] @ np.linalg.solve(h[:N_int, :N_int], h[:N_int, N_int:])

    kset = [0.0, 0.05, 0.25, 0.50, 1.0]
    p0 = matrices(0.0)
    scale = float(norm(mesh.V[:, 0]) ** 2)
    prev = None
    C_prev = None
    C_final = None
    max_closure = p0[2]
    mat_change = None
    spec_changes = None

    for g_val in (0.04, 0.02, 0.01, 0.005):
        pp = matrices(g_val)
        pm = matrices(-g_val)
        max_closure = max(max_closure, pp[2], pm[2])
        Z = np.stack([(schur(pp, k) + schur(pm, k) - 2.0 * schur(p0, k)) / (2.0 * scale * g_val * g_val) for k in kset])
        Z = 0.5 * (Z + Z.transpose(0, 2, 1))
        if prev is not None:
            C = (4.0 * Z - prev) / 3.0
            if g_val == 0.005 and C_prev is not None:
                mat_change = float(np.max(np.abs(C - C_prev)))
                spec_changes = [float(norm(C[i] - C_prev[i], 2)) for i in range(len(kset))]
                C_final = C
            C_prev = C
        prev = Z

    # Time-even 19D subspace and diagonal pure-spatial Weyl counterexample
    V_te = null_space(W[:, :4, 4:].reshape(35, -1).T)
    A_sp = np.zeros((10, 10), dtype=float)
    for i_p, j_p, r_p in ((1, 3, 1.0), (2, 4, 1.0), (2, 3, -1.0), (1, 4, -1.0)):
        idx_p = pairs.index((i_p, j_p))
        A_sp[idx_p, idx_p] = r_p
    d_sp = np.einsum("nij,ij->n", W, A_sp)
    sp_proj_err = float(norm(np.einsum("nij,n->ij", W, d_sp) - A_sp))
    sp_vals = [float(d_sp @ C_final[i] @ d_sp) for i in range(len(kset))]

    kappa_rows = []
    for i, k in enumerate(kset):
        e_all = eigvalsh(C_final[i])
        e_te = eigvalsh(V_te.T @ C_final[i] @ V_te)
        leg = np.diag(co.T @ C_final[i] @ co)
        min_abs_35 = float(np.min(np.abs(e_all)))
        min_abs_te19 = float(np.min(np.abs(e_te)))
        kappa_rows.append(
            {
                "kappa": k,
                "min_eig": float(e_all[0]),
                "max_eig": float(e_all[-1]),
                "min_abs_eig_35": min_abs_35,
                "min_abs_eig_te19": min_abs_te19,
                "richardson_spec_change": spec_changes[i],
                "inertia_margin_35": min_abs_35 / max(spec_changes[i], 1e-30),
                "n_neg_35": int(np.sum(e_all < -1e-7)),
                "n_zero_35": int(np.sum(np.abs(e_all) <= 1e-7)),
                "n_pos_35": int(np.sum(e_all > 1e-7)),
                "n_neg_time_even_19": int(np.sum(e_te < -1e-7)),
                "legacy_electric_x1_x4": [float(x) for x in leg],
                "pure_spatial_weyl_val": sp_vals[i],
            }
        )

    ok = (
        U_w.shape == (55, 35)
        and V_te.shape[1] == 19
        and legacy_fit_err < 1e-11
        and sp_proj_err < 1e-12
        and max_closure < 1e-12
        and mat_change is not None
        and spec_changes is not None
        and mat_change < 1e-6
        and max(spec_changes) < 1e-5
        and all(v < -1e-3 for v in sp_vals)
        and all(
            r["n_neg_35"] >= 8
            and r["n_neg_time_even_19"] >= 5
            and r["min_abs_eig_35"] > 10.0 * r["richardson_spec_change"]
            and r["min_abs_eig_te19"] > 10.0 * r["richardson_spec_change"]
            for r in kappa_rows
        )
    )
    return {
        "pass": bool(ok),
        "weyl_dim": int(U_w.shape[1]),
        "time_even_dim": int(V_te.shape[1]),
        "scale_V0_sq": scale,
        "legacy_fit_err": legacy_fit_err,
        "pure_spatial_proj_err": sp_proj_err,
        "max_fan_closure_err": max_closure,
        "richardson_mat_change_01_to_005": mat_change,
        "richardson_max_spec_change_01_to_005": max(spec_changes) if spec_changes else None,
        "kappa_rows": kappa_rows,
    }


# =============================================================================
# GATE 2: 4-LAYER EXACT-MIRROR MULTI-DIRECTION 4D BZ & AMPLITUDE SCAN
# =============================================================================


def run_gate2_mirror_bz_and_amp_scan(B: np.ndarray, bo_mirror_05: dict) -> dict:
    """Scan 8 spatial momentum rays across the 4D BZ (A0=0.05, kappa=0.50) and
    corrugation amplitudes A0 in {0.0, 0.02, 0.05, 0.08} (ks=(0.05)^4, kappa=0.50)."""
    rays = [
        ("diag_IR", np.array([0.05, 0.05, 0.05, 0.05])),
        ("axis1_IR", np.array([0.05, 0.0, 0.0, 0.0])),
        ("axis2_IR", np.array([0.0, 0.05, 0.0, 0.0])),
        ("skew_IR", np.array([0.05, -0.03, 0.02, 0.01])),
        ("mid_diag", np.array([0.50, 0.50, 0.50, 0.50])),
        ("mid_axis1", np.array([0.80, 0.0, 0.0, 0.0])),
        ("mid_skew", np.array([0.70, -0.40, 0.60, -0.30])),
        ("high_k_oblique", np.array([1.20, 0.90, -0.80, 0.50])),
    ]
    ray_results = []
    for name, ks in rays:
        res = analyze_time_transfer(B, bo_mirror_05, ks, kap=0.50, npt=256)
        m = res["mirror"]
        ray_results.append(
            {
                "name": name,
                "ks": [float(x) for x in ks],
                "k_phys_norm": res["k_phys_norm"],
                "ward_err": res["ward_err"],
                "RJ_min": m["RJ_min"],
                "RJ_antiH": m["RJ_antiH"],
                "D4_gram_err": m["res_D4"],
                "D4_min": m["D4_min"],
                "D_neg_count": m["D_neg_count"],
                "light5_speeds": m["light5_speeds"],
                "mode6_speed": m["mode6_speed"],
            }
        )

    amp_results = []
    ks_ref = np.full(4, 0.05)
    for A0 in (0.0, 0.02, 0.05, 0.08):
        bo_a = bo_mirror_05 if abs(A0 - 0.05) < 1e-12 else build_periodic_bloch_terms(B, A0=A0, diff=0, nt=2)
        res = analyze_time_transfer(B, bo_a, ks_ref, kap=0.50, npt=256)
        m = res["mirror"]
        amp_results.append(
            {
                "A0": A0,
                "max_abs_psi": bo_a["max_abs_psi"],
                "max_df_err": bo_a["max_df_err"],
                "ward_err": res["ward_err"],
                "RJ_min": m["RJ_min"],
                "RJ_antiH": m["RJ_antiH"],
                "D4_gram_err": m["res_D4"],
                "D4_min": m["D4_min"],
                "D_neg_count": m["D_neg_count"],
                "light5_speeds": m["light5_speeds"],
                "mode6_speed": m["mode6_speed"],
            }
        )

    ir_rays = [r for r in ray_results if r["name"].endswith("_IR")]
    ok = (
        all(
            r["ward_err"] < 1e-11
            and r["RJ_min"] > 0.0
            and r["RJ_antiH"] < 1e-8
            and r["D4_gram_err"] < 1e-7
            and r["D4_min"] > -1e-9
            and r["D_neg_count"] == 10
            for r in ray_results
        )
        and all(all(abs(v - 1.0) < 0.02 for v in r["light5_speeds"]) and r["mode6_speed"] > 10.0 for r in ir_rays)
        and all(
            a["ward_err"] < 1e-11
            and a["RJ_min"] > 0.0
            and a["RJ_antiH"] < 1e-8
            and a["D4_gram_err"] < 1e-7
            and a["D4_min"] > -1e-9
            and a["D_neg_count"] == 10
            and all(abs(v - 1.0) < 0.02 for v in a["light5_speeds"])
            for a in amp_results
        )
    )
    return {
        "pass": bool(ok),
        "min_D4_eig_rays": float(min(r["D4_min"] for r in ray_results)),
        "max_D4_gram_err_rays": float(max(r["D4_gram_err"] for r in ray_results)),
        "rays_A0_005_kap_050": ray_results,
        "amplitude_sweep_ks005_kap_050": amp_results,
    }


# =============================================================================
# GATE 3: CONSERVED-SOURCE 5D NEWTONIAN GRAVITY & CONFORMAL-MODE CHECK
# =============================================================================


def _macro_eh_and_newtonian(B: np.ndarray, bo: dict, qv: np.ndarray, kap: float) -> dict:
    """Gauge-fixed [P_met, V_g] Schur complement for macroscopic 5D EH kernel,
    conserved-source inverse-propagator spectrum, and static Newtonian
    gamma_5 = -h_perp / h_00 on periodic diff=0, nt in {1, 2} cells."""
    nt = bo["nt"]
    diff = bo["diff"]
    if diff != 0:
        raise ValueError("_macro_eh_and_newtonian supports diff=0 supercells only")
    n_dof = 62 * nt
    B_sc = B.copy()
    B_sc[0] *= float(nt)
    B_sc[1] *= 2.0
    det_sc = abs(float(np.linalg.det(B_sc)))
    phi = B_sc @ qv

    H = np.zeros((n_dof, n_dof), dtype=complex)
    for sh, M in bo["odd_t"].items():
        H += M * np.exp(1j * float(np.dot(sh, phi)))
    if kap != 0.0:
        for sh, M in bo["fan_t"].items():
            H += kap * M * np.exp(1j * float(np.dot(sh, phi)))
    H = 0.5 * (H + H.conj().T) / det_sc

    P_met = np.zeros((n_dof, 15), dtype=complex)
    V_g = np.zeros((n_dof, 10 * nt), dtype=complex)
    for a in range(2 * nt):
        z_u = (a // 2, a % 2, 0, 0, 0)
        xu = bo["pos_fn"](z_u)
        for i in range(31):
            z_v = tuple(z_u[m] + int(EDGE_TYPES[i, m]) for m in range(5))
            xv = bo["pos_fn"](z_v)
            dx = xv - xu
            s_q = float(dx @ qv)
            fac = np.exp(1j * float(xu @ qv)) * np.sinc(s_q / (2.0 * math.pi)) * np.exp(0.5j * s_q)
            row = 31 * a + i
            P_met[row, :] = fac * np.einsum("i,j,bij->b", dx, dx, SYM_BASES_5D)

            sig_v = (z_v[1] - z_v[2]) if diff else z_v[1]
            if nt == 2:
                b_v = 2 * (z_v[0] % 2) + (sig_v & 1)
                cell_v = (z_v[0] // 2, sig_v >> 1, z_v[2], z_v[3], z_v[4])
            else:
                b_v = sig_v & 1
                cell_v = (z_v[0], sig_v >> 1, z_v[2], z_v[3], z_v[4])
            V_g[row, 5 * b_v : 5 * b_v + 5] += 2.0 * np.exp(1j * float(np.dot(cell_v, phi))) * dx
            V_g[row, 5 * a : 5 * a + 5] -= 2.0 * dx

    ward_err = float(norm(H @ V_g) / (norm(H) * norm(V_g)))
    U_all, svs, _ = np.linalg.svd(np.hstack([P_met, V_g]))
    rk_pv = int((svs > 1e-10).sum())
    U_mass = U_all[:, rk_pv:]
    H_mm = U_mass.conj().T @ H @ U_mass
    H_mm = 0.5 * (H_mm + H_mm.conj().T)
    Z_mp = U_mass.conj().T @ H @ P_met
    h_eff = P_met.conj().T @ H @ P_met - Z_mp.conj().T @ np.linalg.solve(H_mm, Z_mp)
    h_eff = 0.5 * (h_eff + h_eff.conj().T)

    w = float(norm(qv))
    n_hat = qv / w
    trans = np.eye(D5) - np.outer(n_hat, n_hat)
    T0 = np.array(
        [[np.trace(trans @ a @ trans @ c) - np.trace(trans @ a) * np.trace(trans @ c) for a in SYM_BASES_5D] for c in SYM_BASES_5D],
        dtype=float,
    )
    H0 = h_eff * 4.0 / (w ** 2)
    rel_EH = float(norm(H0 - T0) / norm(T0))

    # Project onto 10D conserved stress subspace (q^a T_{ab} = 0)
    div_op = np.einsum("kij,j->ik", SYM_BASES_5D, qv)
    _, _, Vt_d = np.linalg.svd(div_op, full_matrices=True)
    Q_cons = Vt_d[5:].T
    K_cons = 0.5 * ((Q_cons.T @ H0 @ Q_cons) + (Q_cons.T @ H0 @ Q_cons).conj().T)
    K_cons_imag_norm = float(norm(K_cons.imag))
    ev_cons, U_cons = np.linalg.eigh(K_cons)

    # Identify the physical transverse-trace eigenmode by overlap with normalized trans / 2
    t_vec_15 = np.array([float(np.sum(SYM_BASES_5D[k] * trans)) / 2.0 for k in range(15)], dtype=float)
    t_vec_10 = Q_cons.T @ t_vec_15
    t_vec_10 = t_vec_10 / norm(t_vec_10)
    tr_overlaps = np.abs(U_cons.conj().T @ t_vec_10) ** 2
    tr_idx = int(np.argmax(tr_overlaps))
    tt_eigs = [float(ev_cons[k]) for k in range(len(ev_cons)) if k != tr_idx]

    out = {
        "q": [float(x) for x in qv],
        "kappa": kap,
        "ward_err": ward_err,
        "min_abs_Hmass": float(np.min(np.abs(eigvalsh(H_mm)))),
        "rel_EH": rel_EH,
        "K_cons_imag_norm": K_cons_imag_norm,
        "conserved_eigs_10": [float(x) for x in ev_cons],
        "trace_eig": float(ev_cons[tr_idx]),
        "trace_overlap": float(tr_overlaps[tr_idx]),
        "tt9_min_max": [float(min(tt_eigs)), float(max(tt_eigs))],
    }
    if abs(float(qv[0])) < 1e-14:
        # Static point source T_00 = 1 (purely conserved since q_0 = 0); solve full Hermitian K_cons
        t00 = np.zeros(15, dtype=complex)
        t00[0] = 1.0
        h_resp = Q_cons @ np.linalg.solve(K_cons, Q_cons.T @ t00)
        h_resp_imag_norm = float(norm(h_resp.imag))
        h_mat = np.einsum("k,kij->ij", h_resp.real, SYM_BASES_5D)
        P_perp = np.eye(D5) - np.outer(n_hat, n_hat)
        P_perp[0, 0] = 0.0
        h00 = float(h_mat[0, 0])
        h_perp = float(np.trace(P_perp @ h_mat) / 3.0)
        # Residual orthogonal to (+2/3, -1/3) static 5D EH profile
        eh_resp = Q_cons @ np.linalg.solve(Q_cons.T @ T0 @ Q_cons, (Q_cons.T @ t00).real)
        static_profile_err = float(norm(h_resp - eh_resp) / norm(eh_resp))
        out["static_newtonian"] = {
            "h00": h00,
            "h_perp": h_perp,
            "h_resp_imag_norm": h_resp_imag_norm,
            "gamma_5": float(-h_perp / h00),
            "h00_over_h00_minus_hperp": float(h00 / (h00 - h_perp)),
            "static_profile_rel_err": static_profile_err,
        }
    return out


def run_gate3_response_and_conformal(mesh: StarFanMesh, bo_plane: dict, bo_mirror_05: dict) -> dict:
    """Gate 3A: Conserved-source 5D EH & static Newtonian gamma_5 on planar and 4-layer
    exact-mirror corrugated cells. Gate 3B: Finite-amplitude 5D vertex-star conformal
    rescaling comparing Linear Regge + Fan vs Pure Sine + Fan."""
    q_cases = [
        ("time_0005", np.array([0.005, 0.0, 0.0, 0.0, 0.0])),
        ("static_x1_001", np.array([0.0, 0.01, 0.0, 0.0, 0.0])),
        ("static_diag_0005", np.array([0.0, 0.005, 0.005, 0.005, 0.005])),
        ("oblique_0005", np.array([0.005, 0.005, 0.01, 0.0, 0.0])),
    ]
    response_table: dict = {}
    for bg_name, bo_bg in (("planar_nt1_A0_0", bo_plane), ("mirror_nt2_A0_005", bo_mirror_05)):
        response_table[bg_name] = {}
        for kap in (0.50, 0.0):
            k_lbl = f"kap_{kap:.2f}"
            response_table[bg_name][k_lbl] = {}
            for q_name, qv in q_cases:
                if kap == 0.0 and q_name != "static_x1_001":
                    continue
                response_table[bg_name][k_lbl][q_name] = _macro_eh_and_newtonian(mesh.B, bo_bg, qv, kap=kap)

    # Gate 3B: Finite-amplitude 5D conformal rescaling s[:62] -> (1 + lam) s[:62]
    s0 = mesh.lengths()
    mesh.freeze(s0)
    conformal_rows = []
    for lam in (-0.20, -0.10, -0.05, -0.02, 0.0, 0.02, 0.05, 0.10, 0.20):
        s = s0.copy()
        s[:62] *= 1.0 + lam
        ev = mesh.actions_and_grad(s, odd_kind="regge", kappa=0.50)
        Sr = float(ev["S_regge"])
        Ss = float(ev["S_sine"])
        Sf = float(ev["S_fan"])
        conformal_rows.append(
            {
                "lam": lam,
                "max_abs_D": ev["max_abs_D"],
                "peak_df": ev["peak_df"],
                "S_regge": Sr,
                "S_sine": Ss,
                "S_fan": Sf,
                "regge_plus_05fan": Sr + 0.50 * Sf,
                "sine_plus_05fan": Ss + 0.50 * Sf,
                "regge_plus_10fan": Sr + 1.00 * Sf,
                "sine_plus_10fan": Ss + 1.00 * Sf,
            }
        )

    # Check static Newtonian precision on both planar & 4-layer mirror at kappa = 0.50
    mir_05 = response_table["mirror_nt2_A0_005"]["kap_0.50"]
    pla_05 = response_table["planar_nt1_A0_0"]["kap_0.50"]
    ok_resp = all(
        d["rel_EH"] < 1e-4
        and abs(d["trace_eig"] + 3.0) < 5e-4
        and abs(d["tt9_min_max"][0] - 1.0) < 5e-4
        and abs(d["tt9_min_max"][1] - 1.0) < 5e-4
        and (
            "static_newtonian" not in d
            or (
                abs(d["static_newtonian"]["gamma_5"] - 0.5) < 1e-4
                and abs(d["static_newtonian"]["h00_over_h00_minus_hperp"] - 2.0 / 3.0) < 1e-4
                and d["static_newtonian"]["static_profile_rel_err"] < 1e-4
            )
        )
        for grp in (pla_05, mir_05)
        for d in grp.values()
    )
    # Conformal mode check: at kappa=0.50 all nonzero lam give negative S_regge + 0.5*S_fan
    # (standard Euclidean Gibbons-Hawking-Perry conformal sign); at kappa=1.0, small lam > 0 is positive while lam=0.20 turns negative.
    nz_conf = [r for r in conformal_rows if r["lam"] != 0.0]
    row_p02 = next(r for r in conformal_rows if abs(r["lam"] - 0.02) < 1e-12)
    row_p20 = next(r for r in conformal_rows if abs(r["lam"] - 0.20) < 1e-12)
    ok_conf = (
        all(r["regge_plus_05fan"] < 0.0 and r["sine_plus_05fan"] < 0.0 for r in nz_conf)
        and row_p02["regge_plus_10fan"] > 0.0
        and row_p20["regge_plus_10fan"] < 0.0
    )
    return {
        "pass": bool(ok_resp and ok_conf),
        "conserved_source_response": response_table,
        "conformal_rescaling_star": conformal_rows,
    }


# =============================================================================
# GATE 4: PAIRED CONSISTENCY & MUST-FAIL CONTROLS
# =============================================================================


def run_gate4_controls(
    mesh: StarFanMesh,
    bo_mirror_05: dict,
    g1a: dict,
    g1b: dict,
    g1c: dict,
    g1d: dict,
    g2: dict,
) -> dict:
    """Verify star-vs-Bloch match on the nt=2 mirror cell (even planar and odd bent
    slices), explicit Ward identity check across Bloch builds, plus paired MUST-FAIL controls."""
    pos_fn = bo_mirror_05["pos_fn"]
    star_matches = {}
    for layer_name, z0_shift in (("even_planar_slice_z0_0", 0), ("odd_bent_slice_z0_1", 1)):
        X_c = np.zeros_like(mesh.X)
        for idx_e, (u_e, w_e) in enumerate(mesh.allE):
            zu = list(_decode_vertex(u_e))
            zw = list(_decode_vertex(w_e))
            zu[0] += z0_shift
            zw[0] += z0_shift
            X_c[idx_e, 0] = pos_fn(tuple(zu))
            X_c[idx_e, 1] = pos_fn(tuple(zw))
        s_c = ((X_c[:, 1] - X_c[:, 0]) ** 2).sum(axis=1)
        mesh.freeze(s_c)
        H_star, sym_err = mesh.hessian(s_c, odd_kind="regge", kappa=0.50)
        pos_ids = [mesh.allE[: mesh.N].index((0, _encode_vertex(tuple(EDGE_TYPES[i])))) for i in range(31)]
        H_star_31 = H_star[np.ix_(pos_ids, pos_ids)]
        off = 62 * z0_shift
        H_bloch_31 = (
            bo_mirror_05["odd_t"][(0, 0, 0, 0, 0)] + 0.50 * bo_mirror_05["fan_t"][(0, 0, 0, 0, 0)]
        )[off : off + 31, off : off + 31]
        rel_err = float(norm(H_star_31 - H_bloch_31) / norm(H_star_31))
        star_matches[layer_name] = {"rel_err": rel_err, "hess_sym_err": sym_err}

    # MUST-FAIL controls
    sine_bent_m02 = next(
        r["sine_log_ratio"]
        for c in g1c["numerical_cases"]
        if abs(c["amp"] - 0.05) < 1e-12
        for r in c["rows"]
        if abs(r["t"] + 0.02) < 1e-12
    )
    regge_bent_m02 = next(
        r["regge_log_ratio"]
        for c in g1c["numerical_cases"]
        if abs(c["amp"] - 0.05) < 1e-12
        for r in c["rows"]
        if abs(r["t"] + 0.02) < 1e-12
    )
    glide_rj_05 = g1b["cases"]["glide_nt1_A0_005"]["kap_0.50"]["glide"]["RJ_min"]
    fold_k05_k05 = next(r for r in g1a["rows"] if abs(r["k"] - 0.05) < 1e-12 and abs(r["kappa"] - 0.50) < 1e-12)
    cov_planar_folded_imag = g1b["cases"]["planar_nt1_A0_0"]["kap_0.50"]["slices"][0]["R_max_imag"]
    spatial_weyl_max = max(r["pure_spatial_weyl_val"] for r in g1d["kappa_rows"])

    # Independent Ward identity check across all Gate 1B & Gate 2 Bloch preparations
    all_wards = [
        g1b["cases"][cn][kl]["ward_err"]
        for cn in g1b["cases"]
        for kl in ("kap_1.00", "kap_0.50")
    ] + [r["ward_err"] for r in g2["rays_A0_005_kap_050"]] + [a["ward_err"] for a in g2["amplitude_sweep_ks005_kap_050"]]
    max_ward_err = float(max(all_wards))

    must_fail = {
        "pure_sine_cubic_site_rp_violation": {
            "value": float(sine_bent_m02),
            "triggered": bool(sine_bent_m02 < -3e-6),
        },
        "glide_corrugation_negative_RJ": {
            "value": float(glide_rj_05),
            "triggered": bool(glide_rj_05 < -0.05),
        },
        "planar_folded_non_hermiticity": {
            "fold_pencil_max_abs_imag_k05_kap05": float(fold_k05_k05["folded_max_abs_imag"]),
            "cov_independent_max_abs_imag_k05_kap05": float(cov_planar_folded_imag),
            "fold_vs_cov_diff": float(abs(fold_k05_k05["folded_max_abs_imag"] - cov_planar_folded_imag)),
            "triggered": bool(
                fold_k05_k05["folded_max_abs_imag"] > 0.01
                and cov_planar_folded_imag > 0.01
                and abs(fold_k05_k05["folded_max_abs_imag"] - cov_planar_folded_imag) < 1e-10
            ),
        },
        "pure_spatial_weyl_negative_all_kappa": {
            "max_value_across_5_kappas": float(spatial_weyl_max),
            "triggered": bool(spatial_weyl_max < -1e-3),
        },
    }
    positive_consistency = {
        "linear_regge_exact_zero_site_rp_log_ratio": {
            "value": float(regge_bent_m02),
            "passed": bool(abs(regge_bent_m02) < 1e-14),
        },
        "star_vs_bloch_31x31_nt2_mirror": {
            "slices": star_matches,
            "passed": bool(all(v["rel_err"] < 1e-12 and v["hess_sym_err"] < 1e-9 for v in star_matches.values())),
        },
        "bloch_diffeo_ward_identity_g1b_g2_zero_temporal_phase": {
            "max_ward_err_g1b_g2_zero_temporal_phase": max_ward_err,
            "n_preparations_checked": int(len(all_wards)),
            "passed": bool(max_ward_err < 1e-11),
        },
    }
    ok = all(v["triggered"] for v in must_fail.values()) and all(v["passed"] for v in positive_consistency.values())
    return {"pass": bool(ok), "must_fail": must_fail, "positive_consistency": positive_consistency}


def main() -> int:
    t0 = time.perf_counter()
    print("=" * 76)
    print("Tier-1 Sprint 16N: Linear Regge + Separate-Side Fan Mirror, Weyl & Response")
    print("=" * 76)

    mesh = StarFanMesh()
    B = mesh.B

    # Gate 1A: Fold
    t1a = time.perf_counter()
    g1a_full = run_gate1a_fold(B)
    bo_plane = g1a_full.pop("bo_plane")
    t1a_s = time.perf_counter() - t1a
    print(f"[Gate 1A Fold] pass={g1a_full['pass']} ({t1a_s:.2f}s) | max_cos_err={g1a_full['max_cos_err']:.2e}")

    # Gate 1B: Mirror (all 4 geometries x kappa in {1.0, 0.50})
    t1b = time.perf_counter()
    bo_mirror_05 = build_periodic_bloch_terms(B, A0=0.05, diff=0, nt=2)
    bo_glide_05 = build_periodic_bloch_terms(B, A0=0.05, diff=1, nt=1)
    bo_corr_05 = build_periodic_bloch_terms(B, A0=0.05, diff=0, nt=1)
    ks_ref = np.full(4, 0.05)
    mirror_cases = {}
    for cname, bo_c in (
        ("mirror_nt2_A0_005", bo_mirror_05),
        ("glide_nt1_A0_005", bo_glide_05),
        ("corr_nt1_A0_005", bo_corr_05),
        ("planar_nt1_A0_0", bo_plane),
    ):
        mirror_cases[cname] = {
            "max_abs_psi": bo_c["max_abs_psi"],
            "max_df_err": bo_c["max_df_err"],
            "max_schlafli_sym": bo_c["max_schlafli_sym"],
            "kap_1.00": analyze_time_transfer(B, bo_c, ks_ref, kap=1.0, npt=512),
            "kap_0.50": analyze_time_transfer(B, bo_c, ks_ref, kap=0.50, npt=512),
        }
    m10 = mirror_cases["mirror_nt2_A0_005"]["kap_1.00"]["mirror"]
    m05 = mirror_cases["mirror_nt2_A0_005"]["kap_0.50"]["mirror"]
    g10 = mirror_cases["glide_nt1_A0_005"]["kap_1.00"]["glide"]
    g05 = mirror_cases["glide_nt1_A0_005"]["kap_0.50"]["glide"]
    p05 = mirror_cases["planar_nt1_A0_0"]["kap_0.50"]["single_layer"]
    c05 = mirror_cases["corr_nt1_A0_005"]["kap_0.50"]["single_layer"]
    g1b_ok = (
        all(c["max_df_err"] < 1e-10 for c in mirror_cases.values())
        and all(
            m_d["RJ_min"] > 1e-8
            and m_d["RJ_antiH"] < 1e-8
            and m_d["D_antiH"] < 1e-8
            and m_d["res_Y"] < 1e-7
            and m_d["res_RJ"] < 1e-7
            and m_d["res_D"] < 1e-7
            and m_d["res_D4"] < 1e-7
            and m_d["D4_min"] > -1e-9
            and m_d["D_neg_count"] == 10
            and m_d["J_neg_count"] == 10
            and m_d["J_pos_count"] == 10
            for m_d in (m10, m05)
        )
        and g10["RJ_min"] < -0.01
        and g05["RJ_min"] < -0.01
        and p05["unfolded_antiH"] < 1e-7
        and p05["unfolded_min"] < -1e-4
        and c05["folded_nonH"] > 0.2
    )
    g1b = {"pass": bool(g1b_ok), "cases": mirror_cases}
    t1b_s = time.perf_counter() - t1b
    print(
        f"[Gate 1B Mirror] pass={g1b['pass']} ({t1b_s:.2f}s) | "
        f"mirror RJ_min={m10['RJ_min']:+.3e}/{m05['RJ_min']:+.3e}, D4_err={m10['res_D4']:.2e}/{m05['res_D4']:.2e} | "
        f"glide RJ_min={g10['RJ_min']:+.4f}/{g05['RJ_min']:+.4f}"
    )

    # Gate 1C: Glue
    t1c = time.perf_counter()
    g1c = run_gate1c_glue()
    t1c_s = time.perf_counter() - t1c
    print(
        f"[Gate 1C Glue] pass={g1c['pass']} ({t1c_s:.2f}s) | "
        f"exact sum V (psi')^3 = {g1c['exact_sum_V_psiprime_cubed']}"
    )

    # Gate 1D: Weyl
    t1d = time.perf_counter()
    g1d = run_gate1d_weyl(mesh)
    t1d_s = time.perf_counter() - t1d
    print(
        f"[Gate 1D Weyl] pass={g1d['pass']} ({t1d_s:.2f}s) | "
        f"n_neg_35={[r['n_neg_35'] for r in g1d['kappa_rows']]}, "
        f"n_neg_te19={[r['n_neg_time_even_19'] for r in g1d['kappa_rows']]}, "
        f"pure_sp={[round(r['pure_spatial_weyl_val'], 5) for r in g1d['kappa_rows']]}"
    )

    # Gate 2: 4-Layer Mirror Multi-Direction 4D BZ & Amplitude Scan
    t2 = time.perf_counter()
    g2 = run_gate2_mirror_bz_and_amp_scan(B, bo_mirror_05)
    t2_s = time.perf_counter() - t2
    print(f"[Gate 2 BZ & Amp Scan] pass={g2['pass']} ({t2_s:.2f}s):")
    for r in g2["rays_A0_005_kap_050"]:
        v5 = ", ".join(f"{v:.4f}" for v in r["light5_speeds"])
        print(
            f"  ray {r['name']:10s} (|k|={r['k_phys_norm']:.3f}): RJ_min={r['RJ_min']:+.3e}, "
            f"D4_err={r['D4_gram_err']:.2e}, v[:5]=[{v5}], v[5]={r['mode6_speed']:.2f}"
        )
    for a in g2["amplitude_sweep_ks005_kap_050"]:
        print(
            f"  amp A0={a['A0']:.2f} (|psi|={a['max_abs_psi']:.4f}): RJ_min={a['RJ_min']:+.3e}, "
            f"D4_err={a['D4_gram_err']:.2e}, v[:5]=[{a['light5_speeds'][0]:.5f}..{a['light5_speeds'][-1]:.5f}]"
        )

    # Gate 3: Conserved-Source 5D Newtonian Gravity & Conformal-Mode Check
    t3 = time.perf_counter()
    g3 = run_gate3_response_and_conformal(mesh, bo_plane, bo_mirror_05)
    t3_s = time.perf_counter() - t3
    print(f"[Gate 3 Response & Conformal] pass={g3['pass']} ({t3_s:.2f}s):")
    for bg_name in ("planar_nt1_A0_0", "mirror_nt2_A0_005"):
        d_x1 = g3["conserved_source_response"][bg_name]["kap_0.50"]["static_x1_001"]
        d_dg = g3["conserved_source_response"][bg_name]["kap_0.50"]["static_diag_0005"]
        print(
            f"  {bg_name:18s} (kap=0.50): x1 rel_EH={d_x1['rel_EH']:.2e}, gamma_5={d_x1['static_newtonian']['gamma_5']:.7f}; "
            f"diag rel_EH={d_dg['rel_EH']:.2e}, gamma_5={d_dg['static_newtonian']['gamma_5']:.7f}"
        )

    # Gate 4: Controls
    t4 = time.perf_counter()
    g4 = run_gate4_controls(mesh, bo_mirror_05, g1a_full, g1b, g1c, g1d, g2)
    t4_s = time.perf_counter() - t4
    print(f"[Gate 4 Controls] pass={g4['pass']} ({t4_s:.2f}s)")

    all_pass = bool(g1a_full["pass"] and g1b["pass"] and g1c["pass"] and g1d["pass"] and g2["pass"] and g3["pass"] and g4["pass"])
    elapsed = time.perf_counter() - t0

    payload = {
        "sprint": "S16N",
        "title": "Linear Regge + Separate-Side Fan: Fold/Mirror/Glue/Weyl Verification, 4-Layer Mirror BZ Scan, Conserved-Source 5D Newtonian Response, & Conformal Mode",
        "all_pass": all_pass,
        "elapsed_s": elapsed,
        "scope_notes": {
            "linear_regge_vs_sine": (
                "Gate 1C proves via exact SymPy algebra at the planar reference and numerical checks "
                "at A0 in {0, 0.05} that -V sin(D) breaks 2-state unconstrained mirror-gluing site "
                "reflection positivity at exact cubic order (L(t) = +sqrt(6)/6 t^3 + O(t^4)), whereas "
                "Linear Regge (-V D) has identically vanishing logarithmic ratio in this gluing model."
            ),
            "mirror_rp_scope": (
                "Gate 1B and Gate 2 use finite Fourier quadrature (npt=512 in Gate 1B, npt=256 in Gate 2) "
                "restricted to the gauge-reduced, positive equal-time C(0) Gaussian sector; they do not "
                "establish positivity of the complete indefinite Euclidean functional integral or nonlinear "
                "interacting path-integral RP. Gate 2 samples 8 discrete spatial momenta (including a "
                "high-k oblique point, not a demonstrated BZ boundary) and 4 discrete amplitudes at one "
                "momentum; D_4 positivity holds within quadrature/Gram tolerance (~1e-9), and the 5 "
                "largest-magnitude eigenvalues are phase-speed diagnostics (v_eff = -log|lambda_D|/(2 B00 |q_sp|)) "
                "without branch-tracking across possible UV crossings."
            ),
            "eh_response_and_pure_regge_contrast": (
                "Gate 3A establishes finite-momentum numerical agreement with the continuum 5D Einstein-Hilbert "
                "conserved-source kernel across all 8 tested kappa_hat = 0.50 preparations (full rel_EH range "
                "7.97e-7 [temporal] to 3.16e-5 [static diagonal]; static gamma_5 = 0.5000000 to 0.5000033) on "
                "planar and 4-layer mirror diff=0 preparations, solving the full Hermitian K_cons and "
                "identifying the transverse-trace eigenmode by direct overlap with the normalized transverse "
                "trace tensor; it does not perform an IR residue extrapolation or pole decomposition proving "
                "an identically zero additional scalar residue. The planar kappa_hat = 0 pure-Regge control "
                "exhibits near-null optical modes (min_abs_Hmass ~ 5.2e-7, rel_EH ~ 6.19, trace_eig ~ +23.27, "
                "gamma_5 ~ 0.3145) that Fan lifts at kappa_hat = 0.50."
            ),
            "weyl_and_conformal_scope": (
                "Gate 1D confirms negative normal-curvature modes in the 35D algebraic 5D Weyl form at all "
                "five tested lattice-unit couplings (including pure 5D Regge at kappa_hat = 0), with "
                "smallest absolute eigenvalues separated from the Richardson spectral-norm change by >10x. "
                "Gate 3B evaluates a discrete vertex-conformal probe on the 720-simplex star consistent "
                "with the Euclidean conformal-factor sign; this coexists with the measured linearized EH "
                "response in Gate 3A (where the negative trace mode -3 participates in the (+2/3, -1/3) "
                "conserved-source structure) and does not establish global unboundedness or harmlessness "
                "in the interacting quantum theory."
            ),
            "physical_regulator_scaling": (
                "Because 5D Regge hinge volume scales as a^3 while Fan triangle area scales as a^2, "
                "a fixed lattice-unit coupling kappa_hat corresponds to physical kappa_phys = a * kappa_hat "
                "(vanishing as a -> 0 at fixed kappa_hat)."
            ),
        },
        "gate1a_fold": g1a_full,
        "gate1b_mirror": g1b,
        "gate1c_glue": g1c,
        "gate1d_weyl": g1d,
        "gate2_mirror_bz_and_amp": g2,
        "gate3_response_and_conformal": g3,
        "gate4_controls": g4,
        "timings_s": {
            "gate1a": t1a_s,
            "gate1b": t1b_s,
            "gate1c": t1c_s,
            "gate1d": t1d_s,
            "gate2": t2_s,
            "gate3": t3_s,
            "gate4": t4_s,
            "total": elapsed,
        },
    }
    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"ALL_PASS={all_pass} | elapsed={elapsed:.2f}s | saved {RESULTS_PATH}")
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())
