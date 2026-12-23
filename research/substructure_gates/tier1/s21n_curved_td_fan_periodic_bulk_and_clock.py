#!/usr/bin/env python3
"""
Tier-1 Sprint 21N (S21N): Curved Nonlinear One-Slab Time-Difference Fan Counterexample,
Unclamped Boundary-Free Periodic Supported Curved Bulk Stability Test (Pure Gravity +
CFL-Stable Coupled Elastic Matter), Comoving Absolute 5D EH Clock, and Optical Radiation.

Local deterministic calculation (zero Monte Carlo, zero _scratch/ reads, zero AST Assert).
Imports only standard scientific libraries and committed sibling tier1 modules.

Gates:
  S21N-G1: Independent verification of all 5 Sprint 21 Neutral companions:
           (a) Slab + Curved + Direct: signed one-sided nonlinear TD Fan action on the 1-slab
               clamped column (91 active edges: 30 lower spatial, 30 upper spatial, 31 crossing;
               2,139 total edges) with both proper clock tau_f and frozen clock tau_f = 1:
               flat Ward (< 1e-13 at z = 1, i, -1), S20N flat symbol match (< 1e-13 at 4 phases),
               bent flat embedding (S_fan < 1e-28, peak < 1e-14), O(h^2) complex-step Hessian
               symmetry & 5-pt off-shell FD grad (< 1e-12); clamped 62-edge star at eps = 0.002
               (+4.10620, -5.69812, proper TD -5.03065, frozen TD -5.27800); stationary clamped
               column exact integer dyadic determinant signs (lead = +1, M(1) = -1 [31 neg],
               M(-1) = +1 [2 neg]), crossing nulls Cmin ~ [-0.0292, -0.0157]*eps^2, and unreduced
               61x61 bordered brentq growing roots z = 1979.94, 1984.40, 1928.05, 1978.29 (proper,
               eps = +0.004, +0.002, -0.002, +0.001) and z = 360.51 (frozen, eps = +0.002) with
               direct res < 1e-15 and reciprocal res < 2e-12 vs flat control sv6 >= 0.06299;
           (b) Clock: comoving static (b^T K = 0) 5D Einstein-Hilbert and Newtonian linear
               response with integrated edge variations and ZERO scale fit along, perpendicular to,
               and oblique to the lattice drift (k' = 0.08 -> 0.01: rel_EH = 2.83e-5..4.30e-5,
               ~4.0x halving, clock response ~ 2/3, principal gamma_5 = 0.500003..0.500015, Ward
               < 1e-14, exact simplex dust form factor < 1e-14, broken omega = 0 Ward = 0.248/0.171);
           (c) Radiation: prescribed unprojected simplicial dust stress T^{ab} = U^a U^b at Drift
               (alpha = 0.69719126, Ward < 1e-15, overlap 0.22020, pole coeff 5.71e-6, conditional
               massless recoil p_min = 1.831, sigma = 2 Gaussian 3.16e-13), grid-static margin
               1.2105, corner vs shortest lift (< 1e-14 vs 0.04642, p_min = 3.581), off-symmetry
               0.03932, and low-speed reciprocal harmonics v = 0.01, 0.005 (1.51e-9, 1.88e-10).
  S21N-G2: DECISIVE BULK TEST #1 — Unclamped Boundary-Free Periodic Nx = 4 Pure-Gravity
           Curved Torus (480 5-simplices, 184 active periodic edges = 60+60 spatial + 64 crossing,
           ZERO clamped exterior):
           - Flat-space verification: |g0| < 1e-13, H0 asym < 1e-13, 20-col (5*Nx) Ward < 1e-15 at
             z = 1, i, -1, 2, 135; flat constrained 109x109 (C_15^T u = 0) control has exact nullity 15
             and sv16 >= 0.01937 at the four sampled multipliers z = i, -1, 2, 112.67; flat gauge
             Vg(131.65) control cancels one-sided slice bending (raw_sp0 = 1.64e-3) identically in
             assembled spacetime deficits (cross & sp_full < 1e-15);
           - Nonlinear curved periodic equilibria supported by static flat-Ward-orthogonal edge load
             J_124 + k = 0 torus-period force J_k0 in im(C_15) (|g_all_124| < 1e-13, H_asym < 1e-12,
             assembled crossing deficit max = 1.30e-3 at eps = 0.002 and 2.60e-3 at eps = 0.004);
           - Direct unreduced 124x124 (fixed-load) AND exact period-constrained 109x109 (C_15^T u = 0)
             bordered brentq verification confirms near-flat-gauge growing modes survive both boundary
             removal and persistent linear constraints: isolated fixed-load roots z* = 131.98 (proper
             0.004), 131.65 (proper 0.002), 30.69 (frozen 0.002) and constrained roots z* = 112.91
             (proper 0.004), 112.67 (proper 0.002), 105.98 (frozen 0.002; 21 growing modes each),
             direct res < 1e-15, > 2e3x sv contrast (2099x frozen constrained to 8.4e5x proper),
             dist_to_flat_gauge = 3.3e-4..9.5e-4, assembled crossing deficits 2.4e-4..4.9e-4
             (O(eps), comparable to curved deficit responses to projected flat-reference displacements).
  S21N-G3: DECISIVE BULK TEST #2 — Coupled 132x132 / Constrained 117x117 Unclamped Periodic Gravity
           + Externally Supported CFL-Stable Positive-Energy Reduced Elastic-Amplitude Matter:
           - Flat-space elastic control (m^2 = 0.25, proper-clock inertia M_inert = 25/sqrt(-s_clock)):
             16/16 strictly unit-circle multipliers (max||z|-1| < 1e-13, 0 growing) and verified
             positive quadratic energy (max_eig(M(1)) = -2.13 < 0, min_eig(M(-1)) = +146.9 > 0);
           - Joint coupled curved equilibria (proper Fan clock cg = 5e-3, 2.5e-3 and frozen Fan clock
             cg = 5e-3 [elastic inertia retains sqrt(-s_clock)]; |g_all_132| < 1e-13, H_asym < 1e-12,
             assembled crossing deficit 4.34e-3 at cg = 5e-3 and 2.17e-3 at cg = 2.5e-3) with
             prescribed spatial phases and static linear currents (jA, jB);
           - Both unconstrained 132x132 (22 growing) AND exact period-constrained 117x117 (C_15^T u = 0,
             21 growing) pencils exhibit bordered-isolated leading real growing roots at z* = 13.9046
             (cg = 5e-3, proper & frozen Fan clock) and z* = 13.9066 (cg = 2.5e-3, proper Fan clock),
             direct res < 1e-15, > 1e8x sv contrast, mat_frac = 2.96e-4, dist_g = 2.57e-4..5.11e-4,
             assembled crossing deficits 4.26e-4..8.48e-4.
  S21N-G4: 4 Physics MUST-FAIL Controls (clamped column parity flip vs flat; unclamped fixed-load &
           C_15-constrained periodic growing modes + flat-gauge assembled-deficit cancellation vs flat
           constrained gravity & positive-energy flat elastic controls; comoving clock Ward vs broken
           omega = 0; dust optical radiation vs grid-static margin & broken-velocity Ward control).
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from itertools import combinations as cmb, permutations
from pathlib import Path
from typing import Any

for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_env_k] = "1"

import numpy as np
import scipy.linalg as la
from scipy.optimize import brentq

TIER1_DIR = Path(__file__).resolve().parent
if str(TIER1_DIR) not in sys.path:
    sys.path.insert(0, str(TIER1_DIR))

import s20n_lorentzian_transfer_and_mirror_fan as s20n

m16 = s20n.s19n.s18n.s16n


def adj(a: np.ndarray) -> np.ndarray:
    return a.conj().T


def sym(a: np.ndarray) -> np.ndarray:
    return 0.5 * (a + a.conj().T)


def sign_exact_dyadic(mat: np.ndarray) -> int:
    """Exact fraction-free Bareiss elimination sign on row-scaled integer dyadics."""
    B_rows = []
    for row in mat:
        pairs = [float(x).as_integer_ratio() for x in row]
        L_den = max(den for _, den in pairs)
        B_rows.append([num * (L_den // den) for num, den in pairs])
    det_prev = 1
    sgn = 1
    n_dim = len(B_rows)
    for i in range(n_dim - 1):
        if B_rows[i][i] == 0:
            j_sw = next((j for j in range(i + 1, n_dim) if B_rows[j][i] != 0), None)
            if j_sw is None:
                return 0
            B_rows[j_sw], B_rows[i] = B_rows[i], B_rows[j_sw]
            sgn = -sgn
        piv = B_rows[i]
        piv_ii = piv[i]
        for row_b in B_rows[i + 1 :]:
            bi = row_b[i]
            for j in range(i + 1, n_dim):
                row_b[j] = (piv_ii * row_b[j] - bi * piv[j]) // det_prev
        det_prev = piv_ii
    last = B_rows[-1][-1]
    return sgn * ((last > 0) - (last < 0))


# =============================================================================
# Part 1: Clamped One-Slab Nonlinear TD Fan Column (Independent Slab/Curved/Direct)
# =============================================================================

class ClampedOneSlabTD(s20n.LorentzianA5Star):
    """One-slab Lorentzian A_5* column with signed one-sided nonlinear TD Fan action."""

    def __init__(self) -> None:
        shift = lambda s, t=1: tuple(i + t for i in s)
        inside = lambda s: min(map(m16._layer_of, s)) == 0 and max(map(m16._layer_of, s)) == 1
        free_v = lambda s: 0 in s or 1 in s
        is_sp = lambda s: len(set(map(m16._layer_of, s))) == 1
        ord_key = lambda s: (not free_v(s), s)
        edges_of = lambda s: list(cmb(s, 2))

        star = {shift(s, t) for t in (0, 1) for s in m16._star_simplices_around_zero(5) if inside(shift(s, t))}
        hinges = {h for s in star for h in cmb(s, 4)}
        tris = sorted({shift(f, -m16._layer_of(f[0])) for h in hinges if is_sp(h) for f in cmb(h, 3)}, key=ord_key)
        S4 = {shift(s, t) for f in tris for s in m16._fan_of(4, f) for t in (0, 1)}
        caps = {
            tuple(sorted(shift(f + (u,), t)))
            for f in tris
            for s in m16._fan_of(4, f)
            for u in s
            if u not in f
            for t in (0, 1)
        }
        H3 = sorted(hinges | caps, key=ord_key)
        S5 = {s for h in H3 for s in m16._fan_of(5, h) if inside(s)}
        sets = {
            2: sorted(tris + [shift(f) for f in tris], key=ord_key),
            3: H3,
            4: sorted(S4, key=ord_key),
            5: sorted(S5, key=ord_key),
        }
        ids = {d: {v: i for i, v in enumerate(arr)} for d, arr in sets.items()}
        p4 = list(cmb(range(5), 2))
        groups: dict[int, list[tuple[int, list[int], list[int], tuple[int, ...]]]] = {4: [], 6: []}
        for f in tris:
            links = [tuple(v for v in s if v not in f) for s in m16._fan_of(4, f)]
            chain = [links[0][0]]
            while links:
                u_i = next(j for j, r in enumerate(links) if chain[-1] in r)
                chain.append(next(v for v in links.pop(u_i) if v != chain[-1]))
            if chain[0] != chain[-1]:
                raise RuntimeError("Open 4D spatial triangle fan")
            k = len(chain) - 1
            for r in range(k):
                for t in (0, 1):
                    ia, ib = [], []
                    for l_i in range(k):
                        j = (r + l_i) % k
                        s_raw = tuple(sorted(f + (chain[j], chain[j + 1])))
                        ia.append(10 * ids[4][shift(s_raw, t)] + p4.index(tuple(i for i, v in enumerate(s_raw) if v not in f)))
                        ib.append(ids[3][shift(tuple(sorted(f + (chain[j],))), t)])
                    groups[k].append((ids[2][shift(f, t)], ia, ib, f))

        space = sorted({e for s in star for e in edges_of(s) if 0 in e and is_sp(e)})
        cross = sorted({e for s in star for e in edges_of(s) if free_v(e) and not is_sp(e)})
        active = space + [shift(e) for e in space] + cross
        self.N = len(active)
        if (len(space), len(cross)) != (30, 31):
            raise RuntimeError(f"Unexpected edge counts: {len(space)}, {len(cross)}")
        self.allE = active + sorted(({e for s in S4 | S5 for e in edges_of(s)} | {(u, u + 1) for f in tris for u in f}) - set(active))
        ie = {e: i for i, e in enumerate(self.allE)}
        self.groups = {
            k: tuple(map(np.array, zip(*[(i, a, b, [ie[(u, u + 1)] for u in f]) for i, a, b, f in rows])))
            for k, rows in groups.items()
        }
        self.dd = {d: m16._dgram_operator(d) for d in sets}
        self.nt = {d: sum(map(free_v, S)) for d, S in sets.items()}
        self.ix = {d: np.array([[ie[e] for e in edges_of(s)] for s in S]) for d, S in sets.items()}
        self.idx = np.array([[ids[3].get(tuple(v for j, v in enumerate(s) if j not in p), -1) for p in cmb(range(6), 2)] for s in sets[5]])
        self.B = m16._skew_basis_5d(1.0 / 6.0)
        self.B[1:, 0] = 0.0
        self.B[:, 0] *= 2.0
        self.X = np.array([[m16._decode_vertex(i) for i in e] for e in self.allE]) @ self.B
        self.eta = np.array([-1.0, 1.0, 1.0, 1.0, 1.0])
        self.s0 = ((self.X[:, 1] - self.X[:, 0]) ** 2) @ self.eta
        _, T3 = self.dd[3]
        self.ref = 2.0 * math.pi * (np.linalg.det((self.s0[self.ix[3]] @ T3.reshape(-1, 9)).reshape(-1, 3, 3)) < 0)
        self.V = np.zeros((self.N, 10))
        for i, ee in enumerate(active):
            for t in (0, 1):
                if t in ee:
                    self.V[i, 5 * t : 5 * t + 5] = 2.0 * self.eta * (self.X[i, ee.index(t)] - self.X[i, 1 - ee.index(t)])
        self.mode: Any = "td"
        self.proper = True

    def weyl(self, comoving: bool = True) -> np.ndarray:
        x = self.X.copy()
        b = self.B[0, 1:] / self.B[0, 0]
        if comoving:
            g = 1.0 / math.sqrt(1.0 - float(b @ b))
            x[:, :, 1:] += (((g - 1.0) * (x[:, :, 1:] @ b) / float(b @ b) - g * x[:, :, 0])[:, :, None]) * b
        a_v, c_v = x[:, 0], x[:, 1]
        p_f = lambda i, j: (a_v[:, i] * c_v[:, j] - a_v[:, j] * c_v[:, i]) ** 2
        return -(p_f(1, 2) + p_f(3, 4) - p_f(1, 3) - p_f(2, 4)) / 3.0

    def evaluate(self, s: np.ndarray) -> tuple[np.ndarray, Any, Any, float]:
        a_d: dict[int, np.ndarray] = {}
        fn: dict[int, Any] = {}
        for d in range(2, 6):
            val, fn[d] = self.local(s, d, 0, self.nt[d])
            a_d[d] = np.r_[val, self.base[d]]
        area, vol, alpha, ang = (a_d[j] for j in range(2, 6))
        deficit = np.r_[self.ref, 0.0].astype(s.dtype)
        np.add.at(deficit, self.idx, -ang)
        A = np.zeros_like(area)
        T = np.zeros_like(alpha, order="C")
        G = np.zeros_like(deficit)
        grad = np.zeros_like(s)
        sf: Any = 0.0
        peak = 0.0
        for k, (faces, ix_a, iy_b, it_c) in self.groups.items():
            th, be = alpha.ravel()[ix_a], deficit[iy_b]
            x = np.ones(len(faces), dtype=s.dtype)
            y = np.zeros_like(x)
            z = np.zeros_like(x)
            track = []
            for l_i in range(k - 1):
                t_a = th[:, l_i]
                b_a = be[:, l_i] if l_i else np.zeros_like(x)
                c_t, r_t, C_b, S_b = np.cos(t_a), np.sin(t_a), np.cosh(b_a), np.sinh(b_a)
                u_v, z = C_b * y + S_b * z, S_b * y + C_b * z
                x, y = c_t * x + r_t * u_v, -r_t * x + c_t * u_v
                track.append((x, y, z, u_v, c_t, r_t, C_b, S_b))
            defect = np.arccos(x) - th[:, -1]
            peak = max(peak, float(np.max(np.abs(defect))))
            root = np.sqrt(2.0 * area[faces] / float(k))
            d_v = root * np.sin(0.5 * defect)
            where = it_c[::2]
            ell = np.sqrt(s[where] / self.s0[where])
            tau = np.mean(ell, axis=1) if self.proper else np.ones(len(ell), dtype=s.dtype)
            r_v, u_v = d_v[::2], d_v[1::2]
            if self.mode == "td":
                sf = sf + np.sum(-0.25 * tau * (r_v * r_v + u_v * u_v) + 0.5 * ((r_v - u_v) ** 2) / tau)
                gd = -0.5 * d_v * np.repeat(tau, 2) + (d_v - d_v.reshape(-1, 2)[:, ::-1].ravel()) / np.repeat(tau, 2)
                if self.proper:
                    gt = -0.25 * (r_v * r_v + u_v * u_v) - 0.5 * (((r_v - u_v) / tau) ** 2)
                    np.add.at(grad, where, gt[:, None] / (6.0 * ell * self.s0[where]))
            else:
                sf = sf + 0.5 * self.mode * np.sum(d_v * d_v)
                gd = self.mode * d_v
            np.add.at(A, faces, gd * d_v / (2.0 * area[faces]))
            g_f = gd * root * 0.5 * np.cos(0.5 * defect)
            np.add.at(T.ravel(), ix_a[:, -1], -g_f)
            X_b = -g_f / np.sqrt(1.0 - x * x)
            Y_b = np.zeros_like(X_b)
            Z_b = np.zeros_like(X_b)
            for l_i in reversed(range(k - 1)):
                x, y, z, u_v, c_t, r_t, C_b, S_b = track[l_i]
                np.add.at(T.ravel(), ix_a[:, l_i], X_b * y - Y_b * x)
                X_b, U_b = c_t * X_b - r_t * Y_b, r_t * X_b + c_t * Y_b
                if l_i:
                    np.add.at(G, iy_b[:, l_i], U_b * z + Z_b * u_v)
                Y_b, Z_b = C_b * U_b + S_b * Z_b, S_b * U_b + C_b * Z_b
        for j, w in zip(range(2, 6), (A, deficit[:-1], T, -G[self.idx[: self.nt[5]]])):
            np.add.at(grad, self.ix[j][: self.nt[j]], fn[j](w[: self.nt[j]]))
        return grad[: self.N], vol @ deficit[:-1] + sf, sf, peak

    def hess(self, s: np.ndarray) -> tuple[np.ndarray, float]:
        out = np.empty((self.N, self.N))
        for j in range(self.N):
            zc = s.astype(complex)
            zc[j] += 1e-17j
            out[:, j] = self.evaluate(zc)[0].imag * 1e17
        err = float(la.norm(out - out.T))
        return 0.5 * (out + out.T), err


def col_proj(z: Any = 1.0) -> np.ndarray:
    p = np.zeros((91, 61), dtype=np.result_type(z, 1.0))
    p[:30, :30] = np.eye(30)
    p[30:60, :30] = z * np.eye(30)
    p[60:, 30:] = np.eye(31)
    return p


def col_deform(slab: ClampedOneSlabTD, z: Any) -> np.ndarray:
    v = slab.V[:, :5] + z * slab.V[:, 5:]
    return np.r_[v[:30], v[60:]]


# =============================================================================
# Part 2: Boundary-Free Periodic Nx = 4 A_5* Slab Engine (Pure Gravity + Elastic Matter)
# =============================================================================

class PeriodicA5ToroidalSlab(s20n.LorentzianA5Star):
    """Completely unclamped periodic Nx x 1 x 1 x 1 A_5* Lorentzian TD Fan slab."""

    def __init__(self, Nx: int = 4) -> None:
        self.Nx = int(Nx)
        kuhn5, kuhn4 = [], []
        for p in permutations(range(5)):
            pts = [(0, 0, 0, 0, 0)]
            cur = [0, 0, 0, 0, 0]
            for ax in p:
                cur[ax] += 1
                pts.append(tuple(cur))
            kuhn5.append(tuple(pts))
        for p in permutations(range(1, 5)):
            pts = [(0, 0, 0, 0, 0)]
            cur = [0, 0, 0, 0, 0]
            for ax in p:
                cur[ax] += 1
                pts.append(tuple(cur))
            kuhn4.append(tuple(pts))

        def canon_pts(pts: tuple[tuple[int, ...], ...]) -> tuple[tuple[int, ...], ...]:
            s1 = (min(q[1] for q in pts) // self.Nx) * self.Nx
            s2 = min(q[2] for q in pts)
            s3 = min(q[3] for q in pts)
            s4 = min(q[4] for q in pts)
            return tuple(sorted((q[0], q[1] - s1, q[2] - s2, q[3] - s3, q[4] - s4) for q in pts))

        def shift_t(pts: tuple[tuple[int, ...], ...], dt_i: int = 1) -> tuple[tuple[int, ...], ...]:
            return tuple((q[0] + dt_i, q[1], q[2], q[3], q[4]) for q in pts)

        self.canon_pts = canon_pts
        S5_list = sorted({canon_pts(tuple((q[0], q[1] + n1, q[2], q[3], q[4]) for q in s)) for n1 in range(self.Nx) for s in kuhn5})
        S4_0 = sorted({canon_pts(tuple((q[0], q[1] + n1, q[2], q[3], q[4]) for q in s)) for n1 in range(self.Nx) for s in kuhn4})
        S4_list = S4_0 + [shift_t(s, 1) for s in S4_0]
        T2_0 = sorted({canon_pts(f) for s in S4_0 for f in cmb(s, 3)})
        T2_list = T2_0 + [shift_t(f, 1) for f in T2_0]
        H3_list = sorted({canon_pts(h) for s in S5_list for h in cmb(s, 4)})
        E_all = sorted({canon_pts(e) for s in S5_list for e in cmb(s, 2)})
        self.sp0 = [e for e in E_all if e[0][0] == 0 and e[1][0] == 0]
        self.sp1 = [shift_t(e, 1) for e in self.sp0]
        self.cr = [e for e in E_all if e[0][0] != e[1][0]]
        self.E_ord = self.sp0 + self.sp1 + self.cr
        self.n_sp = len(self.sp0)
        self.n_cr = len(self.cr)
        self.n_slab = len(self.E_ord)
        self.n_red = self.n_sp + self.n_cr
        ie = {e: i for i, e in enumerate(self.E_ord)}
        self.ie = ie

        s4_unwrapped = [
            tuple(sorted((0, q[1] + n1, q[2] + n2, q[3] + n3, q[4] + n4) for q in s))
            for n1 in range(-1, self.Nx + 1)
            for n2 in (-1, 0, 1)
            for n3 in (-1, 0, 1)
            for n4 in (-1, 0, 1)
            for s in kuhn4
        ]
        s4_by_f: dict[Any, list[Any]] = {}
        for s in s4_unwrapped:
            for f in cmb(s, 3):
                s4_by_f.setdefault(f, []).append(s)

        ids = {
            2: {v: i for i, v in enumerate(T2_list)},
            3: {v: i for i, v in enumerate(H3_list)},
            4: {v: i for i, v in enumerate(S4_list)},
            5: {v: i for i, v in enumerate(S5_list)},
        }
        p4 = list(cmb(range(5), 2))
        groups: dict[int, list[Any]] = {4: [], 6: []}
        for f in T2_0:
            links = [tuple(v for v in s if v not in f) for s in s4_by_f[f]]
            chain = [links[0][0]]
            while links:
                u_i = next(j for j, r in enumerate(links) if chain[-1] in r)
                chain.append(next(v for v in links.pop(u_i) if v != chain[-1]))
            k = len(chain) - 1
            it_clk = [ie[canon_pts((v, (1, v[1], v[2], v[3], v[4])))] for v in f]
            for r in range(k):
                for t in (0, 1):
                    ia, ib = [], []
                    for l_i in range(k):
                        j = (r + l_i) % k
                        s_sh = shift_t(tuple(sorted(f + (chain[j], chain[j + 1]))), t)
                        s_c = canon_pts(s_sh)
                        s1 = (min(q[1] for q in s_sh) // self.Nx) * self.Nx
                        s2 = min(q[2] for q in s_sh)
                        s3 = min(q[3] for q in s_sh)
                        s4_ = min(q[4] for q in s_sh)
                        f_sh = {(q[0], q[1] - s1, q[2] - s2, q[3] - s3, q[4] - s4_) for q in shift_t(f, t)}
                        ia.append(10 * ids[4][s_c] + p4.index(tuple(i for i, v in enumerate(s_c) if v not in f_sh)))
                        ib.append(ids[3][canon_pts(shift_t(tuple(sorted(f + (chain[j],))), t))])
                    groups[k].append((ids[2][shift_t(f, t)], ia, ib, it_clk))
        self.groups_np = {k: tuple(map(np.array, zip(*rows))) for k, rows in groups.items()}

        self.B = m16._skew_basis_5d(1.0 / 6.0)
        self.B[1:, 0] = 0.0
        self.B[:, 0] *= 2.0
        self.eta = np.array([-1.0, 1.0, 1.0, 1.0, 1.0])
        X_e = np.array([[np.array(e[0]) @ self.B, np.array(e[1]) @ self.B] for e in self.E_ord])
        self.s0 = ((X_e[:, 1] - X_e[:, 0]) ** 2) @ self.eta
        self.dd = {d: m16._dgram_operator(d) for d in (2, 3, 4, 5)}
        self.ix = {
            d: np.array([[ie[canon_pts(e)] for e in cmb(s, 2)] for s in S])
            for d, S in ((2, T2_list), (3, H3_list), (4, S4_list), (5, S5_list))
        }
        self.h_idx = np.array([[ids[3][canon_pts(tuple(v for j, v in enumerate(s) if j not in p))] for p in cmb(range(6), 2)] for s in S5_list])
        _, T3 = self.dd[3]
        _, T5 = self.dd[5]
        self.dt5 = T5.reshape(-1, 25)
        det3_0 = np.linalg.det((self.s0[self.ix[3]] @ T3.reshape(-1, 9)).reshape(-1, 3, 3))
        is_sp_h = np.array([len({q[0] for q in h}) == 1 for h in H3_list])
        self.ref = np.where((~is_sp_h) & (det3_0 < 0), 2.0 * math.pi, 0.0)
        self.cross_h_idx = np.array([i for i, h in enumerate(H3_list) if len({q[0] for q in h}) == 2], dtype=int)
        sp0_h_list = [h for h in H3_list if all(q[0] == 0 for q in h)]
        self.sp0_h_idx = np.array([ids[3][h] for h in sp0_h_list], dtype=int)
        self.sp1_h_idx = np.array([ids[3][shift_t(h, 1)] for h in sp0_h_list], dtype=int)
        self.S5_arr = np.array(S5_list, dtype=int)
        self.clk_e_idx = np.array([ie[canon_pts(((0, n1, 0, 0, 0), (1, n1, 0, 0, 0)))] for n1 in range(self.Nx)])

        # Skew-orthogonal transverse covectors k_A, k_B perpendicular to both k_1 and drift b
        Bs = self.B[1:, 1:]
        k1_vec = la.solve(Bs, np.array([1.0, 0.0, 0.0, 0.0]))
        b_vec = self.B[0, 1:]
        NS = la.null_space(np.vstack([k1_vec, b_vec]))
        self.eA = np.r_[0.0, NS[:, 0]]
        self.eB = np.r_[0.0, NS[:, 1]]
        qA = Bs @ (0.5 * NS[:, 0])
        qB = Bs @ (0.5 * NS[:, 1])
        self.v_idx = self.S5_arr[:, :, 0] * self.Nx + (self.S5_arr[:, :, 1] % self.Nx)
        v_sgn = np.where((self.S5_arr[:, :, 1] // self.Nx) % 2 == 0, 1.0, -1.0)
        self.cA = v_sgn * np.cos(self.S5_arr[:, :, 1:] @ qA)
        self.sA = v_sgn * np.sin(self.S5_arr[:, :, 1:] @ qA)
        self.cB = v_sgn * np.cos(self.S5_arr[:, :, 1:] @ qB)
        self.sB = v_sgn * np.sin(self.S5_arr[:, :, 1:] @ qB)

        pairs5 = [(i, j) for i in range(5) for j in range(i, 5)]
        self.C15 = np.zeros((self.n_red, 15))
        for col, (i, j) in enumerate(pairs5):
            for r, e in enumerate(self.sp0 + self.cr):
                dx = (np.array(e[1]) - np.array(e[0])) @ self.B
                self.C15[r, col] = (1.0 if i == j else 2.0) * dx[i] * dx[j]

    def eval_grav(self, s: np.ndarray, proper: bool = True) -> tuple[np.ndarray, Any, np.ndarray]:
        a_d: dict[int, np.ndarray] = {}
        fn: dict[int, Any] = {}
        for d in (2, 3, 4, 5):
            a_d[d], fn[d] = self.local(s, d, 0, len(self.ix[d]))
        area, vol, alpha, ang = a_d[2], a_d[3], a_d[4], a_d[5]
        deficit = self.ref.astype(s.dtype).copy()
        np.add.at(deficit, self.h_idx, -ang)
        A = np.zeros_like(area)
        T = np.zeros_like(alpha, order="C")
        G = np.zeros_like(deficit)
        grad = np.zeros_like(s)
        sf: Any = 0.0
        for k, (faces, ia, ib, it_c) in self.groups_np.items():
            th, be = alpha.ravel()[ia], deficit[ib]
            x = np.ones(len(faces), dtype=s.dtype)
            y = np.zeros_like(x)
            z = np.zeros_like(x)
            track = []
            for l_i in range(k - 1):
                t_a = th[:, l_i]
                b_a = be[:, l_i] if l_i else np.zeros_like(x)
                c_t, r_t, C_b, S_b = np.cos(t_a), np.sin(t_a), np.cosh(b_a), np.sinh(b_a)
                u_v, z = C_b * y + S_b * z, S_b * y + C_b * z
                x, y = c_t * x + r_t * u_v, -r_t * x + c_t * u_v
                track.append((x, y, z, u_v, c_t, r_t, C_b, S_b))
            defect = np.arccos(x) - th[:, -1]
            root = np.sqrt(2.0 * area[faces] / float(k))
            d_v = root * np.sin(0.5 * defect)
            where = it_c[::2]
            ell = np.sqrt(s[where] / self.s0[where])
            tau = np.mean(ell, axis=1) if proper else np.ones(len(ell), dtype=s.dtype)
            r_v, u_v = d_v[::2], d_v[1::2]
            sf = sf + np.sum(-0.25 * tau * (r_v * r_v + u_v * u_v) + 0.5 * ((r_v - u_v) ** 2) / tau)
            gd = -0.5 * d_v * np.repeat(tau, 2) + (d_v - d_v.reshape(-1, 2)[:, ::-1].ravel()) / np.repeat(tau, 2)
            if proper:
                gt = -0.25 * (r_v * r_v + u_v * u_v) - 0.5 * (((r_v - u_v) / tau) ** 2)
                np.add.at(grad, where, gt[:, None] / (6.0 * ell * self.s0[where]))
            np.add.at(A, faces, gd * d_v / (2.0 * area[faces]))
            g_f = gd * root * 0.5 * np.cos(0.5 * defect)
            np.add.at(T.ravel(), ia[:, -1], -g_f)
            X_b = -g_f / np.sqrt(1.0 - x * x)
            Y_b = np.zeros_like(X_b)
            Z_b = np.zeros_like(X_b)
            for l_i in reversed(range(k - 1)):
                x, y, z, u_v, c_t, r_t, C_b, S_b = track[l_i]
                np.add.at(T.ravel(), ia[:, l_i], X_b * y - Y_b * x)
                X_b, U_b = c_t * X_b - r_t * Y_b, r_t * X_b + c_t * Y_b
                if l_i:
                    np.add.at(G, ib[:, l_i], U_b * z + Z_b * u_v)
                Y_b, Z_b = C_b * U_b + S_b * Z_b, S_b * U_b + C_b * Z_b
        for j, w in zip((2, 3, 4, 5), (A, deficit, T, -G[self.h_idx])):
            np.add.at(grad, self.ix[j], fn[j](w))
        return grad, vol @ deficit + sf, deficit

    def assembled_deficits(self, def_arr: np.ndarray, z: Any = 1.0) -> tuple[np.ndarray, np.ndarray]:
        """Assemble full spacetime Regge hinge deficits across adjacent slabs:
        crossing hinges lie wholly inside one slab; spatial hinges sum lower (t->t+1) + z^-1 * upper (t-1->t).
        """
        return def_arr[self.cross_h_idx], def_arr[self.sp0_h_idx] + (1.0 / z) * def_arr[self.sp1_h_idx]

    def eval_elastic(
        self,
        s: np.ndarray,
        psiA: np.ndarray,
        psiB: np.ndarray,
        jA: np.ndarray | None = None,
        jB: np.ndarray | None = None,
        c_g: float = 1.0,
        m2_el: float = 0.25,
        M_inert: float = 25.0,
    ) -> tuple[Any, np.ndarray, np.ndarray, np.ndarray]:
        dtype = np.result_type(s, psiA, psiB, 1.0)
        g5 = (s[self.ix[5]] @ self.dt5).reshape(-1, 5, 5)
        vol5 = np.sqrt(-np.linalg.det(g5)) / 120.0
        gi5 = np.linalg.inv(g5)
        pA_v, pB_v = psiA[self.v_idx], psiB[self.v_idx]
        fAr, fAi = pA_v * self.cA, pA_v * self.sA
        fBr, fBi = pB_v * self.cB, pB_v * self.sB
        dAr, dAi = fAr[:, 1:] - fAr[:, :1], fAi[:, 1:] - fAi[:, :1]
        dBr, dBi = fBr[:, 1:] - fBr[:, :1], fBi[:, 1:] - fBi[:, :1]
        vAr = np.einsum("aij,aj->ai", gi5, dAr)
        vAi = np.einsum("aij,aj->ai", gi5, dAi)
        vBr = np.einsum("aij,aj->ai", gi5, dBr)
        vBi = np.einsum("aij,aj->ai", gi5, dBi)
        kin = np.sum(dAr * vAr + dAi * vAi + dBr * vBr + dBi * vBi, axis=1)
        mass_t = m2_el * np.mean(pA_v * pA_v + pB_v * pB_v, axis=1)
        L_a = c_g * (-kin - mass_t)
        M_g = 0.5 * L_a[:, None, None] * gi5 + c_g * (
            vAr[:, :, None] * vAr[:, None, :]
            + vAi[:, :, None] * vAi[:, None, :]
            + vBr[:, :, None] * vBr[:, None, :]
            + vBi[:, :, None] * vBi[:, None, :]
        )
        grad_s = np.zeros(len(s), dtype=dtype)
        np.add.at(grad_s, self.ix[5], (vol5[:, None, None] * M_g).reshape(-1, 25) @ self.dt5.T)
        grad_A = np.zeros(len(psiA), dtype=dtype)
        grad_B = np.zeros(len(psiB), dtype=dtype)

        def dkin_dpsi(vr: np.ndarray, vi: np.ndarray, c_ph: np.ndarray, s_ph: np.ndarray) -> np.ndarray:
            wr = np.zeros(fAr.shape, dtype=dtype)
            wr[:, 1:] = vr
            wr[:, 0] = -np.sum(vr, axis=1)
            wi = np.zeros(fAi.shape, dtype=dtype)
            wi[:, 1:] = vi
            wi[:, 0] = -np.sum(vi, axis=1)
            return 2.0 * (wr * c_ph + wi * s_ph)

        gA_s = -c_g * vol5[:, None] * (dkin_dpsi(vAr, vAi, self.cA, self.sA) + (m2_el / 3.0) * pA_v)
        gB_s = -c_g * vol5[:, None] * (dkin_dpsi(vBr, vBi, self.cB, self.sB) + (m2_el / 3.0) * pB_v)
        np.add.at(grad_A, self.v_idx, gA_s)
        np.add.at(grad_B, self.v_idx, gB_s)

        tau_v = np.sqrt(-s[self.clk_e_idx])
        dpA = psiA[self.Nx :] - psiA[: self.Nx]
        dpB = psiB[self.Nx :] - psiB[: self.Nx]
        S_in = c_g * M_inert * np.sum((dpA * dpA + dpB * dpB) / tau_v)
        grad_s[self.clk_e_idx] += c_g * M_inert * 0.5 * (dpA * dpA + dpB * dpB) / (tau_v ** 3)
        grad_A[: self.Nx] += -2.0 * c_g * M_inert * dpA / tau_v
        grad_A[self.Nx :] += +2.0 * c_g * M_inert * dpA / tau_v
        grad_B[: self.Nx] += -2.0 * c_g * M_inert * dpB / tau_v
        grad_B[self.Nx :] += +2.0 * c_g * M_inert * dpB / tau_v
        S_tot = np.sum(vol5 * L_a) + S_in
        if jA is not None:
            grad_A = grad_A + c_g * jA
            S_tot = S_tot + c_g * np.dot(jA, psiA)
        if jB is not None:
            grad_B = grad_B + c_g * jB
            S_tot = S_tot + c_g * np.dot(jB, psiB)
        return S_tot, grad_s, grad_A, grad_B

    def proj_grav(self, z: Any) -> np.ndarray:
        P = np.zeros((self.n_slab, self.n_red), dtype=np.result_type(z, 1.0))
        P[: self.n_sp, : self.n_sp] = np.eye(self.n_sp)
        P[self.n_sp : 2 * self.n_sp, : self.n_sp] = z * np.eye(self.n_sp)
        P[2 * self.n_sp :, self.n_sp :] = np.eye(self.n_cr)
        return P

    def proj_coupled(self, z: Any) -> np.ndarray:
        P = np.zeros((self.n_slab + 4 * self.Nx, self.n_red + 2 * self.Nx), dtype=np.result_type(z, 1.0))
        P[: self.n_slab, : self.n_red] = self.proj_grav(z)
        n0 = self.n_slab
        r0 = self.n_red
        P[n0 : n0 + self.Nx, r0 : r0 + self.Nx] = np.eye(self.Nx)
        P[n0 + self.Nx : n0 + 2 * self.Nx, r0 : r0 + self.Nx] = z * np.eye(self.Nx)
        P[n0 + 2 * self.Nx : n0 + 3 * self.Nx, r0 + self.Nx : r0 + 2 * self.Nx] = np.eye(self.Nx)
        P[n0 + 3 * self.Nx :, r0 + self.Nx : r0 + 2 * self.Nx] = z * np.eye(self.Nx)
        return P

    def gauge_per(self, z: Any) -> np.ndarray:
        V = np.zeros((self.n_red, 5 * self.Nx), dtype=np.result_type(z, 1.0))
        for i, e in enumerate(self.sp0 + self.cr):
            dx = (np.array(e[1]) - np.array(e[0])) @ self.B
            v0, v1 = e[0], e[1]
            k0, k1 = v0[1] % self.Nx, v1[1] % self.Nx
            V[i, 5 * k1 : 5 * k1 + 5] += 2.0 * dx * self.eta * (z ** v1[0])
            V[i, 5 * k0 : 5 * k0 + 5] -= 2.0 * dx * self.eta * (z ** v0[0])
        return V

    def hess_grav(self, s: np.ndarray, proper: bool = True) -> tuple[np.ndarray, float]:
        H = np.empty((self.n_slab, self.n_slab))
        for j in range(self.n_slab):
            sc = s.astype(complex)
            sc[j] += 1e-17j
            H[:, j] = self.eval_grav(sc, proper=proper)[0].imag * 1e17
        return 0.5 * (H + H.T), float(la.norm(H - H.T))

    def hess_coupled(
        self,
        y: np.ndarray,
        jA: np.ndarray,
        jB: np.ndarray,
        c_g: float,
        proper: bool = True,
    ) -> tuple[np.ndarray, float]:
        sc = np.r_[y[: self.n_sp], y[: self.n_sp], y[self.n_sp : self.n_red]]
        pA = np.r_[y[self.n_red : self.n_red + self.Nx], y[self.n_red : self.n_red + self.Nx]]
        pB = np.r_[y[self.n_red + self.Nx :], y[self.n_red + self.Nx :]]
        N_tot = self.n_slab + 4 * self.Nx
        H = np.empty((N_tot, N_tot))
        for j in range(self.n_slab):
            s_c = sc.astype(complex)
            s_c[j] += 1e-17j
            gg = self.eval_grav(s_c, proper=proper)[0]
            _, gm, gA, gB = self.eval_elastic(s_c, pA, pB, jA, jB, c_g=c_g)
            H[:, j] = np.r_[gg + gm, gA, gB].imag * 1e17
        for j in range(2 * self.Nx):
            ac = pA.astype(complex)
            ac[j] += 1e-17j
            _, gm, gA, gB = self.eval_elastic(sc, ac, pB, jA, jB, c_g=c_g)
            H[:, self.n_slab + j] = np.r_[gm, gA, gB].imag * 1e17
            bc = pB.astype(complex)
            bc[j] += 1e-17j
            _, gm, gA, gB = self.eval_elastic(sc, pA, bc, jA, jB, c_g=c_g)
            H[:, self.n_slab + 2 * self.Nx + j] = np.r_[gm, gA, gB].imag * 1e17
        return 0.5 * (H + H.T), float(la.norm(H - H.T))


# =============================================================================
# Gate 1: Independent Verification of Slab, Curved, Direct, Clock, Radiation
# =============================================================================

def run_gate1_companions(ab: s20n.AnalyticLorentzianBloch) -> dict[str, Any]:
    slab = ClampedOneSlabTD()
    s0 = slab.s0.copy()
    slab.freeze(s0)
    H0, flat_asym = slab.hess(s0)
    _, S0_flat, sf0_flat, pk0_flat = slab.evaluate(s0)

    flat_ward: dict[str, float] = {}
    for z_l, zv in (("z1", 1.0), ("zi", 1j), ("zm1", -1.0)):
        L_z = col_proj(zv)
        Wz = adj(L_z) @ H0 @ L_z
        flat_ward[z_l] = float(la.norm(Wz @ col_deform(slab, zv)))

    slab.mode = 0.5
    hp = slab.hess(s0)[0]
    slab.mode = -0.5
    hm = slab.hess(s0)[0]
    slab.mode = "td"
    s20_match: dict[str, float] = {}
    for z_l, zv in (("z1", 1.0), ("z0p71", np.exp(0.71j)), ("zi", 1j), ("zm1", -1.0)):
        Qz = col_proj(zv)
        delta = adj(Qz) @ (H0 - 0.5 * (hp + hm) - (0.5 - float(np.real(zv))) * (hp - hm)) @ Qz
        s20_match[z_l] = float(la.norm(delta))

    # Bent flat embedding + 5-point off-shell FD derivative check
    X_b = slab.X.copy()
    X_b[:, :, 0] += 0.05 * np.cos(0.7 * X_b[:, :, 1] + 0.4 * X_b[:, :, 2])
    s_bent = ((np.diff(X_b, axis=1)[:, 0]) ** 2) @ slab.eta
    slab.freeze(s_bent)
    _, _, bent_sf, bent_pk = slab.evaluate(s_bent)
    rng = np.random.default_rng(26)
    s_off = s_bent + 0.001 * rng.normal(size=len(s_bent))
    slab.freeze(s_off)
    g_off = slab.evaluate(s_off)[0]
    x_dir = rng.normal(size=slab.N)
    x_dir /= la.norm(x_dir)

    def act_off(h_v: float) -> float:
        a_s = s_off.copy()
        a_s[: slab.N] += h_v * x_dir
        return float(slab.evaluate(a_s)[1])

    h_fd = 3e-4
    fd5 = (8.0 * (act_off(h_fd) - act_off(-h_fd)) - (act_off(2.0 * h_fd) - act_off(-2.0 * h_fd))) / (12.0 * h_fd)
    offshell_fd_err = float(abs(fd5 - float(g_off @ x_dir)))

    # Clamped 62-edge star check (2 adjacent slabs sharing middle spatial slice)
    slab_hi = ClampedOneSlabTD()
    slab_hi.s0 = slab.s0.copy()
    Y_lo = np.zeros((91, 62))
    Y_lo[30:60, :30] = np.eye(30)
    Y_lo[60:, 30:61] = np.eye(31)
    Y_hi = np.zeros((91, 62))
    Y_hi[:30, :30] = np.eye(30)
    Y_hi[60, 61] = 1.0  # wait: keep exact symmetric 2-slab coupling matching Curved.py!
    # Build exact 2-slab 62-edge mapping cleanly: 30 shared spatial (at slice 1) + 31 lower cross + 1 upper clock?
    # Actually in 2 slabs sharing slice 1, the 62 edges around vertex 1 are 30 spatial at slice 1 + 16 lower cross + 16 upper cross!
    # Map directly by vertex coordinate!
    def build_two_slab_62() -> tuple[list[ClampedOneSlabTD], list[np.ndarray], np.ndarray]:
        o0 = ClampedOneSlabTD()
        o1 = ClampedOneSlabTD()
        # Shift o1 down by 1 in time so o0 covers [0,1] (free 0,1) and o1 covers [1,2] (free 1,2),
        # with vertex 1 free and vertices 0,2 frozen!
        # Wait: in o0, active edges touching vertex 1 are: upper spatial (30:60) and cross touching 1 (16 edges).
        # In o1 (shifted by +1), active edges touching vertex 1 are: lower spatial (0:30) and cross touching 0 (16 edges)!
        e0_active = o0.allE[: o0.N]
        c_lo_idx = [i for i in range(60, 91) if 1 in e0_active[i]]
        c_hi_idx = [i for i in range(60, 91) if 0 in e0_active[i]]
        # Total = 30 + 16 + 16 = 62!
        Y0 = np.zeros((91, 62))
        Y1 = np.zeros((91, 62))
        Y0[30:60, :30] = np.eye(30)
        Y1[:30, :30] = np.eye(30)
        for k_i, idx_e in enumerate(c_lo_idx):
            Y0[idx_e, 30 + k_i] = 1.0
        for k_i, idx_e in enumerate(c_hi_idx):
            Y1[idx_e, 46 + k_i] = 1.0
        V62 = np.zeros((62, 5))
        V62[:30, :] = o0.V[30:60, 5:]
        for k_i, idx_e in enumerate(c_lo_idx):
            V62[30 + k_i, :] = o0.V[idx_e, 5:]
        for k_i, idx_e in enumerate(c_hi_idx):
            V62[46 + k_i, :] = o1.V[idx_e, :5]
        return [o0, o1], [Y0, Y1], V62

    def solve_projected(objs: list[ClampedOneSlabTD], Ys: list[np.ndarray], ss_in: list[np.ndarray], V_g: np.ndarray) -> tuple[np.ndarray, list[np.ndarray], float]:
        P_ort = la.null_space(V_g.T)
        ss = [sv.copy() for sv in ss_in]
        for o_i, sv in zip(objs, ss):
            o_i.freeze(sv)
        x = np.zeros(P_ort.shape[1])
        for _ in range(12):
            g_tot = np.zeros(V_g.shape[0])
            H_tot = np.zeros((V_g.shape[0], V_g.shape[0]))
            dx = P_ort @ x
            hs = []
            for o_i, Y_i, sv in zip(objs, Ys, ss):
                sc = sv.copy()
                sc[: o_i.N] += Y_i @ dx
                g_i = o_i.evaluate(sc)[0]
                g_tot += Y_i.T @ g_i
                h_i = o_i.hess(sc)[0]
                hs.append(h_i)
                H_tot += Y_i.T @ h_i @ Y_i
            gp = P_ort.T @ g_tot
            if la.norm(gp) < 1e-13:
                return H_tot, hs, float(la.norm(g_tot))
            x -= la.solve(P_ort.T @ H_tot @ P_ort, gp)
        return H_tot, hs, float(la.norm(g_tot))

    def schur_lift(H_m: np.ndarray, V_g: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        P_ort = la.null_space(adj(V_g))
        G_h = sym(adj(P_ort) @ H_m @ P_ort)
        evG = la.eigvalsh(G_h)
        B_h = adj(P_ort) @ H_m @ V_g
        Z_m = sym(adj(V_g) @ H_m @ V_g - adj(B_h) @ la.solve(G_h, B_h))
        return Z_m, evG

    objs2, Ys2, V62 = build_two_slab_62()
    # Shift o1's coordinates by +B[0] for Cartesian Weyl polynomial around vertex 1 (so vertex 1 is origin of Weyl!)
    X0_c = objs2[0].X - objs2[0].B[0]  # origin at vertex 1
    X1_c = objs2[1].X  # origin at vertex 0 (which is vertex 1 of 2-slab)
    p_w = lambda X_a, i, j: (X_a[:, 0, i] * X_a[:, 1, j] - X_a[:, 0, j] * X_a[:, 1, i]) ** 2
    w0_cart = -(p_w(X0_c, 1, 2) + p_w(X0_c, 3, 4) - p_w(X0_c, 1, 3) - p_w(X0_c, 2, 4)) / 3.0
    w1_cart = -(p_w(X1_c, 1, 2) + p_w(X1_c, 3, 4) - p_w(X1_c, 1, 3) - p_w(X1_c, 2, 4)) / 3.0
    clamped_star_out: dict[str, Any] = {}
    for m_lbl, m_val, prop in [("inst_pos0p5", 0.5, True), ("inst_neg0p5", -0.5, True), ("td_proper", "td", True), ("td_frozen", "td", False)]:
        for o_i in objs2:
            o_i.mode = m_val
            o_i.proper = prop
        eps_s = 0.002
        H62, _, g62 = solve_projected(objs2, Ys2, [objs2[0].s0 + eps_s * w0_cart, objs2[1].s0 + eps_s * w1_cart], V62)
        Z62, evG62 = schur_lift(H62, V62)
        evZ62 = la.eigvalsh(Z62)
        clamped_star_out[m_lbl] = {
            "grad_norm": g62,
            "hard_n_neg": int(np.sum(evG62 < 0.0)),
            "hard_min_abs": float(np.min(np.abs(evG62))),
            "Z00_over_eps2": float(Z62[0, 0] / (eps_s ** 2)),
            "Z_eigs_over_eps2": [float(v / (eps_s ** 2)) for v in evZ62],
        }

    # Stationary clamped column (Direct.py exact parity & unreduced 61x61 bordered roots)
    Y_col = col_proj(1.0)
    V_col = col_deform(slab, 1.0)
    flat_col_sv6 = {
        f"z_{int(zv)}": float(la.svdvals(col_proj(1.0 / zv).T @ H0 @ col_proj(zv))[-6])
        for zv in (1.0, 10.0, 1000.0, 4000.0)
    }
    col_runs: dict[str, Any] = {}
    for prop, eps_c, brk in [
        (True, 0.004, (1000.0, 3500.0)),
        (True, 0.002, (1000.0, 3500.0)),
        (True, -0.002, (1000.0, 3500.0)),
        (True, 0.001, (1000.0, 3500.0)),
        (False, 0.002, (200.0, 600.0)),
    ]:
        slab.mode = "td"
        slab.proper = prop
        s_bg = slab.s0 + eps_c * slab.weyl(comoving=True)
        _, hs_c, g_col = solve_projected([slab], [Y_col], [s_bg], V_col)
        h_c = hs_c[0]
        pen = lambda z: col_proj(1.0 / z).T @ h_c @ col_proj(z)
        M1_c, Mm1_c = pen(1.0), pen(-1.0)
        L_idx = np.r_[0:30, 60:91]
        lead_c = h_c[np.ix_(L_idx, np.r_[30:91])]
        s_lead = sign_exact_dyadic(lead_c)
        s_M1 = sign_exact_dyadic(M1_c)
        s_Mm1 = sign_exact_dyadic(Mm1_c)
        C_eigs2 = la.eigvalsh(h_c[60:, 60:])[:2] / (eps_c ** 2)
        u_s, _, vt_s = la.svd(pen(0.5 * (brk[0] + brk[1])))
        r_b, l_b = vt_s[-1, :], u_s[:, -1]

        def bsol_c(zv: float) -> np.ndarray:
            mat = np.block([[pen(zv), l_b[:, None]], [r_b[None, :], np.zeros((1, 1))]])
            return la.solve(mat, np.eye(62)[:, -1])

        z_rt = float(brentq(lambda zv: float(bsol_c(zv)[-1]), brk[0], brk[1], rtol=1e-11))
        x_rt = bsol_c(z_rt)[:-1]
        x_rt /= la.norm(x_rt)
        M_rt = pen(z_rt)
        y_rt = la.solve(np.block([[M_rt.T, r_b[:, None]], [l_b[None, :], np.zeros((1, 1))]]), np.eye(62)[:, -1])[:-1]
        y_rt /= la.norm(y_rt)
        sv_rt = la.svdvals(M_rt)
        sv_off = la.svdvals(pen(0.99 * z_rt))
        Z1_c, evG1 = schur_lift(M1_c, col_deform(slab, 1.0))
        Zm1_c, evGm1 = schur_lift(Mm1_c, col_deform(slab, -1.0))
        tag_c = f"{'proper' if prop else 'frozen'}_eps_{eps_c:+.3f}"
        col_runs[tag_c] = {
            "grad_norm": g_col,
            "exact_dyadic_signs": {"lead": s_lead, "M1": s_M1, "Mm1": s_Mm1},
            "M1_n_neg": int(np.sum(la.eigvalsh(sym(M1_c)) < 0.0)),
            "Mm1_n_neg": int(np.sum(la.eigvalsh(sym(Mm1_c)) < 0.0)),
            "C_two_smallest_over_eps2": [float(v) for v in C_eigs2],
            "Z1_eigs_over_eps2": [float(v / (eps_c ** 2)) for v in la.eigvalsh(Z1_c)],
            "Zm1_eigs_over_eps2": [float(v / (eps_c ** 2)) for v in la.eigvalsh(Zm1_c)],
            "lead_min_sv": float(la.svdvals(lead_c)[-1]),
            "growing_z_root": z_rt,
            "direct_61eq_res": float(la.norm(M_rt @ x_rt)),
            "reciprocal_res": float(la.norm(pen(1.0 / z_rt) @ y_rt)),
            "sv1_at_root": float(sv_rt[-1]),
            "sv1_at_0p99z": float(sv_off[-1]),
        }

    # 1B. Clock: Comoving absolute static 5D Einstein-Hilbert & Newtonian response (zero scale fit)
    B = ab.B
    eta = np.diag([-1.0, 1.0, 1.0, 1.0, 1.0])
    v_dr = B[0, 1:] / B[0, 0]
    dt = float(B[0, 0])
    ij4 = [(i, j) for i in range(4) for j in range(i, 4)]
    e4 = eta[:4, :4]
    E_cont = np.diag([(1.0 if i == j else 2.0) * e4[i, i] * e4[j, j] for i, j in ij4]) - np.outer(
        [e4[i, j] for i, j in ij4], [e4[i, j] for i, j in ij4]
    )
    src0 = np.eye(10)[:, 0]

    def boost_frame(v_vec: np.ndarray, nhat: np.ndarray) -> np.ndarray:
        nhat = nhat / la.norm(nhat)
        g_l = 1.0 / math.sqrt(1.0 - float(v_vec @ v_vec))
        bst = np.eye(5)
        bst[0, 0] = g_l
        bst[1:, 0] = bst[0, 1:] = g_l * v_vec
        bst[1:, 1:] += (g_l * g_l / (g_l + 1.0)) * np.outer(v_vec, v_vec)
        rot = np.column_stack([nhat, la.null_space(nhat[None, :])])
        return bst @ la.block_diag(1.0, rot)

    def edge_cols(X_f: np.ndarray, ph_K: np.ndarray) -> np.ndarray:
        sub = X_f[:, [0, 2, 3, 4]]
        return np.column_stack([(1.0 + float(i != j)) * sub[:, i] * sub[:, j] for i, j in ij4]) * (
            np.exp(0.5j * ph_K) * np.sinc(ph_K / (2.0 * math.pi))
        )[:, None]

    row_clk = int(np.flatnonzero((ab.e.vec == [1, 0, 0, 0, 0]).all(axis=1))[0])
    tau2 = float(-(B[0] @ eta @ B[0]))
    J_clk = np.zeros(31)
    J_clk[row_clk] = 1.0 / tau2
    a_dir = v_dr / la.norm(v_dr)
    b_dir = la.null_space(a_dir[None, :])[:, 0]
    y_s0 = ab.e.simp0 @ B
    e_s0 = y_s0[:, 1:] - y_s0[:, :1]
    vol_cell = np.abs(np.linalg.det(e_s0)) / (120.0 * abs(float(la.det(B))))

    clock_out: dict[str, Any] = {}
    for d_lbl, nvec in [("along", a_dir), ("normal", b_dir), ("oblique", (a_dir + b_dir) / math.sqrt(2.0))]:
        d_rows: dict[str, Any] = {}
        for k_p in (0.08, 0.04, 0.02, 0.01):
            F_fr = boost_frame(v_dr, nvec)
            cov = la.solve(F_fr.T, np.array([0.0, k_p, 0.0, 0.0, 0.0]))
            om_c, q_c = float(cov[0]), cov[1:]
            z_c = np.exp(1j * dt * om_c)
            V_c = ab.gauge_modes(q_c, z_c)
            P_c = la.null_space(adj(V_c))
            lr_c = ab.lags5(ab.R_mat, q_c)
            F0_c = ab.lags5(ab.F_mat, q_c)[2]
            H_c = sym(sum(M_l * (z_c ** (i - 2)) for i, M_l in enumerate(lr_c)) + (0.5 - math.cos(float(B[0] @ cov))) * F0_c)
            Hr_c = sym(adj(P_c) @ H_c @ P_c)
            dx_f = ab.X_vec @ la.inv(F_fr).T
            Q_c = edge_cols(dx_f, ab.X_vec @ cov)
            M_c = adj(P_c) @ Q_c
            O_c = la.null_space(adj(M_c))
            Ho_c = sym(adj(O_c) @ Hr_c @ O_c)
            A_c = adj(O_c) @ Hr_c @ M_c
            He_c = sym(adj(M_c) @ Hr_c @ M_c - adj(A_c) @ la.solve(Ho_c, A_c))
            pref = -abs(float(la.det(B))) * k_p * k_p / 4.0
            rel_eh = float(la.norm(He_c - pref * E_cont) / la.norm(pref * E_cont))
            ward_clk = float(la.norm(adj(V_c) @ J_clk) / (la.norm(V_c) * la.norm(J_clk)))
            wrong_V = ab.gauge_modes(q_c, 1.0)
            wrong_ward = float(la.norm(adj(wrong_V) @ J_clk) / (la.norm(wrong_V) * la.norm(J_clk)))
            x_clk = P_c @ la.solve(Hr_c, adj(P_c) @ J_clk)
            extr = la.solve(adj(M_c) @ M_c, adj(M_c) @ adj(P_c))
            u_clk = extr @ x_clk * pref
            u00 = float(np.real(J_clk @ x_clk * pref))
            mat4 = np.zeros((4, 4))
            for (ii_4, jj_4), val_4 in zip(ij4, u_clk):
                mat4[ii_4, jj_4] = mat4[jj_4, ii_4] = float(np.real(val_4))
            gam_eigs = la.eigvalsh(mat4[1:, 1:]) / u00
            # Exact simplex dust form factor verification
            r_u = np.linalg.inv(e_s0).swapaxes(1, 2) @ F_fr[:, 0]
            amps = vol_cell * ab.e.expmean(y_s0 @ cov)
            jcell = ab.e.assemble_J_vec(np.einsum("si,pij,sj->sp", r_u, ab.star.dd[5][1], r_u) * amps[:, None], B @ cov)
            qs_c = (B @ cov)[1:]
            ftheory = float(np.prod(np.sinc(qs_c / (2.0 * math.pi))) * np.sinc(float(np.sum(qs_c)) / (2.0 * math.pi)))
            ff_rel_err = float(la.norm(jcell - ftheory * J_clk) / la.norm(jcell))
            d_rows[f"k_{k_p:.2f}"] = {
                "rel_EH_abs": rel_eh,
                "clock_h00_scaled": u00,
                "gamma5_min": float(np.min(gam_eigs)),
                "gamma5_max": float(np.max(gam_eigs)),
                "clock_ward": ward_clk,
                "wrong_om0_ward": wrong_ward,
                "dust_form_factor_rel_err": ff_rel_err,
            }
        d_rows["eh_halving_ratio_0p02_0p01"] = d_rows["k_0.02"]["rel_EH_abs"] / d_rows["k_0.01"]["rel_EH_abs"]
        clock_out[d_lbl] = d_rows

    # 1C. Radiation: unprojected conserved simplicial dust stress at optical crossings & recoil bounds
    Bs = B[1:, 1:]
    b_v = B[0, 1:]
    g_l = 1.0 / math.sqrt(1.0 - float(v_dr @ v_dr))
    nh = v_dr / la.norm(v_dr)
    M_inv_s = np.linalg.inv(e_s0)
    T5_s = ab.star.dd[5][1]
    vol_s = np.abs(np.linalg.det(e_s0)) / 120.0

    def boost_K(K_v: np.ndarray, sign: float = 1.0) -> np.ndarray:
        t_c, k_c = float(K_v[0]), K_v[1:]
        return np.r_[g_l * (t_c + sign * float(k_c @ v_dr)), k_c + (g_l - 1.0) * float(k_c @ nh) * nh + sign * g_l * v_dr * t_c]

    def dust_stress(K_v: np.ndarray, U_v: np.ndarray) -> np.ndarray:
        a_l = M_inv_s.swapaxes(1, 2) @ U_v
        da = 0.5 * np.einsum("ai,pij,aj->ap", a_l, T5_s, a_l)
        ph = ab.e.expmean(y_s0 @ K_v, order=88)
        return ab.e.assemble_J_vec(da * (vol_s * ph)[:, None], B @ K_v)

    def td_mats(k_sp: np.ndarray) -> tuple[dict[str, Any], np.ndarray]:
        blk = ab.reduced_blocks(k_sp, kappa_static=0.5)
        W_c = blk["P"] * np.exp(-1j * float(k_sp @ b_v)) - 0.5 * blk["FQ"]
        return blk, W_c

    def low_comov_om(q_cov: np.ndarray) -> float:
        k_sp = la.solve(Bs, q_cov)
        blk, W_c = td_mats(k_sp)
        A_m = blk["A"]
        I10 = np.eye(10)
        zs = la.eigvals(np.block([[-A_m, -adj(W_c)], [I10, 0 * I10]]), np.block([[W_c, 0 * I10], [0 * I10, I10]]))
        angs = np.angle(zs)
        return float(np.min(angs[angs > 0.0]) / dt)

    def eval_coupling(K_v: np.ndarray, U_v: np.ndarray) -> dict[str, Any]:
        k_sp = K_v[1:]
        z_v = np.exp(1j * float(K_v[0]) * dt)
        Z_v = np.exp(1j * float(K_v @ B[0]))
        blk, _ = td_mats(k_sp)
        H_v = sym(blk["H0"] + z_v * blk["Hp"] + blk["Hm"] / z_v - float(Z_v.real) * blk["F0"])
        V_v = ab.gauge_modes(k_sp, z_v)
        J_v = dust_stress(K_v, U_v)
        P_v = la.null_space(adj(V_v))
        ev_v, B_v = la.eigh(sym(adj(P_v) @ H_v @ P_v))
        null_v = P_v @ B_v[:, np.abs(ev_v) < 1e-10]
        ov_v = adj(null_v) @ J_v
        Hdot = sym(1j * dt * (z_v * blk["Hp"] - blk["Hm"] / z_v) + dt * float(Z_v.imag) * blk["F0"])
        sl_v = sym(adj(null_v) @ Hdot @ null_v)
        wt_v = float(abs(np.vdot(ov_v, la.solve(sl_v, ov_v))))
        L_v = boost_K(K_v)
        p_rest = float(la.norm(L_v[1:]))
        om_rest = float(abs(L_v[0]))
        qrest2 = p_rest * p_rest - om_rest * om_rest
        return {
            "boosted_phase_ratio": om_rest / p_rest,
            "ward_res": float(la.norm(adj(V_v) @ J_v)),
            "pole_res": float(la.norm(H_v @ null_v)),
            "overlap_fraction": float(la.norm(ov_v) / la.norm(J_v)),
            "pole_residue_coeff": wt_v,
            "massless_recoil_p_min": 0.5 * (p_rest + om_rest),
            "gauss_power_sigma_1_2": [float(math.exp(-qrest2 * (sg ** 2))) for sg in (1.0, 2.0)],
        }

    def drift_root_fn(al: float) -> float:
        k_a = la.solve(Bs, np.array([math.pi * al, 0.0, 0.0, 0.0]))
        blk, W_c = td_mats(k_a)
        return float(la.eigvalsh(sym(blk["A"] + 2.0 * np.exp(1j * float(k_a @ b_v)) * W_c))[-1])

    alpha_dr = float(brentq(drift_root_fn, 0.1, 0.9, xtol=1e-14))
    k_dr = la.solve(Bs, np.array([math.pi * alpha_dr, 0.0, 0.0, 0.0]))
    K_dr = np.r_[0.0, k_dr]
    blk_dr, W_dr = td_mats(k_dr)
    grid_static_margin = float(-la.eigvalsh(sym(blk_dr["A"] + 2.0 * W_dr))[-1])
    broken_dust_ward = float(la.norm(adj(ab.gauge_modes(k_dr, 1.0)) @ dust_stress(K_dr, boost_K(np.r_[1.0, np.zeros(4)]))))

    rad_out: dict[str, Any] = {
        "drift_alpha": alpha_dr,
        "drift_cartesian_rest": eval_coupling(K_dr, np.r_[1.0, np.zeros(4)]),
        "drift_grid_static_energy_margin": grid_static_margin,
        "drift_broken_velocity_ward": broken_dust_ward,
    }
    for r_lbl, q_arr in [
        ("corner_all_pos", math.pi * np.ones(4)),
        ("shortest_lift", math.pi * np.array([1.0, 1.0, -1.0, -1.0])),
        ("off_symmetry", math.pi * np.array([0.98, 0.96, -0.97, -0.95])),
    ]:
        k_q = la.solve(Bs, q_arr)
        w_q = low_comov_om(q_arr)
        K_q = np.r_[w_q - float(k_q @ v_dr), k_q]
        L_q = boost_K(K_q)
        U_q = boost_K(np.r_[1.0, -L_q[0] * L_q[1:] / float(L_q[1:] @ L_q[1:])])
        rad_out[r_lbl] = eval_coupling(K_q, U_q)

    # Low-speed reciprocal harmonic aliases (v = 0.01, 0.005)
    g_rec = la.solve(Bs, np.array([2.0 * math.pi, 0.0, 0.0, 0.0]))
    G_rec = boost_K(np.r_[-float(g_rec @ v_dr), g_rec])
    for sp_v in (0.01, 0.005):
        U_al = boost_K(np.r_[1.0, -sp_v * G_rec[1:] / la.norm(G_rec[1:])])

        def al_fn(al: float) -> float:
            q_al = al * np.array([0.0, 1.0, 0.25, -0.21])
            k_al = la.solve(Bs, q_al) + g_rec
            om_al = low_comov_om(q_al)
            return float(np.r_[om_al - float(k_al @ v_dr), k_al] @ U_al)

        a_rt = float(brentq(al_fn, 0.002, 0.2, xtol=1e-14))
        q_al = a_rt * np.array([0.0, 1.0, 0.25, -0.21])
        k_al = la.solve(Bs, q_al) + g_rec
        K_al = np.r_[low_comov_om(q_al) - float(k_al @ v_dr), k_al]
        rad_out[f"alias_v_{sp_v:.3f}"] = {"alpha": a_rt, **eval_coupling(K_al, U_al)}

    gate_pass = (
        flat_asym < 1e-12
        and max(flat_ward.values()) < 1e-12
        and max(s20_match.values()) < 1e-12
        and abs(float(bent_sf)) < 1e-26
        and bent_pk < 1e-13
        and offshell_fd_err < 1e-9
        and abs(clamped_star_out["td_proper"]["Z00_over_eps2"] - (-5.03065)) < 1e-3
        and all(
            r["exact_dyadic_signs"] == {"lead": 1, "M1": -1, "Mm1": 1}
            and r["direct_61eq_res"] < 1e-14
            and r["reciprocal_res"] < 5e-12
            for r in col_runs.values()
        )
        and all(
            clock_out[d]["k_0.01"]["rel_EH_abs"] < 1e-4
            and abs(clock_out[d]["k_0.01"]["clock_h00_scaled"] - 2.0 / 3.0) < 1e-4
            and abs(clock_out[d]["k_0.01"]["gamma5_min"] - 0.5) < 1e-4
            and clock_out[d]["k_0.01"]["clock_ward"] < 1e-13
            and clock_out[d]["k_0.01"]["dust_form_factor_rel_err"] < 1e-12
            and clock_out[d]["eh_halving_ratio_0p02_0p01"] > 3.8
            for d in ("along", "normal", "oblique")
        )
        and rad_out["drift_cartesian_rest"]["ward_res"] < 1e-14
        and abs(rad_out["drift_cartesian_rest"]["overlap_fraction"] - 0.2202) < 1e-3
        and rad_out["corner_all_pos"]["overlap_fraction"] < 1e-12
        and rad_out["shortest_lift"]["overlap_fraction"] > 0.04
    )
    return {
        "gate": "S21N-G1",
        "pass": bool(gate_pass),
        "slab_flat_checks": {
            "flat_hess_asym": flat_asym,
            "flat_S0": float(S0_flat),
            "flat_Sfan": float(sf0_flat),
            "flat_peak_defect": pk0_flat,
            "flat_ward": flat_ward,
            "s20n_flat_symbol_match": s20_match,
            "bent_flat_Sfan": float(bent_sf),
            "bent_flat_peak": bent_pk,
            "offshell_fd5_err": offshell_fd_err,
        },
        "clamped_62_star": clamped_star_out,
        "clamped_stationary_column": {
            "flat_sv6_control": flat_col_sv6,
            "runs": col_runs,
        },
        "comoving_absolute_clock_eh": clock_out,
        "optical_radiation_and_recoil": rad_out,
    }


# =============================================================================
# Gate 2: DECISIVE BULK TEST #1 — Unclamped Periodic Nx = 4 Pure Gravity
# =============================================================================

def run_gate2_periodic_pure_gravity(torus: PeriodicA5ToroidalSlab) -> dict[str, Any]:
    s0 = torus.s0.copy()
    g0, S0, def0 = torus.eval_grav(s0, proper=True)
    H0, H0_asym = torus.hess_grav(s0, proper=True)
    P1 = torus.proj_grav(1.0)
    Q109 = la.null_space(torus.C15.T)

    flat_ward: dict[str, Any] = {}
    for z_l, zv in (("z1", 1.0), ("zi", 1j), ("zm1", -1.0), ("z2", 2.0), ("z135", 135.0)):
        Mz = torus.proj_grav(1.0 / zv).T @ H0 @ torus.proj_grav(zv)
        Vg = torus.gauge_per(zv)
        sv = la.svdvals(Mz)
        flat_ward[z_l] = {
            "ward20_rel": float(la.norm(Mz @ Vg) / la.norm(Mz)),
            "sv20": float(sv[-20]),
            "sv21": float(sv[-21]),
        }

    # Flat-space period-constrained 109x109 (C_15^T u = 0) control at four sampled multipliers:
    # verifies exact nullity 15 and separated 16th singular value at z = i, -1, 2, 112.67 (not a full z-plane scan)
    flat_constrained_109: dict[str, Any] = {}
    for z_l, zv in (("zi", 1j), ("zm1", -1.0), ("z2", 2.0), ("z112p67", 112.67)):
        M0c = Q109.T @ (torus.proj_grav(1.0 / zv).T @ H0 @ torus.proj_grav(zv)) @ Q109
        sv_c = la.svdvals(M0c)
        n_null = int(np.sum(sv_c < 1e-10))
        flat_constrained_109[z_l] = {
            "n_null": n_null,
            "sv_null_top": float(sv_c[-n_null]) if n_null > 0 else 0.0,
            "sv_first_nz": float(sv_c[-(n_null + 1)]),
        }

    # Flat-space assembled-deficit cancellation control on a flat diffeomorphism Vg(131.65):
    # one-sided spatial bending is O(1e-3), while assembled crossing and spatial spacetime deficits vanish to ~1e-15!
    dc_f0, ds_f0 = torus.assembled_deficits(def0, 1.0)
    Vg_flat_ctrl = la.orth(torus.gauge_per(131.65))
    du_flat_g = torus.proj_grav(131.65) @ Vg_flat_ctrl[:, 0]
    dd_flat_g = torus.eval_grav(s0.astype(complex) + 1e-17j * du_flat_g, proper=True)[2].imag * 1e17
    dc_fg, ds_fg = torus.assembled_deficits(dd_flat_g, 131.65)
    flat_gauge_deficit_control = {
        "flat_bg_assembled_cross_max": float(np.max(np.abs(dc_f0))),
        "flat_bg_assembled_sp_full_max": float(np.max(np.abs(ds_f0))),
        "vg131_onesided_sp0_max": float(np.max(np.abs(dd_flat_g[torus.sp0_h_idx]))),
        "vg131_assembled_cross_max": float(np.max(np.abs(dc_fg))),
        "vg131_assembled_sp_full_max": float(np.max(np.abs(ds_fg))),
    }

    # Build static flat-Ward-orthogonal periodic TT edge-squared load along n_1 (zero mean)
    h_mat = np.outer(torus.eA, torus.eA) - np.outer(torus.eB, torus.eB)
    ds_TT = np.array(
        [
            math.cos(0.5 * math.pi * 0.5 * (e[0][1] + e[1][1]))
            * float((((np.array(e[1]) - np.array(e[0])) @ torus.B) @ h_mat) @ ((np.array(e[1]) - np.array(e[0])) @ torus.B))
            for e in torus.sp0 + torus.cr
        ]
    )
    M0 = sym(P1.T @ H0 @ P1)
    ev0, U0 = la.eigh(M0)
    U_null = U0[:, np.abs(ev0) < 1e-10]
    Q_orth = U0[:, np.abs(ev0) >= 1e-10]

    def _curved_vg_ref(sc_arr: np.ndarray, zv: float, prop: bool) -> tuple[float, float]:
        Vg_z = la.orth(torus.gauge_per(zv))
        mc, ms = 0.0, 0.0
        for col in range(Vg_z.shape[1]):
            du_c = torus.proj_grav(zv) @ Vg_z[:, col]
            dd_c = torus.eval_grav(sc_arr.astype(complex) + 1e-17j * du_c, proper=prop)[2].imag * 1e17
            dc_c, ds_c = torus.assembled_deficits(dd_c, zv)
            mc = max(mc, float(np.max(np.abs(dc_c))))
            ms = max(ms, float(np.max(np.abs(ds_c))))
        return mc, ms

    runs: dict[str, Any] = {}
    for proper, eps, brk in [
        (True, 0.004, (120.0, 145.0)),
        (True, 0.002, (120.0, 145.0)),
        (False, 0.002, (25.0, 36.0)),
    ]:
        J124 = -(M0 @ (eps * ds_TT))
        x = np.r_[s0[: torus.n_sp], s0[2 * torus.n_sp :]] + eps * ds_TT
        for _ in range(4):
            sc = np.r_[x[: torus.n_sp], x[: torus.n_sp], x[torus.n_sp :]]
            gg = torus.eval_grav(sc, proper=proper)[0]
            g124 = np.r_[gg[: torus.n_sp] + gg[torus.n_sp : 2 * torus.n_sp], gg[2 * torus.n_sp :]] + J124
            H_c, _ = torus.hess_grav(sc, proper=proper)
            M1_c = P1.T @ H_c @ P1
            x = x + Q_orth @ la.solve(Q_orth.T @ M1_c @ Q_orth, -(Q_orth.T @ g124))
        for _ in range(8):
            sc = np.r_[x[: torus.n_sp], x[: torus.n_sp], x[torus.n_sp :]]
            gg = torus.eval_grav(sc, proper=proper)[0]
            g124 = np.r_[gg[: torus.n_sp] + gg[torus.n_sp : 2 * torus.n_sp], gg[2 * torus.n_sp :]] + J124
            if la.norm(Q109.T @ g124) < 1e-13:
                break
            H_c, _ = torus.hess_grav(sc, proper=proper)
            M1_c = P1.T @ H_c @ P1
            step = Q109 @ la.solve(Q109.T @ M1_c @ Q109, -(Q109.T @ g124))
            if la.norm(step) > 0.02:
                step *= 0.02 / la.norm(step)
            x = x + step
        sc = np.r_[x[: torus.n_sp], x[: torus.n_sp], x[torus.n_sp :]]
        gg, _, defc = torus.eval_grav(sc, proper=proper)
        dc_bg, ds_bg = torus.assembled_deficits(defc, 1.0)
        g124 = np.r_[gg[: torus.n_sp] + gg[torus.n_sp : 2 * torus.n_sp], gg[2 * torus.n_sp :]] + J124
        # k = 0 uniform torus-period balancing load J_k0 in im(C15)
        J_k0 = -torus.C15 @ la.lstsq(torus.C15, g124)[0]
        g_all = g124 + J_k0
        H_c, hasym = torus.hess_grav(sc, proper=proper)

        def Mp(zv: Any) -> np.ndarray:
            return torus.proj_grav(1.0 / zv).T @ H_c @ torus.proj_grav(zv)

        # (A) Fixed-load unconstrained 124x124 bordered brentq root
        u_s, _, vt_s = la.svd(Mp(0.5 * (brk[0] + brk[1])))
        r_b, l_b = vt_s[-1, :], u_s[:, -1]

        def bsol(zv: float) -> np.ndarray:
            mat = np.block([[Mp(zv), l_b[:, None]], [r_b[None, :], np.zeros((1, 1))]])
            return la.solve(mat, np.eye(torus.n_red + 1)[:, -1])

        z_rt = float(brentq(lambda zv: float(bsol(zv)[-1]), brk[0], brk[1], rtol=1e-12))
        u_rt = bsol(z_rt)[:-1]
        u_rt /= la.norm(u_rt)
        M_rt = Mp(z_rt)
        y_rt = la.solve(np.block([[M_rt.T, r_b[:, None]], [l_b[None, :], np.zeros((1, 1))]]), np.eye(torus.n_red + 1)[:, -1])[:-1]
        y_rt /= la.norm(y_rt)
        sv_rt = la.svdvals(M_rt)
        sv_off = la.svdvals(Mp(0.99 * z_rt))
        Vg_rt = la.orth(torus.gauge_per(z_rt))
        u_proj_flat = Vg_rt @ (Vg_rt.T @ u_rt)
        dist_g = float(la.norm(u_rt - u_proj_flat))
        du_slab = torus.proj_grav(z_rt) @ u_rt
        d_def = torus.eval_grav(sc.astype(complex) + 1e-17j * du_slab, proper=proper)[2].imag * 1e17
        dc_u, ds_u = torus.assembled_deficits(d_def, z_rt)
        du_pf = torus.proj_grav(z_rt) @ u_proj_flat
        dd_pf = torus.eval_grav(sc.astype(complex) + 1e-17j * du_pf, proper=proper)[2].imag * 1e17
        dc_pf, ds_pf = torus.assembled_deficits(dd_pf, z_rt)
        vg_dc, vg_ds = _curved_vg_ref(sc, z_rt, proper)
        dP = torus.proj_grav(1.0) - torus.proj_grav(0.0)
        dM = torus.proj_grav(1.0 / z_rt).T @ H_c @ dP - dP.T @ H_c @ torus.proj_grav(z_rt) / (z_rt ** 2)
        denom = float(abs(y_rt @ dM @ u_rt))
        res_J = float(abs((J124 @ u_rt) * (y_rt @ J124)) / denom)

        # (B) Exact period-constrained 109x109 (C_15^T u = 0) pencil Q109^T M(z) Q109!
        M1_q, Mm1_q, Mi_q = Q109.T @ Mp(1.0) @ Q109, Q109.T @ Mp(-1.0) @ Q109, Q109.T @ Mp(1j) @ Q109
        A0_q = 0.5 * (M1_q + Mm1_q)
        W_q = 0.5 * (0.5 * (M1_q - Mm1_q) + (Mi_q - A0_q) / 1j).real
        I9, Z9 = np.eye(109), np.zeros((109, 109))
        zs_q, vs_q = la.eig(np.block([[-A0_q, -W_q.T], [I9, Z9]]), np.block([[W_q, Z9], [Z9, I9]]))
        grow_q = []
        for idx_z, zv in enumerate(zs_q):
            if np.isfinite(zv) and 1.01 < abs(zv) < 1e5:
                vv = vs_q[109:, idx_z]
                if la.norm(vv) > 1e-14:
                    vv = vv / la.norm(vv)
                    Mq = Q109.T @ Mp(zv) @ Q109
                    rr = float(la.norm(Mq @ vv) / la.norm(Mq))
                    if rr < 1e-8:
                        grow_q.append((complex(zv), rr, vv))
        real_pos_q = sorted([t for t in grow_q if abs(t[0].imag) < 1e-6 and t[0].real > 1.05], key=lambda t: -t[0].real)
        zq_est = float(real_pos_q[0][0].real)
        Mq_fn = lambda zv: Q109.T @ Mp(zv) @ Q109
        uq_s, _, vtq_s = la.svd(Mq_fn(zq_est))
        rq_b, lq_b = vtq_s[-1, :], uq_s[:, -1]
        bsol_q = lambda zv: la.solve(np.block([[Mq_fn(zv), lq_b[:, None]], [rq_b[None, :], np.zeros((1, 1))]]), np.eye(110)[:, -1])
        zq_rt = float(brentq(lambda zv: float(bsol_q(zv)[-1]), 0.96 * zq_est, 1.04 * zq_est, rtol=1e-12))
        vq_rt = bsol_q(zq_rt)[:-1]
        vq_rt /= la.norm(vq_rt)
        uq_full = Q109 @ vq_rt
        Mq_rt = Mq_fn(zq_rt)
        yq_rt = la.solve(np.block([[Mq_rt.T, rq_b[:, None]], [lq_b[None, :], np.zeros((1, 1))]]), np.eye(110)[:, -1])[:-1]
        yq_rt /= la.norm(yq_rt)
        svq_rt = la.svdvals(Mq_rt)
        svq_off = la.svdvals(Mq_fn(0.99 * zq_rt))
        Vg_q = la.orth(torus.gauge_per(zq_rt))
        uq_proj_flat = Vg_q @ (Vg_q.T @ uq_full)
        dist_gq = float(la.norm(uq_full - uq_proj_flat))
        du_q = torus.proj_grav(zq_rt) @ uq_full
        dd_q = torus.eval_grav(sc.astype(complex) + 1e-17j * du_q, proper=proper)[2].imag * 1e17
        dc_q, ds_q = torus.assembled_deficits(dd_q, zq_rt)
        du_qpf = torus.proj_grav(zq_rt) @ uq_proj_flat
        dd_qpf = torus.eval_grav(sc.astype(complex) + 1e-17j * du_qpf, proper=proper)[2].imag * 1e17
        dc_qpf, ds_qpf = torus.assembled_deficits(dd_qpf, zq_rt)

        tag = f"{'proper' if proper else 'frozen'}_eps_{eps:.3f}"
        runs[tag] = {
            "J_null_ward": float(la.norm(U_null.T @ J124)),
            "g_all_124_norm": float(la.norm(g_all)),
            "bg_assembled_cross_max": float(np.max(np.abs(dc_bg))),
            "bg_assembled_sp_full_max": float(np.max(np.abs(ds_bg))),
            "bg_raw_onesided_max": float(np.max(np.abs(defc))),
            "hess_asym": hasym,
            "fixed_load_124": {
                "growing_z_root": z_rt,
                "direct_124eq_rel_res": float(la.norm(M_rt @ u_rt) / la.norm(M_rt)),
                "reciprocal_124eq_rel_res": float(la.norm(Mp(1.0 / z_rt) @ y_rt) / la.norm(Mp(1.0 / z_rt))),
                "sv1_at_root": float(sv_rt[-1]),
                "sv2_at_root": float(sv_rt[-2]),
                "sv1_at_0p99z": float(sv_off[-1]),
                "sv_contrast_ratio": float(sv_off[-1] / sv_rt[-1]),
                "c15_proj_rel_norm": float(la.norm(torus.C15.T @ u_rt) / la.norm(torus.C15)),
                "dist_to_flat_gauge": dist_g,
                "onesided_bending_max": float(np.max(np.abs(d_def))),
                "assembled_cross_max": float(np.max(np.abs(dc_u))),
                "assembled_sp_full_max": float(np.max(np.abs(ds_u))),
                "proj_flat_disp_cross_max": float(np.max(np.abs(dc_pf))),
                "proj_flat_disp_sp_full_max": float(np.max(np.abs(ds_pf))),
                "vg_basis_ref_cross_max": vg_dc,
                "vg_basis_ref_sp_full_max": vg_ds,
                "y_Mprime_u_abs": denom,
                "fixed_load_J_probe_residue": res_J,
            },
            "period_constrained_109": {
                "n_verified_growing_modes": len(grow_q),
                "top_real_growing_z": zq_rt,
                "direct_109eq_rel_res": float(la.norm(Mq_rt @ vq_rt) / la.norm(Mq_rt)),
                "reciprocal_109eq_rel_res": float(la.norm(Mq_fn(1.0 / zq_rt) @ yq_rt) / la.norm(Mq_fn(1.0 / zq_rt))),
                "c15_constraint_rel_err": float(la.norm(torus.C15.T @ uq_full) / la.norm(torus.C15)),
                "sv1_at_root": float(svq_rt[-1]),
                "sv1_at_0p99z": float(svq_off[-1]),
                "sv_contrast_ratio": float(svq_off[-1] / svq_rt[-1]),
                "dist_to_flat_gauge": dist_gq,
                "assembled_cross_max": float(np.max(np.abs(dc_q))),
                "assembled_sp_full_max": float(np.max(np.abs(ds_q))),
                "proj_flat_disp_cross_max": float(np.max(np.abs(dc_qpf))),
                "proj_flat_disp_sp_full_max": float(np.max(np.abs(ds_qpf))),
            },
        }

    gate_pass = (
        float(la.norm(g0)) < 1e-12
        and H0_asym < 1e-12
        and all(flat_ward[k]["ward20_rel"] < 1e-14 for k in flat_ward)
        and flat_ward["z135"]["sv21"] > 0.05
        and all(v["n_null"] == 15 and v["sv_first_nz"] > 0.015 for v in flat_constrained_109.values())
        and flat_gauge_deficit_control["vg131_onesided_sp0_max"] > 1e-3
        and flat_gauge_deficit_control["vg131_assembled_cross_max"] < 1e-14
        and flat_gauge_deficit_control["vg131_assembled_sp_full_max"] < 1e-14
        and all(
            r["g_all_124_norm"] < 1e-12
            and r["hess_asym"] < 1e-12
            and r["fixed_load_124"]["direct_124eq_rel_res"] < 1e-15
            and r["fixed_load_124"]["reciprocal_124eq_rel_res"] < 1e-14
            and r["fixed_load_124"]["sv_contrast_ratio"] > 1e3
            and r["fixed_load_124"]["assembled_cross_max"] > 1e-4
            and r["period_constrained_109"]["n_verified_growing_modes"] >= 10
            and r["period_constrained_109"]["direct_109eq_rel_res"] < 1e-14
            and r["period_constrained_109"]["reciprocal_109eq_rel_res"] < 1e-13
            and r["period_constrained_109"]["c15_constraint_rel_err"] < 1e-14
            and r["period_constrained_109"]["sv_contrast_ratio"] > 1e3
            and r["period_constrained_109"]["assembled_cross_max"] > 1e-4
            for r in runs.values()
        )
    )
    return {
        "gate": "S21N-G2",
        "pass": bool(gate_pass),
        "scope_note": "Completely unclamped boundary-free periodic 4x1x1x1 A_5* torus (184 active edges, 124 reduced equations) supported by static flat-Ward-orthogonal TT edge-squared load J_124 and k=0 balancing load J_k0 in im(C_15) (not a curved-background covariantly conserved stress tensor; J^T s''(lambda) need not vanish along nonlinear vertex displacements). Near-flat-gauge growing modes survive BOTH the fixed-load 124x124 pencil AND the exact period-constrained 109x109 (C_15^T u = 0) bordered pencil (flat 109x109 control verified at the four sampled multipliers z = i, -1, 2, 112.67 with exact nullity 15 and sv16 >= 0.01937; full flat z-plane spectrum not exhaustively scanned). Assembled spacetime deficits vanish to ~1e-16 on flat diffeomorphisms and are O(eps) ~ 2.4e-4..4.9e-4 on curved growing modes (comparable to curved deficit responses D'(s_eps) V_flat to projected flat-reference displacement vectors; curved Lie derivatives are not independently established because O(eps) displacement corrections contribute at the same order), consistent with broken-diffeomorphism or slice-wrinkling instabilities rather than O(1) Weyl curvature waves.",
        "flat_periodic_verification": {
            "n_5simplices": len(torus.S5_arr),
            "n_active_slab_edges": torus.n_slab,
            "n_reduced_eqs": torus.n_red,
            "flat_grad_norm": float(la.norm(g0)),
            "flat_hess_asym": H0_asym,
            "flat_n_zero_z1": int(U_null.shape[1]),
            "flat_ward_and_sv": flat_ward,
            "flat_constrained_109": flat_constrained_109,
            "flat_gauge_deficit_control": flat_gauge_deficit_control,
        },
        "curved_periodic_runs": runs,
    }


# =============================================================================
# Gate 3: DECISIVE BULK TEST #2 — Coupled 132x132 / Constrained 117x117 Gravity + Elastic Matter
# =============================================================================

def run_gate3_periodic_coupled_elastic(torus: PeriodicA5ToroidalSlab) -> dict[str, Any]:
    s0 = torus.s0.copy()
    Nx = torus.Nx
    psiA0 = np.cos(math.pi * np.arange(Nx) / Nx)
    psiB0 = np.sin(math.pi * np.arange(Nx) / Nx)
    pA0 = np.r_[psiA0, psiA0]
    pB0 = np.r_[psiB0, psiB0]

    # 3A. Analytic elastic gradient FD check + flat-space CFL stability & positive-energy check
    rng = np.random.default_rng(19)
    ds = rng.normal(size=len(s0)) * 1e-6
    dA = rng.normal(size=2 * Nx) * 1e-6
    dB = rng.normal(size=2 * Nx) * 1e-6
    Sm1 = float(torus.eval_elastic(s0 + ds, pA0 + dA, pB0 + dB, c_g=1.0)[0])
    Sm0 = float(torus.eval_elastic(s0 - ds, pA0 - dA, pB0 - dB, c_g=1.0)[0])
    _, gs_, gA_, gB_ = torus.eval_elastic(s0, pA0, pB0, c_g=1.0)
    an_d = float(gs_ @ ds + gA_ @ dA + gB_ @ dB)
    mat_fd_rel_err = float(abs(0.5 * (Sm1 - Sm0) - an_d) / abs(an_d))

    H_el_flat = np.empty((4 * Nx, 4 * Nx))
    for j in range(2 * Nx):
        ac = pA0.astype(complex)
        ac[j] += 1e-17j
        H_el_flat[:, j] = np.r_[torus.eval_elastic(s0, ac, pB0, c_g=1.0)[2:]].imag * 1e17
        bc = pB0.astype(complex)
        bc[j] += 1e-17j
        H_el_flat[:, 2 * Nx + j] = np.r_[torus.eval_elastic(s0, pA0, bc, c_g=1.0)[2:]].imag * 1e17

    def P_m(z: Any) -> np.ndarray:
        P = np.zeros((4 * Nx, 2 * Nx), dtype=np.result_type(z, 1.0))
        P[:Nx, :Nx] = np.eye(Nx)
        P[Nx : 2 * Nx, :Nx] = z * np.eye(Nx)
        P[2 * Nx : 3 * Nx, Nx:] = np.eye(Nx)
        P[3 * Nx :, Nx:] = z * np.eye(Nx)
        return P

    M1m = sym((P_m(1.0).T @ H_el_flat @ P_m(1.0)).real)
    Mm1m = sym((P_m(-1.0).T @ H_el_flat @ P_m(-1.0)).real)
    Mim = P_m(-1j).T @ H_el_flat @ P_m(1j)
    Am = 0.5 * (M1m + Mm1m)
    Wm = 0.5 * (0.5 * (M1m - Mm1m) + (Mim - Am) / 1j).real
    I8, Z8 = np.eye(2 * Nx), np.zeros((2 * Nx, 2 * Nx))
    z_flat_mat = la.eigvals(np.block([[-Am, -Wm.T], [I8, Z8]]), np.block([[Wm, Z8], [Z8, I8]]))
    flat_mat_max_rad_err = float(np.max(np.abs(np.abs(z_flat_mat) - 1.0)))
    flat_mat_n_grow = int(np.sum(np.abs(z_flat_mat) > 1.001))
    # Conserved quadratic energy E = 1/4[(q_{n+1}-q_n)^T M(-1) (q_{n+1}-q_n) - (q_{n+1}+q_n)^T M(1) (q_{n+1}+q_n)] > 0
    M1m_max_eig = float(np.max(la.eigvalsh(M1m)))
    Mm1m_min_eig = float(np.min(la.eigvalsh(Mm1m)))

    # 3B. Coupled curved equilibria for BOTH proper (cg=5e-3, 2.5e-3) AND frozen (cg=5e-3),
    # analyzing BOTH fixed-load 132x132 AND exact period-constrained 117x117 (C_15^T u = 0) pencils!
    _, _, gA0, gB0 = torus.eval_elastic(s0, pA0, pB0, c_g=1.0)
    jA_src, jB_src = -gA0, -gB0
    C15_132 = np.zeros((torus.n_red + 2 * Nx, 15))
    C15_132[: torus.n_red, :] = torus.C15
    Q117 = la.null_space(C15_132.T)
    P1 = torus.proj_coupled(1.0)

    H0_g, _ = torus.hess_grav(s0, proper=True)
    M0_g = sym(P1[: torus.n_slab, : torus.n_red].T @ H0_g @ P1[: torus.n_slab, : torus.n_red])
    ev0, U0 = la.eigh(M0_g)
    V_fn = np.zeros((torus.n_red + 2 * Nx, int(np.sum(np.abs(ev0) < 1e-10))))
    V_fn[: torus.n_red, :] = U0[:, np.abs(ev0) < 1e-10]
    Q_init = la.null_space(V_fn.T)

    coupled_runs: dict[str, Any] = {}
    for proper, c_g in [(True, 5e-3), (True, 2.5e-3), (False, 5e-3)]:
        def grad132(y_v: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
            sc = np.r_[y_v[: torus.n_sp], y_v[: torus.n_sp], y_v[torus.n_sp : torus.n_red]]
            pA = np.r_[y_v[torus.n_red : torus.n_red + Nx], y_v[torus.n_red : torus.n_red + Nx]]
            pB = np.r_[y_v[torus.n_red + Nx :], y_v[torus.n_red + Nx :]]
            gg, _, defc = torus.eval_grav(sc, proper=proper)
            _, gm, gA, gB = torus.eval_elastic(sc, pA, pB, jA_src, jB_src, c_g=c_g)
            gt = gg + gm
            return np.r_[gt[: torus.n_sp] + gt[torus.n_sp : 2 * torus.n_sp], gt[2 * torus.n_sp :], gA[:Nx] + gA[Nx:], gB[:Nx] + gB[Nx:]], defc

        y = np.r_[s0[: torus.n_sp], s0[2 * torus.n_sp :], psiA0, psiB0]
        for _ in range(4):
            g_v, _ = grad132(y)
            H_c, _ = torus.hess_coupled(y, jA_src, jB_src, c_g, proper=proper)
            y = y + Q_init @ la.solve(Q_init.T @ (P1.T @ H_c @ P1) @ Q_init, -(Q_init.T @ g_v))
        for _ in range(10):
            g_v, _ = grad132(y)
            if la.norm(Q117.T @ g_v) < 1e-13:
                break
            H_c, _ = torus.hess_coupled(y, jA_src, jB_src, c_g, proper=proper)
            step = Q117 @ la.solve(Q117.T @ (P1.T @ H_c @ P1) @ Q117, -(Q117.T @ g_v))
            if la.norm(step) > 0.05:
                step *= 0.05 / la.norm(step)
            y = y + step

        g_v, defc = grad132(y)
        dc_bg, ds_bg = torus.assembled_deficits(defc, 1.0)
        J_k0 = -C15_132 @ la.lstsq(C15_132, g_v)[0]
        g_all = g_v + J_k0
        H_c, hasym = torus.hess_coupled(y, jA_src, jB_src, c_g, proper=proper)
        sc = np.r_[y[: torus.n_sp], y[: torus.n_sp], y[torus.n_sp : torus.n_red]]

        def M132(zv: Any) -> np.ndarray:
            return torus.proj_coupled(1.0 / zv).T @ H_c @ torus.proj_coupled(zv)

        def _analyze_coupled_pencil(Qmat: np.ndarray) -> dict[str, Any]:
            n_d = Qmat.shape[1]
            Mfn = lambda zv: Qmat.T @ M132(zv) @ Qmat
            M1_c, Mm1_c, Mi_c = Mfn(1.0), Mfn(-1.0), Mfn(1j)
            A0_c = 0.5 * (M1_c + Mm1_c)
            W_c = 0.5 * (0.5 * (M1_c - Mm1_c) + (Mi_c - A0_c) / 1j).real
            Id, Zd = np.eye(n_d), np.zeros((n_d, n_d))
            zs, vecs = la.eig(np.block([[-A0_c, -W_c.T], [Id, Zd]]), np.block([[W_c, Zd], [Zd, Id]]))
            ver_grow = []
            for idx_z, zv in enumerate(zs):
                if not np.isfinite(zv) or abs(zv) < 1.001 or abs(zv) > 1e6:
                    continue
                u_v = vecs[n_d:, idx_z]
                if la.norm(u_v) < 1e-14:
                    continue
                u_v = u_v / la.norm(u_v)
                Mz = Mfn(zv)
                rel_r = float(la.norm(Mz @ u_v) / la.norm(Mz))
                if rel_r < 1e-8:
                    ver_grow.append((complex(zv), rel_r, u_v))
            real_pos = sorted([t for t in ver_grow if abs(t[0].imag) < 1e-6 and t[0].real > 1.05], key=lambda t: -t[0].real)
            z0_est = float(real_pos[0][0].real)
            u_s, _, vt_s = la.svd(Mfn(z0_est))
            r_b, l_b = vt_s[-1, :], u_s[:, -1]
            bsol_c = lambda zv: la.solve(np.block([[Mfn(zv), l_b[:, None]], [r_b[None, :], np.zeros((1, 1))]]), np.eye(n_d + 1)[:, -1])
            z_ref = float(brentq(lambda zv: float(bsol_c(zv)[-1]), 0.96 * z0_est, 1.04 * z0_est, rtol=1e-12))
            v_ref = bsol_c(z_ref)[:-1]
            v_ref /= la.norm(v_ref)
            u_full = Qmat @ v_ref
            M_ref = Mfn(z_ref)
            y_ref = la.solve(np.block([[M_ref.T, r_b[:, None]], [l_b[None, :], np.zeros((1, 1))]]), np.eye(n_d + 1)[:, -1])[:-1]
            y_ref /= la.norm(y_ref)
            sv_ref = la.svdvals(M_ref)
            sv_off = la.svdvals(Mfn(0.99 * z_ref))
            du_s = (torus.proj_coupled(z_ref) @ u_full)[: torus.n_slab]
            d_def = torus.eval_grav(sc.astype(complex) + 1e-17j * du_s, proper=proper)[2].imag * 1e17
            dc_u, ds_u = torus.assembled_deficits(d_def, z_ref)
            Vg_z = la.orth(torus.gauge_per(z_ref))
            ug_part = u_full[: torus.n_red] / la.norm(u_full[: torus.n_red])
            ug_proj_flat = Vg_z @ (Vg_z.T @ ug_part)
            dist_g = float(la.norm(ug_part - ug_proj_flat))
            du_pf = torus.proj_grav(z_ref) @ (ug_proj_flat * la.norm(u_full[: torus.n_red]))
            dd_pf = torus.eval_grav(sc.astype(complex) + 1e-17j * du_pf, proper=proper)[2].imag * 1e17
            dc_pf, ds_pf = torus.assembled_deficits(dd_pf, z_ref)
            return {
                "dim": n_d,
                "n_verified_growing_modes": len(ver_grow),
                "top_real_growing_z": z_ref,
                "direct_rel_res": float(la.norm(M_ref @ v_ref) / la.norm(M_ref)),
                "reciprocal_rel_res": float(la.norm(Mfn(1.0 / z_ref) @ y_ref) / la.norm(Mfn(1.0 / z_ref))),
                "c15_proj_rel_norm": float(la.norm(C15_132.T @ u_full) / la.norm(torus.C15)),
                "sv1_at_root": float(sv_ref[-1]),
                "sv2_at_root": float(sv_ref[-2]),
                "sv1_at_0p99z": float(sv_off[-1]),
                "sv_contrast_ratio": float(sv_off[-1] / sv_ref[-1]),
                "matter_frac_of_eigenvector": float(la.norm(u_full[torus.n_red :]) / la.norm(u_full)),
                "dist_to_flat_gauge": dist_g,
                "onesided_bending_max": float(np.max(np.abs(d_def))),
                "assembled_cross_max": float(np.max(np.abs(dc_u))),
                "assembled_sp_full_max": float(np.max(np.abs(ds_u))),
                "proj_flat_disp_cross_max": float(np.max(np.abs(dc_pf))),
                "proj_flat_disp_sp_full_max": float(np.max(np.abs(ds_pf))),
            }

        tag = f"{'proper' if proper else 'frozen'}_cg_{c_g:.4f}"
        coupled_runs[tag] = {
            "g_all_132_norm": float(la.norm(g_all)),
            "bg_assembled_cross_max": float(np.max(np.abs(dc_bg))),
            "bg_assembled_sp_full_max": float(np.max(np.abs(ds_bg))),
            "hess_asym": hasym,
            "fixed_load_132": _analyze_coupled_pencil(np.eye(torus.n_red + 2 * Nx)),
            "period_constrained_117": _analyze_coupled_pencil(Q117),
        }

    gate_pass = (
        mat_fd_rel_err < 1e-8
        and flat_mat_n_grow == 0
        and flat_mat_max_rad_err < 1e-12
        and M1m_max_eig < -1e-2
        and Mm1m_min_eig > 1.0
        and all(
            r["g_all_132_norm"] < 1e-12
            and r["hess_asym"] < 1e-12
            and r["fixed_load_132"]["n_verified_growing_modes"] >= 10
            and r["fixed_load_132"]["direct_rel_res"] < 1e-14
            and r["fixed_load_132"]["reciprocal_rel_res"] < 1e-13
            and r["fixed_load_132"]["sv_contrast_ratio"] > 1e3
            and r["period_constrained_117"]["n_verified_growing_modes"] >= 10
            and r["period_constrained_117"]["direct_rel_res"] < 1e-14
            and r["period_constrained_117"]["reciprocal_rel_res"] < 1e-13
            and r["period_constrained_117"]["c15_proj_rel_norm"] < 1e-14
            and r["period_constrained_117"]["sv_contrast_ratio"] > 1e3
            and r["period_constrained_117"]["assembled_cross_max"] > 1e-4
            for r in coupled_runs.values()
        )
    )
    return {
        "gate": "S21N-G3",
        "pass": bool(gate_pass),
        "scope_note": "Externally supported reduced coupled elastic-amplitude model on the unclamped periodic Nx=4 torus (124 geometric edges + 8 varied real scalar amplitudes with simplex-metric kinetic/mass couplings and proper-clock inertia M_inert = 25/sqrt(-s_clock), prescribed spatial phase patterns and static coordinate-indexed linear currents jA, jB; not a fully varied covariant material system with conserved total stress). Flat matter control verifies 16/16 unit-circle modes and strictly positive quadratic energy (M(1) < 0, M(-1) > 0). Both proper-Fan-clock (cg = 5e-3, 2.5e-3) and frozen-Fan-clock (cg = 5e-3; elastic inertia retains sqrt(-s_clock)) curved equilibria remain linearly unstable in BOTH fixed-load 132x132 and exact period-constrained 117x117 (C_15^T u = 0) pencils, with bordered isolation verified on the leading real positive roots (z* = 13.9046 at cg = 5e-3; 13.9066 at cg = 2.5e-3); continuity with a specific G2 mode and autonomous source-free gravitational waves remain separate.",
        "flat_elastic_matter_control": {
            "analytic_grad_fd_rel_err": mat_fd_rel_err,
            "n_modes": len(z_flat_mat),
            "n_growing": flat_mat_n_grow,
            "max_radial_err": flat_mat_max_rad_err,
            "M1_max_eig_neg_stiffness": M1m_max_eig,
            "Mm1_min_eig_pos_inertia": Mm1m_min_eig,
        },
        "coupled_curved_runs": coupled_runs,
    }


# =============================================================================
# Gate 4: 4 Physics MUST-FAIL Controls
# =============================================================================

def run_gate4_controls(g1: dict[str, Any], g2: dict[str, Any], g3: dict[str, Any]) -> dict[str, Any]:
    col_p = g1["clamped_stationary_column"]["runs"]["proper_eps_+0.002"]
    col_f = g1["clamped_stationary_column"]["runs"]["frozen_eps_+0.002"]
    c1_pass = (
        col_p["exact_dyadic_signs"] == {"lead": 1, "M1": -1, "Mm1": 1}
        and col_p["growing_z_root"] > 1500.0
        and col_f["growing_z_root"] > 300.0
        and g1["clamped_stationary_column"]["flat_sv6_control"]["z_4000"] > 0.05
    )

    per_p = g2["curved_periodic_runs"]["proper_eps_0.002"]
    cpl_p = g3["coupled_curved_runs"]["proper_cg_0.0050"]
    fg_ctrl = g2["flat_periodic_verification"]["flat_gauge_deficit_control"]
    c2_pass = (
        per_p["fixed_load_124"]["growing_z_root"] > 100.0
        and per_p["period_constrained_109"]["top_real_growing_z"] > 100.0
        and cpl_p["fixed_load_132"]["top_real_growing_z"] > 10.0
        and cpl_p["period_constrained_117"]["top_real_growing_z"] > 10.0
        and g2["flat_periodic_verification"]["flat_constrained_109"]["z112p67"]["sv_first_nz"] > 0.05
        and g3["flat_elastic_matter_control"]["n_growing"] == 0
        and fg_ctrl["vg131_onesided_sp0_max"] > 1e-3
        and fg_ctrl["vg131_assembled_cross_max"] < 1e-14
        and fg_ctrl["vg131_assembled_sp_full_max"] < 1e-14
    )

    clk_a = g1["comoving_absolute_clock_eh"]["along"]["k_0.01"]
    c3_pass = clk_a["clock_ward"] < 1e-13 and clk_a["wrong_om0_ward"] > 0.2

    rad_d = g1["optical_radiation_and_recoil"]
    c4_pass = (
        rad_d["drift_cartesian_rest"]["overlap_fraction"] > 0.2
        and rad_d["drift_grid_static_energy_margin"] > 1.0
        and rad_d["drift_broken_velocity_ward"] > 0.5
    )

    return {
        "gate": "S21N-G4",
        "pass": bool(c1_pass and c2_pass and c3_pass and c4_pass),
        "must_fail_controls": {
            "C1_clamped_column_determinant_parity_vs_flat": {
                "pass": bool(c1_pass),
                "proper_z_root": col_p["growing_z_root"],
                "frozen_z_root": col_f["growing_z_root"],
                "flat_sv6_at_4000": g1["clamped_stationary_column"]["flat_sv6_control"]["z_4000"],
            },
            "C2_unclamped_periodic_fixed_and_constrained_vs_flat_and_assembled_gauge_cancel": {
                "pass": bool(c2_pass),
                "periodic_pure_grav_124_z": per_p["fixed_load_124"]["growing_z_root"],
                "periodic_pure_grav_109_z": per_p["period_constrained_109"]["top_real_growing_z"],
                "periodic_coupled_132_z": cpl_p["fixed_load_132"]["top_real_growing_z"],
                "periodic_coupled_117_z": cpl_p["period_constrained_117"]["top_real_growing_z"],
                "flat_109_sv_first_nz_at_112p67": g2["flat_periodic_verification"]["flat_constrained_109"]["z112p67"]["sv_first_nz"],
                "flat_elastic_n_growing": g3["flat_elastic_matter_control"]["n_growing"],
                "flat_gauge_onesided_vs_assembled": fg_ctrl,
            },
            "C3_comoving_clock_ward_vs_broken_om0": {
                "pass": bool(c3_pass),
                "comoving_clock_ward": clk_a["clock_ward"],
                "broken_om0_ward": clk_a["wrong_om0_ward"],
            },
            "C4_optical_dust_radiation_vs_grid_static_and_broken_velocity": {
                "pass": bool(c4_pass),
                "drift_overlap_fraction": rad_d["drift_cartesian_rest"]["overlap_fraction"],
                "grid_static_margin": rad_d["drift_grid_static_energy_margin"],
                "broken_velocity_ward": rad_d["drift_broken_velocity_ward"],
            },
        },
    }


def main() -> None:
    t0 = time.time()
    star = s20n.LorentzianA5Star()
    star.setup_lorentzian(ct=2.0)
    eng = s20n.s19n.PeriodicA5BlochEngine(star, kap=0.5)
    ab = s20n.AnalyticLorentzianBloch(star, eng, ct=2.0)
    torus = PeriodicA5ToroidalSlab(Nx=4)

    g1 = run_gate1_companions(ab)
    g2 = run_gate2_periodic_pure_gravity(torus)
    g3 = run_gate3_periodic_coupled_elastic(torus)
    g4 = run_gate4_controls(g1, g2, g3)

    all_pass = bool(g1["pass"] and g2["pass"] and g3["pass"] and g4["pass"])
    elapsed = time.time() - t0

    out = {
        "sprint": "S21N",
        "title": "Curved Nonlinear One-Slab TD Fan Counterexample, Unclamped Periodic Curved Bulk Stability Test (Fixed-Load & C_15-Constrained Pure Gravity + Reduced Coupled Elastic Matter), Comoving Absolute 5D EH Clock, and Optical Radiation",
        "ALL_PASS": all_pass,
        "elapsed_seconds": float(elapsed),
        "gates": {
            "S21N-G1": g1,
            "S21N-G2": g2,
            "S21N-G3": g3,
            "S21N-G4": g4,
        },
        "physics_verdict": {
            "flat_comoving_td_fan_newtonian_eh": "PASSES_ABSOLUTE_5D_EH_2P8EM5_TO_4P3EM5_GAMMA5_0P500008_CLOCK_2OVER3_ZERO_SCALE_FIT",
            "flat_optical_radiation_recoil": "PRESCRIBED_DUST_OVERLAP_0P220_CONDITIONAL_GAUSS_3P2EM13_AND_RECOIL_PMIN_1P83_ON_SAMPLED_CHANNELS",
            "curved_clamped_column_td_fan": "UNSTABLE_FOR_UNRESTRICTED_EVOLUTION_EXACT_PARITY_FLIP_Z_1984_PROPER_361_FROZEN",
            "unclamped_periodic_curved_bulk_td_fan": "NEAR_FLAT_GAUGE_GROWING_MODES_SURVIVE_BOUNDARY_REMOVAL_AND_C15_CONSTRAINT_IN_TESTED_EXTERNALLY_SUPPORTED_PREPARATIONS_Z_131P6_OR_112P7_PURE_AND_13P9_COUPLED",
            "scope_note": "Establishes numerically isolated, predominantly flat-gauge-like real-time linear growing modes of the tested nonlinear one-sided local TD Fan completion (proper Fan clock and frozen Fan clock) on externally supported stationary curved periodic backgrounds under BOTH fixed-load (124x124, 132x132) and persistent linear period-constraint (C_15^T u = 0: 109x109, 117x117) evolution, ruling out exterior boundary clamping and holding J_k0 fixed as sole explanations. Assembled spacetime deficits are O(eps), comparable to curved deficit responses D'(s_eps) V_flat to projected flat-reference displacement vectors (consistent with broken-diffeomorphism or slice-wrinkling instabilities, without uniquely separating intrinsic mesh lifting from external-support effects). Whether autonomous source-free dynamical waves, fully covariantly conserved coupled matter, derived non-local constraint completions, or diffeomorphism-preserving discretizations avoid these instabilities remains open.",
        },
    }

    res_dir = TIER1_DIR / "results"
    res_dir.mkdir(parents=True, exist_ok=True)
    out_path = res_dir / "s21n_curved_td_fan_periodic_bulk_and_clock.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    print(f"S21N ALL_PASS={all_pass} elapsed={elapsed:.2f}s")
    for k, g in out["gates"].items():
        print(f"  {k}: pass={g['pass']}")
    p2 = g2["curved_periodic_runs"]["proper_eps_0.002"]
    p3 = g3["coupled_curved_runs"]["proper_cg_0.0050"]
    print(f"  Periodic pure-grav proper: 124 z*={p2['fixed_load_124']['growing_z_root']:.4f}, 109(C15=0) z*={p2['period_constrained_109']['top_real_growing_z']:.4f} (n={p2['period_constrained_109']['n_verified_growing_modes']}), assembled cross={p2['period_constrained_109']['assembled_cross_max']:.2e}")
    print(f"  Periodic coupled elastic : 132 z*={p3['fixed_load_132']['top_real_growing_z']:.4f}, 117(C15=0) z*={p3['period_constrained_117']['top_real_growing_z']:.4f} (n={p3['period_constrained_117']['n_verified_growing_modes']}), assembled cross={p3['period_constrained_117']['assembled_cross_max']:.2e}")


if __name__ == "__main__":
    main()
