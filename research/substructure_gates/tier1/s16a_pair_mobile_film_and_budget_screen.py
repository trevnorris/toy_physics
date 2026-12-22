#!/usr/bin/env python3
"""Tier-1 Sprint 16A: Pair Active Sector — Independent Verification of Depth/Budget/
Cluster/Profile/Film, Padding-Invariant SCHA Gauge Surface Energy, Softened-Interface
Tension & Chiral Zero-Mode Screen (Escape Hatch B), and Mobile 3-State Sign-
Transmission Screen (Escape Hatch A).

Four independent first-principles physics gates (zero MC, zero AST assertions,
zero hardcoded target constants, 100% self-contained with zero _scratch/ reads):
  Gate 1: Independent verification of all five Sprint 16 active companions:
          - 1A (Depth): Exact Fraction all-matching coherent variational trial (R=6),
            exact 256-subset Q3 graph check, direct Delta <= 6.68 width caps, and
            shifted-coexistence exclusion table (H_grad >= 12..4, proving u >= 0.0165
            excluded for H_grad >= 8, H_grad <= 5.996250 at u=0.022, <= 4.564161 at u=0.029).
          - 1B (Budget): Stress-based hierarchy bounds (M=392.62, R=400), H=8 caps
            (J <= 0.000230051, sigma <= 0.368082), u=0.014 illustrative corridor
            [0.2749, 0.3181], monotone-inner checks, and 3 load-interval controls
            (attractive, repulsive, parity-pinned).
          - 1C (Cluster): Exact integer Bareiss elimination across N=1..7 proving the
            entangled orbital exchange+broken-bond operator floor >= 0.221708 per face
            (and 0.215627 center-only), with p+1 rejection.
          - 1D (Profile + Padding-Invariant SCHA Variational Gauge): Independent
            Profile.py sharp-film diagnostic on L=16 and L=32 across D=2..14
            (sigma_face = 0.40872, concave C1 = -3.00e-7, C2 = -1.67e-6 at D=8, L=32),
            plus an independent self-consistent harmonic/Gaussian variational upper
            bound (SCHA) on the live compact U(1) gauge Hamiltonian for fixed s_w
            (consistent per-iteration trial energy with exact zero-stiffness flat-rotor
            handling and convergence check; note that subtracting two upper bounds is a
            diagnostic, not a one-sided surface-tension bound), showing exact invariance
            to exterior zero padding (pad=1, 2, 4 -> identical e_gauge_face = +0.01967,
            vs Profile.polar's pad=1->4 slack drop from +0.01003 to -0.10075), raising
            sharp-face total surface energy to 0.41835 (L=16 & L=32) with concave C_h.
          - 1E (Film): 48 exact 2x2 transfer determinant identities (<= 1e-13), direct
            full-curl check of the polar gauge reduction (<= 1e-10), Gamma_w Clifford
            checks + Wilson projector positivity + no-identity MUST-FAIL control,
            nonuniform tangential-phase 2^3 spatial reflection positivity across
            scales {0, 0.3, 1.0, 2.0}, and opposite-sign toy control.
  Gate 2: Escape Hatch B (Softened-Interface Tension, Cluster+SCHA Orientation
          Diagnostic, & Domain-Wall Chiral Zero Mode at u=0.014 and u=0.022):
          - 2A: 1-layer angle scan and m=1, 2 layer-profile optimization under the
            padding-invariant SCHA gauge + U=1 Wilson sea + Pair orbital energy:
            while 1-layer swap remains 0.25 and pair-flip lowers energy slightly,
            intermediate density s in (0, 1) raises broken-bond, SCHA gauge, and
            Wilson sea energies strongly, snapping continuous product profiles back
            to razor-sharp (0.41835/face).
          - 2B: Orientation diagnostic comparing Cluster.py's orbital operator floor
            plus sharp SCHA/polar gauge + U=1 Wilson sea against u=0.014's [0.2749,
            0.3181] corridor (explicitly qualified as non-rigorous).
          - 2C: Domain-wall fermion spectrum, wall-localization weight, and opposite-wall
            chirality <Gamma_w> = +-1 at k_||=0 across D=4..12 (asymptotic 2^{-D}
            splitting, |E_chiral(8)| = 1.296e-3 vs bulk gap 0.5647).
  Gate 3: Escape Hatch A (Mobile-Orbital 3-State Sign Transmission C_h[E+- - E++]
          Across D=4..10 at u=0.014 and u=0.022):
          - 3A: Exact 4^4 U=1 Wilson-Dirac 1-hole and 2-adjacent-hole medium defect
            energies inside active bulk (dE_f_1hole = +0.84569, dE_f_2adj = +1.51137).
          - 3B: Exact full 3^N sparse ED of the 3-state {+, A, -} mobile normal column
            embedded in a 4D active slab (z_t=6, core w=1..D up to D=10 [59,049 states]
            and core+walls w=0..D+1 up to D=8 [59,049 states]; large-D differences near
            float64 floor ~1e-14 are qualified as unresolved), contrasted against the
            1D pure normal chain (z_t=0, where removing transverse cost melts the slab).
          - 3C: 4D transversely-delocalized (BZ_3-integrated) independent-hole 1-hole
            K-swap and coherent O(u^2) 2-hole u-pair sign-transmission channels across
            D=4..10 using the corrected opposite-sign boundary energy K + nu = 1.25 and
            cancellation-free resolvent-difference identities (exact u^2 scaling to
            D=10), evaluated both at E_med=0 and at assumed face-scaled Wilson barrier
            E_med = dE_f_1hole (+0.84569, omitting gauge defect stiffness), directly
            comparing C_1 and C_2 at D=8 against Profile.py's frozen concavity
            (-C_1 = +3.00e-7, -C_2 = +1.67e-6).
  Gate 4: Paired consistency, sensitivity, and MUST-FAIL controls (MUST-FAIL: Cluster
          p+1 Bareiss rejection, Film no-Wilson-identity negative seam eigenvalue,
          Budget attractive/parity-pinned load rejections, Profile.polar exterior
          padding slack sensitivity; positive consistency: Q3 exact 256-subset check,
          SCHA padding invariance across pad=1,2,4, SCHA weak-stiffness variational
          control L=4 s=(0,1e-8,0), SCHA >= polar uniform bound, exact u^2 scaling of
          Gate 3C 2-hole differences across D=4..10, and zero u=0 core-only difference).
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement as cmb, product
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import minimize
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

RESULTS_PATH = (
    Path(__file__).resolve().parent
    / "results"
    / "s16a_pair_mobile_film_and_budget_screen.json"
)


# =============================================================================
# SHARED GAUGE (POLAR & PADDING-INVARIANT SCHA) AND U=1 WILSON HELPERS
# =============================================================================


def _rotor(h: float, s: float) -> float:
    n = np.arange(-15, 16, dtype=float)
    return float(
        eigh_tridiagonal(
            (h * h / 3.2) * (n * n),
            np.full(30, -0.8 * s, dtype=float),
            eigvals_only=True,
            select="i",
            select_range=(0, 0),
        )[0]
    )


@lru_cache(None)
def _trans_bz3(L: int, ap: bool = False) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if L % 2 != 0:
        raise ValueError(f"L must be even, got {L}")
    tab = sorted(cmb(range((L + 1) // 2 + 1 - int(ap)), 3))
    w = np.array(
        [
            (1 if i == k else 3 if i == j or j == k else 6)
            * math.prod([2 if ap else (1 if x in (0, L // 2) else 2) for x in (i, j, k)])
            for i, j, k in tab
        ],
        dtype=float,
    ) / float(L ** 3)
    t = (2.0 * math.pi / L) * (np.array(tab, dtype=float) + 0.5 * int(ap))
    return np.cos(t).sum(axis=1), (np.sin(t) ** 2).sum(axis=1), w


def _uniform_profile(L: int) -> tuple[float, float]:
    t = np.arange(L, dtype=float) * (2.0 * math.pi / L)
    x = np.cos(t)
    y = np.cos(t + math.pi / L)
    p2 = 8.0 - 2.0 * (x[:, None, None, None] + x[:, None, None] + x[:, None] + x)
    h = float(np.mean(np.sqrt(np.maximum(p2, 0.0)))) / 2.0
    c = y[:, None] + y
    s_sin = 2.0 - y[:, None] ** 2 - y ** 2
    E = np.sqrt((2.5 - c[:, :, None, None] - c) ** 2 + s_sin[:, :, None, None] + s_sin)
    return 6.0 * _rotor(h, 1.0), float(5.0 - 2.0 * np.mean(E))


def _polar_gauge(s: np.ndarray, L: int) -> float:
    s = np.asarray(s, dtype=float)
    z = 0.5 * (s[1:] + s[:-1])
    a = 0.02 + 0.98 * (4.0 * s + np.r_[0.0, z] + np.r_[z, 0.0]) / 6.0
    b = 0.02 + 0.98 * z
    D_mat = np.diff(np.eye(len(s)), axis=0)
    P_mat = np.eye(len(s))[1:-1]
    out = np.zeros(len(s) - 2, dtype=float)
    mix = np.zeros(len(z), dtype=float)

    def diag_sqrt(H_mat: np.ndarray) -> np.ndarray:
        e, U = np.linalg.eigh(H_mat)
        return (U * U) @ np.sqrt(np.clip(e, 0.0, None))

    M = (D_mat * a) @ D_mat.T
    cs, _, ws = _trans_bz3(L, ap=False)
    for c_val, w_val in zip(cs, ws):
        p2 = max(0.0, 6.0 - 2.0 * float(c_val))
        T_mat = np.vstack((math.sqrt(p2) * P_mat, D_mat))
        t_mat = T_mat * np.sqrt(a)
        e, U = np.linalg.eigh(t_mat.T @ t_mat)
        R_rk = int(np.sum(e > 1e-12))
        r = ((t_mat @ U[:, -R_rk:]) ** 2) @ (e[-R_rk:] ** (-0.5))
        out += w_val * (2.0 / 3.0) * r[: len(out)]
        mix += w_val * (2.0 * r[len(out) :] + diag_sqrt(M + p2 * np.diag(b))) / 3.0
    return 3.0 * (sum(_rotor(float(h_v), float(s_v)) for h_v, s_v in zip(out, s[1:-1])) + sum(_rotor(float(h_v), float(z_v)) for h_v, z_v in zip(mix, z)))


def _wilson_sea(s: np.ndarray, L: int) -> float:
    s = np.asarray(s, dtype=float)
    B_m = np.diag([1.0, -1.0])
    W_m = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=float)
    Y_m = np.array([[0.0, -1j], [1j, 0.0]], dtype=complex)
    m = 1.0 + 1.5 * s
    h = np.kron(np.diag(0.5 * (s[1:] + s[:-1]), 1), -(B_m + 1j * W_m) / 2.0)
    h = h + h.conj().T + np.kron(np.diag(m), B_m)
    Hc = np.kron(np.diag(s), B_m)
    Hp = np.kron(np.diag(s), Y_m)
    c, p, w = _trans_bz3(L, ap=True)
    tot = 0.0
    for sub in np.array_split(np.arange(len(w)), len(w) // 80 + 1):
        hs = h - c[sub, None, None] * Hc + np.sqrt(p[sub, None, None]) * Hp
        tot += float(np.abs(np.linalg.eigvalsh(hs)).sum(axis=1) @ w[sub])
    return float(2.0 * np.sum(m) - tot)


def _scha_uniform(L: int, beta: float = 1.6) -> tuple[float, float, float]:
    """Self-consistent harmonic/Gaussian variational upper bound (SCHA) on uniform
    compact U(1) gauge energy per site on L^4."""
    t = np.arange(L, dtype=float) * (2.0 * math.pi / L)
    x = np.cos(t)
    p2 = 8.0 - 2.0 * (x[:, None, None, None] + x[:, None, None] + x[:, None] + x)
    m_sp = float(np.mean(np.sqrt(np.maximum(p2, 0.0))))
    c = 0.8
    phi2 = 0.0
    for _ in range(150):
        phi2 = (1.0 / (4.0 * beta)) * math.sqrt(1.0 / c) * m_sp
        c_new = math.exp(-0.5 * phi2)
        if abs(c_new - c) < 1e-14:
            c = c_new
            break
        c = c_new
    e_scha = 0.75 * math.sqrt(c) * m_sp - 6.0 * beta * c
    return e_scha, c, phi2


def _scha_film(s: np.ndarray, L: int = 16, beta: float = 1.6, eps0: float = 0.02, tol: float = 1e-11) -> tuple[float, int, bool]:
    """Padding-invariant SCHA variational upper bound on compact U(1) gauge energy
    for a nonnegative layer activation profile s[0..N-1] on L^3 transverse x open w.
    Every iteration evaluates e_el and e_mag from the SAME Gaussian trial state;
    zero-stiffness plaquettes remain flat on S^1 (<cos Phi> = 0), preventing
    spurious stiffness resurrection on weak-coupling profiles, and unconverged
    iterates fall back safely to the valid zero-stiffness flat-rotor bound E = 0."""
    s = np.asarray(s, dtype=float)
    N = len(s)
    z = 0.5 * (s[1:] + s[:-1])
    a = eps0 + (1.0 - eps0) * (4.0 * s + np.r_[0.0, z] + np.r_[z, 0.0]) / 6.0
    b = eps0 + (1.0 - eps0) * z
    D_mat = np.diff(np.eye(N), axis=0)
    cs, _, ws = _trans_bz3(L, ap=False)
    p2s = np.maximum(0.0, 6.0 - 2.0 * cs)
    c_t = np.where(s > 1e-15, 0.78, 0.0)
    c_m = np.where(z > 1e-15, 0.78, 0.0)
    sqrt_a = np.sqrt(a)
    M_base = (D_mat * a) @ D_mat.T
    iters = 0
    e_var = 0.0
    converged = False
    for iters in range(1, 201):
        phi2_t = np.zeros(N, dtype=float)
        phi2_m = np.zeros(N - 1, dtype=float)
        e_el = 0.0
        wt_t = s * c_t
        wt_m = z * c_m
        act_t = wt_t > 1e-15
        act_m = wt_m > 1e-15
        for p2, w_val in zip(p2s, ws):
            if np.any(act_t) or np.any(act_m):
                Vt = p2 * np.diag(wt_t) + (D_mat.T * wt_m) @ D_mat
                Mt = (sqrt_a[:, None] * Vt) * sqrt_a[None, :]
                evals, U = np.linalg.eigh(Mt)
                pos = evals > 1e-14
                if np.any(pos):
                    om = np.sqrt(evals[pos])
                    e_el += float(w_val) * 0.5 * float(np.sum(om))
                    V_a = (sqrt_a[:, None] * U[:, pos]) / np.sqrt(om)[None, :]
                    diag_G = np.sum(V_a * V_a, axis=1)
                    DV_a = D_mat @ V_a
                    diag_DGD = np.sum(DV_a * DV_a, axis=1)
                    phi2_t += float(w_val) * (2.0 / 3.0) * (1.0 / (2.0 * beta)) * float(p2) * diag_G
                    phi2_m += float(w_val) * (2.0 / 3.0) * (1.0 / (2.0 * beta)) * diag_DGD
            if np.any(act_m):
                idx = np.where(act_m)[0]
                BL = M_base[np.ix_(idx, idx)] + float(p2) * np.diag(b[idx])
                sq = np.sqrt(wt_m[idx])
                ML = (sq[:, None] * BL) * sq[None, :]
                el_l, Ul = np.linalg.eigh(ML)
                pos_l = el_l > 1e-14
                if np.any(pos_l):
                    om_l = np.sqrt(el_l[pos_l])
                    e_el += float(w_val) * 0.25 * float(np.sum(om_l))
                    diag_Lm = (Ul[:, pos_l] ** 2) @ om_l
                    phi2_m[idx] += float(w_val) * (1.0 / 3.0) * (1.0 / (2.0 * beta)) * diag_Lm / wt_m[idx]
        c_eval_t = np.where(act_t & (phi2_t > 0.0), np.exp(-0.5 * phi2_t), 0.0)
        c_eval_m = np.where(act_m & (phi2_m > 0.0), np.exp(-0.5 * phi2_m), 0.0)
        e_var = e_el - 3.0 * beta * (float(np.dot(s, c_eval_t)) + float(np.dot(z, c_eval_m)))
        c_t_new = np.where(c_eval_t >= 1e-12, c_eval_t, 0.0)
        c_m_new = np.where(c_eval_m >= 1e-12, c_eval_m, 0.0)
        diff = max(float(np.max(np.abs(c_t_new - c_t))), float(np.max(np.abs(c_m_new - c_m))))
        c_t, c_m = c_t_new, c_m_new
        if diff < tol:
            converged = True
            break
    if not converged:
        return 0.0, iters, False
    return float(min(e_var, 0.0)), iters, True


# =============================================================================
# GATE 1: INDEPENDENT VERIFICATION OF DEPTH, BUDGET, CLUSTER, PROFILE, FILM
# =============================================================================


def run_gate1a_depth() -> dict:
    """Exact Fraction all-matching variational depth bound (independent Depth.py)."""
    D_dim = 4
    zero = (0,) * D_dim
    e_unit = (1, 0, 0, 0)
    dirs = [tuple(sgn * int(j == i) for j in range(D_dim)) for i in range(D_dim) for sgn in (-1, 1)]
    K_f = delta_f = F(1, 4)
    C_f = 8 * K_f + delta_f

    def B_f(de: F) -> F:
        return (de - delta_f) / 4 - 2 * K_f

    def cls(x):
        return tuple(sorted(map(abs, x), reverse=True))

    def sub(x, y):
        return tuple(i - j for i, j in zip(x, y))

    @lru_cache(None)
    def ball(R: int):
        return [x for x in product(range(-R, R + 1), repeat=D_dim) if sum(map(abs, x)) <= R]

    @lru_cache(None)
    def weights(R: int, de: F):
        points = sorted(set(map(cls, ball(R))) - {zero})
        a = []
        for x in points:
            row = [F(int(x == y)) * (2 * C_f + B_f(de) * int(x == e_unit)) for y in points]
            for h in dirs:
                y = cls(sub(x, h))
                if y in points:
                    row[points.index(y)] -= 2 * K_f
            a.append(row + [F(int(x == e_unit))])
        for k in range(len(a)):
            if a[k][k] <= 0:
                raise RuntimeError("Non-positive pivot in rational shell solve")
            piv = a[k][k]
            a[k] = [x / piv for x in a[k]]
            for i in range(len(a)):
                if i != k and a[i][k]:
                    fac = a[i][k]
                    a[i] = [x - fac * y for x, y in zip(a[i], a[k])]
        N_sc = 10 ** 12
        t_map = {x: round(N_sc * y[-1]) for x, y in zip(points, a)}
        if min(t_map.values()) < 0:
            raise RuntimeError("Negative trial weight")
        w = {x: t_map[cls(x)] for x in ball(R) if x != zero}
        return w, N_sc

    @lru_cache(None)
    def moments(R: int, de: F):
        w, N_sc = weights(R, de)

        @lru_cache(None)
        def w2(x):
            return sum(v * w.get(sub(x, y), 0) for y, v in w.items())

        d1 = w[e_unit]
        d2 = w2(e_unit)
        d3 = sum(v * w2(cls(sub(e_unit, y))) for y, v in w.items())
        m2 = w2(zero)
        m4 = sum(w2(cls(x)) ** 2 for x in ball(2 * R))
        m3 = sum(v * w2(cls(y)) for y, v in w.items())
        d4 = sum(w2(cls(x)) * w2(cls(sub(e_unit, x))) for x in ball(2 * R))
        m4_entry = F(sum(v ** 4 for v in w.values()), N_sc ** 4)
        return (
            tuple(F(j, N_sc ** i) for i, j in ((1, sum(w.values())), (1, d1), (2, d2), (3, d3), (2, m2), (4, m4), (3, m3), (4, d4))),
            m4_entry,
            m2 == sum(x * x for x in w.values()),
        )

    def arcs(u: F, data, m4_entry: F):
        s, x, y, z, a, b, m3, d4 = data
        m3 *= u ** 3
        d4 *= u ** 4
        s *= u
        x *= u
        y *= u ** 2
        z *= u ** 3
        a *= u ** 2
        b *= u ** 4
        if not (0 < s < 1):
            raise RuntimeError(f"Row sum s out of (0,1): {float(s)}")
        tail = b / (1 - s * s)
        r = a + tail
        rlo = a * (1 - 2 * r)
        joint = r * r + (x + z + s * tail) ** 2 + (y + tail) ** 2
        cyc4 = b - 2 * a * a
        t4 = cyc4 + m4_entry * (u ** 4)
        if not (0 <= t4 <= b):
            raise RuntimeError("Invalid 4-cycle bound")
        r = min(r, a * (1 - rlo) + t4 + s * s * tail)
        d3free = z - 2 * x * a + x ** 3
        if d3free < 0 or r >= F(1, 5):
            raise RuntimeError("Invalid 3-step or occupancy condition")
        hop = y * (1 - 3 * r) + max(F(0), d4 - 3 * a * y - 2 * x * m3) * (1 - 5 * r)
        create = x * (1 - 2 * r) + d3free * (1 - 4 * r)
        return r, joint, hop, create

    def depth(u: F, de: F, R: int = 6):
        data, m4e, m2_ok = moments(R, de)
        r, p, hop, create = arcs(u, data, m4e)
        return 8 * (K_f * hop + u * create) - C_f * r - 4 * B_f(de) * p, 8 * create, p, m2_ok

    def width_ub(J: F) -> float:
        return (math.isqrt((6 * F("392.62") * (10 ** 12)) // ((400 ** 2) * J)) + 1) / 1e6

    def cap_h(d_val: F) -> F:
        return 6 * F("392.62") / ((400 * d_val) ** 2)

    # Exact Q3 256-subset verification
    n_q = 8
    W_q = [[F([0, 5, 2, 1][(i ^ j).bit_count()], 100) for j in range(n_q)] for i in range(n_q)]

    def matmul_f(A, B_m):
        return [[sum(x * y for x, y in zip(row, col)) for col in zip(*B_m)] for row in A]

    U_q = matmul_f(W_q, W_q)
    V_q = matmul_f(U_q, W_q)
    T_q = matmul_f(U_q, U_q)

    @lru_cache(None)
    def amp_q(S_mask: int) -> F:
        if not S_mask:
            return F(1)
        k = S_mask & -S_mask
        i = k.bit_length() - 1
        return sum((W_q[i][j] * amp_q(S_mask ^ k ^ (1 << j)) for j in range(n_q) if j != i and (S_mask >> j) & 1), F(0))

    a_q = [amp_q(S) for S in range(1 << n_q)]
    Z_q = sum(q * q for q in a_q)
    r_q = sum(q * q for i, q in enumerate(a_q) if i & 1) / Z_q
    p_q = sum(q * q for i, q in enumerate(a_q) if (i & 3) == 3) / Z_q
    h_q = sum(q * a_q[i ^ 3] for i, q in enumerate(a_q) if (i & 3) == 1) / Z_q
    c_q = sum(q * a_q[i ^ 3] for i, q in enumerate(a_q) if (i & 3) == 0) / Z_q
    R_q, P_q, H_q, C_q = arcs(
        F(1),
        (sum(W_q[0]), W_q[0][1], U_q[0][1], V_q[0][1], U_q[0][0], T_q[0][0], V_q[0][0], T_q[0][1]),
        sum(x ** 4 for x in W_q[0]),
    )
    q3_ok = bool(r_q <= R_q and p_q <= P_q and h_q >= H_q and c_q >= C_q)

    # Direct Delta <= 6.68 table
    ref_rows = []
    m2_all_ok = True
    for U_s in (".010", ".012", ".014", ".016", ".018", ".020", ".022", ".024", ".026", ".029", ".032", ".033"):
        J_v, _, _, m2_ok = depth(F(U_s), F("6.68"))
        m2_all_ok = m2_all_ok and m2_ok
        ref_rows.append({"u": float(U_s), "J_lb": float(J_v), "H_grad_ub": width_ub(J_v)})

    # Shifted-coexistence exclusion table
    lam_f = F("13.86")
    lam_ok = bool(lam_f * lam_f > 8 * 8 * 3)
    excl_rows = []
    excl_ok = True
    for L_val, U_s, Dlt_s in (
        (F(12), ".011", "7"),
        (F(10), ".0132", "7"),
        (F(8), ".0165", "7"),
        (F(6), ".022", "7"),
        (F(11, 2), ".0241", "7.02"),
        (F(5), ".0265", "7.05"),
        (F(9, 2), ".0295", "7.1"),
        (F(4), ".0332", "7.15"),
    ):
        d_f, u_f = F(Dlt_s), F(U_s)
        encl_ok = bool(F("6.67142") + lam_f * u_f + F(".001") / F(".4") <= d_f)
        J_v, c_v, j_v, m2_ok = depth(u_f, d_f)
        slope_v = c_v - lam_f * j_v
        cap_v = cap_h(L_val)
        row_ok = bool(encl_ok and m2_ok and J_v > cap_v and slope_v > 0)
        excl_ok = excl_ok and row_ok
        excl_rows.append(
            {
                "H_grad_min": float(L_val),
                "u_excluded_from": float(U_s),
                "Delta_witness": float(Dlt_s),
                "J_lb": float(J_v),
                "J_cap": float(cap_v),
                "slope_lb": float(slope_v),
                "certified": row_ok,
            }
        )

    shift_caps = []
    for U_s, Dlt_s in ((".022", "7"), (".029", "7.1"), (".033", "7.15")):
        d_f, u_f = F(Dlt_s), F(U_s)
        J_v, c_v, j_v, _ = depth(u_f, d_f)
        shift_caps.append(
            {
                "u": float(U_s),
                "Delta_witness": float(Dlt_s),
                "J_lb": float(J_v),
                "H_grad_ub": width_ub(J_v),
                "slope_lb": float(c_v - lam_f * j_v),
            }
        )

    return {
        "pass": bool(q3_ok and m2_all_ok and lam_ok and excl_ok),
        "q3_exact_check": {
            "pass": q3_ok,
            "exact": {"r": float(r_q), "p": float(p_q), "h": float(h_q), "c": float(c_q)},
            "bounds": {"R_ub": float(R_q), "P_ub": float(P_q), "H_lb": float(H_q), "C_lb": float(C_q)},
        },
        "ref_Delta_6p68": ref_rows,
        "shifted_exclusions": excl_rows,
        "shifted_width_caps": shift_caps,
    }


def run_gate1b_budget(g1a: dict) -> dict:
    """Stress-based hierarchy bounds and load-interval controls (independent Budget.py)."""
    M_val = 392.62
    R_val = 400.0
    j_022 = next(r["J_lb"] for r in g1a["shifted_width_caps"] if abs(r["u"] - 0.022) < 1e-12)
    j_029 = next(r["J_lb"] for r in g1a["shifted_width_caps"] if abs(r["u"] - 0.029) < 1e-12)

    adverse_rows = []
    monotone_ok = True
    for u_v, J_v in ((0.022, j_022), (0.029, j_029)):
        h_max = math.sqrt(6.0 * M_val / J_v) / R_val
        d_list = []
        for D_v in (8, 10, 12):
            m_req = J_v * ((R_val * D_v) ** 2) / 6.0
            h_mono = 0.5 * (D_v + (D_v - 2) - 0.1 * D_v)
            monotone_ok = monotone_ok and (h_mono > h_max)
            d_list.append(
                {
                    "D": D_v,
                    "M_lb_if_H_eq_D": m_req,
                    "Hmax_over_D": h_max / D_v,
                    "eta_ext_ceiling_monotone": 2.0 * h_max / D_v - 1.0,
                    "H_min_monotone_f01": h_mono,
                }
            )
        adverse_rows.append({"u": u_v, "J_lb": J_v, "H_grad_max": h_max, "D_cases": d_list})

    corridor_rows = []
    for u_v in (0.010, 0.012, 0.013, 0.014, 0.015, 0.016, 0.022, 0.029):
        j_ill = 0.875 * (u_v ** 2) + 7.4067 * (u_v ** 4)
        corridor_rows.append(
            {
                "u": u_v,
                "J_illustrative": j_ill,
                "sigma_min_R400": 0.5 * R_val * 8.0 * j_ill,
                "sigma_max_M392": 0.5 * math.sqrt(6.0 * M_val * j_ill),
            }
        )

    h_caps = [
        {"H": h_v, "J_cap": 6.0 * M_val / ((R_val * h_v) ** 2), "sigma_cap": 3.0 * M_val / (R_val * h_v)}
        for h_v in (8, 10, 12)
    ]

    def load_interval(E_map: dict[int, float], d_c: int) -> tuple[float, float]:
        return (
            max((E_map[d_c] - E_map[d_c + i]) / i for i in (1, 2)),
            min((E_map[d_c - i] - E_map[d_c]) / i for i in (1, 2)),
        )

    A_c = {d_i: -(0.7 ** d_i) for d_i in range(6, 11)}
    B_c = {d_i: -v for d_i, v in A_c.items()}
    C_c = {d_i: v - 0.1 * ((-1) ** d_i) for d_i, v in A_c.items()}
    ctrl_rows = []
    for lbl, w_m, exp_open in (("attractive_A", A_c, False), ("repulsive_B", B_c, True), ("parity_pinned_C", C_c, False)):
        lo, hi = load_interval(w_m, 8)
        ctrl_rows.append({"name": lbl, "P_lo": lo, "P_hi": hi, "has_open_interval": bool(lo < hi), "expected": exp_open})

    ctrl_ok = all(r["has_open_interval"] == r["expected"] for r in ctrl_rows) and (C_c[7] > C_c[8] < C_c[9] and C_c[6] < C_c[8])
    return {
        "pass": bool(monotone_ok and ctrl_ok),
        "adverse_u_rows": adverse_rows,
        "illustrative_H8_corridor": corridor_rows,
        "H_caps": h_caps,
        "load_controls": ctrl_rows,
    }


def run_gate1c_cluster() -> dict:
    """Exact integer Bareiss elimination proving the entangled orbital exchange +
    broken-bond operator floor >= 0.221708 per face (independent Cluster.py)."""

    def block(N_occ: int):
        vs = [
            (l, r, v)
            for l, r, v in product(range(2), range(2), product(range(7), repeat=4))
            if sum(v) == 6 and l + r + v[1] + v[2] + 2 * v[3] == N_occ
        ]
        idx_map = {st: i for i, st in enumerate(vs)}
        A = np.zeros((5, len(vs), len(vs)), dtype=np.int64)
        for i, (l, r, v) in enumerate(vs):
            mul = 720
            for n_v in v:
                mul //= math.factorial(n_v)
            A[2, i, i] = -mul * (l - r)
            A[3, i, i] = -mul * (v[2] - v[1])
            if l != r:
                A[0, i, i] += 9 * mul
                A[0, i, idx_map[(r, l, v)]] -= 8 * mul
            for key, n_v in enumerate(v):
                if not n_v:
                    continue
                a, b = divmod(key, 2)

                def move(k_dst: int):
                    w = list(v)
                    w[key] -= 1
                    w[k_dst] += 1
                    return tuple(w)

                if a != b:
                    A[1, i, i] += 9 * mul * n_v
                    A[1, i, idx_map[(l, r, move(2 * b + a))]] -= 8 * mul * n_v
                if a != l:
                    A[4, i, i] += 9 * mul * n_v
                    A[4, i, idx_map[(a, r, move(2 * l + b))]] -= 8 * mul * n_v
                if b != r:
                    A[4, i, i] += 9 * mul * n_v
                    A[4, i, idx_map[(l, b, move(2 * a + r))]] -= 8 * mul * n_v
        return A, bool(np.all(A == A.transpose(0, 2, 1)))

    AS_res = [block(i) for i in range(1, 8)]
    AS = [x[0] for x in AS_res]
    sym_ok = all(x[1] for x in AS_res)

    def accepts(p_int: int, c_int: int, z_int: int) -> tuple[bool, bool]:
        exact_div_ok = True
        for A in AS:
            M = (
                A[0].astype(object) * (6 * c_int * 10 ** 6)
                + A[1].astype(object) * ((10 ** 6 - c_int) * 10 ** 6)
                + A[2].astype(object) * (6 * z_int * 32 * p_int)
                + A[3].astype(object) * ((10 ** 6 - z_int) * 32 * p_int)
                + A[4].astype(object) * (15 * 10 ** 11)
            )
            last = 1
            for i in range(len(M)):
                t_piv = M[i, i]
                if t_piv <= 0:
                    return False, exact_div_ok
                Z_m = t_piv * M[i + 1 :, i + 1 :] - M[i + 1 :, i, None] * M[i, i + 1 :]
                if not bool(np.all(Z_m % last == 0)):
                    exact_div_ok = False
                M[i + 1 :, i + 1 :] = Z_m // last
                last = t_piv
        return True, exact_div_ok

    certs = []
    all_ok = sym_ok
    for name, c_i, z_i, p_i in (
        ("center_bond_only", 1000000, 1000000, 215627),
        ("weighted_14site_cluster", 579179, 633366, 221708),
    ):
        acc_p, div_p = accepts(p_i, c_i, z_i)
        acc_p1, div_p1 = accepts(p_i + 1, c_i, z_i)
        row_ok = bool(acc_p and div_p and (not acc_p1) and div_p1)
        all_ok = all_ok and row_ok
        certs.append(
            {
                "name": name,
                "hamiltonian_frac": c_i / 1e6,
                "tilt_frac": z_i / 1e6,
                "certified_floor": p_i / 1e6,
                "accepts_p": acc_p,
                "rejects_p_plus_1": not acc_p1,
                "exact_bareiss_div": bool(div_p and div_p1),
            }
        )
    return {
        "pass": bool(all_ok),
        "block_sizes": [int(A.shape[1]) for A in AS],
        "sharp_product_orbital": 9.0 / 32.0,
        "gravity_cap_H8": 3.0 * 392.62 / (400.0 * 8.0),
        "certificates": certs,
    }


def run_gate1d_profile_and_scha() -> dict:
    """Independent Profile.py sharp-film diagnostic on L=16, L=32 across D=2..14,
    plus exact padding-invariant SCHA variational gauge surface energy check."""
    Ds = [2, 4, 6, 7, 8, 9, 10, 11, 12, 13, 14]
    profile_runs = {}
    concave_ok = True
    for L_val in (16, 32):
        gb, fb = _uniform_profile(L_val)
        rows = {}
        tab = {}
        for d_v in Ds:
            s = np.r_[0.0, 0.875, np.ones(d_v - 2), 0.875, 0.0]
            gg = 0.5 * (_polar_gauge(s, L_val) - gb * float(np.sum(s)))
            ff = 0.5 * (_wilson_sea(s, L_val) - fb * float(np.sum(s)))
            sig = gg + ff + 0.25 + 0.25 / 8.0
            tab[d_v] = 2.0 * sig
            rows[str(d_v)] = {"D": d_v, "gauge_polar": gg, "wilson_sea": ff, "orbital": 0.28125, "total_per_face": sig}
        sec_diffs = []
        for d_v in range(8, 13):
            for h_v in (1, 2):
                if (d_v - h_v) in tab and (d_v + h_v) in tab:
                    lo = (tab[d_v] - tab[d_v + h_v]) / h_v
                    hi = (tab[d_v - h_v] - tab[d_v]) / h_v
                    c_h = tab[d_v + h_v] + tab[d_v - h_v] - 2.0 * tab[d_v]
                    concave_ok = concave_ok and (lo > hi)
                    sec_diffs.append({"D": d_v, "h": h_v, "P_lo": lo, "P_hi": hi, "C_h": c_h})
        profile_runs[f"L{L_val}"] = {
            "L": L_val,
            "bulk_polar_gauge": gb,
            "bulk_wilson_sea": fb,
            "bulk_endpoint": -gb - fb,
            "films": rows,
            "second_diffs": sec_diffs,
        }

    # Padding-invariant SCHA variational gauge check at L=16 (pad=1,2,4 & D=6..10) and L=32 (D=8)
    e_scha16, c16, phi2_16 = _scha_uniform(16)
    gb16, fb16 = _uniform_profile(16)
    pad_check = []
    scha_all_conv = True
    for pad in (1, 2, 4):
        s_pad = np.r_[np.zeros(pad), 0.875, np.ones(6), 0.875, np.zeros(pad)]
        e_sg, it_sg, conv_sg = _scha_film(s_pad, L=16)
        scha_all_conv = scha_all_conv and conv_sg
        eg_scha = 0.5 * (e_sg - e_scha16 * float(np.sum(s_pad)))
        eg_polar = 0.5 * (_polar_gauge(s_pad, 16) - gb16 * float(np.sum(s_pad)))
        ef_wil = 0.5 * (_wilson_sea(s_pad, 16) - fb16 * float(np.sum(s_pad)))
        pad_check.append(
            {
                "pad": pad,
                "scha_iters": it_sg,
                "scha_converged": conv_sg,
                "scha_gauge_per_face": eg_scha,
                "polar_gauge_per_face": eg_polar,
                "wilson_sea_per_face": ef_wil,
                "scha_total_per_face": 0.28125 + eg_scha + ef_wil,
            }
        )
    scha_pad_drift = max(abs(r["scha_gauge_per_face"] - pad_check[0]["scha_gauge_per_face"]) for r in pad_check)
    polar_pad_drop = pad_check[-1]["polar_gauge_per_face"] - pad_check[0]["polar_gauge_per_face"]

    scha_D = {}
    for d_v in range(6, 11):
        s_d = np.r_[0.0, 0.875, np.ones(d_v - 2), 0.875, 0.0]
        e_sg, _, conv_d = _scha_film(s_d, L=16)
        scha_all_conv = scha_all_conv and conv_d
        e_wf = _wilson_sea(s_d, 16)
        scha_D[d_v] = (e_sg - e_scha16 * float(np.sum(s_d))) + (e_wf - fb16 * float(np.sum(s_d))) + 2.0 * 0.28125
    scha_C1_8 = scha_D[9] + scha_D[7] - 2.0 * scha_D[8]
    scha_C2_8 = scha_D[10] + scha_D[6] - 2.0 * scha_D[8]

    # L=32 sharp D=8 SCHA cross-check
    e_scha32, c32, phi2_32 = _scha_uniform(32)
    _, fb32 = _uniform_profile(32)
    s8 = np.r_[0.0, 0.875, np.ones(6), 0.875, 0.0]
    e_sg32, _, conv_32 = _scha_film(s8, L=32)
    scha_all_conv = scha_all_conv and conv_32
    eg_scha32 = 0.5 * (e_sg32 - e_scha32 * float(np.sum(s8)))
    ef_wil32 = 0.5 * (_wilson_sea(s8, 32) - fb32 * float(np.sum(s8)))

    ok = (
        concave_ok
        and scha_all_conv
        and scha_pad_drift < 1e-10
        and e_scha16 > gb16
        and scha_C1_8 < 0.0
        and scha_C2_8 < 0.0
    )
    return {
        "pass": bool(ok),
        "profile_runs": profile_runs,
        "scha_diagnostic": {
            "L16_uniform_scha": e_scha16,
            "L16_uniform_c": c16,
            "L16_uniform_phi2": phi2_16,
            "L16_scha_minus_polar_bulk": e_scha16 - gb16,
            "L16_pad_invariance_table": pad_check,
            "L16_scha_pad_drift": scha_pad_drift,
            "L16_polar_pad_drop_1_to_4": polar_pad_drop,
            "L16_scha_D8_C1": scha_C1_8,
            "L16_scha_D8_C2": scha_C2_8,
            "L32_uniform_scha": e_scha32,
            "L32_D8_scha_gauge_per_face": eg_scha32,
            "L32_D8_wilson_per_face": ef_wil32,
            "L32_D8_scha_total_per_face": 0.28125 + eg_scha32 + ef_wil32,
        },
    }


def run_gate1e_film() -> dict:
    """Spatial reflection positivity controls for a frozen Pair bridge (independent Film.py)."""

    def one(s_v: float, w_v: float, c_v: float, p_v: float) -> np.ndarray:
        m = 1.0 + 1.5 * s_v - s_v * c_v
        a = w_v + 1j * s_v * p_v
        return np.array([[abs(a) ** 2 + m * m, np.conj(a)], [a, 1.0]], dtype=complex)

    def free_det_err(D_v: int, w_v: float, c_v: float, p_v: float) -> tuple[float, float]:
        s = np.r_[0.0, 0.875, np.ones(D_v - 2), 0.875, 0.0]
        m = 1.0 + 1.5 * s - c_v * s
        a = p_v * s
        diag = np.column_stack((a, -a)).ravel()
        off = np.column_stack((m, np.r_[-0.5 * (s[1:] + s[:-1]), 0.0])).ravel()[:-1]
        h = np.diag(diag) + np.diag(off, 1) + np.diag(off, -1)
        exact = np.linalg.slogdet(w_v * np.eye(len(h)) + 1j * h)
        v = np.diag([1.0, 0.9375 ** 2]) @ one(0.875, w_v, c_v, p_v) @ np.diag([1.0, 0.4375 ** 2]) @ one(0.0, w_v, c_v, p_v)[:, 0]
        M_t = one(1.0, w_v, c_v, p_v)
        min_ev = float(np.linalg.eigvalsh(M_t)[0])
        val = complex(v.conj() @ np.linalg.matrix_power(M_t, D_v - 2) @ v)
        err = float(abs(exact[0] - 1.0) + abs(exact[1] - math.log(val.real)))
        return err, min_ev

    det_res = [
        free_det_err(d_v, w_v, c_v, p_v)
        for d_v, w_v, (c_v, p_v) in product((3, 5, 8, 12), (0.15, 0.7, 2.0), [(3.0, 0.0), (-3.0, 0.0), (1.0, 0.6), (0.4, 1.4)])
    ]
    max_det_err = max(x[0] for x in det_res)
    min_T_eig = min(x[1] for x in det_res)

    # Full-curl confirmation of polar gauge reduction at D=5, L=4
    def confirm_polar(D_v: int, L_v: int) -> float:
        s = np.r_[0.0, 0.875, np.ones(D_v - 2), 0.875, 0.0]
        z = 0.5 * (s[1:] + s[:-1])
        a = 0.02 + 0.98 * (4.0 * s + np.r_[0.0, z] + np.r_[z, 0.0]) / 6.0
        b = 0.02 + 0.98 * z
        d_vec = np.r_[np.repeat(a, 3), b]
        energy = np.zeros(3 * (2 * D_v + 1), dtype=float)
        for k_tup in product(range(L_v), repeat=3):
            p_vec = np.exp(2j * math.pi * np.array(k_tup, dtype=float) / L_v) - 1.0
            C_m = np.zeros((len(energy), len(d_vec)), dtype=complex)
            j = 0
            for layer in range(1, len(s) - 1):
                for mu, nu in combinations(range(3), 2):
                    C_m[j, 3 * layer + mu] = -p_vec[nu]
                    C_m[j, 3 * layer + nu] = p_vec[mu]
                    j += 1
            for layer in range(len(s) - 1):
                for mu in range(3):
                    C_m[j, 3 * layer + mu] = -1.0
                    C_m[j, 3 * (layer + 1) + mu] = 1.0
                    C_m[j, 3 * len(s) + layer] = -p_vec[mu]
                    j += 1
            U_s, S_s, _ = np.linalg.svd(C_m * np.sqrt(d_vec), full_matrices=False)
            energy += (np.abs(U_s) ** 2) @ S_s / float(L_v ** 3)
        full_e = sum(_rotor(float(h_v), float(w_v)) for h_v, w_v in zip(energy, np.repeat(np.r_[s[1:-1], z], 3)))
        return abs(full_e - _polar_gauge(s, L_v))

    full_curl_err = confirm_polar(5, 4)

    # Clifford algebra + seam reflection checks
    I2 = np.eye(2, dtype=complex)
    sX = np.array([[0, 1], [1, 0]], dtype=complex)
    sY = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sZ = np.array([[1, 0], [0, -1]], dtype=complex)
    B4 = np.kron(sZ, I2)
    alpha4 = [np.kron(sX, sX), np.kron(sX, sY), np.kron(sX, sZ), np.kron(sY, I2)]
    gam_w = 1j * B4 @ alpha4[3]
    gam_sq_err = float(np.max(np.abs(gam_w @ gam_w - np.eye(4))))
    anticomm_err = max(float(np.max(np.abs(a_m @ gam_w + gam_w @ a_m))) for a_m in ([B4] + [1j * B4 @ x for x in alpha4[:3]]))
    proj_min = min(float(np.linalg.eigvalsh(0.5 * (np.eye(4) + sgn * gam_w))[0]) for sgn in (-1.0, 1.0))
    no_id_seam_min = float(np.linalg.eigvalsh(0.5 * gam_w)[0])

    def seam_energy(A_ph: np.ndarray, C_ph: np.ndarray) -> float:
        L_w = len(A_ph) + len(C_ph)
        s = np.r_[0.0, 0.875, np.ones(L_w - 4), 0.875, 0.0]
        phases = np.concatenate([A_ph, C_ph[::-1]], axis=0)
        H = np.zeros((32 * L_w, 32 * L_w), dtype=complex)
        for w_i in range(L_w):
            for x_i in range(8):
                a_sl = slice(4 * (8 * w_i + x_i), 4 * (8 * w_i + x_i) + 4)
                H[a_sl, a_sl] = (1.0 + 1.5 * s[w_i]) * B4
                for mu in range(4):
                    if mu == 3:
                        if w_i + 1 == L_w:
                            continue
                        b_sl = slice(4 * (8 * (w_i + 1) + x_i), 4 * (8 * (w_i + 1) + x_i) + 4)
                        z_w = 0.5 * (s[w_i] + s[w_i + 1])
                    else:
                        b_sl = slice(4 * (8 * w_i + (x_i ^ (1 << mu))), 4 * (8 * w_i + (x_i ^ (1 << mu))) + 4)
                        z_w = s[w_i] * np.exp(1j * phases[w_i, x_i, mu])
                    W_h = -z_w * (B4 + 1j * alpha4[mu]) / 2.0
                    H[a_sl, b_sl] += W_h
                    H[b_sl, a_sl] += W_h.conj().T
        return float(-0.5 * np.sum(np.abs(np.linalg.eigvalsh(H))) / 8.0)

    A_ph = np.sin(np.arange(4 * 24, dtype=float).reshape(4, 8, 3) * 1.73 + 0.31)
    C_ph = np.cos(np.arange(5 * 24, dtype=float).reshape(5, 8, 3) * 2.53 + 0.2)
    seam_rows = []
    for sc in (0.0, 0.3, 1.0, 2.0):
        a_s, c_s = A_ph * sc, C_ph * sc
        exc = 2.0 * seam_energy(a_s, c_s) - seam_energy(a_s, a_s) - seam_energy(c_s, c_s)
        seam_rows.append({"scale": sc, "reflected_excess": exc})

    d_toy = np.arange(6, 11, dtype=float)
    same_toy = -np.log(1.0 + 0.8 ** d_toy)
    opp_toy = -np.log(1.0 - 0.8 ** d_toy)
    toy_same_c2 = float(same_toy[0] + same_toy[4] - 2.0 * same_toy[2])
    toy_opp_c2 = float(opp_toy[0] + opp_toy[4] - 2.0 * opp_toy[2])

    ok = (
        max_det_err < 2e-12
        and min_T_eig > -1e-13
        and full_curl_err < 1e-10
        and gam_sq_err < 1e-14
        and anticomm_err < 1e-14
        and proj_min > -1e-14
        and no_id_seam_min < -0.4
        and all(r["reflected_excess"] >= -1e-10 for r in seam_rows)
        and toy_same_c2 < 0.0
        and toy_opp_c2 > 0.0
    )
    return {
        "pass": bool(ok),
        "max_48_det_err": max_det_err,
        "min_T_eig": min_T_eig,
        "full_curl_vs_polar_err": full_curl_err,
        "clifford_gam_sq_err": gam_sq_err,
        "clifford_anticomm_err": anticomm_err,
        "wilson_proj_min_eig": proj_min,
        "no_identity_seam_min_eig": no_id_seam_min,
        "nonuniform_seam_rows": seam_rows,
        "toy_same_C2": toy_same_c2,
        "toy_opp_C2": toy_opp_c2,
    }


# =============================================================================
# GATE 2: ESCAPE HATCH B — SOFTENED-INTERFACE TENSION & CHIRAL ZERO MODE
# =============================================================================


def run_gate2_escape_hatch_b(g1c: dict, g1d: dict) -> dict:
    """Test whether continuous product-state interface softening lowers surface tension
    from 0.41835 into u=0.014's [0.2749, 0.3181] corridor, compare Cluster.py orbital
    floor + sharp medium as an orientation diagnostic, and verify domain-wall fermion
    splitting, wall localization, and opposite-wall chirality."""
    e_scha16 = g1d["scha_diagnostic"]["L16_uniform_scha"]
    fb16 = g1d["profile_runs"]["L16"]["bulk_wilson_sea"]

    def soft_face(th_trans: np.ndarray, u_val: float, D_core: int = 6, L_val: int = 16) -> dict:
        th = np.r_[0.0, 0.0, th_trans, np.full(D_core, 0.5 * math.pi), th_trans[::-1], 0.0, 0.0]
        n = np.sin(th) ** 2
        n_pad = np.r_[0.0, n, 0.0]
        s = n * (6.0 * n + n_pad[:-2] + n_pad[2:]) / 8.0
        e_swap = 0.25 * float(np.sum(np.sin(np.diff(th)) ** 2))
        e_bb = 0.25 * float(np.sum(n - s))
        s2 = np.sin(2.0 * th)
        e_u = -u_val * (1.5 * float(np.sum(s2 * s2)) + 0.5 * float(np.sum(s2[:-1] * s2[1:])))
        e_g, _, conv_g = _scha_film(s, L=L_val)
        e_f = _wilson_sea(s, L_val)
        g_exc = 0.5 * (e_g - e_scha16 * float(np.sum(s)))
        f_exc = 0.5 * (e_f - fb16 * float(np.sum(s)))
        tot = 0.5 * (e_swap + e_bb + e_u) + g_exc + f_exc
        return {
            "total_per_face": tot,
            "swap": 0.5 * e_swap,
            "broken_bond": 0.5 * e_bb,
            "pair_flip_u": 0.5 * e_u,
            "scha_gauge": g_exc,
            "scha_converged": conv_g,
            "wilson_sea": f_exc,
            "n_trans": [float(math.sin(x) ** 2) for x in th_trans],
        }

    # 1-layer angle scan at u=0.014
    scan_1layer = []
    for frac in (0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0):
        th1 = frac * 0.5 * math.pi
        r = soft_face(np.array([th1]), u_val=0.014)
        r["frac_pi_over_2"] = frac
        r["theta"] = th1
        scan_1layer.append(r)

    # Multi-layer Nelder-Mead optimizations at u=0.014 and u=0.022 (m=1, 2)
    opt_results = []
    for u_val in (0.014, 0.022):
        for m_tr in (1, 2):
            x0 = np.linspace(0.3, 1.2, m_tr)
            res = minimize(
                lambda x: soft_face(np.clip(x, 0.0, 0.5 * math.pi), u_val=u_val)["total_per_face"],
                x0,
                method="Nelder-Mead",
                options={"xatol": 1e-4, "fatol": 1e-6, "maxiter": 300},
            )
            x_opt = np.clip(res.x, 0.0, 0.5 * math.pi)
            ev = soft_face(x_opt, u_val=u_val)
            ev["u"] = u_val
            ev["m_transition_layers"] = m_tr
            ev["theta_opt"] = [float(v) for v in x_opt]
            opt_results.append(ev)

    sharp_tot = scan_1layer[0]["total_per_face"]
    # Snapping check: every intermediate scan point exceeds sharp_tot and all optimizations stay >= sharp_tot - 1e-5
    mid_barrier_ok = all(r["total_per_face"] > sharp_tot + 0.005 for r in scan_1layer[1:-1])
    snap_sharp_ok = all(r["total_per_face"] >= sharp_tot - 1e-5 for r in opt_results)

    # Composite comparison of Cluster.py orbital operator floor + sharp gauge+Wilson sea vs u=0.014 corridor
    orb_floor = next(c["certified_floor"] for c in g1c["certificates"] if c["name"] == "weighted_14site_cluster")
    scha_g_32 = g1d["scha_diagnostic"]["L32_D8_scha_gauge_per_face"]
    wil_32 = g1d["scha_diagnostic"]["L32_D8_wilson_per_face"]
    polar_g_32 = g1d["profile_runs"]["L32"]["films"]["8"]["gauge_polar"]
    composite_scha = orb_floor + scha_g_32 + wil_32
    composite_polar = orb_floor + polar_g_32 + wil_32
    u014_cap = 0.5 * math.sqrt(6.0 * 392.62 * (0.875 * 0.014 ** 2 + 7.4067 * 0.014 ** 4))

    # Localized domain-wall chiral fermion zero mode at k_|| = 0 across D = 4..12
    # Measure exact wall localization and opposite-wall chirality Gamma_2 = i B2 W2 = -sigma_y
    B2 = np.diag([1.0, -1.0])
    W2 = np.array([[0.0, 1.0], [1.0, 0.0]])
    Gam2 = 1j * B2 @ W2
    chiral_rows = []
    for D_v in (4, 6, 8, 10, 12):
        s = np.r_[0.0, 0.0, 0.875, np.ones(D_v - 2), 0.875, 0.0, 0.0]
        n_lay = len(s)
        m_eff = 1.0 + 1.5 * s - 3.0 * s
        h = np.kron(np.diag(0.5 * (s[1:] + s[:-1]), 1), -(B2 + 1j * W2) / 2.0)
        h = h + h.conj().T + np.kron(np.diag(m_eff), B2)
        evals, evecs = np.linalg.eigh(h)
        order = np.argsort(np.abs(evals))
        V0 = evecs[:, order[:2]]
        # Diagonalize chirality operator Gamma_2 inside the 2D near-zero subspace
        G_sub = V0.conj().T @ np.kron(np.eye(n_lay), Gam2) @ V0
        g_vals, g_vecs = np.linalg.eigh(0.5 * (G_sub + G_sub.conj().T))
        psi_ch = V0 @ g_vecs
        # Layer density profiles for chirality -1 (col 0) and +1 (col 1) modes
        dens_m = np.sum(np.abs(psi_ch[:, 0].reshape(n_lay, 2)) ** 2, axis=1)
        dens_p = np.sum(np.abs(psi_ch[:, 1].reshape(n_lay, 2)) ** 2, axis=1)
        # Left wall layers: indices 1,2,3; right wall layers: indices n_lay-4, n_lay-3, n_lay-2
        left_w = float(np.sum(dens_m[: n_lay // 2]))
        right_w = float(np.sum(dens_p[n_lay // 2 :]))
        wall_peak_m = int(np.argmax(dens_m))
        wall_peak_p = int(np.argmax(dens_p))
        chiral_rows.append(
            {
                "D": D_v,
                "E_chiral": float(abs(evals[order[0]])),
                "E_chiral_partner": float(abs(evals[order[1]])),
                "E_first_bulk": float(abs(evals[order[2]])),
                "chiral_over_bulk": float(abs(evals[order[0]]) / abs(evals[order[2]])),
                "gamma_w_eigs": [float(g_vals[0]), float(g_vals[1])],
                "chiral_minus_left_half_weight": left_w,
                "chiral_plus_right_half_weight": right_w,
                "chiral_minus_peak_layer": wall_peak_m,
                "chiral_plus_peak_layer": wall_peak_p,
            }
        )
    chiral_decay_ok = all(
        abs(chiral_rows[i]["E_chiral"] / chiral_rows[i + 1]["E_chiral"] - 4.0) < 0.05 for i in range(len(chiral_rows) - 1)
    )
    chiral_d8 = next(r for r in chiral_rows if r["D"] == 8)
    chiral_loc_ok = (
        abs(chiral_d8["gamma_w_eigs"][0] + 1.0) < 1e-3
        and abs(chiral_d8["gamma_w_eigs"][1] - 1.0) < 1e-3
        and min(
            max(chiral_d8["chiral_minus_left_half_weight"], 1.0 - chiral_d8["chiral_minus_left_half_weight"]),
            max(chiral_d8["chiral_plus_right_half_weight"], 1.0 - chiral_d8["chiral_plus_right_half_weight"]),
        )
        > 0.99
        and abs(chiral_d8["chiral_plus_peak_layer"] - chiral_d8["chiral_minus_peak_layer"]) >= 6
    )

    return {
        "pass": bool(mid_barrier_ok and snap_sharp_ok and chiral_decay_ok and chiral_d8["chiral_over_bulk"] < 0.005 and chiral_loc_ok),
        "sharp_total_per_face_L16": sharp_tot,
        "scan_1layer_u014": scan_1layer,
        "optimizations": opt_results,
        "cluster_floor_plus_sharp_medium": {
            "orbital_operator_floor": orb_floor,
            "L32_scha_gauge_plus_wilson": scha_g_32 + wil_32,
            "L32_polar_gauge_plus_wilson": polar_g_32 + wil_32,
            "composite_scha_floor_diagnostic": composite_scha,
            "composite_polar_floor_diagnostic": composite_polar,
            "u014_illustrative_H8_cap": u014_cap,
            "excess_above_u014_cap_scha": composite_scha - u014_cap,
            "excess_above_u014_cap_polar": composite_polar - u014_cap,
            "qualification": (
                "Cluster.py bounds only the orbital exchange+broken-bond operator; adding sharp-interface "
                "SCHA/polar gauge + U=1 Wilson sea is an orientation diagnostic, not a rigorous lower bound "
                "on entangled medium+orbital tension."
            ),
        },
        "domain_wall_chiral_zero_mode": chiral_rows,
    }


# =============================================================================
# GATE 3: ESCAPE HATCH A — MOBILE 3-STATE SIGN TRANSMISSION C_h[E+- - E++]
# =============================================================================


def _wilson_4d_defect(L: int, defect_sites: tuple[tuple[int, int, int, int], ...]) -> tuple[float, float]:
    """Exact U=1 4-component Wilson-Dirac vacuum energy on antiperiodic L^4 with
    specified inactive hole sites (n=0) inside an active bulk (n=1)."""
    N = L ** 4
    I2 = np.eye(2, dtype=complex)
    sX = np.array([[0, 1], [1, 0]], dtype=complex)
    sY = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sZ = np.array([[1, 0], [0, -1]], dtype=complex)
    B4 = np.kron(sZ, I2)
    alpha4 = [np.kron(sX, sX), np.kron(sX, sY), np.kron(sX, sZ), np.kron(sY, I2)]

    n_arr = np.ones((L, L, L, L), dtype=float)
    for ds in defect_sites:
        n_arr[ds] = 0.0
    s_arr = np.zeros_like(n_arr)
    for mu in range(4):
        s_arr += np.roll(n_arr, 1, axis=mu) + np.roll(n_arr, -1, axis=mu)
    s_arr = n_arr * (s_arr / 8.0)

    def idx(x):
        return ((x[0] * L + x[1]) * L + x[2]) * L + x[3]

    H = np.zeros((4 * N, 4 * N), dtype=complex)
    for x in product(range(L), repeat=4):
        i = idx(x)
        si = s_arr[x]
        H[4 * i : 4 * i + 4, 4 * i : 4 * i + 4] = (1.0 + 1.5 * si) * B4
        for mu in range(4):
            y = list(x)
            sgn = -1.0 if y[mu] + 1 == L else 1.0
            y[mu] = (y[mu] + 1) % L
            yt = tuple(y)
            j = idx(yt)
            z = 0.5 * (si + s_arr[yt])
            W_h = -sgn * z * (B4 + 1j * alpha4[mu]) / 2.0
            H[4 * i : 4 * i + 4, 4 * j : 4 * j + 4] += W_h
            H[4 * j : 4 * j + 4, 4 * i : 4 * i + 4] += W_h.conj().T
    evals = np.linalg.eigvalsh(H)
    e_sea = float(2.0 * np.sum(1.0 + 1.5 * s_arr) - 0.5 * np.sum(np.abs(evals)))
    return e_sea, float(np.sum(s_arr))


def _solve_mobile_column_ed(
    D_v: int,
    right_sign: int,
    u_val: float,
    transverse_A: int = 6,
    include_walls: bool = False,
    E_hole_med: float = 0.0,
    K_v: float = 0.25,
    delta_v: float = 0.25,
    nu_v: float = 1.0,
) -> float:
    """Exact full 3^N sparse diagonalization of the 3-state {0:+, 1:A, 2:-} mobile
    normal column across an active slab of width D_v."""
    N = D_v + 2 if include_walls else D_v
    dim = 3 ** N
    idx = np.arange(dim, dtype=np.int64)
    states = np.empty((dim, N), dtype=np.int64)
    tmp = idx.copy()
    for i in range(N - 1, -1, -1):
        states[:, i] = tmp % 3
        tmp //= 3

    left_b = 0
    right_b = right_sign
    trans_type = np.array(([left_b] + [1] * D_v + [right_b]) if include_walls else ([1] * N), dtype=np.int64)

    ext = np.empty((dim, N + 2), dtype=np.int64)
    ext[:, 0] = left_b
    ext[:, 1 : N + 1] = states
    ext[:, N + 1] = right_b
    n_ext = (ext == 1).astype(np.float64)
    a_b, b_b = ext[:, :-1], ext[:, 1:]
    neq_n = (a_b != b_b).astype(np.float64)
    pm_n = (((a_b == 0) & (b_b == 2)) | ((a_b == 2) & (b_b == 0))).astype(np.float64)
    diag = np.sum(K_v * neq_n + nu_v * pm_n + (delta_v / 8.0) * ((n_ext[:, :-1] - n_ext[:, 1:]) ** 2), axis=1)

    if transverse_A > 0:
        tt = trans_type[None, :]
        neq_t = (states != tt).astype(np.float64)
        pm_t = (((states == 0) & (tt == 2)) | ((states == 2) & (tt == 0))).astype(np.float64)
        n_t = (tt == 1).astype(np.float64)
        n_s = (states == 1).astype(np.float64)
        diag += transverse_A * np.sum(K_v * neq_t + nu_v * pm_t + (delta_v / 8.0) * ((n_s - n_t) ** 2), axis=1)

    if E_hole_med > 0.0:
        holes = np.sum((states[:, 1 : D_v + 1] if include_walls else states) != 1, axis=1)
        diag += E_hole_med * holes

    ref_state = ([left_b] + [1] * D_v + [right_b]) if include_walls else ([1] * D_v)
    ref_idx = 0
    for v_s in ref_state:
        ref_idx = ref_idx * 3 + v_s
    diag -= diag[ref_idx]

    rows = [idx]
    cols = [idx]
    vals = [diag]
    pow3 = 3 ** np.arange(N - 1, -1, -1, dtype=np.int64)
    for i in range(N - 1):
        si = states[:, i]
        sj = states[:, i + 1]
        m_sw = si != sj
        if np.any(m_sw):
            r = idx[m_sw]
            c = r + (sj[m_sw] - si[m_sw]) * pow3[i] + (si[m_sw] - sj[m_sw]) * pow3[i + 1]
            rows.append(r)
            cols.append(c)
            vals.append(np.full(len(r), -K_v, dtype=np.float64))
        if u_val != 0.0:
            m_aa = (si == 1) & (sj == 1)
            if np.any(m_aa):
                r = idx[m_aa]
                for tgt in (0, 2):
                    c = r + (tgt - 1) * (pow3[i] + pow3[i + 1])
                    rows.append(r)
                    cols.append(c)
                    vals.append(np.full(len(r), -u_val, dtype=np.float64))
                    rows.append(c)
                    cols.append(r)
                    vals.append(np.full(len(r), -u_val, dtype=np.float64))

    H = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(dim, dim)).tocsr()
    if dim <= 750:
        return float(np.linalg.eigvalsh(H.toarray())[0])
    # Shift by -1.0 and initialize deterministic v0 on ref_idx so an isolated 0.0
    # block (e.g. u=0 core-only) is never annihilated by Krylov multiplication.
    H_shift = H - coo_matrix((np.ones(dim, dtype=np.float64), (idx, idx)), shape=(dim, dim)).tocsr()
    v0 = np.full(dim, 1e-3 / math.sqrt(dim), dtype=np.float64)
    v0[ref_idx] = 1.0
    return float(eigsh(H_shift, k=1, which="SA", v0=v0, tol=1e-13, maxiter=5000)[0][0]) + 1.0


def _delocalized_4d_1hole(D_v: int, dE_med_hole: float, L_trans: int = 16, K_v: float = 0.25, delta_v: float = 0.25, nu_v: float = 1.0) -> tuple[float, float, float]:
    """4D transversely-delocalized (BZ_3-integrated) single-hole K-swap sign
    transmission (independent-particle approximation omitting r=0 contact, using the
    corrected opposite-sign face energy K + nu = 1.25 and cancellation-free rank-1
    resolvent difference)."""
    cs, _, ws = _trans_bz3(L_trans, ap=False)
    e_trans = 6.0 * (K_v + delta_v / 8.0) - 2.0 * K_v * cs
    e_norm_pair = 2.0 * (K_v + delta_v / 8.0)
    dV_opp = K_v + nu_v  # exact (+t) + (K + nu - t) = K + nu = 1.25
    dE_med_face = 0.875 * dE_med_hole
    e_pp = 0.0
    e_pm = 0.0
    dE_exact = 0.0
    rhs = np.zeros(D_v, dtype=float)
    rhs[0] = 1.0
    off = np.diag(np.full(D_v - 1, -K_v), 1) + np.diag(np.full(D_v - 1, -K_v), -1)
    for et, wt in zip(e_trans, ws):
        et_f, wt_f = float(et), float(wt)
        d_pp = np.full(D_v, 2.0 * et_f + e_norm_pair + dE_med_hole, dtype=float)
        d_pp[0] = 2.0 * et_f + dE_med_face
        d_pp[-1] = 2.0 * et_f + dE_med_face
        d_pm = d_pp.copy()
        d_pm[-1] += dV_opp
        x_pp = np.linalg.solve(np.diag(d_pp) + off, rhs)
        x_pm = np.linalg.solve(np.diag(d_pm) + off, rhs)
        e_pp += wt_f * (-2.0 * (K_v ** 2) * float(x_pp[0]))
        e_pm += wt_f * (-2.0 * (K_v ** 2) * float(x_pm[0]))
        # Exact rank-1 resolvent identity: e_0^T (H_pp^-1 - H_pm^-1) e_0 = dV_opp * x_pp[-1] * x_pm[-1]
        dE_exact += wt_f * (2.0 * (K_v ** 2) * dV_opp * float(x_pp[-1]) * float(x_pm[-1]))
    return e_pp, e_pm, dE_exact


def _delocalized_4d_2hole_u(D_v: int, u_val: float, dE_med_hole: float, L_trans: int = 16, K_v: float = 0.25, delta_v: float = 0.25, nu_v: float = 1.0) -> tuple[float, float, float]:
    """4D transversely-delocalized (BZ_3-integrated) O(u^2) 2-hole pair-flip sign
    transmission in the independent-hole (free two-particle resolvent) approximation,
    with exact coherent source V_tot(q) = V_norm - sqrt(2) * u * c_q * I_D, corrected
    opposite-sign face energy K + nu = 1.25, and cancellation-free double-resolvent
    difference (preserving exact u^2 scaling to D=10)."""
    cs, _, ws = _trans_bz3(L_trans, ap=False)
    e_trans = 6.0 * (K_v + delta_v / 8.0) - 2.0 * K_v * cs
    e_norm_pair = 2.0 * (K_v + delta_v / 8.0)
    dV = K_v + nu_v  # exact (+t) + (K + nu - t) = K + nu = 1.25
    dE_med_face = 0.875 * dE_med_hole

    V_norm = np.zeros((D_v, D_v), dtype=float)
    for w_i in range(D_v - 1):
        V_norm[w_i, w_i + 1] = -u_val / math.sqrt(2.0)
        V_norm[w_i + 1, w_i] = -u_val / math.sqrt(2.0)

    Us, Cnorms, Eabs = {}, {}, {}
    off = np.diag(np.full(D_v - 1, -K_v), 1) + np.diag(np.full(D_v - 1, -K_v), -1)
    for Lr in (0, 1):
        for Rr in (0, 1):
            d1 = np.full(D_v, e_norm_pair + dE_med_hole, dtype=float)
            d1[0] = dE_med_face + (dV if Lr else 0.0)
            d1[-1] = dE_med_face + (dV if Rr else 0.0)
            ev, U = np.linalg.eigh(np.diag(d1) + off)
            Us[(Lr, Rr)] = U
            Cnorms[(Lr, Rr)] = U.T @ V_norm @ U
            Eabs[(Lr, Rr)] = ev[:, None] + ev[None, :]

    def apply_G(key, M_mat: np.ndarray, et_f: float) -> np.ndarray:
        U = Us[key]
        return U @ ((U.T @ M_mat @ U) / (Eabs[key] + 2.0 * et_f)) @ U.T

    def apply_dM(M_mat: np.ndarray, end_idx: int) -> np.ndarray:
        out_m = np.zeros_like(M_mat)
        out_m[end_idx, :] += dV * M_mat[end_idx, :]
        out_m[:, end_idx] += dV * M_mat[:, end_idx]
        return out_m

    e_pp = 0.0
    e_pm = 0.0
    dE_exact = 0.0
    for cq, et, wt in zip(cs, e_trans, ws):
        cq_f, et_f, wt_f = float(cq), float(et), float(wt)
        Xs = {}
        for key in ((0, 0), (0, 1), (1, 0), (1, 1)):
            C_tot = Cnorms[key].copy()
            np.fill_diagonal(C_tot, np.diag(C_tot) - math.sqrt(2.0) * u_val * cq_f)
            denom = Eabs[key] + 2.0 * et_f
            val_k = -float(np.sum((C_tot ** 2) / denom))
            if key in ((0, 0), (1, 1)):
                e_pp += wt_f * val_k
            else:
                e_pm += wt_f * val_k
            U = Us[key]
            Xs[key] = U @ (C_tot / denom) @ U.T
        dX_0 = apply_G((0, 0), apply_dM(Xs[(0, 1)], D_v - 1), et_f)
        dX_1 = apply_G((1, 0), apply_dM(Xs[(1, 1)], D_v - 1), et_f)
        dE_exact += wt_f * (
            2.0 * dV * (float(np.dot(dX_0[0, :], Xs[(1, 0)][0, :])) + float(np.dot(Xs[(0, 1)][0, :], dX_1[0, :])))
        )
    return e_pp, e_pm, dE_exact


def run_gate3_escape_hatch_a(g1d: dict) -> dict:
    """Test Escape Hatch A: mobile 3-state orbital sign transmission C_h[E+- - E++]
    across D=4..10 at u=0.014 and u=0.022 vs frozen concavity from Profile.py."""
    e_u4, s_u4 = _wilson_4d_defect(4, ())
    e_h1, s_h1 = _wilson_4d_defect(4, ((0, 0, 0, 0),))
    e_h2, s_h2 = _wilson_4d_defect(4, ((0, 0, 0, 0), (1, 0, 0, 0)))
    fb4 = e_u4 / s_u4
    dE_f_1hole = e_h1 - fb4 * s_h1
    dE_f_2adj = e_h2 - fb4 * s_h2

    # Frozen reference curvature at D=8, L=32 from Gate 1D
    d8_c1_froz = -next(r["C_h"] for r in g1d["profile_runs"]["L32"]["second_diffs"] if r["D"] == 8 and r["h"] == 1)
    d8_c2_froz = -next(r["C_h"] for r in g1d["profile_runs"]["L32"]["second_diffs"] if r["D"] == 8 and r["h"] == 2)

    # 3B: Exact full 3^N sparse ED columns
    ed_series = {}
    for name, kw, Ds in (
        ("4d_core_u014", dict(u_val=0.014, transverse_A=6, include_walls=False), [4, 5, 6, 7, 8, 9, 10]),
        ("4d_core_u022", dict(u_val=0.022, transverse_A=6, include_walls=False), [4, 5, 6, 7, 8, 9, 10]),
        ("4d_core_walls_u014", dict(u_val=0.014, transverse_A=6, include_walls=True), [4, 5, 6, 7, 8]),
        ("4d_core_walls_u022", dict(u_val=0.022, transverse_A=6, include_walls=True), [4, 5, 6, 7, 8]),
        ("1d_chain_control_u014", dict(u_val=0.014, transverse_A=0, include_walls=False), [4, 5, 6, 7, 8, 9, 10]),
    ):
        rows = {}
        for d_v in Ds:
            epp = _solve_mobile_column_ed(d_v, 0, **kw)
            epm = _solve_mobile_column_ed(d_v, 2, **kw)
            rows[d_v] = {"E_pp": epp, "E_pm": epm, "dE_pm_minus_pp": epm - epp}
        rec: dict = {"D_rows": {str(k): v for k, v in rows.items()}}
        if 8 in rows and 9 in rows and 10 in rows:
            rec["D8_C1_dE"] = rows[9]["dE_pm_minus_pp"] + rows[7]["dE_pm_minus_pp"] - 2.0 * rows[8]["dE_pm_minus_pp"]
            rec["D8_C2_dE"] = rows[10]["dE_pm_minus_pp"] + rows[6]["dE_pm_minus_pp"] - 2.0 * rows[8]["dE_pm_minus_pp"]
        else:
            rec["D7_C1_dE"] = rows[8]["dE_pm_minus_pp"] + rows[6]["dE_pm_minus_pp"] - 2.0 * rows[7]["dE_pm_minus_pp"]
            rec["D6_C2_dE"] = rows[8]["dE_pm_minus_pp"] + rows[4]["dE_pm_minus_pp"] - 2.0 * rows[6]["dE_pm_minus_pp"]
        ed_series[name] = rec

    # 3C: Exact 4D transversely-delocalized (BZ_3-integrated) 1-hole + 2-hole channels
    deloc_1h = {}
    for lbl, emed in (("E_med_0_optimistic", 0.0), ("E_med_wilson_1hole", dE_f_1hole)):
        rows = {}
        for d_v in range(4, 11):
            epp, epm, dE = _delocalized_4d_1hole(d_v, dE_med_hole=emed, L_trans=16)
            rows[d_v] = {"E_pp": epp, "E_pm": epm, "dE": dE}
        c1 = rows[9]["dE"] + rows[7]["dE"] - 2.0 * rows[8]["dE"]
        c2 = rows[10]["dE"] + rows[6]["dE"] - 2.0 * rows[8]["dE"]
        deloc_1h[lbl] = {
            "E_med": emed,
            "D_rows": {str(k): v for k, v in rows.items()},
            "D8_C1": c1,
            "D8_C2": c2,
            "ratio_C1_vs_frozen": c1 / d8_c1_froz,
            "ratio_C2_vs_frozen": c2 / d8_c2_froz,
        }

    deloc_2h = {}
    for u_val in (0.014, 0.022):
        for lbl, emed in (("E_med_0_optimistic", 0.0), ("E_med_wilson_1hole", dE_f_1hole)):
            key = f"u{int(round(u_val * 1000)):03d}_{lbl}"
            rows = {}
            for d_v in range(4, 11):
                epp, epm, dE = _delocalized_4d_2hole_u(d_v, u_val=u_val, dE_med_hole=emed, L_trans=16)
                rows[d_v] = {"E_pp": epp, "E_pm": epm, "dE": dE}
            c1 = rows[9]["dE"] + rows[7]["dE"] - 2.0 * rows[8]["dE"]
            c2 = rows[10]["dE"] + rows[6]["dE"] - 2.0 * rows[8]["dE"]
            deloc_2h[key] = {
                "u": u_val,
                "E_med": emed,
                "D_rows": {str(k): v for k, v in rows.items()},
                "D8_C1": c1,
                "D8_C2": c2,
                "ratio_C1_vs_frozen": c1 / d8_c1_froz,
                "ratio_C2_vs_frozen": c2 / d8_c2_froz,
            }

    # Combined 1-hole + 2-hole summary at D=8
    comb = {}
    for u_val, u_tag in ((0.014, "u014"), (0.022, "u022")):
        for lbl in ("E_med_0_optimistic", "E_med_wilson_1hole"):
            c1_tot = deloc_1h[lbl]["D8_C1"] + deloc_2h[f"{u_tag}_{lbl}"]["D8_C1"]
            c2_tot = deloc_1h[lbl]["D8_C2"] + deloc_2h[f"{u_tag}_{lbl}"]["D8_C2"]
            comb[f"{u_tag}_{lbl}"] = {
                "D8_C1_combined": c1_tot,
                "D8_C2_combined": c2_tot,
                "shortfall_factor_C1": d8_c1_froz / c1_tot,
                "shortfall_factor_C2": d8_c2_froz / c2_tot,
            }

    ok = (
        dE_f_1hole > 0.80
        and dE_f_2adj > 1.40
        and ed_series["1d_chain_control_u014"]["D8_C1_dE"] > 1e-3
        and comb["u014_E_med_0_optimistic"]["shortfall_factor_C1"] > 10.0
        and comb["u014_E_med_wilson_1hole"]["shortfall_factor_C1"] > 1e6
        and comb["u022_E_med_wilson_1hole"]["shortfall_factor_C1"] > 1e5
    )
    return {
        "pass": bool(ok),
        "wilson_4d_defect_energies": {
            "L": 4,
            "bulk_per_site": fb4,
            "dE_wilson_1hole": dE_f_1hole,
            "dE_wilson_2adj_holes": dE_f_2adj,
        },
        "frozen_L32_D8_concavity_to_beat": {"minus_C1": d8_c1_froz, "minus_C2": d8_c2_froz},
        "exact_3state_ed_columns": ed_series,
        "delocalized_4d_1hole": deloc_1h,
        "delocalized_4d_2hole_u": deloc_2h,
        "combined_D8_shortfall": comb,
    }


# =============================================================================
# GATE 4: PAIRED CONSISTENCY, SENSITIVITY, & MUST-FAIL CONTROLS
# =============================================================================


def run_gate4_controls(g1a: dict, g1b: dict, g1c: dict, g1d: dict, g1e: dict, g3: dict) -> dict:
    # Exact u=0 core-only sign transmission control (must be 0 within float64 noise)
    epp_u0 = _solve_mobile_column_ed(6, 0, u_val=0.0, transverse_A=6, include_walls=False)
    epm_u0 = _solve_mobile_column_ed(6, 2, u_val=0.0, transverse_A=6, include_walls=False)
    u0_core_diff = abs(epm_u0 - epp_u0)

    # Weak-stiffness SCHA variational control: L=4, s=(0, 1e-8, 0) must stay >= -6.1e-9 (exact ground state floor)
    e_weak, it_weak, conv_weak = _scha_film(np.array([0.0, 1e-8, 0.0]), L=4)

    # Exact u^2 scaling check across D=4..10 for Gate 3C Wilson-barrier 2-hole differences
    exp_u2_ratio = (0.022 / 0.014) ** 2
    d14_w = g3["delocalized_4d_2hole_u"]["u014_E_med_wilson_1hole"]["D_rows"]
    d22_w = g3["delocalized_4d_2hole_u"]["u022_E_med_wilson_1hole"]["D_rows"]
    u2_ratios = {str(d_v): float(d22_w[str(d_v)]["dE"] / d14_w[str(d_v)]["dE"]) for d_v in range(4, 11)}
    u2_max_rel_err = max(abs(r / exp_u2_ratio - 1.0) for r in u2_ratios.values())

    must_fail = {
        "cluster_p_plus_1_bareiss_rejection": {
            "triggered": bool(all(c["rejects_p_plus_1"] for c in g1c["certificates"])),
        },
        "film_no_wilson_identity_negative_seam": {
            "min_eig": g1e["no_identity_seam_min_eig"],
            "triggered": bool(g1e["no_identity_seam_min_eig"] < -0.4),
        },
        "budget_attractive_and_parity_pinned_load_rejection": {
            "triggered": bool(
                all(
                    (not r["has_open_interval"])
                    for r in g1b["load_controls"]
                    if r["name"] in ("attractive_A", "parity_pinned_C")
                )
            ),
        },
        "profile_polar_exterior_padding_slack_sensitivity": {
            "drop_pad1_to_pad4": g1d["scha_diagnostic"]["L16_polar_pad_drop_1_to_4"],
            "triggered": bool(g1d["scha_diagnostic"]["L16_polar_pad_drop_1_to_4"] < -0.05),
        },
    }
    positive_consistency = {
        "depth_Q3_exact_256_subset_check": {
            "passed": bool(g1a["q3_exact_check"]["pass"]),
        },
        "scha_exact_exterior_padding_invariance": {
            "max_drift_pad1_2_4": g1d["scha_diagnostic"]["L16_scha_pad_drift"],
            "passed": bool(g1d["scha_diagnostic"]["L16_scha_pad_drift"] < 1e-10),
        },
        "scha_weak_stiffness_variational_control_L4_1e_8": {
            "E_var": e_weak,
            "iters": it_weak,
            "converged": conv_weak,
            "passed": bool(conv_weak and (-6.1e-9 < e_weak <= 0.0)),
        },
        "scha_uniform_upper_ge_polar_lower": {
            "gap": g1d["scha_diagnostic"]["L16_scha_minus_polar_bulk"],
            "passed": bool(g1d["scha_diagnostic"]["L16_scha_minus_polar_bulk"] > 0.0),
        },
        "u0_core_only_zero_sign_transmission": {
            "abs_diff": u0_core_diff,
            "passed": bool(u0_core_diff < 1e-14),
        },
        "delocalized_2hole_u2_scaling_D4_to_D10": {
            "expected_ratio": exp_u2_ratio,
            "ratios": u2_ratios,
            "max_rel_err": u2_max_rel_err,
            "passed": bool(all(d14_w[str(d_v)]["dE"] > 0.0 for d_v in range(4, 11)) and u2_max_rel_err < 1e-3),
        },
    }
    ok = all(v["triggered"] for v in must_fail.values()) and all(v["passed"] for v in positive_consistency.values())
    return {"pass": bool(ok), "must_fail": must_fail, "positive_consistency": positive_consistency}


def main() -> int:
    t0 = time.perf_counter()
    print("=" * 76)
    print("Tier-1 Sprint 16A: Pair Active Mobile-Film, SCHA Tension & Budget Screen")
    print("=" * 76)

    t1a = time.perf_counter()
    g1a = run_gate1a_depth()
    t1a_s = time.perf_counter() - t1a
    c022 = next(r for r in g1a["shifted_width_caps"] if abs(r["u"] - 0.022) < 1e-12)
    c029 = next(r for r in g1a["shifted_width_caps"] if abs(r["u"] - 0.029) < 1e-12)
    print(
        f"[Gate 1A Depth] pass={g1a['pass']} ({t1a_s:.2f}s) | Q3={g1a['q3_exact_check']['pass']} | "
        f"u=0.022 H<={c022['H_grad_ub']:.4f}, u=0.029 H<={c029['H_grad_ub']:.4f}"
    )

    t1b = time.perf_counter()
    g1b = run_gate1b_budget(g1a)
    t1b_s = time.perf_counter() - t1b
    u14 = next(r for r in g1b["illustrative_H8_corridor"] if abs(r["u"] - 0.014) < 1e-12)
    print(
        f"[Gate 1B Budget] pass={g1b['pass']} ({t1b_s:.2f}s) | "
        f"u=0.014 corridor=[{u14['sigma_min_R400']:.4f}, {u14['sigma_max_M392']:.4f}]"
    )

    t1c = time.perf_counter()
    g1c = run_gate1c_cluster()
    t1c_s = time.perf_counter() - t1c
    print(
        f"[Gate 1C Cluster] pass={g1c['pass']} ({t1c_s:.2f}s) | "
        f"certified floors={[c['certified_floor'] for c in g1c['certificates']]}"
    )

    t1d = time.perf_counter()
    g1d = run_gate1d_profile_and_scha()
    t1d_s = time.perf_counter() - t1d
    sd = g1d["scha_diagnostic"]
    p32_8 = g1d["profile_runs"]["L32"]["films"]["8"]
    print(
        f"[Gate 1D Profile+SCHA] pass={g1d['pass']} ({t1d_s:.2f}s) | "
        f"L32 D=8 polar_tot={p32_8['total_per_face']:.5f}, SCHA_tot={sd['L32_D8_scha_total_per_face']:.5f} | "
        f"pad_drift(SCHA)={sd['L16_scha_pad_drift']:.2e} vs drop(polar)={sd['L16_polar_pad_drop_1_to_4']:+.5f}"
    )

    t1e = time.perf_counter()
    g1e = run_gate1e_film()
    t1e_s = time.perf_counter() - t1e
    print(
        f"[Gate 1E Film] pass={g1e['pass']} ({t1e_s:.2f}s) | "
        f"48-det err={g1e['max_48_det_err']:.2e}, curl err={g1e['full_curl_vs_polar_err']:.2e}"
    )

    t2 = time.perf_counter()
    g2 = run_gate2_escape_hatch_b(g1c, g1d)
    t2_s = time.perf_counter() - t2
    cf = g2["cluster_floor_plus_sharp_medium"]
    ch8 = next(r for r in g2["domain_wall_chiral_zero_mode"] if r["D"] == 8)
    print(
        f"[Gate 2 Escape Hatch B] pass={g2['pass']} ({t2_s:.2f}s) | "
        f"sharp={g2['sharp_total_per_face_L16']:.5f}, mid(n=0.5)={g2['scan_1layer_u014'][3]['total_per_face']:.5f} | "
        f"Cluster+SCHA={cf['composite_scha_floor_diagnostic']:.4f} vs u014_cap={cf['u014_illustrative_H8_cap']:.4f} | "
        f"D=8 |E_chiral|={ch8['E_chiral']:.4e} (bulk={ch8['E_first_bulk']:.4f})"
    )

    t3 = time.perf_counter()
    g3 = run_gate3_escape_hatch_a(g1d)
    t3_s = time.perf_counter() - t3
    c14_0 = g3["combined_D8_shortfall"]["u014_E_med_0_optimistic"]
    c14_w = g3["combined_D8_shortfall"]["u014_E_med_wilson_1hole"]
    print(
        f"[Gate 3 Escape Hatch A] pass={g3['pass']} ({t3_s:.2f}s) | "
        f"4^4 Wilson 1-hole={g3['wilson_4d_defect_energies']['dE_wilson_1hole']:.5f} | "
        f"u=0.014 D=8 shortfall vs frozen C1/C2: E_med=0 -> {c14_0['shortfall_factor_C1']:.1f}x/{c14_0['shortfall_factor_C2']:.1f}x; "
        f"E_med=Wilson -> {c14_w['shortfall_factor_C1']:.2e}x/{c14_w['shortfall_factor_C2']:.2e}x"
    )

    t4 = time.perf_counter()
    g4 = run_gate4_controls(g1a, g1b, g1c, g1d, g1e, g3)
    t4_s = time.perf_counter() - t4
    print(f"[Gate 4 Controls] pass={g4['pass']} ({t4_s:.2f}s)")

    all_pass = bool(
        g1a["pass"] and g1b["pass"] and g1c["pass"] and g1d["pass"] and g1e["pass"] and g2["pass"] and g3["pass"] and g4["pass"]
    )
    elapsed = time.perf_counter() - t0

    payload = {
        "sprint": "S16A",
        "title": "Pair Active Sector: Depth/Budget/Cluster/Profile/Film Verification, Padding-Invariant SCHA Gauge Surface Tension, Softened-Interface Screen (Escape Hatch B), & Mobile 3-State Sign-Transmission Screen (Escape Hatch A)",
        "all_pass": all_pass,
        "elapsed_s": elapsed,
        "scope_notes": {
            "exact_rational_theorems": (
                "Gate 1A (Depth) and Gate 1C (Cluster) use exact Fraction/integer arithmetic "
                "with zero floating-point rounding inside the certificates; shifted-coexistence "
                "exclusions remain conditional on Depth.md's coexistence envelope assumptions."
            ),
            "scha_and_wilson_scope": (
                "The SCHA gauge energy is a self-consistent Gaussian variational upper bound on the "
                "pure compact U(1) gauge Hamiltonian for fixed s_w (consistent per-iteration trial "
                "expectation with zero-stiffness flat-rotor handling and convergence check, verified "
                "on weak-stiffness L=4 s=(0, 1e-8, 0)), invariant under exterior zero padding. "
                "Subtracting two upper bounds does not yield a one-sided surface-tension bound; "
                "combined with the U=1 free-link Wilson sea it is a matched surface-energy diagnostic, "
                "not a rigorous bound on the fully interacting gauge+fermion tension or the warped "
                "metric-varied stress tensor."
            ),
            "escape_hatch_a_scope": (
                "Gate 3B performs full 3^N ED on an embedded single normal column (large-D differences "
                "at D >= 8 fall near float64 eigensolver noise ~1e-14 and are unresolved at that level). "
                "Gate 3C integrates the 4D transverse BZ_3 dispersion in the independent-hole (free "
                "two-particle resolvent) approximation with corrected opposite-sign face energy K + nu = 1.25 "
                "and cancellation-free resolvent differences (exact u^2 scaling to D=10). In the 2-hole "
                "channel this free resolvent permits coincident holes and omits same-sign nearest-neighbor "
                "binding (-9/16); in the 1-hole channel omitting r=0 contact does not automatically bound "
                "the second difference C_h; the 0.875 face-barrier scaling is an assumption (and 4^4 bulk "
                "two-hole Wilson defect energy is nonadditive: 1.511 vs 2*0.846). Additional positive gauge "
                "defect stiffness, collective multi-column modes, and nonperturbative interacting gauge+fermion "
                "sign-transmission mechanisms are not modeled in this Tier-1 screen."
            ),
        },
        "gate1a_depth": g1a,
        "gate1b_budget": g1b,
        "gate1c_cluster": g1c,
        "gate1d_profile_and_scha": g1d,
        "gate1e_film": g1e,
        "gate2_escape_hatch_b": g2,
        "gate3_escape_hatch_a": g3,
        "gate4_controls": g4,
        "timings_s": {
            "gate1a": t1a_s,
            "gate1b": t1b_s,
            "gate1c": t1c_s,
            "gate1d": t1d_s,
            "gate1e": t1e_s,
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
