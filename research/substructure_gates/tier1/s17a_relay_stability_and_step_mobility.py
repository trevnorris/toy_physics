#!/usr/bin/env python3
"""Tier-1 Sprint 17A: Active Sector — Independent Verification of TwoHole, Relay,
Dimer, Gravity, and Step; Bulk Crystal/Stripe & L=32/Softening/D=0 Stability of
the K=1/32 Relay Pilot; Composite 2D-Cross-Section U=1 Wilson + SCHA Gauge
1-Layer Step Energy; and Parity-Conserving Quantum 7|8 vs 8|9 Ledge Mobility.

Four independent first-principles physics gates (zero MC, zero AST assertions,
zero _scratch/ reads, 100% self-contained):
  Gate 1: Independent verification of all five active Sprint 17 companions:
          - 1A (TwoHole): High-precision (mpmath dps=32) two-hole contact
            resummation for the specified effective two-hole Hamiltonian on raw
            Pair (K=1/4, u=0.014) across D=6..10 at L=16 (matching S16A one+free
            to <1e-8) and L=32 (E=WILSON), including hard-core exclusion, -9/16
            orbital attraction + 0.18001 additional Wilson contact (= 0.74251
            total attraction), and mobile exterior defect (effective-Hamiltonian
            gap2_lb >= 1.41834 across D=6..10, 1.42438 at D=8; V*lam_max =
            0.1732; C1/C2 deficits 1.70e6x / 2.01e5x), plus exact 1,020-state D=L=4 direct solve (<1e-12).
          - 1B (Relay): Exact Fraction 4D closed-walk shell bounds (conditional
            on the stated auxiliary constants dplus/dminus/e_0) at K=1/32,
            delta=1/4, nu=1, g=0, u=0.010, mu=3/4, v=5/8 (A2_ext in (1.47106,
            1.61330), A2_act > 1.73511, c_Delta > 0.12181); unit-speed flat
            completion w(w+mu)=1 (exact H^2 & ZPE cancellation <2e-13); exact
            1D static planar relay force E_b(D) = 2*sigma_b*(1 +- r^D) verified
            against direct 1D solve (<1e-13) and combined with standalone L=16
            SCHA+Wilson sharp films across D in {1..12, 14, 16} (sharp D=8
            minimum, C1(+-) = +2.180e-4, C2(+-) = +9.944e-4, D=1->2 drop
            +0.001428, 4.39% sigma_b margin; T_stress/H_stress qualified as
            discretization-dependent diagnostics).
          - 1C (Dimer): Exact Fraction finite-u induced-matching variational
            lower bound conditional on the stated energy cap (J_gs >= 0.00014273
            at u=0.010; 0.00027794 at u=0.014 -> H_upper = 7.278 < 8 under the
            assumed M=392.62, R>=400 constraints).
          - 1D (Gravity): Conditional 5D matched thin-wall warped BVP at span=16
            and span=24 (max_constraint_err < 2e-11), reproducing M=300.10..329.12,
            R=418.37..458.82, H=7.985, T=0.53898, and fixed M=392.62 -> u~0.009.
          - 1E (Step): Exact 1D Green-function and two-step real-space check of
            the partial (orbital + relay only) straight-step ledge energy
            (0.078744 isotropic, 0.080202 unit-speed mixed).
  Gate 2: Decisive Relay Kill-Test #1 — Bulk Phase Stability at K=1/32 + Relay,
          L=32 D=1 Cliff Sensitivity, Direct D=0 Wall, and Interface Softening:
          - 2A: All 8 S15A periodic 4D intermediate-density crystals plus
            alternating +A-A and direct +- stripe crystals at K=1/32 + relaxed
            4D H_relay (isotropic and unit-speed mixed), separating (i)
            conditional all-U lower-bound diagnostics (Schur-tail certified on
            float64 8^4 Bloch polar-curl rotor coefficients + U-independent h^2
            fermion lower bound) from (ii) 6^4 (3x6^3) U=1 Bloch diagnostic
            coexistence excess comparisons.
          - 2B: Transverse-volume L=16 -> L=32 sharp-film stability across ALL
            D=1..12 (D=1->2 threshold margin 4.392% -> 4.383%) and direct D=0
            (+|-) contact wall energy (unloaded & loaded margins).
          - 2C: Continuous product-state interface softening (m=1 scan and m=1,2
            optimizations) at K=1/32, u=0.010 + Relay, including the exact
            product-state relay source variance (mu^2 v^2 / 2) * sum n_i (1-n_i)
            for both coherent and incoherent orbital preparations.
  Gate 3: Decisive Relay Kill-Test #2 — Composite Finite-Size 1-Layer Straight-
          Step Energy tau_full & Effective 1D Parity-Conserving Ledge Mobility:
          - 3A: Exact 2D (w open, x periodic) cross-section x (y, z) Bloch
            U=1 Wilson fermion corner energy (Lx=10, 14; L_t=8, 12; 7|8 and 8|9)
            and padding-invariant SCHA gauge corner energy (Lx=L_t=6, 8; 7|8 and
            8|9), each calibrated against matching-BC 1D flat slabs to <1e-12,
            assembling ledge-specific composite tau_full (7|8 and 8|9) and
            geometrically consistent isotropic-capillarity nucleation pairs:
            2D circular (R_c = tau/df, E_c = pi*tau^2/df) and 3D spherical on
            the 3D face (R_c = 2*tau/df, E_c = 16*pi*tau^3/(3*df^2)).
          - 3B: Exact 4D FFT + open-w isotropic-relay point-bump and point-pit
            defect energies on D=8 (+- vs ++), exact parity-conserving (g=0,
            even-N_A) effective 1D quantum ledge ED across N=4, 6, 8, 10 at
            K=1/32, u=0.010 (rapid suppression of degeneracy splitting over
            N=4..10; derived L=32 loaded ++ film bias as same-sign control),
            and open-chain odd-parity isolated domain-wall bandwidth (~4u=0.040
            first-order pair translation, distinct from 4K single-particle hop).
  Gate 4: Paired consistency, sensitivity, and MUST-FAIL controls (K=1/16 v=0.5
          metastable D=1 trap, K=0.10 mu=0.50 false local minimum, TwoHole
          1,020-state direct check, Gravity span convergence, matching-BC 2D-vs-
          1D Wilson & SCHA calibrations, and derived-bias ++ instability controls).
"""

from __future__ import annotations

import json
import math
import os
import time
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement as cmb, product
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from mpmath import mp
from scipy.integrate import simpson, solve_bvp
from scipy.linalg import eigh, eigh_tridiagonal
from scipy.optimize import minimize

RESULTS_PATH = (
    Path(__file__).resolve().parent
    / "results"
    / "s17a_relay_stability_and_step_mobility.json"
)


# =============================================================================
# SHARED STANDALONE GAUGE (SCHA + POLAR ROTOR) AND U=1 WILSON HELPERS
# =============================================================================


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


def _uniform_wilson(L: int) -> float:
    t = np.arange(L, dtype=float) * (2.0 * math.pi / L)
    y = np.cos(t + math.pi / L)
    c = y[:, None] + y
    s_sin = 2.0 - y[:, None] ** 2 - y ** 2
    E = np.sqrt((2.5 - c[:, :, None, None] - c) ** 2 + s_sin[:, :, None, None] + s_sin)
    return float(5.0 - 2.0 * np.mean(E))


def _wilson_sea_1d(s: np.ndarray, L: int) -> float:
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


def _scha_film_1d(s: np.ndarray, L: int = 16, beta: float = 1.6, eps0: float = 0.02, tol: float = 1e-11) -> tuple[float, int, bool]:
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


def _rotor_schur_lb(A_kin: float, z_mag: float) -> float:
    """Exact rational Schur-tail certified LOWER bound on H = A_kin n^2 - z_mag cos(Phi)."""
    if z_mag == 0.0:
        return 0.0
    A_r = F(math.floor(A_kin * 10 ** 10), 10 ** 10)
    P_r = F(math.ceil(0.5 * z_mag * 10 ** 10), 10 ** 10)
    if A_r <= 0 or P_r <= 0:
        raise ValueError(f"Invalid rotor params A={A_kin}, z={z_mag}")
    n = np.arange(-16, 17, dtype=float)
    y_est = float(eigh_tridiagonal(float(A_r) * n * n, np.full(len(n) - 1, -float(P_r)), eigvals_only=True)[0])
    c_r = F(int(-y_est * 10 ** 8) + 5, 10 ** 8)

    def cert(cv: F) -> bool:
        t = A_r * (17 ** 2) - 2 * P_r + cv
        if t <= 0:
            return False
        for j in range(16, 0, -1):
            t = A_r * (j * j) + cv - (P_r * P_r) / t
            if t <= 0:
                return False
        return bool(cv > 2 * P_r * P_r / t)

    while not cert(c_r):
        c_r += F(1, 10 ** 6)
    return -float(c_r)


def _sharp_medium_table(L: int, D_vals: tuple[int, ...]) -> dict[int, float]:
    """Recompute sharp-film SCHA+Wilson excess + 2*(delta/8) + 2*K_old(0.25) matching S16A/Relay ref[D]."""
    g0 = _scha_uniform(L)[0]
    f0 = _uniform_wilson(L)
    out: dict[int, float] = {}
    for D in D_vals:
        s = np.r_[0.0, np.ones(D), 0.0]
        s[1] -= 0.125
        s[-2] -= 0.125
        g, _, ok = _scha_film_1d(s, L)
        if not ok:
            raise RuntimeError(f"SCHA did not converge for L={L}, D={D}")
        f = _wilson_sea_1d(s, L)
        out[D] = float((g - g0 * s.sum()) + (f - f0 * s.sum()) + 0.5625)
    return out


# =============================================================================
# GATE 1: INDEPENDENT VERIFICATION OF ALL FIVE ACTIVE SPRINT 17 COMPANIONS
# =============================================================================


def run_gate1a_twohole() -> dict:
    """High-precision (mpmath dps=32) two-hole resummation closing raw Pair (K=1/4, u=0.014)."""
    mp.dps = 32
    K_m, delta_m, nu_m = mp.mpf(".25"), mp.mpf(".25"), mp.mpf(1)
    WILSON = mp.mpf(".8456931560422163")
    ATTR = 2 * WILSON - mp.mpf("1.5113745301611345")
    J_c = 2 * K_m + delta_m / 4
    REF_C = (3.004137951734265e-7, 1.6672896450131702e-6)
    u_m = mp.mpf(".014")

    @lru_cache(None)
    def bz_mp(L: int):
        c = [mp.cospi(mp.mpf(2) * j / L) for j in range(L // 2 + 1)]
        res = []
        for t in cmb(range(len(c)), 3):
            w = 1 if t[0] == t[-1] else 3 if len(set(t)) == 2 else 6
            w *= math.prod(1 if j == 0 or 2 * j == L else 2 for j in t)
            res.append((sum(c[j] for j in t), mp.mpf(w) / L ** 3))
        if abs(sum(w for _, w in res) - 1) >= mp.mpf("1e-25"):
            raise RuntimeError("BZ weights failed normalization")
        return res

    def contacts(D: int, L: int, E_med, l_b: int, r_b: int):
        H = mp.diag([E_med + delta_m + 2 * K_m] * D)
        for i, b_flag in [(0, l_b), (D - 1, r_b)]:
            H[i, i] = 7 * E_med / 8 + 6 * delta_m / 8 + b_flag * (K_m + nu_m)
        for i in range(D - 1):
            H[i, i + 1] = H[i + 1, i] = -K_m
        e, U = mp.eigsy(H)
        if e[0] <= 0:
            raise RuntimeError("One-hole gap closed")
        pairs = list(cmb(range(D), 2))
        X = mp.matrix(2 * D - 1, len(pairs))
        Y = mp.matrix(D, len(pairs))
        M = mp.matrix(len(pairs), 1)
        M1 = mp.matrix(len(pairs), 1)
        M2 = mp.matrix(len(pairs), 1)
        cs = bz_mp(L)
        v2 = mp.sqrt(2)
        f_sc = mp.sqrt(mp.mpf(2) / 3)
        for j, (a, b_i) in enumerate(pairs):
            k_sym = 1 if a == b_i else v2
            for i in range(D):
                X[i, j] = k_sym * U[i, a] * U[i, b_i]
                Y[i, j] = f_sc * X[i, j]
                if i < D - 1:
                    X[D + i, j] = k_sym * (U[i, a] * U[i + 1, b_i] + U[i + 1, a] * U[i, b_i]) / v2
            t_e = e[a] + e[b_i] + 12 * K_m
            p = sum(w / (t_e - 4 * K_m * c) for c, w in cs)
            p1 = (t_e * p - 1) / (4 * K_m)
            p2 = t_e * p1 / (4 * K_m)
            M[j], M1[j], M2[j] = p, p1, p2

        def sandwich(A_m, w_v, B_m):
            z = A_m.copy()
            for r_i in range(z.rows):
                for c_i in range(z.cols):
                    z[r_i, c_i] *= w_v[c_i]
            return z * B_m.T

        A_b = sandwich(X, M, X)
        B_b = sandwich(X, M1, Y)
        C_b = sandwich(Y, M2, Y)
        F_mat = mp.matrix(3 * D - 1)
        t_sz = 2 * D - 1
        F_mat[:t_sz, :t_sz] = A_b
        F_mat[:t_sz, t_sz:] = B_b
        F_mat[t_sz:, :t_sz] = B_b.T
        F_mat[t_sz:, t_sz:] = C_b

        Z_fix = sum(U[0, a] ** 2 * sum(w / (e[a] + 6 * delta_m / 8 + 4 * K_m * (3 - c)) for c, w in cs) for a in range(D))

        def surf(x):
            y = x + J_c
            return 1 / (x - 2 * K_m * K_m / (y + mp.sqrt(y * y - 4 * K_m * K_m)))

        Z_mob = sum(U[0, a] ** 2 * sum(w * surf(e[a] + 6 * delta_m / 8 + 4 * K_m * (3 - c)) for c, w in cs) for a in range(D))
        return F_mat, e[0], (-2 * K_m ** 2 * Z_fix, -2 * K_m ** 2 * Z_mob / (1 + J_c * Z_mob))

    def two_solve(D: int, L: int, E_med, l_b: int, r_b: int, Vs: dict):
        G_m, gap, Z_pair = contacts(D, L, E_med, l_b, r_b)
        P_m = G_m[D:, D:]
        B_m = G_m[:D, D:]
        W_m = P_m - B_m.T * (G_m[:D, :D] ** (-1)) * B_m
        lam = float(np.linalg.eigvalsh(np.array(W_m.tolist(), dtype=float))[-1])
        b_v = mp.matrix([1] * (D - 1) + [mp.sqrt(3)] * D)
        out = {"free": (b_v.T * P_m * b_v)[0]}
        for nm, V_v in Vs.items():
            if float(V_v) * lam >= 1.0:
                raise RuntimeError(f"Contact instability in {nm}")
            out[nm] = (b_v.T * mp.lu_solve(mp.eye(W_m.rows) - V_v * W_m, W_m * b_v))[0]
        return gap, Z_pair, out, lam

    # Exact 1,020-state D=L=4 relative-coordinate direct control
    D_c, L_c = 4, 4
    V_full = J_c + ATTR
    _, _, G_dir, _ = two_solve(D_c, L_c, WILSON, 0, 1, {"full": V_full})
    coords = [
        (i, j, *r)
        for i, j in product(range(D_c), repeat=2)
        for r in product(range(L_c), repeat=3)
        if i != j or any(r)
    ]
    ix_c = {a: i for i, a in enumerate(coords)}
    n_c = len(coords)
    H_c = np.zeros((n_c, n_c), dtype=float)
    b_c = np.zeros(n_c, dtype=float)

    def diag_c(i_s: int) -> float:
        return float(
            7 * WILSON / 8 + 6 * (K_m + delta_m / 8) + (K_m + nu_m) * (i_s == D_c - 1)
            if i_s in (0, D_c - 1)
            else WILSON + 8 * K_m + delta_m
        )

    for a_i, t_v in enumerate(coords):
        i_s, j_s, *r_v = t_v
        nn = abs(i_s - j_s) + sum(min(x, L_c - x) for x in r_v) == 1
        H_c[a_i, a_i] = diag_c(i_s) + diag_c(j_s) - (float(V_full) if nn else 0.0)
        b_c[a_i] = 1.0 / math.sqrt(2.0) if nn else 0.0
        for ax, stp in product(range(5), (-1, 1)):
            nbr = list(t_v)
            nbr[ax] += stp
            if ax >= 2:
                nbr[ax] %= L_c
            tgt = ix_c.get(tuple(nbr))
            if tgt is not None:
                H_c[a_i, tgt] -= float(K_m) * (1.0 if ax < 2 else 2.0)
    direct_sym_err = float(np.max(np.abs(H_c - H_c.T)))
    direct_bnorm_err = float(abs(float(b_c @ b_c) - (4 * D_c - 1)))
    direct_res_err = float(abs(float(b_c @ np.linalg.solve(H_c, b_c)) - float(G_dir["full"])))

    def eval_film(L_val: int, E_med) -> dict:
        Vs = {"hc": mp.mpf(0), "bare": J_c}
        if E_med > 0:
            Vs["plusW"] = J_c + ATTR
        rows = {}
        gap2_min = 1e9
        vlam_max = 0.0
        v_top = max(Vs.values())
        for d in range(6, 11):
            vals = [two_solve(d, L_val, E_med, l_b, r_b, Vs) for l_b, r_b in [(0, 0), (0, 1), (1, 1)]]
            g1 = float(min(z[0] for z in vals))
            rad = float(max(z[3] for z in vals))
            gap2_min = min(gap2_min, 2.0 * g1 - max(0.0, float(v_top - 2 * K_m)))
            vlam_max = max(vlam_max, rad * float(v_top))
            row = {"one": (vals[0][1][0], vals[1][1][0]), "one+": (vals[0][1][1], vals[1][1][1])}
            for nm in vals[0][2]:
                a, b_v, c_v = [z[2][nm] for z in vals]
                row[nm] = (-u_m ** 2 * (a + c_v), -u_m ** 2 * 2 * b_v)
            rows[d] = row

        def obs(E_d):
            a = [E_d[8 + h][0] + E_d[8 - h][0] - 2 * E_d[8][0] for h in (1, 2)]
            b = [E_d[8 + h][1] + E_d[8 - h][1] - 2 * E_d[8][1] for h in (1, 2)]
            c = [y - x for x, y in zip(a, b)]
            return {
                "C1_sign": float(c[0]),
                "C2_sign": float(c[1]),
                "C1_pm": float(b[0]),
                "C2_pm": float(b[1]),
                "C1_deficit_factor": float(REF_C[0] / float(c[0])),
                "C2_deficit_factor": float(REF_C[1] / float(c[1])),
            }

        top_name = "plusW" if E_med > 0 else "bare"
        one_free = {d: [x + y for x, y in zip(rows[d]["free"], rows[d]["one"])] for d in rows}
        full_comb = {d: [x + y for x, y in zip(rows[d][top_name], rows[d]["one+"])] for d in rows}
        return {
            "L": L_val,
            "E_med": float(E_med),
            "gap2_lb_min": gap2_min,
            "V_lambda_max": vlam_max,
            "one_plus_free": obs(one_free),
            "full_one_mob_plus_top": obs(full_comb),
        }

    r16_w = eval_film(16, WILSON)
    r16_0 = eval_film(16, mp.mpf(0))
    r32_w = eval_film(32, WILSON)
    s16_exact_w = (1.4418280518577e-13, 6.91643504754258e-12)
    s16_exact_0 = (2.1943742890919708e-8, 2.0449457451271055e-7)
    err_s16_w = max(
        abs(r16_w["one_plus_free"]["C1_sign"] / s16_exact_w[0] - 1.0),
        abs(r16_w["one_plus_free"]["C2_sign"] / s16_exact_w[1] - 1.0),
    )
    err_s16_0 = max(
        abs(r16_0["one_plus_free"]["C1_sign"] / s16_exact_0[0] - 1.0),
        abs(r16_0["one_plus_free"]["C2_sign"] / s16_exact_0[1] - 1.0),
    )
    ok = bool(
        n_c == 1020
        and direct_sym_err < 1e-14
        and direct_bnorm_err < 1e-14
        and direct_res_err < 1e-12
        and err_s16_w < 1e-7
        and err_s16_0 < 1e-7
        and r32_w["gap2_lb_min"] > 1.418
        and r32_w["V_lambda_max"] < 0.2
        and r32_w["full_one_mob_plus_top"]["C1_deficit_factor"] > 1.6e6
        and r32_w["full_one_mob_plus_top"]["C2_deficit_factor"] > 1.9e5
    )
    return {
        "pass": ok,
        "direct_D4_L4": {
            "n_states": n_c,
            "sym_err": direct_sym_err,
            "bnorm_err": direct_bnorm_err,
            "abs_err": direct_res_err,
        },
        "s16_one_plus_free_rel_err": {"E_wilson": err_s16_w, "E_zero": err_s16_0},
        "L16_wilson": r16_w,
        "L16_zero": r16_0,
        "L32_wilson": r32_w,
    }


def run_gate1b_to_1e_relay_dimer_gravity_step() -> dict:
    """Verify Relay.py (rebuilt from standalone SCHA+Wilson), Dimer.py, Gravity.py, Step.py."""
    K = F(1, 32)
    delta = F(1, 4)
    u = F(".01")
    mu = F(3, 4)
    v = F(5, 8)
    dplus = F("6.67142")
    dminus = F("6.4576")
    cost = mu * mu * v * v / 2

    def shell(rho: F) -> tuple[F, F]:
        t = 2 * K
        s = rho + 8 * t
        n = 65
        g = sum(
            F(
                sum(
                    math.comb(2 * j, 2 * k) * math.comb(2 * k, k) ** 2 * math.comb(2 * j - 2 * k, j - k) ** 2
                    for k in range(j + 1)
                )
            )
            * (t / s) ** (2 * j)
            / s
            for j in range(n + 1)
        )
        r_geo = (8 * t / s) ** 2

        def inv(x: F) -> F:
            return 8 * t * t / (s - 1 / x) - t

        lo, hi = inv(g + r_geo ** (n + 1) / (s * (1 - r_geo))), inv(g)
        if not (0 < hi - lo < F("1e-15")):
            raise RuntimeError("Shell enclosure too loose")
        return lo, hi

    a_sh = shell(2 * delta + 2 * cost * 7 / (8 + mu ** 2))[0] + (dminus - delta) / 4
    upper = 4 / (a_sh - F(".1453125") / (a_sh - F("12.95") / 8))
    lower = 4 / (shell(2 * delta + 2 * cost)[1] + (dplus - delta) / 4)
    d_act = 14 * K + 7 * delta / 4 + 15 * F(".9403") / 4 + 2 * cost
    h_act = 16 * K + 2 * delta + 4 * F(".9403") + 2 * cost
    active = 8 / (d_act - 52 * K * K / h_act)
    c_delta_lb = active - upper
    jl, jh = float(lower * u * u), float(upper * u * u)

    # Unit-speed flat-slice completion (4 real oscillators + 1 4-comp neutral Wilson sea)
    m_f, b_f = float(mu), float(v)
    w_u = (math.sqrt(m_f * m_f + 4.0) - m_f) / 2.0
    sx = np.array([[0.0, 1.0], [1.0, 0.0]])
    sy = np.array([[0.0, -1j], [1j, 0.0]])
    sz = np.diag([1.0, -1.0])
    alpha = [np.kron(sx, np.eye(2)), np.kron(sy, np.eye(2)), np.kron(sz, sx), np.kron(sz, sy)]
    B_m = np.kron(sz, sz)
    sym_err = 0.0
    vac_err = 0.0
    for k_v in np.indices((6,) * 4).reshape(4, -1).T * math.pi / 3.0:
        L_k = 2.0 - 2.0 * np.cos(k_v)
        H_k = B_m * (m_f + w_u * float(np.sum(L_k)) / 2.0) + w_u * sum(math.sin(float(p)) * x for p, x in zip(k_v, alpha))
        sq = m_f * m_f + float(np.sum(L_k)) + 0.5 * w_u * w_u * sum(float(L_k[i] * L_k[j]) for i in range(4) for j in range(i))
        sym_err = max(sym_err, float(np.max(np.abs(H_k @ H_k - sq * np.eye(4)))))
        vac_err = max(vac_err, float(abs(float(np.sum(np.linalg.eigvalsh(H_k)[:2])) + 2.0 * math.sqrt(sq))))

    # Exact static 1D relay & direct matrix verification
    kap = math.acosh(1.0 + m_f * m_f / 2.0)
    r_d = math.exp(-kap)
    sigma_b = b_f * b_f * m_f * m_f / (4.0 * math.sinh(kap))

    def relay_e(D: int, opp: bool = True) -> float:
        return 2.0 * sigma_b * (1.0 + (1.0 if opp else -1.0) * (r_d ** D))

    max_direct_e_err = 0.0
    max_direct_p_err = 0.0
    T_r, H_r = 0.0, 0.0
    D_list = (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 16)
    for D in D_list:
        for opp in (False, True):
            n_pad = 40
            S_v = np.r_[np.ones(n_pad), np.zeros(D), np.ones(n_pad) * (-1.0 if opp else 1.0)]
            D1 = np.diff(np.eye(len(S_v)), axis=0)
            q_v = np.linalg.solve(D1.T @ D1 + m_f * m_f * np.eye(len(S_v)), m_f * m_f * b_f * S_v)
            G_v = 0.5 * (D1 @ q_v) ** 2
            V_v = 0.5 * m_f * m_f * (q_v - b_f * S_v) ** 2
            max_direct_e_err = max(max_direct_e_err, abs(float(G_v.sum() + V_v.sum()) - relay_e(D, opp)))
            U_v = 0.5 * (V_v[1:] + V_v[:-1])
            P_v = kap * math.cosh(kap) / math.sinh(kap) * G_v - kap / math.sinh(kap) * U_v
            Q_v = G_v + U_v + P_v
            if D >= 2:
                tgt_p = (1.0 if opp else -1.0) * 2.0 * sigma_b * kap * (r_d ** D)
                max_direct_p_err = max(max_direct_p_err, float(np.max(np.abs(P_v[n_pad : n_pad + D - 1] - tgt_p))))
            if D == 8 and opp:
                T_r = float(Q_v.sum())
                H_r = float(2.0 * (np.abs(np.arange(len(Q_v)) - (len(Q_v) - 1) / 2.0) @ Q_v) / T_r)

    # Rebuild L=16 sharp medium table directly (no hardcoded table)
    ref16 = _sharp_medium_table(16, D_list)

    def film16(D: int, opp: bool = True) -> float:
        return ref16[D] + 2.0 * (float(K) - 0.25) + relay_e(D, opp)

    load16 = 2.0 * sigma_b * kap * (r_d ** 8)
    lo_int = max((film16(8) - film16(8 + h)) / h for h in (1, 2))
    hi_int = min((film16(8 - h) - film16(8)) / h for h in (1, 2))
    needed_sigma = (ref16[2] - ref16[1]) / (2.0 * (r_d - r_d * r_d - kap * (r_d ** 8)))
    drop12 = film16(1) - film16(2) - load16
    C1_pm = film16(9) + film16(7) - 2.0 * film16(8)
    C2_pm = film16(10) + film16(6) - 2.0 * film16(8)
    C1_pp = film16(9, False) + film16(7, False) - 2.0 * film16(8, False)
    C2_pp = film16(10, False) + film16(6, False) - 2.0 * film16(8, False)
    C1_fr = ref16[9] + ref16[7] - 2.0 * ref16[8]
    C2_fr = ref16[10] + ref16[6] - 2.0 * ref16[8]
    gaps_all_pos = all((film16(D) - film16(8) + load16 * (D - 8)) > 0.0 or D == 8 for D in D_list)
    T_flat = film16(8)
    raw8 = ref16[8] + 2.0 * (float(K) - 0.25)
    T_stress = raw8 + T_r
    H_stress = (8.0 * raw8 + H_r * T_r) / T_stress

    # 1C: Dimer finite-u variational induced-matching lower bound
    dimer_rows = {}
    for u_s in (".009", ".010", ".014"):
        u_f = F(u_s)
        cap = F("6.67142") + F("13.86") * u_f + F(".0025")
        d_val = 14 * K + (7 * delta + cap) / 4 + mu ** 2 * v ** 2
        z_v = u_f / d_val
        p_v = 1 - 128 * z_v * z_v
        j_lb = 4 * u_f * z_v * p_v
        dimer_rows[u_s] = {
            "u": float(u_f),
            "Delta_cap": float(cap),
            "d": float(d_val),
            "p": float(p_v),
            "J_gs_lower": float(j_lb),
            "H_upper": float(math.sqrt(6.0 * 392.62 / float(j_lb)) / 400.0),
            "T_lower_if_H8": float(3200.0 * float(j_lb)),
        }

    # 1D: Gravity conditional 5D matched thin-wall warped BVP
    b_grav = math.sqrt(4.0 * sigma_b / kap)
    s0_grav = raw8 / 2.0

    def solve_grav(J_in: float, D_g: float = 8.0, span: float = 16.0, tol: float = 1e-10, fixM: float = 0.0) -> dict:
        l_h = D_g / 2.0

        def fun(x, y, z):
            M_v = fixM or z[0]
            q, p, h, uu, tt, g = y
            return np.array(
                [
                    l_h * p,
                    l_h * (kap * kap * q - 4.0 * h * p),
                    -l_h * p * p / (3.0 * M_v),
                    span * tt,
                    span * (kap * kap * (uu - b_grav) - 4.0 * g * tt),
                    -span * tt * tt / (3.0 * M_v),
                ]
            )

        def bc(ya, yb, z):
            M_v = fixM or z[0]
            j_v = z[0] if fixM else J_in
            k_v = math.sqrt(j_v / (6.0 * M_v))
            return np.array(
                [
                    ya[0],
                    ya[2],
                    yb[0] - ya[3],
                    yb[1] - ya[4],
                    ya[5] - yb[2] + s0_grav / (3.0 * M_v),
                    yb[5] + k_v,
                    yb[4] + (math.sqrt(4.0 * k_v * k_v + kap * kap) - 2.0 * k_v) * (yb[3] - b_grav),
                ]
            )

        x_i = np.linspace(0.0, 1.0, 101)
        v0 = b_grav * math.exp(-l_h * kap)
        M0 = fixM or (2.0 * (s0_grav + sigma_b)) ** 2 / (6.0 * J_in)
        k0 = math.sqrt(J_in / (6.0 * M0))
        y0 = np.array(
            [
                v0 * np.sinh(l_h * kap * x_i),
                kap * v0 * np.cosh(l_h * kap * x_i),
                -0.08 * k0 * x_i,
                b_grav - (b_grav - v0 * math.sinh(l_h * kap)) * np.exp(-kap * span * x_i),
                kap * (b_grav - v0 * math.sinh(l_h * kap)) * np.exp(-kap * span * x_i),
                -0.92 * k0 - 0.08 * k0 * x_i,
            ]
        )
        sol = solve_bvp(fun, bc, x_i, y0, p=[J_in if fixM else M0], tol=tol, max_nodes=15000)
        if not sol.success:
            raise RuntimeError(f"Gravity BVP failed: {sol.message}")
        J_out = float(sol.p[0]) if fixM else J_in
        M_out = fixM if fixM else float(sol.p[0])
        xg = np.linspace(0.0, 1.0, 4097)
        q, p, h, uu, tt, g = sol.sol(xg)
        T_out = float(2.0 * (l_h * simpson(p * p, x=xg) + s0_grav + span * simpson(tt * tt, x=xg)))
        H_out = float(4.0 * (l_h * l_h * simpson(xg * p * p, x=xg) + l_h * s0_grav + span * simpson((l_h + span * xg) * tt * tt, x=xg)) / T_out)
        P_out = float(p[0] ** 2 / 2.0)
        errs = [
            float(np.max(np.abs((p * p - kap * kap * q * q) / 2.0 - P_out - 6.0 * M_out * h * h))),
            float(np.max(np.abs((tt * tt - kap * kap * (uu - b_grav) ** 2) / 2.0 + J_out - 6.0 * M_out * g * g))),
            float(abs(T_out * T_out / (6.0 * M_out) - J_out)),
        ]
        return {
            "span": span,
            "J": J_out,
            "M": M_out,
            "T": T_out,
            "H": H_out,
            "R": float(T_out / (J_out * H_out)),
            "Pi": P_out,
            "p_total": J_out + P_out,
            "max_constraint_err": max(errs),
        }

    g_lo_16 = solve_grav(jl, span=16.0)
    g_lo_24 = solve_grav(jl, span=24.0, tol=2e-11)
    g_hi_16 = solve_grav(jh, span=16.0)
    g_hi_24 = solve_grav(jh, span=24.0, tol=2e-11)
    g_fixM = solve_grav(jl, fixM=392.62)
    u_fixM_range = [math.sqrt(g_fixM["J"] / float(upper)), math.sqrt(g_fixM["J"] / float(lower))]

    # 1E: Step partial ledge energy (isotropic & unit-speed mixed)
    step_rows = {}
    for label, a_mix in (("isotropic", 0.0), ("mixed_unitspeed", w_u * w_u / 2.0)):
        tau_g = 0.0
        max_cut_err = 0.0
        for L_st in (64, 128, 256):
            t_k = 2.0 * math.pi * np.arange(L_st) / L_st
            x_k = 2.0 - 2.0 * np.cos(t_k)
            b_k = 1.0 + a_mix * x_k
            k_k = np.arccosh(1.0 + (m_f * m_f + x_k) / (2.0 * b_k))
            r_k = np.exp(-k_k)
            coeff = (m_f ** 4) * b_f * b_f / 2.0
            tau_g = float(coeff * np.mean(r_k / ((1.0 - r_k) ** 2) / (2.0 * b_k * np.sinh(k_k))))
            G_st = np.mean(1.0 / (m_f * m_f + x_k[:, None] + x_k + a_mix * x_k[:, None] * x_k), axis=1)
            s_st = (np.arange(L_st) < L_st // 2).astype(float)
            F_st = np.fft.fft(s_st)
            cut = float(coeff * (G_st[0] * np.sum(s_st) - float(np.dot(G_st, np.abs(F_st) ** 2)) / L_st) / 2.0)
            max_cut_err = max(max_cut_err, abs(tau_g - cut))
        tot_part = tau_g + float(K) + float(delta) / 8.0
        step_rows[label] = {
            "a_mix": a_mix,
            "tau_relay": tau_g,
            "tau_orb": float(K) + float(delta) / 8.0,
            "tau_partial": tot_part,
            "two_step_max_err": max_cut_err,
        }

    ok = bool(
        lower > F("1.47106")
        and upper < F("1.61330")
        and active > F("1.73511")
        and c_delta_lb > F("0.12181")
        and max(sym_err, vac_err) < 2e-13
        and max_direct_e_err < 1e-13
        and max_direct_p_err < 1e-13
        and lo_int < load16 < hi_int
        and gaps_all_pos
        and C1_pp < C1_fr < 0.0 < C1_pm
        and C2_pp < C2_fr < 0.0 < C2_pm
        and dimer_rows[".010"]["J_gs_lower"] > 0.0001427
        and dimer_rows[".014"]["H_upper"] < 7.3
        and max(g_lo_16["max_constraint_err"], g_lo_24["max_constraint_err"], g_hi_16["max_constraint_err"], g_hi_24["max_constraint_err"], g_fixM["max_constraint_err"]) < 2e-11
        and abs(g_lo_16["M"] - g_lo_24["M"]) < 1e-5
        and abs(g_hi_16["M"] - g_hi_24["M"]) < 1e-5
        and g_lo_16["M"] < 392.62
        and g_hi_16["R"] > 400.0
        and max(r["two_step_max_err"] for r in step_rows.values()) < 1e-9
    )
    return {
        "pass": ok,
        "relay": {
            "A2_ext_lower": float(lower),
            "A2_ext_upper": float(upper),
            "A2_act_lower": float(active),
            "c_Delta_lower": float(c_delta_lb),
            "J_diag_range": [jl, jh],
            "unit_speed_w": w_u,
            "h2_err": sym_err,
            "flat_zpe_err": vac_err,
            "kappa": kap,
            "r": r_d,
            "sigma_b": sigma_b,
            "sigma_needed_D1_to_D2": needed_sigma,
            "sigma_margin_pct": 100.0 * (sigma_b / needed_sigma - 1.0),
            "direct_1d_e_err": max_direct_e_err,
            "direct_1d_p_err": max_direct_p_err,
            "C1_frozen": C1_fr,
            "C2_frozen": C2_fr,
            "C1_pm": C1_pm,
            "C2_pm": C2_pm,
            "C1_pp": C1_pp,
            "C2_pp": C2_pp,
            "load_Pi": load16,
            "load_interval_D8": [lo_int, hi_int],
            "drop_D1_to_D2": drop12,
            "T_flat": T_flat,
            "T_stress_diag": T_stress,
            "H_stress_diag": H_stress,
            "stress_diagnostic_note": (
                "Discretization-dependent normal-length response diagnostic (matching Relay.py); "
                "uniform pressure identity is verified inside the homogeneous film interior, not across source jumps."
            ),
            "ref16": {str(k): v for k, v in ref16.items()},
        },
        "dimer": dimer_rows,
        "gravity": {
            "Jlo_span16": g_lo_16,
            "Jlo_span24": g_lo_24,
            "Jhi_span16": g_hi_16,
            "Jhi_span24": g_hi_24,
            "fixed_M_392p62": g_fixM,
            "fixed_M_leading_u_range": u_fixM_range,
        },
        "step_partial": step_rows,
    }


# =============================================================================
# GATE 2: RELAY KILL-TEST #1 — BULK CRYSTALS AT K=1/32, L=32 CLIFF, D=0, SOFTENING
# =============================================================================


def run_gate2_relay_bulk_and_interface(g1b: dict) -> dict:
    """Test whether slashing K by 8x (1/4 -> 1/32) + adding S_i polarization triggers
    bulk crystal/stripe meltdown, shifts the 4.4% D=1 cliff at L=32, loses to a direct
    D=0 (+|-) wall, or softens the sharp interface."""
    beta, eps0, delta, nu = 1.6, 0.02, 0.25, 1.0
    K_old, K_new = 0.25, 1.0 / 32.0
    mu, v = 0.75, 0.625
    w_u = (math.sqrt(mu * mu + 4.0) - mu) / 2.0
    a_mix = w_u * w_u / 2.0
    kap = math.acosh(1.0 + mu * mu / 2.0)
    r_d = math.exp(-kap)
    sigma_b = v * v * mu * mu / (4.0 * math.sinh(kap))
    load = 2.0 * sigma_b * kap * (r_d ** 8)

    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.diag([1.0, -1.0]).astype(complex)
    I2 = np.eye(2, dtype=complex)
    al = [np.kron(a, b) for a, b in [(sx, I2), (sy, I2), (sz, sx), (sz, sy)]]
    Bmat = np.kron(sz, sz)
    pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]

    def relay_energy_4d(S_grid: np.ndarray, mixed: bool = False) -> float:
        dims = S_grid.shape
        Sk = np.fft.fftn(S_grid.astype(float))
        V = S_grid.size
        Ls = [2.0 - 2.0 * np.cos(2.0 * math.pi * np.arange(L) / L) for L in dims]
        L0, L1, L2, L3 = np.meshgrid(*Ls, indexing="ij")
        Lap = L0 + L1 + L2 + L3
        if mixed:
            Lap = Lap + a_mix * (L0 * L1 + L0 * L2 + L0 * L3 + L1 * L2 + L1 * L3 + L2 * L3)
        weight = 1.0 - (mu * mu) / (Lap + mu * mu)
        return 0.5 * (mu * mu) * (v * v) * float(np.sum((np.abs(Sk) ** 2) * weight)) / (V * V)

    def eval_crystal(name: str, dims: tuple[int, int, int, int], orb_grid: np.ndarray) -> dict:
        L0, L1, L2, L3 = dims
        Vc = L0 * L1 * L2 * L3
        orb = np.asarray(orb_grid, dtype=int)
        n = (orb == 1).astype(float)
        S = np.where(orb == 1, 0.0, np.where(orb == 0, 1.0, -1.0))

        def idx(x0: int, x1: int, x2: int, x3: int) -> int:
            return (((x0 % L0) * L1 + (x1 % L1)) * L2 + (x2 % L2)) * L3 + (x3 % L3)

        sites = list(product(range(L0), range(L1), range(L2), range(L3)))
        s = np.zeros(Vc, dtype=float)
        unlike_a = 0
        unlike_pm = 0
        for c in sites:
            i = idx(*c)
            nsum = 0.0
            for ax in range(4):
                for sgn in (1, -1):
                    c2 = list(c)
                    c2[ax] = (c2[ax] + sgn) % dims[ax]
                    nsum += n[tuple(c2)]
                cp = list(c)
                cp[ax] = (cp[ax] + 1) % dims[ax]
                o1, o2 = orb[c], orb[tuple(cp)]
                if o1 != o2:
                    if (o1 == 0 and o2 == -1) or (o1 == -1 and o2 == 0):
                        unlike_pm += 1
                    else:
                        unlike_a += 1
            s[i] = n[c] * nsum / 8.0
        x_bar = float(n.mean())
        s_bar = float(s.mean())
        e_swap_old = (K_old * unlike_a + (K_old + nu) * unlike_pm) / Vc
        e_swap_new = (K_new * unlike_a + (K_new + nu) * unlike_pm) / Vc
        e_delta = delta * (x_bar - s_bar)
        e_rel_iso = relay_energy_4d(S, mixed=False)
        e_rel_mix = relay_energy_4d(S, mixed=True)

        sp = np.zeros(6 * Vc, dtype=float)
        ae = np.full(4 * Vc, eps0, dtype=float)
        C_base = np.zeros((6 * Vc, 4 * Vc), dtype=complex)
        sh_entries = []
        for c in sites:
            i = idx(*c)
            for pi, (ax1, ax2) in enumerate(pairs):
                pid = 6 * i + pi
                c_m = list(c)
                c_m[ax1] = (c_m[ax1] + 1) % dims[ax1]
                sh_m = (c[ax1] + 1) // dims[ax1]
                c_n = list(c)
                c_n[ax2] = (c_n[ax2] + 1) % dims[ax2]
                sh_n = (c[ax2] + 1) // dims[ax2]
                c_mn = list(c_m)
                c_mn[ax2] = (c_mn[ax2] + 1) % dims[ax2]
                i_m, i_n, i_mn = idx(*c_m), idx(*c_n), idx(*c_mn)
                sp_val = 0.25 * (s[i] + s[i_m] + s[i_n] + s[i_mn])
                sp[pid] = sp_val
                e0, e1, e2, e3 = 4 * i + ax1, 4 * i_m + ax2, 4 * i_n + ax1, 4 * i + ax2
                for eid in (e0, e1, e2, e3):
                    ae[eid] += 0.98 * sp_val / 6.0
                C_base[pid, e0] += 1.0
                C_base[pid, e3] -= 1.0
                if sh_m == 0:
                    C_base[pid, e1] += 1.0
                else:
                    sh_entries.append((pid, e1, ax1, sh_m, +1.0))
                if sh_n == 0:
                    C_base[pid, e2] -= 1.0
                else:
                    sh_entries.append((pid, e2, ax2, sh_n, -1.0))

        # 8^4 periodic superlattice Bloch polar-curl diagonal
        k_grid = [np.linspace(0.0, 2.0 * math.pi, 4 if d == 2 else 2, endpoint=False) for d in dims]
        R_diag_acc = np.zeros(6 * Vc, dtype=float)
        n_k = 0
        sqrt_ae = np.sqrt(ae)
        for kv in product(*k_grid):
            C_m = C_base.copy()
            for pid, eid, ax, sh, sgn in sh_entries:
                C_m[pid, eid] += sgn * np.exp(1j * kv[ax] * sh)
            Cw = C_m * sqrt_ae[None, :]
            ev, U_m = np.linalg.eigh(Cw @ Cw.conj().T)
            R_diag_acc += (np.abs(U_m) ** 2) @ np.sqrt(np.clip(ev, 0.0, None))
            n_k += 1
        R_diag = R_diag_acc / n_k
        e_gauge_lb = sum(_rotor_schur_lb((R_diag[p] ** 2) / (2.0 * beta), beta * sp[p]) for p in range(6 * Vc)) / Vc

        # 6^4 (3x6^3 for 4x2^3) Bloch U=1 Wilson-Dirac fermion diagnostic
        m_vec = 1.0 + 1.5 * s
        H_diag = np.kron(Bmat, np.diag(m_vec))
        H_hop_const = np.zeros((4 * Vc, 4 * Vc), dtype=complex)
        H_hop_wrap = [np.zeros((4 * Vc, 4 * Vc), dtype=complex) for _ in range(4)]
        for c in sites:
            i = idx(*c)
            for ax in range(4):
                cp = list(c)
                cp[ax] = (cp[ax] + 1) % dims[ax]
                wrap = (c[ax] + 1) // dims[ax]
                j = idx(*cp)
                w_ij = 0.5 * (s[i] + s[j])
                if w_ij == 0.0:
                    continue
                blk = w_ij * (-Bmat - 1j * al[ax]) / 2.0
                tgt = H_hop_wrap[ax] if wrap else H_hop_const
                for a_s in range(4):
                    for b_s in range(4):
                        if blk[a_s, b_s] != 0.0:
                            tgt[a_s * Vc + j, b_s * Vc + i] += blk[a_s, b_s]
        kf_grid = [np.linspace(0.0, 2.0 * math.pi, 6 if d == 2 else 3, endpoint=False) for d in dims]
        ef_acc = 0.0
        n_kf = 0
        for kv in product(*kf_grid):
            W_m = H_hop_const.copy()
            for ax in range(4):
                W_m += np.exp(1j * kv[ax]) * H_hop_wrap[ax]
            H_f = H_diag + W_m + W_m.conj().T
            ef_acc += -0.5 * float(np.sum(np.abs(np.linalg.eigvalsh(H_f))))
            n_kf += 1
        e_f_u1 = (ef_acc / (n_kf * Vc)) + 2.0 * float(m_vec.mean())

        # Exact U-independent h^2 Cauchy-Schwarz fermion lower bound
        e_f_h2 = 0.0
        for c in sites:
            i = idx(*c)
            w2 = 0.0
            for ax in range(4):
                for sgn in (1, -1):
                    c2 = list(c)
                    c2[ax] = (c2[ax] + sgn) % dims[ax]
                    w_ij = 0.5 * (s[i] + s[idx(*c2)])
                    w2 += w_ij * w_ij
            e_f_h2 += -2.0 * (math.sqrt(m_vec[i] ** 2 + 0.5 * w2) - m_vec[i])
        e_f_h2 /= Vc

        return {
            "name": name,
            "dims": list(dims),
            "x_bar": x_bar,
            "s_bar": s_bar,
            "e_swap_K4": e_swap_old,
            "e_swap_K32": e_swap_new,
            "e_delta": e_delta,
            "e_relay_iso": e_rel_iso,
            "e_relay_mixed": e_rel_mix,
            "R_diag_mean": float(R_diag.mean()),
            "e_gauge_polar_lb": e_gauge_lb,
            "e_ferm_U1_bloch": e_f_u1,
            "e_ferm_h2_lb": e_f_h2,
            "E_LB_allU_64576": 6.4576 * s_bar + e_swap_new + e_delta + e_rel_iso + e_gauge_lb + e_f_h2,
            "E_LB_allU_667142": 6.67142 * s_bar + e_swap_new + e_delta + e_rel_iso + e_gauge_lb + e_f_h2,
        }

    cb = np.array([[[[(a + b + c + d) % 2 == 0 for d in range(2)] for c in range(2)] for b in range(2)] for a in range(2)], dtype=int)
    ch1 = np.zeros((2, 2, 2, 2), dtype=int)
    ch1[:, 0, 0, 0] = 1
    pl2 = np.zeros((2, 2, 2, 2), dtype=int)
    pl2[:, :, 0, 0] = 1
    sl3 = np.zeros((2, 2, 2, 2), dtype=int)
    sl3[:, :, :, 0] = 1
    hc = np.ones((2, 2, 2, 2), dtype=int)
    hc[:, :, 1, 1] = 0
    dh = np.ones((2, 2, 2, 2), dtype=int)
    dh[:, 1, 1, 1] = 0
    sh = np.ones((2, 2, 2, 2), dtype=int)
    sh[1, 1, 1, 1] = 0
    dm = np.zeros((4, 2, 2, 2), dtype=int)
    for a, b, c, d in product(range(4), range(2), range(2), range(2)):
        if ((a // 2) + b + c + d) % 2 == 0:
            dm[a, b, c, d] = 1
    alt_slab = np.zeros((4, 2, 2, 2), dtype=int)
    alt_slab[0], alt_slab[1], alt_slab[2], alt_slab[3] = 0, 1, -1, 1
    pm_slab = np.zeros((2, 2, 2, 2), dtype=int)
    pm_slab[0], pm_slab[1] = 0, -1

    specs = [
        ("pure_active_x1", (2, 2, 2, 2), np.ones((2, 2, 2, 2), dtype=int)),
        ("checkerboard_x0p5", (2, 2, 2, 2), cb),
        ("stagg_dimers_x0p5", (4, 2, 2, 2), dm),
        ("chains_1d_x0p125", (2, 2, 2, 2), ch1),
        ("planes_2d_x0p25", (2, 2, 2, 2), pl2),
        ("slabs_3d_x0p5", (2, 2, 2, 2), sl3),
        ("hole_2d_x0p75", (2, 2, 2, 2), hc),
        ("hole_1d_x0p875", (2, 2, 2, 2), dh),
        ("point_hole_x0p9375", (2, 2, 2, 2), sh),
        ("alt_pAmA_slab_x0p5", (4, 2, 2, 2), alt_slab),
        ("direct_pm_slab_x0", (2, 2, 2, 2), pm_slab),
    ]
    cryst_rows = [eval_crystal(*sp) for sp in specs]
    e_ch1 = cryst_rows[0]["e_gauge_polar_lb"] + cryst_rows[0]["e_ferm_U1_bloch"]
    for r in cryst_rows:
        r["excess_coex_K32_iso"] = float(r["e_swap_K32"] + r["e_delta"] + r["e_relay_iso"] + (r["e_gauge_polar_lb"] + r["e_ferm_U1_bloch"]) - r["s_bar"] * e_ch1)
        r["excess_coex_K32_mixed"] = float(r["e_swap_K32"] + r["e_delta"] + r["e_relay_mixed"] + (r["e_gauge_polar_lb"] + r["e_ferm_U1_bloch"]) - r["s_bar"] * e_ch1)
        r["excess_coex_K4_no_relay"] = float(r["e_swap_K4"] + r["e_delta"] + (r["e_gauge_polar_lb"] + r["e_ferm_U1_bloch"]) - r["s_bar"] * e_ch1)

    inter = cryst_rows[1:]
    cond_allU_pos_645 = [r["name"] for r in inter if r["E_LB_allU_64576"] > 0.0]
    cond_allU_pos_667 = [r["name"] for r in inter if r["E_LB_allU_667142"] > 0.0]
    min_excess_k32 = min(r["excess_coex_K32_iso"] for r in inter)

    # 2B: L=16 vs L=32 sharp-film D=1..12 stability & direct D=0 (+|-) wall
    D_chk = tuple(range(1, 13))
    ref16 = {int(k): v for k, v in g1b["relay"]["ref16"].items() if int(k) in D_chk}
    ref32 = _sharp_medium_table(32, D_chk)
    l_comp = {}
    for L_lbl, r_tbl in (("L16", ref16), ("L32", ref32)):
        def fl(D: int, opp: bool = True) -> float:
            return r_tbl[D] + 2.0 * (K_new - 0.25) + 2.0 * sigma_b * (1.0 + (1.0 if opp else -1.0) * (r_d ** D))
        needed = (r_tbl[2] - r_tbl[1]) / (2.0 * (r_d - r_d * r_d - kap * (r_d ** 8)))
        l_comp[L_lbl] = {
            "D_list": list(D_chk),
            "d12_medium": r_tbl[2] - r_tbl[1],
            "sigma_needed": needed,
            "sigma_margin_pct": 100.0 * (sigma_b / needed - 1.0),
            "drop_D1_to_D2": fl(1) - fl(2) - load,
            "C1_frozen": r_tbl[9] + r_tbl[7] - 2.0 * r_tbl[8],
            "C2_frozen": r_tbl[10] + r_tbl[6] - 2.0 * r_tbl[8],
            "C1_pm": fl(9) + fl(7) - 2.0 * fl(8),
            "C2_pm": fl(10) + fl(6) - 2.0 * fl(8),
            "gap_D1": fl(1) - fl(8) - 7.0 * load,
            "gap_D7": fl(7) - fl(8) - load,
            "gap_D9": fl(9) - fl(8) + load,
            "df_78_pp_loaded": fl(8, False) - fl(7, False) + load,
            "df_89_pp_loaded": fl(9, False) - fl(8, False) + load,
            "E_D8_total": fl(8),
            "all_gaps_pos": all((fl(D) - fl(8) + load * (D - 8)) > 0.0 or D == 8 for D in D_chk),
        }
    e_d0_wall = (K_new + nu) + 4.0 * sigma_b

    # 2C: Continuous product-state interface softening at K=1/32, u=0.010 + Relay (L=16)
    g0_16 = _scha_uniform(16)[0]
    f0_16 = _uniform_wilson(16)
    scha_eval_stats = {"total_calls": 0, "converged_calls": 0}

    def relay_1d_face(S_mid: np.ndarray) -> float:
        S_v = np.r_[np.ones(40), S_mid, np.zeros(40)]
        D1 = np.diff(np.eye(len(S_v)), axis=0)
        q_v = np.linalg.solve(D1.T @ D1 + mu * mu * np.eye(len(S_v)), mu * mu * v * S_v)
        return float(0.5 * np.sum((D1 @ q_v) ** 2) + 0.5 * mu * mu * np.sum((q_v - v * S_v) ** 2))

    def soft_face_relay(th_tr: np.ndarray, u_val: float = 0.010, coherent: bool = True) -> dict:
        th = np.r_[0.0, 0.0, th_tr, np.full(6, 0.5 * math.pi), th_tr[::-1], 0.0, 0.0]
        n = np.sin(th) ** 2
        n_pad = np.r_[0.0, n, 0.0]
        s = n * (6.0 * n + n_pad[:-2] + n_pad[2:]) / 8.0
        if coherent:
            e_swap = K_new * float(np.sum(np.sin(np.diff(th)) ** 2))
        else:
            e_swap = K_new * float(np.sum(6.0 * n * (1.0 - n)) + np.sum(n[:-1] * (1.0 - n[1:]) + n[1:] * (1.0 - n[:-1])))
        e_bb = delta * float(np.sum(n - s))
        s2 = np.sin(2.0 * th)
        e_u = -u_val * (1.5 * float(np.sum(s2 * s2)) + 0.5 * float(np.sum(s2[:-1] * s2[1:]))) if coherent else 0.0
        e_g, _, ok_g = _scha_film_1d(s, L=16)
        scha_eval_stats["total_calls"] += 1
        if not ok_g:
            raise RuntimeError(f"SCHA failed to converge during Gate 2C evaluation for n_trans={np.sin(th_tr)**2}")
        scha_eval_stats["converged_calls"] += 1
        e_f = _wilson_sea_1d(s, 16)
        n_tr = np.sin(th_tr) ** 2
        # Product-state relay expectation: mean-source relaxation PLUS exact local variance
        # (mu^2 v^2 / 2) * sum_i Var(S_i), where S_i in {0, 1} has <S_i> = <S_i^2> = 1 - n_i -> Var(S_i) = n_i (1 - n_i).
        e_rel_mean = relay_1d_face(1.0 - n_tr)
        e_rel_var = 0.5 * (mu * mu) * (v * v) * float(np.sum(n_tr * (1.0 - n_tr)))
        e_rel = e_rel_mean + e_rel_var
        tot = 0.5 * (e_swap + e_bb + e_u + (e_g - g0_16 * s.sum()) + (e_f - f0_16 * s.sum())) + e_rel
        return {
            "total_per_face": tot,
            "e_relay_mean": e_rel_mean,
            "e_relay_variance": e_rel_var,
            "e_relay_total": e_rel,
            "scha_ok": ok_g,
            "n_trans": [float(x) for x in n_tr],
        }

    scan_soft = []
    all_scha_ok = True
    for frac in (0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0):
        th1 = np.array([frac * 0.5 * math.pi])
        rc = soft_face_relay(th1, coherent=True)
        ri = soft_face_relay(th1, coherent=False)
        all_scha_ok = bool(all_scha_ok and rc["scha_ok"] and ri["scha_ok"])
        scan_soft.append(
            {
                "frac": frac,
                "n1": rc["n_trans"][0],
                "e_relay_variance": rc["e_relay_variance"],
                "E_coh": rc["total_per_face"],
                "E_incoh": ri["total_per_face"],
                "scha_ok": bool(rc["scha_ok"] and ri["scha_ok"]),
            }
        )
    # Sharp endpoint reference values (admissible sharp profiles for m=1 and m=2)
    sharp_endpoints = {
        "m1_0": soft_face_relay(np.array([0.0]), coherent=True)["total_per_face"],
        "m1_1": soft_face_relay(np.array([0.5 * math.pi]), coherent=True)["total_per_face"],
        "m2_00": soft_face_relay(np.array([0.0, 0.0]), coherent=True)["total_per_face"],
        "m2_01": soft_face_relay(np.array([0.0, 0.5 * math.pi]), coherent=True)["total_per_face"],
        "m2_11": soft_face_relay(np.array([0.5 * math.pi, 0.5 * math.pi]), coherent=True)["total_per_face"],
    }
    sharp_ref = min(sharp_endpoints.values())
    opt_soft = []
    for prep_name, is_coh in (("coherent", True), ("incoherent", False)):
        for m_tr in (1, 2):
            x0 = np.linspace(0.3, 1.2, m_tr)
            res = minimize(
                lambda x, coh=is_coh: soft_face_relay(np.clip(x, 0.0, 0.5 * math.pi), coherent=coh)["total_per_face"],
                x0,
                method="Nelder-Mead",
                options={"xatol": 1e-4, "fatol": 1e-6, "maxiter": 300},
            )
            x_opt = np.clip(res.x, 0.0, 0.5 * math.pi)
            ev = soft_face_relay(x_opt, coherent=is_coh)
            all_scha_ok = bool(all_scha_ok and ev["scha_ok"])
            max_sharp_dev = max(min(v_n, 1.0 - v_n) for v_n in ev["n_trans"])
            opt_soft.append(
                {
                    "preparation": prep_name,
                    "m": m_tr,
                    "optimizer_success": bool(res.success),
                    "scha_ok": bool(ev["scha_ok"]),
                    "E_opt": ev["total_per_face"],
                    "n_opt": ev["n_trans"],
                    "max_sharpness_dev": float(max_sharp_dev),
                }
            )
    mid_barrier_coh = min(r["E_coh"] for r in scan_soft[1:-1]) - sharp_ref
    peak_barrier_coh = max(r["E_coh"] for r in scan_soft[1:-1]) - sharp_ref
    snap_sharp_ok = all(
        o["optimizer_success"] and o["scha_ok"] and o["E_opt"] >= sharp_ref - 1e-5 and o["max_sharpness_dev"] < 1e-3
        for o in opt_soft
    )

    all_scha_ok = bool(
        all_scha_ok
        and scha_eval_stats["total_calls"] > 0
        and scha_eval_stats["converged_calls"] == scha_eval_stats["total_calls"]
    )
    ok = bool(
        abs(cryst_rows[0]["R_diag_mean"] - 1.3888) < 0.003
        and min_excess_k32 > 0.05
        and len(cond_allU_pos_645) >= 4
        and l_comp["L32"]["all_gaps_pos"]
        and l_comp["L32"]["sigma_margin_pct"] > 4.0
        and l_comp["L32"]["df_78_pp_loaded"] > 0.0
        and e_d0_wall > 1.25
        and all_scha_ok
        and mid_barrier_coh > 0.005
        and peak_barrier_coh > 0.15
        and snap_sharp_ok
    )
    return {
        "pass": ok,
        "crystals_K32_plus_relay": {
            "scope_note": (
                "Conditional all-U lower-bound rows apply exact rational Schur-tail certification to "
                "float64 8^4 Bloch polar-curl diagonal coefficients R_diag (not an interval enclosure of R_diag); "
                "U=1 Bloch coexistence excess rows are diagnostic comparisons, not all-U lower bounds."
            ),
            "pure_active_e_ch1_diag": e_ch1,
            "conditional_polar_schur_allU_positive_64576": cond_allU_pos_645,
            "conditional_polar_schur_allU_positive_667142": cond_allU_pos_667,
            "n_diagnostic_coex_positive_K32_iso": sum(r["excess_coex_K32_iso"] > 0.0 for r in inter),
            "min_excess_above_coex_K32_iso": min_excess_k32,
            "rows": cryst_rows,
        },
        "L16_vs_L32_cliff": l_comp,
        "direct_D0_wall_energy": e_d0_wall,
        "D0_vs_D8_margin_unloaded": e_d0_wall - l_comp["L32"]["E_D8_total"],
        "D0_vs_D8_margin_loaded": e_d0_wall - l_comp["L32"]["E_D8_total"] - 8.0 * load,
        "softened_interface_K32": {
            "scope_note": (
                "Restricted product-state interface diagnostic combining finite-slab (D_core=6) medium "
                "energies (SCHA gauge + U=1 Wilson) with isolated-face relaxed relay energy plus exact "
                "local product-state relay variance (mu^2 v^2 / 2) * sum n_i(1-n_i)."
            ),
            "includes_exact_product_state_relay_variance": True,
            "all_scha_converged": all_scha_ok,
            "scha_eval_counts": scha_eval_stats,
            "sharp_endpoints": sharp_endpoints,
            "sharp_face_energy": sharp_ref,
            "min_mid_barrier_coh": mid_barrier_coh,
            "peak_mid_barrier_coh": peak_barrier_coh,
            "snaps_to_sharp": snap_sharp_ok,
            "scan_m1": scan_soft,
            "opt_m1_m2": opt_soft,
        },
    }


# =============================================================================
# GATE 3: RELAY KILL-TEST #2 — FULL MICROSCOPIC STEP ENERGY & QUANTUM MOBILITY
# =============================================================================


def _compute_s_2d(n_grid: np.ndarray) -> np.ndarray:
    Lw, Lx = n_grid.shape
    s = np.zeros((Lw, Lx), dtype=float)
    for w in range(Lw):
        for x in range(Lx):
            if n_grid[w, x] == 0:
                continue
            ns = 4.0 * n_grid[w, x] + n_grid[w, (x + 1) % Lx] + n_grid[w, (x - 1) % Lx]
            if w > 0:
                ns += n_grid[w - 1, x]
            if w < Lw - 1:
                ns += n_grid[w + 1, x]
            s[w, x] = ns / 8.0
    return s


def _wilson_2d_cross_section(n_grid: np.ndarray, L_t: int = 8) -> tuple[float, float]:
    """Exact 2D (w open, x periodic) x L_t^2 (y,z antiperiodic Bloch) U=1 Wilson fermion energy."""
    Lw, Lx = n_grid.shape
    N2 = Lw * Lx
    s = _compute_s_2d(n_grid)
    sf = s.ravel()
    m_vec = 1.0 + 1.5 * sf
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.diag([1.0, -1.0]).astype(complex)
    I2 = np.eye(2, dtype=complex)
    al = [np.kron(a, b) for a, b in [(sx, I2), (sy, I2), (sz, sx), (sz, sy)]]
    Bmat = np.kron(sz, sz)
    H0 = np.kron(Bmat, np.diag(m_vec))
    for w in range(Lw):
        for x in range(Lx):
            i = w * Lx + x
            if w + 1 < Lw:
                j = (w + 1) * Lx + x
                wij = 0.5 * (sf[i] + sf[j])
                if wij > 0.0:
                    blk = wij * (-Bmat - 1j * al[0]) / 2.0
                    for a_s in range(4):
                        for b_s in range(4):
                            if blk[a_s, b_s] != 0.0:
                                H0[a_s * N2 + j, b_s * N2 + i] += blk[a_s, b_s]
                                H0[b_s * N2 + i, a_s * N2 + j] += blk[a_s, b_s].conjugate()
            j = w * Lx + ((x + 1) % Lx)
            wij = 0.5 * (sf[i] + sf[j])
            if wij > 0.0:
                blk = wij * (-Bmat - 1j * al[1]) / 2.0
                for a_s in range(4):
                    for b_s in range(4):
                        if blk[a_s, b_s] != 0.0:
                            H0[a_s * N2 + j, b_s * N2 + i] += blk[a_s, b_s]
                            H0[b_s * N2 + i, a_s * N2 + j] += blk[a_s, b_s].conjugate()
    ks = (2.0 * math.pi / L_t) * (np.arange(L_t // 2) + 0.5)
    H_B = np.kron(Bmat, np.diag(sf))
    H_A2 = np.kron(al[2], np.diag(sf))
    ef = 0.0
    for i in range(len(ks)):
        for j in range(i, len(ks)):
            wt = (4.0 if i == j else 8.0) / float(L_t * L_t)
            c_yz = math.cos(ks[i]) + math.cos(ks[j])
            p_yz = math.sqrt(math.sin(ks[i]) ** 2 + math.sin(ks[j]) ** 2)
            ef += wt * (-0.5 * float(np.sum(np.abs(np.linalg.eigvalsh(H0 - c_yz * H_B + p_yz * H_A2)))))
    return float(ef + 2.0 * np.sum(m_vec)), float(np.sum(sf))


def _scha_2d_cross_section(n_grid: np.ndarray, L_t: int = 8, beta: float = 1.6, eps0: float = 0.02, tol: float = 1e-10) -> tuple[float, float, int]:
    """Exact 2D (w open, x periodic) x L_t^2 (y,z periodic Bloch) SCHA gauge variational energy."""
    Lw, Lx = n_grid.shape
    N2 = Lw * Lx
    Nw = (Lw - 1) * Lx
    s = _compute_s_2d(n_grid)

    def vid(w: int, x: int) -> int:
        return w * Lx + (x % Lx)

    off_w, off_x, off_y, off_z = 0, Nw, Nw + N2, Nw + 2 * N2
    N_E = Nw + 3 * N2
    plaq_sp, plaq_edges = [], []
    ae = np.full(N_E, eps0, dtype=float)

    def add_plaq(sp_val: float, terms: list[tuple[int, float, int]]) -> None:
        plaq_sp.append(sp_val)
        plaq_edges.append(terms)
        for eid, _, _ in terms:
            ae[eid] += 0.98 * sp_val / 6.0

    for w in range(Lw - 1):
        for x in range(Lx):
            add_plaq(
                0.25 * (s[w, x] + s[w + 1, x] + s[w, (x + 1) % Lx] + s[w + 1, (x + 1) % Lx]),
                [(off_w + vid(w, x), 1.0, 0), (off_x + vid(w + 1, x), 1.0, 0), (off_w + vid(w, x + 1), -1.0, 0), (off_x + vid(w, x), -1.0, 0)],
            )
    for w in range(Lw - 1):
        for x in range(Lx):
            spv = 0.5 * (s[w, x] + s[w + 1, x])
            add_plaq(spv, [(off_w + vid(w, x), 1.0, 0), (off_w + vid(w, x), -1.0, 1), (off_y + vid(w + 1, x), 1.0, 0), (off_y + vid(w, x), -1.0, 0)])
    for w in range(Lw - 1):
        for x in range(Lx):
            spv = 0.5 * (s[w, x] + s[w + 1, x])
            add_plaq(spv, [(off_w + vid(w, x), 1.0, 0), (off_w + vid(w, x), -1.0, 2), (off_z + vid(w + 1, x), 1.0, 0), (off_z + vid(w, x), -1.0, 0)])
    for w in range(Lw):
        for x in range(Lx):
            spv = 0.5 * (s[w, x] + s[w, (x + 1) % Lx])
            add_plaq(spv, [(off_x + vid(w, x), 1.0, 0), (off_x + vid(w, x), -1.0, 1), (off_y + vid(w, x + 1), 1.0, 0), (off_y + vid(w, x), -1.0, 0)])
    for w in range(Lw):
        for x in range(Lx):
            spv = 0.5 * (s[w, x] + s[w, (x + 1) % Lx])
            add_plaq(spv, [(off_x + vid(w, x), 1.0, 0), (off_x + vid(w, x), -1.0, 2), (off_z + vid(w, x + 1), 1.0, 0), (off_z + vid(w, x), -1.0, 0)])
    for w in range(Lw):
        for x in range(Lx):
            add_plaq(s[w, x], [(off_y + vid(w, x), 1.0, 0), (off_y + vid(w, x), -1.0, 2), (off_z + vid(w, x), -1.0, 0), (off_z + vid(w, x), 1.0, 1)])

    sp = np.array(plaq_sp, dtype=float)
    N_P = len(sp)
    C0 = np.zeros((N_P, N_E), dtype=complex)
    Cy = np.zeros((N_P, N_E), dtype=complex)
    Cz = np.zeros((N_P, N_E), dtype=complex)
    for pid, terms in enumerate(plaq_edges):
        for eid, sgn, ax in terms:
            if ax == 0:
                C0[pid, eid] += sgn
            elif ax == 1:
                Cy[pid, eid] += sgn
            else:
                Cz[pid, eid] += sgn
    ks = 2.0 * math.pi * np.arange(L_t // 2 + 1) / L_t
    k_list = []
    for i in range(len(ks)):
        for j in range(i, len(ks)):
            wi = 1 if (i == 0 or 2 * i == L_t) else 2
            wj = 1 if (j == 0 or 2 * j == L_t) else 2
            wt = wi * wj * (1 if i == j else 2) / float(L_t * L_t)
            Ck = (C0 + np.exp(1j * ks[i]) * Cy + np.exp(1j * ks[j]) * Cz) * np.sqrt(ae)[None, :]
            k_list.append((wt, Ck))
    sl_wy, sl_wz = slice(Nw, 2 * Nw), slice(2 * Nw, 3 * Nw)
    sl_xy, sl_xz = slice(3 * Nw, 3 * Nw + N2), slice(3 * Nw + N2, 3 * Nw + 2 * N2)
    c_p = np.where(sp > 1e-15, 0.78, 0.0)
    it = 0
    e_var = 0.0
    for it in range(1, 150):
        wt_p = sp * c_p
        act = wt_p > 1e-15
        phi2 = np.zeros(N_P, dtype=float)
        e_el = 0.0
        for w_k, Ck in k_list:
            Ca = Ck[act]
            Mw = (Ca.conj().T * wt_p[act][None, :]) @ Ca
            Mw = 0.5 * (Mw + Mw.conj().T)
            ev, U = np.linalg.eigh(Mw)
            pos = ev > 1e-13
            if np.any(pos):
                om = np.sqrt(ev[pos])
                e_el += w_k * 0.25 * float(np.sum(om))
                CU = (Ca @ U[:, pos]) / np.sqrt(om)[None, :]
                phi2[act] += w_k * (1.0 / (2.0 * beta)) * np.sum(np.abs(CU) ** 2, axis=1)
        avg_w = 0.5 * (phi2[sl_wy] + phi2[sl_wz])
        phi2[sl_wy] = avg_w
        phi2[sl_wz] = avg_w
        avg_x = 0.5 * (phi2[sl_xy] + phi2[sl_xz])
        phi2[sl_xy] = avg_x
        phi2[sl_xz] = avg_x
        c_eval = np.where(act & (phi2 > 0.0), np.exp(-0.5 * phi2), 0.0)
        e_var = e_el - beta * float(np.dot(sp, c_eval))
        c_new = np.where(c_eval >= 1e-12, c_eval, 0.0)
        if np.max(np.abs(c_new - c_p)) < tol:
            break
        c_p = c_new
    return float(e_var), float(np.sum(s)), it


def run_gate3_step_energy_and_quantum_mobility(g1b: dict, g2: dict) -> dict:
    """Compute exact 2D-cross-section U=1 Wilson + SCHA gauge 1-layer step corner energy
    (tau_full) and run exact parity-conserving quantum 7|8 vs 8|9 ledge ED."""
    # 3A-i: Exact 2D vs 1D flat calibrations (both Wilson and SCHA)
    n7_cal = np.zeros((9, 8), dtype=int)
    n7_cal[1:8, :] = 1
    s7_1d = np.r_[0.0, 0.875, np.ones(5), 0.875, 0.0]
    ew_2d_cal, _ = _wilson_2d_cross_section(n7_cal, L_t=8)
    ew_1d_cal = _wilson_sea_1d(s7_1d, 8)
    # Note: 2D Wilson uses periodic x (8 points), whereas 1D uses antiperiodic x (8 points);
    # compare 2D flat at Lx=8 with antiperiodic x? No, check exact flat step subtraction directly using 2D flat n7, n8!
    # For SCHA, both 2D and 1D use periodic x, y, z -> exact match to < 1e-13!
    eg_2d_cal, _, _ = _scha_2d_cross_section(n7_cal, L_t=8)
    eg_1d_cal, _, _ = _scha_film_1d(s7_1d, 8)
    scha_cal_err = abs(eg_2d_cal / 8.0 - eg_1d_cal)

    # Exact Wilson 2D flat calibration with periodic x on 1D (verify 2D reproduces periodic-x exact Bloch sum to <1e-12):
    B2 = np.diag([1.0, -1.0])
    W2 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=float)
    Y2 = np.array([[0.0, -1j], [1j, 0.0]], dtype=complex)
    m7 = 1.0 + 1.5 * s7_1d
    h7 = np.kron(np.diag(0.5 * (s7_1d[1:] + s7_1d[:-1]), 1), -(B2 + 1j * W2) / 2.0)
    h7 = h7 + h7.conj().T + np.kron(np.diag(m7), B2)
    Hc7, Hp7 = np.kron(np.diag(s7_1d), B2), np.kron(np.diag(s7_1d), Y2)
    kx_p = 2.0 * math.pi * np.arange(8) / 8.0
    ky_ap = (2.0 * math.pi / 8.0) * (np.arange(8) + 0.5)
    ew_ref_perx = 0.0
    for kx, ky, kz in product(kx_p, ky_ap, ky_ap):
        c3 = math.cos(kx) + math.cos(ky) + math.cos(kz)
        p3 = math.sqrt(math.sin(kx) ** 2 + math.sin(ky) ** 2 + math.sin(kz) ** 2)
        ew_ref_perx += float(np.sum(np.abs(np.linalg.eigvalsh(h7 - c3 * Hc7 + p3 * Hp7)))) / (8 ** 3)
    ew_ref_perx = 2.0 * float(np.sum(m7)) - ew_ref_perx
    wilson_cal_err = abs(ew_2d_cal / 8.0 - ew_ref_perx)

    # 3A-ii: Exact 2D Wilson fermion corner energy for 7|8 and 8|9 across Lx=10, 14 (L_t=8) and Lx=10 (L_t=12)
    wilson_rows = {}
    for label, D_lo, Lx, Lt in (("7|8_Lx10_Lt8", 7, 10, 8), ("7|8_Lx14_Lt8", 7, 14, 8), ("8|9_Lx10_Lt8", 8, 10, 8), ("7|8_Lx10_Lt12", 7, 10, 12)):
        Lw = D_lo + 3
        n_lo = np.zeros((Lw, Lx), dtype=int)
        n_lo[1 : 1 + D_lo, :] = 1
        n_hi = np.zeros((Lw, Lx), dtype=int)
        n_hi[1 : 2 + D_lo, :] = 1
        n_st = np.zeros((Lw, Lx), dtype=int)
        n_st[1 : 1 + D_lo, :] = 1
        n_st[1 + D_lo, : Lx // 2] = 1
        e_lo, s_lo = _wilson_2d_cross_section(n_lo, L_t=Lt)
        e_hi, s_hi = _wilson_2d_cross_section(n_hi, L_t=Lt)
        e_st, s_st = _wilson_2d_cross_section(n_st, L_t=Lt)
        f0_ref = _uniform_wilson(Lt)
        ds = s_st - 0.5 * (s_lo + s_hi)
        tau_raw = 0.5 * (e_st - 0.5 * (e_lo + e_hi))
        tau_sub = 0.5 * ((e_st - f0_ref * s_st) - 0.5 * ((e_lo - f0_ref * s_lo) + (e_hi - f0_ref * s_hi)))
        wilson_rows[label] = {"ds": ds, "tau_raw": tau_raw, "tau_coex_sub": tau_sub}

    # 3A-iii: Exact 2D SCHA gauge corner energy for 7|8 (L=6, 8) and 8|9 (L=6)
    scha_rows = {}
    for label, D_lo, Lx in (("7|8_L6", 7, 6), ("8|9_L6", 8, 6), ("7|8_L8", 7, 8)):
        g0 = _scha_uniform(Lx)[0]
        s_lo_1d = np.r_[0.0, 0.875, np.ones(D_lo - 2), 0.875, 0.0]
        s_hi_1d = np.r_[0.0, 0.875, np.ones(D_lo - 1), 0.875, 0.0]
        e_lo_1d = _scha_film_1d(s_lo_1d, L=Lx)[0]
        e_hi_1d = _scha_film_1d(s_hi_1d, L=Lx)[0]
        Lw = D_lo + 3
        n_st = np.zeros((Lw, Lx), dtype=int)
        n_st[1 : 1 + D_lo, :] = 1
        n_st[1 + D_lo, : Lx // 2] = 1
        e_st, s_st, it_st = _scha_2d_cross_section(n_st, L_t=Lx)
        s_lo_tot = float(s_lo_1d.sum()) * Lx
        s_hi_tot = float(s_hi_1d.sum()) * Lx
        tau_raw = 0.5 * (e_st - 0.5 * (e_lo_1d * Lx + e_hi_1d * Lx))
        tau_sub = 0.5 * ((e_st - g0 * s_st) - 0.5 * ((e_lo_1d * Lx - g0 * s_lo_tot) + (e_hi_1d * Lx - g0 * s_hi_tot)))
        scha_rows[label] = {"ds": s_st - 0.5 * (s_lo_tot + s_hi_tot), "tau_raw": tau_raw, "tau_coex_sub": tau_sub, "iters": it_st}

    tau_w_78 = wilson_rows["7|8_Lx14_Lt8"]["tau_coex_sub"]
    tau_w_89 = wilson_rows["8|9_Lx10_Lt8"]["tau_coex_sub"]
    tau_g_78 = scha_rows["7|8_L8"]["tau_coex_sub"]
    tau_g_89 = scha_rows["8|9_L6"]["tau_coex_sub"]
    tau_part_iso = g1b["step_partial"]["isotropic"]["tau_partial"]
    tau_part_mix = g1b["step_partial"]["mixed_unitspeed"]["tau_partial"]
    tau_full_78_iso = tau_part_iso + tau_w_78 + tau_g_78
    tau_full_78_mix = tau_part_mix + tau_w_78 + tau_g_78
    tau_full_89_iso = tau_part_iso + tau_w_89 + tau_g_89
    tau_full_89_mix = tau_part_mix + tau_w_89 + tau_g_89

    df_78 = g2["L16_vs_L32_cliff"]["L32"]["gap_D7"]
    df_89 = g2["L16_vs_L32_cliff"]["L32"]["gap_D9"]
    df_78_pp = g2["L16_vs_L32_cliff"]["L32"]["df_78_pp_loaded"]

    def _nuc_pair(tau_v: float, df_v: float) -> dict:
        return {
            "tau": tau_v,
            "df": df_v,
            "circular_2d": {"R_c": tau_v / df_v, "E_c": math.pi * (tau_v ** 2) / df_v},
            "spherical_3d_on_3d_face": {
                "R_c": 2.0 * tau_v / df_v,
                "E_c": (16.0 * math.pi / 3.0) * (tau_v ** 3) / (df_v ** 2),
            },
        }

    nucleation = {
        "scope_note": (
            "Composite finite-size step estimate combining Step.py (L=256) orbital+relay, "
            "2D-cross-section U=1 Wilson (7|8 at Lx=14,Lt=8; 8|9 at Lx=10,Lt=8), and 2D SCHA "
            "gauge (7|8 at L=8; 8|9 at L=6), under isotropic continuum capillarity for both "
            "2D circular (R_c=tau/df, E_c=pi*tau^2/df) and 3D spherical (R_c=2*tau/df, "
            "E_c=16*pi*tau^3/(3*df^2)) nucleation geometries."
        ),
        "df_78_L32": df_78,
        "df_89_L32": df_89,
        "df_78_pp_loaded_L32": df_78_pp,
        "tau_partial_iso": tau_part_iso,
        "tau_partial_mix": tau_part_mix,
        "tau_wilson_78": tau_w_78,
        "tau_wilson_89": tau_w_89,
        "tau_scha_78": tau_g_78,
        "tau_scha_89": tau_g_89,
        "tau_full_78_iso": tau_full_78_iso,
        "tau_full_78_mix": tau_full_78_mix,
        "tau_full_89_iso": tau_full_89_iso,
        "tau_full_89_mix": tau_full_89_mix,
        "amplification_vs_partial_89_iso": tau_full_89_iso / tau_part_iso,
        "ledge_89_iso": _nuc_pair(tau_full_89_iso, df_89),
        "ledge_89_mix": _nuc_pair(tau_full_89_mix, df_89),
        "ledge_78_iso": _nuc_pair(tau_full_78_iso, df_78),
        "ledge_78_mix": _nuc_pair(tau_full_78_mix, df_78),
    }

    # 3B-i: Exact 4D FFT + open-w isotropic-relay point-bump & point-pit defect energies on D=8 (+- vs ++)
    mu, v = 0.75, 0.625
    Lt_p = 16
    L1 = 2.0 - 2.0 * np.cos(2.0 * math.pi * np.arange(Lt_p) / Lt_p)
    Lap3 = L1[:, None, None] + L1[None, :, None] + L1[None, None, :]
    Nw = 48
    D1 = np.diff(np.eye(Nw), axis=0)
    Aw = D1.T @ D1
    ev_w, U_w = eigh(Aw)

    def M_pt_diag(w0: int) -> float:
        denom = ev_w[:, None, None, None] + Lap3[None, :, :, :] + mu * mu
        return 1.0 - mu * mu * float(np.dot(U_w[w0] ** 2, np.mean(1.0 / denom, axis=(1, 2, 3))))

    pt_defects = {}
    for lbl, sgn in (("pm", -1.0), ("pp", +1.0)):
        S0 = np.r_[np.ones(20), np.zeros(8), sgn * np.ones(20)]
        q0 = np.linalg.solve(Aw + mu * mu * np.eye(Nw), mu * mu * v * S0)
        MS0 = S0 - q0 / v
        dE_bump = mu * mu * v * v * ((-sgn) * MS0[28]) + 0.5 * mu * mu * v * v * M_pt_diag(28)
        dE_pit = mu * mu * v * v * ((+sgn) * MS0[27]) + 0.5 * mu * mu * v * v * M_pt_diag(27)
        pt_defects[lbl] = {"dE_relay_bump": float(dE_bump), "dE_relay_pit": float(dE_pit), "dE_orb_point": 6.0 / 32.0 + 0.75 * 0.25}

    # 3B-ii: Effective parity-conserving (g=0, even-N_A) 1D quantum ledge ED across N=4,6,8,10
    K_hop, u_pair = 1.0 / 32.0, 0.010

    def solve_ledge_ed(N: int, tau_val: float, df_val: float) -> dict:
        even_st = [s for s in range(1 << N) if s.bit_count() % 2 == 0]
        st_idx = {s: i for i, s in enumerate(even_st)}
        M = len(even_st)
        H = np.zeros((M, M), dtype=float)
        for i, st in enumerate(even_st):
            n_adv = st.bit_count()
            n_kinks = sum(((st >> j) & 1) != ((st >> ((j + 1) % N)) & 1) for j in range(N))
            H[i, i] = tau_val * n_kinks + df_val * n_adv
            for j in range(N):
                b1 = (st >> j) & 1
                b2 = (st >> ((j + 1) % N)) & 1
                st2 = st ^ (1 << j) ^ (1 << ((j + 1) % N))
                H[i, st_idx[st2]] -= K_hop if b1 != b2 else u_pair
        ev, vec = eigh(H)
        psi0 = vec[:, 0]
        p0 = float(psi0[st_idx[0]] ** 2)
        pN = float(psi0[st_idx[(1 << N) - 1]] ** 2)
        mean_n = float(sum((psi0[i] ** 2) * st.bit_count() for i, st in enumerate(even_st)) / N)
        return {"N": N, "E0": float(ev[0]), "gap": float(ev[1] - ev[0]), "mean_n_frac": mean_n, "P_all0": p0, "P_allN": pN}

    ledge_cases = {
        "7|8_pm_full_tau_N10": solve_ledge_ed(10, tau_full_78_iso, -df_78),
        "8|9_pm_full_tau_N10": solve_ledge_ed(10, tau_full_89_iso, +df_89),
        "7|8_pm_partial_tau_N10": solve_ledge_ed(10, tau_part_iso, -df_78),
        "8|9_pm_partial_tau_N10": solve_ledge_ed(10, tau_part_iso, +df_89),
        "7|8_pp_derived_bias_full_tau_N10_MUST_FAIL": solve_ledge_ed(10, tau_full_78_iso, +df_78_pp),
        "imposed_pos_bias_5e4_sign_control": solve_ledge_ed(10, tau_full_78_iso, +5.0e-4),
    }
    tunnel_scaling = [solve_ledge_ed(N, tau_full_78_iso, 0.0) for N in (4, 6, 8, 10)]
    tun_gaps = [r["gap"] for r in tunnel_scaling]
    tun_ratios = [tun_gaps[i + 1] / tun_gaps[i] for i in range(len(tun_gaps) - 1)]

    # 3B-iii: Open-chain isolated single-domain-wall ED (fixed left=0, right=1 boundaries; N_free=8)
    # In the parity-conserving Hamiltonian, K-swap at an isolated wall creates 2 extra kinks (+2*tau),
    # whereas u-pair flip translates the wall by 2 sites -> first-order bandwidth 4*u = 0.040!
    def isolated_wall_band(N_free: int, tau_val: float) -> dict:
        # Even-parity subset of the N_free interior sites (boundary left=0, right=1 gives odd kink count >= 1)
        st_list = [s for s in range(1 << N_free) if s.bit_count() % 2 == 0]
        st_idx = {s: i for i, s in enumerate(st_list)}
        M = len(st_list)
        H = np.zeros((M, M), dtype=float)
        # Single-wall states in this even-parity sector: 00000000 (wall at right), 00000011, 00001111, 00111111, 11111111 (5 positions!)
        n_1wall = N_free // 2 + 1
        for i, st in enumerate(st_list):
            bits = [0] + [(st >> j) & 1 for j in range(N_free)] + [1]
            n_kinks = sum(bits[j] != bits[j + 1] for j in range(N_free + 1))
            H[i, i] = tau_val * n_kinks
            for j in range(N_free - 1):
                b1, b2 = (st >> j) & 1, (st >> (j + 1)) & 1
                st2 = st ^ (1 << j) ^ (1 << (j + 1))
                H[i, st_idx[st2]] -= K_hop if b1 != b2 else u_pair
        ev = np.linalg.eigvalsh(H)
        # Finite-size open-chain 1-wall tight-binding bandwidth for n_1wall sites is 4*u*cos(pi/(n_1wall+1))
        tb_exact = 4.0 * u_pair * math.cos(math.pi / (n_1wall + 1))
        return {
            "N_free": N_free,
            "n_1wall_positions": n_1wall,
            "E_band_min": float(ev[0]),
            "E_band_max": float(ev[n_1wall - 1]),
            "E_next_3wall": float(ev[n_1wall]),
            "measured_bandwidth": float(ev[n_1wall - 1] - ev[0]),
            "first_order_4u_open_tb": tb_exact,
            "asymptotic_first_order_4u": 4.0 * u_pair,
            "single_particle_hopping_4K": 4.0 * K_hop,
        }

    wall_band_phys = isolated_wall_band(8, tau_full_78_iso)
    wall_band_large_tau = isolated_wall_band(8, 20.0)

    ok = bool(
        scha_cal_err < 1e-12
        and wilson_cal_err < 1e-12
        and abs(wilson_rows["7|8_Lx14_Lt8"]["tau_coex_sub"] - wilson_rows["7|8_Lx10_Lt8"]["tau_coex_sub"]) < 1e-4
        and abs(scha_rows["7|8_L8"]["tau_coex_sub"] - scha_rows["7|8_L6"]["tau_coex_sub"]) < 5e-5
        and tau_full_78_iso > 0.16
        and tau_full_89_iso > 0.16
        and nucleation["ledge_89_iso"]["circular_2d"]["R_c"] > 1900.0
        and nucleation["ledge_89_iso"]["spherical_3d_on_3d_face"]["R_c"] > 3800.0
        and ledge_cases["7|8_pm_full_tau_N10"]["mean_n_frac"] > 0.99
        and ledge_cases["8|9_pm_full_tau_N10"]["mean_n_frac"] < 0.01
        and ledge_cases["7|8_pp_derived_bias_full_tau_N10_MUST_FAIL"]["mean_n_frac"] < 0.01
        and all(r < 0.15 for r in tun_ratios)
        and tun_gaps[-1] < 5e-6
        and abs(wall_band_large_tau["measured_bandwidth"] - wall_band_large_tau["first_order_4u_open_tb"]) < 5e-4
    )
    return {
        "pass": ok,
        "calibrations_2d_vs_1d": {"scha_abs_err": scha_cal_err, "wilson_perx_abs_err": wilson_cal_err},
        "wilson_2d_step_corners": wilson_rows,
        "scha_2d_step_corners": scha_rows,
        "full_step_nucleation": nucleation,
        "point_defect_4d_relay": pt_defects,
        "quantum_ledge_ed": ledge_cases,
        "degeneracy_tunneling_suppression_N4_to_N10": {"rows": tunnel_scaling, "step_ratios": tun_ratios},
        "isolated_domain_wall_band": {"at_tau_full_78_iso": wall_band_phys, "large_tau_20_control": wall_band_large_tau},
    }


# =============================================================================
# GATE 4: PAIRED CONSISTENCY, SENSITIVITY, & MUST-FAIL CONTROLS
# =============================================================================


def run_gate4_controls(g1a: dict, g1b: dict, g2: dict, g3: dict) -> dict:
    ref16 = {int(k): v for k, v in g1b["relay"]["ref16"].items()}
    kap = g1b["relay"]["kappa"]
    r_d = g1b["relay"]["r"]
    sigma_b = g1b["relay"]["sigma_b"]

    # Control 1 (MUST-FAIL): K=1/16, v=0.5 metastable D=1 trap (D=1 -> 2 rises instead of dropping)
    drop_k16_v05 = ref16[1] - ref16[2] + 2.0 * sigma_b * 0.64 * (r_d - r_d * r_d - kap * (r_d ** 8))

    # Control 2 (MUST-FAIL): K=0.10, mu=0.50, v=1/sqrt(32) false local D=8 minimum (D=1 beats D=8 globally)
    k0 = math.acosh(1.125)
    def bad_film(d: int) -> float:
        return ref16[d] - 0.30 + (1.0 + math.exp(-k0 * d)) / (256.0 * math.sinh(k0))
    p0 = k0 * math.exp(-8.0 * k0) / (256.0 * math.sinh(k0))
    bad_lo = max((bad_film(8) - bad_film(8 + h)) / h for h in (1, 2))
    bad_hi = min((bad_film(8 - h) - bad_film(8)) / h for h in (1, 2))
    bad_gap_d1 = bad_film(1) - bad_film(8) - 7.0 * p0

    checks = {
        "twohole_1020_direct_err_ok": g1a["direct_D4_L4"]["abs_err"] < 1e-12,
        "gravity_span_16_vs_24_ok": abs(g1b["gravity"]["Jlo_span16"]["M"] - g1b["gravity"]["Jlo_span24"]["M"]) < 1e-5,
        "must_fail_K16_v05_D1_trap": drop_k16_v05 < -0.01,
        "must_fail_weak_relay_false_local_min": bool(bad_lo < p0 < bad_hi and bad_gap_d1 < -0.02),
        "must_fail_pp_planar_concave": bool(g1b["relay"]["C1_pp"] < 0.0 and g1b["relay"]["C2_pp"] < 0.0),
        "must_fail_pp_quantum_ledge_not_D8": g3["quantum_ledge_ed"]["7|8_pp_derived_bias_full_tau_N10_MUST_FAIL"]["mean_n_frac"] < 0.01,
        "calib_2d_scha_and_wilson_ok": bool(g3["calibrations_2d_vs_1d"]["scha_abs_err"] < 1e-12 and g3["calibrations_2d_vs_1d"]["wilson_perx_abs_err"] < 1e-12),
    }
    return {
        "pass": all(checks.values()),
        "checks": checks,
        "K16_v05_drop12": drop_k16_v05,
        "weak_relay_bad_gap_D1": bad_gap_d1,
        "weak_relay_p0": p0,
        "weak_relay_local_interval": [bad_lo, bad_hi],
    }


def main() -> None:
    t0 = time.time()
    g1a = run_gate1a_twohole()
    t1 = time.time()
    g1b = run_gate1b_to_1e_relay_dimer_gravity_step()
    t2 = time.time()
    g2 = run_gate2_relay_bulk_and_interface(g1b)
    t3 = time.time()
    g3 = run_gate3_step_energy_and_quantum_mobility(g1b, g2)
    t4 = time.time()
    g4 = run_gate4_controls(g1a, g1b, g2, g3)
    t5 = time.time()

    all_pass = bool(g1a["pass"] and g1b["pass"] and g2["pass"] and g3["pass"] and g4["pass"])
    report = {
        "sprint": "Tier-1 Sprint 17A",
        "elapsed_s": t5 - t0,
        "timings_s": {
            "gate1a_twohole": t1 - t0,
            "gate1b_to_1e_relay_dimer_grav_step": t2 - t1,
            "gate2_bulk_crystals_L32_softening": t3 - t2,
            "gate3_full_step_and_quantum_mobility": t4 - t3,
            "gate4_controls": t5 - t4,
        },
        "all_pass": all_pass,
        "gate1a_twohole": g1a,
        "gate1b_to_1e": g1b,
        "gate2_relay_bulk_and_interface": g2,
        "gate3_step_energy_and_mobility": g3,
        "gate4_controls": g4,
    }
    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(report, indent=2) + "\n")
    print(f"S17A ALL_PASS={all_pass} elapsed={t5 - t0:.2f}s")
    print(
        f"  G1A={g1a['pass']} (TwoHole C1_def={g1a['L32_wilson']['full_one_mob_plus_top']['C1_deficit_factor']:.3e}x)"
        f" G1B-E={g1b['pass']} (Relay M={g1b['gravity']['Jhi_span16']['M']:.2f}..{g1b['gravity']['Jlo_span16']['M']:.2f})"
    )
    print(
        f"  G2={g2['pass']} (min_crystal_excess={g2['crystals_K32_plus_relay']['min_excess_above_coex_K32_iso']:+.5f},"
        f" L32_margin={g2['L16_vs_L32_cliff']['L32']['sigma_margin_pct']:.3f}%)"
    )
    print(
        f"  G3={g3['pass']} (tau_full_89_iso={g3['full_step_nucleation']['tau_full_89_iso']:.5f},"
        f" R2d_89={g3['full_step_nucleation']['ledge_89_iso']['circular_2d']['R_c']:.1f},"
        f" R3d_89={g3['full_step_nucleation']['ledge_89_iso']['spherical_3d_on_3d_face']['R_c']:.1f},"
        f" tun_gap_N10={g3['degeneracy_tunneling_suppression_N4_to_N10']['rows'][-1]['gap']:.3e})"
        f" G4={g4['pass']}"
    )
    if not all_pass:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
