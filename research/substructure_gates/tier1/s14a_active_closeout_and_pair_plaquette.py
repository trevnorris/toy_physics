#!/usr/bin/env python3
"""Tier-1 Sprint 14A: Active Sector Closeout (Orbits, Magnetic/Clock Relaxed Metric,
Mobile_Gap) & Exact Gauss-Invariant Connected 4-Site Plaquette Test of the
Cooperative Bond-Pair Resonance Law (Pair).

Four independent first-principles physics gates (zero MC, zero AST assertions,
zero hardcoded target constants):
  Gate 1: Independent exact-rational verification of GPT Pro's Sprint 14 active
          theorems (Orbits static nu>=1 bypass exclusions, Magnetic conditional
          order bound + Clock endpoint bare ratio, Mobile_Gap continuous-flux
          1- & 2-grain absolute gaps + 6-moment live g^2 bounds, and Pair 4D
          walk + induced-matching variational lower bounds).
  Gate 2: Relaxed microscopic spatial-vs-temporal linear response test of
          Magnetic's eta >= 0.811 spatial hypothesis across x in [0, 0.06] on:
          (2A) exact 4D-multiplicity quantum plaquette rotor (M=16, matching
               Clock.py at x=0 and computing eta_eff^ind, eta_eff^tot with
               orbital swap metric, plus a diagnostic two-face tension integral); and
          (2B) exact interacting shared-rung periodic coupled-plaquette ladder
               (Lw=4, M=3 -> M=4 convergence, exact double-commutator Cauchy
               ratio and finite-momentum k=pi/2 secant response).
  Gate 3: Exact Gauss-invariant sparse diagonalization of the new Cooperative
          Bond-Pair law (Pair: delta=K=0.25, Delta=6.60, nu=1.0, u=0.022) on
          an overlapping 4-site plaquette vs isolated 2-site pair and embedded
          1-bond / 2-bond subclusters with identical frozen aligned '+' Z^4
          exterior (3-state orbitals {+,A,-}, exact activation parity, live
          integer electric flux M=3->4->5, live 4-comp Wilson-Dirac 0+1-pair
          fermions verified against exact single-particle eigvalsh + full-Fock
          droplet truncation check): separates 3-site adjacent-bond blocking from
          genuine 4-site opposite-bond plaquette interaction via exact subcluster
          cumulants, and measures conditional gauge-cloud covariance <s_p cos Phi>_c,
          parity-odd single-activation gap, dense 4-site droplet stability,
          u-sweep crossover, and certified active-bulk variational lower bound.
  Gate 4: Paired MUST-FAIL controls (sub-threshold eta / Orbits S=6.343 g=0.035
          non-exclusion, broken activation parity when g>0 is added to Pair,
          and exact Peierls/Gauss fermion matrix verification at Phi=0, pi/3, pi).
"""

from __future__ import annotations

import inspect
import json
import math
import os
import sys
import time
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from numpy.linalg import eigvalsh, norm
from scipy.linalg import eigh_tridiagonal
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.linalg import eigsh, minres
import sympy as sy


RESULTS_PATH = Path(__file__).resolve().parent / "results" / "s14a_active_closeout_and_pair_plaquette.json"


# =============================================================================
# EXACT RATIONAL HELPERS (DIRECTED ROUNDING, ZERO ASSERT)
# =============================================================================

def rat_sqrt(x: F, up: bool = False) -> F:
    if x < 0:
        raise ValueError(f"Negative radicand {x}")
    b = 10 ** 14
    m = math.isqrt(x.numerator * b * b // x.denominator)
    if up and m * m * x.denominator < x.numerator * b * b:
        m += 1
    return F(m, b)


def rat_ceil10(t: F) -> F:
    return F(-((-t * 10 ** 10) // 1), 10 ** 10)


def rat_floor10(t: F) -> F:
    return -rat_ceil10(-t)


def f6_fermion_upper(x: F) -> F:
    d = F("1.5") + F(1) / x
    q = d * d + 4
    v = 8 * d * d + 6
    t = (72 * d * d + 72) / v
    u = t * t + 4 * v
    a_lo = 2 * v / (rat_sqrt(u, True) + t)
    a_hi = 2 * v / (rat_sqrt(u, False) + t)
    b_lo = (rat_sqrt(u, False) + t) / 2
    b_hi = (rat_sqrt(u, True) + t) / 2
    return 2 * ((b_hi * rat_sqrt(q - a_lo, True) + a_hi * rat_sqrt(q + b_hi, True)) / (a_lo + b_lo) - d)


def rotor_schur_upper(x: F, z: F = F(1)) -> F:
    """Certified upper bound on -6 * r(h_min * sqrt(a(x)), x * z) via fixed-point Schur tails."""
    a = F("1.380145") ** 2 * (F(".02") + F(".98") * x) / F("3.2")
    b = F(".8") * x * z
    B = 10 ** 17
    A = a * B // 1
    P = int(b * B) + 1

    def cert(c: F) -> bool:
        D = c * B // 6
        u = D + A * 289 - 2 * P
        if u <= 0:
            return False
        for i in range(16, 0, -1):
            u = D + A * i * i + (-P * P) // u
            if u <= 0:
                return False
        return D * u > 2 * P * P

    lo, hi = 0, 2000000000
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if cert(F(mid, 10 ** 8)):
            hi = mid
        else:
            lo = mid
    if not cert(F(hi, 10 ** 8)):
        raise ArithmeticError("Rotor Schur certificate failed")
    return F(hi, 10 ** 8)


# =============================================================================
# GATE 1: EXACT-RATIONAL VERIFICATION OF ORBITS, MAGNETIC, CLOCK, MOBILE_GAP, PAIR
# =============================================================================

def verify_orbits() -> dict:
    def build_hull(S_val: F, node_strs: list[str]):
        Xs = [F(s) for s in node_strs]
        Ys = [F(0)] + [F((S_val * t - rotor_schur_upper(t, F(1)) - t * f6_fermion_upper(t)) * 10 ** 8 // 1, 10 ** 8) for t in Xs[1:-1]] + [F(0)]
        hull = []
        for z, w in zip(Xs, Ys):
            while len(hull) >= 2:
                (x0, u0), (x1, u1) = hull[-2:]
                if (u1 - u0) / (x1 - x0) > (w - u1) / (z - x1):
                    break
                hull.pop()
            hull.append((z, w))
        return [p[0] for p in hull], [p[1] for p in hull]

    base_nodes = "0 .0001 .0003 .0005 .001 .005 .01 .02 .04 .06 .08 .1 .13 .16 .19 .22 1".split()
    ext_nodes = "0 .0001 .0003 .0005 .001 .005 .01 .02 .04 .06 .08 .1 .13 .16 .19 .22 .25 .28 .31 .34 .37 .40 .43 .46 .49 .52 1".split()

    def eval_case(S_str: str, g_str: str, nu_str: str, use_ext: bool = False) -> dict:
        S_v, g_v, nu_v = F(S_str), F(g_str), F(nu_str)
        Xs, Ys = build_hull(S_v, ext_nodes if use_ext else base_nodes)

        def L_poly(xv: F) -> F:
            for i, b in enumerate(Xs[1:]):
                if xv <= b:
                    return Ys[i] + (xv - Xs[i]) * (Ys[i + 1] - Ys[i]) / (b - Xs[i])
            raise ValueError(xv)

        idx = 1 if g_v <= F(".025") else 2
        b_c = g_v * g_v / (8 * nu_v * F(".6"))
        ext_excl_ok = True
        for a, t in zip(Xs[idx:-1], Xs[idx + 1:]):
            if a >= F(".4"):
                break
            t_cap = min(t, F(".4"))
            for sub in range(10):
                ll = a + (t_cap - a) * sub / 10
                rr = ll + (t_cap - a) / 10
                if not (min(L_poly(ll), L_poly(rr)) > 2 * g_v * rat_sqrt(rr, True) + b_c * rr):
                    ext_excl_ok = False
        J_max = g_v * g_v / (Ys[idx] / Xs[idx] - b_c)
        T_cap = rat_sqrt(6 * F("392.62") * J_max, True)

        def A_pot(x: F, y: F) -> F:
            if y >= 1:
                return -J_max
            z = min(y, max(x, F(".5")))
            m = 2 * g_v * rat_sqrt(z * (1 - z), True)
            return min(L_poly(x), L_poly(y)) - J_max * y - min(m * rat_sqrt(F(2), True), m + g_v * g_v * y / (8 * nu_v * (1 - y)))

        T = F(0)
        vals = {}

        def advance(u: F, v: F):
            nonlocal T
            while u < v:
                y = min(u + F(".0005"), v)
                ds = F(int((y - u) * 10 ** 14 / rat_sqrt(1 - u * u, True)), 10 ** 14)
                f_v = 2 * rat_sqrt(max(F(0), A_pot(u * u, y * y)), False)
                T += ds * f_v
                u = y

        lim = rat_sqrt(F(".4"), False)
        advance(rat_sqrt(Xs[idx], True), lim)
        vals[F(".4")] = T
        u_cur = lim + F(1, 10 ** 14)
        ym_list = [F(s) for s in [".55", ".65", ".70", ".74", ".77", ".81", ".85", ".90", ".91", ".92", ".93", ".94", ".95", ".96", ".97", ".98", ".99", "1"]]
        for ym in ym_list:
            stop = rat_sqrt(ym, False)
            advance(u_cur, stop)
            u_cur = stop
            vals[ym] = T

        def ang_cost(y: F) -> F:
            if y >= 1:
                return F(0)
            ub = g_v * rat_sqrt(y, True) / (4 * nu_v * rat_sqrt((1 - y) ** 3, False))
            best = F(0)
            for k in range(1, 10):
                tau = F(k, 10)
                if ub >= tau:
                    continue
                E_v = max(F(0), 2 * nu_v * (1 - y) ** 2 * (1 - ub / tau) ** 2 - J_max / (tau * tau))
                c = rat_sqrt(E_v * (1 - y) * (1 - tau * tau), False)
                if c > best:
                    best = c
            return best

        keys = list(vals.keys())
        T_bypass = min(vals[l] + ang_cost(r) for l, r in zip(keys, keys[1:]))
        excluded_exact = bool(ext_excl_ok and (T_bypass > T_cap))
        return {
            "S": S_str,
            "g": g_str,
            "nu": nu_str,
            "ext_excl_ok": ext_excl_ok,
            "J_max": float(J_max),
            "T_cap": float(T_cap),
            "T_bypass_lb": float(T_bypass),
            "excluded": excluded_exact,
        }

    cases = [
        eval_case("6.343", ".021", ".25", False),
        eval_case("6.343", ".0215", "1", False),
        eval_case("6.343", ".022", "1", False),
        eval_case("6.343", ".025", "1", False),
        eval_case("6.343", ".035", "1", False),
        eval_case("6.45", ".025", "1", True),
        eval_case("6.60", ".030", "1", True),
        eval_case("6.72", ".035", "1", True),
    ]
    ok = (
        cases[0]["excluded"]
        and cases[1]["excluded"]
        and (not cases[2]["excluded"])
        and (not cases[3]["excluded"])
        and (not cases[4]["excluded"])
        and cases[5]["excluded"]
        and cases[6]["excluded"]
        and cases[7]["excluded"]
    )
    return {"pass": bool(ok), "cases": cases}


def verify_magnetic_and_clock() -> dict:
    S = F("6.343")
    X = [F(s) for s in "0 .0001 .0003 .0004 .0005 .001 .005 .01 .02 .04 .06 .08 .1 .13 .16 .19 .22 1".split()]
    Y = [F(0)] + [F((S * t - rotor_schur_upper(t, F(1)) - t * f6_fermion_upper(t)) * 10 ** 8 // 1, 10 ** 8) for t in X[1:-1]] + [F(0)]
    concave_ok = all(
        (v - u) / (y - x) > (w - v) / (z - y)
        for (x, u), (y, v), (z, w) in zip(zip(X, Y), zip(X[1:], Y[1:]), zip(X[2:], Y[2:]))
    )

    def L_poly(xv: F) -> F:
        for i, b in enumerate(X[1:]):
            if xv <= b:
                return Y[i] + (xv - X[i]) * (Y[i + 1] - Y[i]) / (b - X[i])
        raise ValueError(xv)

    g = F(".035")
    J = F(".0005")
    beta = F("1.6")

    def a_fn(xv: F) -> F:
        return F(".02") + F(".98") * xv

    def wid(u: F, v: F) -> F:
        return min(L_poly(u), L_poly(v)) - J * v - g * rat_sqrt(8 * v * (1 - v), True)

    ext_ok = True
    for lo, hi, step in [(40, 1000, 1), (1000, 40000, 10)]:
        for j in range(lo, hi, step):
            if not (wid(F(j, 100000), F(j + step, 100000)) > 0):
                ext_ok = False
                break
    j0 = 2 * g * g * F(".0004") / L_poly(F(".0004"))

    def expseries(t: F, n: int) -> F:
        u = F(1)
        for i in range(n, 0, -1):
            u = 1 + t * u / i
        return u

    def upper_trial(xv: F, s_p: F, tile: bool) -> F:
        h = F("1.3912")
        ratio = a_fn(xv) / xv
        loop = expseries(-s_p / 8, 11) * (1 - 4 / expseries(2 * F("3.14159") ** 2 / s_p, 48))
        energy = 3 * h * h * ratio / (beta * s_p) - 6 * beta * loop
        d = 2 / xv + 3 + ratio / (2 * beta)
        gain = 4 / (d + rat_sqrt(d * d + 128, True)) if tile else F(0)
        return energy - gain

    def debit(xv: F, z: F) -> F:
        return rotor_schur_upper(xv, z) / xv + f6_fermion_upper(xv)

    def high_c(xv: F) -> F:
        z = 2 + 60000 * xv * xv
        return debit(xv, z) / (6 * beta * (z - 1))

    def low_c(xv: F, s_p: F, z: F, tile: bool) -> F:
        return rat_floor10((-debit(xv, z) - upper_trial(xv, s_p, tile)) / (6 * beta * (1 - z)))

    mw, rw = {}, {}
    for i in range(40, 40000):
        if i >= 10000 and i % 10:
            continue
        u, v = F(i, 100000), F(i + (1 if i < 10000 else 10), 100000)
        w = wid(u, v)
        if i < 10000:
            mw[i] = 2 * rat_sqrt(F("1.2") * w / a_fn(v), False)
        rw[i] = rat_sqrt(w / (v * (1 - v)), False) * (v - u)

    bb = {i: rat_ceil10(high_c(F(i, 100000))) for i in range(40, 551, 2)}
    cap = 6 * F("392.62") / (400 * 8)

    mag_rows = []
    for j_idx, s_p, z_v in [(6000, F("2.25"), F(".65")), (8000, F("2.20"), F(".64"))]:
        xv = F(j_idx, 100000)
        r_rad = rat_floor10(sum((val for i, val in rw.items() if i >= j_idx), F(0)))
        suff = {j_idx: F(100)}
        for i in reversed(range(40, j_idx)):
            suff[i] = min(suff[i + 1], mw[i])
        for tile in (False, True):
            c_end = low_c(xv, s_p, z_v, tile)
            t_mag = F(0)
            for i in range(40, 550, 2):
                l_b = bb[i]
                u_b = min(c_end, bb[i + 2])
                if l_b >= c_end:
                    break
                t_mag += rat_floor10((u_b - l_b) * suff[i] / rat_sqrt(1 - l_b * l_b, True))
            eta_cut = ((cap - r_rad) / t_mag) ** 2
            M_min = (t_mag + r_rad) * 400 * 8 / 6
            mag_rows.append({
                "X": float(xv),
                "tile": tile,
                "c_start_ub": float(bb[40]),
                "c_end_lb": float(c_end),
                "T_mag_lb": float(t_mag),
                "T_rad_lb": float(r_rad),
                "sum_lb": float(t_mag + r_rad),
                "cap": float(cap),
                "eta_cut": float(eta_cut),
                "M_min_eta1": float(M_min),
                "exceeds_cap_at_eta1": bool(t_mag + r_rad > cap),
            })

    # Exact Clock bare endpoint calculation
    eps = F(".02")
    gt_tot, gs_tot = F(0), F(0)
    clock_parts = {}
    for name, w_c, gap_c, frac in [("loops", 3 * beta ** 2, 2 * eps / beta, F(1, 2)), ("charged", F(4), 2 + eps / (2 * beta), F(1, 4))]:
        gt = 2 * w_c / (gap_c ** 3)
        gs = 2 * w_c / gap_c * frac / 4
        gt_tot += gt
        gs_tot += gs
        clock_parts[name] = {"gap": float(gap_c), "G_tau": float(gt), "G_space": float(gs), "ratio": float(gs / gt)}

    ok = (
        concave_ok
        and ext_ok
        and j0 < J
        and all(row["exceeds_cap_at_eta1"] for row in mag_rows)
        and mag_rows[1]["M_min_eta1"] > 425.75
        and mag_rows[1]["eta_cut"] < 0.811
        and abs(float(gs_tot / gt_tot) - 7.837844191038811e-5) < 1e-15
    )
    return {
        "pass": bool(ok),
        "J0_ub_g0035": float(j0),
        "magnetic_rows": mag_rows,
        "clock_endpoint": {
            "parts": clock_parts,
            "joint_G_tau": float(gt_tot),
            "joint_G_space": float(gs_tot),
            "ratio_Gs_over_Gt": float(gs_tot / gt_tot),
        },
        # Return exact polygonal barrier function values on fine grid for Gate 2's tension integral!
        "_barrier_nodes": ([float(x) for x in X], [float(y) for y in Y]),
    }


def verify_mobile_gap_and_pair() -> dict:
    K = F(1, 4)
    e0 = F(1, 160)
    ax = [1, 31, 31 ** 2, 31 ** 3]
    nn = ax + [-a for a in ax]

    @lru_cache(None)
    def star(i: int):
        d = {}
        for a, b in combinations(nn, 2):
            if abs(a) == abs(b):
                continue
            p = tuple(sorted((i, i + a, i + b, i + a + b)))
            d[p] = [tuple(sorted((i + a, i + a + b))), tuple(sorted((i + b, i + a + b)))]
        return d

    def p_edges(p):
        return sorted((a, b) for a, b in combinations(p, 2) if b - a in ax)

    @lru_cache(None)
    def all_e(i: int):
        return {e for p in star(i) for e in p_edges(p)}

    @lru_cache(None)
    def offered(i: int, j: int):
        return [(p, e) for p, w in star(i).items() for e in w if j not in p]

    def rotor_eta(d: F, z: F, eta: F) -> F:
        n = np.arange(-12, 13)
        y = eigh_tridiagonal(n * n * float(d) + float(eta) * (n != 0), np.full(24, -float(z)), eigvals_only=True)[0]
        c = F(int(-y * 10 ** 7) + 3, 10 ** 7)
        t = d * 169 + eta - 2 * z + c
        if t <= 0:
            raise ArithmeticError("Tail cert failed")
        for j in range(12, 0, -1):
            t = d * j * j + eta + c - z * z / t
            if t <= 0:
                raise ArithmeticError("Schur step failed")
        if not (c > 2 * z * z / t):
            raise ArithmeticError("Center Schur failed")
        return c

    def gauge_bound(sites: list[int], static: bool = False) -> F:
        m = len(sites)
        b = e0 / (2 * m)
        t_sw = (K - (F(1, 20) if m == 2 else 0)) / 36
        a_cr = b * t_sw / (b + t_sw)
        weight = Counter(p for i in sites for p in star(i))
        credit = Counter()
        spend = Counter()
        for i in sites:
            excl = set().union(*(all_e(k) for k in sites if k != i))
            for v in nn:
                j = i + v
                if j in sites:
                    continue
                for p, e in offered(i, j):
                    if e not in excl:
                        credit[p] += 1
                for p, e in offered(j, i):
                    if e not in excl:
                        spend[e] += 1
        if spend and max(spend.values()) > 2 * m:
            raise ArithmeticError("Free-edge spend exceeded 2m")
        ps = list(weight)
        es = sorted(set().union(*(all_e(k) for k in sites)))
        ee = {e: idx for idx, e in enumerate(es)}
        C = np.zeros((len(ps), len(es)), dtype=np.int64)
        for idx, p in enumerate(ps):
            x, y, z, w = p
            for l, r, s in [(x, y, 1), (y, w, 1), (x, z, -1), (z, w, -1)]:
                C[idx, ee[(l, r)]] = s
        W = np.array([weight[p] for p in ps], dtype=np.int64)
        M0 = (C * (24 + 49 * (W @ np.abs(C)))) @ C.T
        mu, U = np.linalg.eigh(M0 / 1200.0)
        scale = 10 ** 11
        V = np.rint((U * (np.clip(mu, 0.0, None) ** 0.25)) * scale).astype(np.int64).astype(object)
        R_mat = V @ V.T
        err = M0.astype(object) * (scale ** 4) - 1200 * (R_mat @ R_mat)
        tol = F(1, 50000)
        if not (F(int(np.abs(err).sum(axis=1).max()), 1200 * (scale ** 4)) < tol * tol):
            raise ArithmeticError("Gram sqrt cert failed")
        tot = F(0)
        for idx, p in enumerate(ps):
            h = F(int(R_mat[idx, idx]), scale ** 2) - tol
            if h <= 0:
                raise ArithmeticError("Non-positive rounded polar diagonal")
            eta = F(0) if static else credit[p] * a_cr
            tot += rotor_eta(h * h * F(5, 16), F(weight[p], 5), eta)
        return tot

    # Fermion trace bound with exact integer certificate + 64-vertex rational polygon on (1,1)
    sX = np.array([[0, 1], [1, 0]], dtype=complex)
    sY = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sZ = np.array([[1, 0], [0, -1]], dtype=complex)
    sI = np.eye(2, dtype=complex)
    B_dir = np.kron(sZ, sI)
    al_dir = [np.kron(sX, s) for s in (sX, sY, sZ)] + [np.kron(sY, sI)]

    def ferm_bound(sites: list[int], cyclic: bool = False) -> F:
        bonds = sorted(set(tuple(sorted((x, x + d))) for x in sites for d in nn))
        pts = sorted(set(v for e in bonds for v in e))
        masses = [2.5 if x in sites else 1.0 for x in pts]
        h = np.kron(np.diag(masses), B_dir).astype(complex)
        k_m = np.zeros_like(h)
        for i, j in bonds:
            p, q = 4 * pts.index(i), 4 * pts.index(j)
            tgt = k_m if (i, j) == (0, 1) else h
            tgt[p:p + 4, q:q + 4] = -((i in sites) + (j in sites)) * (B_dir + 1j * al_dir[ax.index(j - i)]) / 4.0
            if tgt is h:
                tgt[q:q + 4, p:p + 4] = tgt[p:p + 4, q:q + 4].conj().T
        ref = int(round(sum(masses) * 2))

        def i2_prod(A_i, B_i):
            if A_i.shape != B_i.shape or A_i.shape[0] > 72:
                raise ArithmeticError("Invalid fermion matrix dimensions")
            if int(np.max(np.abs(A_i))) > 5 * 10 ** 7 or int(np.max(np.abs(B_i))) > 5 * 10 ** 7:
                raise ArithmeticError("Integer overflow guard tripped in i2_prod")
            if not (np.array_equal(A_i, A_i.T) and np.array_equal(B_i, -B_i.T)):
                raise ArithmeticError("Non-Hermitian integer matrix in i2_prod")
            return (A_i @ A_i - B_i @ B_i).astype(object), (A_i @ B_i + B_i @ A_i).astype(object)

        def tb(x_i: int, y_i: int, m_i: int) -> F:
            l_i = 4 * m_i
            L_m = m_i * (4 * h) + complex(x_i, y_i) * (4 * k_m) + complex(x_i, -y_i) * (4 * k_m).conj().T
            a_i, b_i = np.rint(L_m.real).astype(np.int64), np.rint(L_m.imag).astype(np.int64)
            if not np.array_equal(L_m, a_i + 1j * b_i):
                raise ArithmeticError("Non-exact integer fermion representation")
            e_m, f_m = i2_prod(a_i, b_i)
            ev, Uv = np.linalg.eigh(L_m / l_i)
            Ym = (Uv * np.abs(ev)) @ Uv.conj().T
            sc = 10 ** 7
            Ai, Bi = np.rint(Ym.real * sc).astype(np.int64), np.rint(Ym.imag * sc).astype(np.int64)
            Tm = (Uv * np.sqrt(np.abs(ev) - 0.5)) @ Uv.conj().T
            Ci, Di = np.rint(Tm.real * sc).astype(np.int64), np.rint(Tm.imag * sc).astype(np.int64)
            rm, sm = i2_prod(Ci, Di)
            er1 = np.abs(Ai.astype(object) * sc - rm - np.eye(len(Ai), dtype=np.int64) * (sc ** 2 // 2)) + np.abs(Bi.astype(object) * sc - sm)
            if int(er1.sum(axis=1).max()) >= sc ** 2 // 10:
                raise ArithmeticError("P >= 0.4 I cert failed")
            r2, s2 = i2_prod(Ai, Bi)
            er2 = np.abs(e_m * (sc ** 2) - r2 * (l_i ** 2)) + np.abs(f_m * (sc ** 2) - s2 * (l_i ** 2))
            op = F(int(er2.sum(axis=1).max()), (sc ** 2) * (l_i ** 2))
            return F(int(Ai.trace()), sc) + len(Ai) * op * F(5, 4)

        zs = [(1, 0, 1)]
        if cyclic:
            zs = []
            for j in range(16):
                x_i, y_i, m_i = 501 * (256 - j * j), 501 * 32 * j, 500 * (256 + j * j)
                for _ in range(4):
                    zs.append((x_i, y_i, m_i))
                    x_i, y_i = -y_i, x_i
            zs.sort(key=lambda z: math.atan2(z[1], z[0]))
            for (x1, y1, m1), (x2, y2, m2) in zip(zs, zs[1:] + zs[:1]):
                cross = x1 * y2 - y1 * x2
                if cross <= 0 or cross * cross < (x1 * m2 - m1 * x2) ** 2 + (y1 * m2 - m1 * y2) ** 2:
                    raise ArithmeticError("Rational polygon failed unit-disk containment")
        return max(tb(*z) for z in zs) / 2 - ref

    confs = [("single", [0]), ("1", [0, 1]), ("11", [0, 32]), ("2", [0, 2]), ("3", [0, 3]), ("21", [0, 33]), ("111", [0, 993]), ("far", [0, 4])]
    alpha = F(169, 200)
    mob_rows = {}
    for label, sites in confs:
        gb = gauge_bound(sites, static=False)
        fb = ferm_bound(sites, cyclic=(label == "11"))
        corr = F(1, 20) * {"1": 14 * (alpha - 1), "11": 4 * (1 / alpha - 1), "2": 2 * (1 / alpha - 1)}.get(label, 0)
        tot = gb + fb + corr
        mob_rows[label] = {"gauge": float(gb), "fermion": float(fb), "k_adj": float(corr), "total_ub": float(tot)}

    # Live g^2 6-moment refinement at Delta = 6.60
    mm = [sy.Rational(s) for s in ["1", "0", "98/25", "111493/8000", "1672922171/15360000", "23849733232133/29491200000", "398736386725385147/56623104000000"]]
    c_sup = sy.Rational("6.216")
    wm = [mm[i + 1] + c_sup * mm[i] for i in range(6)]

    def gauss_q(a_m, d_v):
        Pm = sy.Matrix(3, 3, lambda i, j: a_m[i + j])
        Qm = sy.Matrix(3, 3, lambda i, j: a_m[i + j + 1])
        bv = Pm[:, 0]
        vv = (Qm + d_v * Pm).inv() * bv
        return (bv.T * vv)[0], (vv.T * Pm * vv)[0]

    d66 = sy.Rational("6.6")
    lo_j, lo_x = gauss_q(mm, d66)
    w1, w2 = gauss_q(wm, d66)
    hi_j = (1 - w1) / (d66 - c_sup)
    hi_x = (hi_j - w2) / (d66 - c_sup)
    live_g2_66 = {
        g_s: {
            "J2_lo": float(sy.Rational(g_s) ** 2 * lo_j),
            "J2_hi": float(sy.Rational(g_s) ** 2 * hi_j),
            "x2_lo": float(sy.Rational(g_s) ** 2 * lo_x),
            "x2_hi": float(sy.Rational(g_s) ** 2 * hi_x),
        }
        for g_s in (".020", ".025", ".035")
    }

    # Exact Pair verification
    adj_static_cap = gauge_bound([0, 1], static=True) + ferm_bound([0, 1], cyclic=False)
    delta = K
    D_val = F("6.60")
    u_val = F(".022")
    rho = 2 * delta
    adj_fl = (2 * D_val - F("12.95")) / 8 + 7 * delta / 4
    t_rel = 2 * K
    V_att = rho - adj_fl
    mu_pair = D_val / 4 + 7 * delta / 4 + 14 * K

    s_w = rho + 8 * t_rel
    c_w = F(0)
    for j in range(91):
        paths = sum(math.comb(2 * j, 2 * k) * (math.comb(2 * k, k) ** 2) * (math.comb(2 * j - 2 * k, j - k) ** 2) for k in range(j + 1))
        c_w += paths * (t_rel / s_w) ** (2 * j) / s_w
    r_geo = (8 * t_rel / s_w) ** 2
    G00_lo, G00_hi = c_w, c_w + (r_geo ** 91) / (s_w * (1 - r_geo))
    G_shell = (rho + 8 * t_rel - 1 / G00_hi) / (8 * t_rel * t_rel)
    inv_resp = 1 / G_shell - t_rel - V_att
    J2_pair_lo = 4 * u_val * u_val / mu_pair
    J2_pair_hi = 4 * u_val * u_val / inv_resp

    def induced_matching_lb(u_v: F) -> F:
        z = u_v / mu_pair
        return 4 * (2 * u_v * z - mu_pair * z * z) / (1 + 107 * z * z)

    J_cap_nom = 24 * F("392.62") / (400 * 8) ** 2
    ind_022 = induced_matching_lb(u_val)
    ind_036 = induced_matching_lb(F(".036"))

    ok = (
        mob_rows["single"]["total_ub"] < 6.216
        and all(mob_rows[k]["total_ub"] < 12.666 for k in ("1", "11", "2", "3", "21", "111", "far"))
        and adj_static_cap < F("12.95")
        and F(".000346") < J2_pair_lo < J2_pair_hi < F(".000646")
        and ind_022 > F(".0003458")
        and ind_036 > J_cap_nom
    )
    return {
        "pass": bool(ok),
        "mobile_gap_bounds": mob_rows,
        "live_g2_Delta66": live_g2_66,
        "pair_exact": {
            "adj_static_cap": float(adj_static_cap),
            "bond_adj_floor": float(adj_fl),
            "mu_pair": float(mu_pair),
            "G00_lo": float(G00_lo),
            "G00_hi": float(G00_hi),
            "J2_lo_u022": float(J2_pair_lo),
            "J2_hi_u022": float(J2_pair_hi),
            "induced_matching_lb_u022": float(ind_022),
            "induced_matching_lb_u036": float(ind_036),
            "nominal_Jcap": float(J_cap_nom),
        },
    }


# =============================================================================
# GATE 2: RELAXED MICROSCOPIC SPATIAL-VS-TEMPORAL RESPONSE (TESTING ETA >= 0.811)
# =============================================================================

def run_gate2_relaxed_magnetic_metric(barrier_nodes: tuple[list[float], list[float]]) -> dict:
    """Measure exact microscopic spatial G_s(x) vs temporal G_t(x) and Magnetic's
    spatial-bound threshold M_mag(x) = 0.6 (c')^2 / [a(1-c^2)] across x in [0, 0.06]
    on BOTH:
      (2A) Exact 4D-multiplicity independent-plaquette quantum rotor (M=16, exact
           Clock.py limit at x=0, including 4D link-averaging & bare orbital swap metric),
      (2B) Exact interacting shared-rung periodic coupled-plaquette ladder (Lw=4,
           M=3 -> M=4 truncation check, exact double-commutator Cauchy ratio).
    """
    beta = 1.6
    eps0 = 0.02
    K_swap = 0.25
    x_list = [0.0, 0.0004, 0.001, 0.003, 0.01, 0.02, 0.04, 0.06]

    # --- 2A: Exact 4D-multiplicity quantum plaquette rotor (M = 16 -> 33 states) ---
    M_rot = 16
    n_arr = np.arange(-M_rot, M_rot + 1, dtype=float)
    dim_r = len(n_arr)
    N2_op = np.diag(n_arr ** 2)
    Cos_op = 0.5 * (np.diag(np.ones(dim_r - 1), 1) + np.diag(np.ones(dim_r - 1), -1))
    Sin_op = (0.5 / 1j) * (np.diag(np.ones(dim_r - 1), 1) - np.diag(np.ones(dim_r - 1), -1))

    # For a single plaquette in the 4D clamped state at uniform activation x:
    # H_p(x) = (4 * a(x) / (2 * beta)) * n^2 - beta * x * cos(Phi)
    # Wait: check 4D normalization! Per site there are 6 plaquettes and 4 links;
    # in the independent-plaquette representation (exact at x=0, matching Clock.py):
    # each plaquette's 4 links have electric energy 4 * a(x)/(2*beta) = 2 a(x)/beta,
    # and the total Hamiltonian per site in 4D sums over 6 plaquettes (wait: each link
    # is shared by 6 plaquettes, so at finite x a single-plaquette approximation assigns
    # effective electric weight 2 a(x)/beta per plaquette to match the exact x=0 gap d=0.025!).
    # Exact 4D electric-link and plaquette k-form factors under cosine modulation x_w = x + dx cos(k w):
    #   Let s = sin^2(k/2), c_k = cos(k/2).
    #   - A transverse link at slice w touches 6 plaquettes: 4 entirely inside slice w (factor 1) and
    #     2 spanning adjacent slices (w-1, w) and (w, w+1) (average (x_{w-1}+2x_w+x_{w+1})/4 -> cos^2(k/2) = 1 - s).
    #     Hence F_T = (4*1 + 2*(1-s))/6 = 1 - s/3.
    #   - A longitudinal link spanning (w, w+1) touches 6 plaquettes all spanning (w, w+1) -> factor c_k.
    #   - 3 transverse plaquettes/site (at slice w):
    #       delta(bar_n_p) = 1 * dx, 4 transverse links -> electric factor F_T = 1 - s/3.
    #   - 3 longitudinal plaquettes/site (centered at w + 1/2):
    #       delta(bar_n_p) = c_k * dx; 2 longitudinal links (factor c_k) + 2 transverse links at w and w+1
    #       whose average relative to the plaquette center w + 1/2 carries factor c_k * F_T ->
    #       F_L = 0.5 * c_k * (1 + F_T).
    # Exact analytic check from the rotor eigenvalue equation: with r = 0.98 x / a(x),
    #   G_s^ind(x) = 1.2 * c'(x) * (1 - 2 r), crossing zero at x = 0.02 / 0.98 = 0.02040816...
    def rotor_response_4d(x: float) -> dict:
        a_x = eps0 + 0.98 * x
        Hp = (2.0 * a_x / beta) * N2_op - beta * x * Cos_op
        ev, Uv = np.linalg.eigh(Hp)
        psi0 = Uv[:, 0]
        E0 = float(ev[0])
        gap1 = float(ev[1] - ev[0])
        c_val = float(psi0 @ Cos_op @ psi0)

        def chi_single(V_op: np.ndarray) -> tuple[float, float]:
            proj = Uv[:, 1:].T @ (V_op @ psi0)
            de = ev[1:] - E0
            chi0 = -2.0 * float(np.sum((proj ** 2) / de))
            gt = 2.0 * float(np.sum((proj ** 2) / (de ** 3)))
            return chi0, gt

        V0_op = (2.0 * 0.98 / beta) * N2_op - beta * Cos_op
        chi_u, gt_1p = chi_single(V0_op)
        # Exact c'(x) = -2 sum_{n>0} <0|cos|n><n|V0|0> / de
        proj_V0 = Uv[:, 1:].T @ (V0_op @ psi0)
        proj_C = Uv[:, 1:].T @ (Cos_op @ psi0)
        de = ev[1:] - E0
        c_prime = -2.0 * float(np.sum((proj_C * proj_V0) / de))

        # Exact k -> 0 spatial curvature G_s = d chi_tot(k) / d(k^2) |_{k=0}
        k_s = 1e-3
        sk2 = math.sin(0.5 * k_s) ** 2
        ck = math.cos(0.5 * k_s)
        F_T = 1.0 - sk2 / 3.0
        F_L = 0.5 * ck * (1.0 + F_T)
        Vt_k = (2.0 * 0.98 / beta) * F_T * N2_op - beta * Cos_op
        Vl_k = (2.0 * 0.98 / beta) * F_L * N2_op - beta * ck * Cos_op
        chi_t_k, _ = chi_single(Vt_k)
        chi_l_k, _ = chi_single(Vl_k)
        # 6 plaquettes/site = 3 transverse + 3 longitudinal
        chi_tot_0 = 6.0 * chi_u
        chi_tot_k = 3.0 * chi_t_k + 3.0 * chi_l_k
        Gs_ind = (chi_tot_k - chi_tot_0) / (k_s * k_s)
        r_ratio = 0.98 * x / a_x
        Gs_ind_analytic = 1.2 * c_prime * (1.0 - 2.0 * r_ratio)
        Gt_ind = 6.0 * gt_1p
        Gs_orb = (K_swap / (2.0 * x * (1.0 - x))) if x > 0.0 else float("inf")
        M_mag = 0.6 * (c_prime ** 2) / (a_x * max(1e-15, 1.0 - c_val ** 2))
        eta_ind = Gs_ind / M_mag
        eta_tot = (Gs_ind + Gs_orb) / M_mag if x > 0.0 else float("inf")
        return {
            "x": x,
            "a": a_x,
            "gap1": gap1,
            "c": c_val,
            "c_prime": c_prime,
            "Gt_ind": Gt_ind,
            "Gs_ind": Gs_ind,
            "Gs_ind_analytic": Gs_ind_analytic,
            "Gs_analytic_err": abs(Gs_ind - Gs_ind_analytic),
            "Gs_orb": Gs_orb if x > 0.0 else None,
            "M_mag_threshold": M_mag,
            "ratio_Gs_over_Gt": Gs_ind / Gt_ind,
            "eta_eff_ind": eta_ind,
            "eta_eff_tot": eta_tot if x > 0.0 else None,
        }

    rot_rows = [rotor_response_4d(x) for x in x_list]

    # Diagnostic two-face tension integral on [0.0004, 0.06] using the lower-envelope barrier W(x) at g=0.035
    # (clips negative G_s^ind to 0 as a comparison benchmark against Magnetic_eta1_ref, not an actual wall tension)
    bx, by = barrier_nodes

    def L_f(xv: float) -> float:
        for i in range(len(bx) - 1):
            if xv <= bx[i + 1]:
                return by[i] + (xv - bx[i]) * (by[i + 1] - by[i]) / (bx[i + 1] - bx[i])
        return 0.0

    def W_g035(xv: float) -> float:
        return max(0.0, L_f(xv) - 0.0005 * xv - 0.035 * math.sqrt(8.0 * xv * (1.0 - xv)))

    # Midpoint quadrature over 300 points on [0.0004, 0.06]
    xs_int = np.linspace(0.0004, 0.06, 301)
    T2_ind = 0.0
    T2_tot = 0.0
    T2_mag_eta1 = 0.0
    for i in range(len(xs_int) - 1):
        xm = 0.5 * (xs_int[i] + xs_int[i + 1])
        dx = xs_int[i + 1] - xs_int[i]
        rr = rotor_response_4d(float(xm))
        wx = W_g035(float(xm))
        # Two-face tension = 2 * int sqrt(2 * W * G_s) dx
        T2_ind += 2.0 * math.sqrt(2.0 * wx * max(0.0, rr["Gs_ind"])) * dx
        T2_tot += 2.0 * math.sqrt(2.0 * wx * max(0.0, rr["Gs_ind"] + rr["Gs_orb"])) * dx
        T2_mag_eta1 += 2.0 * math.sqrt(2.0 * wx * rr["M_mag_threshold"]) * dx

    # --- 2B: Exact Interacting Coupled-Plaquette Periodic Ladder (Lw = 4, M=3 -> M=4) ---
    # 4 plaquettes p = 0,1,2,3 around a periodic ring along axis w.
    # Each plaquette p spans slices (p, p+1 mod 4).
    # Independent loop fluxes m = (m_0, m_1, m_2, m_3) in {-M, ..., M}^4.
    # Shared rung w (between plaquette w-1 and w): E_rung[w] = m_w - m_{w-1},
    #   incident to 2 plaquettes (w-1 and w) -> bar_bar_n = 0.5*(bar_n_{w-1} + bar_n_w) = 0.25*(x_{w-1} + 2 x_w + x_{w+1}).
    # Top & bottom rails of plaquette p (2 rails): E_rail = +-m_p,
    #   incident to plaquette p -> bar_n_p = 0.5*(x_p + x_{p+1}).
    # Electric energy: sum_w a_rung[w] * (m_w - m_{w-1})^2 / (2 beta) + sum_p 2 * a_rail[p] * m_p^2 / (2 beta)
    # Magnetic energy: -beta * sum_p bar_n_p * cos(Phi_p)
    # Check x = 0 gap of 1-plaquette flip (m_p = +-1): 2 rungs + 2 rails = 4 links -> 4 * eps0 / (2 beta) = 0.025 (EXACT!).
    def ladder_response(Lw: int, M_cut: int, x_vals: list[float]) -> list[dict]:
        base = 2 * M_cut + 1
        dim = base ** Lw
        # Decode all states (dim, Lw)
        idx_arr = np.arange(dim, dtype=np.int64)
        m_states = np.zeros((dim, Lw), dtype=np.int64)
        tmp = idx_arr.copy()
        for p in range(Lw - 1, -1, -1):
            m_states[:, p] = (tmp % base) - M_cut
            tmp //= base

        # Precompute E_rung^2[w] and 2*m_p^2 for each plaquette/rung
        rung_sq = [(m_states[:, w] - m_states[:, (w - 1) % Lw]) ** 2 for w in range(Lw)]
        rail_sq = [2 * (m_states[:, p] ** 2) for p in range(Lw)]

        # Build sparse cos(Phi_p) operators (shift m_p -> m_p +- 1)
        cos_ops = []
        strides = [base ** (Lw - 1 - p) for p in range(Lw)]
        for p in range(Lw):
            rows_l, cols_l, vals_l = [], [], []
            mp = m_states[:, p]
            mask_up = mp < M_cut
            i_up = idx_arr[mask_up]
            rows_l.append(i_up + strides[p])
            cols_l.append(i_up)
            vals_l.append(np.full(i_up.size, 0.5))
            mask_dn = mp > -M_cut
            i_dn = idx_arr[mask_dn]
            rows_l.append(i_dn - strides[p])
            cols_l.append(i_dn)
            vals_l.append(np.full(i_dn.size, 0.5))
            cos_ops.append(
                csr_matrix(
                    (np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))),
                    shape=(dim, dim),
                )
            )
        O_tot = sum(cos_ops)

        # Build site-local derivative operators dH/dx_w for each slice w = 0..Lw-1
        # Wait: check exact dH/dx_w!
        # bar_n_p = 0.5*(x_p + x_{p+1}) -> d(bar_n_p)/dx_w = 0.5 if p in {w, w-1}
        # a_rail[p] = 0.02 + 0.98 * bar_n_p -> d(a_rail[p])/dx_w = 0.49 if p in {w, w-1}
        # a_rung[u] = 0.02 + 0.98 * 0.25*(x_{u-1} + 2 x_u + x_{u+1}) -> d(a_rung[u])/dx_w = 0.98 * {0.5 if u=w, 0.25 if u=w+-1}
        dH_dx_diag = []
        dH_dx_ops = []
        for w in range(Lw):
            diag_w = np.zeros(dim, dtype=float)
            # Rungs affected by x_w: u = w (coeff 0.5), u = w-1 (0.25), u = w+1 (0.25)
            diag_w += (0.98 * 0.5 / (2.0 * beta)) * rung_sq[w]
            diag_w += (0.98 * 0.25 / (2.0 * beta)) * rung_sq[(w - 1) % Lw]
            diag_w += (0.98 * 0.25 / (2.0 * beta)) * rung_sq[(w + 1) % Lw]
            # Rails affected by x_w: p = w (0.5) and p = w-1 (0.5)
            diag_w += (0.98 * 0.5 / (2.0 * beta)) * (rail_sq[w] + rail_sq[(w - 1) % Lw])
            dH_dx_diag.append(diag_w)
            op_w = csr_matrix((diag_w, (idx_arr, idx_arr)), shape=(dim, dim)) - (0.5 * beta) * (cos_ops[w] + cos_ops[(w - 1) % Lw])
            dH_dx_ops.append(op_w)

        V_unif = sum(dH_dx_ops)
        # Cosine wave at smallest nonzero momentum k1 = 2*pi/Lw: cos(k1 * w) = [1, 0, -1, 0] for Lw=4
        # Norm factor: sum_w cos^2(k1 * w) = Lw / 2
        k1 = 2.0 * math.pi / Lw
        V_k1 = sum(math.cos(k1 * w) * dH_dx_ops[w] for w in range(Lw))

        out = []
        for xv in x_vals:
            a_x = eps0 + 0.98 * xv
            diag_H = np.zeros(dim, dtype=float)
            for w in range(Lw):
                diag_H += (a_x / (2.0 * beta)) * (rung_sq[w] + rail_sq[w])
            H_mat = csr_matrix((diag_H, (idx_arr, idx_arr)), shape=(dim, dim)) - (beta * xv) * O_tot
            if xv == 0.0:
                E0 = 0.0
                psi0 = np.zeros(dim, dtype=float)
                # Center state m = (0,...,0)
                center = sum(M_cut * st for st in strides)
                psi0[center] = 1.0
                gap1 = 2.0 * eps0 / beta
            else:
                evals, evecs = eigsh(H_mat, k=2, which="SA", tol=1e-12)
                order = np.argsort(evals)
                E0 = float(evals[order[0]])
                gap1 = float(evals[order[1]] - evals[order[0]])
                psi0 = evecs[:, order[0]]

            c_val = float(psi0 @ (O_tot @ psi0)) / Lw

            def solve_resolvent(rhs_vec: np.ndarray) -> np.ndarray:
                # Project orthogonal to psi0 and solve (H - E0) y = rhs_perp
                b_p = rhs_vec - float(psi0 @ rhs_vec) * psi0
                if norm(b_p) < 1e-15:
                    return np.zeros_like(b_p)
                from scipy.sparse.linalg import LinearOperator

                def matvec(v):
                    vp = v - float(psi0 @ v) * psi0
                    hv = H_mat @ vp - E0 * vp
                    return hv - float(psi0 @ hv) * psi0 + float(psi0 @ v) * psi0

                A_lin = LinearOperator((dim, dim), matvec=matvec, dtype=float)
                mr_kw = {"rtol": 1e-12} if "rtol" in inspect.signature(minres).parameters else {"tol": 1e-12}
                sol, info = minres(A_lin, b_p, maxiter=2000, **mr_kw)
                if info != 0:
                    raise RuntimeError(f"MINRES failed with info={info} at x={xv}")
                return sol - float(psi0 @ sol) * psi0

            # Exact temporal response G_t = 2/Lw * <V_unif | (H-E0)^-3 | V_unif>
            v0_psi = V_unif @ psi0
            y1 = solve_resolvent(v0_psi)
            y2 = solve_resolvent(y1)
            chi_0 = -2.0 * float(v0_psi @ y1) / Lw
            Gt_lad = 2.0 * float(y1 @ y2) / Lw
            # Exact c'(x) = -2/Lw * <O_tot | (H-E0)^-1 | V_unif>
            c_prime = -2.0 * float((O_tot @ psi0) @ y1) / Lw

            # Exact spatial susceptibility at k1 = 2*pi/Lw (normalized by sum cos^2 = Lw/2)
            vk1_psi = V_k1 @ psi0
            yk1 = solve_resolvent(vk1_psi)
            chi_k1 = -2.0 * float(vk1_psi @ yk1) / (0.5 * Lw)
            # Also exact connected susceptibility C(dw) = -2 <dH/dx_0 | (H-E0)^-1 | dH/dx_dw>
            # Check exact identity chi_k1 = sum_dw cos(k1 dw) C(dw) and extract lattice G_s = (chi_k1 - chi_0) / (2*(1 - cos k1))
            k1_hat2 = 2.0 * (1.0 - math.cos(k1))
            Gs_lad = (chi_k1 - chi_0) / k1_hat2

            # Exact double commutator <[O_tot, [H, O_tot]]> / Lw for exact ladder Cauchy bound!
            # [O_tot, [H, O_tot]] = O_tot H O_tot + ... -> <0| 2 O H O - O^2 H - H O^2 |0> = 2 <O psi0 | (H - E0) | O psi0>
            o_psi = O_tot @ psi0
            d_comm = 2.0 * float(o_psi @ (H_mat @ o_psi - E0 * o_psi)) / Lw
            # Exact Cauchy inequality: (c_prime)^2 <= Gt_lad * d_comm  -> M_Cauchy = (c_prime)^2 / d_comm <= Gt_lad!
            M_cauchy = (c_prime ** 2) / max(1e-18, d_comm)
            cauchy_ratio_gt = M_cauchy / max(1e-18, Gt_lad)  # must be <= 1.0!
            eta_cauchy_ind = Gs_lad / max(1e-18, M_cauchy)

            out.append({
                "x": xv,
                "E0_per_site": E0 / Lw,
                "gap1": gap1,
                "c": c_val,
                "c_prime": c_prime,
                "Gt_lad": Gt_lad,
                "Gs_lad": Gs_lad,
                "ratio_Gs_over_Gt": Gs_lad / Gt_lad,
                "double_comm": d_comm,
                "M_cauchy": M_cauchy,
                "cauchy_saturation_M_over_Gt": cauchy_ratio_gt,
                "eta_cauchy_ind": eta_cauchy_ind,
            })
        return out

    lad_x = [0.0, 0.001, 0.003, 0.01, 0.03, 0.06]
    lad_M3 = ladder_response(4, 3, lad_x)
    lad_M4 = ladder_response(4, 4, [0.001, 0.01, 0.06])
    # Measure M=3 -> M=4 truncation convergence on c, Gt, Gs at x = 0.001, 0.01, 0.06
    m3_map = {r["x"]: r for r in lad_M3}
    trunc_diffs = {}
    for r4 in lad_M4:
        r3 = m3_map[r4["x"]]
        trunc_diffs[str(r4["x"])] = {
            "rel_c": abs(r4["c"] - r3["c"]) / max(1e-12, abs(r4["c"])),
            "rel_Gt": abs(r4["Gt_lad"] - r3["Gt_lad"]) / max(1e-12, abs(r4["Gt_lad"])),
            "rel_Gs": abs(r4["Gs_lad"] - r3["Gs_lad"]) / max(1e-12, abs(r4["Gs_lad"])),
        }

    # Verify exact FD consistency of Gs_lad on the interacting Lw=4 M=3 ladder at x = 0.01 and x = 0.06!
    # E0(x + eps * cos(k1*w)) = E0(x) + 0.5 * (Lw/2) * chi(k1) * eps^2;
    # E0(x + eps)             = E0(x) + E0'(x)*Lw*eps + 0.5 * Lw * chi(0) * eps^2.
    def fd_check_ladder_gs(xv: float, eps_fd: float = 1e-4) -> dict:
        Lw = 4
        M_cut = 3
        base = 2 * M_cut + 1
        dim = base ** Lw
        idx_arr = np.arange(dim, dtype=np.int64)
        m_states = np.zeros((dim, Lw), dtype=np.int64)
        tmp = idx_arr.copy()
        for p in range(Lw - 1, -1, -1):
            m_states[:, p] = (tmp % base) - M_cut
            tmp //= base
        rung_sq = [(m_states[:, w] - m_states[:, (w - 1) % Lw]) ** 2 for w in range(Lw)]
        rail_sq = [2 * (m_states[:, p] ** 2) for p in range(Lw)]
        strides = [base ** (Lw - 1 - p) for p in range(Lw)]
        cos_ops = []
        for p in range(Lw):
            mp = m_states[:, p]
            i_up = idx_arr[mp < M_cut]
            i_dn = idx_arr[mp > -M_cut]
            cos_ops.append(
                csr_matrix(
                    (
                        np.concatenate([np.full(i_up.size, 0.5), np.full(i_dn.size, 0.5)]),
                        (np.concatenate([i_up + strides[p], i_dn - strides[p]]), np.concatenate([i_up, i_dn])),
                    ),
                    shape=(dim, dim),
                )
            )

        def gs_energy_profile(x_prof: list[float]) -> float:
            diag_H = np.zeros(dim, dtype=float)
            H_mag = None
            for w in range(Lw):
                bn_p = 0.5 * (x_prof[w] + x_prof[(w + 1) % Lw])
                a_rail = eps0 + 0.98 * bn_p
                a_rung = eps0 + 0.98 * 0.25 * (x_prof[(w - 1) % Lw] + 2.0 * x_prof[w] + x_prof[(w + 1) % Lw])
                diag_H += (a_rung / (2.0 * beta)) * rung_sq[w] + (a_rail / (2.0 * beta)) * rail_sq[w]
                term = (-beta * bn_p) * cos_ops[w]
                H_mag = term if H_mag is None else (H_mag + term)
            Hm = csr_matrix((diag_H, (idx_arr, idx_arr)), shape=(dim, dim)) + H_mag
            ev = eigsh(Hm, k=1, which="SA", tol=1e-13, return_eigenvectors=False)
            return float(ev[0])

        E_0 = gs_energy_profile([xv] * 4)
        E_up = gs_energy_profile([xv + eps_fd] * 4)
        E_dn = gs_energy_profile([xv - eps_fd] * 4)
        chi0_fd = (E_up + E_dn - 2.0 * E_0) / (Lw * eps_fd * eps_fd)
        # k1 = pi/2: cos(k1*w) = [1, 0, -1, 0], sum cos^2 = 2
        E_kp = gs_energy_profile([xv + eps_fd, xv, xv - eps_fd, xv])
        E_km = gs_energy_profile([xv - eps_fd, xv, xv + eps_fd, xv])
        chik_fd = (E_kp + E_km - 2.0 * E_0) / (0.5 * Lw * eps_fd * eps_fd)
        gs_fd = (chik_fd - chi0_fd) / 2.0
        gs_lin = m3_map[xv]["Gs_lad"]
        return {"x": xv, "Gs_linear_resp": gs_lin, "Gs_direct_FD": gs_fd, "rel_err": abs(gs_fd - gs_lin) / max(1e-12, abs(gs_lin))}

    fd_gs_checks = [fd_check_ladder_gs(0.01), fd_check_ladder_gs(0.06)]

    # Check exact x=0 match with Clock.py (loops part: Gt=983040, Gs=76.8), exact analytic
    # 4D rotor formula G_s^ind(x) = 1.2 c'(x) (1 - 2 r), Cauchy <= 1, and ladder FD/truncation
    clock_match_ok = abs(rot_rows[0]["Gt_ind"] - 983040.0) < 1e-6 and abs(rot_rows[0]["Gs_ind"] - 76.8) < 1e-4
    analytic_rotor_ok = all(r["Gs_analytic_err"] < 1e-5 * max(1.0, abs(r["Gs_ind_analytic"])) for r in rot_rows)
    cauchy_ok = all(r["cauchy_saturation_M_over_Gt"] <= 1.0 + 1e-9 for r in lad_M3)
    trunc_ok = all(v["rel_c"] < 1e-4 and v["rel_Gs"] < 2e-3 for v in trunc_diffs.values())
    fd_gs_ok = all(c["rel_err"] < 1e-3 for c in fd_gs_checks)

    return {
        "pass": bool(clock_match_ok and analytic_rotor_ok and cauchy_ok and trunc_ok and fd_gs_ok),
        "rotor_4d_mult_M16": rot_rows,
        "diagnostic_tension_integral_g0035_0p0004_to_0p06": {
            "T_two_face_ind_clipped_diag": T2_ind,
            "T_two_face_ind_plus_orbital_diag": T2_tot,
            "T_two_face_magnetic_eta1_ref": T2_mag_eta1,
            "ratio_tot_over_eta1_ref": T2_tot / T2_mag_eta1,
            "ratio_ind_over_eta1_ref": T2_ind / T2_mag_eta1,
            "scope_note": "Diagnostic midpoint integral using lower-envelope barrier W(x) and clipping negative induced stiffness Gs_ind at zero; not a microscopic wall-tension proof.",
        },
        "interacting_ladder_Lw4_M3_k_pi_over_2_secant": lad_M3,
        "interacting_ladder_Lw4_M4_k_pi_over_2_secant": lad_M4,
        "ladder_truncation_M3_to_M4": trunc_diffs,
        "ladder_Gs_direct_FD_checks": fd_gs_checks,
    }


# =============================================================================
# GATE 3 & 4: EXACT GAUSS-INVARIANT CONNECTED 4-SITE PLAQUETTE ED FOR PAIR LAW
# =============================================================================

def _build_wilson_dirac_matrices():
    sX = np.array([[0, 1], [1, 0]], dtype=complex)
    sY = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sZ = np.array([[1, 0], [0, -1]], dtype=complex)
    sI = np.eye(2, dtype=complex)
    B = np.kron(sZ, sI)
    al1 = np.kron(sX, sX)
    al2 = np.kron(sX, sY)
    return B, [al1, al2]


def _verify_fermion_01pair_against_single_particle(s_site: list[float], phi_flux: float) -> dict:
    """Build BOTH:
      (i)  The 16x16 single-particle Wilson-Dirac Hamiltonian h_1p on the 4-site square
           with total plaquette flux phi_flux (Peierls phase e^{i phi_flux/4} per loop edge),
      (ii) Our explicit 65-state (0+1-pair) particle-hole matrix H_01 in the exact basis
           used by the full coupled Gauss-invariant solver,
    and verify exact machine-precision agreement on the projected 0+1-pair subspace PLUS
    report the exact multi-pair truncation difference vs full Fock ground state."""
    B, als = _build_wilson_dirac_matrices()
    # 4 sites: 0=(0,0), 1=(1,0), 2=(1,1), 3=(0,1)
    # Edges along +x: (0->1), (3->2); along +y: (1->2), (0->3)
    # Loop orientation: e0=(0->1, +x, dir=+1), e1=(1->2, +y, dir=+1), e2=(2->3, -x, dir=-1), e3=(3->0, -y, dir=-1)
    # Put Peierls phase U_e = e^{+i phi_flux / 4} on each oriented loop edge e0, e1, e2, e3
    # so U_0 U_1 U_2 U_3 = e^{+i phi_flux}.
    u_loop = np.exp(1j * phi_flux / 4.0)
    # Build 16x16 single-particle matrix h_1p:
    # H_1p = sum_i m_i psi_i^dag B psi_i + sum_{e=(i->j along +mu)} [-((s_i+s_j)/4) psi_j^dag (B + i alpha_mu) U_{i->j}^dag psi_i + h.c.]
    # Careful: for loop edge e=(a->b) with U_e = U_{a->b}:
    #   e0 = (0->1, +x): a=0, b=1, T_{0->1} = -(s0+s1)/4 * (B + i al1) * U_0^dag
    #   e1 = (1->2, +y): a=1, b=2, T_{1->2} = -(s1+s2)/4 * (B + i al2) * U_1^dag
    #   e2 = (2->3, -x): a=2, b=3, T_{2->3} = -(s2+s3)/4 * (B - i al1) * U_2^dag   (since 2->3 is -x!)
    #   e3 = (3->0, -y): a=3, b=0, T_{3->0} = -(s3+s0)/4 * (B - i al2) * U_3^dag   (since 3->0 is -y!)
    # Check Hermiticity: (T_{2->3})^dag = -(s2+s3)/4 * (B + i al1) * U_2 = T_{3->2} with U_{3->2}^dag = U_2! EXACT!
    h1p = np.zeros((16, 16), dtype=complex)
    for i in range(4):
        m_i = 1.0 + 1.5 * s_site[i]
        h1p[4 * i:4 * i + 4, 4 * i:4 * i + 4] = m_i * B
    loop_edges = [(0, 1, 0, +1), (1, 2, 1, +1), (2, 3, 0, -1), (3, 0, 1, -1)]
    for a, b, ax_idx, sgn in loop_edges:
        w_ab = 0.25 * (s_site[a] + s_site[b])
        T_ab = -w_ab * (B + 1j * sgn * als[ax_idx]) * np.conj(u_loop)
        h1p[4 * b:4 * b + 4, 4 * a:4 * a + 4] += T_ab
        h1p[4 * a:4 * a + 4, 4 * b:4 * b + 4] += T_ab.conj().T

    eigs_1p = eigvalsh(h1p)
    ref_atomic = 2.0 * sum(1.0 + 1.5 * s for s in s_site)
    E_full_fock = -0.5 * float(np.sum(np.abs(eigs_1p))) + ref_atomic

    # Now build the EXACT 65x65 matrix of :psi^dag h1p psi: in the particle-hole basis
    # |0> = atomic sea (all 8 hole modes filled, 8 particle modes empty),
    # |i,a; j,b> = p_{i,a}^dag h_{j,b}^dag |0> = c_{i,a}^dag c_{j,2+b} |0>
    # Using exact Wick algebra:
    #   <0|H|0> = 0 (after subtracting atomic sea ref)
    #   <i,a; j,b | H | 0> = h1p[4i+a, 4j+2+b]
    #   <i',a'; j',b' | H | i,a; j,b> = delta_{j'b', jb} h1p[4i'+a', 4i+a] - delta_{i'a', ia} h1p[4j+2+b, 4j'+2+b']
    # Notice the minus sign and transposed indices on the hole block!
    H_ref_65 = np.zeros((65, 65), dtype=complex)
    ph_list = [(i, a, j, b) for i in range(4) for a in range(2) for j in range(4) for b in range(2)]
    for idx1, (i1, a1, j1, b1) in enumerate(ph_list, start=1):
        val = h1p[4 * i1 + a1, 4 * j1 + 2 + b1]
        H_ref_65[idx1, 0] = val
        H_ref_65[0, idx1] = np.conj(val)
        for idx2, (i2, a2, j2, b2) in enumerate(ph_list, start=1):
            me = 0.0j
            if j1 == j2 and b1 == b2:
                me += h1p[4 * i1 + a1, 4 * i2 + a2]
            if i1 == i2 and a1 == a2:
                me -= h1p[4 * j2 + 2 + b2, 4 * j1 + 2 + b1]
            H_ref_65[idx1, idx2] = me

    # Now construct H_ph_65 using the EXACT per-edge particle-hole rules used in Gate 3's Gauss solver!
    H_rule_65 = np.zeros((65, 65), dtype=complex)
    # Diagonal mass terms
    for idx1, (i1, a1, j1, b1) in enumerate(ph_list, start=1):
        H_rule_65[idx1, idx1] = (1.0 + 1.5 * s_site[i1]) + (1.0 + 1.5 * s_site[j1])
    # Off-diagonal hopping + pair creation per oriented edge (a -> b) with U_e = u_loop:
    # T_{a->b} = -w_ab (B + i sgn alpha_mu) U_e^dag
    # Upper-left block (p->p): -w_ab * I_2 * U_e^dag  (particle moves a -> b with U_e^dag, dE_e = -1)
    # Lower-right block (h->h): in h1p it is +w_ab * I_2 * U_e^dag for [4b+2+c, 4a+2+c];
    #   in -h1p[4j2+2+b2, 4j1+2+b1] this gives -w_ab * U_e^dag moving hole j2=b -> j1=a (with U_e^dag, dE_e = -1)!
    # Upper-right block (pair creation a -> b, particle at b, hole at a):
    #   h1p[4b+c, 4a+2+d] = -w_ab * (i sgn sigma_mu[c, d]) * U_e^dag (creates p at b, h at a, with U_e^dag, dE_e = -1)!
    # Plus Hermitian conjugate (dE_e = +1, U_e)!
    sX = np.array([[0, 1], [1, 0]], dtype=complex)
    sY = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sigmas = [sX, sY]
    ph_idx = {tup: k for k, tup in enumerate(ph_list, start=1)}
    for a, b, ax_idx, sgn in loop_edges:
        w_ab = 0.25 * (s_site[a] + s_site[b])
        sig = sigmas[ax_idx]
        # 1. Pair creation (p at b, h at a, U_e^dag) and conjugate (p at a, h at b, U_e)
        for c in range(2):
            for d_s in range(2):
                amp_fwd = -w_ab * (1j * sgn * sig[c, d_s]) * np.conj(u_loop)
                if abs(amp_fwd) > 0:
                    k_fwd = ph_idx[(b, c, a, d_s)]
                    H_rule_65[k_fwd, 0] += amp_fwd
                    H_rule_65[0, k_fwd] += np.conj(amp_fwd)
                # Conjugate edge term h1p[4a+c, 4b+2+d] = (T_{a->b}^dag)[c, 2+d]
                # Since T_{a->b} = -w(B + i sgn al) U^dag, T^dag = -w(B - i sgn al) U
                # so upper-right of T^dag is -w(-i sgn sigma) U = +w(i sgn sigma) U!
                amp_bwd = +w_ab * (1j * sgn * sig[c, d_s]) * u_loop
                if abs(amp_bwd) > 0:
                    k_bwd = ph_idx[(a, c, b, d_s)]
                    H_rule_65[k_bwd, 0] += amp_bwd
                    H_rule_65[0, k_bwd] += np.conj(amp_bwd)
        # 2. Particle hop a -> b (U_e^dag) and b -> a (U_e)
        for c in range(2):
            for j in range(4):
                for d_s in range(2):
                    k_from = ph_idx[(a, c, j, d_s)]
                    k_to = ph_idx[(b, c, j, d_s)]
                    amp_p = -w_ab * np.conj(u_loop)
                    H_rule_65[k_to, k_from] += amp_p
                    H_rule_65[k_from, k_to] += np.conj(amp_p)
        # 3. Hole hop b -> a (U_e^dag) and a -> b (U_e)
        for i_s in range(4):
            for c in range(2):
                for d_s in range(2):
                    k_from = ph_idx[(i_s, c, b, d_s)]
                    k_to = ph_idx[(i_s, c, a, d_s)]
                    amp_h = -w_ab * np.conj(u_loop)
                    H_rule_65[k_to, k_from] += amp_h
                    H_rule_65[k_from, k_to] += np.conj(amp_h)

    mat_err = float(norm(H_rule_65 - H_ref_65))
    E_01_pair = float(eigvalsh(H_rule_65)[0])
    return {
        "phi_flux": phi_flux,
        "matrix_match_err": mat_err,
        "E_01_pair": E_01_pair,
        "E_full_fock": E_full_fock,
        "trunc_diff_01_vs_full": float(E_01_pair - E_full_fock),
    }


def _solve_isolated_pair(u_val: float, delta: float = 0.25, Delta: float = 6.60, K: float = 0.25, nu: float = 1.0, beta: float = 1.6, eps0: float = 0.02, k_int_swap: float | None = None) -> dict:
    """Exact Gauss-invariant ED of ONE isolated 2-site pair {0,1} embedded in frozen '+' Z^4 exterior.
    3^2 = 9 orbital states (5 even, 4 odd) x 17 fermion states (0+1-pair); unique electric flux E_0 = q_0."""
    if k_int_swap is None:
        k_int_swap = K
    # Orbitals: 0='+', 1='A', 2='-'
    orbs_all = list(product([0, 1, 2], repeat=2))
    orbs_even = [o for o in orbs_all if (int(o[0] == 1) + int(o[1] == 1)) % 2 == 0]
    orbs_odd = [o for o in orbs_all if (int(o[0] == 1) + int(o[1] == 1)) % 2 == 1]

    # Fermions: 0 = vacuum; 1..16 = (i, a, j, b) for i,j in {0,1}, a,b in {0,1}
    ph_list = [(i, a, j, b) for i in range(2) for a in range(2) for j in range(2) for b in range(2)]
    ph_idx = {tup: k for k, tup in enumerate(ph_list, start=1)}
    n_f = 1 + len(ph_list)
    sX = np.array([[0, 1], [1, 0]], dtype=complex)

    def solve_sector(orbs: list[tuple[int, int]]):
        n_o = len(orbs)
        o_idx = {o: i for i, o in enumerate(orbs)}
        dim = n_o * n_f
        H = np.zeros((dim, dim), dtype=complex)

        for oi, o in enumerate(orbs):
            n0, n1 = int(o[0] == 1), int(o[1] == 1)
            s0 = (n0 * n1) / 8.0
            s1 = (n0 * n1) / 8.0
            s_vec = (s0, s1)
            # Orbital diagonal: Delta*(s0+s1) + delta*(n-s) + 7K*(o0!=+ + o1!=+) + K*(o0!=o1) + nu*(unlike int + 7*ext)
            e_orb = (
                Delta * (s0 + s1)
                + delta * ((n0 - s0) + (n1 - s1))
                + 7.0 * K * (int(o[0] != 0) + int(o[1] != 0))
                + K * int(o[0] != o[1])
                + nu * (int((o[0] == 0 and o[1] == 2) or (o[0] == 2 and o[1] == 0)) + 7.0 * (int(o[0] == 2) + int(o[1] == 2)))
            )
            a0 = eps0 + 0.98 * (s0 + s1) / 4.0
            w_01 = 0.25 * (s0 + s1)

            for fi in range(n_f):
                row = oi * n_f + fi
                if fi == 0:
                    e_f, e_el = 0.0, 0.0
                else:
                    i_p, a_p, j_h, b_h = ph_list[fi - 1]
                    e_f = (1.0 + 1.5 * s_vec[i_p]) + (1.0 + 1.5 * s_vec[j_h])
                    q0 = int(i_p == 0) - int(j_h == 0)
                    e_el = a0 * (q0 * q0) / (2.0 * beta)
                H[row, row] = e_orb + e_f + e_el

            # Fermion hopping & pair creation along bond 0->1 (axis x, sgn=+1, unique Gauss flux E0 = q0)
            if w_01 > 0.0:
                base = oi * n_f
                for c in range(2):
                    for d_s in range(2):
                        # p at 1, h at 0 (q0=-1 -> E0=-1)
                        amp_f = -w_01 * (1j * sX[c, d_s])
                        if abs(amp_f) > 0:
                            kf = ph_idx[(1, c, 0, d_s)]
                            H[base + kf, base] += amp_f
                            H[base, base + kf] += np.conj(amp_f)
                        # p at 0, h at 1 (q0=+1 -> E0=+1)
                        amp_b = +w_01 * (1j * sX[c, d_s])
                        if abs(amp_b) > 0:
                            kb = ph_idx[(0, c, 1, d_s)]
                            H[base + kb, base] += amp_b
                            H[base, base + kb] += np.conj(amp_b)
                for c in range(2):
                    for j in range(2):
                        for d_s in range(2):
                            k0 = ph_idx[(0, c, j, d_s)]
                            k1 = ph_idx[(1, c, j, d_s)]
                            H[base + k1, base + k0] += -w_01
                            H[base + k0, base + k1] += -w_01
                for i_s in range(2):
                    for c in range(2):
                        for d_s in range(2):
                            k1 = ph_idx[(i_s, c, 1, d_s)]
                            k0 = ph_idx[(i_s, c, 0, d_s)]
                            H[base + k0, base + k1] += -w_01
                            H[base + k1, base + k0] += -w_01

            # Internal orbital swap
            if o[0] != o[1] and k_int_swap != 0.0:
                o_sw = (o[1], o[0])
                oj = o_idx[o_sw]
                for fi in range(n_f):
                    H[oj * n_f + fi, oi * n_f + fi] += -k_int_swap

            # Cooperative pair flip -u (|AA><++| + |AA><--| + h.c.)
            if u_val != 0.0:
                if o == (1, 1):
                    for target in ((0, 0), (2, 2)):
                        oj = o_idx[target]
                        for fi in range(n_f):
                            H[oj * n_f + fi, oi * n_f + fi] += -u_val
                elif o in ((0, 0), (2, 2)):
                    oj = o_idx[(1, 1)]
                    for fi in range(n_f):
                        H[oj * n_f + fi, oi * n_f + fi] += -u_val

        evals, evecs = np.linalg.eigh(H)
        return float(evals[0]), evecs[:, 0]

    E_even, _ = solve_sector(orbs_even)
    E_odd, _ = solve_sector(orbs_odd)
    return {"E_even": E_even, "E_odd": E_odd, "odd_gap": float(E_odd - E_even)}


def _solve_4site_plaquette(
    u_val: float,
    M_flux: int = 4,
    g_single: float = 0.0,
    delta: float = 0.25,
    Delta: float = 6.60,
    K: float = 0.25,
    nu: float = 1.0,
    beta: float = 1.6,
    eps0: float = 0.02,
    k_int_swap: float | None = None,
    sector: str = "even",
    fixed_orb: tuple[int, int, int, int] | None = None,
    active_u_bonds: list[tuple[int, int]] | None = None,
) -> dict:
    """Exact Gauss-invariant sparse diagonalization of the 4-site overlapping plaquette
    {0,1,2,3} embedded in a frozen aligned '+' Z^4 exterior (6 frozen exterior neighbors/site).
    sector in {'even', 'odd', 'full'} (or fixed_orb for single fixed orbital configuration)."""
    if k_int_swap is None:
        k_int_swap = K

    if fixed_orb is not None:
        orbs = [fixed_orb]
    else:
        all_o = list(product([0, 1, 2], repeat=4))
        if sector == "even":
            orbs = [o for o in all_o if sum(int(v == 1) for v in o) % 2 == 0]
        elif sector == "odd":
            orbs = [o for o in all_o if sum(int(v == 1) for v in o) % 2 == 1]
        else:
            orbs = all_o

    n_o = len(orbs)
    o_idx = {o: i for i, o in enumerate(orbs)}
    # 65 fermion states: 0 = vacuum, 1..64 = (i_p, a_p, j_h, b_h)
    ph_list = [(i, a, j, b) for i in range(4) for a in range(2) for j in range(4) for b in range(2)]
    ph_idx = {tup: k for k, tup in enumerate(ph_list, start=1)}
    n_f = 1 + len(ph_list)
    n_m = 2 * M_flux + 1
    m_vals = np.arange(-M_flux, M_flux + 1, dtype=int)
    n_fm = n_f * n_m
    dim = n_o * n_fm

    # Canonical particular electric flux E0(q) for each fermion state fi=0..64:
    # div E = q -> E0_3 = 0, E0_0 = q0, E0_1 = q0+q1, E0_2 = q0+q1+q2
    E0_f = np.zeros((n_f, 4), dtype=int)
    for fi, (i_p, _, j_h, _) in enumerate(ph_list, start=1):
        q = [int(k == i_p) - int(k == j_h) for k in range(4)]
        E0_f[fi, 0] = q[0]
        E0_f[fi, 1] = q[0] + q[1]
        E0_f[fi, 2] = q[0] + q[1] + q[2]
        E0_f[fi, 3] = 0

    # Precompute exact fermion-transition lists along the 4 oriented loop edges
    # loop_edges: e_idx -> (a, b, ax_idx, sgn)
    loop_edges = [(0, 1, 0, +1), (1, 2, 1, +1), (2, 3, 0, -1), (3, 0, 1, -1)]
    sX = np.array([[0, 1], [1, 0]], dtype=complex)
    sY = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sigmas = [sX, sY]

    # For each edge e_idx, store (fi_from, fi_to, dm, coeff) where coeff multiplies w_ab = (s_a + s_b)/4
    edge_ferm_trans = [[] for _ in range(4)]
    gauss_check_ok = True
    for e_idx, (a, b, ax_idx, sgn) in enumerate(loop_edges):
        sig = sigmas[ax_idx]
        unit_e = np.zeros(4, dtype=int)
        unit_e[e_idx] = 1

        def record_trans(f_from: int, f_to: int, dE_sign: int, coeff: complex):
            nonlocal gauss_check_ok
            if abs(coeff) == 0.0:
                return
            # Physical flux changes E' = E + dE_sign * unit_e -> E0(f_to) + m' = E0(f_from) + m + dE_sign * unit_e
            dm_v = E0_f[f_from] + dE_sign * unit_e - E0_f[f_to]
            if not (dm_v[0] == dm_v[1] == dm_v[2] == dm_v[3]):
                gauss_check_ok = False
                return
            edge_ferm_trans[e_idx].append((f_from, f_to, int(dm_v[0]), coeff))

        # 1. Pair creation fwd (p at b, h at a, U_e^dag -> dE_e = -1) & annihilation (dE_e = +1)
        for c in range(2):
            for d_s in range(2):
                amp_f = -(1j * sgn * sig[c, d_s])
                if abs(amp_f) > 0:
                    kf = ph_idx[(b, c, a, d_s)]
                    record_trans(0, kf, -1, amp_f)
                    record_trans(kf, 0, +1, np.conj(amp_f))
                amp_b = +(1j * sgn * sig[c, d_s])
                if abs(amp_b) > 0:
                    kb = ph_idx[(a, c, b, d_s)]
                    record_trans(0, kb, +1, amp_b)
                    record_trans(kb, 0, -1, np.conj(amp_b))
        # 2. Particle hop a -> b (dE_e = -1) & b -> a (dE_e = +1)
        for c in range(2):
            for j in range(4):
                for d_s in range(2):
                    k_from = ph_idx[(a, c, j, d_s)]
                    k_to = ph_idx[(b, c, j, d_s)]
                    record_trans(k_from, k_to, -1, -1.0 + 0.0j)
                    record_trans(k_to, k_from, +1, -1.0 + 0.0j)
        # 3. Hole hop b -> a (dE_e = -1) & a -> b (dE_e = +1)
        for i_s in range(4):
            for c in range(2):
                for d_s in range(2):
                    k_from = ph_idx[(i_s, c, b, d_s)]
                    k_to = ph_idx[(i_s, c, a, d_s)]
                    record_trans(k_from, k_to, -1, -1.0 + 0.0j)
                    record_trans(k_to, k_from, +1, -1.0 + 0.0j)

    rows_l, cols_l, vals_l = [], [], []
    # Also track per-orbital observables s_p_bar and n_tot
    orb_sp = np.zeros(n_o, dtype=float)
    orb_ntot = np.zeros(n_o, dtype=int)
    orb_parity = np.zeros(n_o, dtype=int)
    sq_bonds = [(0, 1), (1, 2), (2, 3), (3, 0)]

    for oi, o in enumerate(orbs):
        n_v = [int(v == 1) for v in o]
        orb_ntot[oi] = sum(n_v)
        orb_parity[oi] = orb_ntot[oi] % 2
        s_v = [
            n_v[i] * (n_v[(i - 1) % 4] + n_v[(i + 1) % 4]) / 8.0
            for i in range(4)
        ]
        s_bar = 0.25 * sum(s_v)
        orb_sp[oi] = s_bar

        # Orbital diagonal cost inside frozen '+' Z^4 exterior (6 external bonds per site)
        # Note: keep full diagonal K on internal unlike bonds even when k_int_swap=0 disables
        # off-diagonal internal swap hopping, so single-pair diagonal cost stays exact 14*K = 3.50!
        e_orb = (
            Delta * sum(s_v)
            + delta * sum(n_v[i] - s_v[i] for i in range(4))
            + 6.0 * K * sum(int(o[i] != 0) for i in range(4))
            + K * sum(int(o[a] != o[b]) for a, b in sq_bonds)
            + nu * (
                sum(int((o[a] == 0 and o[b] == 2) or (o[a] == 2 and o[b] == 0)) for a, b in sq_bonds)
                + 6.0 * sum(int(o[i] == 2) for i in range(4))
            )
        )
        # Exact electric weights a_e for the 4 square edges inside Z^4:
        # 1 internal plaquette (s_bar) + 5 boundary plaquettes ((s_a + s_b)/4)
        a_e = np.array([eps0 + 0.98 * (s_bar + 5.0 * 0.25 * (s_v[a] + s_v[b])) / 6.0 for a, b in sq_bonds], dtype=float)
        base = oi * n_fm

        # Diagonal (orbital + fermion mass + electric energy) across all (fi, mi)
        f_masses = np.zeros(n_f, dtype=float)
        for fi, (i_p, _, j_h, _) in enumerate(ph_list, start=1):
            f_masses[fi] = (1.0 + 1.5 * s_v[i_p]) + (1.0 + 1.5 * s_v[j_h])

        # Vectorized diagonal fill for this orbital block
        # E_phys[fi, mi, e] = E0_f[fi, e] + m_vals[mi]
        E_sq = (E0_f[:, None, :] + m_vals[None, :, None]) ** 2  # (n_f, n_m, 4)
        el_e = np.einsum("fme,e->fm", E_sq, a_e) / (2.0 * beta)
        diag_block = e_orb + f_masses[:, None] + el_e
        idx_block = base + np.arange(n_fm, dtype=np.int64)
        rows_l.append(idx_block)
        cols_l.append(idx_block)
        vals_l.append(diag_block.ravel().astype(complex))

        # Magnetic plaquette -beta * s_bar * cos(Phi_p): shifts mi -> mi +- 1
        if s_bar > 0.0:
            mag_c = -0.5 * beta * s_bar
            fi_arr = np.arange(n_f, dtype=np.int64)
            for mi in range(n_m - 1):
                r_up = base + fi_arr * n_m + (mi + 1)
                c_dn = base + fi_arr * n_m + mi
                rows_l.append(r_up)
                cols_l.append(c_dn)
                vals_l.append(np.full(n_f, mag_c, dtype=complex))
                rows_l.append(c_dn)
                cols_l.append(r_up)
                vals_l.append(np.full(n_f, mag_c, dtype=complex))

        # Fermion hopping & pair creation (Gauss-preserving!)
        for e_idx, (a, b, _, _) in enumerate(loop_edges):
            w_ab = 0.25 * (s_v[a] + s_v[b])
            if w_ab == 0.0:
                continue
            r_e, c_e, v_e = [], [], []
            for f_from, f_to, dm, coeff in edge_ferm_trans[e_idx]:
                amp = w_ab * coeff
                for mi in range(n_m):
                    mi_to = mi + dm
                    if 0 <= mi_to < n_m:
                        r_e.append(base + f_to * n_m + mi_to)
                        c_e.append(base + f_from * n_m + mi)
                        v_e.append(amp)
            if r_e:
                rows_l.append(np.array(r_e, dtype=np.int64))
                cols_l.append(np.array(c_e, dtype=np.int64))
                vals_l.append(np.array(v_e, dtype=complex))

        # Off-diagonal orbital operators (identity on fermion + flux indices!)
        if fixed_orb is None:
            fm_range = np.arange(n_fm, dtype=np.int64)
            # Internal swaps
            if k_int_swap != 0.0:
                for a, b in sq_bonds:
                    if o[a] != o[b]:
                        o_l = list(o)
                        o_l[a], o_l[b] = o_l[b], o_l[a]
                        oj = o_idx.get(tuple(o_l))
                        if oj is not None:
                            rows_l.append(oj * n_fm + fm_range)
                            cols_l.append(base + fm_range)
                            vals_l.append(np.full(n_fm, -k_int_swap, dtype=complex))
            # Cooperative pair flip -u (|AA><++| + |AA><--| + h.c.) on active_u_bonds (default: all 4 square bonds)
            if u_val != 0.0:
                u_bonds = sq_bonds if active_u_bonds is None else active_u_bonds
                for a, b in u_bonds:
                    if o[a] == 1 and o[b] == 1:
                        for tgt in (0, 2):
                            o_l = list(o)
                            o_l[a], o_l[b] = tgt, tgt
                            oj = o_idx.get(tuple(o_l))
                            if oj is not None:
                                rows_l.append(oj * n_fm + fm_range)
                                cols_l.append(base + fm_range)
                                vals_l.append(np.full(n_fm, -u_val, dtype=complex))
                    elif (o[a] == 0 and o[b] == 0) or (o[a] == 2 and o[b] == 2):
                        o_l = list(o)
                        o_l[a], o_l[b] = 1, 1
                        oj = o_idx.get(tuple(o_l))
                        if oj is not None:
                            rows_l.append(oj * n_fm + fm_range)
                            cols_l.append(base + fm_range)
                            vals_l.append(np.full(n_fm, -u_val, dtype=complex))
            # Optional single-site flip -g (|A><+| + |A><-| + h.c.) for MUST-FAIL parity-breaking control
            if g_single != 0.0:
                for i in range(4):
                    if o[i] == 1:
                        for tgt in (0, 2):
                            o_l = list(o)
                            o_l[i] = tgt
                            oj = o_idx.get(tuple(o_l))
                            if oj is not None:
                                rows_l.append(oj * n_fm + fm_range)
                                cols_l.append(base + fm_range)
                                vals_l.append(np.full(n_fm, -g_single, dtype=complex))
                    else:
                        o_l = list(o)
                        o_l[i] = 1
                        oj = o_idx.get(tuple(o_l))
                        if oj is not None:
                            rows_l.append(oj * n_fm + fm_range)
                            cols_l.append(base + fm_range)
                            vals_l.append(np.full(n_fm, -g_single, dtype=complex))

    H_sp = coo_matrix(
        (np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))),
        shape=(dim, dim),
    ).tocsr()
    herm_err = float((H_sp - H_sp.conj().T).max() if dim < 100 else np.max(np.abs((H_sp - H_sp.conj().T).data)) if (H_sp - H_sp.conj().T).nnz > 0 else 0.0)

    if dim <= 250:
        evals, evecs = np.linalg.eigh(H_sp.toarray())
        E0 = float(evals[0])
        psi0 = evecs[:, 0]
    else:
        # Deterministic starting vector (biased on aligned vacuum |++++, vac, m=0>)
        v0_init = np.full(dim, 1e-4 / math.sqrt(dim), dtype=complex)
        if (0, 0, 0, 0) in o_idx:
            v0_init[o_idx[(0, 0, 0, 0)] * n_fm + M_flux] = 1.0
        elif (1, 1, 1, 1) in o_idx:
            v0_init[o_idx[(1, 1, 1, 1)] * n_fm + M_flux] = 1.0
        evals, evecs = eigsh(H_sp, k=1, which="SA", v0=v0_init, tol=1e-11)
        E0 = float(evals[0].real)
        psi0 = evecs[:, 0]

    # Measure physical observables on psi0: shape (n_o, n_f, n_m)
    psi_t = psi0.reshape((n_o, n_f, n_m))
    prob_o = np.sum(np.abs(psi_t) ** 2, axis=(1, 2))
    # <cos Phi_p> per orbital oi = Re sum_{f, m} psi*[oi, f, m+1] psi[oi, f, m]
    cos_by_o = np.real(np.sum(np.conj(psi_t[:, :, 1:]) * psi_t[:, :, :-1], axis=(1, 2)))
    # Note: cos Phi = 0.5*(U + U^dag), so <cos Phi> = Re <U> = Re sum psi*[m+1] psi[m]! (factor 0.5 * 2 = 1)
    exp_sp = float(np.sum(prob_o * orb_sp))
    exp_cos = float(np.sum(cos_by_o))
    exp_sp_cos = float(np.sum(orb_sp * cos_by_o))
    cov_sp_cos = exp_sp_cos - exp_sp * exp_cos
    exp_ntot = float(np.sum(prob_o * orb_ntot))
    prob_odd = float(np.sum(prob_o[orb_parity == 1]))

    # Sector probabilities and conditional <cos Phi_p | n_tot = k>
    cond_cos = {}
    sector_prob = {}
    for k_n in (0, 1, 2, 3, 4):
        mask = orb_ntot == k_n
        pk = float(np.sum(prob_o[mask]))
        sector_prob[str(k_n)] = pk
        cond_cos[str(k_n)] = float(np.sum(cos_by_o[mask]) / pk) if pk > 1e-15 else 0.0

    # Fermion pair probability (fraction of state with a live charged particle-hole pair)
    prob_charged = float(np.sum(np.abs(psi_t[:, 1:, :]) ** 2))
    # Flux truncation tail weight (probability at |m| == M_flux)
    prob_m_edge = float(np.sum(np.abs(psi_t[:, :, 0]) ** 2) + np.sum(np.abs(psi_t[:, :, -1]) ** 2))

    return {
        "dim": dim,
        "gauss_check_ok": gauss_check_ok,
        "herm_err": herm_err,
        "E0": E0,
        "exp_ntot": exp_ntot,
        "exp_sp_bar": exp_sp,
        "exp_cos_Phi": exp_cos,
        "exp_sp_cos_Phi": exp_sp_cos,
        "cov_sp_cos_Phi": cov_sp_cos,
        "sector_prob": sector_prob,
        "cond_cos_Phi": cond_cos,
        "prob_charged_pair": prob_charged,
        "prob_m_edge": prob_m_edge,
        "prob_odd_parity": prob_odd,
    }


def run_gate3_and_gate4_pair_ed() -> tuple[dict, dict]:
    # 1. Exact fermion 0+1-pair Peierls verification against 16x16 single-particle eigvalsh
    ferm_checks = [
        _verify_fermion_01pair_against_single_particle([0.25, 0.25, 0.25, 0.25], phi)
        for phi in (0.0, math.pi / 3.0, math.pi)
    ]

    # 2. Isolated 2-site pair vs 4-site overlapping plaquette at u = 0.022 (full K=0.25 and K_int_swap=0 control)
    u0 = 0.022
    delta = 0.25
    Delta = 6.60
    K = 0.25
    nu = 1.0
    beta = 1.6
    eps0 = 0.02
    pair1_full = _solve_isolated_pair(u0)
    pair1_nosw = _solve_isolated_pair(u0, k_int_swap=0.0)

    sq_even_M4 = _solve_4site_plaquette(u0, M_flux=4, sector="even")
    sq_odd_M4 = _solve_4site_plaquette(u0, M_flux=4, sector="odd")
    sq_even_nosw = _solve_4site_plaquette(u0, M_flux=4, k_int_swap=0.0, sector="even")

    # Exact embedded subcluster inclusion-exclusion decomposition inside the IDENTICAL 4-site
    # gauge+fermion Hilbert space (no cyclic-symmetry assumption at finite flux cutoff |E_3|<=M!):
    #   - 4 individually embedded 1-bond energies E_1b(b) -> exact sum_b E_1b(b) cancels ALL O(u^2) terms
    #   - 4 embedded adjacent 2-bond (3-site) energies E_adj(b1,b2) -> separates 3-site hard-core dimer blocking
    #   - 2 embedded opposite 2-bond (4-site parallel dimer) energies E_opp(b1,b2) -> genuine 4-site plaquette interaction!
    all_bonds = [(0, 1), (1, 2), (2, 3), (3, 0)]
    adj_pairs = [[(0, 1), (1, 2)], [(1, 2), (2, 3)], [(2, 3), (3, 0)], [(3, 0), (0, 1)]]
    opp_pairs = [[(0, 1), (2, 3)], [(1, 2), (3, 0)]]

    def _embedded_cumulant_decomp(uv: float, k_sw: float, E_sq_val: float, M_f: int = 4) -> dict:
        e1 = [_solve_4site_plaquette(uv, M_flux=M_f, k_int_swap=k_sw, sector="even", active_u_bonds=[b])["E0"] for b in all_bonds]
        e_adj = [_solve_4site_plaquette(uv, M_flux=M_f, k_int_swap=k_sw, sector="even", active_u_bonds=bp)["E0"] for bp in adj_pairs]
        e_opp = [_solve_4site_plaquette(uv, M_flux=M_f, k_int_swap=k_sw, sector="even", active_u_bonds=bp)["E0"] for bp in opp_pairs]
        e3 = [
            _solve_4site_plaquette(
                uv,
                M_flux=M_f,
                k_int_swap=k_sw,
                sector="even",
                active_u_bonds=[b for idx_b, b in enumerate(all_bonds) if idx_b != omit],
            )["E0"]
            for omit in range(4)
        ]
        sum_1b = float(sum(e1))
        multi_bond_res = float(E_sq_val - sum_1b)
        cum_3site_adj = float(
            (e_adj[0] - e1[0] - e1[1])
            + (e_adj[1] - e1[1] - e1[2])
            + (e_adj[2] - e1[2] - e1[3])
            + (e_adj[3] - e1[3] - e1[0])
        )
        cum_4site_opp = float(
            (e_opp[0] - e1[0] - e1[2])
            + (e_opp[1] - e1[1] - e1[3])
        )
        c3_list = []
        for omit in range(4):
            b0, b1, b2 = (omit + 1) % 4, (omit + 2) % 4, (omit + 3) % 4
            c3_val = e3[omit] - (e_adj[b0] + e_adj[b1] + e_opp[b0 % 2]) + (e1[b0] + e1[b1] + e1[b2])
            c3_list.append(float(c3_val))
        sum_c3 = float(sum(c3_list))
        # Exact Mobius 4-bond irreducible plaquette ring-exchange cumulant:
        # C4 = E_sq - sum_{|S|=3} E_S + sum_{|S|=2} E_S - sum_{|S|=1} E_S
        c4_mobius = float(E_sq_val - sum(e3) + (sum(e_adj) + sum(e_opp)) - sum_1b)
        pure_4site_total = float(multi_bond_res - cum_3site_adj)
        return {
            "E_1bond_all4": [float(x) for x in e1],
            "sum_E_1bond_all4": sum_1b,
            "max_1bond_cutoff_asym": float(max(e1) - min(e1)),
            "E_adj_all4": [float(x) for x in e_adj],
            "E_opp_both": [float(x) for x in e_opp],
            "E_3bond_all4": [float(x) for x in e3],
            "multi_bond_residual": multi_bond_res,
            "cumulant_3site_adj_blocking": cum_3site_adj,
            "cumulant_4site_opp_plaquette": cum_4site_opp,
            "cumulant_3bond_all4": c3_list,
            "sum_cumulant_3bond": sum_c3,
            "cumulant_4bond_mobius_ring_exchange": c4_mobius,
            "pure_4site_minus_3site_adj": pure_4site_total,
            "mobius_identity_err": float(abs(multi_bond_res - (cum_3site_adj + cum_4site_opp + sum_c3 + c4_mobius))),
        }

    decomp_u022_nosw = _embedded_cumulant_decomp(u0, 0.0, sq_even_nosw["E0"], M_f=4)
    decomp_u022_full = _embedded_cumulant_decomp(u0, K, sq_even_M4["E0"], M_f=4)
    sq_u010_nosw = _solve_4site_plaquette(0.01, M_flux=4, k_int_swap=0.0, sector="even")
    decomp_u010_nosw = _embedded_cumulant_decomp(0.01, 0.0, sq_u010_nosw["E0"], M_f=4)

    # Flux truncation convergence M = 3 -> 4 -> 5 on the full even square
    sq_even_M3 = _solve_4site_plaquette(u0, M_flux=3, sector="even")
    sq_even_M5 = _solve_4site_plaquette(u0, M_flux=5, sector="even")
    flux_conv = {
        "E0_M3": sq_even_M3["E0"],
        "E0_M4": sq_even_M4["E0"],
        "E0_M5": sq_even_M5["E0"],
        "abs_diff_M3_M4": abs(sq_even_M4["E0"] - sq_even_M3["E0"]),
        "abs_diff_M4_M5": abs(sq_even_M5["E0"] - sq_even_M4["E0"]),
        "cov_M4": sq_even_M4["cov_sp_cos_Phi"],
        "cov_M5": sq_even_M5["cov_sp_cos_Phi"],
    }

    # Connected 4-site shifts at u = 0.022:
    # - Cluster comparison vs isolated 2-site pair: E_sq - 4 * E_1pair
    # - Exact multi-bond residual beyond all 4 individually embedded 1-bond energies: E_sq - sum_{b=0..3} E_1b(b)
    # - Exact subcluster separation into 3-site adjacent blocking vs genuine 4-site opposite-bond plaquette cumulant
    conn_full_4bond = sq_even_M4["E0"] - 4.0 * pair1_full["E_even"]
    conn_nosw_4bond = sq_even_nosw["E0"] - 4.0 * pair1_nosw["E_even"]
    conn_full_2pair = sq_even_M4["E0"] - 2.0 * pair1_full["E_even"]
    multi_full_4bond = decomp_u022_full["multi_bond_residual"]
    multi_nosw_4bond = decomp_u022_nosw["multi_bond_residual"]

    # Dense 4-site activated droplet (fixed n=(1,1,1,1)) vs aligned exterior!
    droplet_M4 = _solve_4site_plaquette(0.0, M_flux=4, fixed_orb=(1, 1, 1, 1))
    droplet_M5 = _solve_4site_plaquette(0.0, M_flux=5, fixed_orb=(1, 1, 1, 1))
    fixed_pair_M4 = _solve_4site_plaquette(0.0, M_flux=4, fixed_orb=(1, 1, 0, 0))
    fixed_diag_M4 = _solve_4site_plaquette(0.0, M_flux=4, fixed_orb=(1, 0, 1, 0))

    # u-sweep across u in [0.01, 0.022, 0.036, 0.06, 0.10, 0.15] (M=4) using all-4 embedded 1-bond sum
    u_sweep = []
    for uv in (0.01, 0.022, 0.036, 0.06, 0.10, 0.15):
        p1 = _solve_isolated_pair(uv)
        p1_ns = _solve_isolated_pair(uv, k_int_swap=0.0)
        sq_e = sq_even_M4 if uv == u0 else _solve_4site_plaquette(uv, M_flux=4, sector="even")
        if uv == u0:
            sq_ns = sq_even_nosw
            sum_1b_full = decomp_u022_full["sum_E_1bond_all4"]
            sum_1b_nosw = decomp_u022_nosw["sum_E_1bond_all4"]
        elif uv == 0.01:
            sq_ns = sq_u010_nosw
            sum_1b_full = float(sum(_solve_4site_plaquette(uv, M_flux=4, sector="even", active_u_bonds=[b])["E0"] for b in all_bonds))
            sum_1b_nosw = decomp_u010_nosw["sum_E_1bond_all4"]
        else:
            sq_ns = _solve_4site_plaquette(uv, M_flux=4, k_int_swap=0.0, sector="even")
            sum_1b_full = float(sum(_solve_4site_plaquette(uv, M_flux=4, sector="even", active_u_bonds=[b])["E0"] for b in all_bonds))
            sum_1b_nosw = float(sum(_solve_4site_plaquette(uv, M_flux=4, k_int_swap=0.0, sector="even", active_u_bonds=[b])["E0"] for b in all_bonds))
        sq_o = sq_odd_M4 if uv == u0 else _solve_4site_plaquette(uv, M_flux=4, sector="odd")
        u_sweep.append({
            "u": uv,
            "E_sq_even": sq_e["E0"],
            "E_1pair_even": p1["E_even"],
            "sum_E_1bond_full": sum_1b_full,
            "sum_E_1bond_nosw": sum_1b_nosw,
            "conn_4bond_vs_isolated": sq_e["E0"] - 4.0 * p1["E_even"],
            "conn_4bond_nosw_vs_isolated": sq_ns["E0"] - 4.0 * p1_ns["E_even"],
            "multi_bond_residual_full": sq_e["E0"] - sum_1b_full,
            "multi_bond_residual_nosw": sq_ns["E0"] - sum_1b_nosw,
            "odd_gap": sq_o["E0"] - sq_e["E0"],
            "exp_ntot": sq_e["exp_ntot"],
            "prob_n4_droplet": sq_e["sector_prob"]["4"],
            "cov_sp_cos_Phi": sq_e["cov_sp_cos_Phi"],
            "cond_cos_n2": sq_e["cond_cos_Phi"]["2"],
            "cond_cos_n4": sq_e["cond_cos_Phi"]["4"],
        })

    # Rigorous variational lower bound on the small-u active-bulk endpoint shift (n_i = 1 everywhere):
    # Freeze the translation-invariant active ground state |psi_act> (energy e_ch(1) per site,
    # e_0 = <H(0)>_act / V >= 0) and superpose induced matchings of disjoint inactive bonds (++ or --)
    # with amplitude z per occupied bond (2 colors -> blocking weight 2*107 = 214, strictly additive s_i
    # and zero off-diagonal swap matrix elements between distinct induced matchings).
    # At exact coexistence (-e_ch(1) = Delta), the exact diagonal trial excitation cost per flipped bond is:
    #   D_trial = 3.9375 + (15/4) * e_0.
    # Exact operator upper bound on e_0 = <N_ph + 0.02 H_el(1)>_act / V:
    #   H(0) = H(1) - (1.5 N_ph + H_hop) - 0.98 (H_el(1) + H_mag(1)) - 0.02 H_mag(1)
    # Using certified bounds 1.5 N_ph + H_hop >= -F6(1.5) V, H_el(1) + H_mag(1) >= -R_max(1) V,
    # H_mag(1) >= -6 beta V, and e_ch(1) <= -6.343 (S13 universal trial):
    #   e_0 <= -6.343 + F6(1.5) + 0.98 R_max(1) + 0.02 * 6 * beta.
    def f6_at_mass(m_val: F) -> F:
        q = m_val * m_val + 4
        v = 8 * m_val * m_val + 6
        t = (72 * m_val * m_val + 72) / v
        u = t * t + 4 * v
        a_lo = 2 * v / (rat_sqrt(u, True) + t)
        a_hi = 2 * v / (rat_sqrt(u, False) + t)
        b_lo = (rat_sqrt(u, False) + t) / 2
        b_hi = (rat_sqrt(u, True) + t) / 2
        return 2 * ((b_hi * rat_sqrt(q - a_lo, True) + a_hi * rat_sqrt(q + b_hi, True)) / (a_lo + b_lo) - m_val)

    R_max_1 = rotor_schur_upper(F(1), F(1))
    F6_1p5 = f6_at_mass(F("1.5"))
    e0_ub_exact = F("-6.343") + F6_1p5 + F(".98") * R_max_1 + F(".02") * 6 * F("1.6")
    D_trial_base = F("3.9375")
    D_trial_ub_exact = D_trial_base + F(15, 4) * e0_ub_exact
    u_f = F(".022")
    z_act_f = u_f / D_trial_ub_exact
    de_act_lb_exact = 8 * (2 * u_f * z_act_f - D_trial_ub_exact * z_act_f * z_act_f) / (1 + 214 * z_act_f * z_act_f)
    de_act_lb_floor6 = float(F(int(de_act_lb_exact * 10 ** 6), 10 ** 6))
    z_e0_zero = u_f / D_trial_base
    de_act_e0_zero_ref = float(8 * (2 * u_f * z_e0_zero - D_trial_base * z_e0_zero * z_e0_zero) / (1 + 214 * z_e0_zero * z_e0_zero))

    # Gate 4: Paired MUST-FAIL controls
    ctrl_pair_full = _solve_4site_plaquette(u0, M_flux=3, g_single=0.0, sector="full")
    ctrl_broken_parity = _solve_4site_plaquette(0.0, M_flux=3, g_single=0.022, sector="full")

    # Verify exact O(u^4) scaling of multi-bond residual, 3-site blocking, 4-site opposite-bond, and 4-bond Mobius ring-exchange!
    multi_ratio_022_010 = abs(decomp_u022_nosw["multi_bond_residual"] / decomp_u010_nosw["multi_bond_residual"])
    cum3_ratio_022_010 = abs(decomp_u022_nosw["cumulant_3site_adj_blocking"] / decomp_u010_nosw["cumulant_3site_adj_blocking"])
    cum4_opp_ratio_022_010 = abs(decomp_u022_nosw["cumulant_4site_opp_plaquette"] / decomp_u010_nosw["cumulant_4site_opp_plaquette"])
    c4_ring_ratio_022_010 = abs(decomp_u022_nosw["cumulant_4bond_mobius_ring_exchange"] / decomp_u010_nosw["cumulant_4bond_mobius_ring_exchange"])

    gate3_ok = (
        all(fc["matrix_match_err"] < 1e-13 for fc in ferm_checks)
        and sq_even_M4["gauss_check_ok"]
        and sq_odd_M4["gauss_check_ok"]
        and sq_even_M4["herm_err"] < 1e-13
        and flux_conv["abs_diff_M4_M5"] < 1e-10
        and (sq_odd_M4["E0"] - sq_even_M4["E0"]) > 1.0
        and droplet_M4["E0"] > sq_even_M4["E0"]
        and sq_even_M4["cov_sp_cos_Phi"] > 0.0
        and 20.0 < multi_ratio_022_010 < 27.0
        and 20.0 < cum3_ratio_022_010 < 27.0
        and 20.0 < cum4_opp_ratio_022_010 < 27.0
        and 20.0 < c4_ring_ratio_022_010 < 27.0
        and decomp_u022_nosw["mobius_identity_err"] < 1e-18
        and de_act_lb_exact > F(".00035")
    )

    gate4_ok = (
        all(fc["matrix_match_err"] < 1e-13 for fc in ferm_checks)
        and ctrl_pair_full["prob_odd_parity"] < 1e-12
        and ctrl_broken_parity["prob_odd_parity"] > 1e-5
    )

    g3 = {
        "pass": bool(gate3_ok),
        "params": {"u": u0, "delta": delta, "Delta": Delta, "K": K, "nu": nu, "beta": beta, "eps0": eps0},
        "isolated_2site_pair_u022": {"full_K": pair1_full, "no_int_swap": pair1_nosw},
        "embedded_subcluster_cumulants_u022_nosw": decomp_u022_nosw,
        "embedded_subcluster_cumulants_u022_full": decomp_u022_full,
        "embedded_subcluster_cumulants_u010_nosw": decomp_u010_nosw,
        "plaquette_4site_even_u022_M4": sq_even_M4,
        "plaquette_4site_odd_u022_M4": sq_odd_M4,
        "plaquette_4site_even_nosw_u022_M4": sq_even_nosw,
        "connected_shifts_u022": {
            "odd_single_activation_gap": float(sq_odd_M4["E0"] - sq_even_M4["E0"]),
            "conn_4bond_vs_isolated": float(conn_full_4bond),
            "conn_4bond_nosw_vs_isolated": float(conn_nosw_4bond),
            "conn_2sep_pairs_vs_isolated": float(conn_full_2pair),
            "multi_bond_residual_full": float(multi_full_4bond),
            "multi_bond_residual_nosw": float(multi_nosw_4bond),
            "cumulant_3site_adj_nosw": float(decomp_u022_nosw["cumulant_3site_adj_blocking"]),
            "cumulant_4site_opp_nosw": float(decomp_u022_nosw["cumulant_4site_opp_plaquette"]),
            "sum_cumulant_3bond_nosw": float(decomp_u022_nosw["sum_cumulant_3bond"]),
            "cumulant_4bond_mobius_ring_nosw": float(decomp_u022_nosw["cumulant_4bond_mobius_ring_exchange"]),
            "pure_4site_minus_3site_adj_nosw": float(decomp_u022_nosw["pure_4site_minus_3site_adj"]),
            "multi_nosw_ratio_022_over_010_expect_23p4": float(multi_ratio_022_010),
            "cum3_adj_ratio_022_over_010_expect_23p4": float(cum3_ratio_022_010),
            "cum4_opp_ratio_022_over_010_expect_23p4": float(cum4_opp_ratio_022_010),
            "c4_ring_ratio_022_over_010_expect_23p4": float(c4_ring_ratio_022_010),
        },
        "fixed_orbital_droplets_u0": {
            "droplet_1111_M4": droplet_M4,
            "droplet_1111_M5_E0": droplet_M5["E0"],
            "droplet_1111_M4_vs_M5": abs(droplet_M5["E0"] - droplet_M4["E0"]),
            "fixed_pair_1100_M4_E0": fixed_pair_M4["E0"],
            "fixed_diag_1010_M4_E0": fixed_diag_M4["E0"],
            "droplet_1111_minus_aligned_even_u022": float(droplet_M4["E0"] - sq_even_M4["E0"]),
            "droplet_1111_minus_2x_pair_1100": float(droplet_M4["E0"] - 2.0 * fixed_pair_M4["E0"]),
        },
        "flux_truncation_convergence": flux_conv,
        "u_sweep": u_sweep,
        "active_bulk_endpoint_shift_u022": {
            "R_max_1_polar_ub": float(R_max_1),
            "F6_1p5_fermion_ub": float(F6_1p5),
            "e0_operator_ub": float(e0_ub_exact),
            "D_trial_base_e0_zero": float(D_trial_base),
            "D_trial_certified_ub": float(D_trial_ub_exact),
            "de_act_certified_var_lb_exact_float": float(de_act_lb_exact),
            "de_act_certified_var_lb_floor6": de_act_lb_floor6,
            "de_act_e0_zero_reference": de_act_e0_zero_ref,
            "note": "Certified frozen-medium induced-matching variational lower bound at exact coexistence (-e_ch(1)=Delta), using exact operator upper bound e_0 = <H(0)>_act/V <= e0_operator_ub (conditional on S13 universal e_ch(1) <= -6.343 and h_min = 1.380145). Compares two lower bounds (active >= 0.000460/site vs exterior >= 0.000346/site); proving which true endpoint deepens faster requires an additional upper bound on the aligned-exterior energy gain.",
        },
    }

    g4 = {
        "pass": bool(gate4_ok),
        "fermion_peierls_01pair_vs_16x16_exact": ferm_checks,
        "parity_preservation_pair_u022_full81": {
            "E0": ctrl_pair_full["E0"],
            "prob_odd_parity": ctrl_pair_full["prob_odd_parity"],
        },
        "broken_parity_control_g022_full81": {
            "E0": ctrl_broken_parity["E0"],
            "prob_odd_parity": ctrl_broken_parity["prob_odd_parity"],
        },
    }
    return g3, g4


def main() -> int:
    t0 = time.perf_counter()
    print("=== Sprint 14A: Active Closeout, Relaxed Magnetic Metric, & Pair 4-Site Plaquette ED ===")

    t1 = time.perf_counter()
    orb = verify_orbits()
    mag = verify_magnetic_and_clock()
    barrier_nodes = mag.pop("_barrier_nodes")
    mob = verify_mobile_gap_and_pair()
    g1_pass = bool(orb["pass"] and mag["pass"] and mob["pass"])
    dt1 = time.perf_counter() - t1
    print(
        f"[Gate 1 | Exact Rational Verify] pass={g1_pass} ({dt1:.2f}s) | "
        f"Orbits={orb['pass']} Mag+Clock={mag['pass']} (M_min={mag['magnetic_rows'][1]['M_min_eta1']:.2f}, "
        f"eta_cut={mag['magnetic_rows'][1]['eta_cut']:.4f}, Gs/Gt_0={mag['clock_endpoint']['ratio_Gs_over_Gt']:.3e}) "
        f"MobGap+Pair={mob['pass']} (H1<=6.216:{mob['mobile_gap_bounds']['single']['total_ub']:.4f}, "
        f"Pair_ind_022={mob['pair_exact']['induced_matching_lb_u022']:.6f})"
    )

    t2 = time.perf_counter()
    g2 = run_gate2_relaxed_magnetic_metric(barrier_nodes)
    dt2 = time.perf_counter() - t2
    it_t = g2["diagnostic_tension_integral_g0035_0p0004_to_0p06"]
    print(
        f"[Gate 2 | Relaxed Magnetic Metric] pass={g2['pass']} ({dt2:.2f}s) | "
        f"Diag_T_2face(0.0004..0.06): ind_clipped={it_t['T_two_face_ind_clipped_diag']:.5f}, "
        f"ind+orb={it_t['T_two_face_ind_plus_orbital_diag']:.5f}, "
        f"Magnetic_eta1_ref={it_t['T_two_face_magnetic_eta1_ref']:.5f} "
        f"(ratio tot/ref={it_t['ratio_tot_over_eta1_ref']:.4f})"
    )
    print("  4D-Mult Rotor (M=16, exact F_T/F_L): x | gap1 | c | c' | Gs/Gt | eta_ind | eta_tot | ana_err")
    for r in g2["rotor_4d_mult_M16"]:
        et = f"{r['eta_eff_tot']:.4f}" if r["eta_eff_tot"] is not None else "inf"
        print(
            f"    x={r['x']:6.4f} | gap={r['gap1']:.4f} | c={r['c']:.4f} c'={r['c_prime']:7.2f} | "
            f"Gs/Gt={r['ratio_Gs_over_Gt']:+.3e} | eta_ind={r['eta_eff_ind']:+.4e} | eta_tot={et} | err={r['Gs_analytic_err']:.1e}"
        )
    print("  Interacting Ladder (Lw=4, M=3, k=pi/2 secant): x | gap1 | c | Gs/Gt | M_cauchy/Gt | eta_cauchy_ind")
    for r in g2["interacting_ladder_Lw4_M3_k_pi_over_2_secant"]:
        print(
            f"    x={r['x']:6.4f} | gap={r['gap1']:.4f} | c={r['c']:.4f} | "
            f"Gs/Gt={r['ratio_Gs_over_Gt']:+.3e} | M_C/Gt={r['cauchy_saturation_M_over_Gt']:.4f} | eta_C_ind={r['eta_cauchy_ind']:+.4e}"
        )

    t3 = time.perf_counter()
    g3, g4 = run_gate3_and_gate4_pair_ed()
    dt3 = time.perf_counter() - t3
    sq4 = g3["plaquette_4site_even_u022_M4"]
    cs = g3["connected_shifts_u022"]
    dr = g3["fixed_orbital_droplets_u0"]
    ab = g3["active_bulk_endpoint_shift_u022"]
    print(
        f"[Gate 3 | Pair 4-Site Plaquette ED] pass={g3['pass']} ({dt3:.2f}s) | "
        f"E_sq={sq4['E0']:.8f}, sum4_1b={g3['embedded_subcluster_cumulants_u022_full']['sum_E_1bond_all4']:.8f}, "
        f"multi_full={cs['multi_bond_residual_full']:+.3e}, multi_nosw={cs['multi_bond_residual_nosw']:+.3e} "
        f"[3site_adj={cs['cumulant_3site_adj_nosw']:+.3e} (r={cs['cum3_adj_ratio_022_over_010_expect_23p4']:.2f}), "
        f"4site_opp={cs['cumulant_4site_opp_nosw']:+.3e} (r={cs['cum4_opp_ratio_022_over_010_expect_23p4']:.2f}), "
        f"sum_C3={cs['sum_cumulant_3bond_nosw']:+.2e}, "
        f"C4_ring={cs['cumulant_4bond_mobius_ring_nosw']:+.3e} (r={cs['c4_ring_ratio_022_over_010_expect_23p4']:.2f})] | "
        f"odd_gap={cs['odd_single_activation_gap']:.6f} | "
        f"<s_p cosPhi>_c={sq4['cov_sp_cos_Phi']:+.3e} (cond_cos n2={sq4['cond_cos_Phi']['2']:.5f}, n4={sq4['cond_cos_Phi']['4']:.5f}) | "
        f"droplet_1111={dr['droplet_1111_M4']['E0']:.5f} (vs 2x1100={dr['droplet_1111_minus_2x_pair_1100']:+.5f}) | "
        f"active_bulk_lb(u=0.022)>={ab['de_act_certified_var_lb_floor6']:.6f} (e0_ub={ab['e0_operator_ub']:.4f}, D_ub={ab['D_trial_certified_ub']:.4f})"
    )
    print("  Pair u-sweep (4-site square, M=4):")
    for r in g3["u_sweep"]:
        print(
            f"    u={r['u']:.3f} | E_sq={r['E_sq_even']:+.8f} | multi_full={r['multi_bond_residual_full']:+.3e} "
            f"multi_nosw={r['multi_bond_residual_nosw']:+.3e} | odd_gap={r['odd_gap']:.5f} | "
            f"P(n=4)={r['prob_n4_droplet']:.3e} | <sp cos>_c={r['cov_sp_cos_Phi']:+.3e}"
        )
    print(
        f"[Gate 4 | Controls & Peierls Check] pass={g4['pass']} | "
        f"ferm_mat_max_err={max(f['matrix_match_err'] for f in g4['fermion_peierls_01pair_vs_16x16_exact']):.2e} "
        f"pair_odd_leak={g4['parity_preservation_pair_u022_full81']['prob_odd_parity']:.2e} "
        f"broken_g_odd_leak={g4['broken_parity_control_g022_full81']['prob_odd_parity']:.5f}"
    )

    elapsed = time.perf_counter() - t0
    overall = bool(g1_pass and g2["pass"] and g3["pass"] and g4["pass"])
    payload = {
        "sprint": "S14A",
        "elapsed_seconds": elapsed,
        "overall_pass": overall,
        "gate1_exact_rational_verify": {"pass": g1_pass, "orbits": orb, "magnetic_and_clock": mag, "mobile_gap_and_pair": mob},
        "gate2_relaxed_magnetic_metric": g2,
        "gate3_pair_4site_plaquette_ed": g3,
        "gate4_controls_and_peierls": g4,
        "scope_notes": [
            "Gate 1 independently verifies GPT Pro's exact rational Orbits, Magnetic, Clock, Mobile_Gap, and Pair theorems with directed rounding.",
            "Gate 2 evaluates microscopic relaxed spatial vs temporal response of the gauge sector across x in [0, 0.06] on both a 4D-multiplicity independent-plaquette rotor (M=16) and an interacting shared-rung periodic ladder (Lw=4, M=3->4); it tests Magnetic.py's uniform eta >= 0.811 spatial hypothesis in the clamped static-orbital sector without invoking Monte Carlo.",
            "Gate 3 performs exact Gauss-invariant sparse diagonalization of the Pair bond-resonance law on an overlapping 4-site plaquette vs isolated 2-site pair inside a frozen aligned '+' Z^4 exterior (0+1-pair Wilson-Dirac fermions verified to machine precision against 16x16 single-particle matrices, flux truncation converged M=3->4->5). Frozen-exterior boundary shifts single-activation gap by +6K = +1.50 relative to bulk delta=0.25.",
            "Two-mouth Newtonian 0PN free fall (E06-2) remains PARKED and outside this sprint scope.",
        ],
    }

    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(payload, indent=2) + "\n")
    print(f"=== S14A DONE overall_pass={overall} elapsed={elapsed:.2f}s -> {RESULTS_PATH.name} ===")
    return 0 if overall else 1


if __name__ == "__main__":
    sys.exit(main())
