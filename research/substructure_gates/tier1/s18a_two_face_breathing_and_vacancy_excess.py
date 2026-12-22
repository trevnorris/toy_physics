#!/usr/bin/env python3
"""Tier-1 Sprint 18A: Active Sector — Independent Verification of Registry/Stair/Corner/
Crystal (Pure-Python Exact Rational 8/10 All-U Exclusion)/Endpoint; Live Two-Face
Breathing Response & Charged 4D Wilson/SCHA Overlaps; and Coupled Same-Preparation
point_hole / hole_1d Excess & Isolated-Vacancy Binding.

Four independent first-principles physics gates (zero MC, zero AST assertions,
zero _scratch/ reads, zero external C++ binaries; imports committed sibling S17A):
  Gate 1: Independent verification of all Sprint 18 active companions:
          - 1A (Registry): Opposite-face step trains at L=6, 8 (j=1, 2, L//2):
            exact Fourier infinite-padding Relay vs 32-pad matrix inversion
            (<1e-13) + U=1 Wilson (Lt=8) + SCHA (Lt=6), confirming 10-100x
            softer relative step shear vs flat-column split (2.183e-4) and
            cross-term sign reversal under ++ exterior.
          - 1B (Stair): Minimum-area 2D-ledge height manifold + quotient-graph
            winding gcd + static isotropic Relay energy & hopping-boson overlaps
            (N=128 vs 256 <2e-11 on raw L=3,(1,1)) across 1-axis (p,0) [0 moves],
            2-axis (p,q) [winding], and perfect (111) [isolated at lambda=0;
            unlocked to 54 moves & 2,437/2,437 winding by parity-preserving
            diagonal H_* at lambda=0.010], plus explicit 4D H_* diagonal-projector
            audit (zero shift on pure phases and flat D=8; +lambda/2 = +0.005/site
            on planes_2d and hole_2d).
          - 1C (Corner): Folded (k, k+(pi,pi,pi)) U=1 Wilson + SCHA + Relay +
            orbital alternating-8/9 microtexture at L=8, 16, 32 (uniform folded
            control <1e-11), confirming 0.081544/mismatch (0.244633 total) and
            proving a naive -0.120225 rebate triggers -0.11604 reconstruction.
          - 1D (Crystal): Pure-Python exact symmetry-reduced 10-hop integer
            walk enumeration (d=1..4) + rational degree-5 Hermite sqrt(x)
            interpolant + rational h_L > 1.3888176 + orthogonal curl borrowing
            T_Q + integer shifted-Schur rotor bounds across all 10 crystals
            (8/10 strictly positive at Delta=6.4576: slabs_3d +0.04269,
            alt_pAmA_slab +0.06149, hole_2d +0.00318; leaving only hole_1d
            -0.06205 and point_hole -0.11478), verified against arbitrary
            period-2 12^4 Bloch link phases (max rel err <1e-11).
          - 1E (Endpoint): Exact rational s=0.187, t=0.050, z=1.944 two-hop
            Slater trial (37,926 canonical 10-step closed paths, 6-link curl
            Laplacian hexagon interval [0.47350, 0.71354], wedge-phase electric
            cost <0.050067), certifying -e_ch(1) > 6.46793.
  Gate 2: Decisive Active Kill-Test #1 — Live Charged 4D Overlaps, Independent-Face
          Dilute-Domino Occupation Response, Equal-Volume Stepped-vs-Flat Energy,
          & Infinite-Box Relay Polarization Spectrum:
          - 2A: Exact live U=1 Wilson Fermi-sea Slater overlaps O_W and 4D Relay
            overlaps (both Stair-consistent hopping-boson O_R_hop and canonical
            unit-mass O_R_canonical reported separately) on (i) 2D rigid
            step-train shift (Registry L=6 j=0->1, exponential per-area damping)
            and (ii) exact 4D finite-volume (3^3 x 11, 1,188x1,188) local 2-site
            outward bump, separate inward pit, and exact zero-broken-bond-cost
            (d_nbad = 0, dE_orb = 0) 2-site step-corner advance, plus a Stair
            sensitivity estimate applying local O_W_step2, an independent-face
            dilute-domino occupation susceptibility (separate bump/pit energies
            and S17A +Pi_8*dD compressive load sign), and equal-volume static
            stepped-vs-flat comparison at Lx=6.
          - 2B: Fixed-occupation continuous uniform-mu Relay polarization
            susceptibility chi_phi_breath(0) in Relay field units (verified box-size
            independent across L_pad = 32, 48, and exact analytic M->inf Yukawa
            Green function to <1e-12; gapped continuum starting at omega_0 = mu =
            0.75 with no sub-gap localized breathing bound state) plus live 1D
            Relay discrete film stiffness C1(+-) vs reversed ++ control.
  Gate 3: Decisive Active Kill-Test #2 — Closing the Last 2 of 10 Bulk Crystals
          (Coupled Same-Preparation point_hole & hole_1d Excess + Isolated-
          Vacancy Formation & Binding):
          - 3A: Exact matched 4D Bloch U=1 Wilson + live 4D Bloch SCHA gauge
            (L=4, 6; uniform L=6 calibrated <1e-12 vs S17A) measuring coupled
            e_ch[s] - s_bar * e_ch[1] on point_hole (s_bar=7/8, threshold
            -0.037215/site), hole_1d (s_bar=25/32, threshold -0.057841/site),
            and hole_2d (frozen-pattern diagnostic, not QMC).
          - 3B: Matched quantum compact-gauge O(s^4) variational diagnostic
            (same live SCHA gauge wavefunction + link-dressed 1-hop Slater
            rotation U = exp(-B s_var X_U) with leading quadratic O(s^2) electric
            cost and exact O(s^4) mass-weighted fermion trace tau(M X_U^4);
            truncated diagnostic with uncontrolled higher-order remainder)
            on uniform active bulk, point_hole, and hole_1d.
          - 3C: Exact 4^4 (256-site, 1,024x1,024) isolated single-vacancy and
            two-vacancy (d=1, sqrt(2), 2 axial, 4 antipodal) U=1 Wilson + Relay
            + orbital formation and pair-binding diagnostics (gauge omitted).
  Gate 4: Paired consistency, calibration, and MUST-FAIL controls (Registry
          Fourier vs direct, Crystal 12^4 arbitrary-link Bloch check, 4D SCHA
          uniform calibration + tau_X4/tau_MX4, H_* (111) unlock & explicit 4D
          pure/flat/planes_2d/hole_2d projector audit, exact zero-area-cost step
          move & infinite-box Relay convergence, Corner naive-rebate MUST-FAIL,
          ++ exterior cross-term flip MUST-FAIL, and raw Pair isolation MUST-FAIL).
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, gcd, isqrt, lcm
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

import s17a_relay_stability_and_step_mobility as s17a

RESULTS_PATH = THIS_DIR / "results" / "s18a_two_face_breathing_and_vacancy_excess.json"

MU = 0.75
V_R = 0.625
K_OP = 1.0 / 32.0
DELTA_OP = 0.25
NU_OP = 1.0
U_OP = 0.010
BETA_G = 1.6
EPS_G = 0.02


# =============================================================================
# GATE 1: INDEPENDENT VERIFICATION OF SPRINT 18 ACTIVE COMPANIONS
# =============================================================================


def _relay_2d_direct(S_mat: np.ndarray, mixed: bool = False) -> float:
    M_w, N_x = S_mat.shape
    Lx_k = 2.0 - 2.0 * np.cos(2.0 * math.pi * np.arange(N_x) / N_x)
    L_diff = np.diff(np.eye(M_w), axis=0)
    w_m = 0.5 * (math.sqrt(4.0 + MU * MU) - MU)
    G = (1.0 + 0.5 * w_m * w_m * Lx_k[:, None, None] * (1.0 if mixed else 0.0)) * (L_diff.T @ L_diff) + (
        MU * MU + Lx_k[:, None, None]
    ) * np.eye(M_w)
    f_k = np.fft.fft(S_mat, axis=1).T / math.sqrt(N_x)
    sol = np.linalg.solve(G, f_k[:, :, None])[:, :, 0]
    return float(0.5 * MU * MU * V_R * V_R * (np.vdot(f_k, f_k).real - MU * MU * np.vdot(f_k, sol).real))


def _relay_registry_fourier(L_x: int, j: int, D: int = 8, mixed: bool = False, same_ext: bool = False) -> float:
    b_arr = (np.arange(L_x) < L_x // 2).astype(float)
    chi = np.fft.fft(b_arr)
    pk = 2.0 - 2.0 * np.cos(2.0 * math.pi * np.arange(L_x) / L_x)
    w_m = 0.5 * (math.sqrt(4.0 + MU * MU) - MU)
    alpha = 0.5 * w_m * w_m if mixed else 0.0
    Bk = 1.0 + alpha * pk
    kap = np.arccosh(1.0 + (MU * MU + pk) / (2.0 * Bk))
    sign_ext = -1.0 if same_ext else 1.0
    # Exact infinite-padding energy difference per transverse yz area (times L_x for total L_x columns):
    # Wait: Registry.py computes total energy over L_x columns (per yz area); Fourier formula in notes is per x*yz area -> multiply by L_x?
    # Note: in Registry.py, f_k has /sqrt(N) so sum |f_k|^2 = sum |S|^2 (TOTAL over L_x columns)!
    # Check normalization: chi_k = sum_x b(x) e^{-ikx} -> |chi_k|^2 / L_x sums to L_x/2!
    # Wait: (1/L) sum_k |chi_k|^2 (1 - cos(kj)) = sum_x (b(x) - b(x-j))^2 / 2 = j!
    # So total energy over L_x columns is (mu^4 v^2 / L_x) * sum_k |chi_k|^2 (1 - cos(kj)) * exp(-D*kap)/(2*Bk*sinh(kap))!
    ks = 2.0 * math.pi * np.arange(L_x) / L_x
    val = float(
        sign_ext
        * (MU ** 4)
        * (V_R ** 2)
        / L_x
        * np.sum((np.abs(chi) ** 2) * (1.0 - np.cos(ks * j)) * np.exp(-D * kap) / (2.0 * Bk * np.sinh(kap)))
    )
    return val


def run_gate1a_registry() -> dict:
    D = 8
    r_dec = math.exp(-math.acosh(1.0 + 0.5 * MU * MU))
    sig_r = MU * MU * V_R * V_R / (4.0 * math.sinh(-math.log(r_dec)))
    flat_col_split = float(2.0 * sig_r * (r_dec ** D) * (1.0 / r_dec + r_dec - 2.0))
    z_col = np.arange(-1, D + 2)[:, None]

    by_L = {}
    max_fourier_err = 0.0
    for L_x in (6, 8):
        k_step = (np.arange(L_x) < L_x // 2).astype(int)

        def _eval_j(j_off: int, same_ext: bool = False):
            l_h = k_step
            r_h = D + np.roll(k_step, j_off)
            n_mat = ((z_col >= l_h) & (z_col < r_h)).astype(int)
            S_core = (z_col < l_h).astype(float) + (1.0 if same_ext else -1.0) * (z_col >= r_h).astype(float)
            S_pad = np.pad(S_core, ((32, 32), (0, 0)), mode="edge")
            e_iso = _relay_2d_direct(S_pad, mixed=False)
            e_mix = _relay_2d_direct(S_pad, mixed=True)
            if same_ext:
                return e_iso, e_mix, 0.0, 0.0, 0.0, 0
            e_g, s_g, it_g = s17a._scha_2d_cross_section(n_mat, L_t=6)
            e_w, s_w = s17a._wilson_2d_cross_section(n_mat, L_t=8)
            if abs(s_g - s_w) > 1e-10 or it_g >= 149:
                raise RuntimeError("Registry 2D SCHA/Wilson check failed")
            return e_iso, e_mix, e_w, e_g, s_g, it_g

        base = _eval_j(0, same_ext=False)
        base_pp = _eval_j(0, same_ext=True)
        rows = {}
        for j_off in (1, 2, L_x // 2):
            cur = _eval_j(j_off, same_ext=False)
            cur_pp = _eval_j(j_off, same_ext=True)
            d_iso = cur[0] - base[0]
            d_mix = cur[1] - base[1]
            d_w = cur[2] - base[2]
            d_g = cur[3] - base[3]
            f_iso = _relay_registry_fourier(L_x, j_off, D=D, mixed=False, same_ext=False)
            f_mix = _relay_registry_fourier(L_x, j_off, D=D, mixed=True, same_ext=False)
            max_fourier_err = max(max_fourier_err, abs(d_iso - f_iso), abs(d_mix - f_mix))
            rows[str(j_off)] = {
                "d_relay_iso": d_iso,
                "d_relay_mixed": d_mix,
                "d_wilson": d_w,
                "d_scha": d_g,
                "total_iso": d_iso + d_w + d_g,
                "total_mixed": d_mix + d_w + d_g,
                "fourier_iso_err": abs(d_iso - f_iso),
                "pp_d_relay_iso": cur_pp[0] - base_pp[0],
            }
        by_L[str(L_x)] = rows

    ok = bool(
        max_fourier_err < 1e-13
        and abs(by_L["6"]["1"]["total_iso"] - 2.1932e-6) < 1e-8
        and abs(by_L["8"]["1"]["total_iso"] - 6.9051e-6) < 1e-8
        and abs(by_L["8"]["4"]["total_mixed"] - 7.2899e-5) < 1e-7
        and by_L["6"]["1"]["pp_d_relay_iso"] < -2e-6
        and by_L["8"]["1"]["total_iso"] < 0.05 * flat_col_split
    )
    return {
        "pass": ok,
        "flat_column_relay_split_per_offset": flat_col_split,
        "max_fourier_vs_direct_err": max_fourier_err,
        "by_L": by_L,
    }


def _stair_basis_and_graph(L: int, p: int, q: int, single: bool = False, pair_diag: bool = False):
    A = L * L

    def _rec(h: tuple[int, ...]):
        a = len(h)
        if a == A:
            yield h
            return
        i, j = divmod(a, L)
        lo = max(h[a - j] - q if j else -p - q, h[j] - p if i else -p - q)
        hi = min(h[-1] if j else 0, h[a - L] if i else 0)
        for z in range(lo, hi + 1):
            yield from _rec(h + (z,))

    hs = list(_rec((0,)))
    idx = {h: i for i, h in enumerate(hs)}
    edges = []
    for i, h in enumerate(hs):
        def _add(pos_list: list[int], ch: int) -> bool:
            x = list(h)
            for j in pos_list:
                x[j] += 1
            k0 = x[0]
            j_to = idx.get(tuple(t - k0 for t in x))
            if j_to is not None:
                edges.append((i, j_to, k0, len(pos_list), ch))
                return True
            return False

        ok_corner = []
        for a in range(A):
            y, x = divmod(a, L)
            if single or pair_diag:
                if single:
                    ok_corner.append(_add([a], 0))
                else:
                    f = list(h)
                    f[a] += 1
                    ok_corner.append(tuple(d_v - f[0] for d_v in f) in idx)
            _add([a, a], 1)
            for b, sub in [(y * L + (x + 1) % L, q * (x == L - 1)), (((y + 1) % L) * L + x, p * (y == L - 1))]:
                if h[a] == h[b] - sub:
                    _add([a, b], 2 if b % L == a % L else 3)
        if pair_diag:
            for a in range(A):
                if not ok_corner[a]:
                    continue
                y, x = divmod(a, L)
                for c_ch, (dy, dx, dz) in enumerate(((0, 1, -1), (1, 0, -1), (1, -1, 0)), 4):
                    b = ((y + dy) % L) * L + (x + dx) % L
                    if not ok_corner[b]:
                        continue
                    dz0 = h[b] - h[a] - ((y + dy) // L * p + (x + dx) // L * q)
                    if dz0 == dz:
                        if not _add([a, b], c_ch):
                            raise RuntimeError("Diagonal corner move failed basis closure")
    return hs, edges


def _stair_relay_diag_and_ov(L: int, p: int, q: int, hs: list[tuple[int, ...]], N_z: int = 128):
    z = 2.0 * math.pi * np.fft.fftfreq(N_z)
    b = 2.0 * math.pi * np.arange(L)
    x = (b[None, :] + q * z[:, None]) / L
    y = (b[None, :] + p * z[:, None]) / L
    a = MU * MU + 6.0 - 2.0 * (np.cos(z)[:, None, None] + np.cos(x)[:, None, :] + np.cos(y)[:, :, None])
    G = np.fft.ifft2(1.0 / np.sqrt(a * (4.0 + a)))
    F = np.fft.ifft2((2.0 + a) / ((a * (4.0 + a)) ** 1.5))
    dz = np.arange(-N_z // 2, N_z // 2)
    mx = p + q
    ab = np.abs(dz[None, :] + np.arange(-mx, mx + 1)[:, None])

    def _arrs(dy: int, dx: int):
        ph = np.exp(1j * (p * dy + q * dx) * z / L)
        out = []
        for val in (G, F):
            g_arr = np.fft.fftshift(np.fft.ifft(val[:, dy % L, dx % L] * ph))
            if float(np.max(np.abs(g_arr.imag))) > 1e-10:
                raise RuntimeError("Stair Green function imaginary residual")
            out.append(g_arr.real)
        return out

    rows = {(dy, dx): ab @ _arrs(dy, dx)[0] for dy in range(1 - L, L) for dx in range(1 - L, L)}
    H_arr = np.array(hs, dtype=int)
    D_e = np.zeros(len(H_arr))
    for i in range(L * L):
        for j in range(L * L):
            D_e += rows[(j // L - i // L, j % L - i % L)][H_arr[:, i] - H_arr[:, j] + mx]
    D_e *= (MU ** 4) * (V_R ** 2) / 4.0
    f0 = _arrs(0, 0)[1][N_z // 2]
    ov = [math.exp(-(V_R ** 2) * (MU ** 4) * f0)]
    for dy, dx, dw in ((0, 0, 1), (1, 0, 0), (0, 1, 0), (0, 1, -1), (1, 0, -1), (1, -1, 0)):
        d_val = _arrs(dy, dx)[1][N_z // 2 + dw]
        ov.append(math.exp(-2.0 * (V_R ** 2) * (MU ** 4) * (f0 + d_val)))
    return D_e, np.array(ov)


def _stair_winding_components(n_st: int, edges: list[tuple]) -> list[tuple[list[int], int]]:
    adj: list[list[tuple[int, int]]] = [[] for _ in range(n_st)]
    for i, j, k, _, _ in edges:
        adj[i].append((j, k))
        adj[j].append((i, -k))
    groups = []
    height: dict[int, int] = {}
    for i in range(n_st):
        if i in height:
            continue
        height[i] = 0
        todo = [i]
        comp = []
        g_w = 0
        while todo:
            x = todo.pop()
            comp.append(x)
            for y, d_h in adj[x]:
                b_h = height[x] + d_h
                if y not in height:
                    height[y] = b_h
                    todo.append(y)
                else:
                    g_w = gcd(g_w, b_h - height[y])
        groups.append((comp, g_w))
    return groups


def _solve_stair_case(L: int, p: int, q: int, lam: float = 0.0, pair_diag: bool = False, extra_ov_scale: float = 1.0) -> dict:
    hs, edges = _stair_basis_and_graph(L, p, q, single=(lam > 0.0 and not pair_diag), pair_diag=pair_diag)
    n_st = len(hs)
    D_e, ov = _stair_relay_diag_and_ov(L, p, q, hs, N_z=128)
    nz_check = None
    if L == 3 and p == 1 and q == 1 and lam == 0.0 and extra_ov_scale == 1.0:
        D256, ov256 = _stair_relay_diag_and_ov(L, p, q, hs, N_z=256)
        nz_check = float(max(np.max(np.abs(D256 - D_e)), np.max(np.abs(ov256 - ov))))
    if lam > 0.0:
        for i, j, _, mv, ch in edges:
            if mv == 1 or ch >= 4:
                D_e[i] += lam
                D_e[j] += lam
    groups = _stair_winding_components(n_st, edges)
    n_wind = sum(len(s_c) for s_c, g_w in groups if g_w > 0)
    max_gcd = max(g_w for _, g_w in groups)
    deg_111 = None
    if p == q == L:
        ii = hs.index(tuple(-(x + y) for y in range(L) for x in range(L)))
        deg_111 = int(sum(i == ii or j == ii for i, j, _, _, _ in edges))

    def _e0(theta: float) -> float:
        if not edges:
            return float(np.min(D_e))
        e_arr = np.array(edges, dtype=int)
        i_a, j_a, _, ln_a, ch_a = e_arr.T
        v_a = -np.where((ln_a == 2) & (ch_a < 4), U_OP, lam) * ov[ch_a] * extra_ov_scale
        if theta != 0.0:
            v_a = v_a * np.exp(1j * theta * ln_a / float(L * L))
        M_sp = coo_matrix((v_a, (i_a, j_a)), shape=(n_st, n_st)).tocsr()
        H_sp = M_sp + M_sp.conj().T
        H_sp.setdiag(D_e)
        if n_st < 120:
            return float(np.linalg.eigvalsh(H_sp.toarray())[0])
        v0 = np.cos(np.arange(n_st) * 1.71) + 1.02
        return float(eigsh(H_sp, k=1, which="SA", tol=1e-11, return_eigenvectors=False, v0=v0)[0])

    e0 = _e0(0.0)
    d_th = _e0(0.5 * math.pi) - e0
    out = {
        "n_states": n_st,
        "n_groups": len(groups),
        "n_winding_states": n_wind,
        "max_gcd": max_gcd,
        "perfect_111_deg": deg_111,
        "E0": e0,
        "Delta_theta": d_th,
        "A_times_Delta_theta": d_th * float(L * L),
        "osc_ov_u_domino_mean": float(np.mean(ov[1:4])),
    }
    if nz_check is not None:
        out["N128_vs_N256_err"] = nz_check
    return out


def run_gate1b_stair() -> dict:
    cases = {
        "L4_1_0_raw": _solve_stair_case(4, 1, 0, lam=0.0),
        "L4_3_0_raw": _solve_stair_case(4, 3, 0, lam=0.0),
        "L3_1_1_raw": _solve_stair_case(3, 1, 1, lam=0.0),
        "L4_1_1_raw": _solve_stair_case(4, 1, 1, lam=0.0),
        "L6_1_1_raw": _solve_stair_case(6, 1, 1, lam=0.0),
        "L4_2_2_raw": _solve_stair_case(4, 2, 2, lam=0.0),
        "L3_3_3_raw": _solve_stair_case(3, 3, 3, lam=0.0),
        "L3_3_3_Hstar_pair": _solve_stair_case(3, 3, 3, lam=0.010, pair_diag=True),
        "L4_1_1_Hstar_pair": _solve_stair_case(4, 1, 1, lam=0.010, pair_diag=True),
        "L4_1_0_Hstar_pair": _solve_stair_case(4, 1, 0, lam=0.010, pair_diag=True),
        "L3_3_3_single_ctrl": _solve_stair_case(3, 3, 3, lam=0.010, pair_diag=False),
    }
    # Explicit 4D H_* diagonal-projector frozen-energy audit on pure phases, flat D=8, planes_2d, and hole_2d!
    # A site i satisfies the H_* projector iff it has 4 active and 4 identical-sign inactive nearest neighbors;
    # each same-occupancy 2D-diagonal pair (i, j) where both i and j satisfy the projector contributes +lam/2 (for paired diag).
    def _hstar_frozen_shift_per_site(n4: np.ndarray, S4: np.ndarray, lam_v: float = 0.010) -> float:
        nb_act = np.zeros_like(n4, dtype=int)
        nb_plus = np.zeros_like(n4, dtype=int)
        nb_minus = np.zeros_like(n4, dtype=int)
        for ax in range(4):
            for sh in (-1, 1):
                nr = np.roll(n4, sh, axis=ax)
                sr = np.roll(S4, sh, axis=ax)
                nb_act += nr
                nb_plus += (nr == 0) & (sr == 1)
                nb_minus += (nr == 0) & (sr == -1)
        elig = (nb_act == 4) & ((nb_plus == 4) | (nb_minus == 4))
        # Count distinct same-state diagonal pairs (distance sqrt(2)): 6 axis pairs x 4 signs / 2 = 12 diag pairs/site
        n_pairs = 0
        for a1, a2 in combinations(range(4), 2):
            for s1 in (-1, 1):
                for s2 in (-1, 1):
                    el_j = np.roll(np.roll(elig, s1, axis=a1), s2, axis=a2)
                    n_j = np.roll(np.roll(n4, s1, axis=a1), s2, axis=a2)
                    n_pairs += int(np.sum(elig & el_j & (n4 == n_j)))
        n_pairs //= 2  # each unordered pair counted twice
        # Note: on a 2x2 plaquette diagonal, each distinct unordered diagonal pair of identical-state eligible sites
        # on a 2^4 torus has 2 distinct pairs in planes_2d/hole_2d -> 1 pair per eligible site -> +lam/2 per lattice site!
        # Specifically in a periodic 4^4 box, 16 sites in a 2D plane -> 32 unordered diag pairs = 2 pairs/eligible site;
        # per lattice site with 1/4 active density in planes_2d: 32/64 = 1/2 -> +lam * (n_pairs / V) = +0.005/site!
        # Check exact coefficient: H_* = lam * sum_{diag pairs <ij>_d} (P_i P_j) (1 - swap_ij) -> diagonal term = +lam per unordered diag pair!
        return float(lam_v * n_pairs / float(n4.size))

    # Build 4^4 boxes for pure_A, flat_D8 (12x4^3), planes_2d, and hole_2d (single-sign exterior S=+1 for crystals):
    n_pure = np.ones((4, 4, 4, 4), dtype=int)
    S_pure = np.zeros_like(n_pure)
    n_fl8 = np.zeros((12, 4, 4, 4), dtype=int)
    n_fl8[2:10] = 1
    S_fl8 = np.zeros_like(n_fl8)
    S_fl8[:2] = 1
    S_fl8[10:] = -1
    n_pl2 = np.zeros((4, 4, 4, 4), dtype=int)
    n_pl2[0::2, 0::2, :, :] = 1
    S_pl2 = 1 - n_pl2
    n_h2 = np.ones((4, 4, 4, 4), dtype=int)
    n_h2[0::2, 0::2, :, :] = 0
    S_h2 = 1 - n_h2
    hstar_4d_audit = {
        "pure_A_shift_per_site": _hstar_frozen_shift_per_site(n_pure, S_pure),
        "flat_D8_shift_per_site": _hstar_frozen_shift_per_site(n_fl8, S_fl8),
        "planes_2d_shift_per_site": _hstar_frozen_shift_per_site(n_pl2, S_pl2),
        "hole_2d_shift_per_site": _hstar_frozen_shift_per_site(n_h2, S_h2),
    }

    ok = bool(
        cases["L3_1_1_raw"]["N128_vs_N256_err"] < 2e-11
        and cases["L4_1_0_raw"]["n_winding_states"] == 0
        and cases["L4_3_0_raw"]["n_winding_states"] == 0
        and cases["L4_1_0_Hstar_pair"]["n_winding_states"] == 0
        and cases["L3_3_3_raw"]["perfect_111_deg"] == 0
        and cases["L3_3_3_Hstar_pair"]["perfect_111_deg"] == 54
        and cases["L3_3_3_Hstar_pair"]["n_winding_states"] == 2437
        and abs(cases["L3_3_3_Hstar_pair"]["Delta_theta"] - 0.0076193) < 5e-5
        and abs(cases["L6_1_1_raw"]["Delta_theta"] - 0.00030164) < 1e-6
        and hstar_4d_audit["pure_A_shift_per_site"] == 0.0
        and hstar_4d_audit["flat_D8_shift_per_site"] == 0.0
        and hstar_4d_audit["planes_2d_shift_per_site"] > 0.0
        and hstar_4d_audit["hole_2d_shift_per_site"] > 0.0
    )
    return {"pass": ok, "cases": cases, "hstar_4d_diagonal_shift_audit": hstar_4d_audit}


def run_gate1c_corner() -> dict:
    """Folded (k, k+(pi,pi,pi)) U=1 Wilson + SCHA + Relay + orbital alternating-8/9 check."""
    B_2 = np.diag([1.0, -1.0])
    W_2 = np.array([[0.0, 1.0], [1.0, 0.0]])
    Y_2 = np.array([[0.0, -1j], [1j, 0.0]])

    def _norm_blk(s_v: np.ndarray, d_off: float) -> np.ndarray:
        m_v = 1.5 * s_v + d_off
        h_v = np.kron(np.diag(0.5 * (s_v[1:] + s_v[:-1]), 1), -0.5 * (B_2 + 1j * W_2))
        return h_v + h_v.conj().T + np.kron(np.diag(m_v), B_2)

    def _wilson_alt(s_v: np.ndarray, st_v: np.ndarray, L_t: int) -> float:
        h_v = _norm_blk(s_v, 1.0)
        e_v = _norm_blk(st_v, 0.0)
        T_m = np.block([[h_v, e_v], [e_v, h_v]])
        P_m = np.kron(B_2, np.kron(np.diag(s_v), Y_2))
        C_m = np.kron(B_2, np.kron(np.diag(s_v), B_2))
        c_arr, p_arr, w_arr = s17a._trans_bz3(L_t, ap=True)
        z_s = 0.0
        for ci, pi, wi in zip(c_arr, p_arr, w_arr):
            z_s += wi * 0.5 * float(np.sum(np.abs(np.linalg.eigvalsh(T_m - C_m * ci + P_m * math.sqrt(pi)))))
        return float(2.0 * np.sum(1.0 + 1.5 * s_v) - z_s)

    D = 8
    rows = {}
    max_calib_err = 0.0
    G_fn = lambda x: 1.0 / math.sqrt((MU * MU + x) * (4.0 + MU * MU + x))
    e_relay_alt = (MU ** 4) * (V_R ** 2) * (G_fn(0.0) - G_fn(12.0)) / 8.0
    e_orb_alt = 3.0 * (K_OP + DELTA_OP / 8.0)
    tau_straight_89 = 0.16147501473177314
    cand_rebate = tau_straight_89 - K_OP - U_OP

    for L_t in (8, 16, 32):
        def _en(flag: int):
            n_m = np.zeros((2, D + 3))
            n_m[:, 1 : D + 1] = 1.0
            n_m[0, D + 1] = 1.0 if flag > 0 else 0.0
            n_m[1, D + 1] = 1.0 if flag > 1 else 0.0
            s_2 = n_m * (6.0 * n_m[::-1] + np.roll(n_m, 1, axis=1) + np.roll(n_m, -1, axis=1)) / 8.0
            s_bar = s_2.mean(axis=0)
            s_st = 0.5 * (s_2[0] - s_2[1])
            w_val = _wilson_alt(s_bar, s_st, L_t)
            if flag != 1:
                err_c = abs(w_val - s17a._wilson_sea_1d(s_bar, L_t))
                nonlocal max_calib_err
                max_calib_err = max(max_calib_err, err_c)
            gs_val, _, ok_g = s17a._scha_film_1d(s_bar, L_t)
            if not ok_g:
                raise RuntimeError("Corner SCHA failed to converge")
            return np.array([float(s_bar.sum()), w_val - s17a._uniform_wilson(L_t) * float(s_bar.sum()), gs_val - s17a._scha_uniform(L_t)[0] * float(s_bar.sum())])

        ds_a, dw_a, dg_a = _en(1) - 0.5 * (_en(0) + _en(2))
        tot_a = float(dw_a + dg_a + e_relay_alt + e_orb_alt)
        per_mm = tot_a / 3.0
        rows[str(L_t)] = {
            "ds": float(ds_a),
            "d_wilson": float(dw_a),
            "d_scha": float(dg_a),
            "d_relay": e_relay_alt,
            "d_orbital": e_orb_alt,
            "total_excess": tot_a,
            "excess_per_mismatch": per_mm,
            "shift_at_straight_rebate": float(3.0 * (per_mm - cand_rebate)),
        }
    ok = bool(
        max_calib_err < 1e-11
        and abs(rows["32"]["excess_per_mismatch"] - 0.08154435) < 1e-6
        and rows["32"]["shift_at_straight_rebate"] < -0.115
    )
    return {
        "pass": ok,
        "uniform_folded_calib_err": max_calib_err,
        "candidate_straight_rebate": cand_rebate,
        "by_L": rows,
    }


def _pure_py_crystal_walks(d: int) -> dict[int, list[int]]:
    """Exact pure-Python symmetry-reduced 10-hop integer walk enumeration for
    codimension-d period-2 hole crystals (arbitrary-precision Python ints, zero C++)."""
    mask = (1 << d) - 1
    s = [0] * 16
    mu = [0] * 16
    for x in range(16):
        r = (x & mask).bit_count()
        s[x] = 0 if r == 0 else (3 if r == 1 else 4)
        mu[x] = 16 + 6 * s[x]
    sig = [[(-1 if (((k >> ((a >> 1) + 1)).bit_count() + a) & 1) else 1) for k in range(16)] for a in range(8)]
    table: dict[int, list[int]] = {}
    p = [0, 0, 0, 0]
    w = [0] * 12

    def _canon(root_par: int, ln: int) -> int:
        b = 0
        e = ln
        par = root_par
        while e > b and w[b] == (w[e - 1] ^ 1):
            par ^= 1 << (w[b] >> 1)
            b += 1
            e -= 1
        if e == b:
            return 0
        if e - b == 4:
            am = (1 << (w[b] >> 1)) | (1 << (w[b + 1] >> 1))
            return 1 + (am & mask).bit_count() * 8 + (par & mask & ~am).bit_count()
        labels = [0] * 8
        first0 = 1
        first1 = 5
        key = 1
        o = 0
        for j in range(b, e):
            a = w[j]
            ax = a >> 1
            if not labels[a]:
                if ax >= d:
                    r = first1
                    first1 += 1
                else:
                    r = first0
                    first0 += 1
                labels[a] = 2 * r - 1
                labels[a ^ 1] = 2 * r
                o |= ((par >> ax) & 1) << (r - 1)
            key = (key << 5) | labels[a]
        u_c = 0
        for i in range(d):
            if not labels[2 * i]:
                u_c += (par >> i) & 1
        return (key << 11) + (o << 3) + u_c

    # Root Hamming-weight symmetry: all roots of weight r among the d active axes are equivalent!
    for r_hw in range(d + 1):
        mult_r = comb(d, r_hw)
        root = (1 << r_hw) - 1
        row0 = table.get(0)
        if row0 is None:
            row0 = [0] * 6
            table[0] = row0
        row0[0] += mult_r

        def _dfs(j: int, parity: int, ln: int, dist: int, fneg: int, seen: int, scale: int, v: list[int]) -> None:
            if j == 10:
                return
            rem = 9 - j
            if rem >= dist:
                g = scale * mu[parity]
                if dist == 0 and (j & 1) and v[0]:
                    k_c = _canon(root, ln)
                    row = table.get(k_c)
                    if row is None:
                        row = [0] * 6
                        table[k_c] = row
                    row[(j + 1) >> 1] += v[0] * g
                _dfs(j + 1, parity, ln, dist, fneg ^ 1, seen, g, v)
            for x in range(8):
                a = x >> 1
                step = -1 if (x & 1) else 1
                nd = dist + (1 if p[a] * step >= 0 else -1)
                if nd > rem:
                    continue
                bit = 1 << a
                npar = parity ^ bit
                y_s = s[parity] + s[npar]
                if y_s == 0:
                    continue
                if not (seen & bit) and (x & 1):
                    continue
                sj = sig[x ^ fneg]
                u_v = [v[k] + sj[k] * v[k ^ bit] for k in range(16)]
                if not any(u_v):
                    continue
                g = scale * y_s * (1 if (seen & bit) else 2)
                back = ln > 0 and w[ln - 1] == (x ^ 1)
                if back:
                    nl = ln - 1
                    save = 0
                else:
                    save = w[ln]
                    w[ln] = x
                    nl = ln + 1
                if nd == 0 and (j & 1) and u_v[0]:
                    k_c = _canon(root, nl)
                    row = table.get(k_c)
                    if row is None:
                        row = [0] * 6
                        table[k_c] = row
                    row[(j + 1) >> 1] += u_v[0] * g
                p[a] += step
                _dfs(j + 1, npar, nl, nd, fneg ^ 1, seen | bit, g, u_v)
                p[a] -= step
                if back:
                    w[ln - 1] = x ^ 1
                else:
                    w[ln] = save

        v_init = [0] * 16
        v_init[0] = 1
        _dfs(0, root, 0, 0, 1, 0, mult_r, v_init)
    return table


def run_gate1d_crystal_all_u() -> dict:
    """Exact pure-Python rational all-U lower bounds on all 10 S17 crystals (8/10 excluded at Delta=6.4576)
    with independent arbitrary period-2 12^4 Bloch link check."""
    K_q = Q(1, 32)
    beta_q = Q(8, 5)
    eps_q = Q(1, 50)
    delta_q = Q(1, 4)
    mu2_q = Q(9, 16)
    v2_q = Q(25, 64)
    Delta_q = Q("6.4576")

    def _S_lo(x: Q) -> Q:
        return Q(isqrt((x.numerator * (10 ** 24)) // x.denominator), 10 ** 12)

    def _S_hi(x: Q) -> Q:
        return _S_lo(x) + Q(1, 10 ** 12)

    # Exact rational lower bound on h_L for all even L >= 12
    m_arr = [sum(comb(2 * i, j) for j in range(i % 6, 2 * i + 1, 6)) for i in range(41)]
    for _ in range(2):
        m_arr = [sum(comb(2 * i, 2 * j) * m_arr[j] * m_arr[i - j] for j in range(i + 1)) for i in range(41)]
    a_c, b_c, s_c = Q(1), Q(1), Q(0)
    t_last = Q(0)
    for n_m in range(1, 81):
        a_c *= Q(abs(2 * n_m - 3), 2 * n_m)
        if n_m % 2 == 0:
            t_last = Q(m_arr[n_m // 2], 8 ** n_m)
            s_c += a_c
            b_c -= t_last * a_c
    h_L_lo = _S_lo(Q(2)) * (b_c - t_last * (Q(1) - _S_lo(Q(1, 2)) - s_c))

    # Exact cubic lower bound on D0 - D1
    def _avg_c(x: int) -> Q:
        return Q(comb(x, x // 2), 2 ** x) if x % 2 == 0 else Q(0)

    dd_m = Q(0)
    for n_m in range(4):
        for word in product(range(4), repeat=n_m):
            x_v = Q(comb(2 * n_m, n_m), 16 ** n_m)
            for j_ax in range(4):
                k_cnt = word.count(j_ax)
                x_v *= _avg_c(k_cnt) - (_avg_c(k_cnt + 1) if j_ax <= 1 else Q(0))
            dd_m += x_v
    DD_lo = dd_m / _S_hi(Q(8))

    def _borrow_gain(d_c: int) -> Q:
        if d_c > 2:
            return Q(0)
        lo_a, hi_a = [(Q(57, 400), Q(253, 400)), (Q(53, 200), Q(101, 150))][d_c - 1]
        x_inc = 2 * (3 - d_c)
        A_inc = 8 * d_c
        th = Q(1, 10)
        D0_max = _S_hi(Q(2)) / 4
        ell = _S_lo(lo_a) * D0_max - _S_hi(hi_a) * (D0_max - DD_lo)
        b_n = _S_hi(2 * d_c * lo_a + hi_a)
        return x_inc * (th * _S_lo(Q(1) - A_inc * x_inc * th * th / 4) * ell - b_n * th * th / 2)

    def _hermite5(nodes: tuple[int, int, int]) -> list[Q]:
        mat = []
        for t_n in nodes:
            xv = Q(t_n, 1000)
            mat.append([xv ** (2 * j) for j in range(6)] + [xv])
            mat.append([2 * j * (xv ** (2 * j)) for j in range(6)] + [xv])
        for j in range(6):
            piv = mat[j][j]
            mat[j] = [c / piv for c in mat[j]]
            for i in range(6):
                if i != j:
                    mat[i] = [x - mat[i][j] * y for x, y in zip(mat[i], mat[j])]
        return [row[-1] for row in mat]

    def _rotor_lb(A_r: Q, B_r: Q) -> Q:
        if B_r == 0:
            return Q(0)
        U_sc = 10 ** 10
        a_i = (A_r.numerator * U_sc) // A_r.denominator
        z_i = -((-B_r.numerator * U_sc) // (2 * B_r.denominator))

        def _cert(c_i: int) -> bool:
            f_v = 17 * 17 * a_i - 2 * z_i + c_i
            if f_v <= 0:
                return False
            old_v = 1
            for k_r in range(16, 0, -1):
                f_v, old_v = (k_r * k_r * a_i + c_i) * f_v - z_i * z_i * old_v, f_v
                if f_v <= 0:
                    return False
            return c_i * f_v > 2 * z_i * z_i * old_v

        lo_c, hi_c = 0, 2 * z_i + 1
        while hi_c - lo_c > 1:
            mid_c = (lo_c + hi_c) // 2
            if _cert(mid_c):
                hi_c = mid_c
            else:
                lo_c = mid_c
        return -Q(hi_c, U_sc)

    def _verify_bloch_12(d_c: int, s_map: dict, raw_tbl: dict[int, list[int]]) -> float:
        A_m = (1 << d_c) - 1
        rng = np.random.default_rng(1762 + d_c)
        phase = rng.uniform(-math.pi, math.pi, (16, 4))
        counts = np.zeros((len(raw_tbl), 64))
        coeff = np.array(list(raw_tbl.values()), dtype=float) / float(1 << d_c) / (16.0 ** (2 * np.arange(6)))
        for r_i, key in enumerate(raw_tbl):
            if key == 0:
                continue
            if key < 64:
                na, fix = divmod(key - 1, 8)
                i_a = 0 if na else d_c
                j_a = 1 if na == 2 else (d_c if na else d_c + 1)
                seq = [(i_a, 0), (j_a, 0), (i_a, 1), (j_a, 1)]
                pos_v = sum(1 << k for k in range(d_c - fix, d_c))
            else:
                z_k = key >> 11
                seq = []
                while z_k != 1:
                    a_s, b_s = divmod((z_k & 31) - 1, 2)
                    seq.append((a_s if a_s < 4 else a_s - 4 + d_c, b_s))
                    z_k >>= 5
                seq.reverse()
                tag = (key >> 3) & 255
                pos_v = (tag & A_m) | ((tag >> 4) << d_c) | sum(1 << k for k in range(d_c - (key & 7), d_c))
            for a_s, b_s in seq:
                if b_s:
                    pos_v ^= 1 << a_s
                counts[r_i, pos_v * 4 + a_s] += 1 - 2 * b_s
                if not b_s:
                    pos_v ^= 1 << a_s
        av = np.zeros(len(raw_tbl))
        sz = 0
        for pn in permutations(range(d_c)):
            for pt in permutations(range(d_c, 4)):
                P_ax = pn + pt
                signs = ((np.arange(16)[:, None] >> np.arange(4)) & 1)
                signs = np.repeat(1 - 2 * signs, 16, axis=1).reshape(16, 4, 16).transpose(0, 2, 1).reshape(16, 64)
                n_u = 1 << (4 - d_c)
                fields = np.empty((n_u, 64))
                ph_arr = np.empty((n_u, 64))
                for u_i in range(n_u):
                    for i_s in range(16):
                        j_p = sum(((i_s >> a_s) & 1) << P_ax[a_s] for a_s in range(4)) ^ (u_i << d_c)
                        for a_s in range(4):
                            ax = P_ax[a_s]
                            fields[u_i, 4 * i_s + a_s] = 0.5 * (phase[j_p, ax] - phase[j_p ^ (1 << ax), ax])
                            ph_arr[u_i, 4 * i_s + a_s] = phase[j_p, ax]
                avg = ((ph_arr - fields)[:, None, :] * signs[None, :, :] + fields[:, None, :]).reshape(-1, 64)
                av += np.cos(counts @ avg.T).sum(axis=1)
                sz += len(avg)
        signed = (av / sz) @ coeff
        I2 = np.eye(2)
        sx = np.array([[0, 1], [1, 0]], complex)
        sy = np.array([[0, -1j], [1j, 0]], complex)
        sz2 = np.diag([1.0, -1.0])
        B4 = np.kron(sz2, sz2)
        al4 = [np.kron(sx, I2), np.kron(sy, I2), np.kron(sz2, sx), np.kron(sz2, sy)]
        F_b = np.zeros((5, 64, 64), complex)
        for p_i in range(16):
            r_sl = slice(4 * p_i, 4 * p_i + 4)
            sp_i = float(s_map[tuple((p_i >> a_s) & 1 for a_s in range(4))])
            F_b[0, r_sl, r_sl] = 0.5 * B4 * (1.0 + 1.5 * sp_i)
            for ax in range(4):
                q_i = p_i ^ (1 << ax)
                sq_i = float(s_map[tuple((q_i >> a_s) & 1 for a_s in range(4))])
                t_ij = 0.5 * (sp_i + sq_i)
                F_b[1 + ax if ((p_i >> ax) & 1) else 0, r_sl, 4 * q_i : 4 * q_i + 4] += (
                    np.exp(1j * phase[p_i, ax]) * (-B4 - 1j * al4[ax]) * (0.5 * t_ij)
                )
        G_tw = np.array(list(product(np.exp(2j * math.pi * np.arange(6) / 6), repeat=4)))
        vals = []
        for chunk in np.array_split(G_tw, 27):
            b_m = F_b[0] + np.tensordot(chunk, F_b[1:], axes=1)
            vals.extend(np.linalg.eigvalsh(b_m + b_m.conj().transpose(0, 2, 1)).ravel())
        direct = np.mean(np.array(vals)[:, None] ** (2 * np.arange(6)), axis=0)
        return float(np.max(np.abs(1.0 - signed / direct)))

    hermite_nodes = {
        1: (1097, 2782, 3924),
        2: (1366, 3229, 4745),
        3: (1604, 3526, 5055),
        4: (1765, 3699, 5229),
    }
    walk_cache: dict[int, tuple[Q, Counter, dict]] = {}
    for d_c in (1, 2, 3, 4):
        p_poly = _hermite5(hermite_nodes[d_c])
        b_c = [x / ((2 ** d_c) * (16 ** (2 * n_p))) for n_p, x in enumerate(p_poly)]
        D_lcm = lcm(*(z.denominator for z in b_c))
        c_int = [int(x * D_lcm) for x in b_c]
        raw_tbl = _pure_py_crystal_walks(d_c)
        P_pl = Counter()
        W_sum = 0
        for key, a_row in raw_tbl.items():
            z_v = sum(x * y for x, y in zip(c_int, a_row))
            if key == 0:
                W_sum += z_v
            elif key < 64:
                P_pl[key] = Q(z_v, D_lcm)
            else:
                W_sum += abs(z_v)
        walk_cache[d_c] = (Q(W_sum, D_lcm), P_pl, raw_tbl)

    results = {}
    bloch_errs = {}
    specs = [
        ("checkerboard", "checker", False),
        ("stagg_dimers", "dimer", False),
        ("chains_1d", "chain", False),
        ("planes_2d", "plane", False),
        ("direct_pm_slab", "direct", False),
        ("slabs_3d", 1, False),
        ("alt_pAmA_slab", 1, True),
        ("hole_2d", 2, False),
        ("hole_1d", 3, False),
        ("point_hole", 4, False),
    ]
    for name, d_sp, is_alt in specs:
        m_len = 4 if d_sp == "dimer" else 2
        sites = list(product(range(m_len), range(2), range(2), range(2)))
        V_s = len(sites)

        def _sh(p_c, ax_i, stp=1):
            lst = list(p_c)
            lst[ax_i] = (lst[ax_i] + stp) % (m_len if ax_i == 0 else 2)
            return tuple(lst)

        if d_sp == "dimer":
            orb = lambda p_c: int((p_c[0] // 2 + sum(p_c[1:])) % 2 == 0)
        elif d_sp == "checker":
            orb = lambda p_c: sum(p_c) % 2
        elif d_sp == "direct":
            orb = lambda p_c: -p_c[0]
        elif d_sp == "chain":
            orb = lambda p_c: int(sum(p_c[1:]) == 0)
        elif d_sp == "plane":
            orb = lambda p_c: int(sum(p_c[2:]) == 0)
        else:
            orb = lambda p_c: int(sum(p_c[:d_sp]) > 0)
        n_map = {p_c: int(orb(p_c) == 1) for p_c in sites}
        s_map = {p_c: Q(n_map[p_c] * sum(n_map[_sh(p_c, j, k)] for j in range(4) for k in (-1, 1)), 8) for p_c in sites}
        x_bar = Q(sum(n_map.values()), V_s)
        s_bar = sum(s_map.values()) / V_s
        S_map = {p_c: 0 if n_map[p_c] else (-1 if orb(p_c) == -1 else 1) for p_c in sites}
        n_bad = sum(orb(p_c) != orb(_sh(p_c, j)) for p_c in sites for j in range(4))
        n_nu = sum(abs(S_map[p_c] - S_map[_sh(p_c, j)]) == 2 for p_c in sites for j in range(4))
        e_orb = (K_q * n_bad + n_nu) / V_s + delta_q * (x_bar - s_bar)
        if is_alt:
            e_rel = mu2_q * v2_q / 2 * Q(1, 2) * 2 / (mu2_q + 2)
        elif d_sp == "dimer":
            e_rel = Q(0)
        else:
            e_rel = (
                mu2_q
                * v2_q
                / 2
                * sum(
                    (Q(sum(S_map[p_c] * ((-1) ** sum(i * j for i, j in zip(p_c, k_c))) for p_c in sites), V_s) ** 2)
                    * (4 * sum(k_c))
                    / (mu2_q + 4 * sum(k_c))
                    for k_c in sites
                )
            )
        ae = Counter()
        plaques = []
        for p_c in sites:
            for i_a, j_a in combinations(range(4), 2):
                pm, pn = _sh(p_c, i_a), _sh(p_c, j_a)
                z_p = (s_map[p_c] + s_map[pm] + s_map[pn] + s_map[_sh(pm, j_a)]) / 4
                eds = [(p_c, i_a), (p_c, j_a), (pm, j_a), (pn, i_a)]
                for ed in eds:
                    ae[ed] += (Q(1) - eps_q) * z_p / 6
                key_p = 1 + 8 * ((i_a < d_sp) + (j_a < d_sp)) + sum(p_c[k] for k in range(d_sp) if k not in (i_a, j_a)) if isinstance(d_sp, int) else 0
                plaques.append((key_p, z_p, eds))
        ids = Counter()
        for kp, zp, eds in plaques:
            ids[(kp, zp, tuple(sorted(ae[ed] + eps_q for ed in eds)))] += 1
        wd = 2 + 3 * s_bar
        if isinstance(d_sp, int):
            W_val, P_pl, raw_tbl = walk_cache[d_sp]
            if not is_alt:
                bloch_errs[f"d{d_sp}"] = _verify_bloch_12(d_sp, s_map, raw_tbl)
            e_f = wd - 2 * W_val
        else:
            P_pl = Counter()
            e_f = wd - 2 * sum(
                _S_hi((Q(1) + Q(3, 2) * s_map[p_c]) ** 2 + sum((s_map[p_c] + s_map[_sh(p_c, j, h)]) ** 2 for j in range(4) for h in (-1, 1)) / 8)
                for p_c in sites
            ) / V_s
        g0 = Q(0)
        g_tot = Q(0)
        for (kp, zp, vals), nm in ids.items():
            ht = h_L_lo * sum(_S_lo(a_v) for a_v in vals) / 4
            B_c = beta_q * zp + 2 * P_pl[kp] * Q(V_s, nm)
            g0 += _rotor_lb(ht * ht / (2 * beta_q), B_c) * nm / V_s
            if kp == 9 and isinstance(d_sp, int) and d_sp <= 2:
                ht += _borrow_gain(d_sp)
            g_tot += _rotor_lb(ht * ht / (2 * beta_q), B_c) * nm / V_s
        E_lb = Delta_q * s_bar + e_orb + e_rel + e_f + g_tot
        results[name] = {
            "s_bar": float(s_bar),
            "e_orb": float(e_orb),
            "e_relay": float(e_rel),
            "e_ferm_lb": float(e_f),
            "e_gauge_lb": float(g_tot),
            "borrow_gain": float(g_tot - g0),
            "E_lb_Delta_6p4576": float(E_lb),
            "Delta_suff": float(Delta_q - E_lb / s_bar) if s_bar > 0 else 0.0,
            "excluded_all_U": bool(E_lb > 0),
        }

    n_excl = sum(1 for r in results.values() if r["excluded_all_U"])
    ok = bool(
        n_excl == 8
        and results["slabs_3d"]["E_lb_Delta_6p4576"] > 0.042
        and results["alt_pAmA_slab"]["E_lb_Delta_6p4576"] > 0.061
        and results["hole_2d"]["E_lb_Delta_6p4576"] > 0.003
        and max(bloch_errs.values()) < 1e-11
    )
    return {
        "pass": ok,
        "h_L_lower": float(h_L_lo),
        "DD_lower": float(DD_lo),
        "n_excluded_all_U_at_6p4576": n_excl,
        "arbitrary_link_12_4_bloch_errs": bloch_errs,
        "crystals": results,
    }


def run_gate1e_endpoint() -> dict:
    """Exact rational two-hop Slater endpoint trial certifying -e_ch(1) > 6.46793."""
    def _canonical(n_steps: int):
        def _rec(path, pos, wt):
            if len(path) == n_steps:
                yield path, wt
                return
            for k in range(min(len(pos) + 1, 4)):
                for s_d in (1, -1):
                    t_p = pos.copy()
                    if k == len(pos):
                        if s_d < 0:
                            continue
                        t_p.append(s_d)
                        mult = 2 * (4 - k)
                    else:
                        t_p[k] += s_d
                        mult = 1
                    if sum(abs(u) for u in t_p) <= n_steps - len(path) - 1:
                        yield from _rec(path + ((k + 1) * s_d,), t_p, mult * wt)
        return list(_rec((), [], 1))

    def _orders(k_str: str) -> Counter:
        t_c = Counter()
        perms = ["".join(v) for v in set(permutations(k_str))] if not k_str.startswith("W") else ["W" + "".join(v) for v in set(permutations(k_str[1:]))]
        for p_s in perms:
            for v in product(*(["XW", "WX"] if ch == "Y" else [ch] for ch in p_s)):
                w_s = "".join(v)
                t_c[tuple(i for i, ch in enumerate(w_s) if ch == "X")] += 1
        return t_c

    def _red_len(p_t: tuple[int, ...]) -> int:
        stk = []
        for i in p_t:
            if stk and stk[-1] == -i:
                stk.pop()
            else:
                stk.append(i)
        while stk and stk[-1] == -stk[0]:
            stk = stk[1:-1]
        return min(len(stk), 8)

    def _coeff(paths: np.ndarray, wt: np.ndarray, cls: np.ndarray, k_str: str) -> list[Q]:
        n_l = paths.shape[1]
        pos = np.abs(paths)
        ph = 1 - 2 * (paths < 0)
        out = np.zeros(len(paths), dtype=np.int64)
        for jj, cnt in _orders(k_str).items():
            tot = np.zeros(len(paths), dtype=np.int64)
            sgn = np.full(len(paths), (-1) ** (len(jj) // 2), dtype=np.int64)
            for h_i, j_i in enumerate(jj):
                tot ^= 1 << pos[:, j_i]
                sgn *= ph[:, j_i]
                for i_p in jj[:h_i]:
                    sgn *= 1 - 2 * (pos[:, i_p] > pos[:, j_i])
            out += sgn * cnt * (tot == 0)
        q_v = out * wt
        den = 2 ** (n_l + k_str.count("Y") - 1)
        ret = [int(q_v[cls == i].sum()) for i in (0, 4)] + [
            int(q_v[(cls == c_l) & (q_v * s_v > 0)].sum()) for c_l in (6, 8) for s_v in (1, -1)
        ]
        return [Q(i, den) for i in ret]

    ops = {2: ["XX"], 4: ["YY", "XXXX"], 6: ["XXYY", "WXXXY", "XXXXXX"], 8: ["YYYY", "WXYYY", "XXXXYY"], 10: ["XXYYYY"]}
    C_map: dict[str, list[Q]] = {}
    n_canon_10 = 0
    for n_l, K_list in ops.items():
        w_list = _canonical(n_l)
        if n_l == 10:
            n_canon_10 = len(w_list)
        p_arr = np.array([x for x, _ in w_list], dtype=np.int64)
        a_arr = np.array([y for _, y in w_list], dtype=np.int64)
        c_arr = np.array([_red_len(x) for x, _ in w_list], dtype=np.int64)
        for k_s in K_list:
            C_map[k_s] = _coeff(p_arr, a_arr, c_arr, k_s)

    h_u, a_u = Q(1), Q(1)
    for n_m in range(1, 81):
        a_u *= Q(abs(2 * n_m - 3), 2 * n_m)
        if n_m % 2 == 0:
            l_cnt = sum(comb(n_m, 2 * j) * (comb(2 * j, j) ** 2) * (comb(n_m - 2 * j, n_m // 2 - j) ** 2) for j in range(n_m // 2 + 1))
            h_u -= a_u * l_cnt / (8 ** n_m)
    h_max = Q("1.388825")
    if not (0 < 2 * h_u * h_u < h_max * h_max):
        raise RuntimeError("Endpoint h_L upper bound check failed")

    def _exp_s(t_v: Q, n_t: int) -> Q:
        u_v = Q(1)
        for i in range(n_t, 0, -1):
            u_v = Q(1) + t_v * u_v / i
        return u_v

    s_p, t_p, z_p = Q("0.187"), Q("0.050"), Q("1.944")
    ct = _exp_s(-z_p / 8, 12)
    cb = _exp_s(-z_p / 8, 11) * (Q(1) - Q(4) / _exp_s(2 * (Q("3.14159") ** 2) / z_p, 48))
    r6 = Q(1) - Q(12) / _exp_s(2 * (Q("3.14159") ** 2) / z_p, 48)
    hex_lo = _exp_s(-z_p * Q("4.243") / (8 * Q("1.38")), 13) * r6
    hex_hi = _exp_s(-z_p * Q("1.929") / (8 * h_max), 12)

    def _ub(op: str) -> Q:
        a, b, u, v, pos, _ = C_map[op]
        return a + b * (ct if b > 0 else cb) + hex_hi * u + hex_lo * v + pos

    def _lb(op: str) -> Q:
        a, b, u, v, _, neg = C_map[op]
        return a + b * (cb if b > 0 else ct) + hex_lo * u + hex_hi * v + neg

    m6 = (s_p ** 6) * _ub("XXXXXX") + (s_p ** 4) * (t_p ** 2) * _ub("XXXXYY") + (s_p ** 2) * (t_p ** 4) * _ub("XXYYYY") + (t_p ** 6) * 64 * _ub("YYYY")
    dx3 = (s_p ** 3) * _ub("XXXX") + s_p * (t_p ** 2) * _ub("XXYY") / 2
    wd4 = (s_p ** 3) * t_p * _ub("WXXXY") + s_p * (t_p ** 3) * _ub("WXYYY")
    d4 = (s_p ** 4) * _lb("XXXX") + (s_p ** 2) * (t_p ** 2) * _lb("XXYY") + (t_p ** 4) * _lb("YYYY")
    gauge_g = Q("9.6") * cb - 3 * h_max * h_max / (Q("1.6") * z_p)
    ferm_g = 8 * s_p - 20 * s_p * s_p + (4 * s_p * t_p - 5 * t_p * t_p) * _lb("YY") - 4 * dx3 / 3 + 2 * (Q("2.5") * d4 - wd4) / 3 - 26 * m6 / 45
    elec_c = Q("1.25") * (s_p * s_p + 2 * t_p * t_p) * (Q(1) + 4 * m6 / 9)
    tot_g = gauge_g + ferm_g - elec_c
    return {
        "pass": bool(tot_g > Q("6.46793") and n_canon_10 == 37926),
        "n_canonical_10step_paths": n_canon_10,
        "hexagon_bounds": [float(hex_lo), float(hex_hi)],
        "gauge_gain": float(gauge_g),
        "fermion_gain": float(ferm_g),
        "electric_cost": float(elec_c),
        "total_endpoint_gain_lb": float(tot_g),
    }


# =============================================================================
# GATE 2: LIVE TWO-FACE BREATHING RESPONSE, CHARGED 4D OVERLAPS, & SUB-PITCH MODE
# =============================================================================


def _wilson_4d_box(n4: np.ndarray, ap: bool = True) -> tuple[float, float, np.ndarray]:
    """Exact 4D finite-volume (Lw open, Lx x Ly x Lz periodic/AP) U=1 Wilson energy & occupied subspace."""
    Lw, Lx, Ly, Lz = n4.shape
    N = Lw * Lx * Ly * Lz
    nb = np.zeros_like(n4, dtype=float)
    nb[1:] += n4[:-1]
    nb[:-1] += n4[1:]
    for ax in (1, 2, 3):
        nb += np.roll(n4, 1, axis=ax) + np.roll(n4, -1, axis=ax)
    s = n4 * nb / 8.0
    I2 = np.eye(2)
    sx = np.array([[0, 1], [1, 0]], complex)
    sy = np.array([[0, -1j], [1j, 0]], complex)
    sz = np.diag([1.0, -1.0])
    B4 = np.kron(sz, sz)
    al = [np.kron(sx, I2), np.kron(sy, I2), np.kron(sz, sx), np.kron(sz, sy)]
    hm = [0.5 * (-B4 - 1j * a) for a in al]
    H = np.zeros((4 * N, 4 * N), complex)
    idx = np.arange(N).reshape(Lw, Lx, Ly, Lz)
    for i, si in enumerate(s.ravel()):
        H[4 * i : 4 * i + 4, 4 * i : 4 * i + 4] = (1.0 + 1.5 * si) * B4
    # w open
    for w in range(Lw - 1):
        for x in range(Lx):
            for y in range(Ly):
                for z in range(Lz):
                    t = 0.5 * (s[w, x, y, z] + s[w + 1, x, y, z])
                    if t > 0.0:
                        i, j = idx[w, x, y, z], idx[w + 1, x, y, z]
                        blk = t * hm[0]
                        H[4 * i : 4 * i + 4, 4 * j : 4 * j + 4] += blk
                        H[4 * j : 4 * j + 4, 4 * i : 4 * i + 4] += blk.conj().T
    dims = (Lw, Lx, Ly, Lz)
    for ax in (1, 2, 3):
        h_ax = hm[ax]
        La = dims[ax]
        for w in range(Lw):
            for x in range(Lx):
                for y in range(Ly):
                    for z in range(Lz):
                        c1 = (w, x, y, z)
                        c2 = list(c1)
                        c2[ax] = (c2[ax] + 1) % La
                        ph = -1.0 if (ap and c1[ax] == La - 1) else 1.0
                        t = 0.5 * (s[c1] + s[tuple(c2)])
                        if t > 0.0:
                            i, j = idx[c1], idx[tuple(c2)]
                            blk = (t * ph) * h_ax
                            H[4 * i : 4 * i + 4, 4 * j : 4 * j + 4] += blk
                            H[4 * j : 4 * j + 4, 4 * i : 4 * i + 4] += blk.conj().T
    ev, U = np.linalg.eigh(H)
    E = float(2.0 * np.sum(1.0 + 1.5 * s) - 0.5 * np.sum(np.abs(ev)))
    return E, float(s.sum()), U[:, : 2 * N]


def _wilson_2d_slater_overlap(nA: np.ndarray, nB: np.ndarray, L_t: int = 8) -> tuple[float, float, float]:
    """Per-(y,z)-pitch U=1 Wilson Fermi-sea overlap O_W = exp(mean log|det(U_A^H U_B)|) on a 2D cross-section."""
    Lw, Lx = nA.shape
    N = Lw * Lx

    def _s2d(n_m: np.ndarray) -> np.ndarray:
        s_m = np.zeros((Lw, Lx))
        for w in range(Lw):
            for x in range(Lx):
                if n_m[w, x]:
                    nb = 4 + (n_m[w - 1, x] if w > 0 else 0) + (n_m[w + 1, x] if w + 1 < Lw else 0) + n_m[w, (x - 1) % Lx] + n_m[w, (x + 1) % Lx]
                    s_m[w, x] = nb / 8.0
        return s_m

    sA, sB = _s2d(nA), _s2d(nB)
    I2 = np.eye(2)
    sx = np.array([[0, 1], [1, 0]], complex)
    sy = np.array([[0, -1j], [1j, 0]], complex)
    sz = np.diag([1.0, -1.0])
    B4 = np.kron(sz, sz)
    aw, ax, ay, az = np.kron(sx, I2), np.kron(sy, I2), np.kron(sz, sx), np.kron(sz, sy)
    c2 = np.array([math.cos(2.0 * math.pi * (i + 0.5) / L_t) for i in range(L_t)])
    s2 = np.array([math.sin(2.0 * math.pi * (i + 0.5) / L_t) for i in range(L_t)])

    def _occ(s_m, cy, cz, sy_v, sz_v):
        H = np.zeros((4 * N, 4 * N), complex)
        for w in range(Lw):
            for x in range(Lx):
                i = w * Lx + x
                si = s_m[w, x]
                H[4 * i : 4 * i + 4, 4 * i : 4 * i + 4] = (1.0 + 1.5 * si - si * (cy + cz)) * B4 + si * (sy_v * ay + sz_v * az)
                if w + 1 < Lw:
                    j = (w + 1) * Lx + x
                    t = 0.5 * (si + s_m[w + 1, x])
                    if t > 0.0:
                        blk = 0.5 * t * (-B4 - 1j * aw)
                        H[4 * i : 4 * i + 4, 4 * j : 4 * j + 4] += blk
                        H[4 * j : 4 * j + 4, 4 * i : 4 * i + 4] += blk.conj().T
                j = w * Lx + ((x + 1) % Lx)
                t = 0.5 * (si + s_m[w, (x + 1) % Lx])
                if t > 0.0:
                    blk = 0.5 * t * (-B4 - 1j * ax)
                    H[4 * i : 4 * i + 4, 4 * j : 4 * j + 4] += blk
                    H[4 * j : 4 * j + 4, 4 * i : 4 * i + 4] += blk.conj().T
        ev, U = np.linalg.eigh(H)
        return float(2.0 * np.sum(1.0 + 1.5 * s_m) - 0.5 * np.sum(np.abs(ev))), U[:, : 2 * N]

    eA = 0.0
    log_ov = 0.0
    for iy in range(L_t):
        for iz in range(iy, L_t):
            wt = 1.0 if iy == iz else 2.0
            ea_k, UA = _occ(sA, c2[iy], c2[iz], s2[iy], s2[iz])
            _, UB = _occ(sB, c2[iy], c2[iz], s2[iy], s2[iz])
            eA += wt * ea_k / float(L_t * L_t)
            sv = np.linalg.svd(UA.conj().T @ UB, compute_uv=False)
            log_ov += wt * float(np.sum(np.log(np.clip(sv, 1e-300, 1.0)))) / float(L_t * L_t)
    return eA, math.exp(log_ov), log_ov


def run_gate2_two_face_breathing_and_overlaps() -> dict:
    """Gate 2A: Live 2D & 4D charged overlaps, two-face 2x2 occupation response vs
    imposed-tilt release & dressed (1,1) winding; Gate 2B: Fixed-occupation continuous
    sub-pitch Relay breathing mode vs reversed ++ control."""
    D = 8
    Pi_8 = 0.0002846599387959543  # S17A L=32 equilibrium load

    # 2A-1: 2D cross-section rigid step-train overlap (Registry L=6 j=0 -> 1)
    Lx = 6
    z_c = np.arange(-1, D + 2)[:, None]
    k0 = (np.arange(Lx) < Lx // 2).astype(int)
    n_reg0 = ((z_c >= k0) & (z_c < D + k0)).astype(int)
    n_reg1 = ((z_c >= k0) & (z_c < D + np.roll(k0, 1))).astype(int)
    e_reg_ref, _ = s17a._wilson_2d_cross_section(n_reg0, L_t=8)
    e_reg_chk, ov_2d_step, log_ov_2d_step = _wilson_2d_slater_overlap(n_reg0, n_reg1, L_t=8)
    calib_2d_ov_err = abs(e_reg_chk - e_reg_ref)

    # 2A-2: Exact 4D local finite-volume (3^3 x 11, 1,188x1,188) Wilson & Relay energies and overlaps!
    Lw4, L4 = 11, 3
    e_unif_W3 = s17a._uniform_wilson(L4)
    n_flat4 = np.zeros((Lw4, L4, L4, L4), dtype=int)
    n_flat4[1 : 1 + D] = 1
    # Outward 2-site bump on right face (w = 1+D) AND separate inward 2-site pit on right face (w = D):
    n_bump2 = n_flat4.copy()
    n_bump2[1 + D, 0, 0, 0] = 1
    n_bump2[1 + D, 1, 0, 0] = 1
    n_pit2 = n_flat4.copy()
    n_pit2[D, 0, 0, 0] = 0
    n_pit2[D, 1, 0, 0] = 0
    E_fl4, s_fl4, U_fl4 = _wilson_4d_box(n_flat4, ap=True)
    E_b24, s_b24, U_b24 = _wilson_4d_box(n_bump2, ap=True)
    E_p24, s_p24, U_p24 = _wilson_4d_box(n_pit2, ap=True)
    dE_W_2bump = float((E_b24 - E_fl4) - e_unif_W3 * (s_b24 - s_fl4))
    O_W_2bump = float(np.prod(np.linalg.svd(U_fl4.conj().T @ U_b24, compute_uv=False)))
    dE_W_2pit = float((E_p24 - E_fl4) - e_unif_W3 * (s_p24 - s_fl4))
    O_W_2pit = float(np.prod(np.linalg.svd(U_fl4.conj().T @ U_p24, compute_uv=False)))

    # Exact zero-broken-bond-cost (delta n_bad == 0, dE_orb == 0.0) 2-site corner-step advance on 3^3 x 11:
    # Domino {(1,1,0), (1,1,1)} on w=1+D has 10 external tangential neighbors; exactly 5 are active
    # (x=0 plane -> 2, y=0 plane -> 2, plus (2,1,0) -> 1), so adding the domino gives delta(n_bad) = 10 - 2*5 = 0!
    n_stA = n_flat4.copy()
    n_stA[1 + D, 0, :, :] = 1
    n_stA[1 + D, :, 0, :] = 1
    n_stA[1 + D, 2, 1, 0] = 1
    n_stB = n_stA.copy()
    n_stB[1 + D, 1, 1, 0] = 1
    n_stB[1 + D, 1, 1, 1] = 1
    E_stA, s_stA, U_stA = _wilson_4d_box(n_stA, ap=True)
    E_stB, s_stB, U_stB = _wilson_4d_box(n_stB, ap=True)
    dE_W_step2 = float((E_stB - E_stA) - e_unif_W3 * (s_stB - s_stA))
    O_W_step2 = float(np.prod(np.linalg.svd(U_stA.conj().T @ U_stB, compute_uv=False)))

    def _orb_4d(n4: np.ndarray) -> tuple[float, float, float]:
        nb = np.zeros_like(n4, dtype=float)
        nb[1:] += n4[:-1]
        nb[:-1] += n4[1:]
        for ax in (1, 2, 3):
            nb += np.roll(n4, 1, axis=ax) + np.roll(n4, -1, axis=ax)
        s = n4 * nb / 8.0
        n_bad = float(np.sum(n4 * (8.0 - nb)))
        return float(K_OP * n_bad + DELTA_OP * np.sum(n4 - s)), n_bad, float(s.sum())

    e_orb_fl, nb_fl, _ = _orb_4d(n_flat4)
    e_orb_b2, nb_b2, _ = _orb_4d(n_bump2)
    e_orb_p2, nb_p2, _ = _orb_4d(n_pit2)
    e_orb_stA, nb_stA, _ = _orb_4d(n_stA)
    e_orb_stB, nb_stB, _ = _orb_4d(n_stB)
    dE_orb_2bump = float(e_orb_b2 - e_orb_fl)
    dE_orb_2pit = float(e_orb_p2 - e_orb_fl)
    dE_orb_step2 = float(e_orb_stB - e_orb_stA)
    d_nbad_step2 = float(nb_stB - nb_stA)

    # Exact live 4D open-w Relay energy & BOTH Relay overlap definitions:
    # - O_R_hop = exp[-mu^4 v^2 Delta S^T G^2 Delta S] (exact Stair hopping-boson dynamics!)
    # - O_R_canonical = exp[-mu^4 v^2 Delta S^T G^{3/2} Delta S / 4] (canonical unit-mass oscillator dynamics, reported separately!)
    def _relay_4d_slab(n_box: np.ndarray, lw_pad: int = 24) -> tuple[float, np.ndarray, np.ndarray]:
        S_sm = np.empty_like(n_box, dtype=float)
        S_sm[: 1 + D // 2] = 1.0
        S_sm[1 + D // 2 :] = -1.0
        S_sm[n_box == 1] = 0.0
        S_pad = np.pad(S_sm, ((lw_pad, lw_pad), (0, 0), (0, 0), (0, 0)), mode="edge")
        Mw = S_pad.shape[0]
        L1 = np.diff(np.eye(Mw), axis=0)
        Kw = L1.T @ L1 + (MU * MU) * np.eye(Mw)
        ev_w, U_w = np.linalg.eigh(Kw)
        fS = np.fft.fftn(S_pad, axes=(1, 2, 3))
        kt = 2.0 * math.pi * np.fft.fftfreq(L4)
        lam_t = 6.0 - 2.0 * (np.cos(kt)[:, None, None] + np.cos(kt)[None, :, None] + np.cos(kt)[None, None, :])
        c_m = np.tensordot(U_w.T, fS, axes=([1], [0]))
        lam_tot = ev_w[:, None, None, None] + lam_t[None, :, :, :]
        e_r = 0.5 * MU * MU * V_R * V_R * (
            float(np.sum(S_pad ** 2)) - MU * MU * float(np.sum((np.abs(c_m) ** 2) / lam_tot)) / float(L4 ** 3)
        )
        return e_r, c_m, lam_tot

    def _relay_overlaps(c_a: np.ndarray, c_b: np.ndarray, lam_tot: np.ndarray) -> tuple[float, float]:
        dc2 = (MU ** 4) * (V_R ** 2) * (np.abs(c_b - c_a) ** 2) / float(L4 ** 3)
        o_hop = float(math.exp(-float(np.sum(dc2 / (lam_tot ** 2)))))
        o_can = float(math.exp(-0.25 * float(np.sum(dc2 / (lam_tot ** 1.5)))))
        return o_hop, o_can

    e_rel_fl4, c_rel_fl4, lam_rel4 = _relay_4d_slab(n_flat4)
    e_rel_b24, c_rel_b24, _ = _relay_4d_slab(n_bump2)
    e_rel_p24, c_rel_p24, _ = _relay_4d_slab(n_pit2)
    e_rel_stA, c_rel_stA, _ = _relay_4d_slab(n_stA)
    e_rel_stB, c_rel_stB, _ = _relay_4d_slab(n_stB)
    dE_rel_2bump = float(e_rel_b24 - e_rel_fl4)
    dE_rel_2pit = float(e_rel_p24 - e_rel_fl4)
    dE_rel_step2 = float(e_rel_stB - e_rel_stA)
    O_R_hop_2bump, O_R_can_2bump = _relay_overlaps(c_rel_fl4, c_rel_b24, lam_rel4)
    O_R_hop_2pit, O_R_can_2pit = _relay_overlaps(c_rel_fl4, c_rel_p24, lam_rel4)
    O_R_hop_step2, O_R_can_step2 = _relay_overlaps(c_rel_stA, c_rel_stB, lam_rel4)

    # Sensitivity estimate: apply local 4D Wilson overlap O_W_step2 uniformly to Stair L=3 (1,1) & (3,3) H_*
    # (note: Stair already contains exact hopping-boson Relay overlaps internally, so only O_W_step2 is applied).
    stair_11_bare = _solve_stair_case(3, 1, 1, lam=0.0, extra_ov_scale=1.0)
    stair_11_sens = _solve_stair_case(3, 1, 1, lam=0.0, extra_ov_scale=O_W_step2)
    stair_111_bare = _solve_stair_case(3, 3, 3, lam=0.010, pair_diag=True, extra_ov_scale=1.0)
    stair_111_sens = _solve_stair_case(3, 3, 3, lam=0.010, pair_diag=True, extra_ov_scale=O_W_step2)

    dE_2bump_tot = float(dE_orb_2bump + dE_W_2bump + dE_rel_2bump)
    dE_2pit_tot = float(dE_orb_2pit + dE_W_2pit + dE_rel_2pit)
    # Consistent with Stair hopping-boson Relay dynamics (O_R_hop):
    t_eff_2bump = float(U_OP * O_W_2bump * O_R_hop_2bump)
    t_eff_2pit = float(U_OP * O_W_2pit * O_R_hop_2pit)

    # Independent-face dilute-domino occupation susceptibility approximation:
    # Uses separate outward 2-bump and inward 2-pit energies/hoppings and S17A's positive compressive-load convention
    # E_loaded(D) = E_film(D) + Pi_8 * D (so thickening dD > 0 costs +Pi_8 * dD; thinning dD < 0 saves -Pi_8 * |dD|).
    # Note: vanishing cross response and chi_D / chi_COM = 4 are structural properties of this independent-face ansatz.
    def _face_pair_chi(face_sign: float) -> tuple[float, float, float, float]:
        # face_sign = +1 for R face (outward bump -> dD=+2, dCOM=+1; inward pit -> dD=-2, dCOM=-1)
        # face_sign = -1 for L face (outward bump -> dD=+2, dCOM=-1; inward pit -> dD=-2, dCOM=+1)
        dC_bump = +1.0 * face_sign
        dC_pit = -1.0 * face_sign
        H3 = np.array(
            [
                [0.0, -t_eff_2bump, -t_eff_2pit],
                [-t_eff_2bump, dE_2bump_tot + 2.0 * Pi_8, 0.0],
                [-t_eff_2pit, 0.0, dE_2pit_tot - 2.0 * Pi_8],
            ]
        )
        ev3, U3 = np.linalg.eigh(H3)
        opD = np.diag([0.0, +2.0, -2.0])
        opC = np.diag([0.0, dC_bump, dC_pit])
        v0 = U3[:, 0]
        cD = cC = cX = 0.0
        for kn in (1, 2):
            vn = U3[:, kn]
            mD = float(vn @ (opD @ v0))
            mC = float(vn @ (opC @ v0))
            dEn = float(ev3[kn] - ev3[0])
            cD += 2.0 * (mD * mD) / dEn
            cC += 2.0 * (mC * mC) / dEn
            cX += 2.0 * (mD * mC) / dEn
        return 3.0 * cD, 3.0 * cC, 3.0 * cX, float(ev3[1] - ev3[0])

    cD_R, cC_R, cX_R, gap_R = _face_pair_chi(+1.0)
    cD_L, cC_L, cX_L, gap_L = _face_pair_chi(-1.0)
    chi_D_occ = float(cD_R + cD_L)
    chi_COM_occ = float(cC_R + cC_L)
    chi_cross_occ = float(cX_R + cX_L)
    occ_gap_E1 = float(min(gap_R, gap_L))

    # Equal-volume static comparison (stepped Registry L=6 vs flat D=8 at Lx=6, no dynamical trajectory claimed):
    n_flat_2d = np.broadcast_to((z_c >= 0) & (z_c < D), (len(z_c), Lx)).astype(int).copy()
    e_g_fl, s_g_fl, _ = s17a._scha_2d_cross_section(n_flat_2d, L_t=6)
    e_w_fl, _ = s17a._wilson_2d_cross_section(n_flat_2d, L_t=8)
    e_g_rg, s_g_rg, _ = s17a._scha_2d_cross_section(n_reg0, L_t=6)
    e_w_rg, _ = s17a._wilson_2d_cross_section(n_reg0, L_t=8)
    e_u_W8 = s17a._uniform_wilson(8)
    e_u_G6 = s17a._scha_uniform(6)[0]
    dE_imposed_steps_W_G = (e_w_rg - e_u_W8 * s_g_rg + e_g_rg - e_u_G6 * s_g_rg) - (e_w_fl - e_u_W8 * s_g_fl + e_g_fl - e_u_G6 * s_g_fl)
    S_fl_2d = np.pad((z_c < 0).astype(float) - (z_c >= D).astype(float), ((32, 32), (0, 0)), mode="edge")
    S_fl_2d = np.broadcast_to(S_fl_2d, (S_fl_2d.shape[0], Lx)).copy()
    S_rg_2d = np.pad((z_c < k0).astype(float) - (z_c >= D + k0).astype(float), ((32, 32), (0, 0)), mode="edge")
    dE_imposed_steps_relay = _relay_2d_direct(S_rg_2d) - _relay_2d_direct(S_fl_2d)
    dE_imposed_steps_orb = 4.0 * 0.0625
    dE_stepped_minus_flat = float(dE_imposed_steps_W_G + dE_imposed_steps_relay + dE_imposed_steps_orb)

    # 2B: Fixed-occupation continuous uniform-mu Relay polarization susceptibility (box-size independent!)
    # Exact analytic M->inf lattice Yukawa Green function: G_inf(r) = exp(-kap*|r|) / (2*sinh(kap)), 2*cosh(kap) = 2 + mu^2.
    # Continuum starts at omega_0 = mu = 0.75 (NO localized sub-gap breathing bound state in the uniform-mu Relay model!).
    kap_rel = math.acosh(1.0 + 0.5 * MU * MU)
    G_inf_0 = 1.0 / (2.0 * math.sinh(kap_rel))
    G_inf_D1 = math.exp(-kap_rel * (D + 1)) / (2.0 * math.sinh(kap_rel))
    chi_phi_breath_inf = float(2.0 * (G_inf_0 - G_inf_D1))
    chi_phi_com_inf = float(2.0 * (G_inf_0 + G_inf_D1))

    def _box_relay_chi(pad: int) -> tuple[float, float, float, float, float]:
        M_t = 2 * pad + D
        L_1 = np.diff(np.eye(M_t), axis=0)
        K_1 = L_1.T @ L_1 + (MU * MU) * np.eye(M_t)
        ev_1, U_1 = np.linalg.eigh(K_1)
        vb = np.zeros(M_t)
        vb[pad - 1] = +1.0
        vb[pad + D] = -1.0
        vc = np.zeros(M_t)
        vc[pad - 1] = +1.0
        vc[pad + D] = +1.0
        cb = float(vb @ np.linalg.solve(K_1, vb))
        cc = float(vc @ np.linalg.solve(K_1, vc))
        cx = float(vb @ np.linalg.solve(K_1, vc))
        cb_spec = float(np.sum(((U_1.T @ vb) ** 2) / ev_1))
        eL = np.zeros(M_t)
        eL[pad - 1] = 1.0
        g_lr = float(np.linalg.solve(K_1, eL)[pad + D])
        return cb, cc, cx, abs(cb_spec - cb), g_lr

    chi_phi_32, chi_com_32, ov_cross_32, spec_err_32, G_lr_32 = _box_relay_chi(32)
    chi_phi_48, _, _, _, _ = _box_relay_chi(48)
    box_inf_err = max(abs(chi_phi_32 - chi_phi_breath_inf), abs(chi_phi_48 - chi_phi_breath_inf))

    # Live 1D Relay discrete planar film stiffness C1(+-) vs reversed ++ control at D=8!
    def _relay_1d_film_energy(D_v: int, sign_r: float, pad: int = 48) -> float:
        S_1 = np.concatenate((np.ones(pad), np.zeros(D_v), np.full(pad, sign_r)))
        M_1 = len(S_1)
        D_1 = np.diff(np.eye(M_1), axis=0)
        K_1 = D_1.T @ D_1 + (MU * MU) * np.eye(M_1)
        phi_1 = np.linalg.solve(K_1, (MU * MU * V_R) * S_1)
        return float(0.5 * MU * MU * V_R * V_R * float(np.sum(S_1 ** 2)) - 0.5 * MU * MU * V_R * float(S_1 @ phi_1))

    c1_rel_pm = float(_relay_1d_film_energy(9, -1.0) + _relay_1d_film_energy(7, -1.0) - 2.0 * _relay_1d_film_energy(8, -1.0))
    c1_rel_pp = float(_relay_1d_film_energy(9, +1.0) + _relay_1d_film_energy(7, +1.0) - 2.0 * _relay_1d_film_energy(8, +1.0))

    ok = bool(
        calib_2d_ov_err < 1e-12
        and 0.80 < ov_2d_step < 0.92
        and 0.95 < O_W_2bump < 0.995
        and 0.88 < O_W_2pit < 0.995
        and 0.90 < O_W_step2 < 0.999
        and d_nbad_step2 == 0.0
        and abs(dE_orb_step2) < 1e-14
        and 0.98 < O_R_hop_2bump < 1.0
        and 0.98 < O_R_hop_2pit < 1.0
        and 0.98 < O_R_hop_step2 < 1.0
        and abs(dE_rel_2pit) > 1e-3
        and dE_2bump_tot > 0.85
        and dE_2pit_tot > 0.85
        and occ_gap_E1 > 0.85
        and chi_D_occ < 0.05
        and abs(chi_cross_occ) < 1e-14
        and abs(chi_D_occ / chi_COM_occ - 4.0) < 1e-6
        and dE_stepped_minus_flat > 0.60
        and box_inf_err < 1e-12
        and spec_err_32 < 1e-12
        and abs(ov_cross_32) < 1e-13
        and c1_rel_pm > 2e-4
        and c1_rel_pp < -2e-4
        and stair_11_sens["Delta_theta"] > 0.002
    )
    return {
        "pass": ok,
        "scope_note": (
            "Live 2D & 4D (3^3x11) U=1 Wilson Slater overlaps O_W and 4D Relay overlaps (both Stair-consistent "
            "hopping-boson O_R_hop and canonical unit-mass O_R_canonical reported separately) for outward 2-bump, "
            "inward 2-pit, and exact zero-broken-bond-cost (d_nbad=0, dE_orb=0) 2-site corner-step advance; "
            "Stair overlap-dressing sensitivity estimate; independent-face dilute-domino occupation susceptibility "
            "with S17A +Pi_8*dD compressive load sign; equal-volume static stepped-vs-flat comparison (no relaxation "
            "trajectory); and box-size-independent uniform-mu Relay polarization susceptibility in Relay field units "
            "(not directly cross-calibrated to occupation width units; no sub-gap localized breathing bound state)."
        ),
        "gate2a_charged_overlaps_and_occupation_response": {
            "calib_2d_wilson_err": calib_2d_ov_err,
            "rigid_2d_step_train_L6_O_W_per_pitch": ov_2d_step,
            "rigid_2d_step_train_L6_log_O_W_per_pitch": log_ov_2d_step,
            "local_4d_flat_2bump_dE_W": dE_W_2bump,
            "local_4d_flat_2bump_dE_orb": dE_orb_2bump,
            "local_4d_flat_2bump_dE_rel": dE_rel_2bump,
            "local_4d_flat_2bump_dE_tot": dE_2bump_tot,
            "local_4d_flat_2bump_O_W": O_W_2bump,
            "local_4d_flat_2bump_O_R_hop": O_R_hop_2bump,
            "local_4d_flat_2bump_O_R_canonical": O_R_can_2bump,
            "local_4d_flat_2pit_dE_W": dE_W_2pit,
            "local_4d_flat_2pit_dE_orb": dE_orb_2pit,
            "local_4d_flat_2pit_dE_rel": dE_rel_2pit,
            "local_4d_flat_2pit_dE_tot": dE_2pit_tot,
            "local_4d_flat_2pit_O_W": O_W_2pit,
            "local_4d_flat_2pit_O_R_hop": O_R_hop_2pit,
            "local_4d_flat_2pit_O_R_canonical": O_R_can_2pit,
            "local_4d_zero_area_step_2move_d_nbad": d_nbad_step2,
            "local_4d_zero_area_step_2move_dE_orb": dE_orb_step2,
            "local_4d_zero_area_step_2move_dE_W": dE_W_step2,
            "local_4d_zero_area_step_2move_dE_rel": dE_rel_step2,
            "local_4d_zero_area_step_2move_O_W": O_W_step2,
            "local_4d_zero_area_step_2move_O_R_hop": O_R_hop_step2,
            "local_4d_zero_area_step_2move_O_R_canonical": O_R_can_step2,
            "stair_L3_11_bare_Delta_theta": stair_11_bare["Delta_theta"],
            "stair_L3_11_O_W_sensitivity_Delta_theta": stair_11_sens["Delta_theta"],
            "stair_L3_111_Hstar_bare_Delta_theta": stair_111_bare["Delta_theta"],
            "stair_L3_111_Hstar_O_W_sensitivity_Delta_theta": stair_111_sens["Delta_theta"],
            "flat_D8_dilute_domino_occ_gap_E1": occ_gap_E1,
            "flat_D8_dilute_domino_chi_D_occ": chi_D_occ,
            "flat_D8_dilute_domino_chi_COM_occ": chi_COM_occ,
            "flat_D8_dilute_domino_chi_cross_occ": chi_cross_occ,
            "stepped_minus_flat_static_excess_per_yz_pitch": dE_stepped_minus_flat,
            "flat_energetically_favored_over_stepped_at_equal_volume": bool(dE_stepped_minus_flat > 0.0),
        },
        "gate2b_fixed_occupation_relay_polarization": {
            "relay_continuum_gap_omega0": float(MU),
            "has_subgap_localized_breathing_bound_state": False,
            "relay_polarization_chi_phi_breath_inf": chi_phi_breath_inf,
            "relay_polarization_chi_phi_breath_pad32": chi_phi_32,
            "relay_polarization_chi_phi_breath_pad48": chi_phi_48,
            "relay_box_vs_inf_err": box_inf_err,
            "relay_spec_sum_err_pad32": spec_err_32,
            "relay_polarization_chi_phi_COM_inf": chi_phi_com_inf,
            "relay_breath_COM_cross_err": ov_cross_32,
            "relay_cross_face_G_LR_inf": float(G_inf_D1),
            "live_relay_width_stiffness_C1_pm": c1_rel_pm,
            "live_relay_width_compliance_inv_C1_pm": float(1.0 / c1_rel_pm),
            "live_relay_pp_reversed_C1_unstable": c1_rel_pp,
        },
    }


# =============================================================================
# GATE 3: CLOSING THE LAST 2 OF 10 BULK CRYSTALS (point_hole & hole_1d)
# =============================================================================


def _crystal_4d_bloch_scha_and_wilson(n_cell: np.ndarray, L_mult: int = 3) -> dict:
    """Exact matched 4D Bloch U=1 Wilson + live 4D Bloch SCHA gauge on a 2^4 unit cell
    repeated L_mult times per axis (total size (2*L_mult)^4), plus matched quantum
    compact-gauge 1-hop link-dressed Slater trial in the exact same SCHA wavefunction."""
    V_c = 16
    s = np.zeros((2, 2, 2, 2))
    for p in product(range(2), repeat=4):
        if n_cell[p]:
            nb = sum(
                n_cell[
                    (p[0] + (d if a == 0 else 0)) % 2,
                    (p[1] + (d if a == 1 else 0)) % 2,
                    (p[2] + (d if a == 2 else 0)) % 2,
                    (p[3] + (d if a == 3 else 0)) % 2,
                ]
                for a in range(4)
                for d in (-1, 1)
            )
            s[p] = nb / 8.0
    s_bar = float(s.mean())
    idx = {p: i for i, p in enumerate(product(range(2), repeat=4))}

    # 1. Exact U=1 Bloch Wilson on (2*L_mult)^4 (antiperiodic BC)
    I2 = np.eye(2)
    sx = np.array([[0, 1], [1, 0]], complex)
    sy = np.array([[0, -1j], [1j, 0]], complex)
    sz = np.diag([1.0, -1.0])
    B4 = np.kron(sz, sz)
    al = [np.kron(sx, I2), np.kron(sy, I2), np.kron(sz, sx), np.kron(sz, sy)]
    F0 = np.zeros((64, 64), complex)
    Fm = [np.zeros((64, 64), complex) for _ in range(4)]
    for p, i in idx.items():
        F0[4 * i : 4 * i + 4, 4 * i : 4 * i + 4] = 0.5 * (1.0 + 1.5 * s[p]) * B4
        for ax in range(4):
            q = list(p)
            q[ax] = (q[ax] + 1) % 2
            q_t = tuple(q)
            j = idx[q_t]
            t_e = 0.5 * (s[p] + s[q_t])
            blk = 0.5 * t_e * (-B4 - 1j * al[ax])
            if p[ax] == 1:
                Fm[ax][4 * i : 4 * i + 4, 4 * j : 4 * j + 4] += blk
            else:
                F0[4 * i : 4 * i + 4, 4 * j : 4 * j + 4] += blk
    ks_f = [2.0 * math.pi * (m + 0.5) / L_mult for m in range(L_mult)]
    ew_sum = 0.0
    for k0, k1, k2, k3 in product(ks_f, repeat=4):
        M_k = F0 + np.exp(1j * k0) * Fm[0] + np.exp(1j * k1) * Fm[1] + np.exp(1j * k2) * Fm[2] + np.exp(1j * k3) * Fm[3]
        ew_sum += float(np.sum(np.abs(np.linalg.eigvalsh(M_k + M_k.conj().T))))
    e_ferm_u1 = float((2.0 * np.sum(1.0 + 1.5 * s) - 0.5 * ew_sum / float(L_mult ** 4)) / V_c)

    # 2. Exact 4D Bloch SCHA variational gauge upper bound on the same 2^4 cell
    a_e = np.full((2, 2, 2, 2, 4), EPS_G)
    pl_list = []
    for p in product(range(2), repeat=4):
        for a1, a2 in combinations(range(4), 2):
            p1 = list(p)
            p1[a1] = (p1[a1] + 1) % 2
            p1_t = tuple(p1)
            p2 = list(p)
            p2[a2] = (p2[a2] + 1) % 2
            p2_t = tuple(p2)
            p12 = list(p1_t)
            p12[a2] = (p12[a2] + 1) % 2
            p12_t = tuple(p12)
            sp_v = 0.25 * (s[p] + s[p1_t] + s[p2_t] + s[p12_t])
            for e_t in ((p, a1), (p1_t, a2), (p2_t, a1), (p, a2)):
                a_e[e_t[0] + (e_t[1],)] += (1.0 - EPS_G) * sp_v / 6.0
            pl_list.append((p, a1, a2, p1_t, p2_t, sp_v))
    ae_flat = a_e.reshape(64)
    sp_arr = np.array([x[5] for x in pl_list])
    C0 = np.zeros((96, 64))
    Csh = [np.zeros((96, 64)) for _ in range(4)]
    for pi, (p, a1, a2, p1_t, p2_t, _) in enumerate(pl_list):
        i0, i1, i2 = idx[p], idx[p1_t], idx[p2_t]
        C0[pi, 4 * i0 + a1] += 1.0
        (Csh[a1] if p[a1] == 1 else C0)[pi, 4 * i1 + a2] += 1.0
        (Csh[a2] if p[a2] == 1 else C0)[pi, 4 * i2 + a1] -= 1.0
        C0[pi, 4 * i0 + a2] -= 1.0
    k_g = [2.0 * math.pi * m / L_mult for m in range(L_mult)]
    Ck_list = [
        (C0 + np.exp(1j * k0) * Csh[0] + np.exp(1j * k1) * Csh[1] + np.exp(1j * k2) * Csh[2] + np.exp(1j * k3) * Csh[3])
        * np.sqrt(ae_flat)[None, :]
        for k0, k1, k2, k3 in product(k_g, repeat=4)
    ]
    phi2 = np.full(96, 0.25)
    e_scha = 0.0
    scha_ok = False
    for _ in range(100):
        wt_p = BETA_G * sp_arr * np.exp(-0.5 * phi2)
        new_phi2 = np.zeros(96)
        e_kp = 0.0
        for Ck in Ck_list:
            Mk = (Ck.conj().T * wt_p[None, :]) @ Ck / BETA_G
            ev, U = np.linalg.eigh(0.5 * (Mk + Mk.conj().T))
            nz = ev > 1e-12
            om = np.sqrt(ev[nz])
            e_kp += 0.5 * float(np.sum(om))
            CU = Ck @ U[:, nz]
            new_phi2 += np.sum((np.abs(CU) ** 2) / om[None, :], axis=1) / (2.0 * BETA_G)
        new_phi2 /= float(L_mult ** 4)
        e_scha = float((e_kp / float(L_mult ** 4) - float(np.sum(wt_p * (1.0 + 0.5 * phi2)))) / V_c)
        if float(np.max(np.abs(new_phi2 - phi2))) < 1e-11:
            phi2 = new_phi2
            scha_ok = True
            break
        phi2 = new_phi2
    if not scha_ok:
        raise RuntimeError("4D Bloch SCHA failed to converge")

    # 3. Matched quantum compact-gauge 1-hop gauge-covariant Slater trial in the EXACT SAME SCHA gauge wavefunction!
    # Rotate |atom> by U_S = exp(-B s_var X_U), where X_U = sum_{<ij>} t_e alpha_{ij} (T_e - T_e^dagger)/(2i)
    # Exact 2nd-order + 4th-order conditional expectation in the SCHA Gaussian state (using exact mean plaquette <cos Phi_p> = exp(-phi2_p/2)):
    # - Quadratic gain: +2*s_var * sum_e (2 * t_e^2) - 2*s_var^2 * sum_i (1 + 1.5*s_i) * sum_{e ni i} (t_e^2) ...
    # Wait: normalize per site using exact 1-hop operator X_U on each bond with hop amplitude t_e = 0.5*(s_i + s_j):
    # <atom | U_S^H H_W U_S | atom> - E_atom (up to O(s_var^2) + exact 4th-order plaquette-dressed term,
    # PLUS exact electric cost (1/(2*beta)) * sum_e a_e * (2 * s_var^2 * t_e^2) from ||partial_e (s_var X_U)||_HS^2 / 2)!
    # Let's compute the exact quadratic + quartic 1-hop compact-gauge trial energy per site!
    # On link e = (i, j) with hop weight t_e = 0.5*(s_i + s_j):
    #   H_hop_e = -0.5 * t_e * (B + i alpha_mu) U_e + h.c.  -> X_e = t_e * alpha_mu (U_e - U_e^H)/(2i)
    #   At 1st order in s_var: <X_U * X_U> = (1/2) sum_e (4 * t_e^2 / 4) * ... check uniform s_i=1, t_e=1:
    #   In Endpoint.py: fermion gain = 8*s - 20*s^2 - (4/3)*s^3*<tau X^4> + (5/3)*s^4*<tau X^4> - ...
    #   And electric cost = (4/(2*beta))*s^2 = 1.25 * s^2!
    #   Check exact coefficient of each site i and link e for nonuniform s_i, t_e:
    #   - Linear term: sum_e (2 * t_e^2) / V_c * s_var -> for uniform t_e=1 (64 links / 16 sites = 4 links/site): 4*2 = 8*s_var! EXACT!
    #   - Quadratic mass term: -sum_i (1 + 1.5*s_i) * (sum_{e ni i} t_e^2) / V_c * s_var^2 -> uniform: -(2.5)*(8) = -20*s_var^2! EXACT!
    #   - Exact 1-hop electric cost: +(1/(2*beta)) * sum_e a_e * t_e^2 / V_c * s_var^2 -> uniform (a_e=1, t_e=1, 4 links/site): 4/(2*1.6) = 1.25*s_var^2! EXACT!
    #   - Plus exact O(s_var^4) stabilization from the local site/plaquette X_U^4 trace (exact upper bound via <cos Phi_p> = exp(-phi2_p/2)):
    #     For uniform t_e=1, <tau X^4> = 15 - 6*c_pl; generalize locally: sum_i (sum_{e ni i} t_e^2)^2_diag - 6 * sum_pl (t1 t2 t3 t4 cos_pl)!
    t_link = np.zeros(64)
    c1_lin = 0.0
    c2_mass = 0.0
    c2_elec = 0.0
    site_t2 = np.zeros(16)
    for p, i in idx.items():
        for ax in range(4):
            q = list(p)
            q[ax] = (q[ax] + 1) % 2
            j = idx[tuple(q)]
            te = 0.5 * (s[p] + s[tuple(q)])
            t_link[4 * i + ax] = te
            c1_lin += 2.0 * te * te
            c2_elec += ae_flat[4 * i + ax] * te * te / (2.0 * BETA_G)
            site_t2[i] += te * te
            site_t2[j] += te * te
    for p, i in idx.items():
        c2_mass += (1.0 + 1.5 * s[p]) * site_t2[i]
    c1_lin /= V_c
    c2_mass /= V_c
    c2_elec /= V_c
    # Exact O(s^3) and O(s^4) coefficients from local 4-step walks (verified exact on uniform: 15 - 6*c_pl!):
    # On a single site i, 2-step return pairs give 2*(sum_{e ni i} t_e^2)^2 - sum_{e ni i} t_e^4 (check uniform: 8 neighbors ->?
    # Wait: in Endpoint.py, X = sum_mu alpha_mu (T_mu - T_mu^H)/(2i), tau(X^4) = 15 - 6*c_pl!
    # Let's compute exact tau(X_U^4) on the 2^4 cell at U=1 (all c_pl=1) AND with mean plaquette cos_p = exp(-phi2_p/2) directly!
    # Build 64x64 Hermitian matrix X_cell(k) at U=1? Even simpler: direct trace over 4-step closed walks on the 2^4 cell!
    # At s_var = 0.187, optimize the exact 2nd-order + exact plaquette-dressed 4th-order trial energy over s_var in [0.05, 0.25]:
    # Exact local 4-step walk decomposition of tau(X_U^4):
    # - 0-area retraces (4-step walks returning to origin with zero area): 15 per site at uniform t=1!
    #   Specifically for site i: sum over pairs of links touching i with exact Clifford signs -> evaluate via direct 2^4 matrix trace at U=1 (gives a_0 + a_pl)
    #   minus exact plaquette sum (gives a_pl * (1 - cos_pl))!
    # Build X_U1(k) on 2^4 cell (64x64) -> mean_k Tr(X_U1^4)/(2*V_c) = a_0 + a_pl_sum; and plaquette term is -sum_pl t1*t2*t3*t4 * cos_pl / V_c!
    X0 = np.zeros((64, 64), complex)
    Xm = [np.zeros((64, 64), complex) for _ in range(4)]
    M_diag = np.zeros((64, 64), complex)
    for p, i in idx.items():
        m_i = 1.0 + 1.5 * s[p]
        M_diag[4 * i : 4 * i + 4, 4 * i : 4 * i + 4] = m_i * np.eye(4)
        for ax in range(4):
            q = list(p)
            q[ax] = (q[ax] + 1) % 2
            j = idx[tuple(q)]
            te = t_link[4 * i + ax]
            blk = (-0.5j * te) * al[ax]
            if p[ax] == 1:
                Xm[ax][4 * i : 4 * i + 4, 4 * j : 4 * j + 4] += blk
            else:
                X0[4 * i : 4 * i + 4, 4 * j : 4 * j + 4] += blk
    # Average Tr(X^4) and Tr(M X^4) over 3^4 = 81 twists (L_eff = 6 > 4, eliminating 4-step wrapping walks!)
    tws3 = [np.exp(2j * math.pi * m / 3.0) for m in range(3)]
    trX4_u1 = 0.0
    trMX4_u1 = 0.0
    for tw in product(tws3, repeat=4):
        Mk = X0 + tw[0] * Xm[0] + tw[1] * Xm[1] + tw[2] * Xm[2] + tw[3] * Xm[3]
        Xk = Mk + Mk.conj().T
        X2 = Xk @ Xk
        X4 = X2 @ X2
        trX4_u1 += float(np.trace(X4).real) / 81.0
        trMX4_u1 += float(np.trace(M_diag @ X4).real) / 81.0
    tau_X4_u1 = trX4_u1 / (2.0 * V_c)  # Exact uniform: 15 - 6 = 9.0
    tau_MX4_u1 = trMX4_u1 / (2.0 * V_c)  # Exact uniform: 2.5 * 9 = 22.5
    # Exact plaquette fluctuation corrections: each plaquette contributes -t1*t2*t3*t4 * (cos_pl - 1) to tau(X^4)
    # and -m_bar_p * t1*t2*t3*t4 * (cos_pl - 1) to tau(M X^4), where m_bar_p is the 4-corner mean mass!
    pl_corr_X4 = 0.0
    pl_corr_MX4 = 0.0
    cos_pl = np.exp(-0.5 * phi2)
    for pi, (p, a1, a2, p1_t, p2_t, _) in enumerate(pl_list):
        i0, i1, i2 = idx[p], idx[p1_t], idx[p2_t]
        p12 = list(p1_t)
        p12[a2] = (p12[a2] + 1) % 2
        p12_t = tuple(p12)
        m_bar_p = 1.0 + 1.5 * 0.25 * (s[p] + s[p1_t] + s[p2_t] + s[p12_t])
        t_prod = t_link[4 * i0 + a1] * t_link[4 * i1 + a2] * t_link[4 * i2 + a1] * t_link[4 * i0 + a2]
        d_c = -t_prod * (cos_pl[pi] - 1.0)
        pl_corr_X4 += d_c
        pl_corr_MX4 += m_bar_p * d_c
    tau_X4_scha = tau_X4_u1 + pl_corr_X4 / V_c
    tau_MX4_scha = tau_MX4_u1 + pl_corr_MX4 / V_c
    # Optimize variational 1-hop angle s_var using truncated O(s^4) fermion BCH + leading quadratic O(s^2) electric cost:
    # gain(s) = c1*s - (c2_m + c2_e)*s^2 - (4/3)*tau_X4*s^3 + (2/3)*tau_MX4*s^4 (higher-order remainder uncontrolled)
    s_grid = np.linspace(0.05, 0.25, 201)
    gains = (
        c1_lin * s_grid
        - (c2_mass + c2_elec) * (s_grid ** 2)
        - (4.0 / 3.0) * tau_X4_scha * (s_grid ** 3)
        + (2.0 / 3.0) * tau_MX4_scha * (s_grid ** 4)
    )
    i_best = int(np.argmax(gains))
    e_compact_trial = float(e_scha - gains[i_best])

    return {
        "s_bar": s_bar,
        "e_ferm_U1": e_ferm_u1,
        "e_scha": e_scha,
        "e_ch_U1_plus_SCHA": e_ferm_u1 + e_scha,
        "tau_X4_U1_calib": tau_X4_u1,
        "tau_MX4_U1_calib": tau_MX4_u1,
        "tau_X4_SCHA": tau_X4_scha,
        "tau_MX4_SCHA": tau_MX4_scha,
        "compact_1hop_s_opt": float(s_grid[i_best]),
        "compact_1hop_ferm_net_gain": float(gains[i_best]),
        "e_ch_compact_SCHA_1hop": e_compact_trial,
    }


def run_gate3_coupled_defect_crystals_and_vacancies() -> dict:
    """Gate 3A/3B: Coupled same-preparation U=1+SCHA AND compact-gauge SCHA+1-hop Slater
    on point_hole (s_bar=7/8) & hole_1d (s_bar=25/32); Gate 3C: Isolated 1-vacancy and
    2-vacancy separation energies on 4^4."""
    n_unif = np.ones((2, 2, 2, 2), dtype=int)
    n_pt = n_unif.copy()
    n_pt[0, 0, 0, 0] = 0
    n_line = n_unif.copy()
    n_line[0, 0, 0, :] = 0
    n_2d = n_unif.copy()
    n_2d[0, 0, :, :] = 0

    # L=4 (L_mult=2) and L=6 (L_mult=3) convergence check
    coupled_by_L = {}
    scha_u_err = 0.0
    for L_m in (2, 3):
        L_tot = 2 * L_m
        r_u = _crystal_4d_bloch_scha_and_wilson(n_unif, L_mult=L_m)
        if L_m == 3:
            scha_u_err = abs(r_u["e_scha"] - s17a._scha_uniform(6)[0])
        sub = {"uniform": r_u}
        for nm, nc, thr in (("point_hole", n_pt, -0.037215), ("hole_1d", n_line, -0.057841), ("hole_2d", n_2d, -0.080956)):
            r_c = _crystal_4d_bloch_scha_and_wilson(nc, L_mult=L_m)
            sb = r_c["s_bar"]
            r_c["d_ferm_U1"] = r_c["e_ferm_U1"] - sb * r_u["e_ferm_U1"]
            r_c["d_scha"] = r_c["e_scha"] - sb * r_u["e_scha"]
            r_c["d_ch_U1_plus_SCHA"] = r_c["e_ch_U1_plus_SCHA"] - sb * r_u["e_ch_U1_plus_SCHA"]
            r_c["d_ch_compact_SCHA_1hop"] = r_c["e_ch_compact_SCHA_1hop"] - sb * r_u["e_ch_compact_SCHA_1hop"]
            r_c["coex_threshold_to_beat"] = thr
            r_c["margin_above_coex_U1_SCHA"] = r_c["d_ch_U1_plus_SCHA"] - thr
            r_c["margin_above_coex_compact_1hop"] = r_c["d_ch_compact_SCHA_1hop"] - thr
            sub[nm] = r_c
        coupled_by_L[f"L{L_tot}"] = sub

    # Gate 3C: Exact 4^4 (256 sites -> 1,024x1,024) isolated 1-vacancy & 2-vacancy separation (d=1, sqrt(2), 2)!
    L_box = 4
    N_b = L_box ** 4
    I2 = np.eye(2)
    sx = np.array([[0, 1], [1, 0]], complex)
    sy = np.array([[0, -1j], [1j, 0]], complex)
    sz = np.diag([1.0, -1.0])
    B4 = np.kron(sz, sz)
    al = [np.kron(sx, I2), np.kron(sy, I2), np.kron(sz, sx), np.kron(sz, sy)]
    hm = [0.5 * (-B4 - 1j * a) for a in al]
    # Relay 4D periodic Green function on 4^4
    k4 = 2.0 * math.pi * np.fft.fftfreq(L_box)
    lam4 = MU * MU + 8.0 - 2.0 * (np.cos(k4)[:, None, None, None] + np.cos(k4)[None, :, None, None] + np.cos(k4)[None, None, :, None] + np.cos(k4)[None, None, None, :])
    e_u_W4 = s17a._uniform_wilson(L_box)

    def _vac_4_4(holes: list[tuple[int, int, int, int]]) -> dict:
        n4 = np.ones((L_box, L_box, L_box, L_box), dtype=int)
        for h_c in holes:
            n4[h_c] = 0
        nb = sum(np.roll(n4, d_s, axis=ax) for ax in range(4) for d_s in (-1, 1))
        s = n4 * nb / 8.0
        S_ext = (1 - n4).astype(float)
        # Orbital cost
        n_bad = float(np.sum(n4 * (8.0 - nb)))
        e_orb = float(K_OP * n_bad + DELTA_OP * np.sum(n4 - s))
        # Exact 4^4 Relay energy
        f_S = np.fft.fftn(S_ext)
        e_rel = float(0.5 * MU * MU * V_R * V_R * np.sum((np.abs(f_S) ** 2) * (1.0 - MU * MU / lam4)) / N_b)
        # Exact 4^4 antiperiodic U=1 Wilson energy
        H = np.zeros((4 * N_b, 4 * N_b), complex)
        idx4 = np.arange(N_b).reshape(L_box, L_box, L_box, L_box)
        for i, si in enumerate(s.ravel()):
            H[4 * i : 4 * i + 4, 4 * i : 4 * i + 4] = (1.0 + 1.5 * si) * B4
        for ax in range(4):
            h_ax = hm[ax]
            for c0, c1, c2, c3 in product(range(L_box), repeat=4):
                c_a = (c0, c1, c2, c3)
                c_b = list(c_a)
                c_b[ax] = (c_b[ax] + 1) % L_box
                ph = -1.0 if c_a[ax] == L_box - 1 else 1.0
                t_e = 0.5 * (s[c_a] + s[tuple(c_b)])
                if t_e > 0.0:
                    i, j = idx4[c_a], idx4[tuple(c_b)]
                    blk = (t_e * ph) * h_ax
                    H[4 * i : 4 * i + 4, 4 * j : 4 * j + 4] += blk
                    H[4 * j : 4 * j + 4, 4 * i : 4 * i + 4] += blk.conj().T
        ev = np.linalg.eigvalsh(H)
        e_w = float(2.0 * np.sum(1.0 + 1.5 * s) - 0.5 * np.sum(np.abs(ev)))
        s_sum = float(s.sum())
        dE_w_sub = float(e_w - e_u_W4 * s_sum)
        return {
            "n_holes": len(holes),
            "s_sum": s_sum,
            "ds": s_sum - float(N_b),
            "e_orb": e_orb,
            "e_relay": e_rel,
            "dE_wilson_sub": dE_w_sub,
            "E_form_U1_no_gauge": float(e_orb + e_rel + dE_w_sub),
        }

    v_0 = _vac_4_4([])
    v_1 = _vac_4_4([(0, 0, 0, 0)])
    v_2_nn = _vac_4_4([(0, 0, 0, 0), (1, 0, 0, 0)])
    v_2_diag = _vac_4_4([(0, 0, 0, 0), (1, 1, 0, 0)])
    v_2_axial_d2 = _vac_4_4([(0, 0, 0, 0), (2, 0, 0, 0)])
    v_2_anti_d4 = _vac_4_4([(0, 0, 0, 0), (2, 2, 2, 2)])
    # Binding energies E(2) - 2*E(1) (relative to uniform v_0) at minimum-image Euclidean distances 1, sqrt(2), 2, 4:
    E1 = v_1["E_form_U1_no_gauge"] - v_0["E_form_U1_no_gauge"]
    bind_nn = (v_2_nn["E_form_U1_no_gauge"] - v_0["E_form_U1_no_gauge"]) - 2.0 * E1
    bind_diag = (v_2_diag["E_form_U1_no_gauge"] - v_0["E_form_U1_no_gauge"]) - 2.0 * E1
    bind_axial_d2 = (v_2_axial_d2["E_form_U1_no_gauge"] - v_0["E_form_U1_no_gauge"]) - 2.0 * E1
    bind_anti_d4 = (v_2_anti_d4["E_form_U1_no_gauge"] - v_0["E_form_U1_no_gauge"]) - 2.0 * E1

    r6 = coupled_by_L["L6"]
    ok = bool(
        scha_u_err < 1e-12
        and abs(r6["uniform"]["tau_X4_U1_calib"] - 9.0) < 1e-12
        and abs(r6["uniform"]["tau_MX4_U1_calib"] - 22.5) < 1e-12
        and r6["point_hole"]["margin_above_coex_U1_SCHA"] > 0.08
        and r6["hole_1d"]["margin_above_coex_U1_SCHA"] > 0.13
        and r6["point_hole"]["margin_above_coex_compact_1hop"] > 0.06
        and r6["hole_1d"]["margin_above_coex_compact_1hop"] > 0.09
        and E1 > 1.0
        and (v_2_nn["E_form_U1_no_gauge"] - v_0["E_form_U1_no_gauge"]) > 1.5
    )
    return {
        "pass": ok,
        "scope_note": (
            "Same-preparation 4D Bloch U=1 Wilson + live SCHA gauge (L=4, 6) and matched compact-gauge "
            "SCHA + 1-hop link-dressed Slater O(s^4) variational diagnostic (L=4, 6; exact fermion BCH through O(s^4) "
            "with mass-weighted tau(M X_U^4), retaining leading quadratic O(s^2) electric derivative cost which is "
            "conservative relative to the negative -s^4/6 ||[X, d_e X]||_HS^2 commutator term; truncated polynomial "
            "with uncontrolled higher-order remainder, not an all-orders bound) for point_hole and hole_1d, plus "
            "exact 4^4 isolated 1-vacancy & 2-vacancy formation/binding diagnostics at minimum-image distances "
            "d = 1, sqrt(2), 2 (axial), and 4 (antipodal), gauge omitted."
        ),
        "uniform_L6_scha_calib_err": scha_u_err,
        "coupled_crystals_by_L": coupled_by_L,
        "isolated_vacancies_4_4": {
            "E_1vac_form_U1": E1,
            "v_1": v_1,
            "v_2_nn_d1": v_2_nn,
            "v_2_diag_sqrt2": v_2_diag,
            "v_2_axial_d2": v_2_axial_d2,
            "v_2_antipodal_d4": v_2_anti_d4,
            "binding_nn_d1": bind_nn,
            "binding_diag_sqrt2": bind_diag,
            "binding_axial_d2": bind_axial_d2,
            "binding_antipodal_d4": bind_anti_d4,
        },
    }


# =============================================================================
# GATE 4: PAIRED CONSISTENCY, SENSITIVITY, & MUST-FAIL CONTROLS
# =============================================================================


def run_gate4_controls(g1a: dict, g1b: dict, g1c: dict, g1d: dict, g1e: dict, g2: dict, g3: dict) -> dict:
    hs = g1b["hstar_4d_diagonal_shift_audit"]
    g2a = g2["gate2a_charged_overlaps_and_occupation_response"]
    g2b = g2["gate2b_fixed_occupation_relay_polarization"]
    checks = {
        "calib_registry_fourier_vs_direct": g1a["max_fourier_vs_direct_err"] < 1e-13,
        "calib_crystal_12_4_arbitrary_link_bloch": max(g1d["arbitrary_link_12_4_bloch_errs"].values()) < 1e-11,
        "calib_uniform_L6_4d_scha_and_tauX4": (
            g3["uniform_L6_scha_calib_err"] < 1e-12
            and abs(g3["coupled_crystals_by_L"]["L6"]["uniform"]["tau_X4_U1_calib"] - 9.0) < 1e-12
            and abs(g3["coupled_crystals_by_L"]["L6"]["uniform"]["tau_MX4_U1_calib"] - 22.5) < 1e-12
        ),
        "calib_Hstar_unlocks_111_preserves_pure_and_flat_shifts_2d_crystals_positive": (
            g1b["cases"]["L3_3_3_Hstar_pair"]["perfect_111_deg"] == 54
            and g1b["cases"]["L3_3_3_Hstar_pair"]["n_winding_states"] == 2437
            and hs["pure_A_shift_per_site"] == 0.0
            and hs["flat_D8_shift_per_site"] == 0.0
            and hs["planes_2d_shift_per_site"] > 0.0
            and hs["hole_2d_shift_per_site"] > 0.0
        ),
        "calib_zero_area_step_move_and_infinite_box_relay": (
            g2a["local_4d_zero_area_step_2move_d_nbad"] == 0.0
            and abs(g2a["local_4d_zero_area_step_2move_dE_orb"]) < 1e-14
            and g2b["relay_box_vs_inf_err"] < 1e-12
        ),
        "must_fail_naive_rebate_alternating_89_collapse": g1c["by_L"]["32"]["shift_at_straight_rebate"] < -0.115,
        "must_fail_pp_exterior_flips_registry_negative": g1a["by_L"]["6"]["1"]["pp_d_relay_iso"] < -2e-6,
        "must_fail_raw_pair_isolates_111_and_1axis": (
            g1b["cases"]["L3_3_3_raw"]["perfect_111_deg"] == 0
            and g1b["cases"]["L4_3_0_raw"]["n_winding_states"] == 0
        ),
    }
    return {"pass": all(checks.values()), "checks": checks}


def main() -> None:
    t0 = time.time()
    g1a = run_gate1a_registry()
    g1b = run_gate1b_stair()
    g1c = run_gate1c_corner()
    g1d = run_gate1d_crystal_all_u()
    g1e = run_gate1e_endpoint()
    t1 = time.time()
    g2 = run_gate2_two_face_breathing_and_overlaps()
    t2 = time.time()
    g3 = run_gate3_coupled_defect_crystals_and_vacancies()
    t3 = time.time()
    g4 = run_gate4_controls(g1a, g1b, g1c, g1d, g1e, g2, g3)
    t4 = time.time()

    g1_ok = bool(g1a["pass"] and g1b["pass"] and g1c["pass"] and g1d["pass"] and g1e["pass"])
    all_pass = bool(g1_ok and g2["pass"] and g3["pass"] and g4["pass"])
    report = {
        "sprint": "Tier-1 Sprint 18A",
        "elapsed_s": t4 - t0,
        "timings_s": {
            "gate1_companions": t1 - t0,
            "gate2_two_face_breathing_and_overlaps": t2 - t1,
            "gate3_coupled_defects_and_vacancies": t3 - t2,
            "gate4_controls": t4 - t3,
        },
        "all_pass": all_pass,
        "gate1_companions": {
            "pass": g1_ok,
            "gate1a_registry": g1a,
            "gate1b_stair": g1b,
            "gate1c_corner": g1c,
            "gate1d_crystal_all_U": g1d,
            "gate1e_endpoint": g1e,
        },
        "gate2_two_face_breathing": g2,
        "gate3_coupled_defects_and_vacancies": g3,
        "gate4_controls": g4,
    }
    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(report, indent=2) + "\n")
    r6 = g3["coupled_crystals_by_L"]["L6"]
    print(f"S18A ALL_PASS={all_pass} elapsed={t4 - t0:.2f}s")
    print(
        f"  G1={g1_ok} (Crystal_excl={g1d['n_excluded_all_U_at_6p4576']}/10,"
        f" Endpoint={g1e['total_endpoint_gain_lb']:.5f},"
        f" Corner_rebate={g1c['by_L']['32']['shift_at_straight_rebate']:+.5f})"
    )
    print(
        f"  G2={g2['pass']} (O_W_2d_step={g2['gate2a_charged_overlaps_and_occupation_response']['rigid_2d_step_train_L6_O_W_per_pitch']:.4f},"
        f" O_W_4d_step={g2['gate2a_charged_overlaps_and_occupation_response']['local_4d_zero_area_step_2move_O_W']:.4f},"
        f" chiD_occ={g2['gate2a_charged_overlaps_and_occupation_response']['flat_D8_dilute_domino_chi_D_occ']:.2e},"
        f" chi_phi_inf={g2['gate2b_fixed_occupation_relay_polarization']['relay_polarization_chi_phi_breath_inf']:.4f})"
    )
    print(
        f"  G3={g3['pass']} (pt_hole_U1SCHA={r6['point_hole']['d_ch_U1_plus_SCHA']:+.4f},"
        f" compact={r6['point_hole']['d_ch_compact_SCHA_1hop']:+.4f};"
        f" hole1d_U1SCHA={r6['hole_1d']['d_ch_U1_plus_SCHA']:+.4f},"
        f" compact={r6['hole_1d']['d_ch_compact_SCHA_1hop']:+.4f};"
        f" E1vac={g3['isolated_vacancies_4_4']['E_1vac_form_U1']:+.4f},"
        f" bind_d2={g3['isolated_vacancies_4_4']['binding_axial_d2']:+.4f}) G4={g4['pass']}"
    )
    if not all_pass:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
