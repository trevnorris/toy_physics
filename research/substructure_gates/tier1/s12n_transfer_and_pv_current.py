#!/usr/bin/env python3
"""Tier-1 Sprint 12N: Positive Proper-Time Transfer, 4+1D PV Audit, & Vacuum Energy-Current Gate.

Zero Monte Carlo. Strictly first-principles operators, exact rational/quadrature
heat-kernel checks, exact Mehler/symplectic + Luescher transfer factorizations,
exact Brillouin-zone & finite-box Hessians, and disordered simplicial mesh audits.

Gates:
  Gate 1: Independent verification of GPT Pro's Sprint 12 neutral controls:
            1A: Heat_Budget (closing Option (b) 3-family positive-norm SV via
                sharp spatial cutoff T < 0, 5D b_2 positivity, covariant step
                zero Q_* = 0.22353 m_0, and positive pair-spectrum dispersion bound).
            1B: Matched_PV (exact finite-AP nonzero-q continuum 3-mass PV targets
                and normalization of saved S11N Moving-Image P1 rows).
            1C: Wilson_Transfer negative controls (Luescher transfer identity,
                hypercubic Wilson+8-scalar IR/finite-q moments + direct finite-box
                FD cross-check, pure-shift 5.22x TT veto, constant-clock extra pole,
                and commuting full-bond shift repair Bond_Shift).
            1D: Slicing diagnostics (Thread_Ward exact stationary time threading,
                Tilt_Compare 4-term A+B+C_mix+P decomposition, Corner_Lapse
                zero-tadpole control with growing bare H_pp).
  Gate 2: Constructive test of Option (a) — Proper-Time Transfer T_n^(N_n) +
          Full Bond Translation (PT-Wilson, rho=0, m=0.8):
            2A: Exact symplectic vs direct Mehler bosonic proper-time transfer
                cross-check and fermion R_n^(N_n) positivity + flat cancellation.
            2B: Full metric response table in 3+1D & 4+1D: constant clock N!=1,
                time-axis long g_00(t), time-axis pure shift b(t), time-axis TT+/TTx
                (measuring the exact Mehler vs fixed-bond Q_B bosonic difference!),
                time-chart invariance on a physical TT wave, nonparallel two-wave
                (N(t) at q_t + static TT(x_1) at q_x) mixed gate, and honest check
                of space-axis long E_11(x_1) and Euclidean spatial trace.
            2C: Small-q vacuum energy-current / static-lapse susceptibility gate
                (Current.md) on exact positive Wilson transfer Hamiltonian H_W = log R
                down to q = pi/64 (PASS control: H_pp(q) = O(q^2) -> 0) vs broken
                current control (MUST-FAIL: finite O(1) limit as q -> 0).
  Gate 3: Simplicial Moving-Image P1 4+1D 60% temporal PV audit & Current.md gate:
            3A: Separate boson (T_B) vs fermion (T_F) 3-mass PV decomposition vs
                exact matched finite-AP continuum T_matched_B & T_matched_F,
                momentum-cut K_cut profiles, and (I - Pi) D' complement-restored
                3-mass PV diagnostic on 3+1D (N=64,216,512) and 4+1D (N=96,192,320).
            3B: Small-q vacuum energy-current / static-lapse scaling across harmonics
                q_1, q_2, q_3 and elongated L_0=8 -> 16 on Moving-Image P1 and
                Corner_Lapse (separating boson vs fermion lapse susceptibility).
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from fractions import Fraction
from itertools import product
from pathlib import Path
from typing import Any

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
import scipy.linalg as la
from scipy import sparse as sp
from scipy.integrate import quad, quad_vec
from scipy.optimize import brentq
from scipy.special import kv, roots_legendre

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from research.substructure_gates.tier1 import s10n_lorentz_and_comoving_continuum as s10n
from research.substructure_gates.tier1 import s11n_uv_stress_and_slicing as s11n


GAM5 = s10n.GAM5


# ---------------------------------------------------------------------------
# Gate 1A: Heat_Budget (Option (b) 3-family positive-norm SV vetoes)
# ---------------------------------------------------------------------------
def gate1a_heat_budget() -> dict[str, Any]:
    pi = math.pi
    pref = (4.0 * pi) ** (-2.5)
    bands = ((1, 1.0, 0.0), (2, 2.0, 0.5), (1, 3.0, 0.0))
    m3_raw = sum(w * (1.0 - 4.0 * xi) * (k ** 1.5) for w, k, xi in bands)
    t_finite = m3_raw / (24.0 * pi * pi)

    def integ(fn, lo: float, hi: float) -> float:
        return float(quad(fn, lo, hi, epsabs=1e-13, epsrel=2e-12, limit=256)[0])

    # 1. Exact rational 5D flat-TT Ric^2 heat coefficients
    b_sc = Fraction(1, 60)
    b_dirac = -b_sc + Fraction(1, 24)
    b_proca = 4 * b_sc + Fraction(1, 2) - Fraction(1, 3)
    b_maxwell = 3 * b_sc + Fraction(1, 2) - Fraction(1, 3)

    # 2. Sharp spatial cutoff Lambda > 0
    spatial_rows = []
    for lam_c in (0.25, 1.0, 2.0, 5.0, 10.0, 20.0, 100.0):
        rows_b = []
        for _, k, _ in bands:
            s_i = integ(lambda y, k=k, r=lam_c: (y ** 3) * (r ** 4) / math.sqrt((r * y) ** 2 + k), 0.0, 1.0) / (16.0 * pi * pi)
            t_i = integ(lambda y, k=k, r=lam_c: (y ** 5) * (r ** 6) / (((r * y) ** 2 + k) ** 1.5), 0.0, 1.0) / (64.0 * pi * pi)
            id_res = abs(t_i - s_i + (lam_c ** 4) / (64.0 * pi * pi * math.sqrt(lam_c * lam_c + k)))
            if id_res > 1e-11 * s_i:
                raise RuntimeError(f"Spatial cutoff identity failed at Lambda={lam_c}: {id_res}")
            rows_b.append((t_i, s_i))
        s_tot = sum(w * (1.0 - 4.0 * xi) * row[1] for (w, _, xi), row in zip(bands, rows_b))
        t_tot = sum(w * (row[0] - 4.0 * xi * row[1]) for (w, _, xi), row in zip(bands, rows_b))
        if not (s_tot > 0.0 > t_tot):
            raise RuntimeError(f"Expected S > 0 > T at Lambda={lam_c}, got S={s_tot}, T={t_tot}")
        spatial_rows.append({"Lambda": lam_c, "T_improved": t_tot, "S_improved": s_tot, "T_over_S": t_tot / s_tot})

    # 3. Covariant proper-time step cutoff s >= Lambda^(-2)
    step_rows = []
    for lam_c in (5.0, 10.0, 20.0, 50.0, 100.0, 1000.0):
        t0 = pref * integ(lambda t: 2.0 * math.exp(-t * t) * ((math.expm1(-t * t) / (t * t)) ** 2), 1.0 / lam_c, 12.0)

        def delta_t(z: float, r: float = lam_c) -> float:
            def inner(t: float) -> float:
                c_w = 2.0 * math.exp(-t * t) * ((1.0 + math.exp(-t * t)) ** 2) / (t ** 4)
                return c_w * integ(lambda u: math.expm1(-t * t * z * u * (1.0 - u)), 0.0, 1.0)
            return pref * integ(inner, 1.0 / r, 12.0)

        z_zero = float(brentq(lambda v: t0 + delta_t(v), 0.0, 4.0, xtol=1e-14))
        erfc_err = None
        if lam_c <= 20.0:
            def raw_i(k_val: float, r: float = lam_c) -> float:
                return pref * (2.0 / 3.0) * (
                    (r ** 3 - 2.0 * k_val * r) * math.exp(-k_val / (r * r))
                    + 2.0 * math.sqrt(pi) * (k_val ** 1.5) * math.erfc(math.sqrt(k_val) / r)
                )
            erfc_val = integ(lambda u: sum(w * (raw_i(k + z_zero * u * (1.0 - u)) - 4.0 * xi * raw_i(k)) for w, k, xi in bands), 0.0, 1.0)
            erfc_err = abs(erfc_val) / t0
            if erfc_err > 5e-10:
                raise RuntimeError(f"Step-cutoff erfc check failed at Lambda={lam_c}: {erfc_err}")
        step_rows.append({
            "Lambda": lam_c, "T0": t0, "Q_star": math.sqrt(z_zero),
            "Lambda_Qstar_sq": z_zero * lam_c, "erfc_rel_err": erfc_err,
        })

    # 4. Positive continuum pair-spectrum dispersion bound
    spec_rows = []
    for om_c in (5.0, 10.0, 20.0, 50.0, 100.0, 1000.0):
        def shift_spec(z: float, r: float = om_c) -> float:
            tot = 0.0
            for w, k, _ in bands:
                tot += w * integ(lambda y, k=k: ((1.0 - 4.0 * k / (y * y)) ** 2) / (1.0 + z / (y * y)), 2.0 * math.sqrt(k), r)
            return z * tot / (512.0 * pi * pi)
        z_ub = float(brentq(lambda v: t_finite - shift_spec(v), 0.0, 16.0, xtol=1e-14))
        spec_rows.append({"Omega": om_c, "Q_star_upper": math.sqrt(z_ub), "Omega_Qstar_sq_upper": z_ub * om_c})

    return {
        "flat_TT_Ric2_coefficients": {
            "scalar": str(b_sc), "Dirac_component": str(b_dirac),
            "Proca_5D": str(b_proca), "Maxwell_5D": str(b_maxwell),
        },
        "SV_raw_moment": m3_raw / 4.0,
        "T0_infinite_covariant": t_finite,
        "M_in_minus_M_R_over_2": 2.0 * t_finite,
        "spatial_cutoff_all_T_negative": all(r["T_improved"] < 0.0 < r["S_improved"] for r in spatial_rows),
        "spatial_cutoff_rows": spatial_rows,
        "step_proper_time_rows": step_rows,
        "step_asymptotic_Lambda_Qstar_sq": m3_raw * math.sqrt(pi),
        "spectral_dispersion_rows": spec_rows,
        "spectral_asymptotic_Omega_Qstar_sq": 128.0 * pi * pi * t_finite,
    }


# ---------------------------------------------------------------------------
# Gate 1B: Matched_PV (exact finite-AP nonzero-q continuum 3-mass PV targets)
# ---------------------------------------------------------------------------
def _ap_theta(s: float, L: float, shift: float | np.ndarray = 0.0, switch: float = 0.1) -> tuple[Any, float]:
    pi = math.pi
    if s < (L * L) * switch:
        n = np.arange(1, 15, dtype=float)
        a = -(L * L) * (n * n) / (4.0 * s)
        p = 2.0 * ((-1.0) ** n) * np.exp(a)
        fac = 1.0 / math.sqrt(4.0 * pi * s)
        if np.ndim(shift) == 0:
            th = fac * (1.0 + float(np.cos(float(shift) * L * n) @ p))
        else:
            th = fac * (1.0 + np.cos(np.multiply.outer(shift, L * n)) @ p)
        mom = fac * (1.0 + float((1.0 + 2.0 * a) @ p)) / (2.0 * s)
        return th, mom
    j = np.arange(-22, 22, dtype=float)
    k = (2.0 * j + 1.0) * pi / L
    sh = np.asarray(shift)
    th = np.exp(-s * ((sh[..., None] + k) ** 2)).sum(axis=-1) / L
    mom = float((k * k) @ np.exp(-s * k * k)) / L
    return (float(th) if np.ndim(shift) == 0 else th), mom


def matched_pv_continuum(d: int, m0: float, n_leg: int = 32, switch: float = 0.1) -> dict[str, float]:
    pi = math.pi
    q = pi / 4.0
    l_tr = 4.0 if d == 3 else 3.0
    a_leg, w_leg = roots_legendre(n_leg)
    u = 0.5 * (1.0 + a_leg)
    w = 0.5 * w_leg

    def fun(t: float) -> np.ndarray:
        s = t * t
        k0 = 1.0 / math.sqrt(4.0 * pi * s)
        b0, _ = _ap_theta(s, 8.0, 0.0, switch)
        bu, _ = _ap_theta(s, 8.0, u * q, switch)
        bperp, mom = _ap_theta(s, l_tr, 0.0, switch)
        pv = math.exp(-s * m0 * m0) * (math.expm1(-s * m0 * m0) ** 2)
        fq = w * np.exp(-s * u * (1.0 - u) * q * q)
        fact = 2.0 * t * pv
        base = fact * 2.0 * s * k0 * mom * (bperp ** (d - 2))
        inf_v = fact * (k0 ** (d + 1))
        return np.array([base * b0 * float(fq.sum()), base * float(bu @ fq), inf_v * float(fq.sum()), inf_v])

    y, _ = quad_vec(fun, 0.0, 18.0 / m0, epsabs=3e-15, epsrel=2e-11)
    inf_exact = (
        (m0 * m0 / (16.0 * pi * pi)) * (3.0 * math.log(3.0) - 4.0 * math.log(2.0))
        if d == 3
        else (m0 ** 3 / (24.0 * pi * pi)) * (1.0 - 2.0 * (2.0 ** 1.5) + (3.0 ** 1.5))
    )
    if abs(y[3] - inf_exact) > 2e-11 * inf_exact:
        raise RuntimeError(f"Matched PV inf(0) mismatch: {y[3]} vs {inf_exact}")
    return {
        "T_matched": float(y[0]),
        "S_matched": float(y[1]),
        "inf_q": float(y[2]),
        "inf_0": float(y[3]),
        "T_over_S_matched": float(y[0] / y[1]),
    }


def gate1b_matched_pv() -> dict[str, Any]:
    targets = {}
    for d in (3, 4):
        for m0 in (0.6, 0.8, 1.0):
            y1 = matched_pv_continuum(d, m0, n_leg=32, switch=0.1)
            y2 = matched_pv_continuum(d, m0, n_leg=52, switch=0.16)
            rel_diff = max(abs(y1[k] - y2[k]) / max(abs(y1[k]), 1e-30) for k in ("T_matched", "S_matched", "inf_q", "inf_0"))
            if rel_diff > 1e-9:
                raise RuntimeError(f"Matched PV quadrature convergence failed: {rel_diff}")
            y1["quad_switch_rel_diff"] = rel_diff
            targets[f"d{d}_m{m0:.1f}"] = y1

    s11n_path = ROOT / "research/substructure_gates/results/s11n_uv_stress_and_slicing.json"
    s11n_rows = json.loads(s11n_path.read_text())["gate2_anisotropic_cutoff_and_rp_uv_routes"]["gate2B_moving_image_p1_zero_smoothk0_ir_and_contact"]
    norm_rows = []
    for row in s11n_rows:
        d = int(row["d"])
        tgt = targets[f"d{d}_m0.6"]
        w = row["three_mass_pv_zero_SmoothK0"]["m0_0.6"]
        norm_rows.append({
            "d": d, "n_sites": int(row["n_sites"]), "seed": int(row["seed"]),
            "T_pv": float(w["T_pv"]), "S_pv": float(w["S_pv"]),
            "T_over_T_matched": float(w["T_pv"] / tgt["T_matched"]),
            "S_over_S_matched": float(w["S_pv"] / tgt["S_matched"]),
            "relative_ratio": float((w["T_pv"] / tgt["T_matched"]) / (w["S_pv"] / tgt["S_matched"])),
        })
    return {"continuum_targets": targets, "s11n_normalized_m0_0p6": norm_rows}


# ---------------------------------------------------------------------------
# Gate 1C: Wilson_Transfer negative controls (Transfer_Product, Wilson_Stress,
#          Wilson_Direct, Bond_Shift)
# ---------------------------------------------------------------------------
def _wilson_source(d: int, case: str, axis: int = 0) -> np.ndarray:
    z = np.zeros((d, d), dtype=float)
    other = [a for a in range(d) if a != axis]
    i, j = other[0], other[1]
    if case == "plus":
        z[i, i] = 1.0
        z[j, j] = -1.0
    elif case == "cross":
        z[i, j] = 1.0
        z[j, i] = 1.0
    elif case == "shift":
        z[axis, i] = 1.0
        z[i, axis] = 1.0
    elif case == "long":
        z[axis, axis] = 1.0
    elif case == "trace":
        z = np.eye(d)
        z[axis, axis] = 0.0
    else:
        raise ValueError(case)
    return z


def wilson_moments(d: int, m: float, q: float, case: str, rho: float, n_q: int, box: bool = False) -> np.ndarray:
    pi = math.pi
    if box:
        grid = (2.0 * np.arange(n_q) + 1.0) * pi / n_q - pi
        wt = np.full(n_q, 1.0 / n_q)
        kk, ww = grid, wt
    else:
        x, w = np.polynomial.legendre.leggauss(n_q)
        grid = (x + 1.0) * pi / 2.0
        wt = 0.5 * w
        kk = np.r_[grid, -grid]
        ww = np.r_[wt, wt] * 0.5

    ks = np.meshgrid(*([grid] * (d - 1)), indexing="ij")
    ws = np.meshgrid(*([wt] * (d - 1)), indexing="ij")
    v = np.prod(ws, axis=0).ravel()
    rr = [1.0 - np.cos(k.ravel()) for k in ks]
    tt = [r * (2.0 - r) for r in rr]
    b_sp = m + sum(rr)
    t_sp = sum(tt)
    a0, a1 = tt[0], tt[1]
    r0, r1 = rr[0], rr[1]
    hf = 2.0 * math.sin(0.5 * q)
    out = np.zeros(2, dtype=float)
    for k_val, wk in zip(kk, ww):
        p = math.sin(k_val)
        u = math.sin(k_val + q)
        ds = u - p
        dr = math.cos(k_val) - math.cos(k_val + q)
        r_ax = 1.0 - math.cos(k_val)
        W = b_sp + r_ax
        Q = W * W + t_sp + p * p
        R = (W + dr) ** 2 + t_sp + u * u
        if case in ("plus", "cross"):
            contact = 0.0
            wd = -0.5 * rho * (r0 - r1) if case == "plus" else 0.0
            bubble = 0.25 * (a0 + a1) * (dr * dr + ds * ds) + (wd * wd) * (ds * ds)
        elif case == "shift":
            contact = 0.5 * (p * p - 0.25 * ((p + u) ** 2))
            bubble = (dr * dr) * (0.25 * a0 + 0.0625 * ((p + u) ** 2)) + (ds * ds) * 0.0625 * ((p + u) ** 2)
        elif case == "long":
            wd = -rho * math.sin(0.5 * k_val) * math.sin(0.5 * (k_val + q))
            contact = 0.25 * p * ds
            bubble = (-dr * (p + u) * 0.25 - ds * wd) ** 2
        elif case == "trace":
            c_tr = (d - 1) / 4.0
            wd = -0.5 * rho * (b_sp - m)
            contact = 2.0 * c_tr * c_tr * ds * ds - 4.0 * c_tr * c_tr * p * ds
            af = (2.0 * W + dr) * wd - t_sp
            bubble = 0.25 * t_sp * (dr * dr + ds * ds) + (wd * wd) * (ds * ds) + (2.0 * af - c_tr * ds * ds) * c_tr * ds * ds
        else:
            raise ValueError(case)
        out[0] += wk * float(np.sum(v / Q)) * contact
        out[1] += wk * float(np.sum(v * bubble / (Q * R)))
    return 4.0 * out / (hf * hf)


def wilson_ir_analytic(d: int, m: float, n_q: int = 20) -> dict[str, float]:
    pi = math.pi
    x, w = np.polynomial.legendre.leggauss(n_q)
    rr = np.meshgrid(*([1.0 - np.cos(pi * (1.0 + x) / 2.0)] * (d - 1)), indexing="ij")
    wt = np.prod(np.meshgrid(*([0.5 * w] * (d - 1)), indexing="ij"), axis=0)
    ss = [r * (2.0 - r) for r in rr]
    B = 1.0 + m + sum(rr)
    a = 1.0 + B * B + sum(ss)
    b = 2.0 * B
    J0 = 1.0 / np.sqrt(a * a - b * b)
    z = b / (a + 1.0 / J0)
    J2 = a * (J0 ** 3)
    Js = z * J0 / b
    t_cross = float(np.sum(wt * (ss[0] + ss[1]) * J2))
    spread = float(np.sum(wt * ((rr[0] - rr[1]) ** 2) * (J2 - Js)))
    k_shift = float(np.sum(wt * ((1.0 - 3.0 * z * z) * 0.25 * J0 + (1.0 + ss[0]) * Js)))
    k_frozen_wilson = float(np.sum(wt * 4.0 * ss[0] * Js))
    return {
        "T_cross": t_cross,
        "T_plus_rho1": t_cross + spread,
        "plus_over_cross_rho1": (t_cross + spread) / t_cross,
        "K_shift": k_shift,
        "shift_over_cross": k_shift / t_cross,
        "K_shift_frozen_wilson_bond": k_frozen_wilson,
    }


def gate1c_wilson_controls() -> dict[str, Any]:
    # 1. Noncommuting Luescher transfer factorization identity
    rng = np.random.default_rng(118)
    tp_rows = []
    for nt in (3, 6, 8):
        n = 6
        eye = np.eye(n)
        eye2 = np.eye(2 * n)
        B_list, C_list = [], []
        D = np.zeros((nt * 2 * n, nt * 2 * n), dtype=complex)
        R_prod = eye2.astype(complex)
        logdet_b = 0.0
        min_r = float("inf")
        for t in range(nt):
            x = 0.12 * rng.normal(size=(n, n))
            b_m = 1.25 * eye + x.T @ x
            c_m = 0.1 * (rng.normal(size=(n, n)) + 1.0j * rng.normal(size=(n, n)))
            j_inv = la.inv(b_m)
            v_m = -j_inv @ c_m
            r_t = np.block([[j_inv, v_m], [v_m.conj().T, b_m - c_m.conj().T @ v_m]])
            R_prod = r_t @ R_prod
            logdet_b += float(np.linalg.slogdet(b_m)[1])
            min_r = min(min_r, float(la.eigvalsh(r_t)[0]))
            sl_t = slice(2 * n * t, 2 * n * (t + 1))
            sl_prev = slice(2 * n * ((t - 1) % nt), 2 * n * (((t - 1) % nt) + 1))
            sl_next = slice(2 * n * ((t + 1) % nt), 2 * n * (((t + 1) % nt) + 1))
            D[sl_t, sl_t] = np.block([[b_m, c_m], [-c_m.conj().T, b_m]])
            D[sl_t, sl_prev] = (-1.0 if t > 0 else 1.0) * la.block_diag(eye, np.zeros((n, n)))
            D[sl_t, sl_next] = (1.0 if t + 1 == nt else -1.0) * la.block_diag(np.zeros((n, n)), eye)
            B_list.append(b_m)
            C_list.append(c_m)
        s_d, ld_d = np.linalg.slogdet(D)
        s_r, ld_r = np.linalg.slogdet(eye2 + R_prod)
        U_blocks = [b_m @ b_m + eye + c_m.real.T @ c_m.real for b_m, c_m in zip(B_list, C_list)]
        S_bos = la.block_diag(*U_blocks)
        for t in range(nt):
            j = (t + 1) % nt
            S_bos[n * t:n * (t + 1), n * j:n * (j + 1)] = -0.5 * (B_list[t] + B_list[j])
            S_bos[n * j:n * (j + 1), n * t:n * (t + 1)] = -0.5 * (B_list[t] + B_list[j])
        min_k_2b = min(float(la.eigvalsh(u - 2.0 * b)[0]) for u, b in zip(U_blocks, B_list))
        min_s_bos = float(la.eigvalsh(S_bos)[0])
        ld_err = abs(float(ld_d) - float(ld_r) - logdet_b)
        if not (min_r > 0.0 and ld_err < 1e-12 and min_k_2b > 0.0 and min_s_bos > 0.0):
            raise RuntimeError(f"Transfer factorization failed at nt={nt}: ld_err={ld_err}")
        tp_rows.append({
            "nt": nt, "min_R_eig": min_r, "phase_err": abs(complex(s_d - s_r)),
            "logdet_err": ld_err, "min_boson_K_minus_2B": min_k_2b, "min_boson_periodic_eig": min_s_bos,
        })

    # 2. IR & q=pi/4 Wilson stress moments (D=4, 5)
    stress = {}
    for d in (4, 5):
        ir20 = wilson_ir_analytic(d, 0.8, 20)
        ir32 = wilson_ir_analytic(d, 0.8, 32)
        if abs(ir20["T_cross"] - ir32["T_cross"]) > 1e-12:
            raise RuntimeError(f"Wilson IR quadrature not converged in D={d}")
        q_pi4 = {}
        for rho in (0, 1):
            q_pi4[f"rho_{rho}"] = {
                case: float(wilson_moments(d, 0.8, math.pi / 4.0, case, float(rho), 14).sum())
                for case in ("cross", "plus", "shift", "long", "trace")
            }
        stress[f"D{d}"] = {"IR": ir32, "q_pi_over_4": q_pi4}

    # 3. Direct finite-box FD cross-check (D=4 n=6, D=5 n=4, rho=0 & 1, time & rotated axes)
    I2 = np.eye(2); sx = np.array([[0., 1.], [1., 0.]]); sz = np.diag([1., -1.]); sy = np.array([[0., -1j], [1j, 0.]])
    G_w = [np.kron(a, b) for a, b in [(sx, I2), (sy, I2), (sz, sx), (sz, sy), (sz, sz)]]

    def direct_box_gamma(d: int, n: int, m: float, case: str, rho: float, axis: int, amp: float) -> float:
        q = 2.0 * math.pi / n
        a = np.arange(n, dtype=float)
        E = _wilson_source(d, case, axis)
        axes = [axis] + [j for j in range(d) if j != axis]
        k = (2.0 * a + 1.0) * math.pi / n - math.pi
        h = amp * np.cos(q * a)
        hh = amp * np.cos(q * (a + 0.5))
        r_e, U_e = la.eigh(E)
        F = (U_e * np.exp(-0.5 * h[:, None, None] * r_e)) @ U_e.T
        W_wt = np.sum((U_e ** 2) * np.exp(-h[:, None, None] * r_e), axis=-1) ** (0.5 * rho)
        W_wt[:, axis] = np.sum((U_e[axis] ** 2) * np.exp(-hh[:, None] * r_e), axis=1) ** (0.5 * rho)
        fac = np.exp(float(np.trace(E)) * h / 4.0)
        T = np.roll(np.eye(n), -1, axis=0)
        T[-1, 0] = -1.0
        sa = (T - T.T) / (2.0j)
        P_d = T - np.eye(n)
        lap = 0.5 * P_d.T @ (W_wt[:, axis, None] * P_d) + m * np.eye(n)
        ans = []
        for kt in product(k[:n // 2], repeat=d - 1):
            s_op = {axis: sa}
            A = lap.copy()
            for j, p_v in zip(axes[1:], kt):
                s_op[j] = math.sin(p_v) * np.eye(n)
                A += np.diag(W_wt[:, j] * (1.0 - math.cos(p_v)))
            B_m = (A @ A).astype(complex)
            D_m = np.kron(A, np.eye(4)).astype(complex)
            for j in range(d):
                X = sum(F[:, j, l, None] * s_op[l] for l in range(d))
                Y = fac[:, None] * X / fac
                B_m += Y.conj().T @ Y
                D_m += 0.5j * np.kron(X + X.conj().T, G_w[j])
            ans.append(4.0 * float(np.linalg.slogdet(B_m)[1]) - 2.0 * float(np.linalg.slogdet(D_m)[1]))
        return float(np.mean(ans)) / n

    max_direct_err = 0.0
    for d, n in ((4, 6), (5, 4)):
        for rho in (0, 1):
            for case in ("plus", "cross", "shift", "long", "trace"):
                an = float(wilson_moments(d, 0.8, 2.0 * math.pi / n, case, float(rho), n, box=True).sum())
                for ax in (0, d - 1):
                    v0 = direct_box_gamma(d, n, 0.8, case, float(rho), ax, 0.0)
                    v1 = (direct_box_gamma(d, n, 0.8, case, float(rho), ax, 0.02) - v0) / (0.02 ** 2)
                    v2 = (direct_box_gamma(d, n, 0.8, case, float(rho), ax, 0.01) - v0) / (0.01 ** 2)
                    fd_val = (4.0 * v2 - v1) / (3.0 * (math.sin(math.pi / n) ** 2))
                    max_direct_err = max(max_direct_err, abs(fd_val - an))
    if max_direct_err > 1e-8:
        raise RuntimeError(f"Wilson_Direct FD check exceeded tolerance: {max_direct_err}")

    # 4. Constant-clock extra-pole veto & Bond_Shift commuting repair
    clock_poles = {}
    for l_inv in (0.9, 1.1):
        for w_wt in (1.0, l_inv):
            m = 0.8
            roots = np.roots([w_wt * w_wt - l_inv * l_inv, -2.0 * w_wt * (m + w_wt), (m + w_wt) ** 2 + l_inv * l_inv])
            clock_poles[f"l_{l_inv:.1f}_w_{w_wt:.1f}"] = [float(np.real(r)) for r in roots]

    # Bond_Shift check (n=10)
    n_bs = 10
    T_bs = np.roll(np.eye(n_bs), -1, axis=0)
    T_bs[-1, 0] = -1.0
    f_bs = np.cos(2.0 * math.pi * np.arange(n_bs) / n_bs)
    g_bs = f_bs - np.roll(f_bs, -1)
    k_bs = np.array([0.54, 1.1, 0.87, -1.7])
    s_bs = np.sin(k_bs)
    b_bs = 1.0 + 0.8 + float(np.sum(1.0 - np.cos(k_bs)))
    I_bs = np.eye(n_bs)

    def bond_gram(h_val: float, kind: str) -> tuple[np.ndarray, np.ndarray]:
        a_arg = 1.0j * h_val * g_bs * s_bs[0]
        ph = np.exp(a_arg) if kind != "linear" else (1.0 + a_arg)
        F_b = ph[:, None] * T_bs
        X_b = F_b if kind != "frozen_wilson" else T_bs
        W_b = b_bs * I_bs - 0.5 * (X_b + X_b.conj().T)
        S_b = (F_b - F_b.conj().T) / (2.0j)
        A_b = np.kron(W_b, np.eye(4)) + 1.0j * np.kron(S_b, G_w[0]) + 1.0j * np.kron(I_bs, sum(a * g for a, g in zip(s_bs, G_w[1:])))
        B_b = W_b @ W_b + S_b @ S_b + float(s_bs @ s_bs) * I_bs
        return A_b, B_b

    h_bs = 0.008
    A0, B0 = bond_gram(0.0, "both")
    p_bs = np.exp(1.0j * h_bs * f_bs * s_bs[0])
    P_bs = np.repeat(p_bs, 4)
    bond_errs = {}
    for kind in ("both", "frozen_wilson", "linear"):
        Ak, Bk = bond_gram(h_bs, kind)
        u_err = float(la.norm(Ak - P_bs[:, None] * A0 * P_bs.conj()[None, :]) / la.norm(A0)) / (h_bs ** 2)
        v_err = float(la.norm(Bk - p_bs[:, None] * B0 * p_bs.conj()[None, :]) / la.norm(B0)) / (h_bs ** 2)
        bond_errs[kind] = {"F_norm_err_over_h2": u_err, "B_norm_err_over_h2": v_err}

    return {
        "transfer_product_factorization": tp_rows,
        "wilson_stress": stress,
        "wilson_direct_max_abs_err_20_cases": max_direct_err,
        "constant_clock_poles": clock_poles,
        "bond_shift_commuting_check": bond_errs,
    }


# ---------------------------------------------------------------------------
# Gate 1D: Thread_Ward + Tilt_Compare + Corner_Lapse verification
# ---------------------------------------------------------------------------
def _build_flat_mesh_data(d: int, n: int, seed: int) -> dict[str, Any]:
    L = np.array([8.0] + [7.0 - d] * (d - 1), dtype=float)
    mesh = s10n.make_relaxed_nd_mesh(d, n, L, seed, n_lloyd=8)
    ids = mesh["sids"]
    vol = mesh["vols0"]
    v_nod = np.bincount(ids.ravel(), np.repeat(vol / (d + 1), d + 1))
    pref = np.sqrt(vol[:, None] / v_nod[ids])
    signs = (-1.0) ** mesh["tvecs"].sum(axis=-1)
    pos = np.zeros((n, d), dtype=float)
    pos[ids.ravel()] = (mesh["coords"] - mesh["tvecs"] * L).reshape(-1, d)

    def make_grad(sign_arr: Any) -> list[sp.csr_matrix]:
        rows = np.repeat(np.arange(len(vol)), d + 1)
        return [
            sp.coo_matrix(((pref * mesh["dlam"][:, :, j] * sign_arr).ravel(), (rows, ids.ravel())), shape=(len(vol), n)).tocsr()
            for j in range(d)
        ]

    G_tw = make_grad(signs)
    G_unt = make_grad(1.0)
    Y = sum((a.T @ a).toarray() for a in G_tw)
    unt_lap = sum(a.T @ a for a in G_unt)
    lam, U = la.eigh(Y)
    return {
        "d": d, "n": n, "seed": seed, "L": L, "mesh": mesh, "ids": ids,
        "vol": vol, "v_nod": v_nod, "pref": pref, "signs": signs, "pos": pos,
        "G_tw": G_tw, "unt_lap": unt_lap, "Y": Y, "lam": lam, "U": U,
    }


def _thread_ward_check(data_3d_64: dict[str, Any]) -> dict[str, float]:
    m = data_3d_64["mesh"]
    L = data_3d_64["L"]
    ids = data_3d_64["ids"]
    v = data_3d_64["vol"]
    pref = data_3d_64["pref"]
    x = data_3d_64["pos"]
    n = data_3d_64["n"]
    T_cent = np.mean(m["coords"], axis=1)
    q = 2.0 * math.pi / L[0]
    k_freq = 3.0 * math.pi / 4.0
    chi_fn = lambda u: np.cos(q * u[..., 0]) / q
    sigma = chi_fn(T_cent)[:, None] - chi_fn(m["coords"])
    delta = T_cent[:, None, :] - m["coords"]
    b_harm = 0.17
    flux = 0.13 * delta[..., 1] * np.sin(q * (m["coords"][..., 0] + 0.5 * delta[..., 0])) * np.sinc(q * delta[..., 0] / (2.0 * math.pi))
    theta = np.array([0.73, -1.75, 2.02])
    rows = np.repeat(np.arange(len(v)), 4)

    def make_D(omega: np.ndarray, ph: np.ndarray = theta, order: int = 0) -> sp.csr_matrix:
        phase = np.exp(1.0j * (k_freq * omega + m["tvecs"] @ ph)) * ((1.0j * k_freq * sigma) ** order)
        return sum(
            sp.kron(sp.coo_matrix(((pref * m["dlam"][:, :, j] * phase).ravel(), (rows, ids.ravel())), shape=(len(v), n)), GAM5[j])
            for j in range(3)
        ).tocsr()

    def gram(a: sp.csr_matrix, b: sp.csr_matrix) -> np.ndarray:
        return (a.conj().T @ b).toarray()

    def orient(a: sp.csr_matrix) -> tuple[np.ndarray, np.ndarray]:
        y_e, u_e = la.eigh(gram(a, a))
        return (a @ ((u_e / np.sqrt(y_e)) @ u_e.conj().T)), y_e

    rel_err = lambda a, b: float(la.norm(a - b) / la.norm(b))
    base = flux + b_harm * delta[..., 0]
    a0 = make_D(base)
    u0, l0 = orient(a0)
    h = 0.11
    u_h, l_h = orient(make_D(base + h * sigma))
    fv = np.repeat(np.exp(1.0j * h * k_freq * chi_fn(x)), 4)
    ft = np.repeat(np.exp(1.0j * h * k_freq * chi_fn(T_cent)), 4)
    winding = theta.copy()
    winding[0] -= b_harm * k_freq * L[0]
    _, e_tw = orient(make_D(flux, winding))
    _, e_no_w = orient(make_D(flux))

    A0 = gram(a0, a0)
    a1 = make_D(base, order=1)
    a2 = make_D(base, order=2)
    X1 = gram(a1, a0) + gram(a0, a1)
    X2 = gram(a2, a0) + 2.0 * gram(a1, a1) + gram(a0, a2)
    dchi = 1.0j * k_freq * (np.repeat(chi_fn(x), 4)[:, None] - np.repeat(chi_fn(x), 4)[None, :])
    return {
        "polar_tilt_rel_err": rel_err(u_h, ft[:, None] * u0 * fv.conj()[None, :]),
        "eig_tilt_rel_err": rel_err(l_h, l0),
        "harmonic_as_twist_rel_err": rel_err(e_tw, l0),
        "ignored_winding_err": rel_err(e_no_w, l0),
        "first_op_deriv_rel_err": rel_err(X1, dchi * A0),
        "second_op_deriv_rel_err": rel_err(X2, (dchi ** 2) * A0),
        "omitted_quadratic_phase_err": rel_err(2.0 * gram(a1, a1), (dchi ** 2) * A0),
    }


def _tilt_4term_check(data: dict[str, Any], m: float = 0.8) -> dict[str, Any]:
    d = data["d"]
    L = data["L"]
    x0 = data["pos"][:, 0]
    t0 = data["mesh"]["cents"][:, 0]
    G = data["G_tw"]
    unt = data["unt_lap"]
    V = data["v_nod"]
    l = data["lam"]
    u = data["U"]
    q = 2.0 * math.pi / L[0]
    W = np.sqrt(V)
    D_unt = lambda y: unt.dot(W * y) / W
    M = lambda y: u.T @ (y[:, None] * u)
    J = lambda y: np.diag(M(y))
    dY = l[None, :] - l[:, None]
    P = np.sqrt(l[:, None] * l[None, :])
    Vol = float(L.prod())
    Lt = float(L[1])
    en = np.sqrt(l + m * m)

    def eval_phase(phase: float) -> tuple[dict[str, float], dict[str, dict[str, float]]]:
        f = np.cos(q * x0 + phase)
        c = np.cos(q * t0 + phase)
        fmat = M(f / q)
        C = 0.5 * M(D_unt(f / q))
        Ch = 0.5 * J(D_unt(f * f))
        av = J(f * f)

        def blk(a_i: int, b_i: int, z: np.ndarray) -> np.ndarray:
            return u.T @ ((G[a_i].T @ G[b_i].multiply(z[:, None])) @ u)

        A_blk = sum(blk(i, i, c / q) for i in range(d))
        R2 = (A_blk / P) ** 2
        for i in range(d):
            for j in range(i):
                ab = blk(i, j, c / q)
                R2 += ((ab - ab.T) / P) ** 2
        ar = sum(np.diag(blk(i, i, c * c)) for i in range(d)) / l
        p0 = av - ar
        p2 = (dY * (fmat ** 2 - R2)).sum(axis=1)
        ep = 0.5 * (l[None, :] + l[:, None]) * fmat - C
        Wmix = (dY * fmat * (A_blk - ep)).sum(axis=1)
        Wdiv = (dY * fmat * C - 2.0 * (C ** 2)).sum(axis=1)
        gap = l * p0 - Ch
        tad = {
            "endpoint_vs_centroid": float((gap @ (1.0 / en)) / (Vol * q * q)),
            "mass": float((m * m * p0 @ (1.0 / en)) / (Vol * q * q)),
            "total": float(((gap + m * m * p0) @ (1.0 / en)) / (Vol * q * q)),
        }
        p2_ep = p2 + (dY * (A_blk ** 2 - ep ** 2) / (l[:, None] * l[None, :])).sum(axis=1)
        p0_ep = Ch / l
        tilt_out = {}
        for a_cut in (1.4, 3.2):
            den = Vol * Lt * q * q * s11n.continuum_all_ap_torus_nd(d + 1, float(L[0]), Lt, m, a_cut)["T_tor"]
            w = (math.pi / Lt) * np.arange(1.0, 38.0 * Lt / (2.0 * a_cut * math.pi) + 3.0, 2.0)
            e_m = np.sqrt(l[None, :] + m * m + (w[:, None] ** 2))
            z_m = -8.0 * a_cut * kv(1, 2.0 * a_cut * e_m) / e_m
            Z0 = z_m.sum(axis=0)
            Z2 = (w ** 2) @ z_m
            tA = float((Z0 @ Ch + Z2 @ p0) / den)
            tB = float((Z0 @ Wdiv) / den)
            tC = float((Z0 @ Wmix) / den)
            tP = float(((Z2 + 0.5 * l * Z0) @ p2) / den)
            t_ep = float((Z0 @ (Ch + Wdiv) + Z2 @ p0_ep + (Z2 + 0.5 * l * Z0) @ p2_ep) / den)
            tilt_out[f"a_{a_cut:.1f}"] = {"A": tA, "B": tB, "C_mix": tC, "P": tP, "total": tA + tB + tC + tP, "edge_trace_ctrl": t_ep}
        return tad, tilt_out

    tad_c, tilt_c = eval_phase(0.0)
    tad_s, tilt_s = eval_phase(0.5 * math.pi)
    if abs(tad_c["total"] + tad_s["total"]) > 1e-10:
        raise RuntimeError(f"Tadpole cos+sin != 0: {tad_c['total']} + {tad_s['total']}")
    return {
        "d": d, "n_sites": data["n"], "seed": data["seed"],
        "bare_tadpole_cos": tad_c,
        "tilt_cos": tilt_c,
        "tilt_phase_mean_a3p2": 0.5 * (tilt_c["a_3.2"]["total"] + tilt_s["a_3.2"]["total"]),
        "tilt_phase_mean_a1p4": 0.5 * (tilt_c["a_1.4"]["total"] + tilt_s["a_1.4"]["total"]),
    }


def _corner_lapse_eval(data: dict[str, Any], q_harmonics: list[int], m: float = 0.8) -> dict[str, Any]:
    """Massive corner embedding D_m = D + m P: exact flat tadpole=0 and H_pp(q) across harmonics."""
    d = data["d"]
    n = data["n"]
    L = data["L"]
    ids = data["ids"]
    v = data["vol"]
    z = data["pref"] * data["signs"]
    pos = data["pos"]
    rows = np.repeat(np.arange(len(v)), d + 1)

    def make_m(a_arr: np.ndarray) -> sp.csr_matrix:
        return sp.coo_matrix((a_arr.ravel(), (rows, ids.ravel())), shape=(len(v), n)).tocsr()

    D_list = [make_m(z * data["mesh"]["dlam"][:, :, i]) for i in range(d)]
    P_op = make_m(z / (d + 1))
    C_list = [(P_op.T @ a).toarray() for a in D_list]
    lam = data["lam"]
    Q = data["U"]
    e = np.sqrt(lam + m * m)
    den = e[:, None] + e[None, :]
    prod = e[:, None] * e[None, :]
    Vol = float(L.prod())

    def G_channels(f: np.ndarray) -> list[tuple[np.ndarray, np.ndarray]]:
        avg = f[ids].mean(axis=1)
        WD = [a.multiply(avg[:, None]).tocsr() for a in D_list]
        B = sum((a.T @ b).toarray() for a, b in zip(D_list, WD)) + np.diag(m * m * f)
        out = [(B, np.eye(4, dtype=complex))]
        for i in range(d):
            r = f[:, None] * C_list[i]
            out.append((m * (r + r.T), GAM5[i]))
            for j in range(i):
                W = (D_list[i].T @ WD[j]).toarray()
                out.append((W - W.T, GAM5[i] @ GAM5[j]))
        return out

    base = G_channels(np.ones(n))
    flat_err = float(max(la.norm(X) for X, _ in base[1:]) / la.norm(base[0][0]))

    def eval_f(f: np.ndarray) -> tuple[float, float, float]:
        f0 = Q.T @ (f[:, None] * Q)
        chs = [(Q.T @ A @ Q, R) for A, R in G_channels(f)]
        B = chs[0][0]
        bos_tad = float(np.sum(e * np.diag(f0) + np.diag(B) / e))
        diag_f = np.zeros(n, dtype=complex)
        W2 = np.zeros((n, n), dtype=float)
        for j_idx, (A, R) in enumerate(chs):
            F_m = 0.5 * (A / e[:, None] + (e[:, None] * f0 if j_idx == 0 else 0.0))
            diag_f += np.trace(R) * np.diag(F_m)
            sgn = 1.0 if la.norm(R - R.conj().T) < 1e-10 else -1.0
            W2 += np.abs(F_m - sgn * F_m.T) ** 2
        fer_tad = float(-0.5 * diag_f.sum().real)
        hb = float(-np.sum((np.abs(B - prod * f0) ** 2) / (prod * den)))
        hf = float(-np.sum(W2 / den))
        return abs(bos_tad + fer_tad), hb, hf

    rng = np.random.default_rng(data["seed"])
    rand_tad, _, _ = eval_f(rng.uniform(-1.0, 1.0, n))
    harm_rows = []
    for k_h in q_harmonics:
        qk = k_h * 2.0 * math.pi / float(L[0])
        tad_k, hb_k, hf_k = eval_f(np.cos(qk * pos[:, 0]))
        norm_fac = Vol * qk * qk
        harm_rows.append({
            "harmonic": k_h, "q": qk, "tadpole_abs": tad_k,
            "Hpp_B": hb_k / norm_fac, "Hpp_F": hf_k / norm_fac,
            "Hpp_total": (hb_k + hf_k) / norm_fac,
        })
    return {
        "d": d, "n_sites": n, "seed": data["seed"], "L0": float(L[0]),
        "flat_orthogonality_err": flat_err, "random_lapse_tadpole_abs": rand_tad,
        "harmonics": harm_rows,
    }


# ---------------------------------------------------------------------------
# Gate 2: CONSTRUCTIVE TEST OF OPTION (a) — Proper-Time Transfer T_n^(N_n)
#         + Full Bond Translation (PT-Wilson, rho=0, m=0.8)
# ---------------------------------------------------------------------------
def _boson_symplectic_and_mehler(Ns: np.ndarray, Omegas: np.ndarray) -> tuple[float, float]:
    """Compute exact 1-oscillator log Z^(-1) via (1) 2x2 symplectic transfer and (2) explicit Mehler determinant."""
    nt = len(Ns)
    S_tot = np.eye(2, dtype=float)
    for n in range(nt):
        x = float(Ns[n] * Omegas[n])
        ch = math.cosh(x)
        sh = math.sinh(x)
        S_n = np.array([[ch, sh / Omegas[n]], [Omegas[n] * sh, ch]], dtype=float)
        S_tot = S_n @ S_tot
    gamma_symp = 0.5 * math.log(float(np.trace(S_tot)) - 2.0)

    # Direct explicit n_t x n_t periodic Mehler action matrix
    A = np.zeros((nt, nt), dtype=float)
    pref_log = 0.0
    for n in range(nt):
        x = float(Ns[n] * Omegas[n])
        sh = math.sinh(x)
        ch = math.cosh(x)
        w_n = Omegas[n] / sh
        pref_log += 0.5 * math.log(sh / Omegas[n])
        nxt = (n + 1) % nt
        A[n, n] += w_n * ch
        A[nxt, nxt] += w_n * ch
        A[n, nxt] -= w_n
        A[nxt, n] -= w_n
    _, ld = np.linalg.slogdet(A)
    gamma_mehler = pref_log + 0.5 * float(ld)
    return gamma_symp, gamma_mehler


def _stable_logdet_i_plus_prod(mats: list[np.ndarray]) -> float:
    """Overflow- and conditioning-safe log|det(I + M_{nt-1} ... M_0)| via BSS column-ordered QR."""
    n = mats[0].shape[0]
    Q = np.eye(n, dtype=complex)
    log_d = np.zeros(n, dtype=float)
    V = np.eye(n, dtype=complex)
    for M in mats:
        # Order columns descending by log_d so Householder QR preserves small scales down to 1e-200
        ord_idx = np.argsort(-log_d)
        Q = Q[:, ord_idx]
        log_d = log_d[ord_idx]
        V = V[ord_idx, :]
        shift = float(log_d[0])
        C = (M @ Q) * np.exp(log_d - shift)[None, :]
        Q_new, R_new = la.qr(C)
        diag_r = np.diag(R_new)
        scales = np.abs(diag_r)
        phases = np.where(scales > 0.0, diag_r / np.where(scales > 0.0, scales, 1.0), 1.0)
        Q = Q_new * phases[None, :]
        R_norm = (R_new / phases[:, None]) / np.where(scales > 0.0, scales, 1.0)[:, None]
        log_d = np.log(np.maximum(scales, 1e-300)) + shift
        V = R_norm @ V
    # prod = Q @ diag(exp(log_d)) @ V (row permutations break upper-triangularity of V,
    # so we invert V directly and retain log|det(V)| explicitly).
    # Split exp(log_d) = D_hi * D_lo:
    # det(I + Q D_hi D_lo V) = det(Q) det(D_hi) det(V) det(D_hi^-1 Q^dag V^-1 + D_lo)
    log_hi = np.maximum(log_d, 0.0)
    log_lo = np.minimum(log_d, 0.0)
    V_inv = la.inv(V)
    _, ld_v = np.linalg.slogdet(V)
    mat_mid = (np.exp(-log_hi)[:, None] * (Q.conj().T @ V_inv)) + np.diag(np.exp(log_lo))
    _, ld_mid = np.linalg.slogdet(mat_mid)
    return float(np.sum(log_hi) + ld_v + ld_mid)


def _pt_wilson_slice_gamma(
    d: int,
    m: float,
    Ns: np.ndarray,
    h_slice: np.ndarray,
    b_shift: np.ndarray,
    case: str,
    n_q_trans: int = 8,
    use_bond_translation: bool = True,
    boson_mode: str = "mehler",
) -> dict[str, float]:
    """Exact Proper-Time Wilson Transfer (rho=0) for 8 real scalars + 2 conjugate 4-comp Dirac seas.

    Ns: shape (nt,) positive proper-time step lengths
    h_slice: shape (nt,) spatial metric amplitude along case ('plus', 'cross', 'trace', 'none')
    b_shift: shape (nt,) transverse shift b_{n+1/2} along axis 1 (x_1)
    boson_mode: 'mehler' (exact proper-time harmonic oscillator e^(-N_n H_B,n), periodic),
                'mehler_ap' (AP cross-check matching AP fermion thermal BC), or
                'Q_B_unit' (original discrete Q_B at Ns==1 for direct comparison)
    """
    pi = math.pi
    nt = len(Ns)
    grid = (2.0 * np.arange(n_q_trans) + 1.0) * pi / n_q_trans - pi
    wt = 1.0 / (n_q_trans ** (d - 1))
    I2 = np.eye(2, dtype=complex)
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
    sy = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=complex)
    sz = np.diag([1.0, -1.0]).astype(complex)
    M_list = [I2, 1.0j * sx, 1.0j * sy, 1.0j * sz][:d - 1]

    E_sp = np.zeros((d - 1, d - 1), dtype=float)
    if case == "plus":
        E_sp[0, 0] = 1.0
        E_sp[1, 1] = -1.0
    elif case == "cross":
        E_sp[0, 1] = 1.0
        E_sp[1, 0] = 1.0
    elif case == "trace":
        E_sp = np.eye(d - 1)
    elif case != "none":
        raise ValueError(case)
    e_vals_sp, U_sp = la.eigh(E_sp)
    coframes = np.einsum("ij,nj,kj->nik", U_sp, np.exp(-0.5 * h_slice[:, None] * e_vals_sp[None, :]), U_sp)

    T_tot = float(np.sum(Ns))
    eye2 = np.eye(2, dtype=complex)
    gamma_tot = 0.0
    gamma_f_tot = 0.0
    gamma_b_tot = 0.0
    min_r_eig = float("inf")

    for kt in product(grid, repeat=d - 1):
        kv_vec = np.array(kt, dtype=float)
        s_vec = np.sin(kv_vec)
        B = 1.0 + m + float(np.sum(1.0 - np.cos(kv_vec)))
        v_n = coframes @ s_vec
        v_sq = np.sum(v_n * v_n, axis=1)
        Omegas = np.arccosh((1.0 + B * B + v_sq) / (2.0 * B))

        # Fermion proper-time transfer product via overflow-safe UDV stabilization
        mats_f = []
        for n in range(nt):
            C_n = 1.0j * sum(v_n[n, j] * M_list[j] for j in range(d - 1))
            R_n = np.block([
                [(1.0 / B) * eye2, -(1.0 / B) * C_n],
                [-(1.0 / B) * C_n.conj().T, (B + v_sq[n] / B) * eye2],
            ])
            ew, ev = la.eigh(R_n)
            min_r_eig = min(min_r_eig, float(ew[0]))
            R_pow = (ev * (ew ** Ns[n])) @ ev.conj().T
            if use_bond_translation and abs(b_shift[n]) > 0.0:
                u_phase = complex(math.cos(b_shift[n] * s_vec[0]), -math.sin(b_shift[n] * s_vec[0]))
                R_pow = u_phase * R_pow
            mats_f.append(R_pow)
        ld_f = _stable_logdet_i_plus_prod(mats_f)
        gf = -4.0 * T_tot * math.log(B) - 2.0 * ld_f

        # Boson proper-time transfer (8 real oscillators) via overflow-safe scaled symplectic product
        if boson_mode in ("mehler", "mehler_ap"):
            S_sc = np.eye(2, dtype=float)
            log_sc = 0.0
            for n in range(nt):
                x_e = float(Ns[n] * Omegas[n])
                # Factor out exp(x_e): cosh(x_e) e^(-x_e) = (1 + e^(-2x))/2, sinh(x_e) e^(-x_e) = (1 - e^(-2x))/2
                em2 = math.exp(-2.0 * x_e)
                ch_s = 0.5 * (1.0 + em2)
                sh_s = 0.5 * (1.0 - em2)
                S_n = np.array([[ch_s, sh_s / Omegas[n]], [Omegas[n] * sh_s, ch_s]], dtype=float)
                S_sc = S_n @ S_sc
                log_sc += x_e
                norm_s = float(np.max(np.abs(S_sc)))
                S_sc /= norm_s
                log_sc += math.log(norm_s)
            phi_tot = float(np.sum(b_shift) * s_vec[0]) if use_bond_translation else 0.0
            sgn_bc = -2.0 if boson_mode == "mehler" else +2.0
            tr_sc = float(np.trace(S_sc)) + sgn_bc * math.cos(phi_tot) * math.exp(-log_sc)
            gb = 4.0 * T_tot * math.log(B) + 4.0 * (log_sc + math.log(tr_sc))
        elif boson_mode == "Q_B_unit":
            # Exact discrete Q_B tridiagonal matrix at N_n == 1 (AP time to match Wilson_Direct, or periodic)
            # Use periodic time for bosons so static limit matches Mehler exactly!
            A_q = np.zeros((nt, nt), dtype=complex)
            for n in range(nt):
                A_q[n, n] = 1.0 + B * B + v_sq[n]
                nxt = (n + 1) % nt
                ph = complex(math.cos(b_shift[n] * s_vec[0]), -math.sin(b_shift[n] * s_vec[0])) if use_bond_translation else 1.0
                A_q[n, nxt] = -B * ph
                A_q[nxt, n] = -B * ph.conjugate()
            _, ld_b = np.linalg.slogdet(A_q)
            gb = 4.0 * float(ld_b)
        else:
            raise ValueError(boson_mode)

        gamma_f_tot += wt * gf
        gamma_b_tot += wt * gb
        gamma_tot += wt * (gf + gb)

    return {
        "Gamma_per_vol_time": gamma_tot / T_tot,
        "Gamma_F": gamma_f_tot / T_tot,
        "Gamma_B": gamma_b_tot / T_tot,
        "min_R_eig": min_r_eig,
    }


def _wilson_transfer_static_lapse_current_q(d: int, m: float, q_list: list[float], n_q: int = 16) -> dict[str, Any]:
    """Current.md vacuum energy-current spectral sum on exact positive Wilson transfer H_W = log R.

    Tests static spatially varying lapse N(x) = 1 + eps cos(q x_1) on the 3+1D & 4+1D
    exact positive Wilson transfer Hamiltonian H_F(k) = log R(k) (eigenvalues +/- E(k))
    and matched bosonic frequency Omega_B(k) = E(k):
      - Fermion symmetric lapse H_F[N] = (1/2) {N, H_F}
      - Boson symmetric endpoint lapse W_N = (1/2) {N, Omega_B^2}
      - Broken control: mismatched static mass/potential weight W_N_bad = N Omega_B^2 (unpaired)
        or non-commuting local gradient mismatch (e.g., B(k) N B(k') - Omega^2) giving O(1) as q->0!
    Exact 2nd-order perturbation theory for real cosine f(x) = cos(q x_1) in the full
    8+8 normalization (8 real scalars + 2 conjugate 4-component Dirac seas, per unit time):
      - Boson (8 real scalars):
          -E_B''[cos]/(V q_hat^2) = < |W(k,k') - E(k)E(k')|^2 / (E(k)E(k')(E(k)+E(k'))) > / q_hat^2
          (8 real scalars * (1/4 per real scalar) * (1/2 real-cosine Fourier weight) = 1.0).
      - Fermion (2 conjugate 4-comp seas):
          Tr_4[P_+(k') P_-(k)] = Tr_4[((I+h')/2)((I-h)/2)] = 1 - u(k') . u(k)
          -E_F''[cos]/(V q_hat^2) = 2 * < ((E'-E)/2)^2 * (1 - u'.u) / (E+E') > / q_hat^2
          (2 conjugate seas * (2 from 2nd-order PT) * (1/2 real-cosine weight) = 2.0).
    Verified directly below against finite-box finite differences on a 1D slice!
    """
    pi = math.pi
    x, w = np.polynomial.legendre.leggauss(n_q)
    k1_grid = np.r_[0.5 * pi * (x + 1.0), -0.5 * pi * (x + 1.0)]
    w1_grid = np.r_[0.5 * w, 0.5 * w] * 0.5
    kt_grid = 0.5 * pi * (x + 1.0)
    wt_grid = 0.5 * w

    ks_t = np.meshgrid(*([kt_grid] * (d - 2)), indexing="ij")
    ws_t = np.meshgrid(*([wt_grid] * (d - 2)), indexing="ij")
    vt = np.prod(ws_t, axis=0).ravel()
    rt_sum = sum(1.0 - np.cos(k.ravel()) for k in ks_t)
    st_sq = sum(np.sin(k.ravel()) ** 2 for k in ks_t)

    # Direct finite-box FD verification of the exact Boson (coeff 1.0) and Fermion (coeff 2.0)
    # real-cosine formulas at one fixed transverse momentum k_perp on a 1D n_x = 8 AP ring!
    fd_check = None
    if d == 4:
        n_fd = 8
        q_fd = 2.0 * pi / n_fd
        qhat_fd_sq = 4.0 * (math.sin(0.5 * q_fd) ** 2)
        k_ap = (2.0 * np.arange(n_fd) + 1.0) * pi / n_fd - pi
        kp_fixed = np.array([0.55, -0.92])
        r_fix = float(np.sum(1.0 - np.cos(kp_fixed)))
        s_fix = float(np.sum(np.sin(kp_fixed) ** 2))
        I2 = np.eye(2, dtype=complex); sx = np.array([[0., 1.], [1., 0.]], dtype=complex)
        sy = np.array([[0., -1j], [1j, 0.]], dtype=complex); sz = np.diag([1., -1.]).astype(complex)
        M_fd = [I2, 1.0j * sx, 1.0j * sy]
        # Build momentum-space diagonal H_F(k) = log R(k) (4*n_fd x 4*n_fd) and Omega_B(k) (n_fd x n_fd)
        E_ap = np.zeros(n_fd, dtype=float)
        H_F_k = np.zeros((4 * n_fd, 4 * n_fd), dtype=complex)
        for idx, k1 in enumerate(k_ap):
            B_v = 1.0 + m + (1.0 - math.cos(k1)) + r_fix
            v_v = np.array([math.sin(k1), math.sin(kp_fixed[0]), math.sin(kp_fixed[1])])
            v2_v = float(v_v @ v_v)
            E_ap[idx] = math.acosh((1.0 + B_v * B_v + v2_v) / (2.0 * B_v))
            C_v = 1.0j * sum(v_v[j] * M_fd[j] for j in range(3))
            R_v = np.block([[(1.0 / B_v) * I2, -(1.0 / B_v) * C_v], [-(1.0 / B_v) * C_v.conj().T, (B_v + v2_v / B_v) * I2]])
            ew_v, ev_v = la.eigh(R_v)
            H_F_k[4 * idx:4 * idx + 4, 4 * idx:4 * idx + 4] = (ev_v * np.log(ew_v)) @ ev_v.conj().T
        # Real-space cosine f(x) = cos(q_fd x) in AP momentum basis: shifts k -> k +/- q_fd with weight 1/2
        U_ft = np.exp(-1.0j * np.outer(k_ap, np.arange(n_fd))) / math.sqrt(n_fd)
        f_x = np.cos(q_fd * np.arange(n_fd))
        f_k = U_ft @ np.diag(f_x) @ U_ft.conj().T
        F_k4 = np.kron(f_k, np.eye(4, dtype=complex))
        Om2 = np.diag(E_ap ** 2)
        W_sym = 0.5 * (f_k @ Om2 + Om2 @ f_k)
        H_F_pert = 0.5 * (F_k4 @ H_F_k + H_F_k @ F_k4)

        def e_box(eps_v: float) -> tuple[float, float]:
            N_x = U_ft @ np.diag(np.sqrt(1.0 + eps_v * f_x)) @ U_ft.conj().T
            # 8 real scalars: E_B = 8 * (1/2) Tr sqrt(sqrt(N) (Om2 + eps W_sym) sqrt(N)) = 4 Tr sqrt(...)
            eb = 4.0 * float(np.sum(np.sqrt(la.eigvalsh(N_x @ (Om2 + eps_v * W_sym) @ N_x))))
            # 2 conjugate 4-comp Dirac seas: E_F = -2 * (1/2) Tr|H_F + eps H_F_pert| = -Tr|...|
            ef = -float(np.sum(np.abs(la.eigvalsh(H_F_k + eps_v * H_F_pert))))
            return eb, ef

        h_step = 0.004
        eb0, ef0 = e_box(0.0)
        eb_p1, ef_p1 = e_box(h_step); eb_m1, ef_m1 = e_box(-h_step)
        eb_p2, ef_p2 = e_box(0.5 * h_step); eb_m2, ef_m2 = e_box(-0.5 * h_step)
        d2_b = (4.0 * ((eb_p2 + eb_m2 - 2.0 * eb0) / ((0.5 * h_step) ** 2)) - ((eb_p1 + eb_m1 - 2.0 * eb0) / (h_step ** 2))) / 3.0
        d2_f = (4.0 * ((ef_p2 + ef_m2 - 2.0 * ef0) / ((0.5 * h_step) ** 2)) - ((ef_p1 + ef_m1 - 2.0 * ef0) / (h_step ** 2))) / 3.0
        hpp_b_fd = -d2_b / (n_fd * qhat_fd_sq)
        hpp_f_fd = -d2_f / (n_fd * qhat_fd_sq)
        # Compare against exact analytic sum over the same n_fd AP modes
        an_b = 0.0
        an_f = 0.0
        for idx, k1 in enumerate(k_ap):
            k1p = k1 + q_fd
            B1 = 1.0 + m + (1.0 - math.cos(k1)) + r_fix
            B2 = 1.0 + m + (1.0 - math.cos(k1p)) + r_fix
            v2_1 = math.sin(k1) ** 2 + s_fix
            v2_2 = math.sin(k1p) ** 2 + s_fix
            E1 = math.acosh((1.0 + B1 * B1 + v2_1) / (2.0 * B1))
            E2 = math.acosh((1.0 + B2 * B2 + v2_2) / (2.0 * B2))
            an_b += (0.25 * ((E2 - E1) ** 4) / (E1 * E2 * (E1 + E2))) / n_fd
            uz1 = (1.0 - B1 * B1 - v2_1) / (2.0 * B1 * math.sinh(E1))
            uz2 = (1.0 - B2 * B2 - v2_2) / (2.0 * B2 * math.sinh(E2))
            udot = uz1 * uz2 + (math.sin(k1) * math.sin(k1p) + s_fix) / (B1 * B2 * math.sinh(E1) * math.sinh(E2))
            an_f += 2.0 * (0.25 * ((E2 - E1) ** 2) * max(0.0, 1.0 - udot) / (E1 + E2)) / n_fd
        err_b_fd = abs(hpp_b_fd - an_b / qhat_fd_sq)
        err_f_fd = abs(hpp_f_fd - an_f / qhat_fd_sq)
        if max(err_b_fd, err_f_fd) > 1e-8:
            raise RuntimeError(f"Gate 2C 1D FD verification failed: err_b={err_b_fd}, err_f={err_f_fd}")
        fd_check = {"n_x": n_fd, "hpp_b_fd": hpp_b_fd, "hpp_b_analytic": an_b / qhat_fd_sq, "err_b": err_b_fd,
                    "hpp_f_fd": hpp_f_fd, "hpp_f_analytic": an_f / qhat_fd_sq, "err_f": err_f_fd}

    rows = []
    for q in q_list:
        qhat_sq = 4.0 * (math.sin(0.5 * q) ** 2)
        hpp_b_sym = 0.0
        hpp_f_sym = 0.0
        hpp_b_broken = 0.0
        for k1, wk1 in zip(k1_grid, w1_grid):
            k1p = k1 + q
            s1, s1p = math.sin(k1), math.sin(k1p)
            B = 1.0 + m + (1.0 - math.cos(k1)) + rt_sum
            Bp = 1.0 + m + (1.0 - math.cos(k1p)) + rt_sum
            v2 = s1 * s1 + st_sq
            v2p = s1p * s1p + st_sq
            E = np.arccosh((1.0 + B * B + v2) / (2.0 * B))
            Ep = np.arccosh((1.0 + Bp * Bp + v2p) / (2.0 * Bp))
            den = E + Ep

            # Boson (8 real scalars, real cosine): coeff = 1.0, |W_sym - E Ep|^2 = (Ep - E)^4 / 4
            num_b = 0.25 * ((Ep - E) ** 4)
            hpp_b_sym += wk1 * float(np.sum(vt * num_b / (E * Ep * den)))

            # Fermion (2 conjugate 4-comp seas, real cosine): coeff = 2.0, Tr_4[P_+(k') P_-(k)] = 1 - u . u'
            uz = (1.0 - B * B - v2) / (2.0 * B * np.sinh(E))
            uzp = (1.0 - Bp * Bp - v2p) / (2.0 * Bp * np.sinh(Ep))
            u_dot = uz * uzp + (s1 * s1p + st_sq) / (B * Bp * np.sinh(E) * np.sinh(Ep))
            tr_pp_pm = np.maximum(0.0, 1.0 - u_dot)
            num_f = 0.25 * ((Ep - E) ** 2) * tr_pp_pm
            hpp_f_sym += wk1 * float(np.sum(vt * num_f / den))

            # Prescribed broken O(q) mismatch control: |W_bad - E Ep|^2 = (sin(k1') - sin(k1))^2 * E * Ep,
            # leaving a finite O(1) susceptibility as q -> 0!
            num_bad = ((s1p - s1) ** 2) * (E * Ep)
            hpp_b_broken += wk1 * float(np.sum(vt * num_bad / (E * Ep * den)))

        hb_out = hpp_b_sym / qhat_sq
        hf_out = 2.0 * hpp_f_sym / qhat_sq
        htot_out = hb_out + hf_out
        rows.append({
            "q": q,
            "Hpp_B_sym": hb_out,
            "Hpp_F_sym": hf_out,
            "Hpp_total_sym": htot_out,
            "Hpp_over_q2_sym": htot_out / (q * q),
            "Hpp_broken_O_q_mismatch": hpp_b_broken / qhat_sq,
        })
    return {
        "d": d, "m": m,
        "sign_convention": "positive susceptibility -E_0''[cos]/(V q_hat^2) >= 0 (full 8+8 copy normalization)",
        "direct_1d_fd_verification": fd_check,
        "rows": rows,
    }


def gate2_proper_time_transfer() -> dict[str, Any]:
    # 2A: Exact symplectic vs direct Mehler cross-check on random non-uniform (Ns, Omegas)
    rng = np.random.default_rng(1202)
    mehler_checks = []
    for nt in (4, 6, 8):
        Ns = rng.uniform(0.5, 1.7, size=nt)
        Omegas = rng.uniform(0.6, 2.4, size=nt)
        gs, gm = _boson_symplectic_and_mehler(Ns, Omegas)
        if abs(gs - gm) > 1e-13:
            raise RuntimeError(f"Symplectic vs Mehler mismatch: {gs} vs {gm}")
        mehler_checks.append({"nt": nt, "gamma_symp": gs, "gamma_mehler": gm, "abs_err": abs(gs - gm)})

    # 2B: Full PT-Wilson (rho=0, m=0.8) tests in D=4 (3+1D) and D=5 (4+1D)
    pt_results = {}
    for d, nt, n_tr in ((4, 6, 6), (5, 6, 4)):
        q = 2.0 * math.pi / nt
        a_idx = np.arange(nt, dtype=float)
        ones_n = np.ones(nt, dtype=float)
        zeros = np.zeros(nt, dtype=float)

        # (i) Constant clock N != 1 positivity & flat-vacuum cancellation:
        #   - AP-matched boson+fermion cancels identically at finite nt=6 (<1e-13)
        #   - Physical periodic boson + AP fermion has thermal Casimir O(e^(-m N nt)),
        #     verified vanishing in the physical vacuum limit nt_vac = 40 (<1e-9)!
        clock_rows = []
        zeros_vac = np.zeros(40, dtype=float)
        for N_const in (0.7, 0.9, 1.0, 1.1, 1.5):
            r_ap = _pt_wilson_slice_gamma(d, 0.8, np.full(nt, N_const), zeros, zeros, "none", n_q_trans=n_tr, boson_mode="mehler_ap")
            r_phys_vac = _pt_wilson_slice_gamma(d, 0.8, np.full(40, N_const), zeros_vac, zeros_vac, "none", n_q_trans=n_tr, boson_mode="mehler")
            if r_ap["min_R_eig"] <= 0.0 or abs(r_ap["Gamma_per_vol_time"]) > 1e-12 or abs(r_phys_vac["Gamma_per_vol_time"]) > 1e-8:
                raise RuntimeError(f"PT-Wilson constant clock failed at N={N_const}: ap={r_ap}, vac={r_phys_vac}")
            clock_rows.append({
                "N": N_const,
                "Gamma_AP_matched_nt6": r_ap["Gamma_per_vol_time"],
                "Gamma_phys_periodic_vac_nt40": r_phys_vac["Gamma_per_vol_time"],
                "min_R_eig": r_ap["min_R_eig"],
            })

        # Helper for 4th-order Richardson 2nd derivative wrt amplitude h matching Wilson_Direct normalization
        def hess_from_fn(fn) -> float:
            v0 = fn(0.0)
            s1 = (fn(0.02) + fn(-0.02) - 2.0 * v0) / (2.0 * (0.02 ** 2))
            s2 = (fn(0.01) + fn(-0.01) - 2.0 * v0) / (2.0 * (0.01 ** 2))
            return float((4.0 * s2 - s1) / (3.0 * (math.sin(0.5 * q) ** 2)))

        # (ii) Time-axis longitudinal strain / fixed-sum lapse redistribution N_n = 1 + amp * cos(q n)
        # (fixed sum T_tot = nt preserves temperature at finite nt for physical periodic bosons + AP fermions!)
        h_long_t = hess_from_fn(
            lambda amp: _pt_wilson_slice_gamma(d, 0.8, 1.0 + amp * np.cos(q * a_idx), zeros, zeros, "none", n_q_trans=n_tr, boson_mode="mehler")["Gamma_per_vol_time"]
        )
        # Also test exponential lapse g_00(t) with AP-matched boson (no thermal T-shift)
        h_long_t_exp_ap = hess_from_fn(
            lambda amp: _pt_wilson_slice_gamma(d, 0.8, np.exp(0.5 * amp * np.cos(q * a_idx)), zeros, zeros, "none", n_q_trans=n_tr, boson_mode="mehler_ap")["Gamma_per_vol_time"]
        )

        # (iii) Time-axis pure shift b_{n+1/2} = chi_{n+1} - chi_n
        chi_t = np.cos(q * a_idx)
        b_pure = np.roll(chi_t, -1) - chi_t
        h_shift_t = hess_from_fn(
            lambda amp: _pt_wilson_slice_gamma(d, 0.8, ones_n, zeros, amp * b_pure, "none", n_q_trans=n_tr, use_bond_translation=True)["Gamma_per_vol_time"]
        )

        # (iv) Time-axis TT+ and TTx (both Mehler proper-time boson AND Q_B_unit boson at N==1!)
        h_tt_plus_mehler = hess_from_fn(
            lambda amp: _pt_wilson_slice_gamma(d, 0.8, ones_n, amp * np.cos(q * a_idx), zeros, "plus", n_q_trans=n_tr, boson_mode="mehler")["Gamma_per_vol_time"]
        )
        h_tt_cross_mehler = hess_from_fn(
            lambda amp: _pt_wilson_slice_gamma(d, 0.8, ones_n, amp * np.cos(q * a_idx), zeros, "cross", n_q_trans=n_tr, boson_mode="mehler")["Gamma_per_vol_time"]
        )
        h_tt_plus_qb = hess_from_fn(
            lambda amp: _pt_wilson_slice_gamma(d, 0.8, ones_n, amp * np.cos(q * a_idx), zeros, "plus", n_q_trans=n_tr, boson_mode="Q_B_unit")["Gamma_per_vol_time"]
        )
        h_tt_cross_qb = hess_from_fn(
            lambda amp: _pt_wilson_slice_gamma(d, 0.8, ones_n, amp * np.cos(q * a_idx), zeros, "cross", n_q_trans=n_tr, boson_mode="Q_B_unit")["Gamma_per_vol_time"]
        )
        # Spatial trace in PT-Wilson (Mehler)
        h_trace_mehler = hess_from_fn(
            lambda amp: _pt_wilson_slice_gamma(d, 0.8, ones_n, amp * np.cos(q * a_idx), zeros, "trace", n_q_trans=n_tr, boson_mode="mehler")["Gamma_per_vol_time"]
        )

        # (v) Time-chart invariance on a physical TT+ wave:
        # Compare uniform slices tau_n = n vs reparametrized slices tau_n = n + 0.15 * sin(q n)
        # (non-uniform N_n = tau_{n+1} - tau_n, evaluating TT wave at midpoint bar_tau_n = (tau_n + tau_{n+1})/2)
        tau_reparam = a_idx + 0.15 * np.sin(q * a_idx)
        tau_next = np.r_[tau_reparam[1:], float(nt) + tau_reparam[0]]
        Ns_reparam = tau_next - tau_reparam
        tau_mid = 0.5 * (tau_reparam + tau_next)
        # Also evaluate uniform-chart baseline at midpoint (a_idx + 0.5) so both are midpoint-sampled!
        h_tt_unif_mid = hess_from_fn(
            lambda amp: _pt_wilson_slice_gamma(d, 0.8, ones_n, amp * np.cos(q * (a_idx + 0.5)), zeros, "plus", n_q_trans=n_tr, boson_mode="mehler")["Gamma_per_vol_time"]
        )
        h_tt_reparam_mid = hess_from_fn(
            lambda amp: _pt_wilson_slice_gamma(d, 0.8, Ns_reparam, amp * np.cos(q * tau_mid), zeros, "plus", n_q_trans=n_tr, boson_mode="mehler")["Gamma_per_vol_time"]
        )

        # (vi) Nonparallel two-wave mixed gate: time-varying N_n(t) (longitudinal at q_t) on top of
        # a STATIC spatially varying TT+ background h_x(x_1) = 0.06 * cos(q_x x_1) (physical at q_x,
        # tested at one representative transverse momentum k_perp)!
        # Exact check on a 1D-x_1 x (d-2)-transverse spatial block of size n_x = 6 (D=4) or 4 (D=5):
        # Since h_x(x_1) is static, R(h_x) is independent of t_n, so R^(N_n) commutes across slices!
        # We verify explicitly with full non-diagonal (4*n_x) x (4*n_x) spatial matrices!
        n_x = n_tr
        T_x = np.roll(np.eye(n_x), -1, axis=0)
        T_x[-1, 0] = -1.0
        s_x = (T_x - T_x.T) / (2.0j)
        P_x = T_x - np.eye(n_x)
        q_x = 2.0 * math.pi / n_x
        x_idx = np.arange(n_x, dtype=float)
        h_x_prof = 0.06 * np.cos(q_x * x_idx)
        # Spatial TT+ in transverse planes (x_2, x_3) varying along x_1 (so g_{22} = e^{+h_x}, g_{33} = e^{-h_x}, det=1):
        # Pick one representative transverse momentum k_perp = (pi/n_x, 3*pi/n_x, ...)
        k_perp = np.array([(2 * j + 1) * math.pi / n_x for j in range(d - 2)], dtype=float)
        # Build static spatial B_sp (n_x x n_x) and C_sp (2*n_x x 2*n_x) for fermion transfer R_static
        I2 = np.eye(2, dtype=complex)
        sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
        sy = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=complex)
        sz = np.diag([1.0, -1.0]).astype(complex)
        M_sp = [I2, 1.0j * sx, 1.0j * sy, 1.0j * sz][:d - 1]
        B_sp = (1.0 + 0.8 + float(np.sum(1.0 - np.cos(k_perp)))) * np.eye(n_x) + 0.5 * (P_x.T @ P_x)
        # e_1^1 = 1, e_2^2 = exp(-h_x/2), e_3^3 = exp(+h_x/2), ...
        C_sp = 1.0j * np.kron(s_x, M_sp[0])
        for j_p in range(d - 2):
            sgn_j = -0.5 if j_p == 0 else (0.5 if j_p == 1 else 0.0)
            e_diag = np.diag(np.exp(sgn_j * h_x_prof) * math.sin(k_perp[j_p]))
            C_sp = C_sp + 1.0j * np.kron(e_diag, M_sp[j_p + 1])
        B_inv = la.inv(B_sp)
        B_inv_2 = np.kron(B_inv, I2)
        B_2 = np.kron(B_sp, I2)
        R_static = np.block([
            [B_inv_2, -B_inv_2 @ C_sp],
            [-C_sp.conj().T @ B_inv_2, B_2 + C_sp.conj().T @ B_inv_2 @ C_sp],
        ])
        ew_s, ev_s = la.eigh(R_static)
        # Boson static matrix K_sp = B_sp^2 + I + s_x^2 + sum_j e_diag_j^2
        K_sp = B_sp @ B_sp + np.eye(n_x) + (s_x.conj().T @ s_x)
        for j_p in range(d - 2):
            sgn_j = -0.5 if j_p == 0 else (0.5 if j_p == 1 else 0.0)
            K_sp = K_sp + np.diag((np.exp(sgn_j * h_x_prof) * math.sin(k_perp[j_p])) ** 2)
        B_sq_inv = la.inv(la.sqrtm(B_sp))
        Om_sp_mat = la.funm(0.5 * B_sq_inv @ K_sp @ B_sq_inv, np.arccosh)
        om_eigs = la.eigvalsh(0.5 * (Om_sp_mat + Om_sp_mat.conj().T))

        def nonparallel_gamma(eps_t: float) -> float:
            # Fixed-sum lapse redistribution N_n = 1 + eps_t * cos(q n) on top of static curved TT(x_1)
            Ns_v = 1.0 + eps_t * np.cos(q * a_idx)
            T_v = float(np.sum(Ns_v))
            # Multiply explicit non-uniform R_static^(N_n) slice by slice
            R_p = np.eye(4 * n_x, dtype=complex)
            for n_i in range(nt):
                R_p = ((ev_s * (ew_s ** Ns_v[n_i])) @ ev_s.conj().T) @ R_p
            _, ld_f = np.linalg.slogdet(np.eye(4 * n_x) + R_p)
            gf = -4.0 * T_v * float(np.linalg.slogdet(B_sp)[1]) - 2.0 * float(ld_f)
            # Bosons (exact mode-by-mode symplectic product across slices)
            gb_modes = 0.0
            for om in om_eigs:
                S_m = np.eye(2, dtype=float)
                for n_i in range(nt):
                    x_e = float(Ns_v[n_i] * om)
                    ch, sh = math.cosh(x_e), math.sinh(x_e)
                    S_m = np.array([[ch, sh / om], [om * sh, ch]]) @ S_m
                gb_modes += 4.0 * math.log(float(np.trace(S_m)) - 2.0)
            gb = 4.0 * T_v * float(np.linalg.slogdet(B_sp)[1]) + gb_modes
            return (gf + gb) / T_v

        nonpar_diff = abs(nonparallel_gamma(0.20) - nonparallel_gamma(0.0))
        nonpar_hess = hess_from_fn(nonparallel_gamma)

        # Space-axis longitudinal strain E_11(x_1) on the common-AP spatial box of side n_tr
        # at its allowed fundamental spatial momentum q_x = 2*pi/n_tr (separate fixed-lattice control)!
        space_long_fixed_lattice = float(wilson_moments(d, 0.8, q_x, "long", 0.0, n_tr, box=True).sum())

        pt_results[f"D{d}"] = {
            "nt": nt, "n_spatial_grid": n_tr, "q_time": q, "q_space_allowed": q_x,
            "grid_artifact_note": (
                "At D=5 n_tr=4, sin^2(k_i)=1/2 makes TT+ first frequency derivative vanish so TT+_mehler==TT+_Q_B is a grid artifact; Q_B_unit uses periodic bosons vs AP fermions."
                if d == 5 else "Q_B_unit uses periodic bosons vs AP fermions; matched-AP Q_B has exact TT+==TTx."
            ),
            "constant_clock_positivity": clock_rows,
            "time_axis_long_fixed_sum_phys": h_long_t,
            "time_axis_long_exp_ap": h_long_t_exp_ap,
            "time_axis_pure_shift_bond": h_shift_t,
            "TT_plus_mehler": h_tt_plus_mehler,
            "TT_cross_mehler": h_tt_cross_mehler,
            "TT_plus_over_cross_mehler": h_tt_plus_mehler / h_tt_cross_mehler,
            "TT_plus_Q_B_unit": h_tt_plus_qb,
            "TT_cross_Q_B_unit": h_tt_cross_qb,
            "TT_plus_over_cross_Q_B_unit": h_tt_plus_qb / h_tt_cross_qb,
            "TT_mehler_over_Q_B_unit": h_tt_plus_mehler / h_tt_plus_qb,
            "spatial_trace_mehler": h_trace_mehler,
            "time_chart_reparam_TT_unif_mid": h_tt_unif_mid,
            "time_chart_reparam_TT_warped_mid": h_tt_reparam_mid,
            "time_chart_reparam_rel_diff": abs(h_tt_reparam_mid - h_tt_unif_mid) / abs(h_tt_unif_mid),
            "nonparallel_Nt_on_static_TTx_diff_eps0p2": nonpar_diff,
            "nonparallel_Nt_on_static_TTx_hess": nonpar_hess,
            "space_axis_long_E11_residual_stiffness": space_long_fixed_lattice,
        }

    # 2C: Current.md small-q vacuum energy-current spectral sum on exact Wilson transfer H_W = log R
    q_scan = [math.pi / (2 ** p) for p in range(1, 7)]  # pi/2 down to pi/64
    curr_3d = _wilson_transfer_static_lapse_current_q(4, 0.8, q_scan, n_q=16)
    curr_4d = _wilson_transfer_static_lapse_current_q(5, 0.8, q_scan, n_q=10)

    return {
        "gate2A_mehler_symplectic_verification": mehler_checks,
        "gate2B_pt_wilson_metric_tests": pt_results,
        "gate2C_wilson_transfer_vacuum_current_q_scan": {"D4": curr_3d, "D5": curr_4d},
    }


# ---------------------------------------------------------------------------
# Gate 3A: Simplicial Moving-Image P1 — Boson vs Fermion 3-Mass PV,
#          K_cut Momentum Profiles, & (I - Pi) D' Complement Restoration!
# ---------------------------------------------------------------------------
def _continuum_matched_pv_fb_and_kcut(d: int, m0: float, k_cuts: list[float]) -> dict[str, Any]:
    """Exact finite-AP nonzero-q continuum 3-mass PV split into Boson (T_B) and Fermion (T_F),
    plus exact momentum-cutoff K_cut profiles!

    On the AP spatial torus L = [8, l, ..., l] (l=4 for d=3, l=3 for d=4) with infinite time
    and temporal TT+ shear E = diag(1, -1, 0, ...) at frequency q = pi/4:
      - Exact scalar (boson) transition weight per mode k (diagonal in k since shear is spatially uniform!):
        In S11N Lehmann normalization (4 real scalars = 1 complex x 2? Check exact factor against S11N!):
          Y_mat(k, k) = -(k_1^2 - k_2^2)  (real diagonal!)
          W_B(k) = |Y_mat(k)|^2 / w_k^2 = (k_1^2 - k_2^2)^2 / w_k^2
          T_B(m) = (2 / V) * sum_k W_B(k) / (2 w_k * (4 w_k^2 + q^2))
                 = (1 / V) * sum_k (k_1^2 - k_2^2)^2 / (w_k^3 * (4 w_k^2 + q^2))
      - Exact Dirac (fermion) transition weight per mode k (diagonal in k!):
          Using S11N _direct_lehmann_tt formula at k_eig -> k_a k_b delta_{ij}:
          c_mat = -0.5 * (k_1^2 - k_2^2) I - 0.5 * k_1 k_2 (g_1 g_2 - g_2 g_1)?
          Wait: check exact Clifford trace of proj = (1/4) Tr(C^dag C) -> in continuum:
          C(k) = -0.5 * sum_{a,b} k_a k_b E_{bc} g_a g_c = -0.5 * (k_1 g_1 + ...)(k_1 g_1 - k_2 g_2)
          Let u = k_1 g_1 + k_2 g_2 + ..., v = k_1 g_1 - k_2 g_2.
          Then C = -0.5 * u v, so (1/4) Tr(C^dag C) = 0.25 * |k|^2 * (k_1^2 + k_2^2)!
          Notice proj / |k|^2 = 0.25 * (k_1^2 + k_2^2)!
          And from S11N line 497: T_tot(m) = (4 / V) * sum_k (proj / |k|^2) / (w_k * (4 w_k^2 + q^2))
                 = (1 / V) * sum_k (k_1^2 + k_2^2) / (w_k * (4 w_k^2 + q^2))!
          Let's verify T_tot_pv matches Matched_PV to < 1e-6 (and compute T_B_pv and T_F_pv = T_tot_pv - T_B_pv)!
    """
    pi = math.pi
    q = pi / 4.0
    l_tr = 4.0 if d == 3 else 3.0
    L_vec = [8.0] + [l_tr] * (d - 1)
    vol = float(np.prod(L_vec))
    ms = [m0, m0 * math.sqrt(2.0), m0 * math.sqrt(3.0)]
    cs = [1.0, -2.0, 1.0]

    # Direct AP mode sum up to |k| <= K_max_cont (for K_cut profile + exact split T_B / T_F)
    k_max_sum = 18.0 if d == 3 else 11.0
    axes_k = []
    for L_i in L_vec:
        j_max = int(math.ceil(k_max_sum * L_i / (2.0 * pi)))
        js = np.arange(-j_max, j_max + 1, dtype=float)
        axes_k.append((2.0 * js + 1.0) * pi / L_i)

    # Chunk over axis 0 to keep memory tiny even in 4D
    t_tot_by_cut = np.zeros(len(k_cuts), dtype=float)
    t_b_by_cut = np.zeros(len(k_cuts), dtype=float)
    # Transverse axes (k_1, k_2, ...) where shear E = diag(1, -1) acts on axes (1, 2) in S10N/S11N!
    # Wait: in S10N/S11N, L_vec = [8, l, ..., l] and shear is on two SHORT axes (1, 2)!
    # Notice axis 0 has L=8, axes 1,2 have L=l_tr!
    grid_tr = np.meshgrid(*axes_k[1:], indexing="ij")
    k1 = grid_tr[0].ravel()
    k2 = grid_tr[1].ravel()
    k_tr_sq = sum(g.ravel() ** 2 for g in grid_tr)
    # Keep only modes with k_tr_sq <= k_max_sum^2
    m_tr = k_tr_sq <= k_max_sum * k_max_sum
    k1 = k1[m_tr]
    k2 = k2[m_tr]
    k_tr_sq = k_tr_sq[m_tr]
    sum_12 = k1 * k1 + k2 * k2
    diff_12_sq = (k1 * k1 - k2 * k2) ** 2

    for k0 in axes_k[0]:
        k_sq = k0 * k0 + k_tr_sq
        m_k = k_sq <= k_max_sum * k_max_sum
        if not np.any(m_k):
            continue
        k_sq_m = k_sq[m_k]
        k_norm = np.sqrt(k_sq_m)
        s12 = sum_12[m_k]
        d12 = diff_12_sq[m_k]
        # 3-mass PV sum per mode
        wt_tot = np.zeros_like(k_sq_m)
        wt_b = np.zeros_like(k_sq_m)
        for c_j, m_j in zip(cs, ms):
            w_j = np.sqrt(k_sq_m + m_j * m_j)
            den = 4.0 * (w_j * w_j) + q * q
            wt_tot += c_j * (s12 / (w_j * den))
            wt_b += c_j * (d12 / ((w_j ** 3) * den))
        for ci, kc in enumerate(k_cuts):
            if math.isfinite(kc):
                mk = k_norm <= kc
                t_tot_by_cut[ci] += float(np.sum(wt_tot[mk])) / vol
                t_b_by_cut[ci] += float(np.sum(wt_b[mk])) / vol
            else:
                t_tot_by_cut[ci] += float(np.sum(wt_tot)) / vol
                t_b_by_cut[ci] += float(np.sum(wt_b)) / vol

    # Note: S11N's _direct_lehmann_tt gives W_F + W_B = T_compact (which equals T_tot above!).
    # Verify T_F = T_tot - T_B! Wait: check analytically!
    #   T_tot = (k1^2 + k2^2) / (w * (4w^2 + q^2))
    #   T_B   = (k1^2 - k2^2)^2 / (w^3 * (4w^2 + q^2))
    #   T_F   = T_tot - T_B = [(k1^2+k2^2)(k^2 + m^2) - (k1^2-k2^2)^2] / (w^3 (4w^2 + q^2)) > 0!
    return {
        "d": d, "m0": m0, "k_max_sum": k_max_sum,
        "truncation_note": f"Component B/F mode sum truncated at |k| <= {k_max_sum:.0f}; only the combined Matched_PV heat-kernel integral evaluates to infinite momentum.",
        "k_cuts": [float(kc) if math.isfinite(kc) else f"K_max_{k_max_sum:.0f}" for kc in k_cuts],
        "T_tot_pv_by_cut": [float(x) for x in t_tot_by_cut],
        "T_B_pv_by_cut": [float(x) for x in t_b_by_cut],
        "T_F_pv_by_cut": [float(x - y) for x, y in zip(t_tot_by_cut, t_b_by_cut)],
    }


def _simplicial_pv_audit_row(data: dict[str, Any], k_cuts: list[float], cont_ref: dict[str, Any], m0: float = 0.6) -> dict[str, Any]:
    """Decompose Moving-Image P1 3-mass PV into Boson vs Fermion, K_cut shells, and (I - Pi) D' complement."""
    d = data["d"]
    n = data["n"]
    L = data["L"]
    mesh = data["mesh"]
    vol = float(L.prod())
    q = 2.0 * math.pi / float(L[0])
    ms = [m0, m0 * math.sqrt(2.0), m0 * math.sqrt(3.0)]
    cs = [1.0, -2.0, 1.0]

    # Build exact P1 moving-image operators (same as S11N!)
    tw = np.full(d, math.pi)
    lam, k_eig, _, _ = s10n.build_p1_gram_tensor_nd(mesh, tw)
    e_mat, _ = s10n.make_tt_plane_matrices_nd(d, (1, 2))
    proj, b_vec = s10n.moving_image_metrics(k_eig, e_mat)
    parts = s10n.spatial_edge_tt_infinitesimal_nd(mesh, e_mat, q, tw)
    res_comp = b_vec - np.sum(proj / lam[:, None], axis=0)
    if float(np.min(res_comp)) < -1e-10:
        raise RuntimeError(f"Negative complement residual: {np.min(res_comp)}")

    # Precompute exact Lehmann matrices c_mat (Fermion) and y_mat (Boson)
    g_d = GAM5[:d]
    ge = np.einsum("cb,cmk->bmk", e_mat, g_d)
    c_mat = -0.5 * np.einsum("abij,abkl->ijkl", k_eig, g_d[:, None] @ ge[None], optimize=True)
    f_mat = c_mat / np.sqrt(lam[:, None, None, None])
    y_mat = -np.einsum("abij,ab->ij", k_eig, e_mat)
    y_abs2 = np.abs(y_mat) ** 2

    k_eig_norm = np.sqrt(lam)
    k_pair_max = np.maximum(k_eig_norm[:, None], k_eig_norm[None, :])
    l_sp, c_diag, x_c, y_tr, z_tl = parts

    t_img_cuts = np.zeros(len(k_cuts), dtype=float)
    t_b_cuts = np.zeros(len(k_cuts), dtype=float)
    t_f_cuts = np.zeros(len(k_cuts), dtype=float)
    t_comp_m_cuts = np.zeros(len(k_cuts), dtype=float)
    t_comp_fixed_cuts = np.zeros(len(k_cuts), dtype=float)
    s_pv_cuts = np.zeros(len(k_cuts), dtype=float)

    for c_j, m_j in zip(cs, ms):
        w = np.sqrt(lam + m_j * m_j)
        c_u = np.sqrt(0.5 * (1.0 + m_j / w))
        s_u = np.sqrt(0.5 * (1.0 - m_j / w))
        d_sum = w[:, None] + w[None, :]
        fac = 2.0 / (vol * d_sum * (d_sum * d_sum + q * q))
        a_amp = (c_u[:, None] * c_u[None, :])[:, :, None, None] * f_mat.transpose(1, 0, 3, 2).conj()
        a_amp -= (s_u[:, None] * s_u[None, :])[:, :, None, None] * f_mat
        wf_mat = np.sum(np.abs(a_amp) ** 2, axis=(2, 3)) * fac
        wb_mat = (y_abs2 / (w[:, None] * w[None, :])) * fac
        t_img_mat = wf_mat + wb_mat

        # Complement contributions per mode i:
        # (a) M_comp = m_j (matched mass to each PV copy)
        t_comp_m_vec = (4.0 / vol) * res_comp / (w * ((w + m_j) ** 2 + q * q))
        # (b) M_comp = m0 (fixed complement mass across the 3 PV copies)
        t_comp_fix_vec = (4.0 / vol) * res_comp * (w + m0) / (w * (w + m_j) * ((w + m0) ** 2 + q * q))

        # Spatial S_x matrix (contact on diagonal + pairwise transition matrix)
        g_sp = 1.0 / w
        hh = 1.0 / (w[:, None] * w[None, :] * (w[:, None] + w[None, :]))
        s_pair_mat = 4.0 * hh * (x_c + y_tr + z_tl) / (vol * q * q)
        s_contact_vec = -4.0 * g_sp * c_diag / (vol * q * q)

        for ci, kc in enumerate(k_cuts):
            if math.isfinite(kc):
                mk_pair = k_pair_max <= kc
                mk_1 = k_eig_norm <= kc
                t_img_cuts[ci] += c_j * float(np.sum(t_img_mat[mk_pair]))
                t_b_cuts[ci] += c_j * float(np.sum(wb_mat[mk_pair]))
                t_f_cuts[ci] += c_j * float(np.sum(wf_mat[mk_pair]))
                t_comp_m_cuts[ci] += c_j * float(np.sum(t_comp_m_vec[mk_1]))
                t_comp_fixed_cuts[ci] += c_j * float(np.sum(t_comp_fix_vec[mk_1]))
                s_pv_cuts[ci] += c_j * (float(np.sum(s_contact_vec[mk_1])) + float(np.sum(s_pair_mat[mk_pair])))
            else:
                t_img_cuts[ci] += c_j * float(np.sum(t_img_mat))
                t_b_cuts[ci] += c_j * float(np.sum(wb_mat))
                t_f_cuts[ci] += c_j * float(np.sum(wf_mat))
                t_comp_m_cuts[ci] += c_j * float(np.sum(t_comp_m_vec))
                t_comp_fixed_cuts[ci] += c_j * float(np.sum(t_comp_fix_vec))
                s_pv_cuts[ci] += c_j * (float(np.sum(s_contact_vec)) + float(np.sum(s_pair_mat)))

    # Compare against matched continuum at BOTH matched K_cut shells (e.g. K_cut = 2.0, 3.0, 4.0)
    # and exact infinite-K Matched_PV, AND evaluate 4-mass (1, -3, 3, -1) PV (which cancels the 4D O(m^4/Lambda) UV tail!)
    t_b_cont_kmax = cont_ref["T_B_pv_by_cut"][-1]
    t_f_cont_kmax = cont_ref["T_F_pv_by_cut"][-1]
    t_tot_cont_kmax = cont_ref["T_tot_pv_by_cut"][-1]
    matched_inf = matched_pv_continuum(d, m0)
    t_matched_exact = matched_inf["T_matched"]
    s_matched_exact = matched_inf["S_matched"]

    # Matched-K_cut ratios (comparing mesh vs exact continuum BELOW the SAME momentum cutoff K_cut!)
    matched_kcut_ratios = []
    for ci, kc in enumerate(k_cuts):
        if not math.isfinite(kc):
            continue
        tc = cont_ref["T_tot_pv_by_cut"][ci]
        tbc = cont_ref["T_B_pv_by_cut"][ci]
        tfc = cont_ref["T_F_pv_by_cut"][ci]
        matched_kcut_ratios.append({
            "K_cut": float(kc),
            "cont_T_frac_of_inf": float(tc / t_matched_exact),
            "T_img_over_T_cont_same_Kcut": float(t_img_cuts[ci] / tc) if abs(tc) > 1e-18 else None,
            "T_B_over_T_B_cont_same_Kcut": float(t_b_cuts[ci] / tbc) if abs(tbc) > 1e-18 else None,
            "T_F_img_over_T_F_cont_same_Kcut": float(t_f_cuts[ci] / tfc) if abs(tfc) > 1e-18 else None,
            "S_pv_over_T_cont_same_Kcut": float(s_pv_cuts[ci] / tc) if abs(tc) > 1e-18 else None,
        })

    # 4-mass PV diagnostic (1, -3, 3, -1) at m^2 = (1, 2, 3, 4) * m0^2:
    # cancels Lambda^{d-1}, m^2 Lambda^{d-3}, AND the 4D m^4 / Lambda UV tail (leaving only O(m^6 / Lambda^3))!
    ms4 = [m0 * math.sqrt(float(j)) for j in (1, 2, 3, 4)]
    cs4 = [1.0, -3.0, 3.0, -1.0]
    t4_img = 0.0
    t4_b = 0.0
    t4_f = 0.0
    s4_pv = 0.0
    for c_j, m_j in zip(cs4, ms4):
        ev4 = s11n._eval_unfiltered_tt_pair(lam, proj, parts, m_j, q, vol)
        t4_img += c_j * ev4["T_tau"]
        s4_pv += c_j * ev4["S_x"]
        w = np.sqrt(lam + m_j * m_j)
        d_sum = w[:, None] + w[None, :]
        fac = 2.0 / (vol * d_sum * (d_sum * d_sum + q * q))
        t4_b += c_j * float(np.sum((y_abs2 / (w[:, None] * w[None, :])) * fac))
    t4_f = t4_img - t4_b
    # Exact matched finite-AP continuum target for 4-mass (1, -3, 3, -1) PV!
    pi = math.pi
    l_tr = 4.0 if d == 3 else 3.0
    a_leg, w_leg = roots_legendre(32)
    u_leg = 0.5 * (1.0 + a_leg)
    wt_leg = 0.5 * w_leg

    def fun4(t_v: float) -> np.ndarray:
        s = t_v * t_v
        k0 = 1.0 / math.sqrt(4.0 * pi * s)
        b0, _ = _ap_theta(s, 8.0, 0.0, 0.1)
        bu, _ = _ap_theta(s, 8.0, u_leg * q, 0.1)
        bperp, mom = _ap_theta(s, l_tr, 0.0, 0.1)
        # P4(s) = e^{-s m0^2} (1 - e^{-s m0^2})^3 = -e^{-s m0^2} (expm1(-s m0^2))^3
        pv4 = -math.exp(-s * m0 * m0) * (math.expm1(-s * m0 * m0) ** 3)
        fq = wt_leg * np.exp(-s * u_leg * (1.0 - u_leg) * q * q)
        base = (2.0 * t_v * pv4) * 2.0 * s * k0 * mom * (bperp ** (d - 2))
        return np.array([base * b0 * float(fq.sum()), base * float(bu @ fq)])

    y4_cont, _ = quad_vec(fun4, 0.0, 18.0 / m0, epsabs=3e-15, epsrel=2e-11)
    t4_cont, s4_cont = float(y4_cont[0]), float(y4_cont[1])

    return {
        "d": d, "n_sites": n, "seed": data["seed"],
        "k_max_mesh": float(k_eig_norm[-1]),
        "k_cuts": [float(kc) if math.isfinite(kc) else "inf" for kc in k_cuts],
        "T_img_pv_by_cut": [float(x) for x in t_img_cuts],
        "T_B_pv_by_cut": [float(x) for x in t_b_cuts],
        "T_F_img_pv_by_cut": [float(x) for x in t_f_cuts],
        "T_comp_matched_mass_pv_by_cut": [float(x) for x in t_comp_m_cuts],
        "T_comp_fixed_m0_pv_by_cut": [float(x) for x in t_comp_fixed_cuts],
        "T_full_matched_mass_pv_by_cut": [float(a + b) for a, b in zip(t_img_cuts, t_comp_m_cuts)],
        "S_pv_by_cut": [float(x) for x in s_pv_cuts],
        "matched_Kcut_profiles": matched_kcut_ratios,
        "four_mass_pv_O_m6_over_Lam3": {
            "T4_img": t4_img, "T4_B": t4_b, "T4_F_img": t4_f, "S4_pv": s4_pv,
            "T4_cont_matched": t4_cont, "S4_cont_matched": s4_cont,
            "T4_over_T4_matched": t4_img / t4_cont,
            "S4_over_S4_matched": s4_pv / s4_cont,
            "T4_over_S4": t4_img / s4_pv,
        },
        "full_summary_vs_matched_continuum": {
            "T_img_over_T_matched_exact": float(t_img_cuts[-1] / t_matched_exact),
            "S_pv_over_S_matched_exact": float(s_pv_cuts[-1] / s_matched_exact),
            "cont_kmax_frac_of_exact_inf": float(t_tot_cont_kmax / t_matched_exact),
            "T_img_over_T_cont_kmax": float(t_img_cuts[-1] / t_tot_cont_kmax),
            "T_B_over_T_B_cont_kmax": float(t_b_cuts[-1] / t_b_cont_kmax),
            "T_F_img_over_T_F_cont_kmax": float(t_f_cuts[-1] / t_f_cont_kmax),
            "T_F_plus_comp_m_over_T_F_cont_kmax": float((t_f_cuts[-1] + t_comp_m_cuts[-1]) / t_f_cont_kmax),
            "T_full_comp_m_over_T_matched_exact": float((t_img_cuts[-1] + t_comp_m_cuts[-1]) / t_matched_exact),
            "T_full_comp_fixed_m0_over_T_matched_exact": float((t_img_cuts[-1] + t_comp_fixed_cuts[-1]) / t_matched_exact),
        },
    }


# ---------------------------------------------------------------------------
# Gate 3B: Moving-Image P1 static-lapse H_pp(q) scaling across harmonics & L_0
# ---------------------------------------------------------------------------
def _moving_image_p1_lapse_hpp(data: dict[str, Any], q_harmonics: list[int], m: float = 0.8) -> dict[str, Any]:
    """Static-lapse susceptibility H_pp(q) (boson endpoint vs fermion compressed R(f)) on Moving-Image P1."""
    d = data["d"]
    n = data["n"]
    L = data["L"]
    pos = data["pos"]
    t_cent = data["mesh"]["cents"][:, 0]
    G = data["G_tw"]
    unt = data["unt_lap"]
    V = data["v_nod"]
    lam = data["lam"]
    Q = data["U"]
    Vol = float(L.prod())
    e = np.sqrt(lam + m * m)
    den = e[:, None] + e[None, :]
    prod = e[:, None] * e[None, :]
    W = np.sqrt(V)
    D_unt = lambda y: unt.dot(W * y) / W
    P_sqrt = np.sqrt(lam[:, None] * lam[None, :])

    rows = []
    for k_h in q_harmonics:
        qk = k_h * 2.0 * math.pi / float(L[0])
        f_v = np.cos(qk * pos[:, 0])
        f_t = np.cos(qk * t_cent)
        f0 = Q.T @ (f_v[:, None] * Q)
        # Endpoint-weighted scalar B_f = E(f) + m^2 f = (1/2){Y, f} - (1/2) F(L f) + m^2 f
        C_f = 0.5 * (Q.T @ (D_unt(f_v)[:, None] * Q))
        B_ep = 0.5 * (lam[:, None] + lam[None, :]) * f0 - C_f + m * m * f0
        hb_ep = float(-np.sum((np.abs(B_ep - prod * f0) ** 2) / (prod * den)))

        # Fermion compressed lapse H_N = (1/2){M(N), H_0}, where M(N) = diag(f_v I_4, R(f_t)):
        # In the Y eigenbasis, for each pair (i, j) the occupied-to-empty matrix element squared is:
        #   Upper-upper: f0_ij; Lower-lower: R_ij (4x4 spin block).
        #   Wait: in H_0 = [[m, S], [S, -m]] (S = sqrt(Y) otimes I_4), eigenstates at +/- e_i have
        #   u_+ = (c_i, s_i), u_- = (-s_i, c_i) with c_i = sqrt((1 + m/e_i)/2), s_i = sqrt((1 - m/e_i)/2).
        #   Compute exact <+, i | (1/2){M(f), H_0} | -, j>:
        #     (1/2)(e_i - e_j) <+, i | M(f) | -, j>
        #     where <+, i | M(f) | -, j> = -c_i s_j f0_ij I_4 + s_i c_j R_ij!
        #   Notice: at i == j, e_i - e_j = 0!
        #   Wait: check the sign of H_pp_F in the S11 half-copy static convention:
        #     E_F''(f) = -2 sum_{i,j} (1/2) || <+, i | E_f | -, j> ||_F^2 / (e_i + e_j) (summed over 4 spin components,
        #     times 1/2 for S11 half-copy normalization -> factor 1/4 of full 4x4 Frobenius norm!).
        #   Let's check exact factor by comparing to Corner_Lapse's formula when R = B_f / sqrt(lam_i lam_j):
        #   In Corner_Lapse: E_F = -1/2 Tr|F_N|, where F_N has eigenvalues e_i, and
        #     hf = -sum ||F_ij - F_ji^*||_F^2 / (4 (e_i + e_j)) (note Corner_Lapse line 58 has -sum W2/den because
        #     Tr(R^dag R) = 4 already divided by 4!).
        #   Here for exact H_N = (1/2){diag(f_v, R), H_0} in half-copy (-1/2 sum_{occ}):
        #     E_0^F(eps) = -(1/2) sum_{E_a < 0} |E_a(eps)| = -(1/4) Tr|H_N(eps)|
        #     => d^2 E_0^F / deps^2 = -(1/2) sum_{i,j} || <+,i| H_f |-,j> ||_F^2 / (e_i + e_j)
        #     Wait: verify this exact formula directly via finite difference on 3D N=64!
        c_u = np.sqrt(0.5 * (1.0 + m / e))
        s_u = np.sqrt(0.5 * (1.0 - m / e))
        # Scalar spin part of R(f_t): R_0 = (sum_a G_a^T f_t G_a) / sqrt(lam_i lam_j)
        A_sum = sum(Q.T @ ((G[a].T @ G[a].multiply(f_t[:, None])) @ Q) for a in range(d))
        R_sc = A_sum / P_sqrt
        # Traceless antisymmetric bivector spin parts of R(f_t):
        # Total || -c_i s_j f0 I_4 + s_i c_j R ||_F^2 = 4 * (-c_i s_j f0 + s_i c_j R_sc)^2 + 4 * (s_i c_j)^2 * sum_{a<b} |R_ab|^2
        tr_biv = np.zeros((n, n), dtype=float)
        for a in range(d):
            for b in range(a):
                ab = Q.T @ ((G[a].T @ G[b].multiply(f_t[:, None])) @ Q)
                tr_biv += ((ab - ab.T) / P_sqrt) ** 2
        amp_sq = 4.0 * ((-c_u[:, None] * s_u[None, :] * f0 + s_u[:, None] * c_u[None, :] * R_sc) ** 2)
        amp_sq += 4.0 * ((s_u[:, None] * c_u[None, :]) ** 2) * tr_biv
        # Factor ((e_i - e_j)/2)^2 from (1/2){M(f), H_0}!
        # For half-copy E_0^F = -(1/4) Tr|H| = -(1/2) sum_{E>0} E, 2nd-order perturbation gives
        # d^2 E_0^F / d eps^2 = -(1/2) * 2 * sum_{i,j} ||<+,i|H_f|-,j>||_F^2 / (e_i + e_j) = -1.0 * sum ...
        hf_comp = float(-1.0 * np.sum((((e[:, None] - e[None, :]) * 0.5) ** 2) * amp_sq / den))

        # Direct FD verification on 3D N=64 harmonic 1
        fd_err_f = None
        if d == 3 and n == 64 and k_h == 1:
            # Build explicit 8N x 8N H_0 and H_f
            S_mat = np.diag(np.sqrt(lam))
            H0 = np.block([[m * np.eye(n), S_mat], [S_mat, -m * np.eye(n)]])
            H0_4 = np.kron(H0, np.eye(4, dtype=complex))
            R_full = np.kron(R_sc, np.eye(4, dtype=complex))
            for a in range(d):
                for b in range(a):
                    ab = Q.T @ ((G[a].T @ G[b].multiply(f_t[:, None])) @ Q)
                    R_full = R_full + np.kron((ab - ab.T) / P_sqrt, GAM5[a] @ GAM5[b])
            M_f = la.block_diag(np.kron(f0, np.eye(4, dtype=complex)), R_full)
            H_f = 0.5 * (M_f @ H0_4 + H0_4 @ M_f)

            def e_ferm_direct(eps_v: float) -> float:
                ev = la.eigvalsh(H0_4 + eps_v * H_f)
                return -0.25 * float(np.sum(np.abs(ev)))

            h_fd = 0.004
            e0 = e_ferm_direct(0.0)
            d1 = (e_ferm_direct(h_fd) + e_ferm_direct(-h_fd) - 2.0 * e0) / (h_fd ** 2)
            d2 = (e_ferm_direct(0.5 * h_fd) + e_ferm_direct(-0.5 * h_fd) - 2.0 * e0) / ((0.5 * h_fd) ** 2)
            hf_fd = (4.0 * d2 - d1) / 3.0
            fd_err_f = abs(hf_fd - hf_comp)
            if fd_err_f > 1e-6:
                raise RuntimeError(f"Moving-Image P1 H_pp_F FD check failed: {hf_fd} vs {hf_comp}")

        norm_fac = Vol * qk * qk
        rows.append({
            "harmonic": k_h, "q": qk,
            "Hpp_B_endpoint": hb_ep / norm_fac,
            "Hpp_F_compressed": hf_comp / norm_fac,
            "Hpp_total": (hb_ep + hf_comp) / norm_fac,
            "fd_err_F": fd_err_f,
        })
    return {
        "d": d, "n_sites": n, "seed": data["seed"], "L0": float(L[0]),
        "sign_convention": "signed half-copy Hessian E_0''/(V q^2) <= 0 (opposite sign to Gate 2C positive -E_0''/(V q_hat^2))",
        "harmonics": rows,
    }


# ---------------------------------------------------------------------------
# Main driver
# ---------------------------------------------------------------------------
def main() -> None:
    t0 = time.perf_counter()
    print("=== Sprint 12N: Positive Proper-Time Transfer, 4+1D PV Audit, & Vacuum Energy-Current Gate ===", flush=True)

    # Gate 1A, 1B, 1C
    g1a = gate1a_heat_budget()
    print(
        f"[Gate 1A] Option (b) SV vetoes: all spatial T<0={g1a['spatial_cutoff_all_T_negative']} | "
        f"step Q*(Lam=20)={g1a['step_proper_time_rows'][2]['Q_star']:.5f} (Lam Q*^2->{g1a['step_asymptotic_Lambda_Qstar_sq']:.5f}) | "
        f"spectral Q*_ub(Om=20)={g1a['spectral_dispersion_rows'][2]['Q_star_upper']:.5f}",
        flush=True,
    )

    g1b = gate1b_matched_pv()
    r3_512 = [r for r in g1b["s11n_normalized_m0_0p6"] if r["d"] == 3 and r["n_sites"] == 512][0]
    r4_320 = [r for r in g1b["s11n_normalized_m0_0p6"] if r["d"] == 4 and r["n_sites"] == 320]
    print(
        f"[Gate 1B] Matched_PV m0=0.6: 3+1D N=512 T/T_m={r3_512['T_over_T_matched']:.5f}, S/S_m={r3_512['S_over_S_matched']:.5f} | "
        f"4+1D N=320 T/T_m={r4_320[0]['T_over_T_matched']:.5f}/{r4_320[1]['T_over_T_matched']:.5f}, "
        f"S/S_m={r4_320[0]['S_over_S_matched']:.5f}/{r4_320[1]['S_over_S_matched']:.5f}",
        flush=True,
    )

    g1c = gate1c_wilson_controls()
    print(
        f"[Gate 1C] Wilson negative controls: Transfer_Product max ld err="
        f"{max(r['logdet_err'] for r in g1c['transfer_product_factorization']):.2e} | "
        f"Wilson_Direct max FD err={g1c['wilson_direct_max_abs_err_20_cases']:.2e} | "
        f"4+1D K_shift/TT={g1c['wilson_stress']['D5']['IR']['shift_over_cross']:.3f}x, "
        f"Bond_Shift both err={g1c['bond_shift_commuting_check']['both']['F_norm_err_over_h2']:.2e}",
        flush=True,
    )

    # Gate 2: Constructive Proper-Time Transfer (PT-Wilson, rho=0) + Current.md Wilson check
    g2 = gate2_proper_time_transfer()
    for dk in ("D4", "D5"):
        r = g2["gate2B_pt_wilson_metric_tests"][dk]
        print(
            f"[Gate 2B {dk}] PT-Wilson (rho=0): long_t(phys/ap)={r['time_axis_long_fixed_sum_phys']:.2e}/{r['time_axis_long_exp_ap']:.2e}, shift_t={r['time_axis_pure_shift_bond']:.2e}, "
            f"TT+_mehler={r['TT_plus_mehler']:.6f}, TTx_mehler={r['TT_cross_mehler']:.6f} (ratio={r['TT_plus_over_cross_mehler']:.6f}), "
            f"mehler/Q_B={r['TT_mehler_over_Q_B_unit']:.5f} | chart_reparam_diff={r['time_chart_reparam_rel_diff']:.5f} | "
            f"nonpar_Nt_on_TTx={r['nonparallel_Nt_on_static_TTx_diff_eps0p2']:.2e} | "
            f"space_long_E11={r['space_axis_long_E11_residual_stiffness']:.5f}, trace={r['spatial_trace_mehler']:.5f}",
            flush=True,
        )
    c4_rows = g2["gate2C_wilson_transfer_vacuum_current_q_scan"]["D4"]["rows"]
    c5_rows = g2["gate2C_wilson_transfer_vacuum_current_q_scan"]["D5"]["rows"]
    print(
        f"[Gate 2C] Wilson transfer H_W vacuum energy-current H_pp(q->0): "
        f"3+1D q=pi/4 -> pi/64: {c4_rows[1]['Hpp_total_sym']:.3e} -> {c4_rows[-1]['Hpp_total_sym']:.3e} "
        f"(H_pp/q^2={c4_rows[-1]['Hpp_over_q2_sym']:.5f}, broken O(q)={c4_rows[-1]['Hpp_broken_O_q_mismatch']:.5f}) | "
        f"4+1D q=pi/4 -> pi/64: {c5_rows[1]['Hpp_total_sym']:.3e} -> {c5_rows[-1]['Hpp_total_sym']:.3e} "
        f"(broken O(q)={c5_rows[-1]['Hpp_broken_O_q_mismatch']:.5f})",
        flush=True,
    )

    # Build simplicial meshes once for Gate 1D, Gate 3A, Gate 3B
    mesh_specs = [
        (3, 64, 7410000), (3, 216, 7410001), (3, 512, 7410002),
        (4, 96, 7310000), (4, 192, 7310001), (4, 320, 7310002), (4, 320, 7310102),
    ]
    mesh_data = {spec: _build_flat_mesh_data(*spec) for spec in mesh_specs}

    # Gate 1D: Thread_Ward + Tilt_Compare + Corner_Lapse
    tw = _thread_ward_check(mesh_data[(3, 64, 7410000)])
    tilt_rows = [_tilt_4term_check(mesh_data[spec]) for spec in [(3, 216, 7410001), (3, 512, 7410002), (4, 320, 7310002)]]
    print(
        f"[Gate 1D] Thread_Ward 1st/2nd err={tw['first_op_deriv_rel_err']:.2e}/{tw['second_op_deriv_rel_err']:.2e} "
        f"(omit quad={tw['omitted_quadratic_phase_err']:.2f}) | "
        f"Tilt 3D 512 a=3.2 [A,B,C_mix,P]=[{tilt_rows[1]['tilt_cos']['a_3.2']['A']:.5f}, "
        f"{tilt_rows[1]['tilt_cos']['a_3.2']['B']:.5f}, {tilt_rows[1]['tilt_cos']['a_3.2']['C_mix']:.5f}, "
        f"{tilt_rows[1]['tilt_cos']['a_3.2']['P']:.5f}] tot={tilt_rows[1]['tilt_cos']['a_3.2']['total']:.5f}",
        flush=True,
    )

    # Gate 3A: Simplicial 4+1D 60% Temporal PV Audit (Boson vs Fermion + K_cut + Complement!)
    k_cuts = [1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0, math.inf]
    cont_fb = {
        3: _continuum_matched_pv_fb_and_kcut(3, 0.6, k_cuts),
        4: _continuum_matched_pv_fb_and_kcut(4, 0.6, k_cuts),
    }
    pv_audit_rows = []
    for spec in mesh_specs:
        d_s = spec[0]
        row = _simplicial_pv_audit_row(mesh_data[spec], k_cuts, cont_fb[d_s], m0=0.6)
        pv_audit_rows.append(row)
        fs = row["full_summary_vs_matched_continuum"]
        f4 = row["four_mass_pv_O_m6_over_Lam3"]
        k4 = [x for x in row["matched_Kcut_profiles"] if abs(x["K_cut"] - 4.0) < 1e-6][0]
        fmt_o = lambda v: f"{v:.4f}" if v is not None else "None"
        print(
            f"[Gate 3A] d={d_s} N={spec[1]:3d} seed={spec[2]}: "
            f"3m(T/T_m={fs['T_img_over_T_matched_exact']:.4f}, S/S_m={fs['S_pv_over_S_matched_exact']:.4f}) | "
            f"K<=4 same-cut(T/Tc={fmt_o(k4['T_img_over_T_cont_same_Kcut'])}, TB/TBc={fmt_o(k4['T_B_over_T_B_cont_same_Kcut'])}, TF/TFc={fmt_o(k4['T_F_img_over_T_F_cont_same_Kcut'])}) | "
            f"4m(T4/T4m={f4['T4_over_T4_matched']:.4f}, S4/S4m={f4['S4_over_S4_matched']:.4f}, T4/S4={f4['T4_over_S4']:.4f}) | "
            f"comp(m)/T_m={fs['T_full_comp_m_over_T_matched_exact']:.2f}x",
            flush=True,
        )

    # Gate 3B: Small-q Vacuum Energy-Current / Static-Lapse Scaling on Corner_Lapse & Moving-Image P1
    # Plus elongated 3D L_0=16, N=432 (same density as L_0=8, N=216, half the smallest q!)
    L16 = np.array([16.0, 4.0, 4.0], dtype=float)
    mesh16 = s10n.make_relaxed_nd_mesh(3, 432, L16, 7410016, n_lloyd=8)
    ids16 = mesh16["sids"]; vol16 = mesh16["vols0"]
    v16 = np.bincount(ids16.ravel(), np.repeat(vol16 / 4.0, 4))
    pref16 = np.sqrt(vol16[:, None] / v16[ids16])
    signs16 = (-1.0) ** mesh16["tvecs"].sum(axis=-1)
    pos16 = np.zeros((432, 3), dtype=float)
    pos16[ids16.ravel()] = (mesh16["coords"] - mesh16["tvecs"] * L16).reshape(-1, 3)
    rows16 = np.repeat(np.arange(len(vol16)), 4)
    G16_tw = [sp.coo_matrix(((pref16 * mesh16["dlam"][:, :, j] * signs16).ravel(), (rows16, ids16.ravel())), shape=(len(vol16), 432)).tocsr() for j in range(3)]
    G16_unt = [sp.coo_matrix(((pref16 * mesh16["dlam"][:, :, j]).ravel(), (rows16, ids16.ravel())), shape=(len(vol16), 432)).tocsr() for j in range(3)]
    Y16 = sum((a.T @ a).toarray() for a in G16_tw)
    lam16, U16 = la.eigh(Y16)
    data_3d_L16 = {
        "d": 3, "n": 432, "seed": 7410016, "L": L16, "mesh": mesh16, "ids": ids16,
        "vol": vol16, "v_nod": v16, "pref": pref16, "signs": signs16, "pos": pos16,
        "G_tw": G16_tw, "unt_lap": sum(a.T @ a for a in G16_unt), "Y": Y16, "lam": lam16, "U": U16,
    }

    corner_rows = [
        _corner_lapse_eval(mesh_data[spec], [1, 2, 3])
        for spec in [(3, 64, 7410000), (3, 216, 7410001), (3, 512, 7410002), (4, 96, 7310000), (4, 192, 7310001), (4, 320, 7310002)]
    ] + [_corner_lapse_eval(data_3d_L16, [1, 2, 3])]

    p1_lapse_rows = [
        _moving_image_p1_lapse_hpp(mesh_data[spec], [1, 2, 3])
        for spec in [(3, 64, 7410000), (3, 216, 7410001), (3, 512, 7410002), (4, 96, 7310000), (4, 192, 7310001), (4, 320, 7310002)]
    ] + [_moving_image_p1_lapse_hpp(data_3d_L16, [1, 2, 3])]

    for cr, pr in zip(corner_rows, p1_lapse_rows):
        h1_c, h2_c = cr["harmonics"][0], cr["harmonics"][1]
        h1_p, h2_p = pr["harmonics"][0], pr["harmonics"][1]
        print(
            f"[Gate 3B] d={cr['d']} N={cr['n_sites']:3d} L0={cr['L0']:4.1f}: "
            f"Corner(q1/q2) B={h1_c['Hpp_B']:.5f}/{h2_c['Hpp_B']:.5f} F={h1_c['Hpp_F']:.5f}/{h2_c['Hpp_F']:.5f} (tad={cr['random_lapse_tadpole_abs']:.1e}) | "
            f"P1(q1/q2) B_ep={h1_p['Hpp_B_endpoint']:.5f}/{h2_p['Hpp_B_endpoint']:.5f} F_comp={h1_p['Hpp_F_compressed']:.5f}/{h2_p['Hpp_F_compressed']:.5f}",
            flush=True,
        )

    elapsed = time.perf_counter() - t0
    out = {
        "meta": {
            "script": "research/substructure_gates/tier1/s12n_transfer_and_pv_current.py",
            "elapsed_seconds": elapsed,
            "zero_mc": True,
        },
        "gate1_gpt_pro_verification": {
            "gate1A_heat_budget_option_b_vetoes": g1a,
            "gate1B_matched_pv": g1b,
            "gate1C_wilson_negative_controls": g1c,
            "gate1D_slicing_diagnostics": {
                "thread_ward_3d_64": tw,
                "tilt_4term_decomposition": tilt_rows,
            },
        },
        "gate2_option_a_proper_time_transfer": g2,
        "gate3_simplicial_pv_audit_and_current_gate": {
            "gate3A_continuum_fb_kcut_ref": {"d3": cont_fb[3], "d4": cont_fb[4]},
            "gate3A_simplicial_pv_decomposition": pv_audit_rows,
            "gate3B_corner_lapse_q_scaling": corner_rows,
            "gate3B_moving_image_p1_lapse_q_scaling": p1_lapse_rows,
        },
    }

    out_path = Path("research/substructure_gates/results/s12n_transfer_and_pv_current.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"Saved {out_path} in {elapsed:.2f} s", flush=True)


if __name__ == "__main__":
    main()
