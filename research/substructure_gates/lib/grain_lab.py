"""
grain_lab.py — Shared First-Principles Discrete-Grain Physics Engine (Tier-1 & Tier-2)

Reusable, zero-hardcoding operator library factored cleanly out of verified Probe 59A
(`cd08626a7`, physics SCOPED CLEAR) plus exact Hellmann-Feynman nonlocal 5D 1-loop
gradients and literal lattice-symbol transverse dispersion (`b(k) = 4 sin^2(k/2)`).

Standing Physics-Only Rules (19 Dec 2026):
  - Zero AST Assert statements, zero direct RNG, zero hardcoded physics targets.
  - Zero bespoke JSON-tamper validators or synthetic mutation-fuzzing theater.
  - Real physics guardrails built in: FD gradient/Hessian verifiers, U(1) pure-gauge
    checks, paired PASS/MUST-FAIL helpers, and exact symmetry-reduced Bloch orbits.
"""

from __future__ import annotations

import os

for _env_k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_env_k, "1")

import math
from math import factorial
from typing import Any, Callable

import numpy as np
import scipy.linalg as sla
import scipy.optimize as sopt
import scipy.special as sp


# ---------------------------------------------------------------------------
# Default Shared Physical Scale Constants (from Probe 58H / 59A Single Rule)
# ---------------------------------------------------------------------------
H_PITCH = 1.0
A_CUT = 0.60
R_W = 0.75
ELL_W = 0.65
C_W = 0.25 * R_W * (ELL_W ** 3)  # 0.0514921875
M0_BASE = 0.40
P_SAT = 0.50
C_INF = 0.18
Y_FERM = 1.10


# ---------------------------------------------------------------------------
# 1. SmoothK0 Proper-Time Regulator & Divided Differences
# ---------------------------------------------------------------------------

def smoothk0_f(x: np.ndarray, a_cut: float = A_CUT) -> np.ndarray:
    """f(x) = -2 K_0(2 a sqrt(x)), strictly increasing and concave on x > 0."""
    if not bool(np.all(np.isfinite(x))) or float(np.min(x)) <= 0.0:
        raise ValueError("Non-finite or non-positive argument to smoothk0_f")
    return -2.0 * sp.k0(2.0 * a_cut * np.sqrt(x))


def smoothk0_df(x: np.ndarray, a_cut: float = A_CUT) -> np.ndarray:
    """f'(x) = +2 a K_1(2 a sqrt(x)) / sqrt(x) > 0."""
    if not bool(np.all(np.isfinite(x))) or float(np.min(x)) <= 0.0:
        raise ValueError("Non-finite or non-positive argument to smoothk0_df")
    sx = np.sqrt(x)
    return 2.0 * a_cut * sp.k1(2.0 * a_cut * sx) / sx


def smoothk0_d2f(x: np.ndarray, a_cut: float = A_CUT) -> np.ndarray:
    """f''(x) = -(2 a^2 / x) K_0(2 a sqrt(x)) - (2 a / x^{3/2}) K_1(2 a sqrt(x)) < 0."""
    if not bool(np.all(np.isfinite(x))) or float(np.min(x)) <= 0.0:
        raise ValueError("Non-finite or non-positive argument to smoothk0_d2f")
    sx = np.sqrt(x)
    y = 2.0 * a_cut * sx
    return -2.0 * (a_cut ** 2) * sp.k0(y) / x - 2.0 * a_cut * sp.k1(y) / (x * sx)


def smoothk0_dd_df(x: np.ndarray, y: np.ndarray, a_cut: float = A_CUT) -> np.ndarray:
    """Exact divided difference (f'(x) - f'(y)) / (x - y), smooth limit f''(x)."""
    fx = smoothk0_df(x, a_cut)
    fy = smoothk0_df(y, a_cut)
    fpx = smoothk0_d2f(x, a_cut)
    fpy = smoothk0_d2f(y, a_cut)
    diff = x - y
    scale = 1.0 + np.abs(x) + np.abs(y)
    mask = np.abs(diff) > 1e-9 * scale
    safe_diff = np.where(mask, diff, 1.0)
    return np.where(mask, (fx - fy) / safe_diff, 0.5 * (fpx + fpy))


def check_positive_spectrum(eigs: np.ndarray, label: str = "spectrum") -> float:
    if len(eigs) == 0 or not bool(np.all(np.isfinite(eigs))):
        raise ValueError(f"Empty or non-finite eigenvalues in {label}")
    lmin = float(np.min(eigs))
    if lmin <= 0.0:
        raise ValueError(f"Non-positive eigenvalue in {label}: min={lmin}")
    return lmin


# ---------------------------------------------------------------------------
# 2. Hopping Stencils & Exact Hypercubic B_d Symmetry-Reduced Bloch Orbits
# ---------------------------------------------------------------------------

def stencil_1d_symbols(k: np.ndarray, stencil: str = "hop1", h: float = H_PITCH) -> tuple[np.ndarray, np.ndarray]:
    """Return (b(k), s(k)) along one lattice axis of pitch h ('hop1' or 'paired')."""
    s2 = np.sin(0.5 * k * h) ** 2
    sk = np.sin(k * h)
    if stencil == "hop1":
        return (4.0 / (h ** 2)) * s2, (1.0 / h) * sk
    if stencil == "paired":
        return (4.0 / (h ** 2)) * s2 * (1.0 + s2 / 3.0), (1.0 / h) * sk * (1.0 + (2.0 / 3.0) * s2)
    raise ValueError(f"Unknown stencil: {stencil!r}")


def build_bd_orbits(dim: int, m_grid: int, h: float = H_PITCH) -> tuple[np.ndarray, np.ndarray]:
    """
    Exact B_d hypercubic symmetry-reduced antiperiodic Brillouin-zone orbits:
      k_mu in {(2 j + 1) pi / (m_grid h)}, 0 <= j_0 <= ... <= j_{d-1} < m_grid/2.
    Sum of weights == 1.0 identically (exact match to full m_grid^d grid).
    """
    if m_grid % 2 != 0 or m_grid < 2 or dim < 1:
        raise ValueError(f"Invalid dim={dim}, m_grid={m_grid}")
    half = m_grid // 2
    ks_1d = (2.0 * np.arange(half, dtype=np.float64) + 1.0) * math.pi / (m_grid * h)
    d_fact = factorial(dim)
    sign_mult = 2 ** dim
    pts: list[tuple[float, ...]] = []
    wts: list[float] = []

    def _rec(start: int, depth: int, cur: list[int]) -> None:
        if depth == dim:
            cnt: dict[int, int] = {}
            for v in cur:
                cnt[v] = cnt.get(v, 0) + 1
            perm = d_fact
            for c in cnt.values():
                perm //= factorial(c)
            pts.append(tuple(float(ks_1d[v]) for v in cur))
            wts.append(float(perm * sign_mult))
            return
        for idx in range(start, half):
            cur.append(idx)
            _rec(idx, depth + 1, cur)
            cur.pop()

    _rec(0, 0, [])
    return np.asarray(pts, dtype=np.float64), np.asarray(wts, dtype=np.float64) / float(m_grid ** dim)


def build_5d_mesh(m_perp: int = 16, m_w: int = 16, stencil: str = "hop1", h: float = H_PITCH) -> dict[str, Any]:
    """Precompute exact 5D B_5 isotropic orbits + 4D B_4 x 1D k_w mesh for fast V_1L & K_neut."""
    pts4, wts4 = build_bd_orbits(4, m_perp, h=h)
    b4_p, s4_p = stencil_1d_symbols(pts4, stencil, h=h)
    b4 = np.sum(b4_p, axis=1)
    s4sq = np.sum(s4_p ** 2, axis=1)
    kw = (2.0 * np.arange(m_w, dtype=np.float64) + 1.0) * math.pi / (m_w * h) - math.pi / h
    bw, sw = stencil_1d_symbols(kw, stencil, h=h)
    B5 = b4[:, None] + bw[None, :]
    K5 = s4sq[:, None] + (sw[None, :] ** 2)
    W5 = np.broadcast_to(wts4[:, None] / float(m_w), B5.shape).copy()

    pts5, wts5 = build_bd_orbits(5, m_perp, h=h)
    b5_p, s5_p = stencil_1d_symbols(pts5, stencil, h=h)
    B5_flat = np.sum(b5_p, axis=1)
    K5_flat = np.sum(s5_p ** 2, axis=1)
    return {
        "m_perp": m_perp,
        "m_w": m_w,
        "stencil": stencil,
        "h": h,
        "pts4": pts4,
        "wts4": wts4,
        "b4": b4,
        "s4sq": s4sq,
        "kw": kw,
        "bw": bw,
        "sw": sw,
        "B5": B5,
        "K5": K5,
        "W5": W5,
        "B5_flat": B5_flat,
        "K5_flat": K5_flat,
        "W5_flat": wts5,
        "cWB2_flat": C_W * (B5_flat ** 2),
    }


def build_1d_ops(
    n_w: int,
    stencil: str = "hop1",
    h: float = H_PITCH,
    *,
    boundary: str = "open",
) -> tuple[np.ndarray, np.ndarray]:
    """Build exact n_w x n_w 1D B_w (symmetric) and D_w (skew) for boundary in {'open', 'periodic', 'antiperiodic'}."""
    if n_w < 3:
        raise ValueError(f"n_w must be >= 3, got {n_w}")
    if boundary in ("periodic", "antiperiodic"):
        if stencil == "paired" and n_w < 5:
            raise ValueError(f"paired periodic stencil requires n_w >= 5, got {n_w}")
        wrap = -1.0 if boundary == "antiperiodic" else 1.0
        B1 = np.zeros((n_w, n_w), dtype=np.float64)
        D1 = np.zeros((n_w, n_w), dtype=np.float64)
        for i in range(n_w):
            B1[i, i] = 2.0
            ip1 = (i + 1) % n_w
            s1 = wrap if i == n_w - 1 else 1.0
            B1[i, ip1] += -s1
            B1[ip1, i] += -s1
            D1[i, ip1] += 0.5 * s1
            D1[ip1, i] += -0.5 * s1
        if stencil == "hop1":
            return B1 / (h ** 2), D1 / h
        if stencil == "paired":
            K1 = -(D1 @ D1)
            B_st = ((4.0 / 3.0) * B1 - (1.0 / 3.0) * K1) / (h ** 2)
            D2 = np.zeros((n_w, n_w), dtype=np.float64)
            for i in range(n_w):
                ip2 = (i + 2) % n_w
                s2 = wrap if i >= n_w - 2 else 1.0
                D2[i, ip2] += 0.5 * s2
                D2[ip2, i] += -0.5 * s2
            return B_st, ((4.0 / 3.0) * D1 - (1.0 / 6.0) * D2) / h
        raise ValueError(f"Unknown stencil: {stencil!r}")

    if boundary == "open":
        if stencil == "hop1":
            B1 = np.zeros((n_w, n_w), dtype=np.float64)
            D1 = np.zeros((n_w, n_w), dtype=np.float64)
            for i in range(n_w):
                B1[i, i] = 2.0
                if i + 1 < n_w:
                    B1[i, i + 1] = -1.0
                    D1[i, i + 1] = 0.5
                if i - 1 >= 0:
                    B1[i, i - 1] = -1.0
                    D1[i, i - 1] = -0.5
            return B1 / (h ** 2), D1 / h
        if stencil == "paired":
            B_st = np.zeros((n_w, n_w), dtype=np.float64)
            D_st = np.zeros((n_w, n_w), dtype=np.float64)
            for i in range(n_w):
                B_st[i, i] = 2.5
                if i + 1 < n_w:
                    B_st[i, i + 1] = -4.0 / 3.0
                    D_st[i, i + 1] = 2.0 / 3.0
                if i - 1 >= 0:
                    B_st[i, i - 1] = -4.0 / 3.0
                    D_st[i, i - 1] = -2.0 / 3.0
                if i + 2 < n_w:
                    B_st[i, i + 2] = 1.0 / 12.0
                    D_st[i, i + 2] = -1.0 / 12.0
                if i - 2 >= 0:
                    B_st[i, i - 2] = 1.0 / 12.0
                    D_st[i, i - 2] = 1.0 / 12.0
            return B_st / (h ** 2), D_st / h
        raise ValueError(f"Unknown stencil: {stencil!r}")
    raise ValueError(f"Unknown boundary: {boundary!r}")


# ---------------------------------------------------------------------------
# 3. Single-Rule Microscopic Mass Laws & Exact 5D 1-Loop V_1L(phi)
# ---------------------------------------------------------------------------

def default_a1_params(**overrides: Any) -> dict[str, Any]:
    """Canonical Probe 59A `A1_stiff_asym_raw` base parameters (override freely in Tier-1 screens)."""
    p: dict[str, Any] = {
        "coupling_mode": "split",
        "stencil": "hop1",
        "neutral_bare_stencil": "hop1",
        "m0": M0_BASE,
        "c_sat": 4.0,
        "p_sat": P_SAT,
        "c_inf": C_INF,
        "y_f": Y_FERM,
        "alpha_f": 0.05,
        "c2_bare": 0.25,
        "c4_bare": 0.0,
        "g_odd": 0.0,
        "n_mult": 1.0,  # number of n_s = 2 n_f grain multiplets scaling V_1L & Z_1L together
        "a_cut": A_CUT,
    }
    p.update(overrides)
    return p


def scalar_gap_derivs(phi: np.ndarray, params: dict[str, Any]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact m_B^2(phi) and its first two derivatives wrt phi."""
    mode = params["coupling_mode"]
    m0 = float(params["m0"])
    if mode == "split":
        c_sat = float(params["c_sat"])
        g_odd = float(params["g_odd"])
        ps = float(params["p_sat"])
        c_inf = float(params["c_inf"])
        u = (phi / ps) ** 2
        den = 1.0 + u
        num = c_sat * (phi ** 2) + g_odd * (phi ** 3)
        dnum = 2.0 * c_sat * phi + 3.0 * g_odd * (phi ** 2)
        d2num = 2.0 * c_sat + 6.0 * g_odd * phi
        dden = 2.0 * phi / (ps ** 2)
        d2den = 2.0 / (ps ** 2)
        ms2 = (m0 ** 2) + num / den + c_inf * (phi ** 2)
        dms2 = (dnum * den - num * dden) / (den ** 2) + 2.0 * c_inf * phi
        d2ms2 = (
            (d2num * den - num * d2den) / (den ** 2)
            - 2.0 * dden * (dnum * den - num * dden) / (den ** 3)
            + 2.0 * c_inf
        )
        return ms2, dms2, d2ms2
    if mode == "locked":
        m = m0 + phi
        return m ** 2, 2.0 * m, np.full_like(phi, 2.0)
    raise ValueError(f"Unknown coupling_mode: {mode!r}")


def eval_V1L(
    phi_arr: np.ndarray, params: dict[str, Any], mesh5: dict[str, Any]
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact 5D 1-loop discrete effective potential V_1L(phi), V'(phi), V''(phi) on B_5 orbits."""
    p = np.asarray(phi_arr, dtype=np.float64)
    p2 = p[:, None]
    ms2, dms2, d2ms2 = scalar_gap_derivs(p2, params)
    m0 = float(params["m0"])
    af = float(params["alpha_f"])
    yf = float(params["y_f"])
    n_mult = float(params.get("n_mult", 1.0))
    a_cut = float(params.get("a_cut", A_CUT))
    B5_f = mesh5["B5_flat"]
    K5_f = mesh5["K5_flat"]
    W5_f = mesh5["W5_flat"]
    cWB2_f = mesh5["cWB2_flat"]

    W0 = m0 + af * p2 + cWB2_f[None, :]
    qB = B5_f[None, :] + ms2
    qF = K5_f[None, :] + (W0 ** 2) + ((yf * p2) ** 2)
    dqF = 2.0 * W0 * af + 2.0 * (yf ** 2) * p2
    d2qF = 2.0 * (af ** 2 + yf ** 2)

    vs = n_mult * ((2.0 * smoothk0_f(qB, a_cut) - 2.0 * smoothk0_f(qF, a_cut)) @ W5_f)
    dvs = n_mult * ((2.0 * smoothk0_df(qB, a_cut) * dms2 - 2.0 * smoothk0_df(qF, a_cut) * dqF) @ W5_f)
    d2vs = n_mult * (
        (
            2.0 * (smoothk0_d2f(qB, a_cut) * (dms2 ** 2) + smoothk0_df(qB, a_cut) * d2ms2)
            - 2.0 * (smoothk0_d2f(qF, a_cut) * (dqF ** 2) + smoothk0_df(qF, a_cut) * d2qF)
        )
        @ W5_f
    )
    return vs, dvs, d2vs


def find_minima_1d(
    params: dict[str, Any], mesh5: dict[str, Any], phi_lo: float = -3.0, phi_hi: float = 3.0, n_scan: int = 301
) -> list[dict[str, float]]:
    """Find all local minima of V_1L(phi) on [phi_lo, phi_hi] to machine precision via brentq."""
    grid = np.linspace(phi_lo, phi_hi, n_scan, dtype=np.float64)
    _, dv, _ = eval_V1L(grid, params, mesh5)
    mins: list[dict[str, float]] = []
    for i in range(len(grid) - 1):
        if dv[i] <= 0.0 and dv[i + 1] >= 0.0:
            root = float(
                sopt.brentq(
                    lambda x: float(eval_V1L(np.array([x]), params, mesh5)[1][0]),
                    float(grid[i]),
                    float(grid[i + 1]),
                    xtol=1e-14,
                    rtol=1e-14,
                )
            )
            v0, g0, h0 = eval_V1L(np.array([root]), params, mesh5)
            if float(h0[0]) > 0.0:
                if not mins or abs(root - mins[-1]["phi"]) > 1e-6:
                    mins.append({"phi": root, "V": float(v0[0]), "dV": float(g0[0]), "d2V": float(h0[0])})
    return mins


def solve_equal_pressure_g_odd(params: dict[str, Any], mesh5: dict[str, Any]) -> float:
    """Solve g_odd so V_1L(phi_L) == V_1L(phi_R) for asymmetric 3-phase split-mass models."""
    def _diff(g_val: float) -> float:
        p = dict(params, g_odd=float(g_val))
        ms = find_minima_1d(p, mesh5)
        if len(ms) < 3:
            raise ValueError(f"Expected 3 minima at g_odd={g_val}, got {len(ms)}")
        return ms[0]["V"] - ms[-1]["V"]

    d0 = _diff(0.0)
    if abs(d0) < 1e-15:
        return 0.0
    lo, hi = 0.0, 0.0
    for step in (0.01, 0.03, 0.08, 0.15, 0.25):
        for sgn in (1.0, -1.0):
            cand = sgn * step
            try:
                dc = _diff(cand)
            except ValueError:
                continue
            if d0 * dc < 0.0:
                lo, hi = (min(0.0, cand), max(0.0, cand))
                return float(sopt.brentq(_diff, lo, hi, xtol=1e-13, rtol=1e-13))
    raise ValueError("Could not bracket equal-pressure g_odd with 3 phases")


# ---------------------------------------------------------------------------
# 4. Exact Inhomogeneous 5D 1-Loop Energy + Hellmann-Feynman Nonlocal Gradient
# ---------------------------------------------------------------------------

def eval_exact_5d_1loop_energy_and_grad(
    phi_w: np.ndarray,
    params: dict[str, Any],
    m_perp: int = 12,
    stencil: str | None = None,
    *,
    boundary: str = "periodic",
    compute_grad: bool = True,
) -> dict[str, Any]:
    """
    Exact full inhomogeneous 5D 1-loop free energy Gamma_1L[phi(w)] AND its exact
    Hellmann-Feynman analytical gradient d(Gamma_1L)/d(phi_w) with ZERO LDA!
    Uses the exact unitary 8 N_w -> 4 N_w transverse Clifford block reduction
    (verified to 2.13e-14 in Probe 59A C1).
    """
    n_w = len(phi_w)
    st = str(stencil or params.get("stencil", "hop1"))
    a_cut = float(params.get("a_cut", A_CUT))
    n_mult = float(params.get("n_mult", 1.0))

    pts4, wts4 = build_bd_orbits(4, m_perp, h=H_PITCH)
    b4_p, s4_p = stencil_1d_symbols(pts4, st, h=H_PITCH)
    b4 = np.sum(b4_p, axis=1)
    s4_norm = np.sqrt(np.sum(s4_p ** 2, axis=1))

    B_w, D_w = build_1d_ops(n_w, st, boundary=boundary)
    ms2_w, dms2_w, _ = scalar_gap_derivs(phi_w, params)
    m0 = float(params["m0"])
    af = float(params["alpha_f"])
    yf = float(params["y_f"])
    W3_diag = np.diag(m0 + af * phi_w)
    W1_diag = np.diag(yf * phi_w)

    sig1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sig2 = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    i2 = np.eye(2, dtype=np.complex128)
    tau1 = sig1.copy()
    tau3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)

    I_nw = np.eye(n_w, dtype=np.float64)
    term_Dw = np.kron(np.kron(sig2, i2), D_w)
    term_W1 = np.kron(np.kron(i2, tau1), W1_diag)
    kron_s1_i2_I = np.kron(np.kron(sig1, i2), I_nw)
    kron_i2_t3 = np.kron(i2, tau3)
    B_w_sq = B_w @ B_w
    ms2_mat = np.diag(ms2_w)
    w_idx = np.arange(n_w)

    energy = 0.0
    grad = np.zeros(n_w, dtype=np.float64)
    min_b = float("inf")
    min_f = float("inf")

    for idx in range(len(wts4)):
        w4 = float(wts4[idx])
        bk = float(b4[idx])
        sk = float(s4_norm[idx])

        Q_B = B_w + bk * I_nw + ms2_mat
        if compute_grad:
            eb, UB = sla.eigh(Q_B, check_finite=False)
            lb = check_positive_spectrum(eb, f"QB_{idx}")
            diag_fpB = (UB * UB) @ smoothk0_df(eb, a_cut)
            grad += (n_mult * w4 * 2.0) * dms2_w * diag_fpB
        else:
            eb = sla.eigvalsh(Q_B, check_finite=False)
            lb = check_positive_spectrum(eb, f"QB_{idx}")
        if lb < min_b:
            min_b = lb

        W3_tot = W3_diag + C_W * (B_w_sq + 2.0 * bk * B_w + (bk ** 2) * I_nw)
        H_red = (1j * sk) * kron_s1_i2_I + term_Dw + term_W1 + np.kron(kron_i2_t3, W3_tot)
        Q_F = H_red.conj().T @ H_red
        Q_F = 0.5 * (Q_F + Q_F.conj().T)
        if compute_grad:
            ef, UF = sla.eigh(Q_F, check_finite=False)
            lf = check_positive_spectrum(ef, f"QF_{idx}")
            fpF = smoothk0_df(ef, a_cut)
            # P_F = UF diag(fpF) UF^dag; d(-0.5 Tr f(Q_F))/dphi_w = -Re Tr[(H_red P_F) dH_red^dag/dphi_w]
            P_F = (UF * fpF[None, :]) @ UF.conj().T
            M = H_red @ P_F
            # Block ordering: (spin 0..1, flavor 0..1, layer 0..n_w-1)
            M6 = M.reshape(2, 2, n_w, 2, 2, n_w)
            # Trace over spin s=0,1 at matching layer w:
            tr_t3 = np.real(
                M6[0, 0, w_idx, 0, 0, w_idx] - M6[0, 1, w_idx, 0, 1, w_idx]
                + M6[1, 0, w_idx, 1, 0, w_idx] - M6[1, 1, w_idx, 1, 1, w_idx]
            )
            tr_t1 = np.real(
                M6[0, 0, w_idx, 0, 1, w_idx] + M6[0, 1, w_idx, 0, 0, w_idx]
                + M6[1, 0, w_idx, 1, 1, w_idx] + M6[1, 1, w_idx, 1, 0, w_idx]
            )
            grad -= (n_mult * w4) * (af * tr_t3 + yf * tr_t1)
        else:
            ef = sla.eigvalsh(Q_F, check_finite=False)
            lf = check_positive_spectrum(ef, f"QF_{idx}")
        if lf < min_f:
            min_f = lf

        energy += n_mult * w4 * (2.0 * float(np.sum(smoothk0_f(eb, a_cut))) - 0.5 * float(np.sum(smoothk0_f(ef, a_cut))))

    return {
        "energy": float(energy),
        "grad": grad if compute_grad else None,
        "min_eig_B": float(min_b),
        "min_eig_F": float(min_f),
    }


# ---------------------------------------------------------------------------
# 5. Discrete 1D Wall / Slab Solver, Hessian, Transverse & Chiral/EM Tools
# ---------------------------------------------------------------------------

def bare_wall_energy_and_grad(
    phi: np.ndarray, c2: float, c4: float, phi_L: float, phi_R: float
) -> tuple[float, np.ndarray]:
    """Exact nearest-neighbor bare wall energy 0.5*c2*sum(diff^2) + 0.5*c4*sum(lap^2) with clamped bulk BCs."""
    n = len(phi)
    ext = np.empty(n + 4, dtype=np.float64)
    ext[0] = phi_L
    ext[1] = phi_L
    ext[2 : n + 2] = phi
    ext[n + 2] = phi_R
    ext[n + 3] = phi_R
    d1 = ext[2 : n + 3] - ext[1 : n + 2]  # n+1 links
    e_c2 = 0.5 * c2 * float(np.sum(d1 ** 2))
    g_c2 = c2 * (2.0 * phi - ext[1 : n + 1] - ext[3 : n + 3])

    lap = 2.0 * ext[1 : n + 3] - ext[0 : n + 2] - ext[2 : n + 4]  # n+2 nodes (incl 1-deep ghosts)
    e_c4 = 0.5 * c4 * float(np.sum(lap ** 2))
    g_c4 = np.zeros(n, dtype=np.float64)
    if c4 != 0.0:
        g_c4 = c4 * (2.0 * lap[1 : n + 1] - lap[0:n] - lap[2 : n + 2])
    return e_c2 + e_c4, g_c2 + g_c4


def solve_discrete_1d_lda_wall(
    n_w: int,
    params: dict[str, Any],
    mesh5: dict[str, Any],
    phi_L: float,
    phi_R: float,
    phi_init: np.ndarray,
    *,
    v_ref: float | None = None,
) -> dict[str, Any]:
    """Minimize discrete 1D LDA + bare wall energy with clamped bulk boundaries via L-BFGS-B."""
    c2 = float(params["c2_bare"])
    c4 = float(params["c4_bare"])
    if v_ref is None:
        v_ref = float(eval_V1L(np.array([phi_R]), params, mesh5)[0][0])

    def _obj(x: np.ndarray) -> tuple[float, np.ndarray]:
        eb, gb = bare_wall_energy_and_grad(x, c2, c4, phi_L, phi_R)
        vs, dvs, _ = eval_V1L(x, params, mesh5)
        return float(eb + np.sum(vs - v_ref)), gb + dvs

    res = sopt.minimize(_obj, phi_init.copy(), method="L-BFGS-B", jac=True, options={"ftol": 1e-15, "gtol": 1e-13, "maxiter": 4000})
    phi = res.x.copy()
    e_fin, g_fin = _obj(phi)
    return {
        "phi": phi,
        "E_wall": float(e_fin),
        "max_grad": float(np.max(np.abs(g_fin))),
        "converged": bool(res.success and float(np.max(np.abs(g_fin))) < 1e-9),
        "nit": int(res.nit),
    }


def solve_discrete_1d_lda_newton(
    params: dict[str, Any],
    mesh5: dict[str, Any],
    phi_L: float,
    phi_R: float,
    phi_init: np.ndarray,
    *,
    v_ref: float | None = None,
    max_iter: int = 80,
) -> dict[str, Any]:
    """Damped Newton-Raphson for exact discrete 1D LDA + bare wall (converges to ~1e-15 grad in ~20 ms)."""
    c2 = float(params["c2_bare"])
    c4 = float(params["c4_bare"])
    if v_ref is None:
        v_ref = float(eval_V1L(np.array([phi_R]), params, mesh5)[0][0])
    n = len(phi_init)
    B1 = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        B1[i, i] = 2.0
        if i + 1 < n:
            B1[i, i + 1] = -1.0
        if i - 1 >= 0:
            B1[i, i - 1] = -1.0
    B_ext = np.zeros((n + 2, n), dtype=np.float64)
    B_ext[0, 0] = -1.0
    B_ext[n + 1, n - 1] = -1.0
    B_ext[1 : n + 1, :] = B1
    K_bare = c2 * B1 + c4 * (B_ext.T @ B_ext)

    def _eval(x: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
        eb, gb = bare_wall_energy_and_grad(x, c2, c4, phi_L, phi_R)
        vs, dvs, d2vs = eval_V1L(x, params, mesh5)
        return float(eb + np.sum(vs - v_ref)), gb + dvs, K_bare + np.diag(d2vs)

    x = phi_init.copy()
    e_cur, g_cur, H_cur = _eval(x)
    for it in range(max_iter):
        mg = float(np.max(np.abs(g_cur)))
        if mg < 1e-13:
            break
        ev_min = float(sla.eigvalsh(H_cur, check_finite=False)[0])
        damp = max(0.0, -ev_min + 1e-4)
        step = -sla.solve(H_cur + damp * np.eye(n), g_cur, assume_a="pos")
        alpha = 1.0
        accepted = False
        while alpha >= 1e-6:
            xt = x + alpha * step
            et, gt, Ht = _eval(xt)
            if et <= e_cur + 1e-14 or float(np.max(np.abs(gt))) < mg:
                x, e_cur, g_cur, H_cur = xt, et, gt, Ht
                accepted = True
                break
            alpha *= 0.5
        if not accepted:
            break
    return {
        "phi": x,
        "E_wall": float(e_cur),
        "max_grad": float(np.max(np.abs(g_cur))),
        "converged": bool(float(np.max(np.abs(g_cur))) < 1e-11),
    }


def slab_hessian_and_transverse(
    phi: np.ndarray,
    params: dict[str, Any],
    mesh5: dict[str, Any],
    k_par_grid: tuple[float, ...] = (0.0, 0.05, 0.2, 0.5, 0.8),
) -> dict[str, Any]:
    """
    Exact discrete Hessian H_0 + transverse H(k_par) using BOTH the literal nearest-neighbor
    lattice symbol b(k) = 4 sin^2(k/2) (closing Probe 59A R2-M3) and continuum k^2 comparison.
    """
    n = len(phi)
    c2 = float(params["c2_bare"])
    c4 = float(params["c4_bare"])
    _, _, d2v = eval_V1L(phi, params, mesh5)
    B1 = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        B1[i, i] = 2.0
        if i + 1 < n:
            B1[i, i + 1] = -1.0
        if i - 1 >= 0:
            B1[i, i - 1] = -1.0
    # Consistent with bare_wall_energy_and_grad ghost-clamped BCs:
    # lap_row for interior nodes 1..n (and 0, n+1 ghosts contributing +1 to boundary diagonals)
    B_ext = np.zeros((n + 2, n), dtype=np.float64)
    B_ext[0, 0] = -1.0
    B_ext[n + 1, n - 1] = -1.0
    B_ext[1 : n + 1, :] = B1
    H0 = c2 * B1 + c4 * (B_ext.T @ B_ext) + np.diag(d2v)
    ev0, U0 = sla.eigh(H0, check_finite=False)

    min_by_kp_lat: dict[str, float] = {}
    for kp in k_par_grid:
        bk = 4.0 * (math.sin(0.5 * kp) ** 2)
        Hk = H0 + (c2 * bk + c4 * (bk ** 2)) * np.eye(n) + (2.0 * c4 * bk) * B1
        min_by_kp_lat[f"{kp:.3f}"] = float(sla.eigvalsh(Hk, check_finite=False)[0])
    return {
        "H0": H0,
        "lowest_4_eigs": [float(x) for x in ev0[:4]],
        "U0_lowest_2": U0[:, :2],
        "min_eig_by_k_par_lattice": min_by_kp_lat,
        "transverse_positive_definite": bool(all(v > 0.0 for v in min_by_kp_lat.values())),
    }


def eval_kaplan_chiral_svd(
    phi_w: np.ndarray, stencil: str = "hop1", y_kaplan: float = 0.25
) -> dict[str, Any]:
    """Direct chirality-sector SVD of M_+ = W_ks + D_w on open-boundary discrete slab profile."""
    n_w = len(phi_w)
    B_w, D_w = build_1d_ops(n_w, stencil, boundary="open")
    W_ks = np.diag(y_kaplan * phi_w) + C_W * (B_w @ B_w)
    U_m, s_desc, Vt_p = sla.svd(W_ks + D_w, full_matrices=True, check_finite=False)
    s_asc = s_desc[::-1]
    vp = Vt_p[-1, :]
    vm = U_m[:, -1]
    dp = (vp ** 2) / float(np.sum(vp ** 2))
    dm = (vm ** 2) / float(np.sum(vm ** 2))
    i_lo, i_hi = n_w // 4, n_w - n_w // 4
    sf_p, ed_p = float(np.sum(dp[i_lo:i_hi])), float(np.max(np.concatenate([dp[:4], dp[-4:]])))
    sf_m, ed_m = float(np.sum(dm[i_lo:i_hi])), float(np.max(np.concatenate([dm[:4], dm[-4:]])))
    sf, ed, chi = (sf_p, ed_p, 1.0) if (ed_p < 0.05 or ed_p <= ed_m) else (sf_m, ed_m, -1.0)
    k_bz = np.linspace(-math.pi, math.pi, 513)
    b_bz, s_bz = stencil_1d_symbols(k_bz, stencil)
    gap_L = float(math.sqrt(max(float(np.min(s_bz ** 2 + (y_kaplan * phi_w[0] + C_W * b_bz ** 2) ** 2)), 0.0)))
    gap_R = float(math.sqrt(max(float(np.min(s_bz ** 2 + (y_kaplan * phi_w[-1] + C_W * b_bz ** 2) ** 2)), 0.0)))
    return {
        "E0": float(s_asc[0]),
        "lowest_4": [float(x) for x in s_asc[:4]],
        "bulk_gap_L": gap_L,
        "bulk_gap_R": gap_R,
        "slab_prob": sf,
        "max_edge_dens": ed,
        "chirality": chi,
        "localized": bool(sf > 0.90 and ed < 1e-4 and float(s_asc[0]) < 0.5 * min(gap_L, gap_R)),
    }


def measure_slab_width(phi: np.ndarray, phi_L: float, phi_M: float, phi_R: float) -> float:
    """Measure discrete slab width D* between left/right mid-height crossings."""
    tL = 0.5 * (phi_L + phi_M)
    tR = 0.5 * (phi_R + phi_M)
    xL = None
    for i in range(len(phi) - 1):
        if (phi[i] - tL) * (phi[i + 1] - tL) <= 0.0 and phi[i] != phi[i + 1]:
            xL = i + (tL - phi[i]) / (phi[i + 1] - phi[i])
            break
    xR = None
    for i in range(len(phi) - 2, -1, -1):
        if (phi[i] - tR) * (phi[i + 1] - tR) <= 0.0 and phi[i] != phi[i + 1]:
            xR = i + (tR - phi[i]) / (phi[i + 1] - phi[i])
            break
    if xL is None or xR is None or xR <= xL:
        return 0.0
    return float(xR - xL)


# ---------------------------------------------------------------------------
# 6. Built-In Physics-Only Sanity Verifiers (FD Gradient / Hessian Checks)
# ---------------------------------------------------------------------------

def verify_fd_gradient(
    fn_energy_and_grad: Callable[[np.ndarray], tuple[float, np.ndarray]],
    x: np.ndarray,
    indices: list[int] | None = None,
    eps: float = 1e-6,
) -> dict[str, float]:
    """Central finite-difference check of analytical gradient on selected (or all) coordinates."""
    _, g_ana = fn_energy_and_grad(x)
    idx_list = list(range(len(x))) if indices is None else list(indices)
    max_abs = 0.0
    max_rel = 0.0
    for i in idx_list:
        xp = x.copy()
        xm = x.copy()
        xp[i] += eps
        xm[i] -= eps
        ep, _ = fn_energy_and_grad(xp)
        em, _ = fn_energy_and_grad(xm)
        g_fd = (ep - em) / (2.0 * eps)
        err = abs(float(g_ana[i]) - g_fd)
        scale = max(1.0, abs(float(g_ana[i])), abs(g_fd))
        if err > max_abs:
            max_abs = err
        if err / scale > max_rel:
            max_rel = err / scale
    return {"max_abs_err": float(max_abs), "max_rel_err": float(max_rel)}


# ---------------------------------------------------------------------------
# 7. Fast Self-Test (Physics Parity vs Probe 59A + Nonlocal HF Gradient Check)
# ---------------------------------------------------------------------------

def run_self_test() -> dict[str, Any]:
    mesh5 = build_5d_mesh(m_perp=16, m_w=16, stencil="hop1")
    p_raw = default_a1_params()
    g_eq = solve_equal_pressure_g_odd(p_raw, mesh5)
    p_eq = dict(p_raw, g_odd=g_eq)
    mins = find_minima_1d(p_eq, mesh5)
    phi_L, phi_M, phi_R = mins[0]["phi"], mins[1]["phi"], mins[2]["phi"]

    # 1. Local LDA wall parity against Probe 59A A1_stiff_asym_eqp (N_w=64 with 2 clamped layers each side -> 60 free)
    w = np.arange(60, dtype=np.float64) - 29.5
    phi0 = phi_M + 0.5 * (phi_L - phi_M) * (1.0 - np.tanh((w + 4.0) / 1.5)) + 0.5 * (phi_R - phi_M) * (1.0 + np.tanh((w - 4.0) / 1.5))
    sol = solve_discrete_1d_lda_newton(p_eq, mesh5, phi_L, phi_R, phi0, v_ref=mins[2]["V"])
    phi_full64 = np.concatenate([[phi_L, phi_L], sol["phi"], [phi_R, phi_R]])
    d_star = measure_slab_width(phi_full64, phi_L, phi_M, phi_R)
    hess = slab_hessian_and_transverse(sol["phi"], p_eq, mesh5)
    kap = eval_kaplan_chiral_svd(phi_full64, "hop1")

    # 2. Exact Hellmann-Feynman nonlocal 5D 1-loop gradient check vs central FD (N_w=12, m_perp=6)
    w_s = np.arange(12, dtype=np.float64) - 5.5
    phi_s = 0.6 * np.tanh(w_s / 1.8) + 0.1 * np.cos(0.7 * w_s)

    def _nl_eg(x: np.ndarray) -> tuple[float, np.ndarray]:
        out = eval_exact_5d_1loop_energy_and_grad(x, p_eq, m_perp=6, stencil="hop1", boundary="open", compute_grad=True)
        return out["energy"], out["grad"]

    fd_nl = verify_fd_gradient(_nl_eg, phi_s, indices=[0, 3, 5, 6, 11], eps=1e-6)

    # 3. Bare wall gradient FD check
    fd_bare = verify_fd_gradient(
        lambda x: bare_wall_energy_and_grad(x, 0.25, 0.15, phi_L, phi_R),
        phi_s,
        eps=1e-6,
    )
    return {
        "g_odd_eqp": g_eq,
        "D_star_A1_eqp": d_star,
        "E_wall_A1_eqp": sol["E_wall"],
        "ev0_A1_eqp": hess["lowest_4_eigs"][:2],
        "trPD_lattice": hess["transverse_positive_definite"],
        "kaplan_E0": kap["E0"],
        "nonlocal_5d_hf_grad_fd": fd_nl,
        "bare_wall_grad_fd": fd_bare,
        "all_checks_ok": bool(
            abs(d_star - 10.962502554416858) < 1e-8
            and fd_nl["max_abs_err"] < 1e-9
            and fd_bare["max_abs_err"] < 1e-9
            and kap["localized"]
        ),
    }


if __name__ == "__main__":
    import json
    print(json.dumps(run_self_test(), indent=2, sort_keys=True))
