#!/usr/bin/env python3
"""
Probe 37 (Stage 3, Gap 2B, v3): Ghost-Free SO(3,1) Spin-Connection Link (xi = 1)
and 1-Loop Quantum Ghost Audit (Axial Torsion + Single-Regulator Hybrid 1C TT)
================================================================================

Audit-hardened v3 resolving every finding from Blind Codex Audits R1 and R2
(audit_probe37_r1.md, audit_probe37_r2.md).

Key upgrades in v3:
  1. Single-Regulator Full-Tower Barvinsky-Vilkovisky Proper-Time TT Propagator
     (s >= 1/Lam_g^2) incorporating ALL 320 Geo-3 slab photon Sturm-Liouville
     modes + ALL 121 Geo-3 slab SUSY fermion KK modes + N_chi NJL grain Dirac
     fermions with Probe 26's exact P_slab weights (diagonal KK mode-sum
     approximation inherited from Probe 26; off-diagonal mixed KK-KK' vertex
     overlaps remain unmodeled and explicitly flagged).
  2. Full-Tower Weighted Sharp-Cutoff Kallen-Lehmann TT Propagator (s_max = Lam_g^2)
     including ALL 6 sub-cutoff Probe 26 diagonal channels (ph[0..4] + f[0]) +
     N_chi grain Dirac fermions, evaluated on spacelike z > 0 and physical-sheet
     timelike grid q in [0.10..0.90] (with explicit regulator comparison exposing
     the pure-induced r_0=0 BV proper-time cutoff at 0.791 Lam_g [N9] / 0.851
     Lam_g [N12] and the double-regulator 3B corridor r0_min_BV < r_0 <
     r0_max_EFT/(1+gamma_I^-2), tested at joint point r_0=0.40, gamma_I=3.0!).
  3. Single consistent Hermitian symmetrized Dirac action for BOTH G2 and G4
     (plus explicit unsymmetrized pure-trace V_mu non-Hermiticity proof
     i gamma^mu Omega_mu(V) = +(i/2) V_mu gamma^mu explaining why symmetrization
     is required for V-decoupling!), AND explicit G4 sensitivity test for minimal
     universal coupling of the light brane fermion f[0] to axial torsion A_mu.
  4. Honest P37C gate taxonomy distinguishing INAPPLICABLE (absent DOF) from
     UNTESTED_PREEMPTED (metric/axial loop not evaluated after G1/G3 kill),
     model-identity-driven closure/handoff (no count-only pass), strict
     root-residual validation on every numerical root, overflow-safe
     spsp.expn(2/3, x), and explicit domain guards on all helpers.

Zero assert statements. Zero direct RNG calls. Deterministic & warning-clean.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import sys
import time
import warnings
from typing import Any, Dict, List, Tuple

import numpy as np
import scipy.integrate as spi
import scipy.linalg as sla
import scipy.optimize as spo
import scipy.special as spsp
import sympy as sp

PROBE_VERSION = "probe37_v3"

# Pinned Probe 26 Hybrid 1C calibrated constants (commit 2cd4918a3):
P37_G4_FIXED = float((math.pi ** 2) / 2.0)
P37_NCHI_BRANCHES = (9, 12)
P37_C_PH_SLAB_P26 = -9.12847075521573
P37_C_F1_SLAB_P26 = 3.4961737794652064
P37_C_QED_GEO3_SLAB = -5.632296975750524
P37_C_TOTAL_HYBRID1C = 10.367703025805096
P37_LAM_G_OVER_MPL = 9.559698927763987
P37_MPL2_IND_OVER_LAM2 = 1.0 / (P37_LAM_G_OVER_MPL ** 2)
P37_MPL2_GRAIN_OVER_LAM2 = 16.0 / (96.0 * (math.pi ** 2))

# Exact Probe 26 Geo-3 5D slab operator parameters (pinned to probe_3d_stage3_grain_tegr_origin.py):
P37_GEO3_H0 = 2.0
P37_GEO3_HSLAB = 3.2
P37_GEO3_DW = 0.20
P37_GEO3_M_BULK = 2.6
P37_GEO3_LDOM = 6.0
P37_GEO3_NSL = 320
P37_GEO3_NF = 121
P37_GEO3_LAM_REF = 4.0

# Axial torsion & Barbero-Immirzi test points
P37_AXIAL_GA_SIGNED = -1.5
P37_AXIAL_GA = abs(P37_AXIAL_GA_SIGNED)
P37_LQG_GAMMA_I = 0.2375
P37_TEST_GAMMA_I = 3.0
P37_JOINT_DOUBLE_REG_R0 = 0.40  # Inside BOTH N9 (0.3156..0.5270) & N12 (0.2210..2.3516) double-reg corridors!

# Deterministic parameters
P37_MAX_LEAF_DEPTH = 64
P37_3C2_BOOST_RAPIDITY = 1.2
P37_3C2_PPN_TEST_X = 0.1
P37_TIMELIKE_Q_GRID = (0.10, 0.30, 0.50, 0.65, 0.80, 0.85, 0.90)

RESULTS_DIR = os.path.join("research", "substructure_gates", "results")
JSON_OUT = os.path.join(
    RESULTS_DIR, "probe37_3d_stage3_gap2b_so31_link_and_ghosts_results.json"
)
STDOUT_OUT = os.path.join(
    RESULTS_DIR, "probe37_3d_stage3_gap2b_so31_link_and_ghosts_stdout.txt"
)


# =============================================================================
# Core Safety / Validation / Overflow-Safe Schwinger & Geo-3 Slab Helpers
# =============================================================================

def _is_real_num(x: Any) -> bool:
    if isinstance(x, bool) or not isinstance(x, (int, float)):
        return False
    try:
        fv = float(x)
    except (OverflowError, ValueError, TypeError):
        return False
    return math.isfinite(fv)


def _is_strict_bool(x: Any) -> bool:
    return isinstance(x, bool)


def _all_finite_leaves(obj: Any, max_depth: int = P37_MAX_LEAF_DEPTH) -> bool:
    stack: List[Tuple[Any, int]] = [(obj, 0)]
    while stack:
        cur, depth = stack.pop()
        if depth > max_depth:
            return False
        if isinstance(cur, dict):
            for k, v in cur.items():
                if not isinstance(k, str):
                    return False
                stack.append((v, depth + 1))
        elif isinstance(cur, (list, tuple)):
            for item in cur:
                stack.append((item, depth + 1))
        elif isinstance(cur, bool):
            continue
        elif isinstance(cur, (int, float)):
            if not _is_real_num(cur):
                return False
        elif isinstance(cur, str):
            continue
        else:
            return False
    return True


def _schwinger_W(x: float) -> float:
    """Overflow-safe W(x) = int_1^inf e^{-x s}/s^2 ds = E_2(x) for x >= 0."""
    if not _is_real_num(x) or float(x) < 0.0:
        raise ValueError(f"_schwinger_W requires finite x >= 0, got {x!r}")
    return float(spsp.expn(2, float(x)))


def _schwinger_I3(x: float) -> float:
    """Overflow-safe I_3(x) = int_1^inf e^{-x s}/s^3 ds = E_3(x) for x >= 0 (no inf*0 nan!)."""
    if not _is_real_num(x) or float(x) < 0.0:
        raise ValueError(f"_schwinger_I3 requires finite x >= 0, got {x!r}")
    return float(spsp.expn(3, float(x)))


def _solve_njl_vstar(n_chi: int, g_4: float = P37_G4_FIXED) -> float:
    def _gap(v: float) -> float:
        return (1.0 / g_4) - (float(n_chi) / (4.0 * math.pi * math.pi)) * _schwinger_W(v * v)

    return float(spo.brentq(_gap, 1.0e-6, 5.0, xtol=1.0e-14, rtol=1.0e-14))


def _geo3_slab_envelope(w: np.ndarray, h_slab: float = P37_GEO3_HSLAB) -> np.ndarray:
    """Exact Probe 26 smooth C^infinity Geometry-3 slab envelope (edge width 0.12)."""
    return 0.5 * (np.tanh((w + 0.5 * h_slab) / 0.12) - np.tanh((w - 0.5 * h_slab) / 0.12))


def _solve_p26_geo3_towers() -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Replicates Probe 26's exact 320-cell Geo-3 photon Sturm-Liouville operator
    and 121-point SUSY bilayer fermion KK operator (read-only mirror; cross-checked
    to < 1e-10 against Probe 26's pinned c_ph_slab and c_f1_slab totals!).
    Returns (x_ph, P_ph, x_f, P_f) with x = m_n^2 / Lam_ref^2 (Lam_ref = 4.0).
    """
    l_dom = P37_GEO3_LDOM
    n_sl = P37_GEO3_NSL
    h = l_dom / float(n_sl)
    wc = -0.5 * l_dom + (np.arange(n_sl, dtype=np.float64) + 0.5) * h
    we = -0.5 * l_dom + np.arange(n_sl + 1, dtype=np.float64) * h

    def _Z_prof(w: np.ndarray) -> np.ndarray:
        env = _geo3_slab_envelope(w, P37_GEO3_HSLAB)
        asym = 1.0 + 0.5 * np.tanh(w / 0.35)
        return 1.0e-3 + (asym - 1.0e-3) * env

    Zc = _Z_prof(wc)
    Ze = _Z_prof(we)
    diag = np.zeros(n_sl, dtype=np.float64)
    off = np.zeros(n_sl - 1, dtype=np.float64)
    inv_h2 = 1.0 / (h * h)
    diag[1:] += Ze[1:-1] * inv_h2
    diag[:-1] += Ze[1:-1] * inv_h2
    off[:] = -Ze[1:-1] * inv_h2
    inv_sq = 1.0 / np.sqrt(Zc)
    H_sym = np.diag(diag * inv_sq * inv_sq)
    off_s = off * inv_sq[:-1] * inv_sq[1:]
    H_sym += np.diag(off_s, 1) + np.diag(off_s, -1)
    ev_ph, vecs_ph = sla.eigh(H_sym)
    M2_ph = np.maximum(ev_ph, 0.0)
    w_sm_ph = _geo3_slab_envelope(wc, P37_GEO3_HSLAB)
    P_ph = np.sum(w_sm_ph[:, None] * (vecs_ph ** 2), axis=0)

    # 121-point SUSY fermion KK operator
    n_f = P37_GEO3_NF
    wf = -0.5 * l_dom + (np.arange(n_f, dtype=np.float64) + 0.5) * (l_dom / float(n_f))
    dw_f = l_dom / float(n_f)
    k_grid = 2.0 * math.pi * np.fft.fftfreq(n_f, d=dw_f)
    F_mat = np.fft.fft(np.eye(n_f, dtype=np.complex128), axis=0) / math.sqrt(float(n_f))
    Dw = np.real(F_mat.conj().T @ np.diag(1j * k_grid) @ F_mat)
    xp_f = (wf + 0.5 * P37_GEO3_H0) / P37_GEO3_DW
    xm_f = (wf - 0.5 * P37_GEO3_H0) / P37_GEO3_DW
    Mw = P37_GEO3_M_BULK * (np.tanh(xp_f) - np.tanh(xm_f) - 1.0)
    A_op = Dw + np.diag(Mw)
    ev_L, vec_L = sla.eigh(A_op.T @ A_op)
    _, vec_R = sla.eigh(A_op @ A_op.T)
    m2_f = np.maximum(ev_L, 0.0)
    w_sm_f = _geo3_slab_envelope(wf, P37_GEO3_HSLAB)
    P_f = 0.5 * (np.sum(w_sm_f[:, None] * (vec_L ** 2), axis=0) + np.sum(w_sm_f[:, None] * (vec_R ** 2), axis=0))

    lam2 = P37_GEO3_LAM_REF ** 2
    return M2_ph / lam2, P_ph, m2_f / lam2, P_f


def _dirac_rho2_spectral(s_val: float, x0: float) -> float:
    if s_val <= 4.0 * x0:
        return 0.0
    b = math.sqrt(max(1.0 - 4.0 * x0 / s_val, 0.0))
    return float((s_val * s_val) * (b ** 3) * (1.0 + 8.0 * x0 / (3.0 * s_val)) / (640.0 * math.pi * math.pi))


def _proca_rho2_spectral(s_val: float, x0: float) -> float:
    if s_val <= 4.0 * x0:
        return 0.0
    r = x0 / s_val
    b = math.sqrt(max(1.0 - 4.0 * r, 0.0))
    return float((s_val * s_val) * b * (13.0 + 56.0 * r + 48.0 * r * r) / (3840.0 * math.pi * math.pi))


def _proca_rho2_onshell_polsum(s_val: float, m_v: float) -> float:
    if s_val <= 4.0 * m_v * m_v:
        return 0.0
    E = 0.5 * math.sqrt(s_val)
    b = math.sqrt(max(1.0 - 4.0 * m_v * m_v / s_val, 0.0))
    kmag = E * b
    eta = np.diag([-1.0, 1.0, 1.0, 1.0])
    xs, ws = np.polynomial.legendre.leggauss(6)
    phis = np.linspace(0.0, 2.0 * math.pi, 12, endpoint=False)
    tot = 0.0
    for cth, wth in zip(xs, ws):
        sth = math.sqrt(max(1.0 - float(cth) * float(cth), 0.0))
        for phi in phis:
            k1 = np.array([E, kmag * sth * math.cos(phi), kmag * sth * math.sin(phi), kmag * float(cth)])
            k2 = np.array([E, -k1[1], -k1[2], -k1[3]])

            def _pols(kv: np.ndarray) -> List[np.ndarray]:
                u = kv[1:] / max(float(np.linalg.norm(kv[1:])), 1.0e-15)
                ref = np.array([1.0, 0.0, 0.0]) if abs(float(u[0])) < 0.9 else np.array([0.0, 1.0, 0.0])
                t1 = np.cross(u, ref)
                t1 = t1 / float(np.linalg.norm(t1))
                t2 = np.cross(u, t1)
                return [
                    np.array([0.0, t1[0], t1[1], t1[2]]),
                    np.array([0.0, t2[0], t2[1], t2[2]]),
                    np.array([kmag / m_v, (E / m_v) * u[0], (E / m_v) * u[1], (E / m_v) * u[2]]),
                ]

            ps1, ps2 = _pols(k1), _pols(k2)
            k1d, k2d = eta @ k1, eta @ k2
            amp2 = 0.0
            for e1 in ps1:
                e1d = eta @ e1
                F1 = np.outer(k1d, e1d) - np.outer(e1d, k1d)
                for e2 in ps2:
                    e2d = eta @ e2
                    F2 = np.outer(k2d, e2d) - np.outer(e2d, k2d)
                    t_F = -sum(float(eta[a, a]) * (float(F1[1, a]) * float(F2[2, a]) + float(F2[1, a]) * float(F1[2, a])) for a in range(4))
                    t_M = (m_v * m_v) * (float(e1d[1]) * float(e2d[2]) + float(e1d[2]) * float(e2d[1]))
                    amp2 += (t_F + t_M) ** 2
            tot += (float(wth) / 2.0) * (1.0 / float(len(phis))) * amp2
    return float(tot * b / (64.0 * math.pi * math.pi))


def _build_clifford_minkowski() -> Tuple[sp.Matrix, List[sp.Matrix], List[sp.Matrix], sp.Matrix]:
    eta = sp.diag(-1, 1, 1, 1)
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    I2, Z2 = sp.eye(2), sp.zeros(2)

    def _blk(a: sp.Matrix, b: sp.Matrix, c: sp.Matrix, d: sp.Matrix) -> sp.Matrix:
        return sp.Matrix.vstack(sp.Matrix.hstack(a, b), sp.Matrix.hstack(c, d))

    gam = [
        _blk(I2, Z2, Z2, -I2),
        _blk(Z2, s1, -s1, Z2),
        _blk(Z2, s2, -s2, Z2),
        _blk(Z2, s3, -s3, Z2),
    ]
    gam_dn = [eta[a, a] * gam[a] for a in range(4)]
    g5 = sp.I * gam[0] * gam[1] * gam[2] * gam[3]
    return eta, gam, gam_dn, g5


def _build_clifford_euclidean() -> Tuple[List[sp.Matrix], sp.Matrix]:
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    I2, Z2 = sp.eye(2), sp.zeros(2)

    def _blk(a: sp.Matrix, b: sp.Matrix, c: sp.Matrix, d: sp.Matrix) -> sp.Matrix:
        return sp.Matrix.vstack(sp.Matrix.hstack(a, b), sp.Matrix.hstack(c, d))

    gE = [
        _blk(Z2, I2, I2, Z2),
        _blk(Z2, -sp.I * s1, sp.I * s1, Z2),
        _blk(Z2, -sp.I * s2, sp.I * s2, Z2),
        _blk(Z2, -sp.I * s3, sp.I * s3, Z2),
    ]
    g5 = gE[0] * gE[1] * gE[2] * gE[3]
    return gE, g5


def _levi_civita_4(a: int, b: int, c: int, d: int) -> int:
    idx = [a, b, c, d]
    if len(set(idx)) < 4:
        return 0
    inv = 0
    for i in range(4):
        for j in range(i + 1, 4):
            if idx[i] > idx[j]:
                inv += 1
    return 1 if (inv % 2 == 0) else -1


# =============================================================================
# MODULE P37A: Raw Symbolic & Algebraic Core (Single Symmetrized Fermion Action!)
# =============================================================================

def _omega_lc_symbolic(
    e_mat: sp.Matrix, coords: List[sp.Symbol], eta: sp.Matrix, linear_eps: Any = None
) -> List[sp.Matrix]:
    e_inv = e_mat.inv()
    g_m = e_mat.T * eta * e_mat
    g_inv = g_m.inv()
    if linear_eps is None:
        e_inv = sp.simplify(e_inv)
        g_m = sp.simplify(g_m)
        g_inv = sp.simplify(g_inv)

    Gam: List[List[List[Any]]] = [[[sp.S(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for la in range(4):
        for mu in range(4):
            for nu in range(4):
                v = sp.S(0)
                for ro in range(4):
                    v += sp.Rational(1, 2) * g_inv[la, ro] * (
                        sp.diff(g_m[ro, mu], coords[nu])
                        + sp.diff(g_m[ro, nu], coords[mu])
                        - sp.diff(g_m[mu, nu], coords[ro])
                    )
                Gam[la][mu][nu] = sp.series(v, linear_eps, 0, 2).removeO() if linear_eps is not None else sp.simplify(v)

    om_list: List[sp.Matrix] = []
    for mu in range(4):
        M = sp.zeros(4, 4)
        for a in range(4):
            for b in range(4):
                v = sp.S(0)
                for nu in range(4):
                    term = sp.diff(e_inv[nu, b], coords[mu])
                    for la in range(4):
                        term += Gam[nu][mu][la] * e_inv[la, b]
                    v += e_mat[a, nu] * term
                M[a, b] = sp.series(v, linear_eps, 0, 2).removeO().coeff(linear_eps, 1) if linear_eps is not None else sp.simplify(v)
        om_list.append(M)
    return om_list


def _run_p37a_algebraic_so31_dirac_and_tree_ghosts() -> Dict[str, Any]:
    eta, gam, gam_dn, g5 = _build_clifford_minkowski()

    def _S_gen(a: int, b: int) -> sp.Matrix:
        return sp.Rational(1, 4) * (gam_dn[a] * gam_dn[b] - gam_dn[b] * gam_dn[a])

    # 1. Clifford & Lorentz spinor generator algebra
    clifford_ok = all(
        sp.simplify(gam[a] * gam[b] + gam[b] * gam[a] - (-2 * eta[a, b]) * sp.eye(4)) == sp.zeros(4)
        for a in range(4) for b in range(4)
    )
    g5_ok = (
        sp.simplify(g5 * g5 - sp.eye(4)) == sp.zeros(4)
        and sp.simplify(g5 - g5.H) == sp.zeros(4)
        and all(sp.simplify(gam[a] * g5 + g5 * gam[a]) == sp.zeros(4) for a in range(4))
    )
    lorentz_alg_ok = True
    for a in range(4):
        for b in range(a + 1, 4):
            for c in range(4):
                for d in range(c + 1, 4):
                    lhs = _S_gen(a, b) * _S_gen(c, d) - _S_gen(c, d) * _S_gen(a, b)
                    rhs = -(
                        eta[b, c] * _S_gen(a, d)
                        - eta[a, c] * _S_gen(b, d)
                        - eta[b, d] * _S_gen(a, c)
                        + eta[a, d] * _S_gen(b, c)
                    )
                    if sp.simplify(lhs - rhs) != sp.zeros(4):
                        lorentz_alg_ok = False

    # 2. Candidate 3A-1: Composite Levi-Civita omega_LC[e] exact inhomogeneous SO(3,1) law
    t, x, y, z = sp.symbols("t x y z", real=True)
    coords = [t, x, y, z]
    fx = sp.Function("f", real=True)(x)
    gx = sp.Function("g", real=True)(x)
    e0 = sp.diag(fx, gx, 1, 1)
    om0 = _omega_lc_symbolic(e0, coords, eta)

    th = sp.Function("th", real=True)(x)
    ph = sp.Function("ph", real=True)(x)
    Lam_b = sp.Matrix([
        [sp.cosh(th), sp.sinh(th), 0, 0],
        [sp.sinh(th), sp.cosh(th), 0, 0],
        [0, 0, 1, 0],
        [0, 0, 0, 1],
    ])
    Lam_r = sp.Matrix([
        [1, 0, 0, 0],
        [0, sp.cos(ph), -sp.sin(ph), 0],
        [0, sp.sin(ph), sp.cos(ph), 0],
        [0, 0, 0, 1],
    ])
    Lam = sp.simplify(Lam_b * Lam_r)
    Lam_inv = sp.simplify(eta * Lam.T * eta)
    lam_is_so31 = bool(sp.simplify(Lam * Lam_inv - sp.eye(4)) == sp.zeros(4))
    e_tr = sp.simplify(Lam * e0)
    om_tr = _omega_lc_symbolic(e_tr, coords, eta)
    inhom_flags = [
        bool(sp.simplify(om_tr[mu] - (Lam * om0[mu] * Lam_inv - sp.diff(Lam, coords[mu]) * Lam_inv)) == sp.zeros(4))
        for mu in range(4)
    ]
    omega_lc_inhom_exact = bool(lam_is_so31 and all(inhom_flags))

    # Diakonov composite frame axial-dual kinematic identity at J5 = 0
    K_pair_syms = {(b, c): sp.Symbol(f"Kp_{b}{c}", real=True) for b in range(4) for c in range(b + 1, 4)}

    def _K_pair(b: int, c: int) -> Any:
        if b == c:
            return sp.S(0)
        return K_pair_syms[(b, c)] if b < c else -K_pair_syms[(c, b)]

    diakonov_coupled_pairs_count = 0
    diakonov_purely_axial_dual = True
    for a in range(4):
        M_a = sp.zeros(4)
        for b in range(4):
            for c in range(4):
                if b == c:
                    continue
                M_a += -sp.I * sp.Rational(1, 4) * eta[b, b] * eta[c, c] * _K_pair(b, c) * (
                    gam[a] * _S_gen(b, c) + _S_gen(b, c) * gam[a]
                )
        present = [k for k, sym in K_pair_syms.items() if M_a.diff(sym) != sp.zeros(4)]
        diakonov_coupled_pairs_count += len(present)
        M_rec = sp.zeros(4)
        for d in range(4):
            bas = gam[d] * g5
            nrm = sp.trace(bas * bas)
            M_rec += sp.simplify(sp.trace(M_a * bas) / nrm) * bas
        if sp.simplify(M_a - M_rec) != sp.zeros(4):
            diakonov_purely_axial_dual = False

    # 3. Single Consistent Symmetrized Hermitian Dirac Action vs Unsymmetrized Static Adjoint
    #    - First verify BOTH unsymmetrized static adjoint (diagnostic) AND why symmetrized
    #      Hermitian Dirac action (i/2) bar(psi) gamma^mu <->D_mu psi is required for G2 & G4:
    #      in unsymmetrized i gamma^mu Omega_mu, pure-trace V_mu yields anti-Hermitian +(i/2) V_mu gamma^mu!
    #      In symmetrized (i/2){gamma^mu, Omega_mu}, V_mu and q_16 drop out identically while the
    #      two-gauge flat-curvature local spin-rotation ratios (1/1, 3/1, 2/0) remain EXACTLY unchanged!
    N_f = sp.Function("N", real=True)(x)
    a_f = sp.Function("a", real=True)(x)
    e_iso = sp.diag(N_f, a_f, a_f, a_f)
    om_iso = _omega_lc_symbolic(e_iso, coords, eta)
    alpha = [sp.zeros(4), gam[0] * gam[1], gam[0] * gam[2], gam[0] * gam[3]]

    def _build_Om(om_l: List[sp.Matrix], drop_boost: bool = False, drop_all: bool = False) -> List[sp.Matrix]:
        out: List[sp.Matrix] = []
        for mu in range(4):
            M = sp.zeros(4)
            if not drop_all:
                for a in range(4):
                    for b in range(4):
                        if a == b:
                            continue
                        if drop_boost and (a == 0 or b == 0):
                            continue
                        M += -sp.Rational(1, 2) * (om_l[mu][a, b] * eta[b, b]) * _S_gen(a, b)
            out.append(sp.simplify(M))
        return out

    M_x = N_f * (a_f ** 2) * alpha[1]
    herm_results: Dict[str, Dict[str, Any]] = {}
    for key, db, da in [
        ("full_omega_lc_xi1", False, False),
        ("cand_3c1_so3_only", True, False),
        ("cand_3a2_weitzenbock_xi0", False, True),
    ]:
        Om = _build_Om(om_iso, drop_boost=db, drop_all=da)
        C_tot = sp.I * (a_f ** 3) * Om[0] + sum(
            (sp.I * N_f * (a_f ** 2) * alpha[k] * Om[k] for k in (1, 2, 3)), sp.zeros(4)
        )
        C_tot_H = C_tot.H.replace(sp.conjugate, lambda u: u)
        anti_h = sp.simplify(-sp.I * sp.diff(M_x, x) + (C_tot - C_tot_H))
        is_herm = bool(anti_h == sp.zeros(4))
        num_subs = {N_f: 1.0, a_f: 1.0, sp.diff(N_f, x): 0.3, sp.diff(a_f, x): -0.1}
        ah_num = np.array(anti_h.subs(num_subs).tolist(), dtype=np.complex128)
        if key == "full_omega_lc_xi1":
            sym_target = sp.zeros(4)
        elif key == "cand_3c1_so3_only":
            sym_target = -sp.I * (a_f ** 2) * sp.diff(N_f, x) * alpha[1]
        else:
            sym_target = -sp.I * a_f * (2 * N_f * sp.diff(a_f, x) + a_f * sp.diff(N_f, x)) * alpha[1]
        herm_results[key] = {
            "exact_hermitian_zero": is_herm,
            "exact_symbolic_residual_match": bool(sp.simplify(anti_h - sym_target) == sp.zeros(4)),
            "static_nonherm_frob_norm": float(np.linalg.norm(ah_num)),
        }

    # Two boost-equivalent gauges of identical O(eps) flat-curvature metric (g_{02} = +eps B0 x)
    # Tested directly on the SINGLE SYMMETRIZED HERMITIAN DIRAC ACTION (i/2) bar(psi) gamma^a E_a^mu <->D_mu psi!
    eps, B0 = sp.symbols("eps B0", real=True)
    e_g1 = sp.Matrix([[1, 0, -eps * B0 * x, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
    e_g2 = sp.Matrix([[1, 0, 0, 0], [0, 1, 0, 0], [eps * B0 * x, 0, 1, 0], [0, 0, 0, 1]])
    g1_O1 = (e_g1.T * eta * e_g1).applyfunc(lambda ex: sp.series(ex, eps, 0, 2).removeO())
    g2_O1 = (e_g2.T * eta * e_g2).applyfunc(lambda ex: sp.series(ex, eps, 0, 2).removeO())
    full_4x4_first_order_metric_identical = bool(sp.simplify(g1_O1 - g2_O1) == sp.zeros(4))
    Gam_lt1 = [[[
        sp.series(
            sp.Rational(1, 2) * sum(
                eta[a, d] * (sp.diff(g1_O1[d, b], coords[c]) + sp.diff(g1_O1[d, c], coords[b]) - sp.diff(g1_O1[b, c], coords[d]))
                for d in range(4)
            ), eps, 0, 2
        ).removeO().coeff(eps, 1)
        for c in range(4)] for b in range(4)] for a in range(4)]
    lt_linear_riemann_zero = all(
        sp.simplify(sp.diff(Gam_lt1[a][d][b], coords[c]) - sp.diff(Gam_lt1[a][c][b], coords[d])) == 0
        for a in range(4) for b in range(4) for c in range(4) for d in range(4)
    )

    def _canonical_sym_spin_rot_ratio(e_mat: sp.Matrix, drop_boost: bool, drop_all: bool) -> Tuple[bool, float]:
        """
        Evaluates canonical rest-frame spin Hamiltonian directly for the SYMMETRIZED
        HERMITIAN Dirac action (i/2) det(e) bar(psi) [gamma^a E_a^mu D_mu - <-D_mu gamma^a E_a^mu] psi.
        Because (1/2)(C_conn + C_conn^H) is manifestly Hermitian for all link truncations,
        the 1/1 vs 3/1 vs 2/0 frame-dependence kill holds even for the symmetrized action!
        """
        om1 = _omega_lc_symbolic(e_mat, coords, eta, linear_eps=eps)
        Om = _build_Om(om1, drop_boost=drop_boost, drop_all=drop_all)
        e_inv = e_mat.inv()
        det_e = sp.series(e_mat.det(), eps, 0, 2).removeO()
        W_mat = sp.zeros(4)
        for a in range(4):
            W_mat += det_e * gam[0] * gam[a] * e_inv[0, a]
        W1 = W_mat.applyfunc(lambda ex: sp.series(ex, eps, 0, 2).removeO().coeff(eps, 1))
        # Symmetrized Hermitian connection term: -(i/2) [ (Om_0 - Om_0^H) + sum_k {alpha^k, Om_k}_H ]
        # Recall bar(psi) (i/2){gamma^a, Omega_a} psi => H_conn_sym = -(i/2) gam^0 (gam^0 Om_0 + Om_0 gam^0 + sum_k (gam^k Om_k + Om_k gam^k))?
        # Explicitly: in Schrodinger form, C_unsym = -i (Om_0 + sum_k alpha^k Om_k), so the symmetrized Hermitian part is (1/2)(C_unsym + C_unsym^H)!
        C_unsym = -sp.I * (Om[0] + sum((alpha[k] * Om[k] for k in (1, 2, 3)), sp.zeros(4)))
        C_unsym_H = C_unsym.H.replace(sp.conjugate, lambda u: u)
        C_sym = sp.Rational(1, 2) * (C_unsym + C_unsym_H)
        # Note also for W1: canonical redefinition psi = (1 - (1/2) eps W1) chi adds +(i/2) alpha^1 d_x W1 (already Hermitian!)
        H_spin = sp.simplify(sp.I * sp.Rational(1, 2) * alpha[1] * sp.diff(W1, x) + C_sym)
        H_spin_H = H_spin.H.replace(sp.conjugate, lambda u: u)
        is_h = bool(sp.simplify(H_spin - H_spin_H) == sp.zeros(4))
        coeff_sz = sp.simplify(H_spin[0, 0] / (-sp.Rational(1, 4) * B0))
        is_diag_sz = bool(
            sp.simplify(H_spin[0, 0] + H_spin[1, 1]) == 0
            and H_spin[0, 1] == 0
            and H_spin[1, 0] == 0
        )
        return bool(is_h and is_diag_sz), float(coeff_sz)

    spin_rot_results: Dict[str, Dict[str, Any]] = {}
    for key, db, da in [
        ("full_omega_lc_xi1", False, False),
        ("cand_3c1_so3_only", True, False),
        ("cand_3a2_weitzenbock_xi0", False, True),
    ]:
        ok1, r1 = _canonical_sym_spin_rot_ratio(e_g1, db, da)
        ok2, r2 = _canonical_sym_spin_rot_ratio(e_g2, db, da)
        spin_rot_results[key] = {
            "gauge1_herm_diag": ok1,
            "gauge2_herm_diag": ok2,
            "gauge1_ratio_to_local_Schiff": r1,
            "gauge2_ratio_to_local_Schiff": r2,
            "boost_gauge_invariant": bool(abs(r1 - r2) < 1.0e-12),
            "matches_local_Schiff_both_gauges": bool(abs(r1 - 1.0) < 1.0e-12 and abs(r2 - 1.0) < 1.0e-12),
        }

    # 4. Candidate 3B: Exact 24-component Cartan-Palatini + Holst decomposition (pinned eps_{0123}=+1)
    V_s = list(sp.symbols("V0 V1 V2 V3", real=True))
    A_s = list(sp.symbols("A0 A1 A2 A3", real=True))
    gamma_I = sp.Symbol("gamma_I", real=True, nonzero=True)
    M0_sq = sp.Symbol("M0_sq", positive=True)

    pairs_ab = [(a, b) for a in range(4) for b in range(a + 1, 4)]
    idx_map = {(mu, a, b): mu * 6 + pairs_ab.index((a, b)) for mu in range(4) for (a, b) in pairs_ab}

    C_rows: List[List[float]] = []
    for b in range(4):
        row = [0.0] * 24
        for a in range(4):
            if a == b:
                continue
            sgn = 1.0 if a < b else -1.0
            aa, bb = (a, b) if a < b else (b, a)
            row[idx_map[(a, aa, bb)]] += float(eta[a, a]) * sgn
        C_rows.append(row)
    for d in range(4):
        row = [0.0] * 24
        for mu in range(4):
            for (a, b) in pairs_ab:
                lc = _levi_civita_4(d, mu, a, b)
                if lc != 0:
                    row[idx_map[(mu, a, b)]] += 2.0 * float(lc)
        C_rows.append(row)
    C_mat = np.array(C_rows, dtype=np.float64)
    irrep_constraint_rank = int(np.linalg.matrix_rank(C_mat))
    q_null_dim = 24 - irrep_constraint_rank
    _, _, vt_c = sla.svd(C_mat, full_matrices=True)
    Q_basis = vt_c[irrep_constraint_rank:, :]

    VA_rows: List[List[float]] = []
    for d in range(4):
        rv = [0.0] * 24
        ra = [0.0] * 24
        for mu in range(4):
            for (a, b) in pairs_ab:
                rv[idx_map[(mu, a, b)]] = (
                    (float(eta[mu, a]) if b == d else 0.0) - (float(eta[mu, b]) if a == d else 0.0)
                ) / 3.0
                ra[idx_map[(mu, a, b)]] = float(_levi_civita_4(mu, a, b, d)) * float(eta[d, d])
        VA_rows.append(rv)
        VA_rows.append(ra)
    full_24_rank = int(np.linalg.matrix_rank(np.vstack([np.array(VA_rows, dtype=np.float64), Q_basis])))

    def _K_va(mu: int, a: int, b: int) -> Any:
        if a == b:
            return sp.S(0)
        v_part = sp.Rational(1, 3) * (eta[mu, a] * V_s[b] - eta[mu, b] * V_s[a])
        a_part = sp.S(0)
        for d in range(4):
            lc = _levi_civita_4(mu, a, b, d)
            if lc != 0:
                a_part += lc * eta[d, d] * A_s[d]
        return v_part + a_part

    R_cart_va = sp.S(0)
    R_holst_va = sp.S(0)
    for mu in range(4):
        for nu in range(4):
            for a in range(4):
                for b in range(4):
                    if a == b or mu == nu:
                        continue
                    r_mn_ab = sp.S(0)
                    for c in range(4):
                        r_mn_ab += eta[c, c] * (_K_va(mu, a, c) * _K_va(nu, c, b) - _K_va(nu, a, c) * _K_va(mu, c, b))
                    r_mn_ab = eta[a, a] * eta[b, b] * r_mn_ab
                    if mu == a and nu == b:
                        R_cart_va += r_mn_ab
                    lc_h = _levi_civita_4(mu, nu, a, b)
                    if lc_h != 0:
                        R_holst_va += sp.Rational(1, 2) * (-lc_h) * eta[a, a] * eta[b, b] * r_mn_ab

    R_cart_va = sp.expand(R_cart_va)
    R_holst_va = sp.expand(R_holst_va)
    V_sq = sum(eta[d, d] * (V_s[d] ** 2) for d in range(4))
    A_sq = sum(eta[d, d] * (A_s[d] ** 2) for d in range(4))
    VA_dot = sum(eta[d, d] * V_s[d] * A_s[d] for d in range(4))
    r_cart_exact = bool(sp.simplify(R_cart_va - (-sp.Rational(2, 3) * V_sq + 6 * A_sq)) == 0)
    holst_va_signed_coeff = int(sp.simplify(R_holst_va.coeff(V_s[1] * A_s[1])))
    r_holst_signed_exact = bool(sp.simplify(R_holst_va - 4 * VA_dot) == 0 and holst_va_signed_coeff == 4)

    # Explicitly verify BOTH:
    #   (a) Unsymmetrized i gamma^mu Omega_mu(V) == +(i/2) V_mu gamma^mu (anti-Hermitian trace-torsion term!)
    #   (b) Symmetrized Hermitian (i/2){gamma^mu, Omega_mu} == -(3/2) A_d gamma^d gamma_5 (V and q_16 drop out!)
    M_unsym_V = sp.zeros(4)
    M_herm_va = sp.zeros(4)
    for mu in range(4):
        Om_v = sp.zeros(4)
        Om_va = sp.zeros(4)
        for a in range(4):
            for b in range(4):
                if a == b:
                    continue
                K_v_up = eta[a, a] * eta[b, b] * sp.Rational(1, 3) * (eta[mu, a] * V_s[b] - eta[mu, b] * V_s[a])
                K_va_up = eta[a, a] * eta[b, b] * _K_va(mu, a, b)
                Om_v += -sp.Rational(1, 2) * K_v_up * _S_gen(a, b)
                Om_va += -sp.Rational(1, 2) * K_va_up * _S_gen(a, b)
        M_unsym_V += sp.I * gam[mu] * Om_v
        M_herm_va += sp.I * sp.Rational(1, 2) * (gam[mu] * Om_va + Om_va * gam[mu])
    unsym_V_antiherm_exact = bool(
        sp.simplify(M_unsym_V - sum((sp.I * sp.Rational(1, 2) * V_s[mu] * gam[mu] for mu in range(4)), sp.zeros(4))) == sp.zeros(4)
    )
    M_target_signed = sum((-sp.Rational(3, 2) * A_s[d] * gam[d] * g5 for d in range(4)), sp.zeros(4))
    dirac_herm_signed_exact = bool(sp.simplify(M_herm_va - M_target_signed) == sp.zeros(4))
    g_A_signed = float(sp.simplify(sp.trace(M_herm_va.diff(A_s[1]) * (gam[1] * g5)) / sp.trace((gam[1] * g5) ** 2)))
    dirac_v_coupling_zero = all(M_herm_va.diff(V_s[d]) == sp.zeros(4) for d in range(4))

    gam_np = [np.array(m.tolist(), dtype=np.complex128) for m in gam]
    S_np = [[np.array(_S_gen(a, b).tolist(), dtype=np.complex128) for b in range(4)] for a in range(4)]
    eta_diag = np.array([-1.0, 1.0, 1.0, 1.0], dtype=np.float64)
    q_dirac_max_norm = 0.0
    for j_q in range(q_null_dim):
        vec_24 = Q_basis[j_q]
        M_q = np.zeros((4, 4), dtype=np.complex128)
        for mu in range(4):
            Om_q = np.zeros((4, 4), dtype=np.complex128)
            for (a, b) in pairs_ab:
                val_kab = float(vec_24[idx_map[(mu, a, b)]])
                Om_q += -(eta_diag[a] * eta_diag[b] * val_kab) * S_np[a][b]
            M_q += 0.5j * (gam_np[mu] @ Om_q + Om_q @ gam_np[mu])
        q_dirac_max_norm = max(q_dirac_max_norm, float(np.linalg.norm(M_q)))

    J5_s = list(sp.symbols("J5_0 J5_1 J5_2 J5_3", real=True))
    L_cp_h = sp.Rational(1, 2) * M0_sq * (R_cart_va + R_holst_va / gamma_I) + sum(
        -sp.Rational(3, 2) * A_s[d] * J5_s[d] for d in range(4)
    )
    sol_V = sp.solve([sp.diff(L_cp_h, V_s[d]) for d in range(4)], V_s)
    L_after_V = sp.expand(L_cp_h.subs(sol_V))
    L_A_only = sp.simplify(L_after_V.subs({J5_s[d]: 0 for d in range(4)}))
    cp_holst_axial_tachyonic_exact = bool(sp.simplify(L_A_only - 3 * M0_sq * (1 + 1 / (gamma_I ** 2)) * A_sq) == 0)
    sol_A = sp.solve([sp.diff(L_after_V, A_s[d]) for d in range(4)], A_s)
    L_4f = sp.simplify(L_after_V.subs(sol_A))
    J5_sq = sum(eta[d, d] * (J5_s[d] ** 2) for d in range(4))
    ec_holst_4f_exact = bool(
        sp.simplify(L_4f - (-sp.Rational(3, 16) * J5_sq / (M0_sq * (1 + 1 / (gamma_I ** 2))))) == 0
    )

    # 5. Unconstrained Temporal Kinetic Hessians (SO(3,1) YM 18x18 vs Compact SO(3) 9x9) & Fixed-Projector 3C-2
    vdot_18 = [sp.Symbol(f"vd_{i}_{a}{b}", real=True) for i in (1, 2, 3) for (a, b) in pairs_ab]
    L_ym_18 = sp.S(0)
    idx_v = 0
    for i_sp in (1, 2, 3):
        for (a, b) in pairs_ab:
            vd = vdot_18[idx_v]
            idx_v += 1
            L_ym_18 += -sp.Rational(1, 4) * 4 * eta[0, 0] * eta[i_sp, i_sp] * eta[a, a] * eta[b, b] * (vd ** 2)
    H_ym_18 = np.array(
        [[float(sp.diff(L_ym_18, vdot_18[p], vdot_18[q])) for q in range(18)] for p in range(18)],
        dtype=np.float64,
    )
    ev_ym_18 = sla.eigvalsh(H_ym_18)

    spatial_pairs = [(a, b) for (a, b) in pairs_ab if a > 0 and b > 0]
    vdot_9 = [sp.Symbol(f"vs_{i}_{a}{b}", real=True) for i in (1, 2, 3) for (a, b) in spatial_pairs]
    L_so3_9 = sp.S(0)
    idx_s = 0
    for i_sp in (1, 2, 3):
        for (a, b) in spatial_pairs:
            vd = vdot_9[idx_s]
            idx_s += 1
            L_so3_9 += -sp.Rational(1, 4) * 4 * eta[0, 0] * eta[i_sp, i_sp] * eta[a, a] * eta[b, b] * (vd ** 2)
    H_so3_9 = np.array(
        [[float(sp.diff(L_so3_9, vdot_9[p], vdot_9[q])) for q in range(9)] for p in range(9)],
        dtype=np.float64,
    )
    ev_so3_9 = sla.eigvalsh(H_so3_9)

    eta_b, B_c = sp.symbols("eta_b B_c", real=True)
    Lb = sp.Matrix([
        [sp.cosh(eta_b), sp.sinh(eta_b), 0, 0],
        [sp.sinh(eta_b), sp.cosh(eta_b), 0, 0],
        [0, 0, 1, 0],
        [0, 0, 0, 1],
    ])
    F12 = sp.Matrix([[0, 0, 0, 0], [0, 0, B_c, 0], [0, -B_c, 0, 0], [0, 0, 0, 0]])
    F12_b = sp.simplify(Lb * F12 * Lb.T)
    inv_so31_0 = sp.simplify(sum(eta[a, a] * eta[b, b] * (F12[a, b] ** 2) for a in range(4) for b in range(4)))
    inv_so31_b = sp.simplify(sum(eta[a, a] * eta[b, b] * (F12_b[a, b] ** 2) for a in range(4) for b in range(4)))
    inv_so3_0 = sp.simplify(sum(F12[a, b] ** 2 for a in (1, 2, 3) for b in (1, 2, 3)))
    inv_so3_b = sp.simplify(sum(F12_b[a, b] ** 2 for a in (1, 2, 3) for b in (1, 2, 3)))
    so31_boost_inv = bool(sp.simplify(inv_so31_b - inv_so31_0) == 0)
    so3_boost_ratio_sym = sp.simplify(inv_so3_b / inv_so3_0)
    so3_boost_cosh2_exact = bool(sp.simplify(so3_boost_ratio_sym - sp.cosh(eta_b) ** 2) == 0)
    so3_boost_ratio_num = float(so3_boost_ratio_sym.subs(eta_b, P37_3C2_BOOST_RAPIDITY))

    h_gw = sp.Function("h_gw", real=True)(t, z)
    g_gw = sp.Matrix([[-1, 0, 0, 0], [0, 1, eps * h_gw, 0], [0, eps * h_gw, 1, 0], [0, 0, 0, 1]])
    Gam_gw = [[[
        sp.series(
            sp.Rational(1, 2) * sum(
                eta[a, d] * (sp.diff(g_gw[d, b], coords[c]) + sp.diff(g_gw[d, c], coords[b]) - sp.diff(g_gw[b, c], coords[d]))
                for d in range(4)
            ), eps, 0, 2
        ).removeO().coeff(eps, 1)
        for c in range(4)] for b in range(4)] for a in range(4)]
    R_gw = [[[[sp.expand(eta[a, a] * (sp.diff(Gam_gw[a][nu][b], coords[mu]) - sp.diff(Gam_gw[a][mu][b], coords[nu])))
               for nu in range(4)] for mu in range(4)] for b in range(4)] for a in range(4)]
    L_so31_gw = sp.S(0)
    L_so3_gw = sp.S(0)
    for mu in range(4):
        for nu in range(4):
            for a in range(4):
                for b in range(4):
                    tm = -sp.Rational(1, 4) * eta[mu, mu] * eta[nu, nu] * eta[a, a] * eta[b, b] * (R_gw[a][b][mu][nu] ** 2)
                    L_so31_gw += tm
                    if a > 0 and b > 0:
                        L_so3_gw += tm
    om_s, kz_s = sp.symbols("om_s kz_s", real=True)
    subs_pw = {sp.diff(h_gw, t, 2): -(om_s ** 2), sp.diff(h_gw, z, 2): -(kz_s ** 2), sp.diff(h_gw, t, z): om_s * kz_s}
    gw_so31_lorentz_exact = bool(sp.simplify(sp.expand(L_so31_gw.subs(subs_pw)) - (-sp.Rational(1, 2) * ((om_s ** 2 - kz_s ** 2) ** 2))) == 0)
    gw_so3_lv_exact = bool(sp.simplify(sp.expand(L_so3_gw.subs(subs_pw)) - (sp.Rational(1, 2) * (kz_s ** 2) * (om_s ** 2 - kz_s ** 2))) == 0)

    # Static LC-substituted contact shift: with F = M_Pl^2 multiplying L_EH_st, Phi - Psi = c_R rho / F^2 = c_R rho / M_Pl^4!
    Phi_s = sp.Function("Phi_s", real=True)(z)
    Psi_s = sp.Function("Psi_s", real=True)(z)
    g_st = sp.diag(-(1 + 2 * eps * Phi_s), 1 - 2 * eps * Psi_s, 1 - 2 * eps * Psi_s, 1 - 2 * eps * Psi_s)
    ginv_st = g_st.inv()
    sqrtmg_st = sp.series(sp.sqrt(-g_st.det()), eps, 0, 3).removeO()
    Gam_st = [[[
        sp.series(
            sp.Rational(1, 2) * sum(
                ginv_st[a, d] * (sp.diff(g_st[d, b], coords[c]) + sp.diff(g_st[d, c], coords[b]) - sp.diff(g_st[b, c], coords[d]))
                for d in range(4)
            ), eps, 0, 3
        ).removeO()
        for c in range(4)] for b in range(4)] for a in range(4)]
    Ric_st = [[
        sp.series(
            sum(
                sp.diff(Gam_st[c][a][b], coords[c]) - sp.diff(Gam_st[c][a][c], coords[b])
                + sum(Gam_st[c][c][e_i] * Gam_st[e_i][a][b] - Gam_st[c][b][e_i] * Gam_st[e_i][a][c] for e_i in range(4))
                for c in range(4)
            ), eps, 0, 3
        ).removeO()
        for b in range(4)] for a in range(4)]
    Rsc_st = sp.series(sum(ginv_st[a, b] * Ric_st[a][b] for a in range(4) for b in range(4)), eps, 0, 3).removeO()
    L_EH_st = sp.expand(sp.series(sp.Rational(1, 2) * sqrtmg_st * Rsc_st, eps, 0, 3).removeO().coeff(eps, 2))
    R_st1 = [[[[sp.expand(eta[a, a] * (sp.diff(Gam_st[a][nu][b].coeff(eps, 1), coords[mu])
                                       - sp.diff(Gam_st[a][mu][b].coeff(eps, 1), coords[nu])))
                for nu in range(4)] for mu in range(4)] for b in range(4)] for a in range(4)]
    L_so3_st = sp.expand(sum(
        -sp.Rational(1, 4) * eta[mu, mu] * eta[nu, nu] * (R_st1[a][b][mu][nu] ** 2)
        for mu in range(4) for nu in range(4) for a in (1, 2, 3) for b in (1, 2, 3)
    ))
    so3_static_psi_only_exact = bool(sp.simplify(L_so3_st - (-2 * (sp.diff(Psi_s, z, 2) ** 2))) == 0)

    F_eh, cR_s, rho_s, k_s = sp.symbols("F_eh cR_s rho_s k_s", positive=True)
    Phi_k, Psi_k = sp.symbols("Phi_k Psi_k", real=True)
    L_tot_st = F_eh * L_EH_st + cR_s * L_so3_st - rho_s * Phi_s

    def _el_1d(L_expr: Any, f_fn: Any) -> Any:
        return sp.simplify(
            sp.diff(L_expr, f_fn)
            - sp.diff(sp.diff(L_expr, sp.diff(f_fn, z)), z)
            + sp.diff(sp.diff(L_expr, sp.diff(f_fn, z, 2)), z, 2)
        )

    subs_k = {
        sp.diff(Phi_s, z, 2): -(k_s ** 2) * Phi_k,
        sp.diff(Psi_s, z, 2): -(k_s ** 2) * Psi_k,
        sp.diff(Psi_s, z, 4): (k_s ** 4) * Psi_k,
        Phi_s: Phi_k,
        Psi_s: Psi_k,
    }
    sol_ppn = sp.solve([_el_1d(L_tot_st, Phi_s).subs(subs_k), _el_1d(L_tot_st, Psi_s).subs(subs_k)], [Phi_k, Psi_k])
    contact_shift_exact = bool(sp.simplify((sol_ppn[Phi_k] - sol_ppn[Psi_k]) - (cR_s * rho_s / (F_eh ** 2))) == 0)
    gamma_3c2_sym = sp.simplify(sol_ppn[Psi_k] / sol_ppn[Phi_k])
    gamma_3c2_exact = bool(sp.simplify(gamma_3c2_sym - F_eh / (F_eh - 2 * cR_s * (k_s ** 2))) == 0)
    gamma_3c2_at_test_x = float(gamma_3c2_sym.subs({F_eh: 1.0, cR_s: P37_3C2_PPN_TEST_X, k_s: 1.0}))
    gamma_gr_limit = float(gamma_3c2_sym.subs({F_eh: 1.0, cR_s: 0.0, k_s: 1.0}))

    return {
        "clifford_and_lorentz_base": {
            "clifford_exact": clifford_ok,
            "gamma5_exact": g5_ok,
            "lorentz_alg_exact": lorentz_alg_ok,
        },
        "cand_3a1_composite_lc": {
            "omega_lc_inhom_so31_exact": omega_lc_inhom_exact,
            "omega_lc_mu_flags_all_4": bool(all(inhom_flags)),
            "diakonov_coupled_K_pairs_total": int(diakonov_coupled_pairs_count),
            "diakonov_purely_axial_dual_kinematic_J5_zero": diakonov_purely_axial_dual,
        },
        "dirac_symmetrized_action_and_spin_rotation": {
            "unsym_static_adjoint_diagnostic": herm_results,
            "unsym_trace_torsion_antiherm_exact": unsym_V_antiherm_exact,
            "full_4x4_first_order_metric_identical": full_4x4_first_order_metric_identical,
            "linearized_riemann_identically_zero": lt_linear_riemann_zero,
            "symmetrized_two_gauge_local_spin_rotation": spin_rot_results,
        },
        "cand_3b_cartan_palatini_holst": {
            "irrep_constraint_rank": int(irrep_constraint_rank),
            "q_tensor_subspace_dim": int(q_null_dim),
            "full_24_irrep_rank": int(full_24_rank),
            "R_cartan_va_exact": r_cart_exact,
            "R_holst_va_signed_coeff": int(holst_va_signed_coeff),
            "R_holst_va_signed_exact": r_holst_signed_exact,
            "dirac_herm_axial_signed_exact": dirac_herm_signed_exact,
            "dirac_axial_gA_signed": float(g_A_signed),
            "dirac_vector_torsion_decoupled": dirac_v_coupling_zero,
            "dirac_q16_torsion_max_norm": float(q_dirac_max_norm),
            "cp_holst_axial_tachyonic_sign_exact": cp_holst_axial_tachyonic_exact,
            "ec_holst_4fermion_exact": ec_holst_4f_exact,
        },
        "tree_ghost_controls_ym_and_3c2": {
            "so31_ym_18x18_n_pos": int(np.sum(ev_ym_18 > 0.5)),
            "so31_ym_18x18_n_neg": int(np.sum(ev_ym_18 < -0.5)),
            "so31_ym_min_eig": float(np.min(ev_ym_18)),
            "so31_ym_max_eig": float(np.max(ev_ym_18)),
            "so3_compact_9x9_n_pos": int(np.sum(ev_so3_9 > 0.5)),
            "so3_compact_9x9_n_neg": int(np.sum(ev_so3_9 < -0.5)),
            "so31_F2_boost_invariant": so31_boost_inv,
            "so3_F2_boost_cosh2_exact": so3_boost_cosh2_exact,
            "so3_F2_boost_ratio_at_rapidity_1p2": so3_boost_ratio_num,
            "gw_so31_lorentz_exact": gw_so31_lorentz_exact,
            "gw_so3_lorentz_violating_exact": gw_so3_lv_exact,
            "so3_static_psi_only_exact": so3_static_psi_only_exact,
            "so3_static_contact_shift_over_F2_exact": contact_shift_exact,
            "gamma_ppn_3c2_formula_exact": gamma_3c2_exact,
            "gamma_ppn_3c2_at_x0p1": gamma_3c2_at_test_x,
            "gamma_ppn_gr_limit": gamma_gr_limit,
        },
    }


def _check_p37a(a: Dict[str, Any]) -> bool:
    if not isinstance(a, dict) or not _all_finite_leaves(a):
        return False
    cl = a["clifford_and_lorentz_base"]
    c3a1 = a["cand_3a1_composite_lc"]
    dh = a["dirac_symmetrized_action_and_spin_rotation"]
    c3b = a["cand_3b_cartan_palatini_holst"]
    tg = a["tree_ghost_controls_ym_and_3c2"]

    if not (cl["clifford_exact"] is True and cl["gamma5_exact"] is True and cl["lorentz_alg_exact"] is True):
        return False
    if not (
        c3a1["omega_lc_inhom_so31_exact"] is True
        and c3a1["omega_lc_mu_flags_all_4"] is True
        and c3a1["diakonov_coupled_K_pairs_total"] == 12
        and c3a1["diakonov_purely_axial_dual_kinematic_J5_zero"] is True
    ):
        return False

    sh = dh["unsym_static_adjoint_diagnostic"]
    lt = dh["symmetrized_two_gauge_local_spin_rotation"]
    if not (
        dh["unsym_trace_torsion_antiherm_exact"] is True
        and dh["full_4x4_first_order_metric_identical"] is True
        and dh["linearized_riemann_identically_zero"] is True
        and sh["full_omega_lc_xi1"]["exact_hermitian_zero"] is True
        and sh["full_omega_lc_xi1"]["exact_symbolic_residual_match"] is True
        and abs(float(sh["full_omega_lc_xi1"]["static_nonherm_frob_norm"])) < 1.0e-12
        and sh["cand_3c1_so3_only"]["exact_hermitian_zero"] is False
        and sh["cand_3c1_so3_only"]["exact_symbolic_residual_match"] is True
        and abs(float(sh["cand_3c1_so3_only"]["static_nonherm_frob_norm"]) - 0.6) < 1.0e-12
        and sh["cand_3a2_weitzenbock_xi0"]["exact_hermitian_zero"] is False
        and sh["cand_3a2_weitzenbock_xi0"]["exact_symbolic_residual_match"] is True
        and abs(float(sh["cand_3a2_weitzenbock_xi0"]["static_nonherm_frob_norm"]) - 0.2) < 1.0e-12
    ):
        return False
    if not (
        lt["full_omega_lc_xi1"]["gauge1_herm_diag"] is True
        and lt["full_omega_lc_xi1"]["gauge2_herm_diag"] is True
        and abs(float(lt["full_omega_lc_xi1"]["gauge1_ratio_to_local_Schiff"]) - 1.0) < 1.0e-12
        and abs(float(lt["full_omega_lc_xi1"]["gauge2_ratio_to_local_Schiff"]) - 1.0) < 1.0e-12
        and lt["full_omega_lc_xi1"]["matches_local_Schiff_both_gauges"] is True
        and lt["full_omega_lc_xi1"]["boost_gauge_invariant"] is True
        and lt["cand_3c1_so3_only"]["gauge1_herm_diag"] is True
        and lt["cand_3c1_so3_only"]["gauge2_herm_diag"] is True
        and abs(float(lt["cand_3c1_so3_only"]["gauge1_ratio_to_local_Schiff"]) - 3.0) < 1.0e-12
        and abs(float(lt["cand_3c1_so3_only"]["gauge2_ratio_to_local_Schiff"]) - 1.0) < 1.0e-12
        and lt["cand_3c1_so3_only"]["boost_gauge_invariant"] is False
        and lt["cand_3c1_so3_only"]["matches_local_Schiff_both_gauges"] is False
        and lt["cand_3a2_weitzenbock_xi0"]["gauge1_herm_diag"] is True
        and lt["cand_3a2_weitzenbock_xi0"]["gauge2_herm_diag"] is True
        and abs(float(lt["cand_3a2_weitzenbock_xi0"]["gauge1_ratio_to_local_Schiff"]) - 2.0) < 1.0e-12
        and abs(float(lt["cand_3a2_weitzenbock_xi0"]["gauge2_ratio_to_local_Schiff"]) - 0.0) < 1.0e-12
        and lt["cand_3a2_weitzenbock_xi0"]["boost_gauge_invariant"] is False
        and lt["cand_3a2_weitzenbock_xi0"]["matches_local_Schiff_both_gauges"] is False
    ):
        return False

    if not (
        c3b["irrep_constraint_rank"] == 8
        and c3b["q_tensor_subspace_dim"] == 16
        and c3b["full_24_irrep_rank"] == 24
        and c3b["R_cartan_va_exact"] is True
        and c3b["R_holst_va_signed_coeff"] == 4
        and c3b["R_holst_va_signed_exact"] is True
        and c3b["dirac_herm_axial_signed_exact"] is True
        and abs(float(c3b["dirac_axial_gA_signed"]) - P37_AXIAL_GA_SIGNED) < 1.0e-12
        and c3b["dirac_vector_torsion_decoupled"] is True
        and 0.0 <= float(c3b["dirac_q16_torsion_max_norm"]) < 1.0e-12
        and c3b["cp_holst_axial_tachyonic_sign_exact"] is True
        and c3b["ec_holst_4fermion_exact"] is True
    ):
        return False

    expected_cosh2 = math.cosh(P37_3C2_BOOST_RAPIDITY) ** 2
    expected_gamma_3c2 = 1.0 / (1.0 - 2.0 * P37_3C2_PPN_TEST_X)
    if not (
        tg["so31_ym_18x18_n_pos"] == 9
        and tg["so31_ym_18x18_n_neg"] == 9
        and abs(float(tg["so31_ym_min_eig"]) - (-2.0)) < 1.0e-12
        and abs(float(tg["so31_ym_max_eig"]) - 2.0) < 1.0e-12
        and tg["so3_compact_9x9_n_pos"] == 9
        and tg["so3_compact_9x9_n_neg"] == 0
        and tg["so31_F2_boost_invariant"] is True
        and tg["so3_F2_boost_cosh2_exact"] is True
        and abs(float(tg["so3_F2_boost_ratio_at_rapidity_1p2"]) - expected_cosh2) < 1.0e-12
        and tg["gw_so31_lorentz_exact"] is True
        and tg["gw_so3_lorentz_violating_exact"] is True
        and tg["so3_static_psi_only_exact"] is True
        and tg["so3_static_contact_shift_over_F2_exact"] is True
        and tg["gamma_ppn_3c2_formula_exact"] is True
        and abs(float(tg["gamma_ppn_3c2_at_x0p1"]) - expected_gamma_3c2) < 1.0e-12
        and abs(float(tg["gamma_ppn_gr_limit"]) - 1.0) < 1.0e-12
    ):
        return False

    return True


# =============================================================================
# MODULE P37B: 1-Loop Quantum Audit (Duhamel Axial + Single-Regulator Full-Tower TT)
# =============================================================================

def _extract_heat_kernel_a2_from_raw_spectra() -> Dict[str, Any]:
    M_geom = np.array([
        [0.0, 144.0, 24.0],
        [16.0 / 3.0, 16.0, 8.0],
        [4.0 / 3.0, 4.0, 0.0],
    ], dtype=np.float64)

    n_s4 = np.arange(0, 600, dtype=np.float64)
    lam_d_s4 = (n_s4 + 2.0) ** 2
    deg_d_s4 = (4.0 / 3.0) * (n_s4 + 1.0) * (n_s4 + 2.0) * (n_s4 + 3.0)

    k_s2 = np.arange(1, 1200, dtype=np.float64)
    lam_d_s2 = k_s2 * k_s2
    deg_d_s2 = 4.0 * k_s2

    l_s4 = np.arange(0, 600, dtype=np.float64)
    lam_s_s4 = l_s4 * (l_s4 + 3.0) + 2.0
    deg_s_s4 = (1.0 / 6.0) * (l_s4 + 1.0) * (l_s4 + 2.0) * (2.0 * l_s4 + 3.0)

    l_s2 = np.arange(0, 1200, dtype=np.float64)
    lam_s_s2 = l_s2 * (l_s2 + 1.0)
    deg_s_s2 = 2.0 * l_s2 + 1.0

    vol_s4 = 8.0 * (math.pi ** 2) / 3.0
    vol_s2s2 = 16.0 * (math.pi ** 2)

    def _run_on_grid(t_grid: np.ndarray) -> Tuple[np.ndarray, np.ndarray, Tuple[float, float], Tuple[float, float], float]:
        V = np.vander(t_grid, N=6, increasing=True)
        max_fit_res = 0.0

        def _lstsq_a012(vals: np.ndarray) -> Tuple[float, float, float]:
            nonlocal max_fit_res
            coeffs, _, _, _ = sla.lstsq(V, vals)
            max_fit_res = max(max_fit_res, float(np.max(np.abs(V @ coeffs - vals))))
            return float(coeffs[0]), float(coeffs[1]), float(coeffs[2])

        h_d_s4 = np.array([((4.0 * math.pi * tv) ** 2 / vol_s4) * float(np.sum(deg_d_s4 * np.exp(-tv * lam_d_s4))) for tv in t_grid])
        K_d_s2 = np.array([float(np.sum(deg_d_s2 * np.exp(-tv * lam_d_s2))) for tv in t_grid])
        h_d_s2s2 = ((4.0 * math.pi * t_grid) ** 2 / vol_s2s2) * (K_d_s2 ** 2)
        h_d_s2r2 = ((4.0 * math.pi * t_grid) ** 2 / (4.0 * math.pi)) * (K_d_s2 * (2.0 / (4.0 * math.pi * t_grid)))
        d_s4 = _lstsq_a012(h_d_s4)
        c_d = sla.solve(M_geom, np.array([d_s4[2], _lstsq_a012(h_d_s2s2)[2], _lstsq_a012(h_d_s2r2)[2]], dtype=np.float64))

        h_s_s4 = np.array([((4.0 * math.pi * tv) ** 2 / vol_s4) * float(np.sum(deg_s_s4 * np.exp(-tv * lam_s_s4))) for tv in t_grid])
        K_s_s2 = np.array([float(np.sum(deg_s_s2 * np.exp(-tv * lam_s_s2))) for tv in t_grid])
        h_s_s2s2 = ((4.0 * math.pi * t_grid) ** 2 / vol_s2s2) * np.exp(-(2.0 / 3.0) * t_grid) * (K_s_s2 ** 2)
        h_s_s2r2 = ((4.0 * math.pi * t_grid) ** 2 / (4.0 * math.pi)) * np.exp(-(1.0 / 3.0) * t_grid) * (K_s_s2 / (4.0 * math.pi * t_grid))
        s_s4 = _lstsq_a012(h_s_s4)
        c_s = sla.solve(M_geom, np.array([s_s4[2], _lstsq_a012(h_s_s2s2)[2], _lstsq_a012(h_s_s2r2)[2]], dtype=np.float64))
        return c_d, c_s, (d_s4[0], d_s4[1] / 12.0), (s_s4[0], s_s4[1]), max_fit_res

    c_dirac, c_scalar, d_s4_01, s_s4_01, fit_res_1 = _run_on_grid(np.linspace(0.002, 0.010, 9, dtype=np.float64))
    c_dirac_2, c_scalar_2, _, _, fit_res_2 = _run_on_grid(np.linspace(0.003, 0.015, 9, dtype=np.float64))
    grid_conv_max_diff = float(max(np.max(np.abs(c_dirac - c_dirac_2)), np.max(np.abs(c_scalar - c_scalar_2))))

    z_e, eps_e = sp.symbols("z_e eps_e", real=True)
    h_e = sp.Function("h_e", real=True)(z_e)
    coords_e = [sp.Symbol("t_e", real=True), sp.Symbol("x_e", real=True), sp.Symbol("y_e", real=True), z_e]
    g_e = sp.Matrix([[1, 0, 0, 0], [0, 1, eps_e * h_e, 0], [0, eps_e * h_e, 1, 0], [0, 0, 0, 1]])
    ginv_e = g_e.inv()
    sqrtg_e = sp.series(sp.sqrt(g_e.det()), eps_e, 0, 3).removeO()
    Gam_e = [[[
        sp.series(
            sp.Rational(1, 2) * sum(
                ginv_e[a, d] * (sp.diff(g_e[d, b], coords_e[c]) + sp.diff(g_e[d, c], coords_e[b]) - sp.diff(g_e[b, c], coords_e[d]))
                for d in range(4)
            ), eps_e, 0, 3
        ).removeO()
        for c in range(4)] for b in range(4)] for a in range(4)]
    Riem_e = [[[[
        sp.series(
            sp.diff(Gam_e[a][b][d], coords_e[c]) - sp.diff(Gam_e[a][b][c], coords_e[d])
            + sum(Gam_e[a][c][e_i] * Gam_e[e_i][b][d] - Gam_e[a][d][e_i] * Gam_e[e_i][b][c] for e_i in range(4)),
            eps_e, 0, 3
        ).removeO()
        for d in range(4)] for c in range(4)] for b in range(4)] for a in range(4)]
    Ric_e = [[sp.series(sum(Riem_e[c][a][c][b] for c in range(4)), eps_e, 0, 3).removeO() for b in range(4)] for a in range(4)]
    Rsc_e = sp.series(sum(ginv_e[a, b] * Ric_e[a][b] for a in range(4) for b in range(4)), eps_e, 0, 3).removeO()
    Riem2_e = sp.series(sum(Riem_e[a][b][c][d] ** 2 for a in range(4) for b in range(4) for c in range(4) for d in range(4)), eps_e, 0, 3).removeO()
    Ric2_e = sp.series(sum(Ric_e[a][b] ** 2 for a in range(4) for b in range(4)), eps_e, 0, 3).removeO()
    C2_e = sp.expand(Riem2_e - 2 * Ric2_e + sp.Rational(1, 3) * (Rsc_e ** 2))
    S_eh_e = sp.expand(sp.series(-sp.Rational(1, 2) * sqrtg_e * Rsc_e, eps_e, 0, 3).removeO().coeff(eps_e, 2))
    S_eh_ibp = sp.expand(S_eh_e.subs(h_e * sp.diff(h_e, z_e, 2), -(sp.diff(h_e, z_e) ** 2)))
    tt_eh_exact = bool(sp.simplify(S_eh_ibp - sp.Rational(1, 4) * (sp.diff(h_e, z_e) ** 2)) == 0)
    tt_c2_exact = bool(sp.simplify(C2_e.coeff(eps_e, 2) - (sp.diff(h_e, z_e, 2) ** 2)) == 0)

    return {
        "dirac_S4_a0": float(d_s4_01[0]),
        "dirac_S4_a1_over_R": float(d_s4_01[1]),
        "dirac_c_C": float(c_dirac[0]),
        "dirac_c_R": float(c_dirac[1]),
        "dirac_c_E": float(c_dirac[2]),
        "conformal_scalar_S4_a0": float(s_s4_01[0]),
        "conformal_scalar_S4_a1": float(s_s4_01[1]),
        "conformal_scalar_c_C": float(c_scalar[0]),
        "conformal_scalar_c_R": float(c_scalar[1]),
        "conformal_scalar_c_E": float(c_scalar[2]),
        "dirac_vs_scalar_cC_ratio": float(c_dirac[0] / c_scalar[0]),
        "overdetermined_fit_max_resid": float(max(fit_res_1, fit_res_2)),
        "two_grid_max_diff": float(grid_conv_max_diff),
        "tt_eucl_eh_quarter_exact": tt_eh_exact,
        "tt_eucl_c2_unit_exact": tt_c2_exact,
    }


def _bv_proper_time_evaluators(
    x_ph: np.ndarray, P_ph: np.ndarray, x_f: np.ndarray, P_f: np.ndarray
) -> Tuple[Any, Any, Any, Any]:
    """
    Vectorized single-regulator Barvinsky-Vilkovisky proper-time TT graviton
    evaluators (s >= 1/Lam_g^2 = 1.0) for Dirac, Proca, massless Maxwell, and
    the full Probe 26 Geo-3 slab + N_chi grain Hybrid 1C sum!
    """
    gl_x, gl_w = np.polynomial.legendre.leggauss(32)
    gl_x = 0.5 * (gl_x + 1.0)
    gl_w = 0.5 * gl_w
    gl_u = gl_x * (1.0 - gl_x)

    def _bv_dirac_vec(z_v: float, x0_arr: np.ndarray) -> np.ndarray:
        a = x0_arr[:, None] + z_v * gl_u[None, :]
        integ = 2.0 * (spsp.expn(3, a) - spsp.expn(3, x0_arr)[:, None]) + 0.5 * z_v * spsp.expn(2, a)
        return (integ @ gl_w) / (32.0 * math.pi * math.pi)

    def _bv_proca_vec(z_v: float, x0_arr: np.ndarray) -> np.ndarray:
        a = x0_arr[:, None] + z_v * gl_u[None, :]
        integ = (
            1.5 * (spsp.expn(3, a) - spsp.expn(3, x0_arr)[:, None])
            + z_v * spsp.expn(2, a)
            + 0.25 * (z_v * z_v) * spsp.expn(1, a)
            - 0.5 * z_v * spsp.expn(2, x0_arr)[:, None]
        )
        return -(integ @ gl_w) / (32.0 * math.pi * math.pi)

    def _bv_maxwell_m0(z_v: float) -> Tuple[float, float]:
        if z_v < 0.0:
            raise ValueError(f"_bv_maxwell_m0 requires spacelike z >= 0, got {z_v!r}")
        if z_v == 0.0:
            return 0.0, 0.0
        val, err = spi.quad(
            lambda xu: (float(spsp.expn(3, max(xu * (1.0 - xu) * z_v, 1.0e-300))) - 0.5)
            + z_v * float(spsp.expn(2, max(xu * (1.0 - xu) * z_v, 1.0e-300)))
            + 0.25 * z_v * z_v * float(spsp.expn(1, max(xu * (1.0 - xu) * z_v, 1.0e-300)))
            - 0.5 * z_v,
            0.0, 1.0, points=[0.5], epsabs=1.0e-13, epsrel=1.0e-12, limit=200,
        )
        return float(-val / (32.0 * math.pi * math.pi)), float(err / (32.0 * math.pi * math.pi))

    def _bv_h1c_total(z_v: float, n_chi: int, v_star: float, r0: float = 0.0) -> Tuple[float, float]:
        g_grain = float(n_chi) * float(_bv_dirac_vec(z_v, np.array([v_star * v_star]))[0])
        g_ph0_v, g_ph0_e = _bv_maxwell_m0(z_v)
        g_ph0 = float(P_ph[0]) * g_ph0_v
        g_ph_kk = float(np.sum(P_ph[1:] * _bv_proca_vec(z_v, x_ph[1:])))
        g_f_slab = float(np.sum(P_f * _bv_dirac_vec(z_v, x_f)))
        g_bare = r0 * (0.25 * P37_MPL2_IND_OVER_LAM2) * z_v
        return float(g_grain + g_ph0 + g_ph_kk + g_f_slab + g_bare), float(abs(P_ph[0]) * g_ph0_e)

    return _bv_dirac_vec, _bv_proca_vec, _bv_maxwell_m0, _bv_h1c_total


def _run_p37b_1loop_axial_and_graviton_ghost_audit() -> Dict[str, Any]:
    gE, g5E = _build_clifford_euclidean()
    I4 = sp.eye(4)
    k0, k1, k2, k3, p_s, m_s, a3_s, lam_ev = sp.symbols("k0 k1 k2 k3 p_s m_s a3_s lam_ev", real=True)
    l0, l1, l2, l3, x_s = sp.symbols("l0 l1 l2 l3 x_s", real=True)
    s_s = sp.Symbol("s_s", positive=True)

    # 1. Exact D_E^dag D_E full characteristic polynomial + direct Duhamel finite-p variation
    Ksl = k0 * gE[0] + k1 * gE[1] + k2 * gE[2] + k3 * gE[3]
    D_E_const = sp.I * Ksl - sp.I * a3_s * gE[3] * g5E + m_s * I4
    H_E_const = sp.simplify(D_E_const.H * D_E_const)
    det_match_exact = bool(sp.simplify(D_E_const.det() ** 2 - H_E_const.det()) == 0)
    r_k = sp.sqrt(k3 ** 2 + m_s ** 2)
    lp = k0 ** 2 + k1 ** 2 + k2 ** 2 + (r_k + a3_s) ** 2
    lm = k0 ** 2 + k1 ** 2 + k2 ** 2 + (r_k - a3_s) ** 2
    char_poly_exact = bool(
        sp.expand((lam_ev * I4 - H_E_const).det() - ((lam_ev - lp) ** 2) * ((lam_ev - lm) ** 2)) == 0
    )
    f_tr = 2 * sp.exp(-s_s * lp) + 2 * sp.exp(-s_s * lm)
    f2_0 = sp.simplify(sp.diff(f_tr, a3_s, 2).subs(a3_s, 0) * sp.exp(s_s * (k0 ** 2 + k1 ** 2 + k2 ** 2 + k3 ** 2 + m_s ** 2)))
    gauss_avg_f2 = sp.simplify(sp.Rational(1, 2) * f2_0.subs(k3 ** 2, 1 / (2 * s_s)) / ((4 * sp.pi * s_s) ** 2 * s_s))
    quad_div_cancels_exact = bool(sp.simplify(gauss_avg_f2 - (m_s ** 2) / (2 * (sp.pi ** 2) * s_s)) == 0)

    def _gauss_mom(n: int) -> Any:
        if n < 0 or n > 4:
            raise ValueError(f"Unsupported Gaussian moment order n={n}")
        if n % 2 == 1:
            return sp.S(0)
        if n == 0:
            return sp.S(1)
        if n == 2:
            return 1 / (2 * s_s)
        return 3 / (4 * (s_s ** 2))

    KPsl = k0 * gE[0] + k1 * gE[1] + k2 * gE[2] + (k3 + p_s) * gE[3]

    def _duhamel_integrand(V_up: sp.Matrix, V_dn: sp.Matrix) -> Any:
        tr_v = sp.expand(sp.trace(V_up * V_dn))
        poly = sp.Poly(sp.expand(tr_v.subs({k0: l0, k1: l1, k2: l2, k3: l3 - x_s * p_s})), l0, l1, l2, l3)
        avg_v = sum(c_v * _gauss_mom(e0) * _gauss_mom(e1) * _gauss_mom(e2) * _gauss_mom(e3) for (e0, e1, e2, e3), c_v in poly.terms())
        return sp.simplify(
            -4 / (16 * (sp.pi ** 2) * (s_s ** 2))
            + (s_s / 2) * avg_v / (16 * (sp.pi ** 2) * (s_s ** 2)) * sp.exp(-s_s * x_s * (1 - x_s) * (p_s ** 2))
        )

    duh_VL = _duhamel_integrand(-KPsl * gE[3] - gE[3] * Ksl, -Ksl * gE[3] - gE[3] * KPsl)
    duh_VT = _duhamel_integrand(-KPsl * gE[1] - gE[1] * Ksl, -Ksl * gE[1] - gE[1] * KPsl)
    antideriv_VL = (-(1 - 2 * x_s) * sp.exp(-s_s * x_s * (1 - x_s) * (p_s ** 2)) - 2 * x_s) / (8 * (sp.pi ** 2) * (s_s ** 2))
    duhamel_VL_zero_pointwise_s = bool(
        sp.simplify(sp.diff(antideriv_VL, x_s) - duh_VL) == 0
        and sp.simplify(antideriv_VL.subs(x_s, 1) - antideriv_VL.subs(x_s, 0)) == 0
    )
    duhamel_VT_exact = bool(
        sp.simplify((duh_VT - duh_VL) - (x_s * (1 - x_s) * (p_s ** 2)) / (2 * (sp.pi ** 2) * s_s) * sp.exp(-s_s * x_s * (1 - x_s) * (p_s ** 2))) == 0
    )
    duh_AL = _duhamel_integrand(-KPsl * gE[3] * g5E + gE[3] * g5E * Ksl - 2 * sp.I * m_s * gE[3] * g5E,
                                -Ksl * gE[3] * g5E + gE[3] * g5E * KPsl - 2 * sp.I * m_s * gE[3] * g5E)
    duh_AT = _duhamel_integrand(-KPsl * gE[1] * g5E + gE[1] * g5E * Ksl - 2 * sp.I * m_s * gE[1] * g5E,
                                -Ksl * gE[1] * g5E + gE[1] * g5E * KPsl - 2 * sp.I * m_s * gE[1] * g5E)
    duhamel_AL_exact = bool(
        sp.simplify((duh_AL - duh_VL) - (m_s ** 2) / (2 * (sp.pi ** 2) * s_s) * sp.exp(-s_s * x_s * (1 - x_s) * (p_s ** 2))) == 0
    )
    duhamel_AT_exact = bool(
        sp.simplify((duh_AT - duh_VL) - (m_s ** 2 + x_s * (1 - x_s) * (p_s ** 2)) / (2 * (sp.pi ** 2) * s_s) * sp.exp(-s_s * x_s * (1 - x_s) * (p_s ** 2))) == 0
    )

    # Verify exact Barvinsky-Vilkovisky spectral densities match Han-Willenbrock for Dirac & Proca!
    b_sym, u_sym, q2_sym = sp.symbols("b_sym u_sym q2_sym", positive=True)
    a_u = q2_sym * (u_sym ** 2 - b_sym ** 2 / 4)
    r_b = (1 - b_sym ** 2) / 4
    bv_dirac_hw_exact = bool(
        sp.simplify(
            sp.integrate((-a_u) * (a_u + q2_sym / 2), (u_sym, -b_sym / 2, b_sym / 2)) / (32 * sp.pi ** 2)
            - (q2_sym ** 2) * (b_sym ** 3) * (1 + sp.Rational(8, 3) * r_b) / (640 * sp.pi ** 2)
        ) == 0
    )
    bv_proca_hw_exact = bool(
        sp.simplify(
            sp.integrate(sp.Rational(3, 4) * a_u ** 2 + q2_sym * a_u + sp.Rational(1, 4) * q2_sym ** 2, (u_sym, -b_sym / 2, b_sym / 2)) / (32 * sp.pi ** 2)
            - (q2_sym ** 2) * b_sym * (13 + 56 * r_b + 48 * r_b ** 2) / (3840 * sp.pi ** 2)
        ) == 0
    )

    # 2. Solve Probe 26's EXACT 320-mode Geo-3 photon & 121-mode fermion KK towers!
    x_ph, P_ph, x_f, P_f = _solve_p26_geo3_towers()
    c_ph_mirror = float(-4.0 * P_ph[0] * float(spsp.expn(2, float(x_ph[0]))) - 3.0 * float(np.sum(P_ph[1:] * spsp.expn(2, x_ph[1:]))))
    c_f1_mirror = float(+2.0 * float(np.sum(P_f * spsp.expn(2, x_f))))
    p26_slab_mirror_max_rel_err = float(max(
        abs(c_ph_mirror - P37_C_PH_SLAB_P26) / abs(P37_C_PH_SLAB_P26),
        abs(c_f1_mirror - P37_C_F1_SLAB_P26) / abs(P37_C_F1_SLAB_P26),
    ))
    # Active sub-cutoff diagonal modes (4 * x < 1): ph[0] massless Maxwell + ph[1..4] Proca + f[0] light Dirac!
    ph_sub_modes = [(float(x_ph[i]), float(P_ph[i])) for i in range(1, len(x_ph)) if 4.0 * float(x_ph[i]) < 1.0]
    f_sub_modes = [(float(x_f[i]), float(P_f[i])) for i in range(len(x_f)) if 4.0 * float(x_f[i]) < 1.0]

    max_quad_err = 0.0

    def _q_wrap(val_err: Tuple[float, float]) -> float:
        nonlocal max_quad_err
        val, err = float(val_err[0]), float(val_err[1])
        max_quad_err = max(max_quad_err, abs(err))
        return val

    # 3. Full-EFT Axial Torsion Audit (Massless Control + N9 + N12 + Universal Brane-Fermion f[0] Coupling Check!)
    def _pi_AT_eval(z_v: float, weight: float, x0: float) -> float:
        val = _q_wrap(spi.quad(
            lambda xu: (x0 + xu * (1.0 - xu) * z_v) * float(spsp.expn(1, x0 + xu * (1.0 - xu) * z_v)),
            0.0, 1.0, points=[0.5], epsabs=1.0e-13, epsrel=1.0e-12, limit=200,
        ))
        return float((weight * (P37_AXIAL_GA ** 2) / (2.0 * math.pi * math.pi)) * val)

    def _pi_AL_eval(z_v: float, weight: float, x0: float) -> float:
        val = _q_wrap(spi.quad(
            lambda xu: x0 * float(spsp.expn(1, x0 + xu * (1.0 - xu) * z_v)),
            0.0, 1.0, points=[0.5], epsabs=1.0e-13, epsrel=1.0e-12, limit=200,
        ))
        return float((weight * (P37_AXIAL_GA ** 2) / (2.0 * math.pi * math.pi)) * val)

    def _pi_AT_massless(z_v: float, n_chi: int = 12) -> float:
        if not _is_real_num(z_v) or float(z_v) < 0.0:
            raise ValueError(f"_pi_AT_massless requires spacelike z >= 0 (timelike z < 0 lies on cut), got {z_v!r}")
        if z_v == 0.0:
            return 0.0
        val = _q_wrap(spi.quad(
            lambda xu: xu * (1.0 - xu) * z_v * float(spsp.expn(1, max(xu * (1.0 - xu) * z_v, 1.0e-300))),
            0.0, 1.0, points=[0.5], epsabs=1.0e-13, epsrel=1.0e-12, limit=200,
        ))
        return float((float(n_chi) * (P37_AXIAL_GA ** 2) / (2.0 * math.pi * math.pi)) * val)

    B_cp_inf = 6.0 * P37_MPL2_IND_OVER_LAM2
    B_cp_lqg = B_cp_inf * (1.0 + 1.0 / (P37_LQG_GAMMA_I ** 2))
    m0_piT_z1 = _pi_AT_massless(1.0, 12)
    m0_tachyon_z_inf = float(spo.brentq(lambda z_v: _pi_AT_massless(z_v, 12) - B_cp_inf, 1.0e-5, 1.0, xtol=1.0e-12))
    m0_K_T_z1_lqg = m0_piT_z1 - B_cp_lqg

    # Light brane fermion f[0] minimal universal axial contribution (x_f[0], P_f[0]):
    x_f0, P_f0 = float(x_f[0]), float(P_f[0])
    pi_AL_f0_at_z1 = _pi_AL_eval(1.0, P_f0, x_f0)
    pi_AT_f0_at_z1 = _pi_AT_eval(1.0, P_f0, x_f0)
    # Unitary transverse decay width of axial torsion into light brane fermion pairs at q = 0.20 Lam_g (> 2 m_f0 = 0.0092):
    q_f0_test = 0.20
    im_Pi_AT_f0_q0p20 = float(-P_f0 * (P37_AXIAL_GA ** 2) * (q_f0_test ** 2) / (12.0 * math.pi) * math.sqrt(1.0 - 4.0 * x_f0 / (q_f0_test ** 2)))

    # 4. Raw Curved-Space Spectral Heat Kernel a_2 (two-grid overdetermined numerical fit)
    hk_a2 = _extract_heat_kernel_a2_from_raw_spectra()

    # 5. Single-Regulator Full-Tower BV Proper-Time AND Full-Tower Weighted Sharp-Cutoff KL Graviton Audit!
    _bv_dirac_vec, _, _, _bv_h1c_total = _bv_proper_time_evaluators(x_ph, P_ph, x_f, P_f)
    proca_chk_1 = abs(_proca_rho2_spectral(1.0, 0.05) - _proca_rho2_onshell_polsum(1.0, math.sqrt(0.05))) / _proca_rho2_spectral(1.0, 0.05)
    proca_chk_2 = abs(_proca_rho2_spectral(1.0, 0.20) - _proca_rho2_onshell_polsum(1.0, math.sqrt(0.20))) / _proca_rho2_spectral(1.0, 0.20)
    proca_polsum_max_rel_err = float(max(proca_chk_1, proca_chk_2))

    eh_q_grain = 0.25 * P37_MPL2_GRAIN_OVER_LAM2
    eh_q_h1c = 0.25 * P37_MPL2_IND_OVER_LAM2
    k_ph0 = float(P_ph[0]) / (320.0 * math.pi * math.pi)

    I_spec_ph_kk_all = 0.0
    for x0_c, w_c in ph_sub_modes:
        I_spec_ph_kk_all += w_c * _q_wrap(spi.quad(
            lambda sv, x0_=x0_c: _proca_rho2_spectral(sv, x0_) / (sv * sv),
            4.0 * x0_c, 1.0, epsabs=1.0e-13, epsrel=1.0e-12, limit=200,
        ))
    I_spec_f_slab_all = 0.0
    for x0_c, w_c in f_sub_modes:
        I_spec_f_slab_all += w_c * _q_wrap(spi.quad(
            lambda sv, x0_=x0_c: _dirac_rho2_spectral(sv, x0_) / (sv * sv),
            4.0 * x0_c, 1.0, epsabs=1.0e-13, epsrel=1.0e-12, limit=200,
        ))

    axial_branches: Dict[str, Dict[str, Any]] = {}
    graviton_branches: Dict[str, Dict[str, Any]] = {}

    for n_chi in P37_NCHI_BRANCHES:
        v_star = _solve_njl_vstar(n_chi)
        x0 = v_star * v_star

        # --- Axial sector ---
        pi0 = _pi_AT_eval(0.0, float(n_chi), x0)
        pi0_an = (float(n_chi) * (P37_AXIAL_GA ** 2) * x0 / (2.0 * math.pi * math.pi)) * float(spsp.expn(1, x0))
        pi_AL_z1 = _pi_AL_eval(1.0, float(n_chi), x0)
        pi_AT_z1 = _pi_AT_eval(1.0, float(n_chi), x0)
        dp2 = 1.0e-4 * x0
        Z_A_fd = (_pi_AT_eval(dp2, float(n_chi), x0) - _pi_AT_eval(-dp2, float(n_chi), x0)) / (2.0 * dp2)
        Z_A_an = (float(n_chi) * (P37_AXIAL_GA ** 2) / (12.0 * math.pi * math.pi)) * (float(spsp.expn(1, x0)) - math.exp(-x0))
        dPiL_fd = (_pi_AL_eval(dp2, float(n_chi), x0) - _pi_AL_eval(-dp2, float(n_chi), x0)) / (2.0 * dp2)
        z_thr = -3.99 * x0
        pi_AT_thr = _pi_AT_eval(z_thr, float(n_chi), x0)
        pi_AL_thr = _pi_AL_eval(z_thr, float(n_chi), x0)
        curv_mass_est = math.sqrt(pi0 / Z_A_fd)

        r0_max_p0 = pi0 / B_cp_inf
        r0_max_eft = pi_AL_z1 / B_cp_inf
        f_bare_max_eft = r0_max_eft / (1.0 + r0_max_eft)
        r0_max_lqg_eft = r0_max_eft / (1.0 + 1.0 / (P37_LQG_GAMMA_I ** 2))
        gamma_I_crit_r1_p0 = 1.0 / math.sqrt(r0_max_p0 - 1.0)
        r0_eq_1_survives_eft = bool(r0_max_eft > 1.0)
        gamma_I_crit_r1_eft = (1.0 / math.sqrt(r0_max_eft - 1.0)) if r0_eq_1_survives_eft else 0.0

        B_r1_g3 = B_cp_inf * (1.0 + 1.0 / (P37_TEST_GAMMA_I ** 2))
        K_L_0_r1_g3 = pi0 - B_r1_g3
        K_L_1_r1_g3 = pi_AL_z1 - B_r1_g3
        if K_L_0_r1_g3 > 0.0 and K_L_1_r1_g3 < 0.0:
            r1_g3_has_tach = True
            r1_g3_zero_z = float(spo.brentq(lambda z_v: _pi_AL_eval(z_v, float(n_chi), x0) - B_r1_g3, 0.0, 1.0, xtol=1.0e-12))
        else:
            r1_g3_has_tach = bool(K_L_0_r1_g3 <= 0.0)
            r1_g3_zero_z = 0.0

        # Joint double-regulator test point (r_0 = 0.40, gamma_I = 3.0)
        B_joint = P37_JOINT_DOUBLE_REG_R0 * B_r1_g3
        K_L_0_j = pi0 - B_joint
        K_L_1_j = pi_AL_z1 - B_joint
        K_L_1_j_with_f0 = pi_AL_z1 + pi_AL_f0_at_z1 - B_joint
        K_L_thr_j = pi_AL_thr - B_joint
        K_T_thr_j = pi_AT_thr - B_joint
        K_T_1_j = pi_AT_z1 - B_joint
        joint_axial_clean = bool(
            K_L_0_j > 0.0 and K_L_1_j > 0.0 and K_L_1_j_with_f0 > 0.0
            and K_L_thr_j > K_L_0_j and K_T_thr_j > 0.0 and K_T_1_j > K_L_0_j and Z_A_fd > 0.0
        )

        # --- Graviton TT sector: BOTH Single-Regulator Full-Tower BV Proper-Time AND Full-Tower Weighted KL! ---
        def _bv_grain_1(z_v: float) -> float:
            return float(n_chi) * float(_bv_dirac_vec(z_v, np.array([x0]))[0])

        dp = 1.0e-4 * x0
        g_p1, g_m1 = _bv_grain_1(dp), _bv_grain_1(-dp)
        g_p2, g_m2 = _bv_grain_1(2.0 * dp), _bv_grain_1(-2.0 * dp)
        c2_pt_num = (-g_p2 + 8.0 * g_p1 - 8.0 * g_m1 + g_m2) / (12.0 * dp)
        c4_pt_num = (-g_p2 + 16.0 * g_p1 + 16.0 * g_m1 - g_m2) / (24.0 * dp * dp)
        c2_grain_exact = float(n_chi) * _schwinger_W(x0) / (192.0 * math.pi * math.pi)
        c4_hk_from_raw = (float(n_chi) / (32.0 * math.pi * math.pi)) * hk_a2["dirac_c_C"] * float(spsp.expn(1, x0))
        c4_exact = -float(n_chi) * float(spsp.expn(1, x0)) / (640.0 * math.pi * math.pi)

        p2_grain_bv_zero = float(spo.brentq(_bv_grain_1, 0.1, 20.0, xtol=1.0e-12))

        # Single-Regulator Full-Tower BV Proper-Time Hybrid 1C (ALL 320 ph + 121 f + N_chi grain!):
        bv_h1c_z0_slope = _q_wrap(_bv_h1c_total(1.0e-5, n_chi, v_star, 0.0)) / 1.0e-5
        bv_h1c_r0_at_z1 = _q_wrap(_bv_h1c_total(1.0, n_chi, v_star, 0.0))
        z0_bv_h1c_r0 = float(spo.brentq(lambda zv: _bv_h1c_total(zv, n_chi, v_star, 0.0)[0], 0.05, 5.0, xtol=1.0e-12))
        r0_min_bv_gt_z1 = float(-bv_h1c_r0_at_z1 / eh_q_h1c)  # Exact bare r_0 needed for BV Gamma(z=1) > 0!
        # Double-regulator corridor intersection: r0_min_bv_gt_z1 < r_0 < r0_max_eft / (1 + gamma_I^-2)
        double_reg_gamma_I_min = math.sqrt(r0_min_bv_gt_z1 / (r0_max_eft - r0_min_bv_gt_z1))
        lqg_empty_in_single_reg_bv = bool(r0_min_bv_gt_z1 > r0_max_lqg_eft)
        bv_h1c_joint_r0p40_at_z1 = _q_wrap(_bv_h1c_total(1.0, n_chi, v_star, P37_JOINT_DOUBLE_REG_R0))
        z0_bv_h1c_joint = float(spo.brentq(lambda zv: _bv_h1c_total(zv, n_chi, v_star, P37_JOINT_DOUBLE_REG_R0)[0], 0.1, 10.0, xtol=1.0e-12))

        # Full-Tower Weighted Sharp-Cutoff Kallen-Lehmann (ALL 6 sub-cutoff Probe 26 diagonal modes + N_chi grain!):
        b_chk = math.sqrt(1.0 - 4.0 * x0)
        rho2_q_chk = _q_wrap(spi.quad(
            lambda xu: 0.5 * (xu * (1.0 - xu) - x0) * (3.0 * xu * (1.0 - xu) + x0),
            0.5 * (1.0 - b_chk), 0.5 * (1.0 + b_chk), epsabs=1.0e-14, epsrel=1.0e-13,
        )) * (float(n_chi) / (32.0 * math.pi * math.pi))
        rho2_dirac_quad_rel_err = abs(float(n_chi) * _dirac_rho2_spectral(1.0, x0) - rho2_q_chk) / abs(rho2_q_chk)

        I_spec_grain = float(n_chi) * _q_wrap(spi.quad(
            lambda sv: _dirac_rho2_spectral(sv, x0) / (sv * sv),
            4.0 * x0, 1.0, epsabs=1.0e-13, epsrel=1.0e-12, limit=200,
        ))
        I_spec_full_tower = I_spec_grain + k_ph0 + I_spec_ph_kk_all + I_spec_f_slab_all
        kl_margin_grain_matched = eh_q_grain / I_spec_grain
        kl_margin_h1c_full_tower = eh_q_h1c / I_spec_full_tower
        kl_margin_3b_joint_r0p40 = (eh_q_h1c * (1.0 + P37_JOINT_DOUBLE_REG_R0)) / I_spec_full_tower

        def _kl_full_tower_spacelike(z_v: float) -> float:
            val = eh_q_h1c * z_v - k_ph0 * (z_v * z_v) * math.log((1.0 + z_v) / z_v)
            val -= float(n_chi) * (z_v * z_v) * _q_wrap(spi.quad(
                lambda sv: _dirac_rho2_spectral(sv, x0) / (sv * sv * (sv + z_v)),
                4.0 * x0, 1.0, epsabs=1.0e-13, epsrel=1.0e-11, limit=200,
            ))
            for x0_c, w_c in ph_sub_modes:
                val -= w_c * (z_v * z_v) * _q_wrap(spi.quad(
                    lambda sv, x0_=x0_c: _proca_rho2_spectral(sv, x0_) / (sv * sv * (sv + z_v)),
                    4.0 * x0_c, 1.0, epsabs=1.0e-13, epsrel=1.0e-11, limit=200,
                ))
            for x0_c, w_c in f_sub_modes:
                val -= w_c * (z_v * z_v) * _q_wrap(spi.quad(
                    lambda sv, x0_=x0_c: _dirac_rho2_spectral(sv, x0_) / (sv * sv * (sv + z_v)),
                    4.0 * x0_c, 1.0, epsabs=1.0e-13, epsrel=1.0e-11, limit=200,
                ))
            return float(val)

        def _kl_full_tower_timelike(q_v: float) -> Tuple[float, float]:
            q2 = q_v * q_v
            re_t = -eh_q_h1c * q2 - k_ph0 * (q2 * q2) * math.log((1.0 - q2) / q2)
            im_t = -math.pi * k_ph0 * (q2 * q2)

            def _add_ch(x0_c: float, wt_c: float, rfn: Any) -> Tuple[float, float]:
                if q2 <= 4.0 * x0_c:
                    iv = _q_wrap(spi.quad(lambda sv: rfn(sv, x0_c) / (sv * sv * (sv - q2)), 4.0 * x0_c, 1.0, epsabs=1.0e-13, epsrel=1.0e-11, limit=200))
                    return -wt_c * (q2 * q2) * iv, 0.0
                pv = _q_wrap(spi.quad(lambda sv: rfn(sv, x0_c) / (sv * sv), 4.0 * x0_c, 1.0, weight="cauchy", wvar=q2, epsabs=1.0e-12, epsrel=1.0e-10, limit=200))
                return -wt_c * (q2 * q2) * pv, -math.pi * wt_c * rfn(q2, x0_c)

            rg, ig = _add_ch(x0, float(n_chi), _dirac_rho2_spectral)
            re_t += rg
            im_t += ig
            for x0_c, w_c in ph_sub_modes:
                rc, ic = _add_ch(x0_c, w_c, _proca_rho2_spectral)
                re_t += rc
                im_t += ic
            for x0_c, w_c in f_sub_modes:
                rc, ic = _add_ch(x0_c, w_c, _dirac_rho2_spectral)
                re_t += rc
                im_t += ic
            return float(re_t), float(im_t)

        sp_0p1 = _kl_full_tower_spacelike(0.1)
        sp_1p0 = _kl_full_tower_spacelike(1.0)
        sp_10p0 = _kl_full_tower_spacelike(10.0)
        tl_re_vals: List[float] = []
        tl_im_vals: List[float] = []
        for q_pt in P37_TIMELIKE_Q_GRID:
            rv, iv = _kl_full_tower_timelike(q_pt)
            tl_re_vals.append(rv)
            tl_im_vals.append(iv)
        tl_all_neg = bool(all(rv < 0.0 for rv in tl_re_vals) and all(iv < 0.0 for iv in tl_im_vals))
        tl_sampled_min_abs = float(min(math.hypot(rv, iv) for rv, iv in zip(tl_re_vals, tl_im_vals)))

        axial_branches[f"N{n_chi}"] = {
            "N_chi": int(n_chi),
            "v_star": float(v_star),
            "two_v_star_threshold": float(2.0 * v_star),
            "Pi_A_0": float(pi0),
            "Pi_A_0_rel_err": float(abs(pi0 - pi0_an) / abs(pi0_an)),
            "Pi_AL_at_z1": float(pi_AL_z1),
            "Pi_AT_at_z1": float(pi_AT_z1),
            "Z_A_0_fd": float(Z_A_fd),
            "Z_A_0_analytic": float(Z_A_an),
            "Z_A_0_rel_err": float(abs(Z_A_fd - Z_A_an) / abs(Z_A_an)),
            "dPi_AL_dp2_0": float(dPiL_fd),
            "curvature_mass_estimate_over_Lam": float(curv_mass_est),
            "r0_pure_ind_Pi_AT_near_thr": float(pi_AT_thr),
            "r0_pure_ind_Pi_AL_near_thr": float(pi_AL_thr),
            "r0_pure_ind_full_eft_clean": bool(pi_AT_thr > 0.0 and pi_AL_thr > pi0 and pi_AL_z1 > 0.0 and pi_AT_z1 > pi0),
            "r0_max_p0_only": float(r0_max_p0),
            "r0_max_full_eft_z1": float(r0_max_eft),
            "f_bare_max_full_eft": float(f_bare_max_eft),
            "lqg_0p2375_r0_max_full_eft": float(r0_max_lqg_eft),
            "gamma_I_crit_r0_1_p0_only": float(gamma_I_crit_r1_p0),
            "r0_eq_1_survives_full_eft": r0_eq_1_survives_eft,
            "gamma_I_crit_r0_1_full_eft_or_zero": float(gamma_I_crit_r1_eft),
            "r1_g3_K_L_0": float(K_L_0_r1_g3),
            "r1_g3_K_L_1": float(K_L_1_r1_g3),
            "r1_g3_has_spacelike_0m_tachyon": r1_g3_has_tach,
            "r1_g3_spacelike_0m_zero_z_or_zero": float(r1_g3_zero_z),
            "lqg_r1_Pi_tot_0": float(pi0 - B_cp_lqg),
            "lqg_r1_killed": bool((pi0 - B_cp_lqg) < 0.0),
            "joint_r0p40_g3_K_L_0": float(K_L_0_j),
            "joint_r0p40_g3_K_L_1": float(K_L_1_j),
            "joint_r0p40_g3_K_L_1_with_brane_f0": float(K_L_1_j_with_f0),
            "joint_r0p40_g3_K_T_near_thr": float(K_T_thr_j),
            "joint_r0p40_g3_full_eft_clean": joint_axial_clean,
        }

        graviton_branches[f"N{n_chi}"] = {
            "N_chi": int(n_chi),
            "v_star": float(v_star),
            "c2_grain_pt_num": float(c2_pt_num),
            "c2_grain_exact": float(c2_grain_exact),
            "c2_grain_rel_err": float(abs(c2_pt_num - c2_grain_exact) / abs(c2_grain_exact)),
            "c4_grain_pt_num": float(c4_pt_num),
            "c4_grain_hk_from_raw": float(c4_hk_from_raw),
            "c4_grain_exact": float(c4_exact),
            "c4_pt_vs_exact_rel_err": float(abs(c4_pt_num - c4_exact) / abs(c4_exact)),
            "c4_raw_hk_vs_exact_rel_err": float(abs(c4_hk_from_raw - c4_exact) / abs(c4_exact)),
            "grain_exact_BV_spacelike_M_over_Lam": float(math.sqrt(p2_grain_bv_zero)),
            "bv_h1c_z0_slope": float(bv_h1c_z0_slope),
            "bv_h1c_z0_slope_rel_err": float(abs(bv_h1c_z0_slope - eh_q_h1c) / eh_q_h1c),
            "bv_h1c_r0_at_z1_neg": float(bv_h1c_r0_at_z1),
            "bv_h1c_r0_spacelike_M_over_Lam": float(math.sqrt(z0_bv_h1c_r0)),
            "bv_h1c_r0_min_for_z1_pos": float(r0_min_bv_gt_z1),
            "double_reg_corridor_gamma_I_min": float(double_reg_gamma_I_min),
            "lqg_empty_in_single_reg_bv": lqg_empty_in_single_reg_bv,
            "bv_h1c_joint_r0p40_at_z1": float(bv_h1c_joint_r0p40_at_z1),
            "bv_h1c_joint_r0p40_spacelike_M_over_Lam": float(math.sqrt(z0_bv_h1c_joint)),
            "rho2_dirac_vs_quad_rel_err": float(rho2_dirac_quad_rel_err),
            "I_spec_grain": float(I_spec_grain),
            "I_spec_full_tower_all6": float(I_spec_full_tower),
            "kl_margin_grain_matched": float(kl_margin_grain_matched),
            "kl_margin_h1c_full_tower": float(kl_margin_h1c_full_tower),
            "kl_margin_3b_joint_r0p40": float(kl_margin_3b_joint_r0p40),
            "kl_h1c_spacelike_z0p1": float(sp_0p1),
            "kl_h1c_spacelike_z1p0": float(sp_1p0),
            "kl_h1c_spacelike_z10p0": float(sp_10p0),
            "kl_h1c_timelike_re_q0p85": float(tl_re_vals[5]),
            "kl_h1c_timelike_im_q0p85": float(tl_im_vals[5]),
            "kl_h1c_timelike_re_q0p90": float(tl_re_vals[6]),
            "kl_h1c_timelike_im_q0p90": float(tl_im_vals[6]),
            "kl_h1c_timelike_sampled_grid_min_abs": float(tl_sampled_min_abs),
            "kl_h1c_timelike_all_re_im_neg_q_le_0p90": tl_all_neg,
            "kl_full_tower_clean_below_Lam_g": bool(kl_margin_h1c_full_tower > 1.5 and sp_0p1 > 0.0 and sp_1p0 > 0.0 and sp_10p0 > 0.0 and tl_all_neg),
            "bv_single_reg_joint_r0p40_clean_below_Lam_g": bool(bv_h1c_joint_r0p40_at_z1 > 0.0 and math.sqrt(z0_bv_h1c_joint) > 1.0),
        }

    # 6. Paired MUST-FAIL Control: Bare Stelle EUCLIDEAN +alpha_W C^2
    alpha_W_stelle = abs(graviton_branches["N12"]["c4_grain_exact"])

    def _gamma_stelle_eucl(z_v: float) -> float:
        return float(eh_q_h1c * z_v + alpha_W_stelle * (z_v * z_v))

    z_stelle_pole = float(spo.brentq(_gamma_stelle_eucl, -5.0, -1.0e-6, xtol=1.0e-14))
    m_stelle_over_lam = math.sqrt(-z_stelle_pole)
    m_stelle_an = math.sqrt(eh_q_h1c / alpha_W_stelle)
    dz_st = 1.0e-6
    dGamma_dz_pole_fd = (_gamma_stelle_eucl(z_stelle_pole + dz_st) - _gamma_stelle_eucl(z_stelle_pole - dz_st)) / (2.0 * dz_st)
    prop_residue_fd = 1.0 / dGamma_dz_pole_fd
    prop_residue_exact = -1.0 / eh_q_h1c

    bare_stelle_control = {
        "euclidean_action_sign_note": "S_E = +(M_Pl^2/4) p_E^2 + alpha_W p_E^4 (alpha_W > 0 Euclidean = -alpha_W C^2 Lorentzian)",
        "alpha_W_bare_eucl_pos": float(alpha_W_stelle),
        "timelike_ghost_p2_over_Lam2": float(z_stelle_pole),
        "M_stelle_over_Lam_g": float(m_stelle_over_lam),
        "M_stelle_rel_err": float(abs(m_stelle_over_lam - m_stelle_an) / abs(m_stelle_an)),
        "dGamma_dp2_at_pole_fd": float(dGamma_dz_pole_fd),
        "dGamma_dp2_at_pole_exact": float(-eh_q_h1c),
        "propagator_residue_1_over_Gamma": float(prop_residue_fd),
        "propagator_residue_exact": float(prop_residue_exact),
        "propagator_residue_rel_err": float(abs(prop_residue_fd - prop_residue_exact) / abs(prop_residue_exact)),
        "has_real_timelike_spin2_ghost": bool(z_stelle_pole < 0.0 and dGamma_dz_pole_fd < 0.0 and prop_residue_fd < 0.0),
    }

    return {
        "axial_1loop_duhamel_and_bv_identities": {
            "DE_dag_DE_det_exact": det_match_exact,
            "DE_dag_DE_full_char_poly_exact": char_poly_exact,
            "quad_div_Lam2_A2_cancels_exact": quad_div_cancels_exact,
            "duhamel_qed_VL_zero_pointwise_s": duhamel_VL_zero_pointwise_s,
            "duhamel_qed_VT_exact": duhamel_VT_exact,
            "duhamel_axial_AL_exact": duhamel_AL_exact,
            "duhamel_axial_AT_exact": duhamel_AT_exact,
            "bv_dirac_matches_han_willenbrock_exact": bv_dirac_hw_exact,
            "bv_proca_matches_han_willenbrock_exact": bv_proca_hw_exact,
        },
        "massless_3b_mustfail_control": {
            "massless_K_L_const_gamma_inf": float(-B_cp_inf),
            "massless_K_L_const_lqg": float(-B_cp_lqg),
            "massless_Pi_AT_z1_N12": float(m0_piT_z1),
            "massless_gamma_inf_transverse_tachyon_z": float(m0_tachyon_z_inf),
            "massless_lqg_K_T_z1_strictly_neg": float(m0_K_T_z1_lqg),
            "massless_3b_unstable_saddle_all_gamma_I": bool(
                (-B_cp_inf) < 0.0 and (-B_cp_lqg) < 0.0 and (0.0 < m0_tachyon_z_inf < 1.0) and (m0_K_T_z1_lqg < 0.0)
            ),
        },
        "brane_fermion_axial_coupling_check": {
            "f0_mass_over_Lam_g": float(math.sqrt(x_f0)),
            "f0_slab_weight": float(P_f0),
            "f0_Pi_AL_at_z1": float(pi_AL_f0_at_z1),
            "f0_Pi_AT_at_z1": float(pi_AT_f0_at_z1),
            "f0_Im_Pi_AT_at_q0p20": float(im_Pi_AT_f0_q0p20),
            "leaves_longitudinal_bounds_intact": bool(0.0 < pi_AL_f0_at_z1 < 1.0e-4 and im_Pi_AT_f0_q0p20 < 0.0),
        },
        "axial_1loop_njl_branches": axial_branches,
        "raw_spectral_heat_kernel_a2": hk_a2,
        "geo3_full_tower_meta": {
            "p26_c_ph_slab_mirror": float(c_ph_mirror),
            "p26_c_f1_slab_mirror": float(c_f1_mirror),
            "p26_slab_mirror_max_rel_err": float(p26_slab_mirror_max_rel_err),
            "n_subcutoff_photon_modes_incl_zero": int(1 + len(ph_sub_modes)),
            "n_subcutoff_fermion_modes": int(len(f_sub_modes)),
            "k_ph0_weighted": float(k_ph0),
            "I_spec_ph_kk_all4": float(I_spec_ph_kk_all),
            "I_spec_f0_slab": float(I_spec_f_slab_all),
            "proca_onshell_polsum_max_rel_err": float(proca_polsum_max_rel_err),
            "max_quad_abs_err": float(max_quad_err),
        },
        "graviton_1loop_tt_branches": graviton_branches,
        "bare_stelle_c2_mustfail_control": bare_stelle_control,
    }


def _check_p37b(b: Dict[str, Any]) -> bool:
    if not isinstance(b, dict) or not _all_finite_leaves(b):
        return False
    sym = b["axial_1loop_duhamel_and_bv_identities"]
    m0 = b["massless_3b_mustfail_control"]
    bf = b["brane_fermion_axial_coupling_check"]
    ax = b["axial_1loop_njl_branches"]
    hk = b["raw_spectral_heat_kernel_a2"]
    meta = b["geo3_full_tower_meta"]
    gr = b["graviton_1loop_tt_branches"]
    st = b["bare_stelle_c2_mustfail_control"]

    if not all(sym[k] is True for k in sym):
        return False

    # Mirror Probe 26 exact Geo-3 towers inside validator for independent recomputation!
    x_ph, P_ph, x_f, P_f = _solve_p26_geo3_towers()
    c_ph_rec = float(-4.0 * P_ph[0] * float(spsp.expn(2, float(x_ph[0]))) - 3.0 * float(np.sum(P_ph[1:] * spsp.expn(2, x_ph[1:]))))
    c_f1_rec = float(+2.0 * float(np.sum(P_f * spsp.expn(2, x_f))))
    ph_sub = [(float(x_ph[i]), float(P_ph[i])) for i in range(1, len(x_ph)) if 4.0 * float(x_ph[i]) < 1.0]
    f_sub = [(float(x_f[i]), float(P_f[i])) for i in range(len(x_f)) if 4.0 * float(x_f[i]) < 1.0]
    _bv_dirac_vec, _, _, _bv_h1c_total = _bv_proper_time_evaluators(x_ph, P_ph, x_f, P_f)

    # Massless 3B control + STRICT root residual check (< 1e-10)!
    B_inf = 6.0 * P37_MPL2_IND_OVER_LAM2
    B_lqg = B_inf * (1.0 + 1.0 / (P37_LQG_GAMMA_I ** 2))

    def _m0_piT_rec(z_v: float) -> float:
        return float(
            (12.0 * (P37_AXIAL_GA ** 2) / (2.0 * math.pi * math.pi))
            * spi.quad(lambda xu: xu * (1.0 - xu) * z_v * float(spsp.expn(1, max(xu * (1.0 - xu) * z_v, 1.0e-300))), 0.0, 1.0, points=[0.5], epsabs=1.0e-13, epsrel=1.0e-12)[0]
        )

    m0_z_cand = float(m0["massless_gamma_inf_transverse_tachyon_z"])
    if not (
        abs(float(m0["massless_K_L_const_gamma_inf"]) - (-B_inf)) < 1.0e-12
        and abs(float(m0["massless_K_L_const_lqg"]) - (-B_lqg)) < 1.0e-12
        and abs(float(m0["massless_Pi_AT_z1_N12"]) - _m0_piT_rec(1.0)) < 1.0e-10
        and 0.0 < m0_z_cand < 1.0
        and abs(_m0_piT_rec(m0_z_cand) - B_inf) < 1.0e-10
        and abs(float(m0["massless_lqg_K_T_z1_strictly_neg"]) - (_m0_piT_rec(1.0) - B_lqg)) < 1.0e-10
        and m0["massless_3b_unstable_saddle_all_gamma_I"] is True
    ):
        return False

    # Brane fermion axial check
    x_f0, P_f0 = float(x_f[0]), float(P_f[0])
    pi_AL_f0_rec = float((P_f0 * (P37_AXIAL_GA ** 2) / (2.0 * math.pi * math.pi)) * spi.quad(lambda xu: x_f0 * float(spsp.expn(1, x_f0 + xu * (1.0 - xu))), 0.0, 1.0, points=[0.5], epsabs=1.0e-13, epsrel=1.0e-12)[0])
    pi_AT_f0_rec = float((P_f0 * (P37_AXIAL_GA ** 2) / (2.0 * math.pi * math.pi)) * spi.quad(lambda xu: (x_f0 + xu * (1.0 - xu)) * float(spsp.expn(1, x_f0 + xu * (1.0 - xu))), 0.0, 1.0, points=[0.5], epsabs=1.0e-13, epsrel=1.0e-12)[0])
    im_f0_rec = float(-P_f0 * (P37_AXIAL_GA ** 2) * (0.20 ** 2) / (12.0 * math.pi) * math.sqrt(1.0 - 4.0 * x_f0 / (0.20 ** 2)))
    if not (
        abs(float(bf["f0_mass_over_Lam_g"]) - math.sqrt(x_f0)) < 1.0e-12
        and abs(float(bf["f0_slab_weight"]) - P_f0) < 1.0e-12
        and abs(float(bf["f0_Pi_AL_at_z1"]) - pi_AL_f0_rec) < 1.0e-10
        and abs(float(bf["f0_Pi_AT_at_z1"]) - pi_AT_f0_rec) < 1.0e-10
        and abs(float(bf["f0_Im_Pi_AT_at_q0p20"]) - im_f0_rec) < 1.0e-10
        and bf["leaves_longitudinal_bounds_intact"] is True
    ):
        return False

    # Raw spectral a_2 & two-grid diagnostics
    if not (
        abs(float(hk["dirac_S4_a0"]) - 4.0) < 1.0e-6
        and abs(float(hk["dirac_S4_a1_over_R"]) - (-1.0 / 3.0)) < 1.0e-6
        and abs(float(hk["dirac_c_C"]) - (-0.05)) < 1.0e-5
        and abs(float(hk["dirac_c_R"])) < 1.0e-5
        and abs(float(hk["dirac_c_E"]) - (11.0 / 360.0)) < 1.0e-5
        and abs(float(hk["conformal_scalar_S4_a0"]) - 1.0) < 1.0e-6
        and abs(float(hk["conformal_scalar_S4_a1"])) < 1.0e-6
        and abs(float(hk["conformal_scalar_c_C"]) - (1.0 / 120.0)) < 1.0e-5
        and abs(float(hk["conformal_scalar_c_R"])) < 1.0e-5
        and abs(float(hk["conformal_scalar_c_E"]) - (-1.0 / 360.0)) < 1.0e-5
        and abs(float(hk["dirac_vs_scalar_cC_ratio"]) - (-6.0)) < 1.0e-4
        and 0.0 < float(hk["overdetermined_fit_max_resid"]) < 1.0e-7
        and 0.0 < float(hk["two_grid_max_diff"]) < 1.0e-5
        and hk["tt_eucl_eh_quarter_exact"] is True
        and hk["tt_eucl_c2_unit_exact"] is True
    ):
        return False

    # Geo-3 full-tower metadata (requiring strictly positive max_quad_abs_err!)
    k_ph0_rec = float(P_ph[0]) / (320.0 * math.pi * math.pi)
    I_ph_rec = sum(w_c * float(spi.quad(lambda sv, x0_=x0_c: _proca_rho2_spectral(sv, x0_) / (sv * sv), 4.0 * x0_c, 1.0, epsabs=1.0e-13, epsrel=1.0e-12)[0]) for x0_c, w_c in ph_sub)
    I_f_rec = sum(w_c * float(spi.quad(lambda sv, x0_=x0_c: _dirac_rho2_spectral(sv, x0_) / (sv * sv), 4.0 * x0_c, 1.0, epsabs=1.0e-13, epsrel=1.0e-12)[0]) for x0_c, w_c in f_sub)
    if not (
        abs(float(meta["p26_c_ph_slab_mirror"]) - c_ph_rec) < 1.0e-10
        and abs(float(meta["p26_c_f1_slab_mirror"]) - c_f1_rec) < 1.0e-10
        and 0.0 <= float(meta["p26_slab_mirror_max_rel_err"]) < 1.0e-9
        and meta["n_subcutoff_photon_modes_incl_zero"] == 5
        and meta["n_subcutoff_fermion_modes"] == 1
        and abs(float(meta["k_ph0_weighted"]) - k_ph0_rec) < 1.0e-12
        and abs(float(meta["I_spec_ph_kk_all4"]) - I_ph_rec) < 1.0e-10
        and abs(float(meta["I_spec_f0_slab"]) - I_f_rec) < 1.0e-10
        and 0.0 <= float(meta["proca_onshell_polsum_max_rel_err"]) < 1.0e-10
        and 0.0 < float(meta["max_quad_abs_err"]) < 1.0e-8
    ):
        return False

    # Independent verification of EVERY leaf AND EVERY numerical root residual in N9 & N12!
    eh_q_grain = 0.25 * P37_MPL2_GRAIN_OVER_LAM2
    eh_q_h1c = 0.25 * P37_MPL2_IND_OVER_LAM2
    B_r1_g3 = B_inf * (1.0 + 1.0 / (P37_TEST_GAMMA_I ** 2))
    B_joint = P37_JOINT_DOUBLE_REG_R0 * B_r1_g3

    for n_chi in P37_NCHI_BRANCHES:
        bk = f"N{n_chi}"
        ab = ax[bk]
        gb = gr[bk]
        v_rec = _solve_njl_vstar(n_chi)
        x0 = v_rec * v_rec
        pref_ax = float(n_chi) * (P37_AXIAL_GA ** 2) / (2.0 * math.pi * math.pi)
        pi0_rec = pref_ax * x0 * float(spsp.expn(1, x0))
        pi_AL_1_rec = pref_ax * float(spi.quad(lambda xu: x0 * float(spsp.expn(1, x0 + xu * (1.0 - xu))), 0.0, 1.0, points=[0.5], epsabs=1.0e-13, epsrel=1.0e-12)[0])
        pi_AT_1_rec = pref_ax * float(spi.quad(lambda xu: (x0 + xu * (1.0 - xu)) * float(spsp.expn(1, x0 + xu * (1.0 - xu))), 0.0, 1.0, points=[0.5], epsabs=1.0e-13, epsrel=1.0e-12)[0])
        pi_AT_thr_rec = pref_ax * float(spi.quad(lambda xu: (x0 - 3.99 * x0 * xu * (1.0 - xu)) * float(spsp.expn(1, x0 - 3.99 * x0 * xu * (1.0 - xu))), 0.0, 1.0, points=[0.5], epsabs=1.0e-13, epsrel=1.0e-12)[0])
        pi_AL_thr_rec = pref_ax * float(spi.quad(lambda xu: x0 * float(spsp.expn(1, x0 - 3.99 * x0 * xu * (1.0 - xu))), 0.0, 1.0, points=[0.5], epsabs=1.0e-13, epsrel=1.0e-12)[0])
        za_rec = (float(n_chi) * (P37_AXIAL_GA ** 2) / (12.0 * math.pi * math.pi)) * (float(spsp.expn(1, x0)) - math.exp(-x0))
        dPiL_rec = -(pref_ax / 6.0) * math.exp(-x0)
        r0_p0_rec = pi0_rec / B_inf
        r0_eft_rec = pi_AL_1_rec / B_inf
        f_bare_rec = r0_eft_rec / (1.0 + r0_eft_rec)
        r0_lqg_rec = r0_eft_rec / (1.0 + 1.0 / (P37_LQG_GAMMA_I ** 2))
        gI_p0_rec = 1.0 / math.sqrt(r0_p0_rec - 1.0)
        surv_r1 = bool(r0_eft_rec > 1.0)
        gI_eft_rec = (1.0 / math.sqrt(r0_eft_rec - 1.0)) if surv_r1 else 0.0

        # Strict root-residual check on N9 longitudinal tachyon root!
        z_tach_cand = float(ab["r1_g3_spacelike_0m_zero_z_or_zero"])
        if not surv_r1:
            if not (0.0 < z_tach_cand < 1.0):
                return False
            piL_at_root = pref_ax * float(spi.quad(lambda xu: x0 * float(spsp.expn(1, x0 + xu * (1.0 - xu) * z_tach_cand)), 0.0, 1.0, points=[0.5], epsabs=1.0e-13, epsrel=1.0e-12)[0])
            if abs(piL_at_root - B_r1_g3) >= 1.0e-10:
                return False
        elif abs(z_tach_cand) >= 1.0e-15:
            return False

        if not (
            ab["N_chi"] == n_chi
            and abs(float(ab["v_star"]) - v_rec) < 1.0e-10
            and abs(float(ab["two_v_star_threshold"]) - 2.0 * v_rec) < 1.0e-10
            and abs(float(ab["Pi_A_0"]) - pi0_rec) < 1.0e-10
            and 0.0 <= float(ab["Pi_A_0_rel_err"]) < 1.0e-10
            and abs(float(ab["Pi_AL_at_z1"]) - pi_AL_1_rec) < 1.0e-9
            and abs(float(ab["Pi_AT_at_z1"]) - pi_AT_1_rec) < 1.0e-9
            and abs(float(ab["Z_A_0_fd"]) - za_rec) < 1.0e-8
            and abs(float(ab["Z_A_0_analytic"]) - za_rec) < 1.0e-10
            and 0.0 <= float(ab["Z_A_0_rel_err"]) < 1.0e-7
            and abs(float(ab["dPi_AL_dp2_0"]) - dPiL_rec) < 1.0e-7
            and abs(float(ab["curvature_mass_estimate_over_Lam"]) - math.sqrt(pi0_rec / za_rec)) < 1.0e-7
            and abs(float(ab["r0_pure_ind_Pi_AT_near_thr"]) - pi_AT_thr_rec) < 1.0e-9
            and abs(float(ab["r0_pure_ind_Pi_AL_near_thr"]) - pi_AL_thr_rec) < 1.0e-9
            and ab["r0_pure_ind_full_eft_clean"] is True
            and abs(float(ab["r0_max_p0_only"]) - r0_p0_rec) < 1.0e-8
            and abs(float(ab["r0_max_full_eft_z1"]) - r0_eft_rec) < 1.0e-8
            and abs(float(ab["f_bare_max_full_eft"]) - f_bare_rec) < 1.0e-8
            and abs(float(ab["lqg_0p2375_r0_max_full_eft"]) - r0_lqg_rec) < 1.0e-8
            and abs(float(ab["gamma_I_crit_r0_1_p0_only"]) - gI_p0_rec) < 1.0e-8
            and ab["r0_eq_1_survives_full_eft"] is surv_r1
            and abs(float(ab["gamma_I_crit_r0_1_full_eft_or_zero"]) - gI_eft_rec) < 1.0e-8
            and abs(float(ab["r1_g3_K_L_0"]) - (pi0_rec - B_r1_g3)) < 1.0e-9
            and abs(float(ab["r1_g3_K_L_1"]) - (pi_AL_1_rec - B_r1_g3)) < 1.0e-9
            and ab["r1_g3_has_spacelike_0m_tachyon"] is (not surv_r1)
            and abs(float(ab["lqg_r1_Pi_tot_0"]) - (pi0_rec - B_lqg)) < 1.0e-9
            and ab["lqg_r1_killed"] is True
            and abs(float(ab["joint_r0p40_g3_K_L_0"]) - (pi0_rec - B_joint)) < 1.0e-9
            and abs(float(ab["joint_r0p40_g3_K_L_1"]) - (pi_AL_1_rec - B_joint)) < 1.0e-9
            and abs(float(ab["joint_r0p40_g3_K_L_1_with_brane_f0"]) - (pi_AL_1_rec + pi_AL_f0_rec - B_joint)) < 1.0e-9
            and abs(float(ab["joint_r0p40_g3_K_T_near_thr"]) - (pi_AT_thr_rec - B_joint)) < 1.0e-9
            and ab["joint_r0p40_g3_full_eft_clean"] is True
        ):
            return False

        # Graviton TT independent verification + STRICT root residuals on ALL THREE BV roots!
        c2_rec = float(n_chi) * _schwinger_W(x0) / (192.0 * math.pi * math.pi)
        c4_rec = -float(n_chi) * float(spsp.expn(1, x0)) / (640.0 * math.pi * math.pi)
        c4_hk_rec = (float(n_chi) / (32.0 * math.pi * math.pi)) * float(hk["dirac_c_C"]) * float(spsp.expn(1, x0))
        M_gr_bv = float(gb["grain_exact_BV_spacelike_M_over_Lam"])
        M_h1c_r0 = float(gb["bv_h1c_r0_spacelike_M_over_Lam"])
        M_h1c_j = float(gb["bv_h1c_joint_r0p40_spacelike_M_over_Lam"])
        if not (M_gr_bv > 1.5 and 0.5 < M_h1c_r0 < 1.0 and M_h1c_j > 1.0):
            return False
        if abs(float(n_chi) * float(_bv_dirac_vec(M_gr_bv ** 2, np.array([x0]))[0])) >= 1.0e-10:
            return False
        if abs(_bv_h1c_total(M_h1c_r0 ** 2, n_chi, v_rec, 0.0)[0]) >= 1.0e-10:
            return False
        if abs(_bv_h1c_total(M_h1c_j ** 2, n_chi, v_rec, P37_JOINT_DOUBLE_REG_R0)[0]) >= 1.0e-10:
            return False

        bv_z0_rec = _bv_h1c_total(1.0e-5, n_chi, v_rec, 0.0)[0] / 1.0e-5
        bv_r0_z1_rec = _bv_h1c_total(1.0, n_chi, v_rec, 0.0)[0]
        r0_min_rec = -bv_r0_z1_rec / eh_q_h1c
        gI_min_rec = math.sqrt(r0_min_rec / (r0_eft_rec - r0_min_rec))
        bv_j_z1_rec = _bv_h1c_total(1.0, n_chi, v_rec, P37_JOINT_DOUBLE_REG_R0)[0]

        I_gr_rec = float(n_chi) * float(spi.quad(lambda sv: _dirac_rho2_spectral(sv, x0) / (sv * sv), 4.0 * x0, 1.0, epsabs=1.0e-13, epsrel=1.0e-12)[0])
        I_ft_rec = I_gr_rec + k_ph0_rec + I_ph_rec + I_f_rec

        def _kl_sp_rec(z_v: float) -> float:
            val = eh_q_h1c * z_v - k_ph0_rec * (z_v * z_v) * math.log((1.0 + z_v) / z_v)
            val -= float(n_chi) * (z_v * z_v) * float(spi.quad(lambda sv: _dirac_rho2_spectral(sv, x0) / (sv * sv * (sv + z_v)), 4.0 * x0, 1.0, epsabs=1.0e-13, epsrel=1.0e-11)[0])
            for x0_c, w_c in ph_sub:
                val -= w_c * (z_v * z_v) * float(spi.quad(lambda sv, x0_=x0_c: _proca_rho2_spectral(sv, x0_) / (sv * sv * (sv + z_v)), 4.0 * x0_c, 1.0, epsabs=1.0e-13, epsrel=1.0e-11)[0])
            for x0_c, w_c in f_sub:
                val -= w_c * (z_v * z_v) * float(spi.quad(lambda sv, x0_=x0_c: _dirac_rho2_spectral(sv, x0_) / (sv * sv * (sv + z_v)), 4.0 * x0_c, 1.0, epsabs=1.0e-13, epsrel=1.0e-11)[0])
            return float(val)

        def _kl_tl_rec(q_v: float) -> Tuple[float, float]:
            q2 = q_v * q_v
            re_t = -eh_q_h1c * q2 - k_ph0_rec * (q2 * q2) * math.log((1.0 - q2) / q2)
            im_t = -math.pi * k_ph0_rec * (q2 * q2)

            def _ac(x0_c: float, wt_c: float, rfn: Any) -> Tuple[float, float]:
                if q2 <= 4.0 * x0_c:
                    return -wt_c * (q2 * q2) * float(spi.quad(lambda sv: rfn(sv, x0_c) / (sv * sv * (sv - q2)), 4.0 * x0_c, 1.0, epsabs=1.0e-13, epsrel=1.0e-11)[0]), 0.0
                return -wt_c * (q2 * q2) * float(spi.quad(lambda sv: rfn(sv, x0_c) / (sv * sv), 4.0 * x0_c, 1.0, weight="cauchy", wvar=q2, epsabs=1.0e-12, epsrel=1.0e-10)[0]), -math.pi * wt_c * rfn(q2, x0_c)

            rg, ig = _ac(x0, float(n_chi), _dirac_rho2_spectral)
            re_t += rg
            im_t += ig
            for x0_c, w_c in ph_sub:
                rc, ic = _ac(x0_c, w_c, _proca_rho2_spectral)
                re_t += rc
                im_t += ic
            for x0_c, w_c in f_sub:
                rc, ic = _ac(x0_c, w_c, _dirac_rho2_spectral)
                re_t += rc
                im_t += ic
            return float(re_t), float(im_t)

        # Recompute ALL 7 timelike grid points to verify sampled minimum & signs across the ENTIRE grid!
        tl_grid_rec = [_kl_tl_rec(q_pt) for q_pt in P37_TIMELIKE_Q_GRID]
        min_abs_rec = float(min(math.hypot(rv, iv) for rv, iv in tl_grid_rec))
        re85_rec, im85_rec = tl_grid_rec[5]
        re90_rec, im90_rec = tl_grid_rec[6]

        if not (
            gb["N_chi"] == n_chi
            and abs(float(gb["v_star"]) - v_rec) < 1.0e-10
            and abs(float(gb["c2_grain_pt_num"]) - c2_rec) / abs(c2_rec) < 1.0e-8
            and abs(float(gb["c2_grain_exact"]) - c2_rec) < 1.0e-12
            and 0.0 <= float(gb["c2_grain_rel_err"]) < 1.0e-8
            and abs(float(gb["c4_grain_pt_num"]) - c4_rec) / abs(c4_rec) < 1.0e-4
            and abs(float(gb["c4_grain_hk_from_raw"]) - c4_hk_rec) < 1.0e-12
            and abs(float(gb["c4_grain_exact"]) - c4_rec) < 1.0e-12
            and 0.0 <= float(gb["c4_pt_vs_exact_rel_err"]) < 1.0e-4
            and 0.0 <= float(gb["c4_raw_hk_vs_exact_rel_err"]) < 1.0e-4
            and abs(float(gb["bv_h1c_z0_slope"]) - bv_z0_rec) < 1.0e-10
            and 0.0 <= float(gb["bv_h1c_z0_slope_rel_err"]) < 1.0e-4
            and abs(float(gb["bv_h1c_r0_at_z1_neg"]) - bv_r0_z1_rec) < 1.0e-10
            and abs(float(gb["bv_h1c_r0_min_for_z1_pos"]) - r0_min_rec) < 1.0e-8
            and abs(float(gb["double_reg_corridor_gamma_I_min"]) - gI_min_rec) < 1.0e-8
            and gb["lqg_empty_in_single_reg_bv"] is True
            and abs(float(gb["bv_h1c_joint_r0p40_at_z1"]) - bv_j_z1_rec) < 1.0e-10
            and 0.0 <= float(gb["rho2_dirac_vs_quad_rel_err"]) < 1.0e-12
            and abs(float(gb["I_spec_grain"]) - I_gr_rec) < 1.0e-10
            and abs(float(gb["I_spec_full_tower_all6"]) - I_ft_rec) < 1.0e-10
            and abs(float(gb["kl_margin_grain_matched"]) - (eh_q_grain / I_gr_rec)) < 1.0e-8
            and abs(float(gb["kl_margin_h1c_full_tower"]) - (eh_q_h1c / I_ft_rec)) < 1.0e-8
            and abs(float(gb["kl_margin_3b_joint_r0p40"]) - (eh_q_h1c * (1.0 + P37_JOINT_DOUBLE_REG_R0) / I_ft_rec)) < 1.0e-8
            and abs(float(gb["kl_h1c_spacelike_z0p1"]) - _kl_sp_rec(0.1)) < 1.0e-9
            and abs(float(gb["kl_h1c_spacelike_z1p0"]) - _kl_sp_rec(1.0)) < 1.0e-9
            and abs(float(gb["kl_h1c_spacelike_z10p0"]) - _kl_sp_rec(10.0)) < 1.0e-8
            and abs(float(gb["kl_h1c_timelike_re_q0p85"]) - re85_rec) < 1.0e-9
            and abs(float(gb["kl_h1c_timelike_im_q0p85"]) - im85_rec) < 1.0e-9
            and abs(float(gb["kl_h1c_timelike_re_q0p90"]) - re90_rec) < 1.0e-9
            and abs(float(gb["kl_h1c_timelike_im_q0p90"]) - im90_rec) < 1.0e-9
            and abs(float(gb["kl_h1c_timelike_sampled_grid_min_abs"]) - min_abs_rec) < 1.0e-9
            and gb["kl_h1c_timelike_all_re_im_neg_q_le_0p90"] is True
            and gb["kl_full_tower_clean_below_Lam_g"] is True
            and gb["bv_single_reg_joint_r0p40_clean_below_Lam_g"] is True
        ):
            return False

    # Bare Stelle Euclidean +alpha_W C^2 control
    v12_rec = _solve_njl_vstar(12)
    alpha_rec = abs(-12.0 * float(spsp.expn(1, v12_rec * v12_rec)) / (640.0 * math.pi * math.pi))
    z_st_rec = -eh_q_h1c / alpha_rec
    m_st_rec = math.sqrt(-z_st_rec)
    res_rec = -1.0 / eh_q_h1c
    if not (
        st["euclidean_action_sign_note"] == "S_E = +(M_Pl^2/4) p_E^2 + alpha_W p_E^4 (alpha_W > 0 Euclidean = -alpha_W C^2 Lorentzian)"
        and abs(float(st["alpha_W_bare_eucl_pos"]) - alpha_rec) < 1.0e-12
        and abs(float(st["timelike_ghost_p2_over_Lam2"]) - z_st_rec) < 1.0e-10
        and abs(float(st["M_stelle_over_Lam_g"]) - m_st_rec) < 1.0e-10
        and 0.0 <= float(st["M_stelle_rel_err"]) < 1.0e-10
        and abs(float(st["dGamma_dp2_at_pole_fd"]) - (-eh_q_h1c)) / eh_q_h1c < 1.0e-8
        and abs(float(st["dGamma_dp2_at_pole_exact"]) - (-eh_q_h1c)) < 1.0e-12
        and abs(float(st["propagator_residue_1_over_Gamma"]) - res_rec) / abs(res_rec) < 1.0e-8
        and abs(float(st["propagator_residue_exact"]) - res_rec) < 1.0e-8
        and 0.0 <= float(st["propagator_residue_rel_err"]) < 1.0e-8
        and st["has_real_timelike_spin2_ghost"] is True
    ):
        return False

    return True


# =============================================================================
# MODULE P37C: Honest Non-Circular 9-Row x 5-Gate Matrix (Identity-Driven Handoff)
# =============================================================================

def _derive_row_status(gates: Tuple[str, str, str, str, str], has_assumed_constitutive: bool) -> str:
    if any(g == "FAIL" for g in gates):
        return "KILLED_SCOPED"
    if any(g == "CONDITIONAL_PASS" for g in gates):
        return "VIABLE_CONDITIONAL_EFT"
    if has_assumed_constitutive:
        return "VIABLE_ASSUMED_EFT"
    return "VIABLE_UNCONDITIONAL_EFT"


def _run_p37c_coupled_mechanism_matrix(
    p37a: Dict[str, Any], p37b: Dict[str, Any]
) -> Dict[str, Any]:
    c3a1 = p37a["cand_3a1_composite_lc"]
    dh = p37a["dirac_symmetrized_action_and_spin_rotation"]
    lt = dh["symmetrized_two_gauge_local_spin_rotation"]
    c3b = p37a["cand_3b_cartan_palatini_holst"]
    tg = p37a["tree_ghost_controls_ym_and_3c2"]

    sym_b = p37b["axial_1loop_duhamel_and_bv_identities"]
    m0_b = p37b["massless_3b_mustfail_control"]
    bf_b = p37b["brane_fermion_axial_coupling_check"]
    ax_n9 = p37b["axial_1loop_njl_branches"]["N9"]
    ax_n12 = p37b["axial_1loop_njl_branches"]["N12"]
    gr_n9 = p37b["graviton_1loop_tt_branches"]["N9"]
    gr_n12 = p37b["graviton_1loop_tt_branches"]["N12"]
    st_b = p37b["bare_stelle_c2_mustfail_control"]

    def _pf(ok: bool) -> str:
        return "PASS" if ok else "FAIL"

    full_lor_ok = bool(c3a1["omega_lc_inhom_so31_exact"])
    # G2 uses the SINGLE consistent symmetrized Hermitian Dirac action for ALL rows!
    sym_dirac_xi1_ok = bool(
        lt["full_omega_lc_xi1"]["gauge1_herm_diag"]
        and lt["full_omega_lc_xi1"]["gauge2_herm_diag"]
        and lt["full_omega_lc_xi1"]["matches_local_Schiff_both_gauges"]
        and lt["full_omega_lc_xi1"]["boost_gauge_invariant"]
        and c3b["dirac_vector_torsion_decoupled"]
    )
    # G5 for r_0 = 0 (pure induced): passes full-tower KL < Lam_g, capped at 0.791/0.851 Lam_g in BV proper-time!
    r0_grav_kl_only_ok = bool(
        gr_n9["kl_full_tower_clean_below_Lam_g"]
        and gr_n12["kl_full_tower_clean_below_Lam_g"]
        and gr_n9["bv_h1c_r0_spacelike_M_over_Lam"] > 0.75
        and gr_n12["bv_h1c_r0_spacelike_M_over_Lam"] > 0.80
    )
    # G5 for 3B double-regulator corridor (r_0 = 0.40): passes BOTH BV proper-time < Lam_g AND full-tower KL < Lam_g!
    double_reg_3b_grav_ok = bool(
        gr_n9["kl_full_tower_clean_below_Lam_g"]
        and gr_n12["kl_full_tower_clean_below_Lam_g"]
        and gr_n9["bv_single_reg_joint_r0p40_clean_below_Lam_g"]
        and gr_n12["bv_single_reg_joint_r0p40_clean_below_Lam_g"]
    )
    ym_tree_ok = bool(tg["so31_ym_18x18_n_neg"] == 0)
    so3_tree_ok = bool(tg["so3_compact_9x9_n_neg"] == 0)
    ind_axial_ok = bool(
        sym_b["quad_div_Lam2_A2_cancels_exact"]
        and sym_b["duhamel_axial_AL_exact"]
        and sym_b["duhamel_axial_AT_exact"]
        and c3b["dirac_vector_torsion_decoupled"]
        and c3b["dirac_q16_torsion_max_norm"] < 1.0e-12
        and ax_n9["r0_pure_ind_full_eft_clean"]
        and ax_n12["r0_pure_ind_full_eft_clean"]
        and bf_b["leaves_longitudinal_bounds_intact"]
    )
    cp_holst_double_reg_axial_ok = bool(
        ax_n9["joint_r0p40_g3_full_eft_clean"]
        and ax_n12["joint_r0p40_g3_full_eft_clean"]
        and ax_n9["r1_g3_has_spacelike_0m_tachyon"]
        and (not ax_n12["r1_g3_has_spacelike_0m_tachyon"])
        and gr_n9["lqg_empty_in_single_reg_bv"]
        and gr_n12["lqg_empty_in_single_reg_bv"]
    )
    cp_holst_massless_ok = not bool(m0_b["massless_3b_unstable_saddle_all_gamma_I"])
    bare_stelle_ok = not bool(st_b["has_real_timelike_spin2_ghost"])
    c3c1_lor_ok = bool(lt["cand_3c1_so3_only"]["boost_gauge_invariant"])
    c3c2_lor_ok = bool(not tg["so3_F2_boost_cosh2_exact"])

    def _row(
        name: str,
        g1: str,
        g2: str,
        g3: str,
        g4: str,
        g5: str,
        has_assumed: bool,
        scope_note: str,
    ) -> Dict[str, Any]:
        gates = (g1, g2, g3, g4, g5)
        status = _derive_row_status(gates, has_assumed)
        return {
            "model": name,
            "G1_LocalLor": g1,
            "G2_DiracXi1": g2,
            "G3_NoTreeGhost": g3,
            "G4_1LoopAxial": g4,
            "G5_1LoopGravEFT": g5,
            "zero_gate_fails": bool(status != "KILLED_SCOPED"),
            "status": status,
            "scope_note": scope_note,
        }

    # Explicit distinction:
    #   INAPPLICABLE       = DOF literally absent from the model's action/variables
    #   UNTESTED_PREEMPTED = loop/sector exists in principle but model already failed G1/G2/G3/G4
    matrix: List[Dict[str, Any]] = [
        _row(
            "3B_CP_Holst_NJL_DoubleReg",
            _pf(bool(full_lor_ok and c3b["R_cartan_va_exact"] and c3b["R_holst_va_signed_exact"])),
            _pf(sym_dirac_xi1_ok),
            "INAPPLICABLE",
            "CONDITIONAL_PASS" if cp_holst_double_reg_axial_ok else "FAIL",
            "CONDITIONAL_PASS" if double_reg_3b_grav_ok else "FAIL",
            False,
            "Passes BOTH full-tower BV proper-time (<Lam_g) & sharp-cutoff KL (<Lam_g) + full-EFT axial G4 inside double-sided corridor r0_min_BV < r0 < r0_max_EFT/(1+gI^-2) (joint r0=0.40, gI=3.0); LQG 0.2375 empty in single-reg BV!",
        ),
        _row(
            "3A1_Composite_LC_EFT",
            _pf(full_lor_ok),
            _pf(sym_dirac_xi1_ok),
            "INAPPLICABLE",
            "INAPPLICABLE",
            "CONDITIONAL_PASS" if r0_grav_kl_only_ok else "FAIL",
            True,
            "Assumed composite LC constitutive law (0 independent link/torsion DOF): full-tower KL clean past Lam_g, while single-reg BV proper-time caps EFT at 0.791 Lam_g (N9) / 0.851 Lam_g (N12); microscopic selection open.",
        ),
        _row(
            "3A1_Aux_PureInduced_NJL",
            _pf(full_lor_ok),
            _pf(sym_dirac_xi1_ok),
            "INAPPLICABLE",
            "CONDITIONAL_PASS" if ind_axial_ok else "FAIL",
            "CONDITIONAL_PASS" if r0_grav_kl_only_ok else "FAIL",
            True,
            "Independent auxiliary omega (r0=0, symmetrized Dirac): A_mu full-EFT clean, 20 (V,q) decouple as shift redundancies; same r0=0 G5 regulator split [0.79..1.0] Lam_g.",
        ),
        _row(
            "SO31_YM_Bare_MUSTFAIL",
            _pf(bool(tg["so31_F2_boost_invariant"])),
            _pf(sym_dirac_xi1_ok),
            _pf(ym_tree_ok),
            "UNTESTED_PREEMPTED",
            "UNTESTED_PREEMPTED",
            False,
            "Unconstrained 18x18 temporal kinetic Hessian has indefinite (9+, 9-) signature before gauge constraints.",
        ),
        _row(
            "3A2_Weitzenbock_Flat_Dirac",
            _pf(bool(lt["cand_3a2_weitzenbock_xi0"]["boost_gauge_invariant"])),
            _pf(bool(lt["cand_3a2_weitzenbock_xi0"]["matches_local_Schiff_both_gauges"])),
            "INAPPLICABLE",
            "INAPPLICABLE",
            "UNTESTED_PREEMPTED",
            False,
            "Flat omega=0 (xi=0) yields frame-dependent 2.000x / 0.000x local spin-rotation coupling even for symmetrized Dirac.",
        ),
        _row(
            "3C1_SO3_NoBoost",
            _pf(c3c1_lor_ok),
            _pf(bool(lt["cand_3c1_so3_only"]["matches_local_Schiff_both_gauges"])),
            _pf(so3_tree_ok),
            "UNTESTED_PREEMPTED",
            "UNTESTED_PREEMPTED",
            False,
            "Dropping boost connection omega^{0I}=0 yields frame-dependent 3.000x / 1.000x local spin-rotation coupling even for symmetrized Dirac.",
        ),
        _row(
            "3C2_SO3_FixedProj_YM",
            _pf(c3c2_lor_ok),
            _pf(sym_dirac_xi1_ok),
            _pf(so3_tree_ok),
            "UNTESTED_PREEMPTED",
            "UNTESTED_PREEMPTED",
            False,
            "Fixed internal SO(3) projector breaks local boosts by cosh^2(eta_b); LC-substituted action gives LV k^2(om^2-k^2) weight & static contact shift Phi-Psi=c_R rho/F^2.",
        ),
        _row(
            "3B_CP_Holst_Massless_MUSTFAIL",
            _pf(bool(c3b["R_cartan_va_exact"] and c3b["R_holst_va_signed_exact"])),
            _pf(sym_dirac_xi1_ok),
            "INAPPLICABLE",
            _pf(cp_holst_massless_ok),
            "UNTESTED_PREEMPTED",
            False,
            "At m_chi=0, K_L(z)=-B<0 is a constant unstable quadratic saddle (no scalar pole); K_T(z)=0 tachyon at z=0.0791 (gI=inf), strictly negative on [0,1] at LQG 0.2375.",
        ),
        _row(
            "Bare_Stelle_Eucl_C2_MUSTFAIL",
            _pf(full_lor_ok),
            _pf(sym_dirac_xi1_ok),
            "INAPPLICABLE",
            "INAPPLICABLE",
            _pf(bare_stelle_ok),
            False,
            "Bare Euclidean +alpha_W C^2 produces real timelike spin-2 ghost pole at M_Stelle=0.9582 Lam_g with propagator residue -4/M_Pl^2 = -365.55 < 0.",
        ),
    ]

    by_name = {r["model"]: r for r in matrix}
    viable_names = [r["model"] for r in matrix if r["zero_gate_fails"]]
    killed_names = [r["model"] for r in matrix if not r["zero_gate_fails"]]
    expected_controls = (
        "SO31_YM_Bare_MUSTFAIL",
        "3A2_Weitzenbock_Flat_Dirac",
        "3C1_SO3_NoBoost",
        "3C2_SO3_FixedProj_YM",
        "3B_CP_Holst_Massless_MUSTFAIL",
        "Bare_Stelle_Eucl_C2_MUSTFAIL",
    )
    expected_viable = (
        "3B_CP_Holst_NJL_DoubleReg",
        "3A1_Composite_LC_EFT",
        "3A1_Aux_PureInduced_NJL",
    )
    # Identity-based predicate (NOT count-based!): swapping YM and Holst immediately returns False!
    audit_passed_by_identity = bool(
        all(by_name[m]["zero_gate_fails"] is True for m in expected_viable)
        and all(by_name[m]["zero_gate_fails"] is False for m in expected_controls)
    )
    handoff_note = (
        f"Identity-verified viable EFT link preparations: {', '.join(viable_names)}. "
        f"Killed controls: {', '.join(killed_names)}. "
        f"Only 3B_CP_Holst_NJL_DoubleReg passes BOTH single-reg BV proper-time (<Lam_g) & full-tower KL (<Lam_g) "
        f"(corridor r0_min_BV < r0 < r0_max_EFT/(1+gI^-2)); r0=0 preparations pass full-tower KL (<Lam_g) and "
        f"BV proper-time below 0.791 Lam_g (N9) / 0.851 Lam_g (N12). Diagonal KK mode-sum approximation used; "
        f"off-diagonal KK overlaps, microscopic LC selection, and UV completion above Lam_g remain open."
    )

    return {
        "matrix_rows": matrix,
        "n_models_tested": int(len(matrix)),
        "n_viable_eft": int(len(viable_names)),
        "n_killed_scoped": int(len(killed_names)),
        "viable_eft_names": viable_names,
        "killed_scoped_names": killed_names,
        "gap2b_eft_audit_passed": audit_passed_by_identity,
        "open_uv_and_gap3_scope_note": handoff_note,
    }


def _check_p37c(c: Dict[str, Any], p37a: Dict[str, Any], p37b: Dict[str, Any]) -> bool:
    if not isinstance(c, dict) or not _all_finite_leaves(c):
        return False
    recomp = _run_p37c_coupled_mechanism_matrix(p37a, p37b)
    if c != recomp:
        return False
    return bool(c["gap2b_eft_audit_passed"] is True)


# =============================================================================
# Top-Level Strict Schema, Digest Verification & Post-Decision Formatter
# =============================================================================

def _check_exact_schema(obj: Any, schema: Dict[str, Any]) -> bool:
    if not isinstance(obj, dict):
        return False
    if set(obj.keys()) != set(schema.keys()):
        return False
    for k, spec in schema.items():
        val = obj[k]
        if isinstance(spec, dict):
            if not _check_exact_schema(val, spec):
                return False
        elif spec == "bool":
            if not _is_strict_bool(val):
                return False
        elif spec == "int":
            if not (isinstance(val, int) and not isinstance(val, bool) and _is_real_num(val)):
                return False
        elif spec == "float":
            if not _is_real_num(val):
                return False
        elif spec == "str":
            if not (isinstance(val, str) and len(val) > 0):
                return False
        elif spec == "list_str":
            if not (isinstance(val, list) and all(isinstance(s, str) and len(s) > 0 for s in val)):
                return False
        elif isinstance(spec, tuple) and len(spec) == 3 and spec[0] == "list_dict":
            _, exp_len, row_schema = spec
            if not (isinstance(val, list) and len(val) == exp_len):
                return False
            if not all(_check_exact_schema(item, row_schema) for item in val):
                return False
        else:
            return False
    return True


def _compute_self_sha256() -> str:
    h = hashlib.sha256()
    with open(os.path.abspath(__file__), "rb") as f:
        h.update(f.read())
    return h.hexdigest()


def _has_execution_structure(d: Dict[str, Any]) -> bool:
    if not isinstance(d, dict) or not _all_finite_leaves(d):
        return False

    herm_entry = {
        "exact_hermitian_zero": "bool",
        "exact_symbolic_residual_match": "bool",
        "static_nonherm_frob_norm": "float",
    }
    spin_rot_entry = {
        "gauge1_herm_diag": "bool",
        "gauge2_herm_diag": "bool",
        "gauge1_ratio_to_local_Schiff": "float",
        "gauge2_ratio_to_local_Schiff": "float",
        "boost_gauge_invariant": "bool",
        "matches_local_Schiff_both_gauges": "bool",
    }
    axial_branch_schema = {
        "N_chi": "int",
        "v_star": "float",
        "two_v_star_threshold": "float",
        "Pi_A_0": "float",
        "Pi_A_0_rel_err": "float",
        "Pi_AL_at_z1": "float",
        "Pi_AT_at_z1": "float",
        "Z_A_0_fd": "float",
        "Z_A_0_analytic": "float",
        "Z_A_0_rel_err": "float",
        "dPi_AL_dp2_0": "float",
        "curvature_mass_estimate_over_Lam": "float",
        "r0_pure_ind_Pi_AT_near_thr": "float",
        "r0_pure_ind_Pi_AL_near_thr": "float",
        "r0_pure_ind_full_eft_clean": "bool",
        "r0_max_p0_only": "float",
        "r0_max_full_eft_z1": "float",
        "f_bare_max_full_eft": "float",
        "lqg_0p2375_r0_max_full_eft": "float",
        "gamma_I_crit_r0_1_p0_only": "float",
        "r0_eq_1_survives_full_eft": "bool",
        "gamma_I_crit_r0_1_full_eft_or_zero": "float",
        "r1_g3_K_L_0": "float",
        "r1_g3_K_L_1": "float",
        "r1_g3_has_spacelike_0m_tachyon": "bool",
        "r1_g3_spacelike_0m_zero_z_or_zero": "float",
        "lqg_r1_Pi_tot_0": "float",
        "lqg_r1_killed": "bool",
        "joint_r0p40_g3_K_L_0": "float",
        "joint_r0p40_g3_K_L_1": "float",
        "joint_r0p40_g3_K_L_1_with_brane_f0": "float",
        "joint_r0p40_g3_K_T_near_thr": "float",
        "joint_r0p40_g3_full_eft_clean": "bool",
    }
    grav_branch_schema = {
        "N_chi": "int",
        "v_star": "float",
        "c2_grain_pt_num": "float",
        "c2_grain_exact": "float",
        "c2_grain_rel_err": "float",
        "c4_grain_pt_num": "float",
        "c4_grain_hk_from_raw": "float",
        "c4_grain_exact": "float",
        "c4_pt_vs_exact_rel_err": "float",
        "c4_raw_hk_vs_exact_rel_err": "float",
        "grain_exact_BV_spacelike_M_over_Lam": "float",
        "bv_h1c_z0_slope": "float",
        "bv_h1c_z0_slope_rel_err": "float",
        "bv_h1c_r0_at_z1_neg": "float",
        "bv_h1c_r0_spacelike_M_over_Lam": "float",
        "bv_h1c_r0_min_for_z1_pos": "float",
        "double_reg_corridor_gamma_I_min": "float",
        "lqg_empty_in_single_reg_bv": "bool",
        "bv_h1c_joint_r0p40_at_z1": "float",
        "bv_h1c_joint_r0p40_spacelike_M_over_Lam": "float",
        "rho2_dirac_vs_quad_rel_err": "float",
        "I_spec_grain": "float",
        "I_spec_full_tower_all6": "float",
        "kl_margin_grain_matched": "float",
        "kl_margin_h1c_full_tower": "float",
        "kl_margin_3b_joint_r0p40": "float",
        "kl_h1c_spacelike_z0p1": "float",
        "kl_h1c_spacelike_z1p0": "float",
        "kl_h1c_spacelike_z10p0": "float",
        "kl_h1c_timelike_re_q0p85": "float",
        "kl_h1c_timelike_im_q0p85": "float",
        "kl_h1c_timelike_re_q0p90": "float",
        "kl_h1c_timelike_im_q0p90": "float",
        "kl_h1c_timelike_sampled_grid_min_abs": "float",
        "kl_h1c_timelike_all_re_im_neg_q_le_0p90": "bool",
        "kl_full_tower_clean_below_Lam_g": "bool",
        "bv_single_reg_joint_r0p40_clean_below_Lam_g": "bool",
    }
    row_schema = {
        "model": "str",
        "G1_LocalLor": "str",
        "G2_DiracXi1": "str",
        "G3_NoTreeGhost": "str",
        "G4_1LoopAxial": "str",
        "G5_1LoopGravEFT": "str",
        "zero_gate_fails": "bool",
        "status": "str",
        "scope_note": "str",
    }
    full_schema = {
        "probe_version": "str",
        "script_sha256": "str",
        "elapsed_seconds": "float",
        "warnings_count": "int",
        "all_modules_executed_ok": "bool",
        "n_passed": "int",
        "n_total": "int",
        "run_valid": "bool",
        "modules": {
            "P37A": {
                "clifford_and_lorentz_base": {
                    "clifford_exact": "bool",
                    "gamma5_exact": "bool",
                    "lorentz_alg_exact": "bool",
                },
                "cand_3a1_composite_lc": {
                    "omega_lc_inhom_so31_exact": "bool",
                    "omega_lc_mu_flags_all_4": "bool",
                    "diakonov_coupled_K_pairs_total": "int",
                    "diakonov_purely_axial_dual_kinematic_J5_zero": "bool",
                },
                "dirac_symmetrized_action_and_spin_rotation": {
                    "unsym_static_adjoint_diagnostic": {
                        "full_omega_lc_xi1": herm_entry,
                        "cand_3c1_so3_only": herm_entry,
                        "cand_3a2_weitzenbock_xi0": herm_entry,
                    },
                    "unsym_trace_torsion_antiherm_exact": "bool",
                    "full_4x4_first_order_metric_identical": "bool",
                    "linearized_riemann_identically_zero": "bool",
                    "symmetrized_two_gauge_local_spin_rotation": {
                        "full_omega_lc_xi1": spin_rot_entry,
                        "cand_3c1_so3_only": spin_rot_entry,
                        "cand_3a2_weitzenbock_xi0": spin_rot_entry,
                    },
                },
                "cand_3b_cartan_palatini_holst": {
                    "irrep_constraint_rank": "int",
                    "q_tensor_subspace_dim": "int",
                    "full_24_irrep_rank": "int",
                    "R_cartan_va_exact": "bool",
                    "R_holst_va_signed_coeff": "int",
                    "R_holst_va_signed_exact": "bool",
                    "dirac_herm_axial_signed_exact": "bool",
                    "dirac_axial_gA_signed": "float",
                    "dirac_vector_torsion_decoupled": "bool",
                    "dirac_q16_torsion_max_norm": "float",
                    "cp_holst_axial_tachyonic_sign_exact": "bool",
                    "ec_holst_4fermion_exact": "bool",
                },
                "tree_ghost_controls_ym_and_3c2": {
                    "so31_ym_18x18_n_pos": "int",
                    "so31_ym_18x18_n_neg": "int",
                    "so31_ym_min_eig": "float",
                    "so31_ym_max_eig": "float",
                    "so3_compact_9x9_n_pos": "int",
                    "so3_compact_9x9_n_neg": "int",
                    "so31_F2_boost_invariant": "bool",
                    "so3_F2_boost_cosh2_exact": "bool",
                    "so3_F2_boost_ratio_at_rapidity_1p2": "float",
                    "gw_so31_lorentz_exact": "bool",
                    "gw_so3_lorentz_violating_exact": "bool",
                    "so3_static_psi_only_exact": "bool",
                    "so3_static_contact_shift_over_F2_exact": "bool",
                    "gamma_ppn_3c2_formula_exact": "bool",
                    "gamma_ppn_3c2_at_x0p1": "float",
                    "gamma_ppn_gr_limit": "float",
                },
            },
            "P37B": {
                "axial_1loop_duhamel_and_bv_identities": {
                    "DE_dag_DE_det_exact": "bool",
                    "DE_dag_DE_full_char_poly_exact": "bool",
                    "quad_div_Lam2_A2_cancels_exact": "bool",
                    "duhamel_qed_VL_zero_pointwise_s": "bool",
                    "duhamel_qed_VT_exact": "bool",
                    "duhamel_axial_AL_exact": "bool",
                    "duhamel_axial_AT_exact": "bool",
                    "bv_dirac_matches_han_willenbrock_exact": "bool",
                    "bv_proca_matches_han_willenbrock_exact": "bool",
                },
                "massless_3b_mustfail_control": {
                    "massless_K_L_const_gamma_inf": "float",
                    "massless_K_L_const_lqg": "float",
                    "massless_Pi_AT_z1_N12": "float",
                    "massless_gamma_inf_transverse_tachyon_z": "float",
                    "massless_lqg_K_T_z1_strictly_neg": "float",
                    "massless_3b_unstable_saddle_all_gamma_I": "bool",
                },
                "brane_fermion_axial_coupling_check": {
                    "f0_mass_over_Lam_g": "float",
                    "f0_slab_weight": "float",
                    "f0_Pi_AL_at_z1": "float",
                    "f0_Pi_AT_at_z1": "float",
                    "f0_Im_Pi_AT_at_q0p20": "float",
                    "leaves_longitudinal_bounds_intact": "bool",
                },
                "axial_1loop_njl_branches": {
                    "N9": axial_branch_schema,
                    "N12": axial_branch_schema,
                },
                "raw_spectral_heat_kernel_a2": {
                    "dirac_S4_a0": "float",
                    "dirac_S4_a1_over_R": "float",
                    "dirac_c_C": "float",
                    "dirac_c_R": "float",
                    "dirac_c_E": "float",
                    "conformal_scalar_S4_a0": "float",
                    "conformal_scalar_S4_a1": "float",
                    "conformal_scalar_c_C": "float",
                    "conformal_scalar_c_R": "float",
                    "conformal_scalar_c_E": "float",
                    "dirac_vs_scalar_cC_ratio": "float",
                    "overdetermined_fit_max_resid": "float",
                    "two_grid_max_diff": "float",
                    "tt_eucl_eh_quarter_exact": "bool",
                    "tt_eucl_c2_unit_exact": "bool",
                },
                "geo3_full_tower_meta": {
                    "p26_c_ph_slab_mirror": "float",
                    "p26_c_f1_slab_mirror": "float",
                    "p26_slab_mirror_max_rel_err": "float",
                    "n_subcutoff_photon_modes_incl_zero": "int",
                    "n_subcutoff_fermion_modes": "int",
                    "k_ph0_weighted": "float",
                    "I_spec_ph_kk_all4": "float",
                    "I_spec_f0_slab": "float",
                    "proca_onshell_polsum_max_rel_err": "float",
                    "max_quad_abs_err": "float",
                },
                "graviton_1loop_tt_branches": {
                    "N9": grav_branch_schema,
                    "N12": grav_branch_schema,
                },
                "bare_stelle_c2_mustfail_control": {
                    "euclidean_action_sign_note": "str",
                    "alpha_W_bare_eucl_pos": "float",
                    "timelike_ghost_p2_over_Lam2": "float",
                    "M_stelle_over_Lam_g": "float",
                    "M_stelle_rel_err": "float",
                    "dGamma_dp2_at_pole_fd": "float",
                    "dGamma_dp2_at_pole_exact": "float",
                    "propagator_residue_1_over_Gamma": "float",
                    "propagator_residue_exact": "float",
                    "propagator_residue_rel_err": "float",
                    "has_real_timelike_spin2_ghost": "bool",
                },
            },
            "P37C": {
                "matrix_rows": ("list_dict", 9, row_schema),
                "n_models_tested": "int",
                "n_viable_eft": "int",
                "n_killed_scoped": "int",
                "viable_eft_names": "list_str",
                "killed_scoped_names": "list_str",
                "gap2b_eft_audit_passed": "bool",
                "open_uv_and_gap3_scope_note": "str",
            },
        },
    }

    if not _check_exact_schema(d, full_schema):
        return False
    if d["probe_version"] != PROBE_VERSION:
        return False
    if d["script_sha256"] != _compute_self_sha256():
        return False
    if float(d["elapsed_seconds"]) < 0.0:
        return False
    if d["n_total"] != 3:
        return False
    return True


def validate_results(d: Dict[str, Any]) -> Tuple[bool, int, int]:
    if not _has_execution_structure(d):
        return False, 0, 3
    if d["all_modules_executed_ok"] is not True or d["warnings_count"] != 0:
        return False, 0, 3
    mods = d["modules"]
    ok_a = _check_p37a(mods["P37A"])
    ok_b = _check_p37b(mods["P37B"])
    ok_c = _check_p37c(mods["P37C"], mods["P37A"], mods["P37B"]) if (ok_a and ok_b) else False
    n_pass = int(ok_a) + int(ok_b) + int(ok_c)
    valid = bool(ok_a and ok_b and ok_c and d["n_passed"] == n_pass and d["run_valid"] is True)
    return valid, n_pass, 3


def _format_stdout(d: Dict[str, Any]) -> str:
    mods = d["modules"]
    a = mods["P37A"]
    b = mods["P37B"]
    c = mods["P37C"]
    dh = a["dirac_symmetrized_action_and_spin_rotation"]
    sh = dh["unsym_static_adjoint_diagnostic"]
    lt = dh["symmetrized_two_gauge_local_spin_rotation"]
    c3b = a["cand_3b_cartan_palatini_holst"]
    tg = a["tree_ghost_controls_ym_and_3c2"]
    hk = b["raw_spectral_heat_kernel_a2"]
    meta = b["geo3_full_tower_meta"]
    bf = b["brane_fermion_axial_coupling_check"]
    st = b["bare_stelle_c2_mustfail_control"]

    lines: List[str] = [
        "========================================================================",
        f"PROBE 37 ({d['probe_version']}) — GAP 2B: SO(3,1) SPIN-CONNECTION LINK & 1-LOOP GHOSTS",
        f"SCRIPT_SHA256 : {d['script_sha256']}",
        f"ELAPSED_SEC   : {d['elapsed_seconds']:.3f}",
        f"WARNINGS      : {d['warnings_count']}",
        f"MODULES_PASS  : {d['n_passed']}/{d['n_total']}",
        f"RUN_VALID     : {d['run_valid']}",
        "========================================================================",
        "",
        "[P37A] Symbolic Local SO(3,1), Symmetrized Dirac Action, Local Spin-Rotation & Tree Controls",
        f"  3A-1 omega_LC[e] exact inhomogeneous SO(3,1) (all 4 mu) : {a['cand_3a1_composite_lc']['omega_lc_inhom_so31_exact']}",
        f"  Unsym. trace torsion i g^mu Om_mu(V)=+(i/2) V_mu g^mu   : {dh['unsym_trace_torsion_antiherm_exact']} (why symmetrized Dirac is used for G2 & G4)",
        f"  Unsym. static adjoint diagnostic (N'=0.3, a'=-0.1): LC={sh['full_omega_lc_xi1']['static_nonherm_frob_norm']:.2e}, 3C-1={sh['cand_3c1_so3_only']['static_nonherm_frob_norm']:.4f}, 3A-2={sh['cand_3a2_weitzenbock_xi0']['static_nonherm_frob_norm']:.4f}",
        f"  Symmetrized Two-Gauge Flat-Curvature Local Spin-Rotation (4x4 g^(1) equal={dh['full_4x4_first_order_metric_identical']}, R^(1)==0={dh['linearized_riemann_identically_zero']}):",
        f"    FULL omega_LC (xi=1) : {lt['full_omega_lc_xi1']['gauge1_ratio_to_local_Schiff']:.4f}x / {lt['full_omega_lc_xi1']['gauge2_ratio_to_local_Schiff']:.4f}x",
        f"    3C-1 SO(3) ONLY      : {lt['cand_3c1_so3_only']['gauge1_ratio_to_local_Schiff']:.4f}x / {lt['cand_3c1_so3_only']['gauge2_ratio_to_local_Schiff']:.4f}x",
        f"    3A-2 Weitzenbock     : {lt['cand_3a2_weitzenbock_xi0']['gauge1_ratio_to_local_Schiff']:.4f}x / {lt['cand_3a2_weitzenbock_xi0']['gauge2_ratio_to_local_Schiff']:.4f}x",
        f"  3B Signed Orientation (eps_0123=+1): rank={c3b['full_24_irrep_rank']}, R_Holst=+{c3b['R_holst_va_signed_coeff']} V.A, g_A={c3b['dirac_axial_gA_signed']:+.2f}, max||M(q16)||={c3b['dirac_q16_torsion_max_norm']:.2e}",
        f"  3B CP+Holst axial tachyonic sign +3 M0^2(1+1/gamma_I^2) A^2 exact : {c3b['cp_holst_axial_tachyonic_sign_exact']}",
        f"  Tree Unconstrained YM Hessians: SO(3,1) = ({tg['so31_ym_18x18_n_pos']}+, {tg['so31_ym_18x18_n_neg']}-), SO(3) = ({tg['so3_compact_9x9_n_pos']}+, {tg['so3_compact_9x9_n_neg']}-)",
        f"  3C-2 Fixed SO(3) Projector: boost ratio (eta_b=1.2)={tg['so3_F2_boost_ratio_at_rapidity_1p2']:.6f} (cosh^2={tg['so3_F2_boost_cosh2_exact']}), contact shift Phi-Psi=c_R rho/F^2 (F=M_Pl^2) exact={tg['so3_static_contact_shift_over_F2_exact']}",
        "",
        "[P37B] 1-Loop Quantum Audit (Direct Duhamel Axial + Single-Regulator Full-Tower BV vs KL TT)",
        f"  D_E^dag D_E char poly={b['axial_1loop_duhamel_and_bv_identities']['DE_dag_DE_full_char_poly_exact']}, Lam_g^2 A^2 cancels={b['axial_1loop_duhamel_and_bv_identities']['quad_div_Lam2_A2_cancels_exact']}, Duhamel VL==0={b['axial_1loop_duhamel_and_bv_identities']['duhamel_qed_VL_zero_pointwise_s']}",
        f"  BV vs Han-Willenbrock exact: Dirac={b['axial_1loop_duhamel_and_bv_identities']['bv_dirac_matches_han_willenbrock_exact']}, Proca={b['axial_1loop_duhamel_and_bv_identities']['bv_proca_matches_han_willenbrock_exact']} (polsum_err={meta['proca_onshell_polsum_max_rel_err']:.2e})",
        f"  Probe 26 Geo-3 Tower Mirror (320 ph + 121 f): c_ph={meta['p26_c_ph_slab_mirror']:.6f}, c_f1={meta['p26_c_f1_slab_mirror']:.6f} (max_rel_err={meta['p26_slab_mirror_max_rel_err']:.2e}); sub-cutoff diag modes={meta['n_subcutoff_photon_modes_incl_zero']}ph+{meta['n_subcutoff_fermion_modes']}f",
        f"  Brane f[0] Universal Axial Check (m={bf['f0_mass_over_Lam_g']:.5f}): dPi_AL(1)={bf['f0_Pi_AL_at_z1']:.2e}, Im Pi_AT(q=0.20)={bf['f0_Im_Pi_AT_at_q0p20']:+.4e}, intact={bf['leaves_longitudinal_bounds_intact']}",
        f"  Massless 3B MUST-FAIL: K_L=-B<0 saddle ({b['massless_3b_mustfail_control']['massless_K_L_const_gamma_inf']:+.6f}), K_T(z)=0 at z={b['massless_3b_mustfail_control']['massless_gamma_inf_transverse_tachyon_z']:.5f} (gI=inf), K_T(1)={b['massless_3b_mustfail_control']['massless_lqg_K_T_z1_strictly_neg']:+.4f} (LQG)",
    ]
    for bk in ("N9", "N12"):
        ab = b["axial_1loop_njl_branches"][bk]
        gb = b["graviton_1loop_tt_branches"][bk]
        lines.append(
            f"  {bk} Axial: Pi_L(1)={ab['Pi_AL_at_z1']:.5f}, r0_max(EFT)={ab['r0_max_full_eft_z1']:.4f}, LQG r0<{ab['lqg_0p2375_r0_max_full_eft']:.5f}, "
            f"joint(0.40,3) K_L(1)={ab['joint_r0p40_g3_K_L_1']:+.5f} (+f0:{ab['joint_r0p40_g3_K_L_1_with_brane_f0']:+.5f})"
        )
        lines.append(
            f"  {bk} TT   : BV_r0=0 M_zero={gb['bv_h1c_r0_spacelike_M_over_Lam']:.4f} Lam_g (needs r0>{gb['bv_h1c_r0_min_for_z1_pos']:.4f}; corridor |gI|>{gb['double_reg_corridor_gamma_I_min']:.4f}, LQG_empty={gb['lqg_empty_in_single_reg_bv']}), "
            f"BV_r0=0.40 M_zero={gb['bv_h1c_joint_r0p40_spacelike_M_over_Lam']:.4f} Lam_g, KL_all6={gb['kl_margin_h1c_full_tower']:.3f}x"
        )
    lines.append(
        f"  Numerical Spectral a_2 (2-grid diff={hk['two_grid_max_diff']:.2e}, fit_res={hk['overdetermined_fit_max_resid']:.2e}, max_quad_err={meta['max_quad_abs_err']:.2e}): "
        f"Dirac=({hk['dirac_c_C']:+.6f},{hk['dirac_c_R']:+.6f},{hk['dirac_c_E']:+.6f}), ConfSc=({hk['conformal_scalar_c_C']:+.6f},{hk['conformal_scalar_c_R']:+.6f},{hk['conformal_scalar_c_E']:+.6f})"
    )
    lines.append(
        f"  Bare Stelle Euclidean +alpha_W C^2 MUST-FAIL: M_Stelle={st['M_stelle_over_Lam_g']:.4f} Lam_g, "
        f"Gamma'={st['dGamma_dp2_at_pole_fd']:+.6e}, Res(1/Gamma)={st['propagator_residue_1_over_Gamma']:+.4f} (exact {st['propagator_residue_exact']:+.4f}), ghost={st['has_real_timelike_spin2_ghost']}"
    )
    lines.extend([
        "",
        "[P37C] Honest 9-Model x 5-Gate Hardware Verdict Matrix (EFT < Lam_g)",
        "  Model                          | G1_Lor | G2_Xi1 | G3_TrGh | G4_1LAx | G5_1LGr | Status",
        "  -------------------------------+--------+--------+---------+---------+---------+------------------------",
    ])
    short_map = {
        "PASS": "PASS",
        "FAIL": "FAIL",
        "CONDITIONAL_PASS": "COND",
        "INAPPLICABLE": "N/A",
        "UNTESTED_PREEMPTED": "PREEMPT",
    }
    for r in c["matrix_rows"]:
        g_str = " | ".join(
            f"{short_map[r[k]]:^{w}s}"
            for k, w in (
                ("G1_LocalLor", 6),
                ("G2_DiracXi1", 6),
                ("G3_NoTreeGhost", 7),
                ("G4_1LoopAxial", 7),
                ("G5_1LoopGravEFT", 7),
            )
        )
        lines.append(f"  {r['model']:30s} | {g_str} | {r['status']}")
    lines.extend([
        "",
        f"  VIABLE EFT PREPARATIONS: {c['n_viable_eft']}/{c['n_models_tested']} ({c['viable_eft_names']}); KILLED SCOPED: {c['n_killed_scoped']}",
        f"  GAP 2B EFT AUDIT PASSED (IDENTITY-VERIFIED): {c['gap2b_eft_audit_passed']}",
        "========================================================================",
    ])
    return "\n".join(lines) + "\n"


def run_probe(write_outputs: bool = True) -> Dict[str, Any]:
    t0 = time.perf_counter()
    with warnings.catch_warnings(record=True) as wrec:
        warnings.simplefilter("always")
        p37a = _run_p37a_algebraic_so31_dirac_and_tree_ghosts()
        p37b = _run_p37b_1loop_axial_and_graviton_ghost_audit()
        p37c = _run_p37c_coupled_mechanism_matrix(p37a, p37b)

        elapsed = float(time.perf_counter() - t0)
        ok_a = _check_p37a(p37a)
        ok_b = _check_p37b(p37b)
        ok_c = _check_p37c(p37c, p37a, p37b) if (ok_a and ok_b) else False
        n_pass = int(ok_a) + int(ok_b) + int(ok_c)

        payload: Dict[str, Any] = {
            "probe_version": PROBE_VERSION,
            "script_sha256": _compute_self_sha256(),
            "elapsed_seconds": elapsed,
            "warnings_count": int(len(wrec)),
            "all_modules_executed_ok": True,
            "n_passed": n_pass,
            "n_total": 3,
            "run_valid": bool(ok_a and ok_b and ok_c and len(wrec) == 0),
            "modules": {
                "P37A": p37a,
                "P37B": p37b,
                "P37C": p37c,
            },
        }
        final_ok, final_n_pass, final_n_tot = validate_results(payload)
        payload["warnings_count"] = int(len(wrec))
        if len(wrec) != 0:
            final_ok = False
        payload["n_passed"] = final_n_pass
        payload["n_total"] = final_n_tot
        payload["run_valid"] = bool(final_ok)

    report_txt = _format_stdout(payload)
    if write_outputs:
        os.makedirs(RESULTS_DIR, exist_ok=True)
        with open(JSON_OUT, "w", encoding="utf-8") as fj:
            json.dump(payload, fj, indent=2, sort_keys=False)
            fj.write("\n")
        with open(STDOUT_OUT, "w", encoding="utf-8") as fs:
            fs.write(report_txt)

    sys.stdout.write(report_txt)
    return payload


if __name__ == "__main__":
    res = run_probe(write_outputs=True)
    sys.exit(0 if res.get("run_valid") is True else 1)
