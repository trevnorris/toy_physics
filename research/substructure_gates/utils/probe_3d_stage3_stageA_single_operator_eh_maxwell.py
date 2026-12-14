#!/usr/bin/env python3
"""
Probe 49 (Stage A -- probe49_v2): Unified Single-Operator Sub-Cutoff Continuum
Limit for 5D Einstein-Hilbert Gravity, Multiplet Maxwell Electrodynamics, and
Equal-DOF Coleman-Weinberg Slab Stability.

Tests whether a single SO(5)-disordered minimal-length proper-time continuum
operator (regulator rho(s) = exp(-a^2 / s), zero kernel mixing) acting on the
n_s = 2 n_f grain multiplet (1 5D Dirac fermion + 2 minimally coupled complex
scalars) simultaneously reproduces, within the certified sub-cutoff effective
field theory domain (|z| <= R_disk and below the continuum UV breakdown scales):
  1. Full 5D Barnes-Rivers spin-2, spin-1, spin-0, and mixed scalar-longitudinal
     gravitational vacuum polarization with exact flat-space diffeomorphism Ward
     identities, positive 5D Planck stiffness M_5^3 > 0, exact 5D Einstein-
     Hilbert +1 : -3 ratio, and certified zero-free spin-2 and spin-0 inverse
     propagators on the tested sub-cutoff complex disks and entire spacelike
     axis z >= 0 (with explicit tracking of the healthy positive-residue
     subthreshold Starobinsky-like scalaron for x_0 > x_{0,crit} and of the
     far-UV first-sheet complex-conjugate spin-0 poles at sqrt(|z|) ~ 10 Lambda);
  2. Full multiplet 5D Maxwell vacuum polarization on the exact same operator
     with exact U(1) Ward identity, positive Z_EM > 0, certified zero-free
     photon propagator on the tested sub-cutoff disks and z >= 0, positive
     weak-field O(F^4) Euler-Heisenberg coefficients (subluminal O(B_0^2)
     velocity shift dv = -c_{F,G} B_0^2 / Z_EM), exact core zero birefringence
     (c_G / c_F = 1 at sigma = 0), shared lightcone c_GW = c_gamma = c, and
     explicit Lorentzian branch-cut spectral density Im Pi_EM(-Q - i0) proving
     positivity up to Q_unit = 4 x_0 + j_{1,1}^2 and exposing the sign reversal
     above Q_unit as the UV boundary of the continuum proper-time proxy;
  3. Bounded 5D Coleman-Weinberg triple-well slab potential from the exact same
     operator and exact 4-vs-4 DOF loop weights (c_b_rel = 1.0) with two
     disclosed bare counterterms (c_2, c_4), proven globally non-negative on
     [0, inf) via the exact analytical convexity identity V(u) = u [G(u) - G(xb)
     - G'(xb)(u - xb)] with G''(u) > 0, plus secondary interval verification;
  4. Discrimination across 6 paired controls evaluated through the same unified
     pipeline (4 physical-parameter controls + 1 injected-pole detector control
     + 1 large-z local-Taylor extrapolation control).

Scope note:
  The weight rho(s) = exp(-a^2 / s) is a continuum minimal-length proper-time
  proxy whose per-species regulated heat trace tends to 0 as s -> 0+ (unlike a
  finite discrete graph, whose trace tends to its state count). Its Lorentzian
  cut sign reversal above Q_unit ~ 15.7 Lambda^2 and far-UV complex spin-0 poles
  at sqrt(|z|) ~ 10.1 Lambda bound its domain of validity to the sub-cutoff EFT
  regime; explicit finite Hermitian grain graphs are addressed in Stage B.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import pathlib
import sys
import time
from typing import Any

import numpy as np
import scipy.integrate as spi
import scipy.optimize as spo
import scipy.special as sps
import sympy as sp

SCHEMA_VERSION = "probe49_v2"
REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
RESULTS_DIR = REPO_ROOT / "research" / "substructure_gates" / "results"
JSON_OUT = RESULTS_DIR / "probe49_3d_stage3_stageA_single_operator_eh_maxwell_results.json"
STDOUT_OUT = RESULTS_DIR / "probe49_3d_stage3_stageA_single_operator_eh_maxwell_stdout.txt"

# Endpoint- and midpoint-cusp-resolving quadrature on w = 1 - 2 xi in [0, 1]
# via w = sin^2(theta), theta in [0, pi/2], dw = 2 sin(theta) cos(theta) dtheta.
# Quadratic clustering at both w=0 (threshold cusp xi=1/2) and w=1 (large-z layer).
def _build_sin2_quadrature(n_nodes: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_nodes)
    th = 0.25 * np.pi * (gl_x + 1.0)
    dth = 0.25 * np.pi * gl_w
    w = np.sin(th) ** 2
    dw = dth * 2.0 * np.sin(th) * np.cos(th)
    u = 0.25 * (1.0 - w ** 2)
    w2 = w ** 2
    return w, dw, u, w2


W_PTS, DW_WTS, U_PTS, W2_PTS = _build_sin2_quadrature(128)
W_PTS_REF, DW_WTS_REF, U_PTS_REF, W2_PTS_REF = _build_sin2_quadrature(256)

# Tolerances and domains
TOL_WARD = 1e-12
TOL_RATIO = 1e-12
TOL_QUAD = 1e-11
TOL_WINDING_INT = 1e-5
TOL_CHORD_CERT = 0.25
TOL_GW170817 = 1e-15
Z_SPACELIKE_MAX = 20.0
Z_SPACELIKE_ASYMP = 1000.0


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: pathlib.Path) -> str:
    return _sha256_bytes(path.read_bytes())


def _canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


# ==============================================================================
# EXACT 5D MINIMAL-LENGTH PROPER-TIME INTEGRALS J_p(x) = int_0^inf s^{-p} e^{-1/s - s x} ds
# ==============================================================================
def j72(x: Any) -> Any:
    sx = np.sqrt(x)
    return np.sqrt(np.pi) * np.exp(-2.0 * sx) * (0.75 + 1.5 * sx + x)


def j52(x: Any) -> Any:
    sx = np.sqrt(x)
    return np.sqrt(np.pi) * np.exp(-2.0 * sx) * (0.5 + sx)


def j32(x: Any) -> Any:
    sx = np.sqrt(x)
    return np.sqrt(np.pi) * np.exp(-2.0 * sx)


def j12(x: Any) -> Any:
    sx = np.sqrt(x)
    return np.sqrt(np.pi) * np.exp(-2.0 * sx) / sx


def jm12(x: Any) -> Any:
    sx = np.sqrt(x)
    return np.sqrt(np.pi) * np.exp(-2.0 * sx) * (1.0 / x + 0.5 / (x * sx))


# ==============================================================================
# FAST SYMBOLIC O(eps^2) POLYNOMIAL TUPLE HELPERS FOR EXACT DUHAMEL EXPANSIONS
# ==============================================================================
def _t_add(a: tuple[Any, Any, Any], b: tuple[Any, Any, Any]) -> tuple[Any, Any, Any]:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def _t_sub(a: tuple[Any, Any, Any], b: tuple[Any, Any, Any]) -> tuple[Any, Any, Any]:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _t_mul(a: tuple[Any, Any, Any], b: tuple[Any, Any, Any]) -> tuple[Any, Any, Any]:
    return (
        a[0] * b[0],
        a[0] * b[1] + a[1] * b[0],
        a[0] * b[2] + a[1] * b[1] + a[2] * b[0],
    )


def _t_mat_mul(
    A: tuple[sp.Matrix, sp.Matrix, sp.Matrix],
    B: tuple[sp.Matrix, sp.Matrix, sp.Matrix],
) -> tuple[sp.Matrix, sp.Matrix, sp.Matrix]:
    return (
        A[0] * B[0],
        A[0] * B[1] + A[1] * B[0],
        A[0] * B[2] + A[1] * B[1] + A[2] * B[0],
    )


def _t_mat_add(
    A: tuple[sp.Matrix, sp.Matrix, sp.Matrix],
    B: tuple[sp.Matrix, sp.Matrix, sp.Matrix],
) -> tuple[sp.Matrix, sp.Matrix, sp.Matrix]:
    return (A[0] + B[0], A[1] + B[1], A[2] + B[2])


def _t_scalar_mat_mul(
    s_t: tuple[Any, Any, Any],
    M_t: tuple[sp.Matrix, sp.Matrix, sp.Matrix],
) -> tuple[sp.Matrix, sp.Matrix, sp.Matrix]:
    return (
        s_t[0] * M_t[0],
        s_t[0] * M_t[1] + s_t[1] * M_t[0],
        s_t[0] * M_t[2] + s_t[1] * M_t[1] + s_t[2] * M_t[0],
    )


# ==============================================================================
# P49A: 6 EXACT SYMPY FIRST-PRINCIPLES DERIVATIONS
# ==============================================================================
def run_p49a_sympy_proofs() -> dict[str, Any]:
    d = 5
    q0 = sp.Symbol("q0", positive=True)
    s_sym, t_sym, xi_sym, x_sym = sp.symbols("s t xi x", positive=True)
    xi_R = sp.Symbol("xi_R", real=True)
    f_sym = sp.Symbol("f")

    # --------------------------------------------------------------------------
    # P1: 5D Barnes-Rivers projectors and raw 5D Christoffel linearization
    # --------------------------------------------------------------------------
    q_vec = [q0, sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.Integer(0)]
    delta = lambda i, j: sp.Integer(1) if i == j else sp.Integer(0)
    theta = lambda i, j: delta(i, j) - q_vec[i] * q_vec[j] / q0 ** 2
    omega = lambda i, j: q_vec[i] * q_vec[j] / q0 ** 2
    idx25 = [(i, j) for i in range(d) for j in range(d)]

    def _mat(fn: Any) -> sp.Matrix:
        return sp.Matrix([[fn(i, j, k, l) for (k, l) in idx25] for (i, j) in idx25])

    M_sym = _mat(lambda i, j, k, l: sp.Rational(1, 2) * (delta(i, k) * delta(j, l) + delta(i, l) * delta(j, k)))
    M_P2 = _mat(
        lambda i, j, k, l: sp.Rational(1, 2) * (theta(i, k) * theta(j, l) + theta(i, l) * theta(j, k))
        - sp.Rational(1, d - 1) * theta(i, j) * theta(k, l)
    )
    M_P1 = _mat(
        lambda i, j, k, l: sp.Rational(1, 2)
        * (
            theta(i, k) * omega(j, l)
            + theta(i, l) * omega(j, k)
            + theta(j, k) * omega(i, l)
            + theta(j, l) * omega(i, k)
        )
    )
    M_P0s = _mat(lambda i, j, k, l: sp.Rational(1, d - 1) * theta(i, j) * theta(k, l))
    M_P0w = _mat(lambda i, j, k, l: omega(i, j) * omega(k, l))

    br_complete = (M_P2 + M_P1 + M_P0s + M_P0w - M_sym).is_zero_matrix
    br_idemp = (
        (M_P2 * M_P2 - M_P2).is_zero_matrix
        and (M_P1 * M_P1 - M_P1).is_zero_matrix
        and (M_P0s * M_P0s - M_P0s).is_zero_matrix
        and (M_P0w * M_P0w - M_P0w).is_zero_matrix
    )
    br_ortho = (
        (M_P2 * M_P1).is_zero_matrix
        and (M_P2 * M_P0s).is_zero_matrix
        and (M_P2 * M_P0w).is_zero_matrix
        and (M_P1 * M_P0s).is_zero_matrix
        and (M_P1 * M_P0w).is_zero_matrix
        and (M_P0s * M_P0w).is_zero_matrix
    )
    br_traces = [int(M_P2.trace()), int(M_P1.trace()), int(M_P0s.trace()), int(M_P0w.trace())]
    br_traces_ok = br_traces == [9, 4, 1, 1]

    ward_P2_zero = True
    ward_P0s_zero = True
    for nu in range(d):
        for col_idx in range(25):
            s2 = sum(q_vec[mu] * M_P2[mu * d + nu, col_idx] for mu in range(d))
            s0 = sum(q_vec[mu] * M_P0s[mu * d + nu, col_idx] for mu in range(d))
            if sp.simplify(s2) != 0:
                ward_P2_zero = False
            if sp.simplify(s0) != 0:
                ward_P0s_zero = False

    Hsym: dict[tuple[int, int], sp.Symbol] = {}
    for i in range(d):
        for j in range(i, d):
            sym_ij = sp.Symbol(f"h{i}{j}", real=True)
            Hsym[(i, j)] = sym_ij
            Hsym[(j, i)] = sym_ij
    Hmat = sp.Matrix([[Hsym[(i, j)] for j in range(d)] for i in range(d)])
    H2mat = Hmat * Hmat
    trH = Hmat.trace()
    trH2 = H2mat.trace()
    all_h_syms = sorted(set(Hsym.values()), key=lambda z: z.name)

    S_tr = sp.Symbol("S_tr", real=True)
    C_tr = sp.Symbol("C_tr", real=True)

    def _d0_trig(expr: Any) -> Any:
        return sp.diff(expr, S_tr) * q0 * C_tr - sp.diff(expr, C_tr) * q0 * S_tr

    def _avg_trig(expr: Any) -> Any:
        e = sp.expand(expr)
        p = sp.Poly(e, S_tr, C_tr)
        out = sp.Integer(0)
        for (ps, pc), coeff in p.terms():
            if (ps == 2 and pc == 0) or (ps == 0 and pc == 2):
                out += sp.Rational(1, 2) * coeff
            elif ps == 0 and pc == 0:
                out += coeff
        return sp.expand(out)

    ginv_t = (sp.eye(d), -S_tr * Hmat, S_tr ** 2 * H2mat)
    sqrtg_t = (
        sp.Integer(1),
        sp.Rational(1, 2) * S_tr * trH,
        S_tr ** 2 * (sp.Rational(1, 8) * trH ** 2 - sp.Rational(1, 4) * trH2),
    )

    def _dg1(m: int, n: int, s_i: int) -> Any:
        return q0 * C_tr * Hmat[n, s_i] if m == 0 else sp.Integer(0)

    Gam: dict[tuple[int, int, int], tuple[Any, Any, Any]] = {}
    for r in range(d):
        for m in range(d):
            for n in range(d):
                g1 = sp.Rational(1, 2) * (_dg1(m, n, r) + _dg1(n, m, r) - _dg1(r, m, n))
                g2 = sp.Integer(0)
                for a_i in range(d):
                    if ginv_t[1][r, a_i] != 0:
                        g2 += sp.Rational(1, 2) * ginv_t[1][r, a_i] * (_dg1(m, n, a_i) + _dg1(n, m, a_i) - _dg1(a_i, m, n))
                Gam[(r, m, n)] = (sp.Integer(0), sp.expand(g1), sp.expand(g2))

    Rmn: dict[tuple[int, int], tuple[Any, Any, Any]] = {}
    for m in range(d):
        for n in range(d):
            r1 = sp.Integer(0)
            r2 = sp.Integer(0)
            for r in range(d):
                if r == 0:
                    r1 += _d0_trig(Gam[(r, n, m)][1])
                    r2 += _d0_trig(Gam[(r, n, m)][2])
                if n == 0:
                    r1 -= _d0_trig(Gam[(r, r, m)][1])
                    r2 -= _d0_trig(Gam[(r, r, m)][2])
                for l in range(d):
                    r2 += Gam[(r, r, l)][1] * Gam[(l, n, m)][1] - Gam[(r, n, l)][1] * Gam[(l, r, m)][1]
            Rmn[(m, n)] = (sp.Integer(0), sp.expand(r1), sp.expand(r2))

    R1 = sp.Integer(0)
    R2 = sp.Integer(0)
    for m in range(d):
        R1 += Rmn[(m, m)][1]
        R2 += Rmn[(m, m)][2]
        for n in range(d):
            R2 += ginv_t[1][m, n] * Rmn[(m, n)][1]
    Rscal_t = (sp.Integer(0), sp.expand(R1), sp.expand(R2))

    sqrtg_R_c2 = _t_mul(sqrtg_t, Rscal_t)[2]
    Rmn_sq_c2 = sum(Rmn[(m, n)][1] ** 2 for m in range(d) for n in range(d))
    R_sq_c2 = Rscal_t[1] ** 2
    Rriem_sq_c2 = sp.Integer(0)
    for r in range(d):
        for s_i in range(d):
            for m in range(d):
                for n in range(d):
                    dm = _d0_trig(Gam[(r, n, s_i)][1]) if m == 0 else sp.Integer(0)
                    dn = _d0_trig(Gam[(r, m, s_i)][1]) if n == 0 else sp.Integer(0)
                    diff_mn = dm - dn
                    if diff_mn != 0:
                        Rriem_sq_c2 += diff_mn ** 2

    Hvec = sp.Matrix([Hsym[(i, j)] for (i, j) in idx25])
    Q_P2 = sp.expand((Hvec.T * M_P2 * Hvec)[0])
    Q_P1 = sp.expand((Hvec.T * M_P1 * Hvec)[0])
    Q_P0s = sp.expand((Hvec.T * M_P0s * Hvec)[0])
    Q_P0w = sp.expand((Hvec.T * M_P0w * Hvec)[0])

    def _proj_quad(c2_expr: Any) -> dict[str, Any]:
        L_int = sp.expand(2 * _avg_trig(c2_expr))
        c2, c1, c0s, c0w = sp.symbols("c2 c1 c0s c0w")
        diff = sp.expand(L_int - (c2 * Q_P2 + c1 * Q_P1 + c0s * Q_P0s + c0w * Q_P0w))
        poly = sp.Poly(diff, all_h_syms)
        sol = sp.solve(poly.coeffs(), [c2, c1, c0s, c0w])
        return {"c2": sp.simplify(sol[c2]), "c1": sp.simplify(sol[c1]), "c0s": sp.simplify(sol[c0s]), "c0w": sp.simplify(sol[c0w])}

    proj_EH = _proj_quad(-sp.Rational(1, 2) * sqrtg_R_c2)
    proj_Rmn2 = _proj_quad(Rmn_sq_c2)
    proj_R2 = _proj_quad(R_sq_c2)
    proj_Riem2 = _proj_quad(Rriem_sq_c2)
    proj_GB = _proj_quad(Rriem_sq_c2 - 4 * Rmn_sq_c2 + R_sq_c2)
    proj_Weyl2 = _proj_quad(Rriem_sq_c2 - sp.Rational(4, 3) * Rmn_sq_c2 + sp.Rational(1, 6) * R_sq_c2)

    p1_ok = bool(
        br_complete
        and br_idemp
        and br_ortho
        and br_traces_ok
        and ward_P2_zero
        and ward_P0s_zero
        and proj_EH == {"c2": q0 ** 2 / 8, "c1": 0, "c0s": -3 * q0 ** 2 / 8, "c0w": 0}
        and proj_Rmn2 == {"c2": q0 ** 4 / 4, "c1": 0, "c0s": 5 * q0 ** 4 / 4, "c0w": 0}
        and proj_R2 == {"c2": 0, "c1": 0, "c0s": 4 * q0 ** 4, "c0w": 0}
        and proj_Riem2 == {"c2": q0 ** 4, "c1": 0, "c0s": q0 ** 4, "c0w": 0}
        and proj_GB == {"c2": 0, "c1": 0, "c0s": 0, "c0w": 0}
        and proj_Weyl2 == {"c2": 2 * q0 ** 4 / 3, "c1": 0, "c0s": 0, "c0w": 0}
    )

    # --------------------------------------------------------------------------
    # P2: Exact 5D minimal-length Bessel proper-time ladder J_p(x)
    # --------------------------------------------------------------------------
    sx = sp.sqrt(x_sym)
    J72_s = sp.sqrt(sp.pi) * sp.exp(-2 * sx) * (sp.Rational(3, 4) + sp.Rational(3, 2) * sx + x_sym)
    J52_s = sp.sqrt(sp.pi) * sp.exp(-2 * sx) * (sp.Rational(1, 2) + sx)
    J32_s = sp.sqrt(sp.pi) * sp.exp(-2 * sx)
    J12_s = sp.sqrt(sp.pi) * sp.exp(-2 * sx) / sx
    Jm12_s = sp.sqrt(sp.pi) * sp.exp(-2 * sx) * (1 / x_sym + sp.Rational(1, 2) / (x_sym * sx))

    u_sub = sp.Symbol("u_sub", positive=True)
    v_sub = sp.Symbol("v_sub", real=True)
    exp_complete_sq = sp.simplify((1 / (u_sub ** (-2)) + (u_sub ** (-2)) * x_sym) - ((u_sub - sx / u_sub) ** 2 + 2 * sx)) == 0
    u_of_v = (v_sub + sp.sqrt(v_sub ** 2 + 4 * sx)) / 2
    inv_map_ok = sp.simplify((u_of_v - sx / u_of_v) - v_sub) == 0
    dudv = sp.diff(u_of_v, v_sub)
    even_jacobian_ok = sp.simplify(dudv + dudv.subs(v_sub, -v_sub) - 1) == 0
    gauss_int = sp.integrate(sp.exp(-v_sub ** 2), (v_sub, -sp.oo, sp.oo))
    j32_direct_ok = bool(
        exp_complete_sq
        and inv_map_ok
        and even_jacobian_ok
        and sp.simplify(gauss_int * sp.exp(-2 * sx) - J32_s) == 0
    )
    ladder_ok = (
        sp.simplify(sp.diff(J72_s, x_sym) + J52_s) == 0
        and sp.simplify(sp.diff(J52_s, x_sym) + J32_s) == 0
        and sp.simplify(sp.diff(J32_s, x_sym) + J12_s) == 0
        and sp.simplify(sp.diff(J12_s, x_sym) + Jm12_s) == 0
    )
    bessel_ode_ok = sp.simplify(x_sym * sp.diff(J32_s, x_sym, 2) + sp.Rational(1, 2) * sp.diff(J32_s, x_sym) - J32_s) == 0
    bdy_ok = (
        sp.simplify(J72_s.subs(x_sym, 0) - sp.gamma(sp.Rational(5, 2))) == 0
        and sp.simplify(J52_s.subs(x_sym, 0) - sp.gamma(sp.Rational(3, 2))) == 0
        and sp.simplify(J32_s.subs(x_sym, 0) - sp.gamma(sp.Rational(1, 2))) == 0
    )
    p2_ok = bool(j32_direct_ok and ladder_ok and bessel_ode_ok and bdy_ok)

    # --------------------------------------------------------------------------
    # P3: Exact Duhamel 5D gravity form factors (including mixed P0s + P0w mode),
    #     positive IBP spin-0 identity K0 = K2 - (8/3) z K2', and closed edge K0(-4x0+)
    # --------------------------------------------------------------------------
    k0, k1, k2, k3, k4 = sp.symbols("k0 k1 k2 k3 k4", real=True)
    l0, l1, l2, l3, l4 = sp.symbols("l0 l1 l2 l3 l4", real=True)
    k_vec = [k0, k1, k2, k3, k4]
    l_vec = [l0, l1, l2, l3, l4]
    zE = sp.Symbol("zE")
    f_bg = sp.Rational(1, 2) * (zE + 1 / zE)

    def _d0_zE(expr: Any) -> Any:
        return sp.I * q0 * zE * sp.diff(expr, zE)

    def _gauss_avg(expr: Any) -> Any:
        e = sp.expand(expr)
        if e == 0:
            return sp.Integer(0)
        poly = sp.Poly(e, l0, l1, l2, l3, l4)
        mom = {0: sp.Integer(1), 2: sp.Rational(1, 2) / s_sym, 4: sp.Rational(3, 4) / s_sym ** 2, 6: sp.Rational(15, 8) / s_sym ** 3}
        out = sp.Integer(0)
        for monom, coeff in poly.terms():
            if any(p % 2 == 1 for p in monom):
                continue
            m = sp.Integer(1)
            for p in monom:
                m *= mom[p]
            out += coeff * m
        return sp.simplify(out)

    M0_f = f_sym
    M2_f = (2 / t_sym) * (1 - f_sym)
    M4_f = (2 / t_sym) - (12 / t_sym ** 2) * (1 - f_sym)

    def _reduce_xi(T2_expr: Any) -> Any:
        w = sp.Symbol("w")
        ew = sp.expand(T2_expr.subs(xi_sym, (1 - w) / 2))
        poly = sp.Poly(ew, w)
        out = sp.Integer(0)
        for (p,), c in poly.terms():
            if p == 0:
                out += c * M0_f
            elif p == 2:
                out += c * M2_f
            elif p == 4:
                out += c * M4_f
            else:
                raise ValueError(f"Unexpected degree {p}")
        return sp.simplify(out)

    def _extract_fourier_scalar(c1_expr: Any, c2_expr: Any) -> tuple[Any, Any, Any]:
        p1 = sp.Poly(sp.expand(c1_expr * zE), zE)
        v1p = sp.simplify(p1.nth(2))
        v1m = sp.simplify(p1.nth(0))
        p2 = sp.Poly(sp.expand(c2_expr * zE ** 2), zE)
        v20 = sp.simplify(p2.nth(2))
        return v1p, v1m, v20

    def _duhamel_scalar(H_mode: sp.Matrix, include_xiR: bool = False) -> tuple[Any, Any, Any]:
        H2 = H_mode * H_mode
        trH_m = H_mode.trace()
        trH2_m = H2.trace()
        ginv = (sp.eye(d), -f_bg * H_mode, f_bg ** 2 * H2)
        gp12 = (sp.Integer(1), sp.Rational(1, 2) * f_bg * trH_m, f_bg ** 2 * (sp.Rational(1, 8) * trH_m ** 2 - sp.Rational(1, 4) * trH2_m))
        gm14 = (sp.Integer(1), -sp.Rational(1, 4) * f_bg * trH_m, f_bg ** 2 * (sp.Rational(1, 32) * trH_m ** 2 + sp.Rational(1, 8) * trH2_m))

        def _d_t(mu: int, tup: tuple[Any, Any, Any]) -> tuple[Any, Any, Any]:
            if mu == 0:
                return tuple(_d0_zE(c) + sp.I * k0 * c for c in tup)
            return tuple(sp.I * k_vec[mu] * c for c in tup)

        res_t: tuple[Any, Any, Any] = (sp.Integer(0), sp.Integer(0), sp.Integer(0))
        for mu in range(d):
            inner = (sp.Integer(0), sp.Integer(0), sp.Integer(0))
            for nu in range(d):
                g_mn = (ginv[0][mu, nu], ginv[1][mu, nu], ginv[2][mu, nu])
                if g_mn != (0, 0, 0):
                    inner = _t_add(inner, _t_mul(g_mn, _d_t(nu, gm14)))
            term = _t_mul(gm14, _d_t(mu, _t_mul(gp12, inner)))
            res_t = _t_sub(res_t, term)

        if include_xiR:
            df = _d0_zE(f_bg)
            dg1 = lambda m, n, a: df * H_mode[n, a] if m == 0 else sp.Integer(0)
            Gm: dict[tuple[int, int, int], tuple[Any, Any, Any]] = {}
            for r in range(d):
                for m in range(d):
                    for n in range(d):
                        g1 = sp.Rational(1, 2) * (dg1(m, n, r) + dg1(n, m, r) - dg1(r, m, n))
                        g2 = sp.Integer(0)
                        for a in range(d):
                            if ginv[1][r, a] != 0:
                                g2 += sp.Rational(1, 2) * ginv[1][r, a] * (dg1(m, n, a) + dg1(n, m, a) - dg1(a, m, n))
                        Gm[(r, m, n)] = (sp.Integer(0), sp.expand(g1), sp.expand(g2))
            R1_m = sp.Integer(0)
            R2_m = sp.Integer(0)
            Rmn_m: dict[tuple[int, int], tuple[Any, Any]] = {}
            for m in range(d):
                for n in range(d):
                    rm1 = sp.Integer(0)
                    rm2 = sp.Integer(0)
                    for r in range(d):
                        if r == 0:
                            rm1 += _d0_zE(Gm[(r, n, m)][1])
                            rm2 += _d0_zE(Gm[(r, n, m)][2])
                        if n == 0:
                            rm1 -= _d0_zE(Gm[(r, r, m)][1])
                            rm2 -= _d0_zE(Gm[(r, r, m)][2])
                        for l in range(d):
                            rm2 += Gm[(r, r, l)][1] * Gm[(l, n, m)][1] - Gm[(r, n, l)][1] * Gm[(l, r, m)][1]
                    Rmn_m[(m, n)] = (sp.expand(rm1), sp.expand(rm2))
            for m in range(d):
                R1_m += Rmn_m[(m, m)][0]
                R2_m += Rmn_m[(m, m)][1]
                for n in range(d):
                    if ginv[1][m, n] != 0:
                        R2_m += ginv[1][m, n] * Rmn_m[(m, n)][0]
            res_t = _t_add(res_t, (sp.Integer(0), xi_R * sp.expand(R1_m), xi_R * sp.expand(R2_m)))

        v1p, v1m, v20 = _extract_fourier_scalar(res_t[1], res_t[2])
        T1 = -s_sym * _gauss_avg(v20.subs(dict(zip(k_vec, l_vec))))
        T2 = s_sym ** 2 * _gauss_avg(
            v1m.subs({k0: l0 + (1 - xi_sym) * q0, k1: l1, k2: l2, k3: l3, k4: l4})
            * v1p.subs({k0: l0 - xi_sym * q0, k1: l1, k2: l2, k3: l3, k4: l4})
        )
        T1_t = sp.simplify(T1.subs(q0, sp.sqrt(t_sym / s_sym)))
        T2_t = sp.simplify(T2.subs(q0, sp.sqrt(t_sym / s_sym)))
        exact_f = sp.simplify(T1_t + _reduce_xi(T2_t))
        return T1_t, T2_t, exact_f

    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    Eye2 = sp.eye(2)
    Z2 = sp.zeros(2)
    _blk = lambda A, B, C, D: sp.Matrix.vstack(sp.Matrix.hstack(A, B), sp.Matrix.hstack(C, D))
    gam = [
        _blk(Z2, Eye2, Eye2, Z2),
        _blk(Z2, -sp.I * s1, sp.I * s1, Z2),
        _blk(Z2, -sp.I * s2, sp.I * s2, Z2),
        _blk(Z2, -sp.I * s3, sp.I * s3, Z2),
        _blk(Eye2, Z2, Z2, -Eye2),
    ]
    clifford_ok = all(
        gam[a] == gam[a].H
        and all((gam[a] * gam[b] + gam[b] * gam[a]) == (2 * sp.eye(4) if a == b else sp.zeros(4)) for b in range(d))
        for a in range(d)
    )
    Sig = [[sp.Rational(1, 4) * (gam[a] * gam[b] - gam[b] * gam[a]) for b in range(d)] for a in range(d)]

    def _duhamel_dirac(H_mode: sp.Matrix) -> tuple[Any, Any, Any]:
        H2 = H_mode * H_mode
        trH_m = H_mode.trace()
        trH2_m = H2.trace()
        e_dn = (sp.eye(d), sp.Rational(1, 2) * f_bg * H_mode, -sp.Rational(1, 8) * f_bg ** 2 * H2)
        e_up = (sp.eye(d), -sp.Rational(1, 2) * f_bg * H_mode, sp.Rational(3, 8) * f_bg ** 2 * H2)
        gp14 = (sp.Integer(1), sp.Rational(1, 4) * f_bg * trH_m, f_bg ** 2 * (sp.Rational(1, 32) * trH_m ** 2 - sp.Rational(1, 8) * trH2_m))
        gm14 = (sp.Integer(1), -sp.Rational(1, 4) * f_bg * trH_m, f_bg ** 2 * (sp.Rational(1, 32) * trH_m ** 2 + sp.Rational(1, 8) * trH2_m))

        de1 = lambda rho, c, sig: _d0_zE(e_dn[1][c, sig]) if rho == 0 else sp.Integer(0)
        de2 = lambda rho, c, sig: _d0_zE(e_dn[2][c, sig]) if rho == 0 else sp.Integer(0)

        Om_t: list[tuple[sp.Matrix, sp.Matrix, sp.Matrix]] = []
        for mu in range(d):
            M1 = sp.zeros(4)
            M2 = sp.zeros(4)
            for a in range(d):
                for b in range(a + 1, d):
                    t1_1 = de1(mu, b, a) - de1(a, b, mu)
                    t2_1 = de1(mu, a, b) - de1(b, a, mu)
                    t3_1 = de1(a, mu, b) - de1(b, mu, a)
                    o1 = sp.Rational(1, 2) * (t1_1 - t2_1 - t3_1)

                    t1_2 = de2(mu, b, a) - de2(a, b, mu) + sum(e_up[1][a, nu] * (de1(mu, b, nu) - de1(nu, b, mu)) for nu in range(d))
                    t2_2 = de2(mu, a, b) - de2(b, a, mu) + sum(e_up[1][b, nu] * (de1(mu, a, nu) - de1(nu, a, mu)) for nu in range(d))
                    t3_2 = (
                        (de2(a, mu, b) - de2(b, mu, a))
                        + sum(e_up[1][a, rho] * (de1(rho, mu, b) - de1(b, mu, rho)) for rho in range(d))
                        + sum(e_up[1][b, sig] * (de1(a, mu, sig) - de1(sig, mu, a)) for sig in range(d))
                        + sum((de1(a, c, b) - de1(b, c, a)) * e_dn[1][c, mu] for c in range(d))
                    )
                    o2 = sp.Rational(1, 2) * (t1_2 - t2_2 - t3_2)
                    if o1 != 0:
                        M1 += sp.expand(o1) * Sig[a][b]
                    if o2 != 0:
                        M2 += sp.expand(o2) * Sig[a][b]
            Om_t.append((sp.zeros(4), M1, M2))

        G_t: list[tuple[sp.Matrix, sp.Matrix, sp.Matrix]] = []
        for mu in range(d):
            G0 = gam[mu]
            G1 = sum((e_up[1][a, mu] * gam[a] for a in range(d) if e_up[1][a, mu] != 0), sp.zeros(4))
            G2 = sum((e_up[2][a, mu] * gam[a] for a in range(d) if e_up[2][a, mu] != 0), sp.zeros(4))
            G_t.append((G0, G1, G2))

        def _apply_D(M_t: tuple[sp.Matrix, sp.Matrix, sp.Matrix]) -> tuple[sp.Matrix, sp.Matrix, sp.Matrix]:
            tmp = _t_scalar_mat_mul(gm14, M_t)
            out = (sp.zeros(4), sp.zeros(4), sp.zeros(4))
            for mu in range(d):
                if mu == 0:
                    d_tmp = (
                        tmp[0].applyfunc(lambda z: _d0_zE(z) + sp.I * k0 * z),
                        tmp[1].applyfunc(lambda z: _d0_zE(z) + sp.I * k0 * z),
                        tmp[2].applyfunc(lambda z: _d0_zE(z) + sp.I * k0 * z),
                    )
                else:
                    d_tmp = (sp.I * k_vec[mu] * tmp[0], sp.I * k_vec[mu] * tmp[1], sp.I * k_vec[mu] * tmp[2])
                cov = _t_mat_add(d_tmp, _t_mat_mul(Om_t[mu], tmp))
                out = _t_mat_add(out, _t_mat_mul(G_t[mu], cov))
            return _t_scalar_mat_mul(gp14, out)

        D1 = _apply_D((sp.eye(4), sp.zeros(4), sp.zeros(4)))
        D2 = _apply_D(D1)
        DeltaF = (-D2[0], -D2[1], -D2[2])

        V1p = sp.zeros(4)
        V1m = sp.zeros(4)
        V20 = sp.zeros(4)
        for r in range(4):
            for c in range(4):
                vp, vm, v2 = _extract_fourier_scalar(DeltaF[1][r, c], DeltaF[2][r, c])
                V1p[r, c] = vp
                V1m[r, c] = vm
                V20[r, c] = v2

        T1 = -s_sym * _gauss_avg(V20.trace().subs(dict(zip(k_vec, l_vec))))
        V1m_sh = V1m.subs({k0: l0 + (1 - xi_sym) * q0, k1: l1, k2: l2, k3: l3, k4: l4})
        V1p_sh = V1p.subs({k0: l0 - xi_sym * q0, k1: l1, k2: l2, k3: l3, k4: l4})
        T2 = s_sym ** 2 * _gauss_avg((V1m_sh * V1p_sh).trace())
        T1_t = sp.simplify(T1.subs(q0, sp.sqrt(t_sym / s_sym)))
        T2_t = sp.simplify(T2.subs(q0, sp.sqrt(t_sym / s_sym)))
        exact_f = sp.simplify(T1_t + _reduce_xi(T2_t))
        return T1_t, T2_t, exact_f

    H_P2 = sp.zeros(d)
    H_P2[1, 2] = 1
    H_P2[2, 1] = 1
    H_P0s = sp.diag(0, 1, 1, 1, 1)
    H_P1 = sp.zeros(d)
    H_P1[0, 1] = 1
    H_P1[1, 0] = 1
    H_P0w = sp.zeros(d)
    H_P0w[0, 0] = 1
    # Mixed transverse-trace + longitudinal-scalar preparation H_mix = H_P0s + H_P0w = I_5
    # to measure the off-diagonal P^(0-sw) cross-term proportional to H_00 * tr(H_perp).
    H_P0mix = sp.eye(d)

    _, _, sc_P2_xi = _duhamel_scalar(H_P2, include_xiR=True)
    _, _, sc_P0s_xi = _duhamel_scalar(H_P0s, include_xiR=True)
    _, _, sc_P1 = _duhamel_scalar(H_P1, include_xiR=False)
    _, _, sc_P0w = _duhamel_scalar(H_P0w, include_xiR=False)
    _, _, sc_P0mix = _duhamel_scalar(H_P0mix, include_xiR=False)

    _, _, di_P2 = _duhamel_dirac(H_P2)
    _, _, di_P0s = _duhamel_dirac(H_P0s)
    _, _, di_P1 = _duhamel_dirac(H_P1)
    _, _, di_P0w = _duhamel_dirac(H_P0w)
    _, _, di_P0mix = _duhamel_dirac(H_P0mix)

    tot_P1 = sp.simplify(4 * sc_P1 - di_P1)
    tot_P0w = sp.simplify(4 * sc_P0w - di_P0w)
    tot_P2_xi = sp.simplify(4 * sc_P2_xi - di_P2)
    tot_P0s_xi = sp.simplify(4 * sc_P0s_xi - di_P0s)
    tot_P2_min = sp.simplify(tot_P2_xi.subs(xi_R, 0))
    tot_P0s_min = sp.simplify(tot_P0s_xi.subs(xi_R, 0))
    # Off-diagonal P^(0-sw) cross term = (H_P0s + H_P0w) - H_P0s - H_P0w
    # Note: for a single species, sqrt(g) has cross term (1/2) * (1/8) * 2 * (H_00 * tr(H_perp)) = +1/2 (4*1/2 - 2 = 0 for multiplet)
    tot_P0sw_cross = sp.simplify((4 * sc_P0mix - di_P0mix) - tot_P0s_min - tot_P0w)

    exp_P2_xi = -t_sym / 4 * (f_sym - 4 * xi_R)
    exp_P0s_xi = t_sym * ((10 * xi_R - 2) + ((4 * xi_R - 1) ** 2 * t_sym + sp.Rational(7, 2) - 16 * xi_R) * f_sym)

    # Exact BV O(q^4) matching
    f_tay = 1 - t_sym / 6 + t_sym ** 2 / 60
    p2_tay = sp.expand(sp.series(tot_P2_min.subs(f_sym, f_tay), t_sym, 0, 3).removeO())
    p0s_tay = sp.expand(sp.series(tot_P0s_min.subs(f_sym, f_tay), t_sym, 0, 3).removeO())
    cRic0, cR0 = sp.symbols("cRic0 cR0")
    bv_sol = sp.solve(
        [cRic0 * sp.Rational(1, 4) - p2_tay.coeff(t_sym, 2), cRic0 * sp.Rational(5, 2) + cR0 * 8 - p0s_tay.coeff(t_sym, 2)],
        [cRic0, cR0],
    )

    # Exact IBP identity for spin-0: K0(z) = K2(z) - (8/3) z K2'(z) = int_0^1 [J52 + (8/3) u z J32] dw
    # and closed-form threshold value K0(-4 x0+) = sqrt(pi)/(6 b) * [14 - 4 b^2 - (14 + 11 b) exp(-b)]
    w_s, z_p, b_p = sp.symbols("w_s z_p b_p", positive=True)
    J52_fn = sp.Function("J52_fn")
    J32_arg, J52_arg = sp.symbols("J32_arg J52_arg")
    u_w = (1 - w_s ** 2) / 4
    arg_w = x_sym + u_w * z_p
    d_ibp = sp.diff(w_s * J52_fn(arg_w), w_s).replace(lambda e: isinstance(e, sp.Subs), lambda e: -J32_arg).subs(J52_fn(arg_w), J52_arg)
    ibp_k0_ok = sp.simplify(sp.Rational(2, 3) * (z_p * J32_arg + sp.Rational(7, 2) * J52_arg - 2 * d_ibp) - (J52_arg + sp.Rational(8, 3) * u_w * z_p * J32_arg)) == 0

    edge_integrand = sp.sqrt(sp.pi) * sp.exp(-b_p * w_s) * (sp.Rational(1, 2) + b_p * w_s / 2 - sp.Rational(2, 3) * b_p ** 2 * (1 - w_s ** 2))
    edge_sym = sp.simplify(sp.integrate(edge_integrand, (w_s, 0, 1)))
    edge_target = sp.sqrt(sp.pi) / (6 * b_p) * (14 - 4 * b_p ** 2 - (14 + 11 * b_p) * sp.exp(-b_p))
    edge_closed_ok = sp.simplify(edge_sym - edge_target) == 0

    # General (n_s, n_f) spin-2 weight W_2(xi; n_s, n_f)
    n_s_s, n_f_s = sp.symbols("n_s n_f")
    W2_gen = sp.simplify(n_s_s * (1 - 2 * xi_sym) ** 2 + n_f_s * (8 * xi_sym * (1 - xi_sym) - 1))
    W2_multiplet = sp.simplify(W2_gen.subs(n_s_s, 2 * n_f_s))
    W2_pure_dirac_end = sp.simplify(W2_gen.subs({n_s_s: 0, n_f_s: 1, xi_sym: 0}))

    p3_ok = bool(
        clifford_ok
        and tot_P1 == 0
        and tot_P0w == 0
        and tot_P0sw_cross == 0
        and sp.simplify(tot_P2_xi - exp_P2_xi) == 0
        and sp.simplify(tot_P0s_xi - exp_P0s_xi) == 0
        and sp.simplify(p2_tay - (-t_sym / 4 + t_sym ** 2 / 24)) == 0
        and sp.simplify(p0s_tay - (sp.Rational(3, 2) * t_sym + sp.Rational(5, 12) * t_sym ** 2)) == 0
        and bv_sol[cRic0] == sp.Rational(1, 6)
        and bv_sol[cR0] == 0
        and ibp_k0_ok
        and edge_closed_ok
        and sp.simplify(W2_multiplet - n_f_s) == 0
        and W2_pure_dirac_end == -1
    )

    # --------------------------------------------------------------------------
    # P4: Exact Duhamel 5D Maxwell polarization, weak-B0 wave speeds, O(F^4)
    #     non-birefringence, and Lorentzian cut spectral change-of-variables
    # --------------------------------------------------------------------------
    def _duhamel_em_scalar(a_vec: list[int]) -> Any:
        def _D_t(mu: int, tup: tuple[Any, Any, Any]) -> tuple[Any, Any, Any]:
            if mu == 0:
                base = tuple(_d0_zE(c) + sp.I * k0 * c for c in tup)
            else:
                base = tuple(sp.I * k_vec[mu] * c for c in tup)
            shift = _t_mul((sp.Integer(0), -sp.I * f_bg * a_vec[mu], sp.Integer(0)), tup)
            return _t_add(base, shift)

        res_t = (sp.Integer(0), sp.Integer(0), sp.Integer(0))
        for mu in range(d):
            res_t = _t_sub(res_t, _D_t(mu, _D_t(mu, (sp.Integer(1), sp.Integer(0), sp.Integer(0)))))
        v1p, v1m, v20 = _extract_fourier_scalar(res_t[1], res_t[2])
        T1 = -s_sym * _gauss_avg(v20.subs(dict(zip(k_vec, l_vec))))
        T2 = s_sym ** 2 * _gauss_avg(
            v1m.subs({k0: l0 + (1 - xi_sym) * q0, k1: l1, k2: l2, k3: l3, k4: l4})
            * v1p.subs({k0: l0 - xi_sym * q0, k1: l1, k2: l2, k3: l3, k4: l4})
        )
        T1_t = sp.simplify(T1.subs(q0, sp.sqrt(t_sym / s_sym)))
        T2_t = sp.simplify(T2.subs(q0, sp.sqrt(t_sym / s_sym)))
        return sp.simplify(T1_t + _reduce_xi(T2_t))

    def _duhamel_em_dirac(a_vec: list[int]) -> Any:
        def _apply_DA(M_t: tuple[sp.Matrix, sp.Matrix, sp.Matrix]) -> tuple[sp.Matrix, sp.Matrix, sp.Matrix]:
            out = (sp.zeros(4), sp.zeros(4), sp.zeros(4))
            for mu in range(d):
                if mu == 0:
                    d_m = (
                        M_t[0].applyfunc(lambda z: _d0_zE(z) + sp.I * k0 * z),
                        M_t[1].applyfunc(lambda z: _d0_zE(z) + sp.I * k0 * z),
                        M_t[2].applyfunc(lambda z: _d0_zE(z) + sp.I * k0 * z),
                    )
                else:
                    d_m = (sp.I * k_vec[mu] * M_t[0], sp.I * k_vec[mu] * M_t[1], sp.I * k_vec[mu] * M_t[2])
                sh = _t_scalar_mat_mul((sp.Integer(0), -sp.I * f_bg * a_vec[mu], sp.Integer(0)), M_t)
                cov = _t_mat_add(d_m, sh)
                out = _t_mat_add(out, (gam[mu] * cov[0], gam[mu] * cov[1], gam[mu] * cov[2]))
            return out

        D1 = _apply_DA((sp.eye(4), sp.zeros(4), sp.zeros(4)))
        D2 = _apply_DA(D1)
        DeltaF = (-D2[0], -D2[1], -D2[2])
        V1p = sp.zeros(4)
        V1m = sp.zeros(4)
        V20 = sp.zeros(4)
        for r in range(4):
            for c in range(4):
                vp, vm, v2 = _extract_fourier_scalar(DeltaF[1][r, c], DeltaF[2][r, c])
                V1p[r, c] = vp
                V1m[r, c] = vm
                V20[r, c] = v2
        T1 = -s_sym * _gauss_avg(V20.trace().subs(dict(zip(k_vec, l_vec))))
        V1m_sh = V1m.subs({k0: l0 + (1 - xi_sym) * q0, k1: l1, k2: l2, k3: l3, k4: l4})
        V1p_sh = V1p.subs({k0: l0 - xi_sym * q0, k1: l1, k2: l2, k3: l3, k4: l4})
        T2 = s_sym ** 2 * _gauss_avg((V1m_sh * V1p_sh).trace())
        T1_t = sp.simplify(T1.subs(q0, sp.sqrt(t_sym / s_sym)))
        T2_t = sp.simplify(T2.subs(q0, sp.sqrt(t_sym / s_sym)))
        return sp.simplify(T1_t + _reduce_xi(T2_t))

    em_sc_A1 = _duhamel_em_scalar([0, 1, 0, 0, 0])
    em_sc_A0 = _duhamel_em_scalar([1, 0, 0, 0, 0])
    em_di_A1 = _duhamel_em_dirac([0, 1, 0, 0, 0])
    em_di_A0 = _duhamel_em_dirac([1, 0, 0, 0, 0])

    em_gamma_tot = sp.simplify(-2 * em_sc_A1 + sp.Rational(1, 2) * em_di_A1)
    em_xi_collapse = sp.simplify((1 - 2 * xi_sym) ** 2 + 4 * xi_sym * (1 - xi_sym) - 1)

    # Exact O(F^4) Euler-Heisenberg expansion in Schwinger proper time
    a_f, b_f = sp.symbols("a_f b_f", real=True)
    sc_eh = sp.series((s_sym * a_f / sp.sinh(s_sym * a_f)) * (s_sym * b_f / sp.sinh(s_sym * b_f)), s_sym, 0, 5).removeO()
    di_eh = sp.series((s_sym * a_f / sp.tanh(s_sym * a_f)) * (s_sym * b_f / sp.tanh(s_sym * b_f)), s_sym, 0, 5).removeO()
    c4_tot = sp.expand(-2 * sc_eh.coeff(s_sym, 4) + 2 * di_eh.coeff(s_sym, 4))
    cF_s, cG_s = sp.symbols("cF_s cG_s")
    eh_sol_tot = sp.solve(sp.Poly(sp.expand(c4_tot - (cF_s * ((a_f ** 2 + b_f ** 2) / 2) ** 2 - cG_s * (a_f ** 2 * b_f ** 2))), a_f, b_f).coeffs(), [cF_s, cG_s])
    eh_sol_di = sp.solve(sp.Poly(sp.expand(2 * di_eh.coeff(s_sym, 4) - (cF_s * ((a_f ** 2 + b_f ** 2) / 2) ** 2 - cG_s * (a_f ** 2 * b_f ** 2))), a_f, b_f).coeffs(), [cF_s, cG_s])
    cF_M_tot = -eh_sol_tot[cF_s]
    cG_M_tot = -eh_sol_tot[cG_s]
    cF_M_di = -eh_sol_di[cF_s]
    cG_M_di = -eh_sol_di[cG_s]

    # Exact O(B_0^2) weak-magnetic-field wave speed from L = -Z F + cF F^2 + cG G^2 (k perp B_0):
    # Yields v_perp = 1 - cF B_0^2 / Z, v_par = 1 - cG B_0^2 / Z (and v^2 = 1 - 2 c_{F,G} B_0^2 / Z).
    Z_s, B0_s, Ey_s, Ez_s, By_s, Bz_s, eps_s = sp.symbols("Z_s B0_s Ey_s Ez_s By_s Bz_s eps_s", real=True)
    F1_w = ((B0_s + eps_s * Bz_s) ** 2 - (eps_s * Ey_s) ** 2) / 2
    L1_w = sp.expand(sp.series(-Z_s * F1_w + cF_s * F1_w ** 2, eps_s, 0, 3).removeO()).coeff(eps_s, 2)
    aE1_w = sp.simplify(2 * sp.Poly(L1_w, Ey_s, Bz_s).coeff_monomial(Ey_s ** 2))
    aB1_w = sp.simplify(-2 * sp.Poly(L1_w, Ey_s, Bz_s).coeff_monomial(Bz_s ** 2))
    v_perp_ser = sp.series(sp.sqrt(aB1_w / aE1_w), B0_s, 0, 3).removeO()

    F2_w = (B0_s ** 2 + (eps_s * By_s) ** 2 - (eps_s * Ez_s) ** 2) / 2
    G2_w = eps_s * B0_s * Ez_s
    L2_w = sp.expand(sp.series(-Z_s * F2_w + cF_s * F2_w ** 2 + cG_s * G2_w ** 2, eps_s, 0, 3).removeO()).coeff(eps_s, 2)
    aE2_w = sp.simplify(2 * sp.Poly(L2_w, Ez_s, By_s).coeff_monomial(Ez_s ** 2))
    aB2_w = sp.simplify(-2 * sp.Poly(L2_w, Ez_s, By_s).coeff_monomial(By_s ** 2))
    v_par_ser = sp.series(sp.sqrt(aB2_w / aE2_w), B0_s, 0, 3).removeO()

    wave_speed_ok = (
        sp.simplify(v_perp_ser - (1 - cF_s * B0_s ** 2 / Z_s)) == 0
        and sp.simplify(v_par_ser - (1 - cG_s * B0_s ** 2 / Z_s)) == 0
    )

    # Lorentzian Maxwell branch-cut change of variables:
    # For Q > 4 x0, r = sqrt(Q - 4 x0), w = (r / sqrt(Q)) v => (1 - w^2) Q - 4 x0 = r^2 (1 - v^2)
    v_c, r_c, Q_c = sp.symbols("v_c r_c Q_c", positive=True)
    cut_cov_ok = sp.simplify(((1 - (r_c / sp.sqrt(Q_c) * v_c) ** 2) * Q_c - (Q_c - r_c ** 2)) - r_c ** 2 * (1 - v_c ** 2)) == 0

    em_ward_sym_max = 0.0 if (em_sc_A0 == 0 and em_di_A0 == 0) else float("inf")
    p4_ok = bool(
        em_sc_A0 == 0
        and em_di_A0 == 0
        and sp.simplify(em_sc_A1 - s_sym * (f_sym - 1) / 2) == 0
        and sp.simplify(em_di_A1 - s_sym * (f_sym * (t_sym + 2) - 2)) == 0
        and sp.simplify(em_gamma_tot - s_sym * t_sym * f_sym / 2) == 0
        and em_xi_collapse == 0
        and cF_M_tot == sp.Rational(1, 3)
        and cG_M_tot == sp.Rational(1, 3)
        and sp.simplify(cG_M_di / cF_M_di - sp.Rational(7, 4)) == 0
        and wave_speed_ok
        and cut_cov_ok
    )

    # --------------------------------------------------------------------------
    # P5: 5D Anisotropic Shared-Lightcone Theorem (derived directly from n_s/6 and 2 n_f/3)
    # --------------------------------------------------------------------------
    cs_s, cf_s, del_s = sp.symbols("cs cf del", positive=True)
    # Integrate EM Feynman weights: 0.5 * n_s * int (1-2xi)^2 = n_s/6; n_f * int 4 xi(1-xi) = 2 n_f/3
    ws_em_sym = sp.Rational(1, 2) * n_s_s * sp.integrate((1 - 2 * xi_sym) ** 2, (xi_sym, 0, 1))
    wf_em_sym = n_f_s * sp.integrate(4 * xi_sym * (1 - xi_sym), (xi_sym, 0, 1))
    # Gravity weights: 2 n_s (1/6 - xi_R) and n_f / 3
    gs_gr_sym = 2 * n_s_s * (sp.Rational(1, 6) - xi_R)
    gf_gr_sym = n_f_s * sp.Rational(1, 3)

    cg2_gen = (ws_em_sym + wf_em_sym) / (ws_em_sym * cs_s ** (-2) + wf_em_sym * cf_s ** (-2))
    cGW2_gen = (gs_gr_sym * cs_s ** (-2) + gf_gr_sym * cf_s ** (-2)) / (gs_gr_sym * cs_s ** (-4) + gf_gr_sym * cf_s ** (-4))
    cg2_mult = sp.simplify(cg2_gen.subs({n_s_s: 2, n_f_s: 1}))
    cGW2_mult = sp.simplify(cGW2_gen.subs({n_s_s: 2, n_f_s: 1, xi_R: 0}))

    equal_cones_ok = (
        sp.simplify(cg2_mult.subs(cf_s, cs_s) - cs_s ** 2) == 0
        and sp.simplify(cGW2_mult.subs(cf_s, cs_s) - cs_s ** 2) == 0
    )
    split_ser = sp.series((cg2_mult - cGW2_mult).subs(cf_s, cs_s * (1 + del_s)), del_s, 0, 2).removeO()
    split_linear_ok = sp.simplify(split_ser - sp.Rational(2, 3) * cs_s ** 2 * del_s) == 0
    p5_ok = bool(
        ws_em_sym == n_s_s / 6
        and wf_em_sym == 2 * n_f_s / 3
        and equal_cones_ok
        and split_linear_ok
    )

    # --------------------------------------------------------------------------
    # P6: Exact analytical CW convexity identity V(u) = u [G(u)-G(xb)-G'(xb)(u-xb)]
    #     and Starobinsky-vs-Stelle inverse-propagator slope & propagator residue signs
    # --------------------------------------------------------------------------
    u_s, xb_s, yB_s, yF_s, x0_p = sp.symbols("u xb yB yF x0_p", positive=True)
    G_fn = sp.Function("G_fn")
    c2_s, c4_s = sp.symbols("c2_s c4_s")
    V_G = u_s * G_fn(u_s) + c2_s * u_s + c4_s * u_s ** 2
    cw_sol = sp.solve([V_G.subs(u_s, xb_s), sp.diff(V_G, u_s).subs(u_s, xb_s)], [c2_s, c4_s])
    V_convex_diff = sp.simplify(
        V_G.subs(cw_sol) - u_s * (G_fn(u_s) - G_fn(xb_s) - sp.Derivative(G_fn(xb_s), xb_s) * (u_s - xb_s))
    )
    # Verify d/du [ -2 J72(x0 + t u) ] = 2 t J52 => integral over t in [yF^2, yB^2] of 2 J52(x0 + t u) dt
    # equals (-2/u) [ J72(x0 + yB^2 u) - J72(x0 + yF^2 u) ] = V_1(u) / u, and d^2/du^2 [2 J52(x0 + t u)] = +2 t^2 J12(x0 + t u) > 0
    t_cw = sp.Symbol("t_cw", positive=True)
    d_dt_J72 = sp.simplify(sp.diff(-2 * J72_s.subs(x_sym, x0_p + t_cw * u_s) / u_s, t_cw) - 2 * J52_s.subs(x_sym, x0_p + t_cw * u_s))
    d2_du2_G_integrand = sp.simplify(sp.diff(2 * J52_s.subs(x_sym, x0_p + t_cw * u_s), u_s, 2) - 2 * t_cw ** 2 * J12_s.subs(x_sym, x0_p + t_cw * u_s))

    M_p, kp_p = sp.symbols("M_p kp_p", positive=True)
    z_var = sp.Symbol("z_var", real=True)
    D2_inv = sp.Rational(1, 4) * z_var * (kp_p * (z_var + M_p ** 2))
    D0_inv = -sp.Rational(3, 4) * z_var * (kp_p * (z_var + M_p ** 2))
    inv_slope_spin2 = sp.simplify(sp.diff(D2_inv, z_var).subs(z_var, -M_p ** 2))
    inv_slope_spin0 = sp.simplify(sp.diff(D0_inv, z_var).subs(z_var, -M_p ** 2))
    prop_res_spin2 = sp.simplify(1 / inv_slope_spin2)
    prop_res_spin0 = sp.simplify(1 / inv_slope_spin0)

    p6_ok = bool(
        V_convex_diff == 0
        and sp.simplify(cw_sol[c4_s] + sp.Derivative(G_fn(xb_s), xb_s)) == 0
        and d_dt_J72 == 0
        and d2_du2_G_integrand == 0
        and sp.simplify(inv_slope_spin2 + sp.Rational(1, 4) * M_p ** 2 * kp_p) == 0
        and sp.simplify(inv_slope_spin0 - sp.Rational(3, 4) * M_p ** 2 * kp_p) == 0
        and sp.simplify(prop_res_spin2 + 4 / (M_p ** 2 * kp_p)) == 0
        and sp.simplify(prop_res_spin0 - sp.Rational(4, 3) / (M_p ** 2 * kp_p)) == 0
    )

    proofs = {
        "P1_5D_BarnesRivers_and_Christoffel": p1_ok,
        "P2_Exact_5D_MinimalLength_Bessel_Ladder": p2_ok,
        "P3_Exact_Duhamel_5D_Gravity_MixedP0sw_and_IBP": p3_ok,
        "P4_Exact_Duhamel_5D_Maxwell_OF4_Speed_and_Cut": p4_ok,
        "P5_5D_Anisotropic_Shared_Lightcone_Theorem": p5_ok,
        "P6_Exact_CW_Convexity_and_Propagator_Residues": p6_ok,
    }
    return {
        "proofs": proofs,
        "all_passed": all(proofs.values()),
        "barnes_rivers_traces": br_traces,
        "ward_P1_sym": str(tot_P1),
        "ward_P0w_sym": str(tot_P0w),
        "ward_P0sw_cross_sym": str(tot_P0sw_cross),
        "ward_EM_sym_max": em_ward_sym_max,
        "bv_O_q4_cRic0": str(bv_sol[cRic0]),
        "bv_O_q4_cR0": str(bv_sol[cR0]),
        "eh_O_F4_cF_M_total": str(cF_M_tot),
        "eh_O_F4_cG_M_total": str(cG_M_tot),
        "eh_O_F4_ratio_pure_dirac": str(sp.simplify(cG_M_di / cF_M_di)),
        "weak_B0_v_perp": str(v_perp_ser),
        "weak_B0_v_par": str(v_par_ser),
        "spin2_inv_slope_at_timelike_zero": str(inv_slope_spin2),
        "spin2_prop_residue_at_timelike_zero": str(prop_res_spin2),
        "spin0_inv_slope_at_timelike_zero": str(inv_slope_spin0),
        "spin0_prop_residue_at_timelike_zero": str(prop_res_spin0),
    }


# ==============================================================================
# P49B: UNIFIED SINGLE-OPERATOR NUMERICAL EVALUATORS, CERTIFIED CONTOURS & CUTS
# ==============================================================================
def _certified_argument_principle(
    fn: Any,
    fn_ref: Any,
    M1_analytic_bound: float,
    center: complex,
    radius: float,
    n_pts: int = 2048,
) -> dict[str, float]:
    """
    Compute (1/(2pi)) Delta arg(fn) on |z - center| = radius with an analytical
    Lipschitz chord certificate and 128-vs-256 node quadrature error bound.

    On each half-arc of length ds/2 = pi * radius / n_pts around node z_k,
      |fn_cont(z) - fn(z_k)| <= M1_analytic_bound * (pi * radius / n_pts) + quad_err_max.
    When chord_cert_ratio = (half_arc_var + quad_err_max) / min_mod < 0.25,
    Re(fn_cont(z) / fn(z_k)) > 0 everywhere on every arc, certifying the exact
    integer winding number against aliasing or missed crossings.
    """
    th = np.linspace(0.0, 2.0 * np.pi, n_pts, endpoint=False)
    zs = center + radius * np.exp(1j * th)
    vals = np.array([fn(z) for z in zs], dtype=np.complex128)
    abs_vals = np.abs(vals)
    min_idx = int(np.argmin(abs_vals))
    min_mod = float(abs_vals[min_idx])

    # Quadrature refinement check (128 vs 256 nodes) at 64 evenly spaced points + min_idx
    check_idxs = sorted(set(list(range(0, n_pts, max(1, n_pts // 64))) + [min_idx]))
    quad_err_max = float(max(abs(vals[i] - fn_ref(zs[i])) for i in check_idxs))

    ratios = vals[np.roll(np.arange(n_pts), -1)] / vals
    dphi = np.angle(ratios)
    max_step = float(np.max(np.abs(dphi)))
    winding = float(np.sum(dphi) / (2.0 * np.pi))

    half_arc_var = float(M1_analytic_bound * (math.pi * radius / n_pts))
    chord_cert_ratio = float((half_arc_var + quad_err_max) / min_mod) if min_mod > 0.0 else float("inf")
    return {
        "winding": winding,
        "int_dev": float(abs(winding - round(winding))),
        "min_mod": min_mod,
        "max_dphi_step": max_step,
        "M1_analytic_bound": float(M1_analytic_bound),
        "half_arc_var": half_arc_var,
        "quad_err_max": quad_err_max,
        "chord_cert_ratio": chord_cert_ratio,
        "certified": bool(chord_cert_ratio < TOL_CHORD_CERT and abs(winding - round(winding)) < TOL_WINDING_INT),
    }


def _cross_check_independent_quadrature(x0_val: float = 0.5) -> dict[str, Any]:
    """
    Independently cross-check J_p(x), K2, K0 (positive IBP form), and Pi_EM
    against nested adaptive scipy.integrate.quad over BOTH s and w (zero shared
    nodes with W_PTS / DW_WTS), including large spacelike z = 100 and 1000.
    """
    j_errs: dict[str, float] = {}
    for name, fn, p in [
        ("J72", j72, 3.5),
        ("J52", j52, 2.5),
        ("J32", j32, 1.5),
        ("J12", j12, 0.5),
        ("Jm12", jm12, -0.5),
    ]:
        qval, _ = spi.quad(lambda s: (s ** (-p)) * math.exp(-1.0 / s - s * x0_val), 0.0, np.inf, epsabs=1e-14, epsrel=1e-13, limit=200)
        j_errs[name] = float(abs(float(fn(x0_val)) - qval) / abs(qval))

    # Independent nested adaptive quad over w in [0, 1] AND s in (0, inf) for z in [-0.5, 0.0, 1.0, 4.0]
    # Note: int_0^inf s^{-p} exp(-1/s - s (x0 + u z)) ds evaluated by direct adaptive quad over s inside adaptive quad over w.
    def _s_quad(p: float, x_eff: float) -> float:
        val, _ = spi.quad(
            lambda s: 0.0 if s < 1e-5 else (s ** (-p)) * math.exp(-1.0 / s - s * x_eff),
            0.0,
            np.inf,
            epsabs=1e-13,
            epsrel=1e-12,
            limit=200,
        )
        return float(val)

    z_2d_tests = [-0.5, 0.0, 1.0, 4.0]
    k2_2d_errs: list[float] = []
    k0_2d_errs: list[float] = []
    em_2d_errs: list[float] = []
    for z in z_2d_tests:
        k2_fast = float(np.sum(DW_WTS * j52(x0_val + U_PTS * z)))
        k0_fast = float(np.sum(DW_WTS * (j52(x0_val + U_PTS * z) + (8.0 / 3.0) * U_PTS * z * j32(x0_val + U_PTS * z))))
        em_fast = float(np.sum(DW_WTS * j32(x0_val + U_PTS * z)))

        k2_ind, _ = spi.quad(lambda w: _s_quad(2.5, x0_val + 0.25 * (1.0 - w * w) * z), 0.0, 1.0, epsabs=1e-12, epsrel=1e-11, limit=100)
        k0_ind, _ = spi.quad(
            lambda w: _s_quad(2.5, x0_val + 0.25 * (1.0 - w * w) * z)
            + (8.0 / 3.0) * 0.25 * (1.0 - w * w) * z * _s_quad(1.5, x0_val + 0.25 * (1.0 - w * w) * z),
            0.0,
            1.0,
            epsabs=1e-12,
            epsrel=1e-11,
            limit=100,
        )
        em_ind, _ = spi.quad(lambda w: _s_quad(1.5, x0_val + 0.25 * (1.0 - w * w) * z), 0.0, 1.0, epsabs=1e-12, epsrel=1e-11, limit=100)
        k2_2d_errs.append(float(abs(k2_fast - k2_ind) / abs(k2_ind)))
        k0_2d_errs.append(float(abs(k0_fast - k0_ind) / abs(k0_ind)))
        em_2d_errs.append(float(abs(em_fast - em_ind) / abs(em_ind)))

    # Independent adaptive quad check for large spacelike z = 100 and 1000 (verifying no spurious spacelike zero)
    large_z_k0_errs: dict[str, float] = {}
    large_z_k0_vals: dict[str, float] = {}
    for z_big in [20.0, 100.0, 1000.0]:
        k0_fast = float(np.sum(DW_WTS * (j52(x0_val + U_PTS * z_big) + (8.0 / 3.0) * U_PTS * z_big * j32(x0_val + U_PTS * z_big))))
        k0_adapt, _ = spi.quad(
            lambda w: float(
                j52(x0_val + 0.25 * (1.0 - w * w) * z_big)
                + (8.0 / 3.0) * 0.25 * (1.0 - w * w) * z_big * j32(x0_val + 0.25 * (1.0 - w * w) * z_big)
            ),
            0.0,
            1.0,
            epsabs=1e-14,
            epsrel=1e-13,
            limit=200,
        )
        large_z_k0_errs[f"z_{int(z_big)}"] = float(abs(k0_fast - k0_adapt) / abs(k0_adapt))
        large_z_k0_vals[f"z_{int(z_big)}"] = k0_fast

    max_j_err = max(j_errs.values())
    max_k2_err = max(k2_2d_errs)
    max_k0_err = max(k0_2d_errs)
    max_em_err = max(em_2d_errs)
    max_large_z_err = max(large_z_k0_errs.values())
    return {
        "x0_check": x0_val,
        "z_2d_test_points": z_2d_tests,
        "J_rel_errs": j_errs,
        "max_J_rel_err": max_j_err,
        "max_K2_independent_2d_rel_err": max_k2_err,
        "max_K0_independent_2d_rel_err": max_k0_err,
        "max_PiEM_independent_2d_rel_err": max_em_err,
        "large_z_K0_vals": large_z_k0_vals,
        "large_z_K0_adapt_rel_errs": large_z_k0_errs,
        "all_quad_checks_pass": bool(
            max(max_j_err, max_k2_err, max_k0_err, max_em_err, max_large_z_err) < TOL_QUAD
            and all(v > 0.0 for v in large_z_k0_vals.values())
        ),
    }


def _exact_k0_edge_closed(x0_v: float) -> float:
    b = 2.0 * math.sqrt(x0_v)
    return float(math.sqrt(math.pi) / (6.0 * b) * (14.0 - 4.0 * b * b - (14.0 + 11.0 * b) * math.exp(-b)))


def _find_scalaron_detachment_threshold() -> dict[str, Any]:
    """Solve exact closed-form K0(-4 x0+) = 0 and verify against adaptive cusp-split quad."""
    x0_crit = float(spo.brentq(_exact_k0_edge_closed, 0.1, 1.0, xtol=1e-15, rtol=1e-14))
    # Independent adaptive quad on w in [0, 1] (no cusp since w >= 0)
    def _edge_adapt(x0_v: float) -> float:
        z_e = -4.0 * x0_v
        val, _ = spi.quad(
            lambda w: float(j52(x0_v * w * w) + (8.0 / 3.0) * 0.25 * (1.0 - w * w) * z_e * j32(x0_v * w * w)),
            0.0,
            1.0,
            epsabs=1e-14,
            epsrel=1e-13,
            limit=200,
        )
        return float(val)

    edge_25_closed = _exact_k0_edge_closed(0.25)
    edge_50_closed = _exact_k0_edge_closed(0.50)
    edge_crit_closed = _exact_k0_edge_closed(x0_crit)
    edge_25_err = abs(edge_25_closed - _edge_adapt(0.25))
    edge_50_err = abs(edge_50_closed - _edge_adapt(0.50))
    edge_crit_adapt = _edge_adapt(x0_crit)
    bracket_lo = _exact_k0_edge_closed(x0_crit - 1e-10)
    bracket_hi = _exact_k0_edge_closed(x0_crit + 1e-10)
    return {
        "x0_crit": x0_crit,
        "m0_a_crit": float(math.sqrt(x0_crit)),
        "K0_edge_at_0p25": edge_25_closed,
        "K0_edge_at_0p50": edge_50_closed,
        "K0_edge_at_crit_closed": edge_crit_closed,
        "K0_edge_at_crit_adapt": edge_crit_adapt,
        "max_edge_adapt_diff": float(max(edge_25_err, edge_50_err, abs(edge_crit_closed - edge_crit_adapt))),
        "bracket_lo_val": bracket_lo,
        "bracket_hi_val": bracket_hi,
        "bracket_certified": bool(bracket_lo > 0.0 and bracket_hi < 0.0 and abs(edge_crit_adapt) < 1e-13),
    }


def _check_lorentzian_maxwell_cut_and_far_uv_poles() -> dict[str, Any]:
    """
    Quantify the exact UV breakdown boundaries of the continuum proper-time
    proxy rho(s) = exp(-a^2/s):
      1. Lorentzian Maxwell cut Im Pi_EM(-Q - i0) = (pi^{3/2}/2) (r/sqrt(Q)) J_1(r)
         is strictly positive on (4 x0, 4 x0 + j_{1,1}^2) and turns negative above Q_unit;
      2. First-sheet complex-conjugate zero pair of continuum K0(z) verified by
         independent adaptive quadrature at sqrt(|z|) ~ 10.1 Lambda >> Lambda.
    """
    j11 = float(sps.jn_zeros(1, 1)[0])
    cut_rows: dict[str, Any] = {}
    for label, x0_v in [("x0_0p25", 0.25), ("x0_0p50", 0.50)]:
        Q_unit = 4.0 * x0_v + j11 * j11
        samples: list[dict[str, float]] = []
        for dQ in [0.5, 5.0, 14.0, 15.0, 25.0]:
            Q = 4.0 * x0_v + dQ
            r = math.sqrt(dQ)
            w_cut = math.sqrt(1.0 - 4.0 * x0_v / Q)
            im_adapt, _ = spi.quad(
                lambda w: math.sqrt(math.pi) * math.sin(2.0 * math.sqrt(max(0.25 * (1.0 - w * w) * Q - x0_v, 0.0))),
                0.0,
                w_cut,
                epsabs=1e-13,
                epsrel=1e-12,
                limit=200,
            )
            im_exact = float(0.5 * (math.pi ** 1.5) * (r / math.sqrt(Q)) * float(sps.j1(r)))
            samples.append(
                {
                    "Q": Q,
                    "dQ": dQ,
                    "r": r,
                    "Im_PiEM_adapt": float(im_adapt),
                    "Im_PiEM_exact": im_exact,
                    "abs_diff": float(abs(im_adapt - im_exact)),
                }
            )
        cut_rows[label] = {
            "x0": x0_v,
            "j1_first_zero": j11,
            "Q_unit_ceiling": Q_unit,
            "sqrt_Q_unit_over_Lam": float(math.sqrt(Q_unit)),
            "samples": samples,
            "max_cut_diff": float(max(s["abs_diff"] for s in samples)),
            "positive_below_ceiling": bool(all(s["Im_PiEM_exact"] > 0.0 for s in samples if s["Q"] < Q_unit)),
            "negative_above_ceiling": bool(all(s["Im_PiEM_exact"] < 0.0 for s in samples if s["Q"] > Q_unit)),
        }

    # Nearest first-sheet complex-conjugate zero pair of continuum K0(z) (verified by adaptive quad)
    far_poles: dict[str, Any] = {}
    for label, x0_v, guess in [
        ("x0_0p25", 0.25, (-17.3, -99.9)),
        ("x0_0p50", 0.50, (-15.6, -102.0)),
    ]:
        def _k0_c(z: complex) -> complex:
            arg = x0_v + U_PTS * z
            return complex(np.sum(DW_WTS * (j52(arg) + (8.0 / 3.0) * U_PTS * z * j32(arg))))

        sol = spo.root(lambda xy: [_k0_c(xy[0] + 1j * xy[1]).real, _k0_c(xy[0] + 1j * xy[1]).imag], list(guess), tol=1e-13)
        zc = complex(sol.x[0], sol.x[1])
        re_ad, _ = spi.quad(
            lambda w: (j52(x0_v + 0.25 * (1.0 - w * w) * zc) + (8.0 / 3.0) * 0.25 * (1.0 - w * w) * zc * j32(x0_v + 0.25 * (1.0 - w * w) * zc)).real,
            0.0,
            1.0,
            epsabs=1e-13,
            epsrel=1e-12,
            limit=200,
        )
        im_ad, _ = spi.quad(
            lambda w: (j52(x0_v + 0.25 * (1.0 - w * w) * zc) + (8.0 / 3.0) * 0.25 * (1.0 - w * w) * zc * j32(x0_v + 0.25 * (1.0 - w * w) * zc)).imag,
            0.0,
            1.0,
            epsabs=1e-13,
            epsrel=1e-12,
            limit=200,
        )
        far_poles[label] = {
            "x0": x0_v,
            "z_cplx_re": float(zc.real),
            "z_cplx_im": float(zc.imag),
            "mod_z_cplx": float(abs(zc)),
            "sqrt_mod_z_over_Lam": float(math.sqrt(abs(zc))),
            "adapt_quad_residual": float(abs(complex(re_ad, im_ad))),
            "solver_converged": bool(sol.success and abs(complex(re_ad, im_ad)) < 1e-12),
        }

    return {
        "maxwell_lorentzian_cut": cut_rows,
        "spin0_far_uv_complex_poles": far_poles,
    }


def _certify_cw_potential(
    n_s: int,
    n_f: int,
    x0_val: float,
    yB: float,
    yF: float,
    xb: float,
    cs: float,
    cf: float,
) -> dict[str, Any]:
    """
    Evaluate 5D CW potential on the exact same operator (including 5D spatial
    Jacobian c_i^{-4}) and certify global non-negativity via the exact analytical
    convexity theorem V(u) = u [G(u) - G(xb) - G'(xb)(u - xb)], G''(u) > 0,
    with secondary numerical cross-check against direct V_1(u) + c_2 u + c_4 u^2.
    """
    w_b = n_s * (cs ** -4)
    w_f = 2.0 * n_f * (cf ** -4)
    vac_core = float(-(w_b - w_f) * float(j72(x0_val)))

    def _V1(u: Any) -> Any:
        return -w_b * (j72(x0_val + yB ** 2 * u) - j72(x0_val)) + w_f * (j72(x0_val + yF ** 2 * u) - j72(x0_val))

    def _V1p(u: Any) -> Any:
        return w_b * (yB ** 2) * j52(x0_val + yB ** 2 * u) - w_f * (yF ** 2) * j52(x0_val + yF ** 2 * u)

    def _V1pp(u: Any) -> Any:
        return -w_b * (yB ** 4) * j32(x0_val + yB ** 2 * u) + w_f * (yF ** 4) * j32(x0_val + yF ** 2 * u)

    v1_xb = float(_V1(xb))
    v1p_xb = float(_V1p(xb))
    c4 = (v1_xb - xb * v1p_xb) / (xb ** 2)
    c2 = -v1p_xb - 2.0 * c4 * xb

    def _V(u: Any) -> Any:
        return _V1(u) + c2 * u + c4 * (u ** 2)

    vp0 = float(_V1p(0.0) + c2)
    vpp0_sigma = 2.0 * vp0
    vpp_u_xb = float(_V1pp(xb) + 2.0 * c4)
    vppsb_sigma = 4.0 * xb * vpp_u_xb

    # Analytical convexity theorem applies when w_b == w_f (exact 4-vs-4 volume-matched DOF) and yB > yF:
    #   G(u) = w_b * int_{yF^2}^{yB^2} J52(x0 + t u) dt
    #   G'(u) = -w_b * int_{yF^2}^{yB^2} t J32(x0 + t u) dt < 0  =>  c4 = -G'(xb) > 0
    #   G''(u) = +w_b * int_{yF^2}^{yB^2} t^2 J12(x0 + t u) dt > 0 everywhere on u >= 0.
    # Cross-check G(u) representation numerically at u in [0.1, 0.2, 0.4, 1.0, 5.0]
    equal_dof_vol = bool(abs(w_b - w_f) < TOL_WARD and w_b > 0.0)
    convex_theorem_holds = bool(equal_dof_vol and yB > yF)
    g_rep_max_err = 0.0
    g_pp_min_checked = 0.0
    if equal_dof_vol:
        def _G(u_v: float) -> float:
            val, _ = spi.quad(lambda t: w_b * float(j52(x0_val + t * u_v)), yF ** 2, yB ** 2, epsabs=1e-14, epsrel=1e-13)
            return float(val)

        def _Gp(u_v: float) -> float:
            val, _ = spi.quad(lambda t: -w_b * t * float(j32(x0_val + t * u_v)), yF ** 2, yB ** 2, epsabs=1e-14, epsrel=1e-13)
            return float(val)

        def _Gpp(u_v: float) -> float:
            val, _ = spi.quad(lambda t: w_b * t * t * float(j12(x0_val + t * u_v)), yF ** 2, yB ** 2, epsabs=1e-14, epsrel=1e-13)
            return float(val)

        g_xb = _G(xb)
        gp_xb = _Gp(xb)
        errs = [abs(float(_V(uv)) - uv * (_G(uv) - g_xb - gp_xb * (uv - xb))) for uv in [0.1, 0.2, xb, 1.0, 5.0]]
        g_rep_max_err = float(max(errs + [abs(c4 + gp_xb)]))
        g_pp_min_checked = float(min(_Gpp(uv) for uv in [0.0, 0.1, xb, 1.0, 5.0]))

    u_diag = np.linspace(0.0, 20.0, 4001)
    v_diag_min = float(np.min(_V(u_diag)))

    return {
        "vac_energy_core_Lambda0": vac_core,
        "c2": float(c2),
        "c4": float(c4),
        "V_u_prime_0": float(vp0),
        "Vpp_sigma_0": float(vpp0_sigma),
        "Vpp_sigma_xb": float(vppsb_sigma),
        "equal_dof_volume_matched": equal_dof_vol,
        "analytical_convexity_theorem_holds": convex_theorem_holds,
        "G_rep_cross_check_max_err": g_rep_max_err,
        "G_pp_min_checked": g_pp_min_checked,
        "v_diag_min_0_20": v_diag_min,
        "cw_global_certified": bool(
            convex_theorem_holds
            and g_rep_max_err < 1e-12
            and g_pp_min_checked > 0.0
            and c4 > 0.0
            and vpp0_sigma > 0.0
            and vppsb_sigma > 0.0
            and abs(vac_core) < TOL_WARD
        ),
    }


def _evaluate_candidate(
    name: str,
    *,
    control_type: str,
    n_s: int,
    n_f: int,
    x0_val: float,
    xi_R: float,
    yB: float,
    yF: float,
    xb: float,
    cs: float,
    cf: float,
    ward_em_sym_max: float,
    propagator_mode: str = "exact_nonlocal",
    stelle_M2_sq: float | None = None,
) -> dict[str, Any]:
    """
    Evaluate a candidate or paired control through the unified 5D single-operator
    gravity, Maxwell, lightcone/birefringence, and Coleman-Weinberg pipeline.
    """
    # Anisotropic 5D spatial volume Jacobian c_i^{-4} in temporal momentum q=(q0, 0,0,0,0)
    ns_gr = n_s * (cs ** -4)
    nf_gr = n_f * (cf ** -4)
    # In 5D Maxwell, E^2 scales as c_i^{-2} and B^2 scales as 1
    ns_em_E = n_s * (cs ** -2)
    nf_em_E = n_f * (cf ** -2)

    j72_x0 = float(j72(x0_val))
    j52_x0 = float(j52(x0_val))
    j32_x0 = float(j32(x0_val))
    j12_x0 = float(j12(x0_val))
    jm12_x0 = float(jm12(x0_val))

    vac_core = float(-(ns_gr - 2.0 * nf_gr) * j72_x0)
    ward_P1_err = float(abs(-0.5 * (ns_gr - 2.0 * nf_gr) * j72_x0))
    ward_P0w_err = float(abs(-0.125 * (ns_gr - 2.0 * nf_gr) * j72_x0))
    ward_EM_err = float(ward_em_sym_max)

    # Exact spin-2, spin-0 (IBP cancellation-free form), and photon kernels on 128 & 256 nodes
    def _make_kernels(dw: np.ndarray, u: np.ndarray, w2: np.ndarray) -> tuple[Any, Any, Any]:
        w2_wt = ns_gr * w2 + nf_gr * (8.0 * u - 1.0)
        wem_wt = 0.5 * ns_em_E * w2 + nf_em_E * (4.0 * u)
        # Cancellation-free IBP form of K0(z) for general (ns_gr, nf_gr, xi_R):
        #   const_xi = (10/3) ns_gr xi_R J52(x0)
        #   A5(w)    = (2/3) * [ (ns_gr*(1 - 8 xi_R) - 0.5 nf_gr) + (-1.5 ns_gr + 3 nf_gr) w^2 ]
        #   A3(w)    = (2/3) * [ 2 ns_gr u + ns_gr*(-4 xi_R + 8 xi_R^2) ]
        const_xi = (10.0 / 3.0) * ns_gr * xi_R * j52_x0
        a5_wt = (2.0 / 3.0) * ((ns_gr * (1.0 - 8.0 * xi_R) - 0.5 * nf_gr) + (-1.5 * ns_gr + 3.0 * nf_gr) * w2)
        a3_wt = (2.0 / 3.0) * (2.0 * ns_gr * u + ns_gr * (-4.0 * xi_R + 8.0 * xi_R ** 2))

        def _k2(z: Any) -> Any:
            return np.sum(dw * w2_wt * j52(x0_val + u * z)) - 2.0 * ns_gr * xi_R * j52_x0

        def _k0(z: Any) -> Any:
            arg = x0_val + u * z
            return const_xi + np.sum(dw * (a5_wt * j52(arg) + a3_wt * z * j32(arg)))

        def _em(z: Any) -> Any:
            return np.sum(dw * wem_wt * j32(x0_val + u * z))

        return _k2, _k0, _em

    K2_ex, K0_ex, EM_ex = _make_kernels(DW_WTS, U_PTS, W2_PTS)
    K2_ref, K0_ref, EM_ref = _make_kernels(DW_WTS_REF, U_PTS_REF, W2_PTS_REF)

    k2_0 = float(np.real(K2_ex(0.0)))
    k0_0 = float(np.real(K0_ex(0.0)))
    em_0 = float(np.real(EM_ex(0.0)))

    # Analytical z=0 slopes for local O(q^4) Taylor extrapolation control
    w2_wt_128 = ns_gr * W2_PTS + nf_gr * (8.0 * U_PTS - 1.0)
    wem_wt_128 = 0.5 * ns_em_E * W2_PTS + nf_em_E * (4.0 * U_PTS)
    a5_wt_128 = (2.0 / 3.0) * ((ns_gr * (1.0 - 8.0 * xi_R) - 0.5 * nf_gr) + (-1.5 * ns_gr + 3.0 * nf_gr) * W2_PTS)
    a3_wt_128 = (2.0 / 3.0) * (2.0 * ns_gr * U_PTS + ns_gr * (-4.0 * xi_R + 8.0 * xi_R ** 2))

    k2_p0 = float(-np.sum(DW_WTS * w2_wt_128 * U_PTS) * j32_x0)
    k0_p0 = float(np.sum(DW_WTS * (a3_wt_128 - U_PTS * a5_wt_128)) * j32_x0)
    em_p0 = float(-np.sum(DW_WTS * wem_wt_128 * U_PTS) * j12_x0)

    # Analytical derivative upper bounds M1 on circle |z - center| = radius
    def _m1_bounds(center_re: float, radius: float) -> tuple[float, float, float]:
        w_min = x0_val + 0.25 * min(0.0, center_re - radius)
        z_max = abs(center_re) + radius
        e0 = math.sqrt(math.pi) * math.exp(-2.0 * math.sqrt(w_min))
        e1 = e0 / math.sqrt(w_min)
        # Triangle-inequality analytical bounds on polynomial weights over w in [0, 1], u in [0, 1/4]
        w2_max = abs(ns_gr) + abs(nf_gr) + abs(2.0 * nf_gr - ns_gr)  # safe upper bound on |W2(w)|
        wem_max = 0.5 * abs(ns_em_E) + abs(nf_em_E)
        a5_c0 = (2.0 / 3.0) * (ns_gr * (1.0 - 8.0 * xi_R) - 0.5 * nf_gr)
        a5_c2 = (2.0 / 3.0) * (-1.5 * ns_gr + 3.0 * nf_gr)
        a5_max = abs(a5_c0) + abs(a5_c2)
        a3_max = (2.0 / 3.0) * (0.5 * abs(ns_gr) + abs(ns_gr * (-4.0 * xi_R + 8.0 * xi_R ** 2)))
        m1_k2 = 0.25 * w2_max * e0
        m1_em = 0.25 * wem_max * e1
        m1_k0 = (a3_max + 0.25 * a5_max) * e0 + 0.25 * z_max * a3_max * e1
        return m1_k2, m1_k0, m1_em

    if propagator_mode == "exact_nonlocal":
        K2_fn, K0_fn, EM_fn = K2_ex, K0_ex, EM_ex
        K2_fn_ref, K0_fn_ref, EM_fn_ref = K2_ref, K0_ref, EM_ref
    elif propagator_mode == "local_O_q4_truncation":
        K2_fn = K2_fn_ref = lambda z: k2_0 + k2_p0 * z
        K0_fn = K0_fn_ref = lambda z: k0_0 + k0_p0 * z
        EM_fn = EM_fn_ref = lambda z: em_0 + em_p0 * z
    elif propagator_mode == "stelle_timelike_C2_ghost":
        if stelle_M2_sq is None or stelle_M2_sq <= 0.0:
            raise ValueError("stelle_M2_sq must be positive")
        K2_fn = K2_fn_ref = lambda z: k2_0 * (1.0 + z / stelle_M2_sq)
        K0_fn, K0_fn_ref = K0_ex, K0_ref
        EM_fn, EM_fn_ref = EM_ex, EM_ref
    else:
        raise ValueError(f"Unknown propagator_mode: {propagator_mode}")

    M53_coeff = float(np.real(K2_fn(0.0)))
    Z_EM_coeff = float(2.0 * np.real(EM_fn(0.0)))
    eh_ratio_err = float(abs((k0_0 / k2_0) - 1.0)) if abs(k2_0) > 1e-15 else float("inf")

    # Certified Argument Principle contour checks on |z| <= R_disk = min(1.0, 0.95 * 4 x0)
    z_cut = 4.0 * x0_val
    R_disk = float(min(1.0, 0.95 * z_cut))
    m1_k2_ex, m1_k0_ex, m1_em_ex = _m1_bounds(0.0, R_disk)
    if propagator_mode == "local_O_q4_truncation":
        m1_k2, m1_k0, m1_em = abs(k2_p0), abs(k0_p0), abs(em_p0)
    elif propagator_mode == "stelle_timelike_C2_ghost":
        m1_k2, m1_k0, m1_em = abs(k2_0 / float(stelle_M2_sq)), m1_k0_ex, m1_em_ex
    else:
        m1_k2, m1_k0, m1_em = m1_k2_ex, m1_k0_ex, m1_em_ex

    cert_k2 = _certified_argument_principle(K2_fn, K2_fn_ref, m1_k2, 0.0j, R_disk, n_pts=2048)
    cert_k0 = _certified_argument_principle(K0_fn, K0_fn_ref, m1_k0, 0.0j, R_disk, n_pts=2048)
    cert_em = _certified_argument_principle(EM_fn, EM_fn_ref, m1_em, 0.0j, R_disk, n_pts=2048)

    # Full real-axis root isolation ALL THE WAY from the exact branch edge -4*x0 to Z_SPACELIKE_MAX
    # (plus asymptotic check at z = 1000) returning ALL real sign-change zeros.
    z_real_grid = np.concatenate([
        np.linspace(-z_cut, 0.0, 1001, endpoint=False),
        np.linspace(0.0, Z_SPACELIKE_MAX, 2001),
    ])
    z_space_grid = np.linspace(0.0, Z_SPACELIKE_MAX, 2001)

    def _eval_real_safe(fn: Any, z_v: float) -> float:
        # At exact edge z = -4*x0, clip tiny negative floating-point roundoff in x0 + u z >= 0
        if abs(z_v + z_cut) < 1e-14:
            return float(np.real(fn(-z_cut + 1e-15)))
        return float(np.real(fn(z_v)))

    k2_real = np.array([_eval_real_safe(K2_fn, float(z)) for z in z_real_grid])
    k0_real = np.array([_eval_real_safe(K0_fn, float(z)) for z in z_real_grid])
    k0_space = np.array([_eval_real_safe(K0_fn, float(z)) for z in z_space_grid])
    em_real = np.array([_eval_real_safe(EM_fn, float(z)) for z in z_real_grid])

    k2_asymp = _eval_real_safe(K2_fn, Z_SPACELIKE_ASYMP)
    k0_asymp = _eval_real_safe(K0_fn, Z_SPACELIKE_ASYMP)
    em_asymp = _eval_real_safe(EM_fn, Z_SPACELIKE_ASYMP)

    min_k2_real = float(min(float(np.min(k2_real)), k2_asymp))
    min_k0_space = float(min(float(np.min(k0_space)), k0_asymp))
    min_em_real = float(min(float(np.min(em_real)), em_asymp))

    def _find_all_real_zeros(grid: np.ndarray, vals: np.ndarray, fn: Any) -> list[dict[str, float]]:
        zeros: list[dict[str, float]] = []
        for idx in range(len(grid) - 1):
            v0, v1 = float(vals[idx]), float(vals[idx + 1])
            if v0 * v1 <= 0.0:
                if v0 == 0.0:
                    z_r = float(grid[idx])
                elif v1 == 0.0:
                    z_r = float(grid[idx + 1])
                else:
                    z_r = float(spo.brentq(lambda z: _eval_real_safe(fn, float(z)), float(grid[idx]), float(grid[idx + 1]), xtol=1e-13))
                if zeros and abs(z_r - zeros[-1]["z_root"]) < 1e-8:
                    continue
                eps_fd = 1e-6
                z_lo_fd = max(-z_cut + 1e-12, z_r - eps_fd)
                z_hi_fd = z_r + eps_fd
                slope = float((_eval_real_safe(fn, z_hi_fd) - _eval_real_safe(fn, z_lo_fd)) / (z_hi_fd - z_lo_fd))
                zeros.append({"z_root": z_r, "slope": slope})
        return zeros

    zeros_k2 = _find_all_real_zeros(z_real_grid, k2_real, K2_fn)
    zeros_k0 = _find_all_real_zeros(z_real_grid, k0_real, K0_fn)
    zeros_em = _find_all_real_zeros(z_real_grid, em_real, EM_fn)

    # Inverse-propagator slopes d(D^{-1})/dz and actual propagator residues Res(D) = 1 / (d D^{-1}/dz)
    for z_rec in zeros_k2:
        inv_sl = 0.25 * z_rec["z_root"] * z_rec["slope"]
        z_rec["inv_prop_slope"] = float(inv_sl)
        z_rec["prop_residue"] = float(1.0 / inv_sl) if abs(inv_sl) > 1e-15 else float("nan")
    for z_rec in zeros_k0:
        inv_sl = -0.75 * z_rec["z_root"] * z_rec["slope"]
        z_rec["inv_prop_slope"] = float(inv_sl)
        z_rec["prop_residue"] = float(1.0 / inv_sl) if abs(inv_sl) > 1e-15 else float("nan")
        z_rec["M_over_Lam"] = float(math.sqrt(-z_rec["z_root"])) if z_rec["z_root"] < 0.0 else 0.0
    for z_rec in zeros_em:
        inv_sl = z_rec["z_root"] * z_rec["slope"]
        z_rec["inv_prop_slope"] = float(inv_sl)
        z_rec["prop_residue"] = float(1.0 / inv_sl) if abs(inv_sl) > 1e-15 else float("nan")

    # Spin-0 subthreshold check: zero poles inside |z| <= R_disk, strictly positive on z >= 0,
    # and every real zero on [-4 x0, Z_SPACELIKE_MAX] must be a healthy above-cutoff scalaron
    # (z_root < -R_disk, prop_residue > 0, M_sc > Lambda).
    spin0_real_zeros_ok = all(
        (zr["z_root"] < -R_disk and zr["prop_residue"] > 0.0 and zr["M_over_Lam"] > 1.0)
        for zr in zeros_k0
    )

    # 4. O(F^4) Euler-Heisenberg positivity, core birefringence, and weak-B0 velocity shift (dv = -c_{F,G} B0^2 / Z_EM)
    cF_M = float((0.5 * n_s * (7.0 / 45.0) + n_f * (8.0 / 45.0)) * jm12_x0)
    cG_M = float((0.5 * n_s * (1.0 / 45.0) + n_f * (14.0 / 45.0)) * jm12_x0)
    biref_ratio = float(cG_M / cF_M) if abs(cF_M) > 1e-15 else float("inf")
    # Exact weak-B0 velocity shift coeff (dv/c = coeff * B0^2): coeff = -c_{F,G} / Z_EM (derived in P49A P4)
    weak_B0_dv_perp_coeff = float(-cF_M / Z_EM_coeff) if Z_EM_coeff > 0.0 else float("inf")
    weak_B0_dv_par_coeff = float(-cG_M / Z_EM_coeff) if Z_EM_coeff > 0.0 else float("inf")
    weak_B0_dv_max_coeff = float(max(weak_B0_dv_perp_coeff, weak_B0_dv_par_coeff))

    # 5. Exact 5D anisotropic lightcone speeds derived from the exact P49A P5 species weights:
    #    w_s_em = n_s / 6, w_f_em = 2 n_f / 3; g_s_gr = 2 n_s (1/6 - xi_R), g_f_gr = n_f / 3
    w_s_em = n_s / 6.0
    w_f_em = 2.0 * n_f / 3.0
    c_gamma_sq = (w_s_em + w_f_em) / (w_s_em * (cs ** -2) + w_f_em * (cf ** -2))
    g_s_gr = 2.0 * n_s * (1.0 / 6.0 - xi_R)
    g_f_gr = n_f / 3.0
    c_GW_sq = (g_s_gr * (cs ** -2) + g_f_gr * (cf ** -2)) / (g_s_gr * (cs ** -4) + g_f_gr * (cf ** -4))
    c_gamma = float(math.sqrt(c_gamma_sq)) if c_gamma_sq > 0.0 else float("nan")
    c_GW = float(math.sqrt(c_GW_sq)) if c_GW_sq > 0.0 else float("nan")
    rel_speed_split = float(abs(c_GW - c_gamma) / c_gamma)
    # Vacuum Cherenkov stability: no charged species may exceed photon speed => c_gamma - max(cs, cf) >= 0
    cherenkov_margin = float(c_gamma - max(cs, cf))

    # 6. Single-operator 5D Coleman-Weinberg triple-well with analytical convexity theorem
    cw_info = _certify_cw_potential(n_s=n_s, n_f=n_f, x0_val=x0_val, yB=yB, yF=yF, xb=xb, cs=cs, cf=cf)

    return {
        "name": name,
        "control_type": control_type,
        "params": {
            "n_s": n_s,
            "n_f": n_f,
            "x0": x0_val,
            "xi_R": xi_R,
            "yB": yB,
            "yF": yF,
            "xb": xb,
            "cs": cs,
            "cf": cf,
            "propagator_mode": propagator_mode,
            "stelle_M2_sq": stelle_M2_sq,
        },
        "gravity_ir": {
            "M53_coeff": M53_coeff,
            "K0_0": k0_0,
            "eh_ratio_err": eh_ratio_err,
            "vac_energy_core_Lambda0": vac_core,
            "ward_P1_err": ward_P1_err,
            "ward_P0w_err": ward_P0w_err,
        },
        "gravity_uv": {
            "R_disk": R_disk,
            "contour_K2": cert_k2,
            "contour_K0": cert_k0,
            "min_K2_real": min_k2_real,
            "min_K0_spacelike": min_k0_space,
            "K2_at_z1000": k2_asymp,
            "K0_at_z1000": k0_asymp,
            "real_zeros_K2": zeros_k2,
            "real_zeros_K0": zeros_k0,
            "spin0_real_zeros_ok": spin0_real_zeros_ok,
        },
        "maxwell": {
            "ward_EM_err": ward_EM_err,
            "Z_EM_coeff": Z_EM_coeff,
            "contour_EM": cert_em,
            "min_EM_real": min_em_real,
            "EM_at_z1000": em_asymp,
            "real_zeros_EM": zeros_em,
            "cF_M": cF_M,
            "cG_M": cG_M,
            "biref_ratio_cG_over_cF": biref_ratio,
            "weak_B0_dv_perp_coeff": weak_B0_dv_perp_coeff,
            "weak_B0_dv_par_coeff": weak_B0_dv_par_coeff,
            "weak_B0_dv_max_coeff": weak_B0_dv_max_coeff,
        },
        "lightcone": {
            "c_gamma": c_gamma,
            "c_GW": c_GW,
            "rel_speed_split": rel_speed_split,
            "cherenkov_margin": cherenkov_margin,
        },
        "cw": cw_info,
    }


def run_p49b_numerics(p49a: dict[str, Any]) -> dict[str, Any]:
    quad_check = _cross_check_independent_quadrature(x0_val=0.5)
    scalaron_thresh = _find_scalaron_detachment_threshold()
    uv_bounds = _check_lorentzian_maxwell_cut_and_far_uv_poles()

    # Certified shifted complex disks |z - 4| <= R_sh (with full Lipschitz chord certificate)
    shifted_checks: dict[str, Any] = {}
    for label, x0_v, r_sh in [("x0_0p25", 0.25, 4.95), ("x0_0p50", 0.50, 5.90)]:
        k2_128 = lambda z, x0_v=x0_v: np.sum(DW_WTS * j52(x0_v + U_PTS * z))
        k2_256 = lambda z, x0_v=x0_v: np.sum(DW_WTS_REF * j52(x0_v + U_PTS_REF * z))
        k0_128 = lambda z, x0_v=x0_v: np.sum(DW_WTS * (j52(x0_v + U_PTS * z) + (8.0 / 3.0) * U_PTS * z * j32(x0_v + U_PTS * z)))
        k0_256 = lambda z, x0_v=x0_v: np.sum(DW_WTS_REF * (j52(x0_v + U_PTS_REF * z) + (8.0 / 3.0) * U_PTS_REF * z * j32(x0_v + U_PTS_REF * z)))
        em_128 = lambda z, x0_v=x0_v: np.sum(DW_WTS * j32(x0_v + U_PTS * z))
        em_256 = lambda z, x0_v=x0_v: np.sum(DW_WTS_REF * j32(x0_v + U_PTS_REF * z))

        w_min = x0_v + 0.25 * min(0.0, 4.0 - r_sh)
        z_max = 4.0 + r_sh
        e0 = math.sqrt(math.pi) * math.exp(-2.0 * math.sqrt(w_min))
        e1 = e0 / math.sqrt(w_min)
        m1_k2 = 0.25 * e0
        m1_em = 0.25 * e1
        m1_k0 = (5.0 / 12.0) * e0 + (1.0 / 6.0) * z_max * e1

        shifted_checks[label] = {
            "center": 4.0,
            "radius": r_sh,
            "K2": _certified_argument_principle(k2_128, k2_256, m1_k2, 4.0 + 0.0j, r_sh, n_pts=16384),
            "K0": _certified_argument_principle(k0_128, k0_256, m1_k0, 4.0 + 0.0j, r_sh, n_pts=16384),
            "EM": _certified_argument_principle(em_128, em_256, m1_em, 4.0 + 0.0j, r_sh, n_pts=16384),
        }

    ward_em_sym = float(p49a["ward_EM_sym_max"])
    candidates = [
        _evaluate_candidate(
            "Viable_PureEH_SubThreshold_x0_0p25",
            control_type="viable_regime",
            n_s=2, n_f=1, x0_val=0.25, xi_R=0.0, yB=2.0, yF=1.0, xb=0.4, cs=1.0, cf=1.0,
            ward_em_sym_max=ward_em_sym, propagator_mode="exact_nonlocal",
        ),
        _evaluate_candidate(
            "Viable_HealthyScalaron_x0_0p50",
            control_type="viable_regime",
            n_s=2, n_f=1, x0_val=0.50, xi_R=0.0, yB=2.0, yF=1.0, xb=0.4, cs=1.0, cf=1.0,
            ward_em_sym_max=ward_em_sym, propagator_mode="exact_nonlocal",
        ),
        _evaluate_candidate(
            "Kill_PureDirac_NoScalars",
            control_type="physical_parameter_control",
            n_s=0, n_f=1, x0_val=0.25, xi_R=0.0, yB=2.0, yF=1.0, xb=0.4, cs=1.0, cf=1.0,
            ward_em_sym_max=ward_em_sym, propagator_mode="exact_nonlocal",
        ),
        _evaluate_candidate(
            "Control_Injected_Stelle_C2_Spin2Ghost",
            control_type="injected_pole_detector_control",
            n_s=2, n_f=1, x0_val=0.25, xi_R=0.0, yB=2.0, yF=1.0, xb=0.4, cs=1.0, cf=1.0,
            ward_em_sym_max=ward_em_sym, propagator_mode="stelle_timelike_C2_ghost",
            stelle_M2_sq=0.50,
        ),
        _evaluate_candidate(
            "Kill_Conformal5D_Scalar_Xi3over16",
            control_type="physical_parameter_control",
            n_s=2, n_f=1, x0_val=0.25, xi_R=3.0 / 16.0, yB=2.0, yF=1.0, xb=0.4, cs=1.0, cf=1.0,
            ward_em_sym_max=ward_em_sym, propagator_mode="exact_nonlocal",
        ),
        _evaluate_candidate(
            "Control_Local_Oq4_Extrapolation",
            control_type="local_taylor_extrapolation_control",
            n_s=2, n_f=1, x0_val=0.25, xi_R=0.0, yB=2.0, yF=1.0, xb=0.4, cs=1.0, cf=1.0,
            ward_em_sym_max=ward_em_sym, propagator_mode="local_O_q4_truncation",
        ),
        _evaluate_candidate(
            "Kill_UnequalSpeeds_cs_ne_cf",
            control_type="physical_parameter_control",
            n_s=2, n_f=1, x0_val=0.25, xi_R=0.0, yB=2.0, yF=1.0, xb=0.4, cs=1.0, cf=1.05,
            ward_em_sym_max=ward_em_sym, propagator_mode="exact_nonlocal",
        ),
        _evaluate_candidate(
            "Kill_WrongSign_Yukawa_yB_lt_yF",
            control_type="physical_parameter_control",
            n_s=2, n_f=1, x0_val=0.25, xi_R=0.0, yB=0.5, yF=1.0, xb=0.4, cs=1.0, cf=1.0,
            ward_em_sym_max=ward_em_sym, propagator_mode="exact_nonlocal",
        ),
    ]

    return {
        "independent_quadrature_check": quad_check,
        "scalaron_detachment_threshold": scalaron_thresh,
        "continuum_proxy_uv_boundaries": uv_bounds,
        "shifted_complex_disk_checks": shifted_checks,
        "candidates": {c["name"]: c for c in candidates},
        "candidate_order": [c["name"] for c in candidates],
    }


# ==============================================================================
# P49C: UNIFORM 5-GATE DERIVED VERDICT MATRIX (SUB-CUTOFF EFT DOMAIN)
# ==============================================================================
EXPECTED_GATE_MATRIX: dict[str, tuple[bool, bool, bool, bool, bool]] = {
    "Viable_PureEH_SubThreshold_x0_0p25": (True, True, True, True, True),
    "Viable_HealthyScalaron_x0_0p50": (True, True, True, True, True),
    "Kill_PureDirac_NoScalars": (False, False, True, False, False),
    "Control_Injected_Stelle_C2_Spin2Ghost": (True, False, True, True, True),
    "Kill_Conformal5D_Scalar_Xi3over16": (True, False, True, True, True),
    "Control_Local_Oq4_Extrapolation": (True, False, False, True, True),
    "Kill_UnequalSpeeds_cs_ne_cf": (False, True, True, False, False),
    "Kill_WrongSign_Yukawa_yB_lt_yF": (True, True, True, True, False),
}


def derive_p49c_matrix(p49a: dict[str, Any], p49b: dict[str, Any]) -> dict[str, Any]:
    rows: list[dict[str, Any]] = []
    for name in p49b["candidate_order"]:
        c = p49b["candidates"][name]
        gi = c["gravity_ir"]
        gu = c["gravity_uv"]
        mx = c["maxwell"]
        lc = c["lightcone"]
        cw = c["cw"]

        g1 = bool(
            gi["M53_coeff"] > 0.0
            and gi["eh_ratio_err"] < TOL_RATIO
            and gi["ward_P1_err"] < TOL_WARD
            and gi["ward_P0w_err"] < TOL_WARD
            and abs(gi["vac_energy_core_Lambda0"]) < TOL_WARD
        )
        g2 = bool(
            gu["contour_K2"]["certified"]
            and gu["contour_K0"]["certified"]
            and round(gu["contour_K2"]["winding"]) == 0
            and gu["min_K2_real"] > 0.0
            and len(gu["real_zeros_K2"]) == 0
            and round(gu["contour_K0"]["winding"]) == 0
            and gu["min_K0_spacelike"] > 0.0
            and gu["spin0_real_zeros_ok"]
        )
        g3 = bool(
            mx["contour_EM"]["certified"]
            and mx["ward_EM_err"] < TOL_WARD
            and mx["Z_EM_coeff"] > 0.0
            and round(mx["contour_EM"]["winding"]) == 0
            and mx["min_EM_real"] > 0.0
            and len(mx["real_zeros_EM"]) == 0
            and mx["cF_M"] > 0.0
            and mx["cG_M"] > 0.0
        )
        g4 = bool(
            lc["rel_speed_split"] < TOL_GW170817
            and lc["cherenkov_margin"] >= -TOL_GW170817
            and abs(mx["biref_ratio_cG_over_cF"] - 1.0) < TOL_RATIO
            and mx["weak_B0_dv_max_coeff"] < 0.0
        )
        g5 = bool(cw["cw_global_certified"])

        all_pass = g1 and g2 and g3 and g4 and g5
        verdict = "VIABLE_SUBCUTOFF_EFT" if all_pass else "KILLED_SCOPED"
        rows.append(
            {
                "candidate": name,
                "control_type": c["control_type"],
                "verdict": verdict,
                "G1_EH_ward_and_sign": g1,
                "G2_subcutoff_gravity_no_ghost_tachyon": g2,
                "G3_subcutoff_maxwell_ward_positivity": g3,
                "G4_shared_lightcone_and_core_nonbiref": g4,
                "G5_single_operator_CW_convex_certified": g5,
            }
        )

    observed_matrix = {
        r["candidate"]: (
            r["G1_EH_ward_and_sign"],
            r["G2_subcutoff_gravity_no_ghost_tachyon"],
            r["G3_subcutoff_maxwell_ward_positivity"],
            r["G4_shared_lightcone_and_core_nonbiref"],
            r["G5_single_operator_CW_convex_certified"],
        )
        for r in rows
    }
    full_matrix_exact_match = observed_matrix == EXPECTED_GATE_MATRIX
    gate_keys = [
        "G1_EH_ward_and_sign",
        "G2_subcutoff_gravity_no_ghost_tachyon",
        "G3_subcutoff_maxwell_ward_positivity",
        "G4_shared_lightcone_and_core_nonbiref",
        "G5_single_operator_CW_convex_certified",
    ]
    each_gate_discriminated = all(
        any((not r[gk]) for r in rows if r["control_type"] != "viable_regime") for gk in gate_keys
    )
    return {
        "rows": rows,
        "full_8x5_matrix_matches_expected": bool(full_matrix_exact_match),
        "each_gate_discriminated": bool(each_gate_discriminated),
    }


def format_stdout(payload: dict[str, Any]) -> str:
    p49a = payload["modules"]["P49A"]
    p49b = payload["modules"]["P49B"]
    p49c = payload["modules"]["P49C"]
    qc = p49b["independent_quadrature_check"]
    st = p49b["scalaron_detachment_threshold"]
    uv = p49b["continuum_proxy_uv_boundaries"]
    v25 = p49b["candidates"]["Viable_PureEH_SubThreshold_x0_0p25"]
    v50 = p49b["candidates"]["Viable_HealthyScalaron_x0_0p50"]
    sh25 = p49b["shifted_complex_disk_checks"]["x0_0p25"]
    sh50 = p49b["shifted_complex_disk_checks"]["x0_0p50"]
    sc50 = v50["gravity_uv"]["real_zeros_K0"][0]
    cut25 = uv["maxwell_lorentzian_cut"]["x0_0p25"]
    fp25 = uv["spin0_far_uv_complex_poles"]["x0_0p25"]
    fp50 = uv["spin0_far_uv_complex_poles"]["x0_0p50"]

    lines = [
        "=" * 78,
        "PROBE 49 (STAGE A v2): SINGLE-OPERATOR 5D EH + MAXWELL + CW (SUB-CUTOFF EFT)",
        "=" * 78,
        f"Schema Version   : {payload['schema_version']}",
        (
            f"SymPy Proofs     : {sum(p49a['proofs'].values())}/{len(p49a['proofs'])} PASS "
            f"(BR={p49a['barnes_rivers_traces']}, P0sw={p49a['ward_P0sw_cross_sym']}, BV cRic0={p49a['bv_O_q4_cRic0']}, cR0={p49a['bv_O_q4_cR0']})"
        ),
        (
            f"Indep Quad Check : max_J={qc['max_J_rel_err']:.2e}, 2D(K2={qc['max_K2_independent_2d_rel_err']:.2e}, "
            f"K0={qc['max_K0_independent_2d_rel_err']:.2e}, EM={qc['max_PiEM_independent_2d_rel_err']:.2e}), "
            f"K0(1000)={qc['large_z_K0_vals']['z_1000']:.4e} (err={qc['large_z_K0_adapt_rel_errs']['z_1000']:.2e})"
        ),
        (
            f"Scalaron Thresh  : x0_crit={st['x0_crit']:.10f} (m0*a_crit={st['m0_a_crit']:.10f}; "
            f"edge@0.25={st['K0_edge_at_0p25']:+.6f}, @0.50={st['K0_edge_at_0p50']:+.6f}, adapt_diff={st['max_edge_adapt_diff']:.2e})"
        ),
        (
            f"Proxy UV Bounds  : Maxwell cut Im Pi_EM > 0 on (4x0, {cut25['Q_unit_ceiling']:.3f}) "
            f"(sqrt Q_unit={cut25['sqrt_Q_unit_over_Lam']:.3f}*Lam), flips < 0 above; "
            f"far-UV K0 complex poles at sqrt|z|=({fp25['sqrt_mod_z_over_Lam']:.2f}, {fp50['sqrt_mod_z_over_Lam']:.2f})*Lam"
        ),
        "",
        "--- VIABLE SUB-CUTOFF EFT REGIMES (rho(s) = exp(-a^2/s), n_s = 2 n_f) ---",
        (
            f"  [x0=0.25] M5^3={v25['gravity_ir']['M53_coeff']:.6f}, Z_EM={v25['maxwell']['Z_EM_coeff']:.6f}, "
            f"disk |z|<={v25['gravity_uv']['R_disk']:.2f} N_z=(0,0,0) cert_max="
            f"{max(v25['gravity_uv']['contour_K2']['chord_cert_ratio'], v25['gravity_uv']['contour_K0']['chord_cert_ratio'], v25['maxwell']['contour_EM']['chord_cert_ratio']):.2e}, "
            f"real_zeros_K0=0"
        ),
        (
            f"            Shifted |z-4|<={sh25['radius']:.2f}: N_z=(0,0,0), cert_max="
            f"{max(sh25['K2']['chord_cert_ratio'], sh25['K0']['chord_cert_ratio'], sh25['EM']['chord_cert_ratio']):.2e}; "
            f"CW c4={v25['cw']['c4']:+.4f}, G_rep_err={v25['cw']['G_rep_cross_check_max_err']:.2e}"
        ),
        (
            f"  [x0=0.50] M5^3={v50['gravity_ir']['M53_coeff']:.6f}, Z_EM={v50['maxwell']['Z_EM_coeff']:.6f}, "
            f"disk |z|<={v50['gravity_uv']['R_disk']:.2f} N_z=(0,0,0) cert_max="
            f"{max(v50['gravity_uv']['contour_K2']['chord_cert_ratio'], v50['gravity_uv']['contour_K0']['chord_cert_ratio'], v50['maxwell']['contour_EM']['chord_cert_ratio']):.2e}, "
            f"z_sc={sc50['z_root']:.5f} (M_sc={sc50['M_over_Lam']:.4f}*Lam, invSlope={sc50['inv_prop_slope']:+.4f}, Res={sc50['prop_residue']:+.4f})"
        ),
        (
            f"            Shifted |z-4|<={sh50['radius']:.2f}: N_z=(0,1,0), cert_max="
            f"{max(sh50['K2']['chord_cert_ratio'], sh50['K0']['chord_cert_ratio'], sh50['EM']['chord_cert_ratio']):.2e}; "
            f"CW c4={v50['cw']['c4']:+.4f}, G_rep_err={v50['cw']['G_rep_cross_check_max_err']:.2e}"
        ),
        "",
        "--- P49C DERIVED 8-ROW VERDICT MATRIX (UNIFORM 5-GATE SUB-CUTOFF EFT SCHEMA) ---",
    ]
    for r in p49c["rows"]:
        tag = {
            "viable_regime": "viable",
            "physical_parameter_control": "phys-ctrl",
            "injected_pole_detector_control": "inj-ctrl",
            "local_taylor_extrapolation_control": "extrap-ctrl",
        }[r["control_type"]]
        lines.append(
            f"  [{r['verdict']:20s}] {r['candidate']:37s} ({tag:11s}) | "
            f"G1={int(r['G1_EH_ward_and_sign'])} G2={int(r['G2_subcutoff_gravity_no_ghost_tachyon'])} "
            f"G3={int(r['G3_subcutoff_maxwell_ward_positivity'])} G4={int(r['G4_shared_lightcone_and_core_nonbiref'])} "
            f"G5={int(r['G5_single_operator_CW_convex_certified'])}"
        )
    lines.extend([
        "",
        f"Overall RUN_VALID: {payload['run_valid']}",
        f"Payload SHA-256  : {payload['payload_sha256']}",
    ])
    return "\n".join(lines) + "\n"


def main() -> int:
    t0 = time.perf_counter()
    p49a = run_p49a_sympy_proofs()
    p49b = run_p49b_numerics(p49a)
    p49c = derive_p49c_matrix(p49a, p49b)

    qc = p49b["independent_quadrature_check"]
    st = p49b["scalaron_detachment_threshold"]
    uv = p49b["continuum_proxy_uv_boundaries"]
    sh25 = p49b["shifted_complex_disk_checks"]["x0_0p25"]
    sh50 = p49b["shifted_complex_disk_checks"]["x0_0p50"]
    cands = p49b["candidates"]

    # Check exact P49A vs P49B photon lightcone match on Kill_UnequalSpeeds_cs_ne_cf
    lc_split = cands["Kill_UnequalSpeeds_cs_ne_cf"]["lightcone"]
    cg_expected = math.sqrt(1.0 / ((1.0 / 3.0) * 1.0 ** (-2) + (2.0 / 3.0) * 1.05 ** (-2)))
    cGW_expected = math.sqrt(((2.0 / 3.0) * 1.0 ** (-2) + (1.0 / 3.0) * 1.05 ** (-2)) / ((2.0 / 3.0) * 1.0 ** (-4) + (1.0 / 3.0) * 1.05 ** (-4)))
    p49a_p49b_speed_match = (
        abs(lc_split["c_gamma"] - cg_expected) < 1e-12
        and abs(lc_split["c_GW"] - cGW_expected) < 1e-12
        and lc_split["cherenkov_margin"] < -0.01
    )

    cut25 = uv["maxwell_lorentzian_cut"]["x0_0p25"]
    cut50 = uv["maxwell_lorentzian_cut"]["x0_0p50"]
    fp25 = uv["spin0_far_uv_complex_poles"]["x0_0p25"]
    fp50 = uv["spin0_far_uv_complex_poles"]["x0_0p50"]

    st_stelle = cands["Control_Injected_Stelle_C2_Spin2Ghost"]["gravity_uv"]
    st_conf = cands["Kill_Conformal5D_Scalar_Xi3over16"]["gravity_uv"]
    st_loc_em = cands["Control_Local_Oq4_Extrapolation"]["maxwell"]

    run_valid = bool(
        p49a["all_passed"]
        and qc["all_quad_checks_pass"]
        and st["bracket_certified"]
        and st["max_edge_adapt_diff"] < 1e-13
        and cut25["max_cut_diff"] < 1e-12
        and cut50["max_cut_diff"] < 1e-12
        and cut25["positive_below_ceiling"]
        and cut25["negative_above_ceiling"]
        and cut50["positive_below_ceiling"]
        and cut50["negative_above_ceiling"]
        and fp25["solver_converged"]
        and fp50["solver_converged"]
        and fp25["sqrt_mod_z_over_Lam"] > 9.0
        and fp50["sqrt_mod_z_over_Lam"] > 9.0
        and sh25["K2"]["certified"] and round(sh25["K2"]["winding"]) == 0
        and sh25["K0"]["certified"] and round(sh25["K0"]["winding"]) == 0
        and sh25["EM"]["certified"] and round(sh25["EM"]["winding"]) == 0
        and sh50["K2"]["certified"] and round(sh50["K2"]["winding"]) == 0
        and sh50["K0"]["certified"] and round(sh50["K0"]["winding"]) == 1
        and sh50["EM"]["certified"] and round(sh50["EM"]["winding"]) == 0
        and len(cands["Viable_PureEH_SubThreshold_x0_0p25"]["gravity_uv"]["real_zeros_K0"]) == 0
        and len(cands["Viable_HealthyScalaron_x0_0p50"]["gravity_uv"]["real_zeros_K0"]) == 1
        and cands["Viable_HealthyScalaron_x0_0p50"]["gravity_uv"]["real_zeros_K0"][0]["prop_residue"] > 0.0
        and len(st_stelle["real_zeros_K2"]) == 1
        and st_stelle["real_zeros_K2"][0]["prop_residue"] < 0.0
        and round(st_stelle["contour_K2"]["winding"]) == 1
        and len(st_conf["real_zeros_K2"]) == 1
        and st_conf["real_zeros_K2"][0]["z_root"] > 0.0
        and len(st_loc_em["real_zeros_EM"]) == 1
        and st_loc_em["real_zeros_EM"][0]["z_root"] > 0.0
        and p49a_p49b_speed_match
        and cands["Kill_WrongSign_Yukawa_yB_lt_yF"]["cw"]["c4"] < 0.0
        and abs(cands["Kill_PureDirac_NoScalars"]["maxwell"]["biref_ratio_cG_over_cF"] - 1.75) < 1e-12
        and p49c["full_8x5_matrix_matches_expected"]
        and p49c["each_gate_discriminated"]
    )

    core_payload: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "run_valid": run_valid,
        "script_sha256": _sha256_file(pathlib.Path(__file__)),
        "modules": {"P49A": p49a, "P49B": p49b, "P49C": p49c},
    }
    payload_sha256 = _sha256_bytes(_canonical_json_bytes(core_payload))
    full_payload = dict(core_payload)
    full_payload["runtime_s"] = round(time.perf_counter() - t0, 4)
    full_payload["payload_sha256"] = payload_sha256

    out_text = format_stdout(full_payload)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    pid = os.getpid()
    tmp_json = JSON_OUT.with_name(f"{JSON_OUT.name}.tmp.{pid}")
    tmp_txt = STDOUT_OUT.with_name(f"{STDOUT_OUT.name}.tmp.{pid}")
    json_bytes = (json.dumps(full_payload, indent=2, sort_keys=False, allow_nan=False) + "\n").encode("utf-8")
    txt_bytes = out_text.encode("utf-8")
    tmp_json.write_bytes(json_bytes)
    tmp_txt.write_bytes(txt_bytes)
    os.replace(tmp_json, JSON_OUT)
    os.replace(tmp_txt, STDOUT_OUT)
    # Final digest consistency check on published pair
    if _sha256_file(JSON_OUT) != _sha256_bytes(json_bytes) or _sha256_file(STDOUT_OUT) != _sha256_bytes(txt_bytes):
        sys.stderr.write("Published artifact digest mismatch.\n")
        return 2
    sys.stdout.write(out_text)
    return 0 if run_valid else 1


if __name__ == "__main__":
    raise SystemExit(main())
