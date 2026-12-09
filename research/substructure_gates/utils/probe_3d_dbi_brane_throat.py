#!/usr/bin/env python3
"""
Probe 11: Kill-First 3+1D Relativistic DBI Brane, BIon Throat, Magnetar Birefringence,
and Geometric S^3 (SU(2)) Topological Wrapping Stress Test.

Tests the relativistic Dirac-Born-Infeld (DBI) brane chassis and minimal extensions
directly in true 3+1D with zero Standard Model / QED field axioms imported as inputs
and zero script-level RNG:

  P11A - Exact 3+1D DBI Determinant, Linear Vacuum Seal, Head-On Superposition & BIon Pin:
         * Symbolic 4x4 Minkowski determinant Delta = -det(eta + dw dw^T + f) verified
           in SymPy against an explicit 3D vector identity (all symbolic residuals exported)
           and numerically across 12 deterministic 3+1D field configurations.
         * Verifies exact vacuum seal: single free circular plane wave and two parallel waves
           give Delta = 1, exact linear Maxwell constitutive fields (D = E, H = B), and zero
           scalar conjugate momentum dw-source at any amplitude (note: at dw = 0, the scalar
           conjugate momentum vanishes for any regular EM background).
         * Evaluates algebraic breakdown points on imposed head-on wave superpositions:
           Delta = 1 - 4 E1 E2 (parallel E) and Delta = 1 - 4 E1^2 E2^2 (crossed E).
           Scoped as algebraic superposition checks (not time-dependent collision PDEs).
         * Verifies exact static Callan-Maldacena exterior BIon (nabla w = s * e, s = +/-1,
           requiring Gauss's law and an inner source/boundary): Delta = 1, exact static
           constitutive identities, and exact quadratic fluctuation addition
           +(1/2) e0^2 |delta_e - s nabla delta_w|^2 (exact zero in empty vacuum).

  P11B - 3+1D BIon Exterior Energy, Finite-w Cap vs. LEP < 1e-19 m Wall, & v = 0.99c Boost:
         * High-order quadrature comparison of plain Born-Infeld (w = 0) vs. exterior
           Callan-Maldacena BIon (nabla w = +/- E/E_S) with imposed physical inputs
           (e, E_S, and LEP comparison scale 1e-4 fm).
         * Verifies numerical quadrature consistency with the algebraic definition identities
           U_BIon(r_e) = m_e c^2 = 0.5110 MeV and w_max(r_e) = bar_lambda_C = 386.16 fm,
           and quantifies the bare self-energy wall at LEP's 1e-4 fm (~14.4 GeV, 28,179x m_e).
         * True 3D Cartesian Lorentz boost check (v = 0, 0.5c, 0.9c, 0.99c) of the exterior
           BIon: verifies Delta_boosted == 1 identically everywhere, directly gates the pointwise
           Hamiltonian identity H' = gamma^2 H_rest via rationalized (Delta - 1)/(sqrt(Delta) + 1),
           checks matched-node integrated scaling U(0.99)/U(0) = gamma, and checks absolute shell
           accuracy under (44,88)->(60,120) refinement when c_w = c; while an imposed boost with
           anisotropic c_w = 10c leaves the real branch (Delta < 0; scoped as excluding that
           imposed boosted ansatz, not a dynamical moving-soliton PDE instability calculation).

  P11C - 3+1D Magnetar Vacuum Birefringence, Causality, & BIon Radial-Magnetic Check:
         * Tests the Lorentz-invariant generalized action with -(kappa - 1)(e . b)^2 via an
           EXACT rational 4D physical-constraint Maxwell-Fresnel classifier over Q: converts
           float64 inputs to exact rationals, forms the exact polynomial constitutive tensors
           (factor Q0^(-3/2) cancels identically), builds the exact 4x4 operator T4 restricted to
           the 4D constraint subspace ker(k.dD = 0, k.dB = 0) without Schur eps_kk division, and
           decides directional real-diagonalizability (plane-wave hyperbolicity along the supplied
           k_hat) with zero floating-point tolerances via exact Sturm/VCA real-root counting (4
           real roots) AND exact square-free minimal-polynomial annihilation (p_sqf(T4) == 0 over
           Q). Evaluates physical wave speeds over irreducible Q-factors using exact rational
           discriminants + Citardauq formula (deg 1-2) and Cauchy-bounded adaptive precision
           (deg 3-4), exporting both binary64 floats AND precision-preserving 40-digit strings.
         * Validated across ALL 35 (b0, theta) pairs (all 35 records + all electric and edge-case
           spectra exported verbatim) and eight adversarial edge-case controls: tilted cone
           (all 4 roots negative), tiny-imaginary B instability (b = 2^30, kappa = -0.5), healthy
           ultra-slow magnetar modes at 90 deg and 45 deg (b = 2^30, kappa = 7/4, verifying the
           1.314e-19 birefringent split at 40-digit precision), defective electric Jordan
           threshold (e = 0.5, kappa = 4.0), crossed-field defective Jordan / tiny-imaginary
           controls (e = 257/64, b = 255/64, k = y_hat, kappa = 4 and 4 + 2^-40), and a tilted
           micro-speed control (e = x_hat, b = y_hat, k = (2^-320, 0, 1), kappa = 1, speed
           -1.0959e-193 preserved without underflow).
         * Verifies pure DBI (kappa = 1) has exact zero birefringence; kappa = 7/4 reproduces
           QED's 4:7 weak-field magnetar birefringence causally (|v| <= c across B0: subluminal
           off-axis and luminal axially), and hits an earlier electric cliff at
           e_crit = 1/sqrt(7/4) = 0.7559 E_max; kappa < 0 is superluminal in background E0.
         * Computes BOTH transverse permittivity eps_perp AND radial magnetic stiffness invmu_rr
           on the static BIon (e0 = 2.0) to get exact squared speed v^2 = invmu_rr / eps_perp:
             - pure DBI (kappa = 1):       invmu_rr = 1.0,  eps_perp = 5.0 -> v^2 = +1/5 (stable, subluminal)
             - naive kappa = 0.5:          invmu_rr = 3.0,  eps_perp = 5.0 -> v^2 = +3/5 (subluminal!)
             - naive kappa = -0.5:         invmu_rr = 7.0,  eps_perp = 5.0 -> v^2 = +7/5 (SUPERLUMINAL!)
             - naive kappa = 7/4:          invmu_rr = -2.0, eps_perp = 5.0 -> v^2 = -2/5 (UNSTABLE!)
             - Lorentz-completed kappa=7/4 with -(kappa-1) V_mu V^mu (V^0 = -p.b, V^i = p0 b + p x e):
               restores invmu_rr = 1.0 with eps_perp = 1 + kappa*e0^2 = 8.0 -> v^2 = +1/8 at e0 = 2.0,
               AND passes a 27-point v = 0.99c boosted exterior consistency check (Delta_cov == 1,
               V^mu == 0; scoped as local quadratic and exterior consistency checks, not global
               singular-core stability).

  P11D - True 3D Geometric DBI Wrapping S^3 (SU(2)) & Radial Derrick/Relaxation Checks:
         * Evaluates a prescribed C^infinity B = 1 hedgehog directly on TRUE 3D Cartesian grids
           (N = 29, 41; 4th-order FD over interior cubes [-box_half+2h, box_half-2h]^3, no
           spherical symmetry assumed) and exports BOTH full-R^3 AND r <= box_half radial
           quadrature references of the exact same sinh profile (R = 1.5, box_half = 7.5).
         * Checks exact hedgehog rotational equivariance g(alpha) U(R_z(-alpha) x) g(alpha)^dag = U(x)
           (preserving U(inf) = +I) and the SU(2) -> SO(3) group double cover g(2 pi) = -I,
           g(4 pi) = +I (explicitly scoped as group/equivariance checks, NOT dynamical
           quantization of soliton spin).
         * Rationalized (cancellation-free) radial Derrick sweep (R = 2.0 -> 0.001): D1 trace
           DBI collapses toward 0; D2 full 3D determinantal DBI approaches the exact topological
           floor 2 pi^2 |B| monotonically from above.
         * Damped tridiagonal Newton relaxation (4-point Gauss-Legendre sub-quadrature; analytic
           gradient verified vs centered FD at both N = 240 and N = 480):
             - D3a (beta_sk = 0): pure DBI + Coulomb exhibits mesh steepening (max |f'| roughly
               doubles on N = 240 -> 480, with nonzero dilation residual -0.290; scoped to the
               tested meshes, not a proof of continuum shock formation).
             - D3b (beta_sk = 0.25): adding Skyrme-4 brane bending achieves smooth radial
               stationarity on the two tested meshes (|grad| < 1e-11, ~4x refinement reduction
               in radial dilation residual, d^2E/dlam^2 > 0; scoped to radial perturbations, not
               nonspherical stability or C^infinity proof), plus a quadrature-based spherical
               B = 2 hedgehog trial comparison (noting its nonzero radial dilation residual;
               global nonspherical minimization for B = 2 is not tested here).
         * Honest LEP electrostatic scale audit: reports the rescaled D3b profile's Coulomb
           self-energy at R_rms = 1e-4 fm (~7,203 MeV) alongside exact compact benchmarks
           (uniform solid ball: (3/5)^(3/2) alpha hbar c / R_rms = 6,692.4 MeV; hollow shell:
           0.5 alpha hbar c / R_rms = 7,199.8 MeV) — explicitly scoped to these profiles rather
           than claiming a universal lower bound over all positive distributions.

Zero AST assert statements. Zero script-level RNG.
"""

from __future__ import annotations

import hashlib
import json
import math
import time
from pathlib import Path
from typing import Any

import mpmath
import numpy as np
import sympy as sp
from scipy.linalg import solve_banded


# Exact CODATA / physical constants (MeV, fm, SI)
HBARC_MEV_FM = 197.3269804
ALPHA_EM = 1.0 / 137.035999084
M_E_MEV = 0.51099895000
BAR_LAMBDA_C_FM = HBARC_MEV_FM / M_E_MEV            # 386.15926796 fm
R_E_FM = ALPHA_EM * BAR_LAMBDA_C_FM                 # 2.8179403262 fm
R_NL_FM = math.sqrt(R_E_FM * BAR_LAMBDA_C_FM)       # 32.987447 fm
E_SCHWINGER_V_M = 1.32328547e18                     # m_e^2 c^3 / (e hbar) in V/m
LEP_BOUND_FM = 1.0e-4                               # 1e-19 m = 1e-4 fm


# =============================================================================
# MODULE P11A: Exact 3+1D DBI Determinant, Vacuum Seal, Head-On Superposition & BIon Pin
# =============================================================================

def dbi_det_4x4_numeric(
    p0: float,
    p: np.ndarray,
    e: np.ndarray,
    b: np.ndarray,
    kappa: float = 1.0,
    covariant_w_completion: bool = False,
) -> float:
    """
    Compute exact Delta = -det(eta + dw dw^T + f) - (kappa - 1)(e . b)^2
    plus optional Lorentz-invariant completion -(kappa - 1) V_mu V^mu
    where V^0 = -p . b, V^i = p0 * b_i + (p x e)_i, so in (-,+,+,+) signature:
      -V_mu V^mu = (V^0)^2 - |V|^2 = (p . b)^2 - |p0 * b + p x e|^2.
    """
    M = np.diag([-1.0, 1.0, 1.0, 1.0])
    dw = np.array([p0, p[0], p[1], p[2]], dtype=float)
    M = M + np.outer(dw, dw)
    # f_{0i} = -e_i, f_{i0} = +e_i, f_{ij} = eps_{ijk} b_k
    f = np.array(
        [
            [0.0, -e[0], -e[1], -e[2]],
            [e[0], 0.0, b[2], -b[1]],
            [e[1], -b[2], 0.0, b[0]],
            [e[2], b[1], -b[0], 0.0],
        ],
        dtype=float,
    )
    M = M + f
    det_val = -float(np.linalg.det(M))
    eb = float(np.dot(e, b))
    delta = det_val - (kappa - 1.0) * (eb * eb)
    if covariant_w_completion:
        V0 = -float(np.dot(p, b))
        Vi = p0 * b + np.cross(p, e)
        delta += (kappa - 1.0) * (V0 * V0 - float(np.dot(Vi, Vi)))
    return delta


def dbi_delta_vector_formula(p0: float, p: np.ndarray, e: np.ndarray, b: np.ndarray) -> float:
    """Exact closed-form 3D vector identity for -det(eta + dw dw^T + f)."""
    p2 = float(np.dot(p, p))
    e2 = float(np.dot(e, e))
    b2 = float(np.dot(b, b))
    eb = float(np.dot(e, b))
    pb = float(np.dot(p, b))
    p_cross_e = np.cross(p, e)
    e_cross_b = np.cross(e, b)
    return (
        1.0
        - e2
        + b2
        - eb * eb
        + p2
        - p0 * p0
        - (p0 * p0) * b2
        + pb * pb
        - float(np.dot(p_cross_e, p_cross_e))
        - 2.0 * p0 * float(np.dot(p, e_cross_b))
    )


def run_p11a() -> dict[str, Any]:
    """Symbolic & numerical verification of 3+1D DBI determinant, vacuum seal, & BIon pin."""
    p0, px, py, pz = sp.symbols("p0 px py pz", real=True)
    ex, ey, ez = sp.symbols("ex ey ez", real=True)
    bx, by, bz = sp.symbols("bx by bz", real=True)

    eta = sp.diag(-1, 1, 1, 1)
    dw = sp.Matrix([p0, px, py, pz])
    f = sp.Matrix(
        [
            [0, -ex, -ey, -ez],
            [ex, 0, bz, -by],
            [ey, -bz, 0, bx],
            [ez, by, -bx, 0],
        ]
    )
    M = eta + dw * dw.T + f
    delta_sym = sp.expand(-M.det())

    p_vec = sp.Matrix([px, py, pz])
    e_vec = sp.Matrix([ex, ey, ez])
    b_vec = sp.Matrix([bx, by, bz])
    p_cross_e = p_vec.cross(e_vec)
    e_cross_b = e_vec.cross(b_vec)

    delta_closed = sp.expand(
        1
        - e_vec.dot(e_vec)
        + b_vec.dot(b_vec)
        - (e_vec.dot(b_vec)) ** 2
        + p_vec.dot(p_vec)
        - p0 ** 2
        - (p0 ** 2) * b_vec.dot(b_vec)
        + (p_vec.dot(b_vec)) ** 2
        - p_cross_e.dot(p_cross_e)
        - 2 * p0 * p_vec.dot(e_cross_b)
    )
    det_identity_residual = sp.simplify(delta_sym - delta_closed)
    symbolic_identity_zero = bool(det_identity_residual == 0)

    # Numerical cross-check on 12 deterministic 3+1D configurations
    max_vec_err = 0.0
    for idx in range(12):
        ang = 0.37 * (idx + 1)
        p0_v = 0.15 * math.sin(ang * 1.3)
        p_v = np.array([0.4 * math.cos(ang), -0.3 * math.sin(2.0 * ang), 0.25 * math.cos(3.0 * ang)])
        e_v = np.array([0.35 * math.sin(ang), 0.28 * math.cos(1.7 * ang), -0.22 * math.sin(2.3 * ang)])
        b_v = np.array([-0.31 * math.cos(1.1 * ang), 0.42 * math.sin(1.9 * ang), 0.33 * math.cos(0.7 * ang)])
        d_mat = dbi_det_4x4_numeric(p0_v, p_v, e_v, b_v)
        d_vec = dbi_delta_vector_formula(p0_v, p_v, e_v, b_v)
        max_vec_err = max(max_vec_err, abs(d_mat - d_vec))

    # (A1) Free circular plane wave + (A2) Two parallel waves at arbitrary amplitudes
    E0, E1, E2, phi = sp.symbols("E0 E1 E2 phi", real=True, positive=True)
    subs_circ = {
        p0: 0, px: 0, py: 0, pz: 0,
        ex: E0 * sp.cos(phi), ey: E0 * sp.sin(phi), ez: 0,
        bx: -E0 * sp.sin(phi), by: E0 * sp.cos(phi), bz: 0,
    }
    delta_circ_free = sp.simplify(delta_sym.subs(subs_circ))
    L_sym = -sp.sqrt(delta_sym)
    dw_source_circ = [sp.simplify(sp.diff(L_sym, var).subs(subs_circ)) for var in (p0, px, py, pz)]
    D_circ_err = [sp.simplify(sp.diff(L_sym, ei).subs(subs_circ) - subs_circ[ei]) for ei in (ex, ey, ez)]
    H_circ_err = [sp.simplify(-sp.diff(L_sym, bi).subs(subs_circ) - subs_circ[bi]) for bi in (bx, by, bz)]
    free_circ_exact = (
        delta_circ_free == 1
        and all(x == 0 for x in dw_source_circ)
        and all(x == 0 for x in D_circ_err)
        and all(x == 0 for x in H_circ_err)
    )

    subs_par = {
        p0: 0, px: 0, py: 0, pz: 0,
        ex: E1 + E2, ey: 0, ez: 0,
        bx: 0, by: E1 + E2, bz: 0,
    }
    delta_parallel = sp.simplify(delta_sym.subs(subs_par))
    dw_source_par = [sp.simplify(sp.diff(L_sym, var).subs(subs_par)) for var in (p0, px, py, pz)]
    D_par_err = [sp.simplify(sp.diff(L_sym, ei).subs(subs_par) - subs_par[ei]) for ei in (ex, ey, ez)]
    H_par_err = [sp.simplify(-sp.diff(L_sym, bi).subs(subs_par) - subs_par[bi]) for bi in (bx, by, bz)]
    parallel_exact_seal = (
        delta_parallel == 1
        and all(x == 0 for x in dw_source_par)
        and all(x == 0 for x in D_par_err)
        and all(x == 0 for x in H_par_err)
    )

    # (A3) Imposed head-on plane-wave superpositions (+z and -z): parallel E vs crossed E
    subs_headon_par = {
        p0: 0, px: 0, py: 0, pz: 0,
        ex: E1 + E2, ey: 0, ez: 0,
        bx: 0, by: E1 - E2, bz: 0,
    }
    delta_headon_par = sp.simplify(delta_sym.subs(subs_headon_par))
    headon_par_residual = sp.simplify(delta_headon_par - (1 - 4 * E1 * E2))
    headon_par_exact = bool(headon_par_residual == 0)

    subs_headon_cross = {
        p0: 0, px: 0, py: 0, pz: 0,
        ex: E1, ey: E2, ez: 0,
        bx: E2, by: E1, bz: 0,
    }
    delta_headon_cross = sp.simplify(delta_sym.subs(subs_headon_cross))
    headon_cross_residual = sp.simplify(delta_headon_cross - (1 - 4 * E1 ** 2 * E2 ** 2))
    headon_cross_exact = bool(headon_cross_residual == 0)

    # (A4) Static Callan-Maldacena exterior BIon (p = s * e, b = 0, p0 = 0, s in {+1, -1})
    s_sign = sp.symbols("s_sign", real=True)
    subs_bion = {p0: 0, px: s_sign * ex, py: s_sign * ey, pz: s_sign * ez, bx: 0, by: 0, bz: 0}
    delta_bion = sp.simplify(delta_sym.subs(subs_bion).subs(s_sign ** 2, 1))
    D_bion_err = [
        sp.simplify(sp.diff(L_sym, ei).subs(subs_bion).subs(s_sign ** 2, 1) - ei)
        for ei in (ex, ey, ez)
    ]
    Piw_bion_err = [
        sp.simplify(sp.diff(L_sym, pi).subs(subs_bion).subs(s_sign ** 2, 1) + s_sign * ei)
        for pi, ei in ((px, ex), (py, ey), (pz, ez))
    ]
    bion_exact = (
        delta_bion == 1
        and all(x == 0 for x in D_bion_err)
        and all(x == 0 for x in Piw_bion_err)
    )

    # (A5) Exact linearized quadratic Lagrangian around static exterior BIon (e0 along z, p0 = s * e0)
    # Expanding -sqrt(1 + Delta^(1) + Delta^(2)) gives:
    #   L_quad = L_free + (1/2) e0^2 |de - s dp|^2.
    # Both (p0.db)^2 - (e0.db)^2 on db_z AND the time-derivative cross terms cancel identically!
    e0 = sp.symbols("e0", real=True)
    eps = sp.symbols("eps", real=True)
    dp0, dpx, dpy, dpz = sp.symbols("dp0 dpx dpy dpz", real=True)
    dex, dey, dez = sp.symbols("dex dey dez", real=True)
    dbx, dby, dbz = sp.symbols("dbx dby dbz", real=True)

    subs_fluct = {
        p0: eps * dp0,
        px: eps * dpx,
        py: eps * dpy,
        pz: s_sign * e0 + eps * dpz,
        ex: eps * dex,
        ey: eps * dey,
        ez: e0 + eps * dez,
        bx: eps * dbx,
        by: eps * dby,
        bz: eps * dbz,
    }
    L_fluct = L_sym.subs(subs_fluct).subs(s_sign ** 2, 1)
    L_quad = sp.expand(sp.series(L_fluct, eps, 0, 3).removeO().coeff(eps, 2)).subs(s_sign ** 2, 1)
    L_free = sp.Rational(1, 2) * (
        dex ** 2 + dey ** 2 + dez ** 2
        - dbx ** 2 - dby ** 2 - dbz ** 2
        - dpx ** 2 - dpy ** 2 - dpz ** 2
        + dp0 ** 2
    )
    L_doorway = sp.expand(L_quad - L_free).subs(s_sign ** 2, 1)
    L_doorway_expected = sp.expand(
        sp.Rational(1, 2)
        * e0 ** 2
        * ((dex - s_sign * dpx) ** 2 + (dey - s_sign * dpy) ** 2 + (dez - s_sign * dpz) ** 2)
    ).subs(s_sign ** 2, 1)
    bion_doorway_residual = sp.simplify(L_doorway - L_doorway_expected)
    bion_doorway_exact = bool(bion_doorway_residual == 0)

    # Numeric Hessian cross-check at r = r_NL (e0 = 1.0) vs empty vacuum (e0 = 0.0)
    def eval_L_bion_num(e0_val: float, s_val: float, vec: np.ndarray) -> float:
        dp0_v, dpx_v, dpy_v, dpz_v, dex_v, dey_v, dez_v, dbx_v, dby_v, dbz_v = vec
        p_v = np.array([dpx_v, dpy_v, s_val * e0_val + dpz_v])
        e_v = np.array([dex_v, dey_v, e0_val + dez_v])
        b_v = np.array([dbx_v, dby_v, dbz_v])
        return -math.sqrt(dbi_det_4x4_numeric(dp0_v, p_v, e_v, b_v))

    def fd_hessian(e0_val: float, s_val: float, h: float = 1e-4) -> np.ndarray:
        n = 10
        H = np.zeros((n, n), dtype=float)
        z0 = np.zeros(n, dtype=float)
        f0 = eval_L_bion_num(e0_val, s_val, z0)
        for i in range(n):
            ei = np.zeros(n)
            ei[i] = h
            H[i, i] = (eval_L_bion_num(e0_val, s_val, ei) - 2.0 * f0 + eval_L_bion_num(e0_val, s_val, -ei)) / (h * h)
            for j in range(i + 1, n):
                ej = np.zeros(n)
                ej[j] = h
                val = (
                    eval_L_bion_num(e0_val, s_val, ei + ej)
                    - eval_L_bion_num(e0_val, s_val, ei - ej)
                    - eval_L_bion_num(e0_val, s_val, -ei + ej)
                    + eval_L_bion_num(e0_val, s_val, -ei - ej)
                ) / (4.0 * h * h)
                H[i, j] = val
                H[j, i] = val
        return H

    H_vac = fd_hessian(0.0, 1.0)
    H_bion_rnl = fd_hessian(1.0, 1.0)
    cross_vac_max = float(np.max(np.abs(H_vac[:4, 4:])))
    expected_cross = np.zeros((4, 6), dtype=float)
    expected_cross[1, 0] = -1.0
    expected_cross[2, 1] = -1.0
    expected_cross[3, 2] = -1.0
    cross_bion_err = float(np.max(np.abs(H_bion_rnl[:4, 4:] - expected_cross)))
    b_block_err = float(np.max(np.abs(H_bion_rnl[7:10, 7:10] - (-np.eye(3)))))

    passed = bool(
        symbolic_identity_zero
        and max_vec_err < 1e-14
        and free_circ_exact
        and parallel_exact_seal
        and headon_par_exact
        and headon_cross_exact
        and bion_exact
        and bion_doorway_exact
        and cross_vac_max < 1e-10
        and cross_bion_err < 1e-7
        and b_block_err < 1e-7
    )

    return {
        "module": "P11A",
        "passed": passed,
        "scope_note": (
            "Exact symbolic/algebraic evaluations on the 4x4 Minkowski DBI determinant. "
            "The static BIon is an exterior solution requiring Gauss's law and an inner "
            "source/boundary; head-on breakdown checks are algebraic evaluations on imposed "
            "superpositions (not time-dependent collision PDEs); at dw = 0 the scalar conjugate "
            "momentum vanishes for any regular EM background."
        ),
        "symbolic_residuals": {
            "det_4x4_minus_vector_identity": str(det_identity_residual),
            "delta_circ_free": str(delta_circ_free),
            "dw_source_circ": [str(x) for x in dw_source_circ],
            "D_circ_err": [str(x) for x in D_circ_err],
            "H_circ_err": [str(x) for x in H_circ_err],
            "delta_parallel": str(delta_parallel),
            "dw_source_par": [str(x) for x in dw_source_par],
            "D_par_err": [str(x) for x in D_par_err],
            "H_par_err": [str(x) for x in H_par_err],
            "headon_par_residual": str(headon_par_residual),
            "headon_cross_residual": str(headon_cross_residual),
            "delta_bion": str(delta_bion),
            "D_bion_err": [str(x) for x in D_bion_err],
            "Piw_bion_err": [str(x) for x in Piw_bion_err],
            "bion_doorway_residual": str(bion_doorway_residual),
        },
        "symbolic_4x4_vector_identity_exact": symbolic_identity_zero,
        "numeric_4x4_vs_vector_max_err": max_vec_err,
        "free_circular_photon_seal_exact": free_circ_exact,
        "two_parallel_photons_seal_exact": parallel_exact_seal,
        "headon_parallel_E_delta": str(delta_headon_par),
        "headon_parallel_E_exact": headon_par_exact,
        "headon_crossed_E_delta": str(delta_headon_cross),
        "headon_crossed_E_exact": headon_cross_exact,
        "static_bion_exact_solution": bion_exact,
        "bion_isotropic_doorway_formula": str(L_doorway),
        "bion_isotropic_doorway_exact": bion_doorway_exact,
        "vacuum_w_em_cross_hessian_max": cross_vac_max,
        "bion_rNL_w_em_cross_hessian_err": cross_bion_err,
        "bion_rNL_magnetic_block_err": b_block_err,
    }


# =============================================================================
# MODULE P11B: 3+1D BIon Exterior Energy, Finite-w Cap vs LEP Wall, & Boost Test
# =============================================================================

def plain_bi_energy_mev(r_bi_fm: float, n_pts: int = 4000) -> float:
    """
    Exact numerical radial integral of plain Born-Infeld (w=0) static point-charge energy:
      U_BI = (alpha * hbar*c / r_bi) * int_0^inf (sqrt(u^4 + 1) - u^2) du
           = (alpha * hbar*c / r_bi) * Gamma(1/4)^2 / (6 * sqrt(pi)).
    """
    t = (np.arange(n_pts, dtype=float) + 0.5) * (0.5 * math.pi / n_pts)
    dt = 0.5 * math.pi / n_pts
    u = np.tan(t)
    sec2 = 1.0 / (np.cos(t) ** 2)
    integrand = sec2 / (np.sqrt(u ** 4 + 1.0) + u ** 2)
    I_val = float(np.sum(integrand) * dt)
    return (ALPHA_EM * HBARC_MEV_FM / r_bi_fm) * I_val


def bion_capped_energy_mev(r_core_fm: float, n_pts: int = 4000) -> float:
    """Numerical radial integral of exterior BIon Hamiltonian density H = eps0 E^2 on [r_core, inf)."""
    t = (np.arange(n_pts, dtype=float) + 0.5) * (0.5 * math.pi / n_pts)
    dt = 0.5 * math.pi / n_pts
    r = r_core_fm * (1.0 + np.tan(t))
    dr = r_core_fm / (np.cos(t) ** 2) * dt
    integrand = (ALPHA_EM * HBARC_MEV_FM) / (r ** 2)
    return float(np.sum(integrand * dr))


def boosted_bion_3d_check(
    v: float,
    c_w: float,
    n_xy: int = 44,
    n_z: int = 88,
    r_core: float = 1.0,
    box_half: float = 10.0,
) -> dict[str, Any]:
    """
    True 3+1D Cartesian grid evaluation of a Lorentz-boosted exterior BIon throat moving at
    speed v along +z, integrated over the Lorentz-contracted shell r_core <= r' <= box_half.
    For the subtracted static BIon exterior, T^{ij} = 0 pointwise (EM and w stresses cancel),
    so H' = gamma^2 H_rest and U(v) = gamma U(0) without Poincare stress corrections.
    The pointwise identity H' = gamma^2 H_rest is measured and gated directly via
    max_pointwise_H_over_gamma2_Hrest_err (using rationalized (Delta - 1)/(sqrt(Delta) + 1));
    the contracted z-grid compares integrated energy U(v)/U(0) on matched rest-frame nodes,
    whereas absolute shell quadrature accuracy is measured via rel_err_vs_gamma_U0 under
    grid refinement.
    """
    gamma = 1.0 / math.sqrt(1.0 - v * v)
    xs = np.linspace(-box_half, box_half, n_xy)
    ys = np.linspace(-box_half, box_half, n_xy)
    zs = np.linspace(-box_half / gamma, box_half / gamma, n_z)
    dx = float(xs[1] - xs[0])
    dy = float(ys[1] - ys[0])
    dz = float(zs[1] - zs[0])
    dV = dx * dy * dz

    X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
    Zp = gamma * Z
    rp2 = X * X + Y * Y + Zp * Zp
    mask = (rp2 >= r_core * r_core) & (rp2 <= box_half * box_half)

    Xm = X[mask]
    Ym = Y[mask]
    Zpm = Zp[mask]
    rpm3 = rp2[mask] ** 1.5

    p0 = -gamma * v * (Zpm / rpm3)
    p0_eff = p0 / c_w
    px = Xm / rpm3
    py = Ym / rpm3
    pz = gamma * (Zpm / rpm3)

    ex = gamma * (Xm / rpm3)
    ey = gamma * (Ym / rpm3)
    ez = Zpm / rpm3

    bx = -v * ey
    by = v * ex
    bz = np.zeros_like(ex)

    p2 = px * px + py * py + pz * pz
    e2 = ex * ex + ey * ey + ez * ez
    b2 = bx * bx + by * by + bz * bz
    eb = ex * bx + ey * by + ez * bz
    pb = px * bx + py * by + pz * bz
    cxe_x = py * ez - pz * ey
    cxe_y = pz * ex - px * ez
    cxe_z = px * ey - py * ex
    p_cross_e_2 = cxe_x * cxe_x + cxe_y * cxe_y + cxe_z * cxe_z
    exb_x = ey * bz - ez * by
    exb_y = ez * bx - ex * bz
    exb_z = ex * by - ey * bx
    p_dot_exb = px * exb_x + py * exb_y + pz * exb_z

    Delta = (
        1.0
        - e2
        + b2
        - eb * eb
        + p2
        - p0_eff * p0_eff
        - (p0_eff * p0_eff) * b2
        + pb * pb
        - p_cross_e_2
        - 2.0 * p0_eff * p_dot_exb
    )

    min_delta = float(np.min(Delta))
    max_delta_dev = float(np.max(np.abs(Delta - 1.0)))
    has_negative_delta = bool(min_delta <= 0.0)

    if has_negative_delta:
        energy = float("nan")
        max_pt_H_err = None
    else:
        inv2s = 0.5 / np.sqrt(Delta)
        dDelta_dp0 = (-2.0 * p0_eff * (1.0 + b2) - 2.0 * p_dot_exb) / c_w
        pi_w = -inv2s * dDelta_dp0

        pe = px * ex + py * ey + pz * ez
        bxp_x = by * pz - bz * py
        bxp_y = bz * px - bx * pz
        bxp_z = bx * py - by * px
        dDelta_dex = -2.0 * ex - 2.0 * eb * bx - 2.0 * (p2 * ex - pe * px) - 2.0 * p0_eff * bxp_x
        dDelta_dey = -2.0 * ey - 2.0 * eb * by - 2.0 * (p2 * ey - pe * py) - 2.0 * p0_eff * bxp_y
        dDelta_dez = -2.0 * ez - 2.0 * eb * bz - 2.0 * (p2 * ez - pe * pz) - 2.0 * p0_eff * bxp_z
        Dx = -inv2s * dDelta_dex
        Dy = -inv2s * dDelta_dey
        Dz = -inv2s * dDelta_dez

        H_dens = pi_w * p0 + (Dx * ex + Dy * ey + Dz * ez) + (Delta - 1.0) / (np.sqrt(Delta) + 1.0)
        # Direct pointwise check of H' = gamma^2 * H_rest (where H_rest = 1 / r'^4)
        H_rest_expected = (gamma * gamma) / (rp2[mask] * rp2[mask])
        max_pt_H_err = float(np.max(np.abs(H_dens / H_rest_expected - 1.0)))
        energy = float(np.sum(H_dens) * dV)

    analytic_u0 = 4.0 * math.pi * (1.0 / r_core - 1.0 / box_half)
    analytic_uv = gamma * analytic_u0

    return {
        "v": v,
        "c_w": c_w,
        "gamma": gamma,
        "n_xy": n_xy,
        "n_z": n_z,
        "r_core": r_core,
        "box_half": box_half,
        "min_delta": min_delta,
        "max_delta_dev_from_1": max_delta_dev,
        "has_negative_delta": has_negative_delta,
        "max_pointwise_H_over_gamma2_Hrest_err": max_pt_H_err,
        "energy_3d_grid": None if math.isnan(energy) else energy,
        "analytic_gamma_U0": analytic_uv,
        "rel_err_vs_gamma_U0": None if math.isnan(energy) else abs(energy - analytic_uv) / analytic_uv,
    }


def run_p11b() -> dict[str, Any]:
    """BIon finite-w cap vs LEP wall, plain BI comparison, & 3+1D Lorentz boost test."""
    bi_const_exact = (math.gamma(0.25) ** 2) / (6.0 * math.sqrt(math.pi))
    u_bi_rnl_2000 = plain_bi_energy_mev(R_NL_FM, n_pts=2000)
    u_bi_rnl_4000 = plain_bi_energy_mev(R_NL_FM, n_pts=4000)
    u_bi_rnl_exact = (ALPHA_EM * HBARC_MEV_FM / R_NL_FM) * bi_const_exact
    bi_quad_rel_err = abs(u_bi_rnl_4000 - u_bi_rnl_exact) / u_bi_rnl_exact

    r_bi_for_me_fm = (ALPHA_EM * HBARC_MEV_FM / M_E_MEV) * bi_const_exact
    u_bi_matched_mev = plain_bi_energy_mev(r_bi_for_me_fm, n_pts=4000)
    plain_bi_lep_overshoot_ratio = r_bi_for_me_fm / LEP_BOUND_FM

    u_bion_re_2000 = bion_capped_energy_mev(R_E_FM, n_pts=2000)
    u_bion_re_4000 = bion_capped_energy_mev(R_E_FM, n_pts=4000)
    w_max_at_re_fm = (R_NL_FM ** 2) / R_E_FM
    bion_re_mass_rel_err = abs(u_bion_re_4000 - M_E_MEV) / M_E_MEV
    bion_re_wmax_rel_err = abs(w_max_at_re_fm - BAR_LAMBDA_C_FM) / BAR_LAMBDA_C_FM

    u_bion_lep_mev = bion_capped_energy_mev(LEP_BOUND_FM, n_pts=4000)
    w_max_at_lep_fm = (R_NL_FM ** 2) / LEP_BOUND_FM
    bion_lep_mass_ratio = u_bion_lep_mev / M_E_MEV

    boost_records = []
    for v_val in (0.0, 0.5, 0.9, 0.99):
        rec = boosted_bion_3d_check(v=v_val, c_w=1.0, n_xy=44, n_z=88, r_core=1.0, box_half=10.0)
        boost_records.append(rec)

    boost_099_fine = boosted_bion_3d_check(v=0.99, c_w=1.0, n_xy=60, n_z=120, r_core=1.0, box_half=10.0)
    u0_grid = boost_records[0]["energy_3d_grid"]
    u99_grid = boost_records[3]["energy_3d_grid"]
    gamma_099 = boost_records[3]["gamma"]
    ratio_099_vs_gamma_err = abs((u99_grid / u0_grid) - gamma_099) / gamma_099

    # Control: imposed boost with anisotropic c_w = 10c leaves the real branch (Delta < 0)
    boost_cw1_core05 = boosted_bion_3d_check(v=0.99, c_w=1.0, n_xy=44, n_z=88, r_core=0.5, box_half=10.0)
    boost_cw10_core05 = boosted_bion_3d_check(v=0.99, c_w=10.0, n_xy=44, n_z=88, r_core=0.5, box_half=10.0)

    passed = bool(
        bi_quad_rel_err < 1e-6
        and abs(u_bi_matched_mev - M_E_MEV) / M_E_MEV < 1e-6
        and plain_bi_lep_overshoot_ratio > 1e4
        and bion_re_mass_rel_err < 1e-5
        and bion_re_wmax_rel_err < 1e-12
        and bion_lep_mass_ratio > 2.5e4
        and all(r["max_delta_dev_from_1"] < 1e-12 for r in boost_records)
        and all(r["max_pointwise_H_over_gamma2_Hrest_err"] < 1e-12 for r in boost_records)
        and ratio_099_vs_gamma_err < 1e-12
        and boost_099_fine["rel_err_vs_gamma_U0"] < boost_records[3]["rel_err_vs_gamma_U0"]
        and boost_099_fine["rel_err_vs_gamma_U0"] < 0.015
        and boost_cw1_core05["max_delta_dev_from_1"] < 1e-11
        and boost_cw10_core05["has_negative_delta"]
    )

    return {
        "module": "P11B",
        "passed": passed,
        "scope_note": (
            "Charge e, Schwinger scale E_S, and LEP comparison radius 1e-4 fm are imposed physical "
            "inputs; U_BIon(r_e) = m_e and w_max(r_e) = bar_lambda_C are algebraic consequences of "
            "those definitions verified numerically. The pointwise identity H' = gamma^2 H_rest is "
            "tested and gated directly via max_pointwise_H_over_gamma2_Hrest_err (using rationalized "
            "(Delta - 1)/(sqrt(Delta) + 1)); the contracted z-grid ratio U(0.99)/U(0) = gamma checks "
            "integrated energy scaling on matched rest-frame nodes, while absolute shell accuracy is "
            "checked by (44,88)->(60,120) refinement. Negative Delta at c_w = 10c excludes that "
            "imposed boost from the real branch of sqrt(Delta) (not a dynamical moving-soliton PDE)."
        ),
        "r_e_fm": R_E_FM,
        "bi_integral_const_exact": bi_const_exact,
        "plain_bi_at_rNL_mev_2000": u_bi_rnl_2000,
        "plain_bi_at_rNL_mev_4000": u_bi_rnl_4000,
        "plain_bi_quad_rel_err": bi_quad_rel_err,
        "plain_bi_radius_for_me_fm": r_bi_for_me_fm,
        "plain_bi_energy_at_me_radius_mev": u_bi_matched_mev,
        "plain_bi_lep_overshoot_ratio": plain_bi_lep_overshoot_ratio,
        "bion_at_re_mev_2000": u_bion_re_2000,
        "bion_at_re_mev_4000": u_bion_re_4000,
        "bion_at_re_mass_rel_err": bion_re_mass_rel_err,
        "bion_wmax_at_re_fm": w_max_at_re_fm,
        "bar_lambda_c_fm": BAR_LAMBDA_C_FM,
        "bion_wmax_vs_compton_rel_err": bion_re_wmax_rel_err,
        "bion_at_lep_1e-4fm_energy_mev": u_bion_lep_mev,
        "bion_at_lep_mass_ratio_over_me": bion_lep_mass_ratio,
        "bion_at_lep_wmax_fm": w_max_at_lep_fm,
        "boost_records_cw1": boost_records,
        "boost_099_fine_cw1": boost_099_fine,
        "boost_099_U_ratio_vs_gamma_rel_err": ratio_099_vs_gamma_err,
        "boost_099_core05_cw1": boost_cw1_core05,
        "boost_099_core05_cw10_control": boost_cw10_core05,
        "honest_wall_summary": (
            "With imposed (e, E_S), capping the exterior BIon at r_core = r_e = 2.818 fm gives "
            "U = 0.5110 MeV and w_max = bar_lambda_C = 386.16 fm, with zero exterior Poincare "
            "stress at v = 0.99c when c_w = c. Pushing r_core down to LEP's 1e-4 fm drives bare "
            "exterior BIon energy to 14.4 GeV (28,179x m_e), showing a bare finite-w cap alone "
            "cannot simultaneously match m_e and LEP < 1e-19 m without short-distance cancellation."
        ),
    }


# =============================================================================
# MODULE P11C: 3+1D Magnetar Vacuum Birefringence, Causality & BIon Radial-Magnetic Check
# =============================================================================

def _exact_irreducible_roots_mp(fac_poly: sp.Poly, dps: int = 45) -> list[mpmath.mpc]:
    """
    Evaluate all roots of an irreducible polynomial fac_poly over Q to >= dps significant digits
    without cancellation or evalf underflow:
      - deg 1: exact rational quotient -c1 / c0;
      - deg 2: exact rational discriminant b^2 - 4ac + rationalized Citardauq formula
        (avoids subtracting nearly equal quantities, preserving micro-roots down to 1e-300+);
      - deg 3-4: exact Cauchy lower bound sizes maxn for CRootOf.evalf(dps, maxn=...).
    """
    deg = fac_poly.degree()
    coeffs = fac_poly.all_coeffs()
    if deg == 1:
        r_exact = -coeffs[1] / coeffs[0]
        with mpmath.workdps(dps + 20):
            return [mpmath.mpc(mpmath.mpf(r_exact.p) / mpmath.mpf(r_exact.q), 0)]
    if deg == 2:
        a, b, c = coeffs
        disc_r = b * b - 4 * a * c
        with mpmath.workdps(dps + 30):
            a_m = mpmath.mpf(a.p) / mpmath.mpf(a.q)
            b_m = mpmath.mpf(b.p) / mpmath.mpf(b.q)
            c_m = mpmath.mpf(c.p) / mpmath.mpf(c.q)
            disc_m = mpmath.mpf(disc_r.p) / mpmath.mpf(disc_r.q)
            if disc_r >= 0:
                s_disc = mpmath.sqrt(disc_m)
                if b_m == 0:
                    r1 = s_disc / (2 * a_m)
                    r2 = -r1
                else:
                    sign_b = mpmath.mpf(1) if b_m > 0 else mpmath.mpf(-1)
                    r1 = (-b_m - sign_b * s_disc) / (2 * a_m)
                    r2 = c_m / (a_m * r1)
                return [mpmath.mpc(r1, 0), mpmath.mpc(r2, 0)]
            s_im = mpmath.sqrt(-disc_m)
            re_p = -b_m / (2 * a_m)
            im_p = abs(s_im / (2 * a_m))
            return [mpmath.mpc(re_p, -im_p), mpmath.mpc(re_p, im_p)]
    c0 = abs(coeffs[-1])
    c_max = max(abs(x) for x in coeffs)
    lb = c0 / (c0 + c_max)
    lb_bits = max(0, lb.q.bit_length() - lb.p.bit_length())
    need_maxn = max(400, int(lb_bits * 0.4) + 150)
    out: list[mpmath.mpc] = []
    with mpmath.workdps(dps + 20):
        for rt in fac_poly.all_roots():
            rv = rt.evalf(dps, maxn=need_maxn)
            re_p, im_p = rv.as_real_imag()
            out.append(mpmath.mpc(mpmath.mpf(str(re_p)), mpmath.mpf(str(im_p))))
    return out


def fresnel_wave_speeds_3d(
    e0: np.ndarray,
    b0: np.ndarray,
    k_hat: np.ndarray,
    kappa: float,
) -> dict[str, Any]:
    """
    Exact 3+1D Maxwell-Fresnel physical 4D classifier and wave-speed solver for small plane-wave
    fluctuations (dE, dB) ~ exp(i(k.x - omega t)) along a supplied direction k_hat in an
    arbitrary uniform background (e0, b0) for
      L_kappa = -sqrt(1 - e^2 + b^2 - kappa (e.b)^2).

    Method (100% exact rational arithmetic over Q — zero floating-point cancellation or tolerances):
      1. Converts finite float64 inputs (e0, b0, k_hat, kappa) to exact sympy.Rational values.
      2. Forms the exact rational polynomial constitutive matrices (M_eps, M_chi, M_invmu) =
         Q0^(3/2) * (eps, chi, invmu); the square-root factor Q0^(-3/2) cancels identically from
         the Maxwell-Fresnel eigenproblem v B u = A u.
      3. Requires Q0 > 0 and det(M_eps) != 0 (nonsingular time-derivative matrix B6). Constructs
         the exact 6x6 rational operator M6 = B6^{-1} A6 and restricts it to the exact 4D
         physical constraint subspace V_phys = ker([[k^T M_eps, k^T M_chi], [0, k^T]]) (which
         always has exact dimension 4 whenever det(M_eps) != 0, even if k^T M_eps k == 0) via
         T4 = (Q^T Q)^{-1} Q^T M6 Q.
      4. Decides directional real-diagonalizability (plane-wave hyperbolicity along the supplied
         k_hat; full PDE hyperbolicity requires checking all propagation directions) over Q with
         zero numerical tolerances:
         (a) exact_all_real: exact Sturm/VCA real-root count (with multiplicity) of det(w I - T4)
             equals 4 (catches arbitrarily small imaginary roots, e.g. b = 2^30 or kappa = 4+2^-40);
         (b) exact_diagonalizable: the square-free part p_sqf(w) = p4(w) / gcd(p4, p4') satisfies
             p_sqf(T4) == 0 identically over Q (catches every defective Jordan block while
             accepting all diagonalizable repeated/zero-speed tilted-cone roots).
      5. Factors p4(w) into irreducible factors over Q and evaluates v = w / |k| via
         _exact_irreducible_roots_mp (>= 45 significant digits, Citardauq for quadratics to avoid
         underflow), exporting BOTH binary64 floats AND 40-digit strings (phys_eigs_40digit_real /
         phys_eigs_40digit_imag). Causality is checked separately via max|v_phys| <= 1 + 1e-12.
    """
    e_f = [float(x) for x in e0]
    b_f = [float(x) for x in b0]
    k_f = [float(x) for x in k_hat]
    kap_f = float(kappa)
    if not (
        all(math.isfinite(x) for x in e_f)
        and all(math.isfinite(x) for x in b_f)
        and all(math.isfinite(x) for x in k_f)
        and math.isfinite(kap_f)
    ):
        return {"valid_background": False, "Q0": float("nan"), "hyperbolic": False}

    er = [sp.Rational(x) for x in e_f]
    br = [sp.Rational(x) for x in b_f]
    kr = [sp.Rational(x) for x in k_f]
    kap = sp.Rational(kap_f)

    def _dot3(u: list[sp.Rational], v: list[sp.Rational]) -> sp.Rational:
        return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]

    k2 = _dot3(kr, kr)
    if k2 == 0:
        return {"valid_background": False, "Q0": float("nan"), "hyperbolic": False}

    eb = _dot3(er, br)
    e2 = _dot3(er, er)
    b2 = _dot3(br, br)
    Q0_r = sp.Integer(1) - e2 + b2 - kap * eb * eb
    if Q0_r <= 0:
        return {"valid_background": False, "Q0": float(Q0_r), "hyperbolic": False}

    qe = [er[i] + kap * eb * br[i] for i in range(3)]
    qb = [br[i] - kap * eb * er[i] for i in range(3)]
    M_eps = sp.Matrix(
        3,
        3,
        lambda i, j: Q0_r * ((1 if i == j else 0) + kap * br[i] * br[j]) + qe[i] * qe[j],
    )
    M_invmu = sp.Matrix(
        3,
        3,
        lambda i, j: Q0_r * ((1 if i == j else 0) - kap * er[i] * er[j]) - qb[i] * qb[j],
    )
    M_chi = sp.Matrix(
        3,
        3,
        lambda i, j: Q0_r * kap * (eb * (1 if i == j else 0) + br[i] * er[j]) - qe[i] * qb[j],
    )

    # Float64 constitutive tensors for FD Hessian cross-check
    with mpmath.workdps(40):
        Q0_mp = mpmath.mpf(Q0_r.p) / mpmath.mpf(Q0_r.q)
        invQ32_mp = 1.0 / (Q0_mp * mpmath.sqrt(Q0_mp))
        eps = np.array(
            [[float((mpmath.mpf(M_eps[i, j].p) / mpmath.mpf(M_eps[i, j].q)) * invQ32_mp) for j in range(3)] for i in range(3)],
            dtype=float,
        )
        chi = np.array(
            [[float((mpmath.mpf(M_chi[i, j].p) / mpmath.mpf(M_chi[i, j].q)) * invQ32_mp) for j in range(3)] for i in range(3)],
            dtype=float,
        )
        invmu = np.array(
            [[float((mpmath.mpf(M_invmu[i, j].p) / mpmath.mpf(M_invmu[i, j].q)) * invQ32_mp) for j in range(3)] for i in range(3)],
            dtype=float,
        )

    Q0_float = float(Q0_r)
    if M_eps.det() == 0:
        return {
            "valid_background": True,
            "Q0": Q0_float,
            "hyperbolic": False,
            "exact_all_real": False,
            "exact_diagonalizable": False,
            "max_imag": None,
            "max_rel_imag": None,
            "sym_pair_err": None,
            "phys_eigs_real": [],
            "phys_eigs_imag": [],
            "phys_eigs_40digit_real": [],
            "phys_eigs_40digit_imag": [],
            "max_abs_speed": None,
            "v_slow": None,
            "v_fast": None,
            "eps": eps,
            "chi": chi,
            "invmu": invmu,
        }

    K = sp.Matrix([[0, -kr[2], kr[1]], [kr[2], 0, -kr[0]], [-kr[1], kr[0], 0]])
    inv_eps = M_eps.inv()
    M6_11 = inv_eps * (K * M_chi.T - M_chi * K)
    M6_12 = -inv_eps * (K * M_invmu)
    M6 = sp.Matrix.vstack(
        sp.Matrix.hstack(M6_11, M6_12),
        sp.Matrix.hstack(K, sp.zeros(3, 3)),
    )
    kv = sp.Matrix(kr)
    C = sp.Matrix.vstack(
        sp.Matrix.hstack(kv.T * M_eps, kv.T * M_chi),
        sp.Matrix.hstack(sp.zeros(1, 3), kv.T),
    )
    basis = C.nullspace()
    Q_mat = sp.Matrix.hstack(*basis)
    T4 = (Q_mat.T * Q_mat).inv() * (Q_mat.T * M6 * Q_mat)

    w_sym = sp.Symbol("w")
    p4 = sp.Poly(T4.charpoly(w_sym).as_expr(), w_sym, domain="QQ")
    _, sqf_factors = sp.sqf_list(p4)
    sqf_poly = sp.Poly(1, w_sym, domain="QQ")
    real_count = 0
    for fac, mult in sqf_factors:
        sqf_poly *= fac
        real_count += mult * len(sp.real_roots(fac))

    exact_all_real = bool(real_count == 4)
    mat_val = sp.zeros(4, 4)
    I4 = sp.eye(4)
    for coeff in sqf_poly.all_coeffs():
        mat_val = mat_val * T4 + coeff * I4
    exact_diagonalizable = bool(mat_val == sp.zeros(4, 4))
    hyperbolic = bool(exact_all_real and exact_diagonalizable)

    # Factor p4 completely over Q into irreducible factors and evaluate each cleanly to >= 45 digits
    _, irr_factors = sp.factor_list(p4)
    with mpmath.workdps(60):
        k_norm_mp = mpmath.sqrt(mpmath.mpf(k2.p) / mpmath.mpf(k2.q))
        nroots_mp: list[mpmath.mpc] = []
        for irr_fac, mult in irr_factors:
            fac_roots = _exact_irreducible_roots_mp(irr_fac, dps=45)
            for z_w in fac_roots:
                re_mp = z_w.real / k_norm_mp
                im_mp = mpmath.mpf("0") if exact_all_real else (z_w.imag / k_norm_mp)
                z_v = mpmath.mpc(re_mp, im_mp)
                for _ in range(mult):
                    nroots_mp.append(z_v)

        nroots_mp.sort(key=lambda z: (z.real, z.imag))
        eigs_40_real = [mpmath.nstr(z.real, 40) for z in nroots_mp]
        eigs_40_imag = ["0" if exact_all_real else mpmath.nstr(z.imag, 40) for z in nroots_mp]
        max_imag_mp = mpmath.mpf("0") if exact_all_real else max(abs(z.imag) for z in nroots_mp)
        max_rel_imag_mp = (
            mpmath.mpf("0")
            if exact_all_real
            else max(mpmath.mpf("0") if abs(z) == 0 else abs(z.imag) / abs(z) for z in nroots_mp)
        )
        max_imag = float(max_imag_mp)
        max_rel_imag = float(max_rel_imag_mp)
        reals_sorted = np.array([float(z.real) for z in nroots_mp], dtype=float)
        imags_sorted = np.array([0.0 if exact_all_real else float(z.imag) for z in nroots_mp], dtype=float)
        abs_sorted = np.sort(np.abs(reals_sorted))
        sym_pair_err = float(
            max(abs(nroots_mp[2].real + nroots_mp[1].real), abs(nroots_mp[3].real + nroots_mp[0].real))
        )
        has_two_pos = bool(hyperbolic and nroots_mp[2].real > 0 and nroots_mp[3].real > 0 and sym_pair_err < 1e-8)

    return {
        "valid_background": True,
        "Q0": Q0_float,
        "hyperbolic": hyperbolic,
        "exact_all_real": exact_all_real,
        "exact_diagonalizable": exact_diagonalizable,
        "max_imag": max_imag,
        "max_rel_imag": max_rel_imag,
        "sym_pair_err": sym_pair_err,
        "phys_eigs_real": [float(x) for x in reals_sorted],
        "phys_eigs_imag": [float(x) for x in imags_sorted],
        "phys_eigs_40digit_real": eigs_40_real,
        "phys_eigs_40digit_imag": eigs_40_imag,
        "max_abs_speed": float(abs_sorted[-1]) if hyperbolic else None,
        "v_slow": float(reals_sorted[2]) if has_two_pos else None,
        "v_fast": float(reals_sorted[3]) if has_two_pos else None,
        "eps": eps,
        "chi": chi,
        "invmu": invmu,
    }


def _strip_matrices(rec: dict[str, Any]) -> dict[str, Any]:
    """Return JSON-serializable Fresnel record without internal 3x3 numpy arrays."""
    return {k: v for k, v in rec.items() if k not in ("eps", "chi", "invmu")}


def run_p11c() -> dict[str, Any]:
    """3+1D Magnetar birefringence, causality, electric cliff, and BIon radial-magnetic check."""
    # Verify analytic constitutive matrices vs centered FD on a nontrivial (e0, b0) background
    e_test = np.array([0.23, -0.17, 0.11])
    b_test = np.array([-0.19, 0.31, 0.27])
    res_fd_ref = fresnel_wave_speeds_3d(e_test, b_test, np.array([0.0, 0.0, 1.0]), kappa=1.75)

    def L_num_eb(z: np.ndarray) -> float:
        ev, bv = z[:3], z[3:]
        eb = float(np.dot(ev, bv))
        return -math.sqrt(1.0 - float(np.dot(ev, ev)) + float(np.dot(bv, bv)) - 1.75 * eb * eb)

    z0 = np.concatenate([e_test, b_test])
    h = 1e-4
    H_fd = np.zeros((6, 6), dtype=float)
    f0 = L_num_eb(z0)
    for i in range(6):
        ei = np.zeros(6)
        ei[i] = h
        H_fd[i, i] = (L_num_eb(z0 + ei) - 2.0 * f0 + L_num_eb(z0 - ei)) / (h * h)
        for j in range(i + 1, 6):
            ej = np.zeros(6)
            ej[j] = h
            val = (
                L_num_eb(z0 + ei + ej)
                - L_num_eb(z0 + ei - ej)
                - L_num_eb(z0 - ei + ej)
                + L_num_eb(z0 - ei - ej)
            ) / (4.0 * h * h)
            H_fd[i, j] = val
            H_fd[j, i] = val
    constitutive_fd_err = max(
        float(np.max(np.abs(H_fd[:3, :3] - res_fd_ref["eps"]))),
        float(np.max(np.abs(H_fd[:3, 3:] - res_fd_ref["chi"]))),
        float(np.max(np.abs(-H_fd[3:, 3:] - res_fd_ref["invmu"]))),
    )

    # Eight adversarial edge-case controls for the exact rational 4D Fresnel classifier
    tilted_ctrl = _strip_matrices(
        fresnel_wave_speeds_3d(
            np.array([2.0, 0.0, 0.0]),
            np.array([0.0, 2.0, 0.0]),
            np.array([0.0, 0.0, -1.0]),
            kappa=1.0,
        )
    )
    tilted_expected = np.array([-1.0, -1.0, -0.6, -0.6])
    tilted_root_err = float(np.max(np.abs(np.array(tilted_ctrl["phys_eigs_real"]) - tilted_expected)))
    tiny_imag_ctrl = _strip_matrices(
        fresnel_wave_speeds_3d(
            np.zeros(3),
            np.array([0.0, 0.0, float(2 ** 30)]),
            np.array([1.0, 0.0, 0.0]),
            kappa=-0.5,
        )
    )
    healthy_slow_b_ctrl = _strip_matrices(
        fresnel_wave_speeds_3d(
            np.zeros(3),
            np.array([0.0, 0.0, float(2 ** 30)]),
            np.array([1.0, 0.0, 0.0]),
            kappa=1.75,
        )
    )
    healthy_slow_b_45deg_ctrl = _strip_matrices(
        fresnel_wave_speeds_3d(
            np.zeros(3),
            np.array([0.0, 0.0, float(2 ** 30)]),
            np.array([1.0, 0.0, 1.0]),
            kappa=1.75,
        )
    )
    defective_jordan_ctrl = _strip_matrices(
        fresnel_wave_speeds_3d(
            np.array([0.0, 0.0, 0.5]),
            np.zeros(3),
            np.array([1.0, 0.0, 0.0]),
            kappa=4.0,
        )
    )
    crossed_jordan_k4_ctrl = _strip_matrices(
        fresnel_wave_speeds_3d(
            np.array([257.0 / 64.0, 0.0, 0.0]),
            np.array([0.0, 255.0 / 64.0, 0.0]),
            np.array([0.0, 1.0, 0.0]),
            kappa=4.0,
        )
    )
    crossed_tiny_imag_k4_ctrl = _strip_matrices(
        fresnel_wave_speeds_3d(
            np.array([257.0 / 64.0, 0.0, 0.0]),
            np.array([0.0, 255.0 / 64.0, 0.0]),
            np.array([0.0, 1.0, 0.0]),
            kappa=4.0 + (2.0 ** -40),
        )
    )
    tilted_micro_speed_ctrl = _strip_matrices(
        fresnel_wave_speeds_3d(
            np.array([1.0, 0.0, 0.0]),
            np.array([0.0, 1.0, 0.0]),
            np.array([2.0 ** -320, 0.0, 1.0]),
            kappa=1.0,
        )
    )
    with mpmath.workdps(60):
        a_micro = mpmath.mpf(2) ** (-320)
        micro_expected = -(a_micro ** 2) / ((1 + mpmath.sqrt(1 + 2 * a_micro ** 2)) * mpmath.sqrt(1 + a_micro ** 2))
        micro_got = mpmath.mpf(tilted_micro_speed_ctrl["phys_eigs_40digit_real"][0])
        tilted_micro_rel_err = float(abs(micro_got - micro_expected) / abs(micro_expected))
        slow_45_split_40digit = float(
            mpmath.mpf(healthy_slow_b_45deg_ctrl["phys_eigs_40digit_real"][3])
            - mpmath.mpf(healthy_slow_b_45deg_ctrl["phys_eigs_40digit_real"][2])
        )
        b_big = mpmath.mpf(2 ** 30)
        split_45_analytic = (
            mpmath.sqrt(mpmath.mpf("0.5") + mpmath.mpf("0.5") / (1 + b_big ** 2))
            - mpmath.sqrt(mpmath.mpf("0.5") + mpmath.mpf("0.5") / (1 + mpmath.mpf("1.75") * b_big ** 2))
        )
        split_45_got = (
            mpmath.mpf(healthy_slow_b_45deg_ctrl["phys_eigs_40digit_real"][3])
            - mpmath.mpf(healthy_slow_b_45deg_ctrl["phys_eigs_40digit_real"][2])
        )
        slow_45_split_rel_err = float(abs(split_45_got - split_45_analytic) / split_45_analytic)

    # Full 35-point (b0, theta) pure-magnetic sweep — ALL 35 records exported verbatim!
    b0_list = [0.01, 0.05, 0.1, 0.5, 1.0, 2.0, 5.0]
    theta_list = [0.0, math.pi / 6.0, math.pi / 4.0, math.pi / 3.0, math.pi / 2.0]

    pure_dbi_max_biref = 0.0
    pure_dbi_max_speed = 0.0
    qed_ext_max_speed_B = 0.0
    qed_ext_all_hyperbolic_B = True
    sweep_records_all = []
    qed_ext_records_perp = []

    for b0_val in b0_list:
        b_vec = np.array([0.0, 0.0, b0_val])
        e_vec = np.zeros(3)
        for th in theta_list:
            k_hat = np.array([math.sin(th), 0.0, math.cos(th)])
            r1 = _strip_matrices(fresnel_wave_speeds_3d(e_vec, b_vec, k_hat, kappa=1.0))
            r74 = _strip_matrices(fresnel_wave_speeds_3d(e_vec, b_vec, k_hat, kappa=1.75))
            biref_1 = abs(r1["v_fast"] - r1["v_slow"])
            pure_dbi_max_biref = max(pure_dbi_max_biref, biref_1)
            pure_dbi_max_speed = max(pure_dbi_max_speed, r1["max_abs_speed"])
            if not r74["hyperbolic"]:
                qed_ext_all_hyperbolic_B = False
            else:
                qed_ext_max_speed_B = max(qed_ext_max_speed_B, r74["max_abs_speed"])
            sweep_records_all.append(
                {
                    "b0": b0_val,
                    "theta_rad": th,
                    "pure_dbi": r1,
                    "kappa74": r74,
                }
            )
            if abs(th - math.pi / 2.0) < 1e-12:
                n_par = 1.0 / r74["v_slow"]
                n_perp = 1.0 / r74["v_fast"]
                ratio = (n_par - 1.0) / (n_perp - 1.0)
                qed_ext_records_perp.append(
                    {
                        "b0": b0_val,
                        "v_par": r74["v_slow"],
                        "v_perp": r74["v_fast"],
                        "n_par": n_par,
                        "n_perp": n_perp,
                        "dn_ratio_par_over_perp": ratio,
                        "delta_n": n_par - n_perp,
                    }
                )

    weak_field_biref_ratio = qed_ext_records_perp[0]["dn_ratio_par_over_perp"]
    weak_field_ratio_err = abs(weak_field_biref_ratio - 1.75)

    # Electric-field causality & breakdown cliff checks (E0 along z, k along x) — all exported verbatim!
    k_x = np.array([1.0, 0.0, 0.0])
    r_kneg_e05 = _strip_matrices(fresnel_wave_speeds_3d(np.array([0.0, 0.0, 0.5]), np.zeros(3), k_x, kappa=-0.5))
    r_k10_e099 = _strip_matrices(fresnel_wave_speeds_3d(np.array([0.0, 0.0, 0.99]), np.zeros(3), k_x, kappa=1.0))
    e_crit_exact = 1.0 / math.sqrt(1.75)
    r_k74_e050 = _strip_matrices(fresnel_wave_speeds_3d(np.array([0.0, 0.0, 0.50]), np.zeros(3), k_x, kappa=1.75))
    r_k74_e075 = _strip_matrices(fresnel_wave_speeds_3d(np.array([0.0, 0.0, 0.75]), np.zeros(3), k_x, kappa=1.75))
    r_k74_e077 = _strip_matrices(fresnel_wave_speeds_3d(np.array([0.0, 0.0, 0.77]), np.zeros(3), k_x, kappa=1.75))

    # BIon radial-magnetic local speed & stability check (at e0 = 2.0, u = e0^2 = 4.0):
    # Compute BOTH transverse permittivity eps_perp = d^2 L / d(e_x)^2 AND radial magnetic
    # stiffness invmu_zz = -d^2 L / d(b_z)^2 on the static BIon (p0 = (0,0,e0), e0 = (0,0,e0)).
    # For propagation perpendicular to the radial BIon field with radial dB_z and transverse dE_y:
    #   v_sq = invmu_zz / eps_perp!
    # In the naive extension (no w-completion): eps_perp = 1 + u, invmu_zz = 1 + (1 - kappa) u,
    #   => v_sq = [1 + (1 - kappa) u] / (1 + u):
    #      kappa = 1.0  -> invmu_zz =  1.0, eps_perp = 5.0, v_sq = +1/5  (stable, subluminal)
    #      kappa = 0.5  -> invmu_zz =  3.0, eps_perp = 5.0, v_sq = +3/5  (subluminal, NOT superluminal!)
    #      kappa = -0.5 -> invmu_zz =  7.0, eps_perp = 5.0, v_sq = +7/5  (SUPERLUMINAL!)
    #      kappa = 7/4  -> invmu_zz = -2.0, eps_perp = 5.0, v_sq = -2/5  (UNSTABLE!)
    # With the Lorentz-invariant completion -(kappa - 1) V_mu V^mu (V^0 = -p.b, V^i = p0 b + p x e):
    #   kappa = 7/4 -> invmu_zz = 1.0, eps_perp = 1 + kappa*u = 8.0, v_sq = +1/8 (stable, subluminal!)
    def bion_radial_b_mode(e0_val: float, kappa_val: float, cov_comp: bool, eps_h: float = 1e-4) -> dict[str, float]:
        p_s = np.array([0.0, 0.0, e0_val])
        e_s = np.array([0.0, 0.0, e0_val])
        L0 = -math.sqrt(dbi_det_4x4_numeric(0.0, p_s, e_s, np.zeros(3), kappa=kappa_val, covariant_w_completion=cov_comp))
        # invmu_zz = -d^2 L / d(b_z)^2
        Lb_p = -math.sqrt(dbi_det_4x4_numeric(0.0, p_s, e_s, np.array([0.0, 0.0, eps_h]), kappa=kappa_val, covariant_w_completion=cov_comp))
        Lb_m = -math.sqrt(dbi_det_4x4_numeric(0.0, p_s, e_s, np.array([0.0, 0.0, -eps_h]), kappa=kappa_val, covariant_w_completion=cov_comp))
        invmu_zz = -((Lb_p - 2.0 * L0 + Lb_m) / (eps_h * eps_h))
        # eps_perp = d^2 L / d(e_y)^2
        Le_p = -math.sqrt(dbi_det_4x4_numeric(0.0, p_s, e_s + np.array([0.0, eps_h, 0.0]), np.zeros(3), kappa=kappa_val, covariant_w_completion=cov_comp))
        Le_m = -math.sqrt(dbi_det_4x4_numeric(0.0, p_s, e_s - np.array([0.0, eps_h, 0.0]), np.zeros(3), kappa=kappa_val, covariant_w_completion=cov_comp))
        eps_perp = (Le_p - 2.0 * L0 + Le_m) / (eps_h * eps_h)
        v_sq = invmu_zz / eps_perp
        return {
            "e0": e0_val,
            "kappa": kappa_val,
            "covariant_w_completion": cov_comp,
            "invmu_zz": invmu_zz,
            "eps_perp": eps_perp,
            "v_sq": v_sq,
        }

    e0_inside_core = 2.0
    bion_mode_pure = bion_radial_b_mode(e0_inside_core, 1.0, False)
    bion_mode_naive_05 = bion_radial_b_mode(e0_inside_core, 0.5, False)
    bion_mode_naive_neg05 = bion_radial_b_mode(e0_inside_core, -0.5, False)
    bion_mode_naive_74 = bion_radial_b_mode(e0_inside_core, 1.75, False)
    bion_mode_cov_74 = bion_radial_b_mode(e0_inside_core, 1.75, True)

    # Full 3D boosted BIon check (v = 0.99c) of the FULL Lorentz-completed kappa = 7/4 action
    # across 27 deterministic exterior sample points (verifying Delta_cov == 1 and V^mu == 0 everywhere!)
    v_chk = 0.99
    gam_chk = 1.0 / math.sqrt(1.0 - v_chk * v_chk)
    boosted_cov_max_delta_dev = 0.0
    boosted_cov_max_V_norm = 0.0
    for ix in (-1.3, 0.7, 2.1):
        for iy in (-1.1, 0.5, 1.7):
            for iz in (-0.9, 0.8, 1.9):
                r3_c = (ix ** 2 + iy ** 2 + iz ** 2) ** 1.5
                p0_c = -gam_chk * v_chk * iz / r3_c
                p_c = np.array([ix, iy, gam_chk * iz]) / r3_c
                e_c = np.array([gam_chk * ix, gam_chk * iy, iz]) / r3_c
                b_c = np.array([-v_chk * e_c[1], v_chk * e_c[0], 0.0])
                d_cov = dbi_det_4x4_numeric(p0_c, p_c, e_c, b_c, kappa=1.75, covariant_w_completion=True)
                V0_c = -float(np.dot(p_c, b_c))
                Vi_c = p0_c * b_c + np.cross(p_c, e_c)
                vnorm = float(math.sqrt(V0_c * V0_c + float(np.dot(Vi_c, Vi_c))))
                boosted_cov_max_delta_dev = max(boosted_cov_max_delta_dev, abs(d_cov - 1.0))
                boosted_cov_max_V_norm = max(boosted_cov_max_V_norm, vnorm)

    passed = bool(
        constitutive_fd_err < 1e-7
        and tilted_ctrl["hyperbolic"]
        and tilted_root_err < 1e-12
        and tilted_ctrl["max_abs_speed"] <= 1.0 + 1e-12
        and (not tiny_imag_ctrl["hyperbolic"])
        and (not tiny_imag_ctrl["exact_all_real"])
        and tiny_imag_ctrl["max_rel_imag"] > 0.99
        and healthy_slow_b_ctrl["hyperbolic"]
        and healthy_slow_b_ctrl["exact_all_real"]
        and healthy_slow_b_ctrl["exact_diagonalizable"]
        and healthy_slow_b_ctrl["max_abs_speed"] <= 1.0 + 1e-12
        and healthy_slow_b_45deg_ctrl["hyperbolic"]
        and healthy_slow_b_45deg_ctrl["exact_all_real"]
        and healthy_slow_b_45deg_ctrl["exact_diagonalizable"]
        and abs(healthy_slow_b_45deg_ctrl["v_fast"] - math.sqrt(0.5)) < 1e-9
        and slow_45_split_40digit > 1e-20
        and slow_45_split_rel_err < 1e-12
        and (not defective_jordan_ctrl["hyperbolic"])
        and defective_jordan_ctrl["exact_all_real"]
        and (not defective_jordan_ctrl["exact_diagonalizable"])
        and (not crossed_jordan_k4_ctrl["hyperbolic"])
        and crossed_jordan_k4_ctrl["exact_all_real"]
        and (not crossed_jordan_k4_ctrl["exact_diagonalizable"])
        and (not crossed_tiny_imag_k4_ctrl["hyperbolic"])
        and (not crossed_tiny_imag_k4_ctrl["exact_all_real"])
        and crossed_tiny_imag_k4_ctrl["max_rel_imag"] > 0.99
        and tilted_micro_speed_ctrl["hyperbolic"]
        and tilted_micro_speed_ctrl["exact_all_real"]
        and tilted_micro_speed_ctrl["exact_diagonalizable"]
        and tilted_micro_speed_ctrl["phys_eigs_real"][0] < -1e-194
        and tilted_micro_rel_err < 1e-14
        and pure_dbi_max_biref < 1e-13
        and pure_dbi_max_speed <= 1.0 + 1e-12
        and qed_ext_all_hyperbolic_B
        and qed_ext_max_speed_B <= 1.0 + 1e-12
        and weak_field_ratio_err < 1e-3
        and r_kneg_e05["hyperbolic"]
        and r_kneg_e05["v_fast"] > 1.05
        and r_k10_e099["hyperbolic"]
        and r_k10_e099["max_abs_speed"] <= 1.0 + 1e-12
        and abs(r_k10_e099["v_fast"] - r_k10_e099["v_slow"]) < 1e-13
        and r_k74_e050["hyperbolic"]
        and r_k74_e050["max_abs_speed"] <= 1.0 + 1e-12
        and r_k74_e075["hyperbolic"]
        and (not r_k74_e077["hyperbolic"])
        and abs(bion_mode_pure["v_sq"] - 0.2) < 1e-5
        and abs(bion_mode_naive_05["v_sq"] - 0.6) < 1e-5
        and bion_mode_naive_neg05["v_sq"] > 1.35
        and bion_mode_naive_74["v_sq"] < -0.35
        and abs(bion_mode_cov_74["invmu_zz"] - 1.0) < 1e-5
        and abs(bion_mode_cov_74["eps_perp"] - 8.0) < 1e-5
        and abs(bion_mode_cov_74["v_sq"] - 0.125) < 1e-5
        and boosted_cov_max_delta_dev < 1e-12
        and boosted_cov_max_V_norm < 1e-13
    )

    return {
        "module": "P11C",
        "passed": passed,
        "scope_note": (
            "Tests 3+1D Maxwell-Fresnel wave speeds via an exact rational 4D physical-constraint "
            "classifier over Q across all 35 (b0, theta) pairs (causal |v| <= c: subluminal "
            "off-axis and luminal axially; directional hyperbolicity checked along each supplied "
            "k_hat), electric causality/cliff points, and eight adversarial edge-case controls "
            "(tilted cone, tiny-imaginary B instability, healthy ultra-slow magnetar modes at 90 "
            "and 45 deg with 40-digit split preservation, electric Jordan threshold, crossed-field "
            "Jordan / tiny-imaginary controls, and a 2^-320 tilted micro-speed control), plus local "
            "quadratic radial-magnetic speed v^2 = invmu_zz / eps_perp on the static BIon exterior "
            "at e0 = 2.0. The 27-point v = 0.99c boosted Delta_cov check is an exterior consistency "
            "check (both e.b and V^mu vanish identically on this BIon) and does not establish global "
            "stability at r -> 0."
        ),
        "constitutive_matrix_fd_err": constitutive_fd_err,
        "tilted_cone_control": tilted_ctrl,
        "tilted_cone_root_err": tilted_root_err,
        "tiny_imag_instability_control": tiny_imag_ctrl,
        "healthy_slow_b_control": healthy_slow_b_ctrl,
        "healthy_slow_b_45deg_control": healthy_slow_b_45deg_ctrl,
        "healthy_slow_b_45deg_split_40digit": slow_45_split_40digit,
        "healthy_slow_b_45deg_split_rel_err": slow_45_split_rel_err,
        "defective_jordan_threshold_control": defective_jordan_ctrl,
        "crossed_jordan_k4_control": crossed_jordan_k4_ctrl,
        "crossed_tiny_imag_k4_control": crossed_tiny_imag_k4_ctrl,
        "tilted_micro_speed_control": tilted_micro_speed_ctrl,
        "tilted_micro_speed_rel_err": tilted_micro_rel_err,
        "pure_dbi_max_birefringence_across_B_and_theta": pure_dbi_max_biref,
        "pure_dbi_max_speed": pure_dbi_max_speed,
        "qed_ext_kappa74_all_hyperbolic_in_B": qed_ext_all_hyperbolic_B,
        "qed_ext_kappa74_max_speed_in_B": qed_ext_max_speed_B,
        "qed_ext_kappa74_weak_field_biref_ratio": weak_field_biref_ratio,
        "qed_ext_kappa74_weak_field_ratio_err_vs_7_over_4": weak_field_ratio_err,
        "magnetic_sweep_all_35_records": sweep_records_all,
        "qed_ext_perp_records": qed_ext_records_perp,
        "electric_records": {
            "kappa_neg05_e050": r_kneg_e05,
            "kappa_100_e099": r_k10_e099,
            "kappa_74_e_crit_exact": e_crit_exact,
            "kappa_74_e050": r_k74_e050,
            "kappa_74_e075": r_k74_e075,
            "kappa_74_e077": r_k74_e077,
        },
        "bion_radial_b_modes": {
            "pure_dbi_kappa1": bion_mode_pure,
            "naive_kappa05_subluminal": bion_mode_naive_05,
            "naive_kappaneg05_superluminal": bion_mode_naive_neg05,
            "naive_kappa74_unstable": bion_mode_naive_74,
            "lorentz_completed_kappa74_stable": bion_mode_cov_74,
        },
        "bion_boosted_099_covariant_max_delta_dev": boosted_cov_max_delta_dev,
        "bion_boosted_099_covariant_max_V_norm": boosted_cov_max_V_norm,
    }


# =============================================================================
# MODULE P11D: True 3D Geometric DBI Wrapping S^3 (SU(2)) & Derrick Stability
# =============================================================================

def dbi_s3_3d_cartesian_check(n_grid: int, R_scale: float, ell: float = 1.0, box_half: float = 7.5) -> dict[str, Any]:
    """
    TRUE 3D Cartesian evaluation (NO spherical symmetry assumed!) of the prescribed C^infinity
    B = 1 hedgehog map U(x) = cos(f(r)) I + i sin(f(r)) (x_hat . sigma), with profile
      f(r) = pi - 2 * arctan(sinh(r / R_scale)).
    Computes directly on an N x N x N 3D grid via 4th-order centered finite differences:
      h_{ij}(x) = (dn/dx_i) . (dn/dx_j),   G_{ij}(x) = delta_{ij} + ell^2 h_{ij}(x),
      E_geom = sum (sqrt(det G) - 1) d^3x,
      B_top  = -(1 / (2 pi^2)) sum det([n, dn/dx, dn/dy, dn/dz]) d^3x.
    Also verifies exact hedgehog rotational equivariance g(alpha) U(R_z(-alpha) x) g(alpha)^dag = U(x)
    (preserving asymptotic vacuum U(inf) = +I) and the SU(2) -> SO(3) group double cover
    g(2 pi) = -I, g(4 pi) = +I (group/equivariance verification only, NOT soliton spin quantization).
    """
    coords = np.linspace(-box_half, box_half, n_grid)
    h = float(coords[1] - coords[0])
    X, Y, Z = np.meshgrid(coords, coords, coords, indexing="ij")
    r = np.sqrt(X * X + Y * Y + Z * Z)
    u = r / R_scale
    sh = np.sinh(u)
    ch2 = np.cosh(u) ** 2
    sh_over_r = np.where(r > 1e-12, sh / np.where(r > 1e-12, r, 1.0), 1.0 / R_scale)

    n0 = (sh * sh - 1.0) / ch2
    fac = (2.0 / ch2) * sh_over_r
    n1 = fac * X
    n2 = fac * Y
    n3 = fac * Z
    n_field = np.stack([n0, n1, n2, n3], axis=-1)

    # Interior 4th-order centered finite differences on [2:-2, 2:-2, 2:-2]
    dn_dx = (
        -n_field[4:, 2:-2, 2:-2]
        + 8.0 * n_field[3:-1, 2:-2, 2:-2]
        - 8.0 * n_field[1:-3, 2:-2, 2:-2]
        + n_field[:-4, 2:-2, 2:-2]
    ) / (12.0 * h)
    dn_dy = (
        -n_field[2:-2, 4:, 2:-2]
        + 8.0 * n_field[2:-2, 3:-1, 2:-2]
        - 8.0 * n_field[2:-2, 1:-3, 2:-2]
        + n_field[2:-2, :-4, 2:-2]
    ) / (12.0 * h)
    dn_dz = (
        -n_field[2:-2, 2:-2, 4:]
        + 8.0 * n_field[2:-2, 2:-2, 3:-1]
        - 8.0 * n_field[2:-2, 2:-2, 1:-3]
        + n_field[2:-2, 2:-2, :-4]
    ) / (12.0 * h)
    n_in = n_field[2:-2, 2:-2, 2:-2]

    d_list = [dn_dx, dn_dy, dn_dz]
    G = np.zeros(n_in.shape[:3] + (3, 3), dtype=float)
    for i in range(3):
        G[..., i, i] = 1.0
        for j in range(3):
            G[..., i, j] += (ell * ell) * np.sum(d_list[i] * d_list[j], axis=-1)

    det_G = np.linalg.det(G)
    # Cancellation-free sqrt(1 + (det_G - 1)) - 1 = (det_G - 1) / (sqrt(det_G) + 1)
    e_geom_3d = float(np.sum((det_G - 1.0) / (np.sqrt(det_G) + 1.0)) * (h ** 3))

    J4 = np.stack([n_in, dn_dx, dn_dy, dn_dz], axis=-1)
    b_top_3d = float(-np.sum(np.linalg.det(J4)) * (h ** 3) / (2.0 * math.pi * math.pi))

    # Basepoint-preserving hedgehog equivariance + SU(2)->SO(3) double-cover check
    def su2_at_point(xv: float, yv: float, zv: float) -> np.ndarray:
        rv = math.sqrt(xv * xv + yv * yv + zv * zv)
        uv = rv / R_scale
        shv = math.sinh(uv)
        ch2v = math.cosh(uv) ** 2
        n0v = (shv * shv - 1.0) / ch2v
        fv = (2.0 / ch2v) * (shv / rv if rv > 1e-12 else 1.0 / R_scale)
        n1v, n2v, n3v = fv * xv, fv * yv, fv * zv
        return np.array(
            [
                [n0v + 1j * n3v, n2v + 1j * n1v],
                [-n2v + 1j * n1v, n0v - 1j * n3v],
            ],
            dtype=complex,
        )

    def g_z(alpha: float) -> np.ndarray:
        return np.array(
            [
                [math.cos(0.5 * alpha) - 1j * math.sin(0.5 * alpha), 0.0],
                [0.0, math.cos(0.5 * alpha) + 1j * math.sin(0.5 * alpha)],
            ],
            dtype=complex,
        )

    # Check equivariance at nontrivial angle alpha = 1.23 rad and point (0.8, -0.5, 0.6)
    alpha_t = 1.23
    x0, y0, z0 = 0.8, -0.5, 0.6
    # R_z(-alpha_t) (x0, y0, z0)
    xr = math.cos(alpha_t) * x0 + math.sin(alpha_t) * y0
    yr = -math.sin(alpha_t) * x0 + math.cos(alpha_t) * y0
    U_orig = su2_at_point(x0, y0, z0)
    U_rot_x = su2_at_point(xr, yr, z0)
    gt = g_z(alpha_t)
    equivariance_err = float(np.linalg.norm(gt @ U_rot_x @ gt.conj().T - U_orig))
    su2_double_cover_360_err = float(np.linalg.norm(g_z(2.0 * math.pi) + np.eye(2)))
    su2_double_cover_720_err = float(np.linalg.norm(g_z(4.0 * math.pi) - np.eye(2)))

    return {
        "n_grid": n_grid,
        "R_scale": R_scale,
        "box_half": box_half,
        "E_geom_3d_cartesian": e_geom_3d,
        "B_top_3d_cartesian": b_top_3d,
        "hedgehog_equivariance_err": equivariance_err,
        "su2_double_cover_360_err": su2_double_cover_360_err,
        "su2_double_cover_720_err": su2_double_cover_720_err,
    }


def radial_sinh_profile_reference(
    R_scale: float,
    box_half: float = 7.5,
    ell: float = 1.0,
    n_pts: int = 4000,
) -> dict[str, float]:
    """
    Exact radial quadrature of the SAME C^infinity sinh profile f(r) = pi - 2 arctan(sinh(r / R))
    used in dbi_s3_3d_cartesian_check (R = 1.5), reporting BOTH the full-R^3 integral (t in [0, pi/2])
    AND the ball-truncated r <= box_half integral on its exact endpoint domain
    t in [0, arctan(box_half / R_scale)] (note: Cartesian interior cubes exclude the 2-cell stencil
    border, so discrepancies include cube-vs-ball domain truncation as well as h^4 error).
    """
    def _integrate_to_tmax(t_max: float) -> tuple[float, float]:
        dt = t_max / n_pts
        t = (np.arange(n_pts, dtype=float) + 0.5) * dt
        sec2 = 1.0 / (np.cos(t) ** 2)
        r = R_scale * np.tan(t)
        dr = R_scale * sec2 * dt
        u = r / R_scale
        safe = u < 30.0
        u_safe = np.where(safe, u, 0.0)
        ch = np.cosh(u_safe)
        sh = np.sinh(u_safe)
        fp = np.where(safe, -2.0 / (R_scale * ch), 0.0)
        sin_f = np.where(safe, 2.0 * sh / (ch * ch), 0.0)
        a_term = (ell * ell) * (fp * fp)
        b_term = (ell * ell) * (sin_f * sin_f) / (r * r)
        sA = np.sqrt(1.0 + a_term)
        e_dens = 4.0 * math.pi * (r * r) * (a_term / (sA + 1.0) + sA * b_term) * dr
        b_dens = (-2.0 / math.pi) * (sin_f * sin_f) * fp * dr
        return float(np.sum(e_dens)), float(np.sum(b_dens))

    e_full, b_full = _integrate_to_tmax(0.5 * math.pi)
    e_ball, b_ball = _integrate_to_tmax(math.atan(box_half / R_scale))
    return {
        "R_scale": R_scale,
        "box_half": box_half,
        "E_geom_radial_exact": e_full,
        "E_geom_radial_r_le_box": e_ball,
        "B_check_full_R3": b_full,
        "B_check_r_le_box": b_ball,
    }


def radial_s3_energies_for_scale(
    R_scale: float,
    B_wind: int = 1,
    ell: float = 1.0,
    c_out: float = 0.0,
    n_pts: int = 2000,
) -> dict[str, float]:
    """
    Cancellation-free radial energy integrals on stereographic B-winding ansatz:
      f(r) = B_wind * (pi - 2 * arctan(r / R_scale)).
    For B = 1, the exact stereographic Coulomb unit integral is 5 / (4 pi R_scale) ~ 0.39789 / R_scale.
    """
    t = (np.arange(n_pts, dtype=float) + 0.5) * (0.5 * math.pi / n_pts)
    dt = 0.5 * math.pi / n_pts
    sec2 = 1.0 / (np.cos(t) ** 2)
    r = R_scale * np.tan(t)
    dr = R_scale * sec2 * dt

    f = B_wind * (math.pi - 2.0 * t)
    fp = -2.0 * B_wind / (R_scale * sec2)
    s2_r2 = (np.sin(f) ** 2) / (r ** 2)

    ell2 = ell * ell
    a_term = ell2 * (fp * fp)
    b_term = ell2 * s2_r2
    I1 = a_term + 2.0 * b_term
    sA = np.sqrt(1.0 + a_term)

    # Cancellation-free evaluations of sqrt(1 + I1) - 1 and sqrt(1 + a)(1 + b) - 1
    E_d1 = float(4.0 * math.pi * np.sum((r ** 2) * (I1 / (np.sqrt(1.0 + I1) + 1.0)) * dr))
    E_d2 = float(4.0 * math.pi * np.sum((r ** 2) * (a_term / (sA + 1.0) + sA * b_term) * dr))

    Q_r = (B_wind * math.pi - f + 0.5 * np.sin(2.0 * f)) / math.pi
    E_coul_unit = float(0.5 * np.sum((Q_r ** 2) / (r ** 2) * dr))
    E_d3 = E_d2 + c_out * E_coul_unit

    B_check = float(np.sum((-2.0 / math.pi) * (np.sin(f) ** 2) * fp * dr))
    r_rms_sq = float(np.sum((r ** 2) * (-2.0 / math.pi) * (np.sin(f) ** 2) * fp * dr) / B_wind)

    return {
        "R_scale": R_scale,
        "B_wind": B_wind,
        "E_d1": E_d1,
        "E_d2": E_d2,
        "E_coul_unit": E_coul_unit,
        "E_d3": E_d3,
        "B_check": B_check,
        "r_rms": math.sqrt(max(r_rms_sq, 0.0)),
    }


def relax_d3_soliton_radial(
    B_wind: int,
    c_out: float,
    beta_sk: float = 0.0,
    ell: float = 1.0,
    n_nodes: int = 240,
    r_scale_grid: float = 0.25,
) -> dict[str, Any]:
    """
    Radial profile relaxation of Model D3 (3D determinantal geometric DBI wrapping S^3
    + optional Skyrme-4 brane bending stiffness beta_sk * (2 a b + b^2)
    + exact 3D electrostatic self-energy of its topological charge density rho_B(r))
    using exact damped tridiagonal Newton optimization with 4-point Gauss-Legendre
    sub-quadrature on compactified s in [0, 1], r(s) = r_scale_grid * s / (1 - s).
    """
    ds = 1.0 / n_nodes
    gl_x_raw, gl_w_raw = np.polynomial.legendre.leggauss(4)
    xi = 0.5 * (gl_x_raw + 1.0)
    wq = 0.5 * gl_w_raw

    k_idx = np.arange(n_nodes, dtype=float)[:, None]
    s_q = (k_idx + xi[None, :]) * ds
    r_q = r_scale_grid * s_q / (1.0 - s_q)
    J_q = r_scale_grid / ((1.0 - s_q) ** 2)
    dr_q = wq[None, :] * J_q * ds
    w_vol_q = 4.0 * math.pi * (r_q * r_q) * dr_q
    w_coul_q = 0.5 * c_out * dr_q / (r_q * r_q)
    xi_left = (1.0 - xi)[None, :]
    xi_right = xi[None, :]
    inv_Jds = 1.0 / (J_q * ds)

    s_nodes = np.arange(1, n_nodes, dtype=float) * ds
    r_nodes = r_scale_grid * s_nodes / (1.0 - s_nodes)
    f0_init = B_wind * (math.pi - 2.0 * np.arctan(r_nodes / r_scale_grid))

    def energy_grad_hess(f_int: np.ndarray) -> tuple[float, np.ndarray, np.ndarray, np.ndarray]:
        f_full = np.empty(n_nodes + 1, dtype=float)
        f_full[0] = B_wind * math.pi
        f_full[1:-1] = f_int
        f_full[-1] = 0.0

        f_left = f_full[:-1, None]
        f_right = f_full[1:, None]
        f_q = xi_left * f_left + xi_right * f_right
        fp_q = (f_right - f_left) * inv_Jds

        sin_f = np.sin(f_q)
        sin_2f = np.sin(2.0 * f_q)
        cos_2f = np.cos(2.0 * f_q)
        inv_r2 = 1.0 / (r_q * r_q)
        s2_r2 = (sin_f * sin_f) * inv_r2

        ell2 = ell * ell
        a_term = ell2 * (fp_q * fp_q)
        b_term = ell2 * s2_r2
        A = 1.0 + a_term
        B = 1.0 + b_term
        sqrtA = np.sqrt(A)
        E_geom = float(np.sum(w_vol_q * (a_term / (sqrtA + 1.0) + sqrtA * b_term)))
        E_sk = float(np.sum(w_vol_q * beta_sk * (2.0 * a_term * b_term + b_term * b_term)))

        db_df = ell2 * sin_2f * inv_r2
        d2b_df2 = ell2 * (2.0 * cos_2f) * inv_r2
        dE_dfq = w_vol_q * (sqrtA * db_df + beta_sk * (2.0 * a_term + 2.0 * b_term) * db_df)
        dE_dfpq = w_vol_q * (B * ell2 * fp_q / sqrtA + beta_sk * 4.0 * ell2 * fp_q * b_term)

        Q_q = (B_wind * math.pi - f_q + 0.5 * sin_2f) / math.pi
        E_coul = float(np.sum(w_coul_q * (Q_q * Q_q)))
        dQ_dfq = -(2.0 / math.pi) * (sin_f * sin_f)
        d2Q_dfq2 = -(2.0 / math.pi) * sin_2f
        dE_dfq = dE_dfq + w_coul_q * (2.0 * Q_q * dQ_dfq)

        grad_full = np.zeros(n_nodes + 1, dtype=float)
        grad_full[:-1] += np.sum(dE_dfq * xi_left - dE_dfpq * inv_Jds, axis=1)
        grad_full[1:] += np.sum(dE_dfq * xi_right + dE_dfpq * inv_Jds, axis=1)

        h_ff = (
            w_vol_q * (
                sqrtA * d2b_df2
                + beta_sk * ((2.0 * a_term + 2.0 * b_term) * d2b_df2 + 2.0 * (db_df * db_df))
            )
            + w_coul_q * 2.0 * (dQ_dfq * dQ_dfq + Q_q * d2Q_dfq2)
        )
        h_fp = w_vol_q * (db_df * ell2 * fp_q / sqrtA + beta_sk * 4.0 * ell2 * fp_q * db_df)
        h_pp = w_vol_q * (B * ell2 / (A * sqrtA) + beta_sk * 4.0 * ell2 * b_term)

        diag_full = np.zeros(n_nodes + 1, dtype=float)
        diag_full[:-1] += np.sum(
            h_ff * (xi_left * xi_left) - 2.0 * h_fp * xi_left * inv_Jds + h_pp * (inv_Jds * inv_Jds),
            axis=1,
        )
        diag_full[1:] += np.sum(
            h_ff * (xi_right * xi_right) + 2.0 * h_fp * xi_right * inv_Jds + h_pp * (inv_Jds * inv_Jds),
            axis=1,
        )
        off_full = np.sum(
            h_ff * (xi_left * xi_right) + h_fp * (xi_left - xi_right) * inv_Jds - h_pp * (inv_Jds * inv_Jds),
            axis=1,
        )
        return E_geom + E_sk + E_coul, grad_full[1:-1], diag_full[1:-1], off_full[1:-1]

    _, g_ana, _, _ = energy_grad_hess(f0_init)
    eps_fd = 1e-7
    check_indices = [0, 1, n_nodes // 4, n_nodes // 2, (3 * n_nodes) // 4, n_nodes - 2]
    max_grad_fd_err = 0.0
    for idx in check_indices:
        fp_v = f0_init.copy()
        fm_v = f0_init.copy()
        fp_v[idx] += eps_fd
        fm_v[idx] -= eps_fd
        ep, _, _, _ = energy_grad_hess(fp_v)
        em, _, _, _ = energy_grad_hess(fm_v)
        g_fd_val = (ep - em) / (2.0 * eps_fd)
        max_grad_fd_err = max(max_grad_fd_err, abs(g_ana[idx] - g_fd_val))

    f_curr = f0_init.copy()
    n_int = f_curr.shape[0]
    converged = False
    E_curr, g_curr, d_curr, o_curr = energy_grad_hess(f_curr)
    for _ in range(120):
        gnorm = float(np.max(np.abs(g_curr)))
        if gnorm < 1e-11:
            converged = True
            break
        step = None
        for mu in (0.0, 1e-12, 1e-9, 1e-6, 1e-4, 1e-2, 1e-1, 1.0, 10.0, 100.0):
            ab = np.zeros((3, n_int), dtype=float)
            ab[0, 1:] = o_curr
            ab[1, :] = d_curr + mu * (1.0 + np.abs(d_curr))
            ab[2, :-1] = o_curr
            try:
                cand = solve_banded((1, 1), ab, -g_curr)
            except np.linalg.LinAlgError:
                continue
            if np.all(np.isfinite(cand)) and float(np.dot(g_curr, cand)) < 0.0:
                step = cand
                break
        if step is None:
            break
        alpha = 1.0
        g_dot_s = float(np.dot(g_curr, step))
        accepted = False
        for _ls in range(30):
            f_try = f_curr + alpha * step
            E_try, g_try, d_try, o_try = energy_grad_hess(f_try)
            if math.isfinite(E_try) and E_try <= E_curr + 1e-4 * alpha * g_dot_s:
                f_curr, E_curr, g_curr, d_curr, o_curr = f_try, E_try, g_try, d_try, o_try
                accepted = True
                break
            alpha *= 0.5
        if not accepted:
            break
    if float(np.max(np.abs(g_curr))) < 1e-10:
        converged = True

    f_opt = np.empty(n_nodes + 1, dtype=float)
    f_opt[0] = B_wind * math.pi
    f_opt[1:-1] = f_curr
    f_opt[-1] = 0.0

    f_left = f_opt[:-1, None]
    f_right = f_opt[1:, None]
    f_q = xi_left * f_left + xi_right * f_right
    fp_q = (f_right - f_left) * inv_Jds
    sin_f = np.sin(f_q)
    s2_r2 = (sin_f * sin_f) / (r_q * r_q)
    ell2 = ell * ell
    a_term = ell2 * (fp_q * fp_q)
    b_term = ell2 * s2_r2
    sqrtA = np.sqrt(1.0 + a_term)
    E_geom = float(np.sum(w_vol_q * (a_term / (sqrtA + 1.0) + sqrtA * b_term)))
    E_sk = float(np.sum(w_vol_q * beta_sk * (2.0 * a_term * b_term + b_term * b_term)))
    Q_q = (B_wind * math.pi - f_q + 0.5 * np.sin(2.0 * f_q)) / math.pi
    E_coul = float(np.sum(w_coul_q * (Q_q * Q_q)))
    E_tot = E_geom + E_sk + E_coul

    rho_w_q = (-2.0 / math.pi) * (sin_f * sin_f) * fp_q * dr_q
    B_num = float(np.sum(rho_w_q))
    r_rms = math.sqrt(max(float(np.sum((r_q * r_q) * rho_w_q) / B_wind), 0.0))
    max_abs_fp = float(np.max(np.abs(fp_q)))

    def derrick_energy(lam: float) -> float:
        a_l = ell2 * (lam * lam) * (fp_q * fp_q)
        b_l = ell2 * (lam * lam) * s2_r2
        sA_l = np.sqrt(1.0 + a_l)
        eg = float(np.sum((w_vol_q / (lam ** 3)) * (a_l / (sA_l + 1.0) + sA_l * b_l)))
        return eg + lam * (E_sk + E_coul)

    dl = 1e-4
    E_m = derrick_energy(1.0 - dl)
    E_0 = derrick_energy(1.0)
    E_p = derrick_energy(1.0 + dl)
    dE_dlam = (E_p - E_m) / (2.0 * dl)
    d2E_dlam2 = (E_p - 2.0 * E_0 + E_m) / (dl * dl)

    return {
        "B_wind": B_wind,
        "c_out": c_out,
        "beta_sk": beta_sk,
        "n_nodes": n_nodes,
        "converged": converged,
        "grad_inf_norm": float(np.max(np.abs(g_curr))),
        "grad_fd_max_err": max_grad_fd_err,
        "E_total": E_tot,
        "E_geom": E_geom,
        "E_skyrme4": E_sk,
        "E_coul": E_coul,
        "E_floor_2pi2_B": 2.0 * (math.pi ** 2) * (ell ** 3) * abs(B_wind),
        "E_excess_over_floor": E_tot - 2.0 * (math.pi ** 2) * (ell ** 3) * abs(B_wind),
        "B_winding_num": B_num,
        "r_rms": r_rms,
        "max_abs_fp": max_abs_fp,
        "derrick_dE_dlam_at_1": dE_dlam,
        "derrick_d2E_dlam2_at_1": d2E_dlam2,
    }


def run_p11d() -> dict[str, Any]:
    """True 3D geometric DBI S^3 topological wrapping, radial relaxation, & LEP scale audit."""
    E_floor_B1 = 2.0 * (math.pi ** 2)  # 19.739208802178716

    # (1) TRUE 3D Cartesian verification on N = 29 and N = 41 + exact matching radial sinh reference!
    cart_29 = dbi_s3_3d_cartesian_check(n_grid=29, R_scale=1.5, ell=1.0, box_half=7.5)
    cart_41 = dbi_s3_3d_cartesian_check(n_grid=41, R_scale=1.5, ell=1.0, box_half=7.5)
    rad_sinh_ref = radial_sinh_profile_reference(R_scale=1.5, box_half=7.5, ell=1.0, n_pts=4000)
    cart_41_E_rel_err = abs(cart_41["E_geom_3d_cartesian"] - rad_sinh_ref["E_geom_radial_exact"]) / rad_sinh_ref["E_geom_radial_exact"]
    cart_29_E_rel_err = abs(cart_29["E_geom_3d_cartesian"] - rad_sinh_ref["E_geom_radial_exact"]) / rad_sinh_ref["E_geom_radial_exact"]

    # (2) Cancellation-free Derrick scaling sweep across R in [2.0..0.001] for D1 (killed) vs D2 (floor!)
    scale_sweep = []
    for R_v in (2.0, 1.0, 0.5, 0.2, 0.05, 0.01, 0.001):
        scale_sweep.append(radial_s3_energies_for_scale(R_scale=R_v, B_wind=1, ell=1.0, c_out=0.0, n_pts=2000))

    d1_collapses_to_zero = bool(
        scale_sweep[-1]["E_d1"] < 0.01 and scale_sweep[-1]["E_d1"] < 1e-4 * scale_sweep[0]["E_d1"]
    )
    d2_stays_above_floor = all(r["E_d2"] >= E_floor_B1 - 1e-6 for r in scale_sweep)
    d2_approaches_floor_monotonically = bool(
        all(scale_sweep[i + 1]["E_d2"] < scale_sweep[i]["E_d2"] for i in range(len(scale_sweep) - 1))
        and abs(scale_sweep[-1]["E_d2"] - E_floor_B1) / E_floor_B1 < 5e-3
    )

    ell_schwinger_fm = ((2.0 * ALPHA_EM / math.pi) ** (1.0 / 3.0)) * BAR_LAMBDA_C_FM
    c_out_schwinger = 2.0 * (math.pi ** 2) * (R_E_FM / ell_schwinger_fm)

    # (3a) Model D3a (beta_sk = 0.0): pure geometric DBI S^3 + Coulomb mesh-steepening diagnostic
    d3a_b1_240 = relax_d3_soliton_radial(B_wind=1, c_out=c_out_schwinger, beta_sk=0.0, ell=1.0, n_nodes=240, r_scale_grid=0.25)
    d3a_b1_480 = relax_d3_soliton_radial(B_wind=1, c_out=c_out_schwinger, beta_sk=0.0, ell=1.0, n_nodes=480, r_scale_grid=0.25)
    d3a_mesh_steepens = bool(
        d3a_b1_240["converged"]
        and d3a_b1_480["converged"]
        and d3a_b1_240["max_abs_fp"] > 100.0
        and d3a_b1_480["max_abs_fp"] > 1.5 * d3a_b1_240["max_abs_fp"]
    )

    # (3b) Model D3b (beta_sk = 0.25): smooth radial equilibrium on N = 240 -> 480
    d3b_b1_240 = relax_d3_soliton_radial(B_wind=1, c_out=c_out_schwinger, beta_sk=0.25, ell=1.0, n_nodes=240, r_scale_grid=0.5)
    d3b_b1_480 = relax_d3_soliton_radial(B_wind=1, c_out=c_out_schwinger, beta_sk=0.25, ell=1.0, n_nodes=480, r_scale_grid=0.5)
    d3b_refinement_E_drift = abs(d3b_b1_480["E_total"] - d3b_b1_240["E_total"]) / d3b_b1_480["E_total"]
    d3b_refinement_r_drift = abs(d3b_b1_480["r_rms"] - d3b_b1_240["r_rms"]) / d3b_b1_480["r_rms"]
    d3b_virial_ratio = abs(d3b_b1_240["derrick_dE_dlam_at_1"]) / max(abs(d3b_b1_480["derrick_dE_dlam_at_1"]), 1e-15)
    d3b_slope_drift = abs(d3b_b1_480["max_abs_fp"] - d3b_b1_240["max_abs_fp"]) / d3b_b1_480["max_abs_fp"]

    # Quadrature-based spherical B = 2 hedgehog trial comparison (nonspherical minimization not tested here)
    d3b_b2_240 = relax_d3_soliton_radial(B_wind=2, c_out=c_out_schwinger, beta_sk=0.25, ell=1.0, n_nodes=240, r_scale_grid=0.6)

    # Physical scale audit at Schwinger T = eps0 E_S^2
    d3b_phys_mass_mev = (d3b_b1_480["E_total"] / E_floor_B1) * M_E_MEV
    d3b_phys_r_rms_fm = d3b_b1_480["r_rms"] * ell_schwinger_fm
    d3b_lep_overshoot_ratio = d3b_phys_r_rms_fm / LEP_BOUND_FM

    # Rescaled Coulomb self-energy of the relaxed D3b profile at R_rms = 1e-4 fm, compared
    # directly against exact compact benchmarks (uniform solid ball & hollow spherical shell)
    # — scoped to these explicit charge profiles (NOT a universal lower bound over all distributions!).
    d3b_coulomb_at_lep_mev = (
        (d3b_b1_480["E_coul"] / c_out_schwinger)
        * d3b_b1_480["r_rms"]
        * (ALPHA_EM * HBARC_MEV_FM / LEP_BOUND_FM)
    )
    uniform_ball_coulomb_at_lep_mev = ((0.6) ** 1.5) * (ALPHA_EM * HBARC_MEV_FM / LEP_BOUND_FM)
    hollow_shell_coulomb_at_lep_mev = 0.5 * (ALPHA_EM * HBARC_MEV_FM / LEP_BOUND_FM)

    passed = bool(
        abs(cart_41["B_top_3d_cartesian"] - 1.0) < 0.02
        and abs(cart_41["B_top_3d_cartesian"] - 1.0) < abs(cart_29["B_top_3d_cartesian"] - 1.0)
        and cart_41_E_rel_err < 0.01
        and cart_41_E_rel_err < cart_29_E_rel_err
        and cart_41["E_geom_3d_cartesian"] > E_floor_B1 * 0.99
        and cart_41["hedgehog_equivariance_err"] < 1e-14
        and cart_41["su2_double_cover_360_err"] < 1e-14
        and cart_41["su2_double_cover_720_err"] < 1e-14
        and d1_collapses_to_zero
        and d2_stays_above_floor
        and d2_approaches_floor_monotonically
        and d3a_mesh_steepens
        and d3b_b1_240["converged"]
        and d3b_b1_480["converged"]
        and d3b_b1_240["grad_fd_max_err"] < 1e-6
        and d3b_b1_480["grad_fd_max_err"] < 1e-6
        and d3b_b1_480["grad_inf_norm"] < 1e-10
        and d3b_slope_drift < 5e-3
        and d3b_b1_480["max_abs_fp"] < 5.0
        and d3a_b1_480["max_abs_fp"] > 400.0
        and d3b_refinement_E_drift < 1e-4
        and d3b_refinement_r_drift < 1e-4
        and abs(d3b_b1_480["derrick_dE_dlam_at_1"]) < 5e-4
        and d3b_virial_ratio > 3.5
        and d3b_b1_480["derrick_d2E_dlam2_at_1"] > 10.0
        and d3b_b2_240["converged"]
        and abs(d3b_b2_240["B_winding_num"] - 2.0) < 1e-3
        and d3b_b2_240["E_total"] > 2.0 * E_floor_B1
        and d3b_lep_overshoot_ratio > 1e4
        and d3b_coulomb_at_lep_mev > uniform_ball_coulomb_at_lep_mev
        and uniform_ball_coulomb_at_lep_mev > 6000.0
    )

    return {
        "module": "P11D",
        "passed": passed,
        "scope_note": (
            "3D Cartesian tests evaluate a prescribed C^infinity B=1 hedgehog over interior stencil "
            "cubes [-box_half+2h, box_half-2h]^3 and compare against both full-R^3 and r <= box_half "
            "radial sinh quadratures (differences include domain truncation and finite-grid error). "
            "Equivariance and g(2 pi)=-I / g(4 pi)=+I verify the SU(2)->SO(3) double cover and "
            "basepoint-preserving rotation (NOT dynamical spin quantization). D3a establishes mesh "
            "steepening on N=240->480 (not a continuum shock proof); D3b establishes smooth radial "
            "stationarity on the two tested meshes (not C^infinity proof or nonspherical stability); "
            "B=2 is a quadrature-based spherical hedgehog trial comparison with nonzero radial dilation "
            "residual (nonspherical minimization for B=2 is not tested for this functional). The LEP "
            "Coulomb energy comparison is scoped to the rescaled D3b profile and exact uniform-ball / "
            "hollow-shell benchmarks (not a universal lower bound over all densities)."
        ),
        "E_floor_B1_exact_2pi2": E_floor_B1,
        "cartesian_3d_N29": cart_29,
        "cartesian_3d_N41": cart_41,
        "radial_sinh_reference_R15": rad_sinh_ref,
        "cartesian_N29_E_rel_err_vs_radial": cart_29_E_rel_err,
        "cartesian_N41_E_rel_err_vs_radial": cart_41_E_rel_err,
        "derrick_scale_sweep_D1_vs_D2": scale_sweep,
        "d1_trace_dbi_collapses_to_zero": d1_collapses_to_zero,
        "d2_det_dbi_stays_above_floor": d2_stays_above_floor,
        "d2_det_dbi_shrinks_monotonically_to_floor": d2_approaches_floor_monotonically,
        "ell_schwinger_fm": ell_schwinger_fm,
        "c_out_schwinger_dimless": c_out_schwinger,
        "d3a_pure_dbi_coulomb_N240": d3a_b1_240,
        "d3a_pure_dbi_coulomb_N480": d3a_b1_480,
        "d3a_mesh_steepens_with_N": d3a_mesh_steepens,
        "d3b_smooth_skyrme4_N240": d3b_b1_240,
        "d3b_smooth_skyrme4_N480": d3b_b1_480,
        "d3b_refinement_E_rel_drift": d3b_refinement_E_drift,
        "d3b_refinement_r_rel_drift": d3b_refinement_r_drift,
        "d3b_slope_rel_drift": d3b_slope_drift,
        "d3b_virial_convergence_ratio_240_over_480": d3b_virial_ratio,
        "d3b_b2_spherical_trial_N240": d3b_b2_240,
        "d3b_phys_mass_at_schwinger_mev": d3b_phys_mass_mev,
        "d3b_phys_r_rms_at_schwinger_fm": d3b_phys_r_rms_fm,
        "d3b_lep_overshoot_ratio": d3b_lep_overshoot_ratio,
        "d3b_coulomb_at_lep_mev": d3b_coulomb_at_lep_mev,
        "uniform_ball_coulomb_at_lep_mev": uniform_ball_coulomb_at_lep_mev,
        "hollow_shell_coulomb_at_lep_mev": hollow_shell_coulomb_at_lep_mev,
        "honest_wall_summary": (
            f"Full 3D determinantal geometric DBI wrapping S^3 eliminates Derrick zero-energy collapse "
            f"(quantized topological floor 2 pi^2 T ell^3 |B|, verified on 3D Cartesian grids against "
            f"its exact matching radial reference). Pure DBI S^3 + Coulomb (D3a) shows mesh steepening "
            f"(max|f'| = {d3a_b1_240['max_abs_fp']:.1f} -> {d3a_b1_480['max_abs_fp']:.1f} on N=240->480); "
            f"adding Skyrme-4 brane bending (D3b, beta_sk=0.25) gives smooth radial stationarity on the "
            f"tested meshes (max|f'|={d3b_b1_480['max_abs_fp']:.2f}, 4x dilation-residual drop). "
            f"At Schwinger tension, D3b's RMS radius is {d3b_phys_r_rms_fm:.2f} fm ({d3b_lep_overshoot_ratio:.0f}x LEP); "
            f"rescaling the D3b profile to R_rms = 1e-4 fm gives {d3b_coulomb_at_lep_mev:.1f} MeV of "
            f"electrostatic self-energy (vs {uniform_ball_coulomb_at_lep_mev:.1f} MeV for a uniform ball "
            f"and {hollow_shell_coulomb_at_lep_mev:.1f} MeV for a hollow shell)."
        ),
    }


# =============================================================================
# FORMATTER & DRIVER
# =============================================================================

def format_stdout_from_results(results: dict[str, Any]) -> str:
    """Deterministic stdout formatter reconstructing exact output from saved JSON alone."""
    p11a = results["P11A"]
    p11b = results["P11B"]
    p11c = results["P11C"]
    p11d = results["P11D"]
    ec = p11c["electric_records"]
    bm = p11c["bion_radial_b_modes"]

    lines = [
        "=== PROBE 11: 3+1D RELATIVISTIC DBI BRANE, BION THROAT, BIREFRINGENCE & S^3 WRAPPING ===",
        f"script_sha256: {results['script_sha256']}",
        "",
        f"[P11A] Exact 3+1D DBI Determinant, Vacuum Seal, Head-On Superposition & BIon Pin: {'PASS' if p11a['passed'] else 'FAIL'}",
        f"  4x4 symbolic vector identity exact: {p11a['symbolic_4x4_vector_identity_exact']} (max num err = {p11a['numeric_4x4_vs_vector_max_err']:.3e})",
        f"  Free circular wave seal exact: {p11a['free_circular_photon_seal_exact']} | Two parallel waves exact: {p11a['two_parallel_photons_seal_exact']}",
        f"  Imposed head-on superpositions: parallel E Delta = {p11a['headon_parallel_E_delta']} | crossed E Delta = {p11a['headon_crossed_E_delta']}",
        f"  Exterior BIon exact: {p11a['static_bion_exact_solution']} | Isotropic doorway exact: {p11a['bion_isotropic_doorway_exact']}",
        f"  Cross-Hessian (w <-> EM): vacuum max = {p11a['vacuum_w_em_cross_hessian_max']:.3e}, BIon r_NL err = {p11a['bion_rNL_w_em_cross_hessian_err']:.3e}, B-block err = {p11a['bion_rNL_magnetic_block_err']:.3e}",
        "",
        f"[P11B] 3+1D BIon Exterior Energy, Finite-w Cap vs LEP Wall, & v=0.99c Boost: {'PASS' if p11b['passed'] else 'FAIL'}",
        f"  Plain BI (w=0) for m_e: r_BI = {p11b['plain_bi_radius_for_me_fm']:.4f} fm ({p11b['plain_bi_lep_overshoot_ratio']:.1f}x LEP 1e-4 fm); at r_NL: U = {p11b['plain_bi_at_rNL_mev_4000']:.5f} MeV (quad err = {p11b['plain_bi_quad_rel_err']:.3e})",
        f"  BIon exterior capped at r_core = r_e ({p11b['r_e_fm']:.4f} fm): U = {p11b['bion_at_re_mev_4000']:.5f} MeV (err = {p11b['bion_at_re_mass_rel_err']:.3e}), w_max = {p11b['bion_wmax_at_re_fm']:.2f} fm vs bar_lambda_C = {p11b['bar_lambda_c_fm']:.2f} fm (err = {p11b['bion_wmax_vs_compton_rel_err']:.3e})",
        f"  HONEST KILL WALL (BIon at LEP 1e-4 fm): U = {p11b['bion_at_lep_1e-4fm_energy_mev']:.1f} MeV ({p11b['bion_at_lep_mass_ratio_over_me']:.1f}x m_e), w_max = {p11b['bion_at_lep_wmax_fm']:.1f} fm",
        f"  3D Boost (v=0.99c, gamma={p11b['boost_records_cw1'][3]['gamma']:.4f}): c_w=c max|Delta-1| = {p11b['boost_records_cw1'][3]['max_delta_dev_from_1']:.3e}, ptwise H'/(gamma^2 H) err = {p11b['boost_records_cw1'][3]['max_pointwise_H_over_gamma2_Hrest_err']:.2e}, matched-node U(0.99)/U(0) vs gamma err = {p11b['boost_099_U_ratio_vs_gamma_rel_err']:.3e}, abs shell err = {p11b['boost_records_cw1'][3]['rel_err_vs_gamma_U0']:.4f} -> {p11b['boost_099_fine_cw1']['rel_err_vs_gamma_U0']:.4f}",
        f"  Anisotropic imposed boost (v=0.99c, r_core=0.5): c_w=c max|Delta-1| = {p11b['boost_099_core05_cw1']['max_delta_dev_from_1']:.3e} vs c_w=10c min(Delta) = {p11b['boost_099_core05_cw10_control']['min_delta']:.3f} (real-branch fail = {p11b['boost_099_core05_cw10_control']['has_negative_delta']})",
        "",
        f"[P11C] 3+1D Magnetar Birefringence, Causality & BIon Radial-Magnetic Check: {'PASS' if p11c['passed'] else 'FAIL'}",
        f"  Constitutive Hessian FD err = {p11c['constitutive_matrix_fd_err']:.3e} | Exact-Q controls: tilted={p11c['tilted_cone_control']['hyperbolic']} (err={p11c['tilted_cone_root_err']:.2e}), tiny_im={p11c['tiny_imag_instability_control']['hyperbolic']}, slow90/45={p11c['healthy_slow_b_control']['hyperbolic']}/{p11c['healthy_slow_b_45deg_control']['hyperbolic']} (split={p11c['healthy_slow_b_45deg_split_40digit']:.3e}), jordan={p11c['defective_jordan_threshold_control']['hyperbolic']}, xJordan/xIm={p11c['crossed_jordan_k4_control']['hyperbolic']}/{p11c['crossed_tiny_imag_k4_control']['hyperbolic']}, micro={p11c['tilted_micro_speed_control']['phys_eigs_real'][0]:.3e} (err={p11c['tilted_micro_speed_rel_err']:.2e})",
        f"  Pure DBI (kappa=1, 35 pts): max |v_fast - v_slow| = {p11c['pure_dbi_max_birefringence_across_B_and_theta']:.3e} (exact ZERO birefringence), max |v| = {p11c['pure_dbi_max_speed']:.6f}",
        f"  QED-matched (kappa=7/4, 35 pts): weak-field (n_par-1)/(n_perp-1) = {p11c['qed_ext_kappa74_weak_field_biref_ratio']:.6f} (err vs 1.75 = {p11c['qed_ext_kappa74_weak_field_ratio_err_vs_7_over_4']:.3e}), all hyperbolic in B = {p11c['qed_ext_kappa74_all_hyperbolic_in_B']}, max |v|_B = {p11c['qed_ext_kappa74_max_speed_in_B']:.6f}",
        f"  Electric causality: kappa=-0.5 v_fast = {ec['kappa_neg05_e050']['v_fast']:.4f} (SUPERLUMINAL!); pure DBI e=0.99 biref = {abs(ec['kappa_100_e099']['v_fast'] - ec['kappa_100_e099']['v_slow']):.2e}; kappa=7/4 e_crit = {ec['kappa_74_e_crit_exact']:.4f} (e=0.75 hyp={ec['kappa_74_e075']['hyperbolic']}, e=0.77 hyp={ec['kappa_74_e077']['hyperbolic']}, max_imag={ec['kappa_74_e077']['max_imag']:.4f})",
        f"  BIon radial-B v^2 = invmu_zz/eps_perp (e0=2.0): pure DBI = {bm['pure_dbi_kappa1']['v_sq']:.4f}, naive k=0.5 = {bm['naive_kappa05_subluminal']['v_sq']:.4f} (subluminal!), naive k=-0.5 = {bm['naive_kappaneg05_superluminal']['v_sq']:.4f} (SUPERLUMINAL!), naive k=7/4 = {bm['naive_kappa74_unstable']['v_sq']:.4f} (UNSTABLE!), cov-completed k=7/4: invmu_zz={bm['lorentz_completed_kappa74_stable']['invmu_zz']:.4f}, v^2={bm['lorentz_completed_kappa74_stable']['v_sq']:.4f} (boosted max|Delta-1|={p11c['bion_boosted_099_covariant_max_delta_dev']:.2e}, max|V|={p11c['bion_boosted_099_covariant_max_V_norm']:.2e})",
        "",
        f"[P11D] True 3D Geometric DBI Wrapping S^3 (SU(2)) & Radial Relaxation: {'PASS' if p11d['passed'] else 'FAIL'}",
        f"  3D Cartesian check (sinh R=1.5, radial ref E_full={p11d['radial_sinh_reference_R15']['E_geom_radial_exact']:.4f}, E_r<=7.5={p11d['radial_sinh_reference_R15']['E_geom_radial_r_le_box']:.4f}): N=29 (B={p11d['cartesian_3d_N29']['B_top_3d_cartesian']:.5f}, E={p11d['cartesian_3d_N29']['E_geom_3d_cartesian']:.4f}, err={p11d['cartesian_N29_E_rel_err_vs_radial']:.4f}) -> N=41 (B={p11d['cartesian_3d_N41']['B_top_3d_cartesian']:.5f}, E={p11d['cartesian_3d_N41']['E_geom_3d_cartesian']:.4f}, err={p11d['cartesian_N41_E_rel_err_vs_radial']:.4f}); equivar err={p11d['cartesian_3d_N41']['hedgehog_equivariance_err']:.2e}, SU(2) 360/720 err={p11d['cartesian_3d_N41']['su2_double_cover_360_err']:.2e}/{p11d['cartesian_3d_N41']['su2_double_cover_720_err']:.2e}",
        f"  Derrick sweep (R=2.0 -> 0.001): D1 trace DBI collapses E = {p11d['derrick_scale_sweep_D1_vs_D2'][0]['E_d1']:.3f} -> {p11d['derrick_scale_sweep_D1_vs_D2'][-1]['E_d1']:.6f}; D2 det DBI approaches floor 2pi^2 = {p11d['E_floor_B1_exact_2pi2']:.4f} ({p11d['derrick_scale_sweep_D1_vs_D2'][-1]['E_d2']:.4f})",
        f"  D3a pure DBI+Coulomb mesh steepening (beta_sk=0): E(N480) = {p11d['d3a_pure_dbi_coulomb_N480']['E_total']:.5f}, max|f'| = {p11d['d3a_pure_dbi_coulomb_N240']['max_abs_fp']:.1f} -> {p11d['d3a_pure_dbi_coulomb_N480']['max_abs_fp']:.1f} (dilation res = {p11d['d3a_pure_dbi_coulomb_N480']['derrick_dE_dlam_at_1']:.3f})",
        f"  D3b smooth DBI+Skyrme4+Coulomb (beta_sk=0.25, N=480): E = {p11d['d3b_smooth_skyrme4_N480']['E_total']:.5f} (geom={p11d['d3b_smooth_skyrme4_N480']['E_geom']:.4f}, sk4={p11d['d3b_smooth_skyrme4_N480']['E_skyrme4']:.4f}, coul={p11d['d3b_smooth_skyrme4_N480']['E_coul']:.4f}), r_rms = {p11d['d3b_smooth_skyrme4_N480']['r_rms']:.5f}, max|f'|={p11d['d3b_smooth_skyrme4_N480']['max_abs_fp']:.2f}, |grad|={p11d['d3b_smooth_skyrme4_N480']['grad_inf_norm']:.2e}, FD err(N240/N480)={p11d['d3b_smooth_skyrme4_N240']['grad_fd_max_err']:.2e}/{p11d['d3b_smooth_skyrme4_N480']['grad_fd_max_err']:.2e}",
        f"  D3b radial Virial & refinement (240->480): dE/dlam = {p11d['d3b_smooth_skyrme4_N240']['derrick_dE_dlam_at_1']:.2e} -> {p11d['d3b_smooth_skyrme4_N480']['derrick_dE_dlam_at_1']:.2e} ({p11d['d3b_virial_convergence_ratio_240_over_480']:.2f}x), d2E/dlam2 = {p11d['d3b_smooth_skyrme4_N480']['derrick_d2E_dlam2_at_1']:.3f}, E_drift = {p11d['d3b_refinement_E_rel_drift']:.2e}, r_drift = {p11d['d3b_refinement_r_rel_drift']:.2e}; B=2 sph trial E = {p11d['d3b_b2_spherical_trial_N240']['E_total']:.4f} (dE/dlam={p11d['d3b_b2_spherical_trial_N240']['derrick_dE_dlam_at_1']:.2f})",
        f"  HONEST SCALE WALL (D3b at Schwinger T): M = {p11d['d3b_phys_mass_at_schwinger_mev']:.4f} MeV, R_rms = {p11d['d3b_phys_r_rms_at_schwinger_fm']:.2f} fm ({p11d['d3b_lep_overshoot_ratio']:.0f}x LEP); Coulomb at R_rms=1e-4 fm: D3b={p11d['d3b_coulomb_at_lep_mev']:.1f} MeV (uniform ball={p11d['uniform_ball_coulomb_at_lep_mev']:.1f} MeV, hollow shell={p11d['hollow_shell_coulomb_at_lep_mev']:.1f} MeV)",
        "",
        f"OVERALL: {results['modules_passed']}/4 PASS | all_modules_passed={results['all_modules_passed']} | run_valid={results['run_valid']} | all_modules_executed_ok={results['all_modules_executed_ok']}",
    ]
    return "\n".join(lines) + "\n"


def main() -> None:
    t0 = time.perf_counter()
    script_path = Path(__file__).resolve()
    script_sha256 = hashlib.sha256(script_path.read_bytes()).hexdigest()

    p11a = run_p11a()
    p11b = run_p11b()
    p11c = run_p11c()
    p11d = run_p11d()

    modules = [p11a, p11b, p11c, p11d]
    modules_passed = sum(1 for m in modules if m["passed"])
    all_modules_passed = bool(modules_passed == len(modules))
    all_modules_executed_ok = all(isinstance(m.get("passed"), bool) for m in modules)
    run_valid = bool(
        all_modules_executed_ok
        and p11a["symbolic_4x4_vector_identity_exact"]
        and p11a["numeric_4x4_vs_vector_max_err"] < 1e-14
        and p11b["plain_bi_quad_rel_err"] < 1e-6
        and p11c["constitutive_matrix_fd_err"] < 1e-7
        and p11c["tilted_cone_root_err"] < 1e-12
        and p11d["d3b_smooth_skyrme4_N240"]["grad_fd_max_err"] < 1e-6
        and p11d["d3b_smooth_skyrme4_N480"]["grad_fd_max_err"] < 1e-6
        and p11d["d3b_smooth_skyrme4_N480"]["converged"]
        and p11d["d3b_refinement_E_rel_drift"] < 1e-4
    )
    elapsed_sec = time.perf_counter() - t0

    results = {
        "probe": "probe11_3d_dbi_brane_throat",
        "script_path": str(script_path),
        "script_sha256": script_sha256,
        "elapsed_sec": elapsed_sec,
        "modules_passed": modules_passed,
        "all_modules_passed": all_modules_passed,
        "all_modules_executed_ok": all_modules_executed_ok,
        "run_valid": run_valid,
        "P11A": p11a,
        "P11B": p11b,
        "P11C": p11c,
        "P11D": p11d,
    }

    out_dir = script_path.parent.parent / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    json_path = out_dir / "probe11_3d_dbi_brane_throat_results.json"
    stdout_path = out_dir / "probe11_3d_dbi_brane_throat_stdout.txt"

    json_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    stdout_text = format_stdout_from_results(results)
    stdout_path.write_text(stdout_text, encoding="utf-8")
    print(stdout_text, end="")


if __name__ == "__main__":
    main()
