#!/usr/bin/env python3
"""
Probe 20: Dynamical 0PN Free Fall of Two Localized 3D Field Knots on a Flat (W = 0)
          Teleparallel Brane -- Laue Virial Balance, No-Geodesic-Axiom Wave Fall,
          and Live Two-Body Mutual Newtonian Attraction
====================================================================================

Closes Step 2 Item 1 (dynamical 0PN sourcing and mutual free fall of two localized
field knots in our flat W = 0 Teleparallel brane, without imposing a point-particle
geodesic law or an external 1/r potential) across three modules:

  P20A: Covariant Field-Force Identity, Laue/Virial Balance, & Composition-Independent
        TEGR Exterior Potentials (Phi = Psi = -G E_tot / r):
        (1) Symbolic SymPy verification on the flat (W = 0) coframe g_{00} = -(1 + 2 Phi),
            g_{ij} = (1 - 2 Psi) delta_{ij}:
            - O(Phi, Psi) matter Lagrangian L_1 == -(Phi * T^{00}_flat + Psi * T^{ii}_flat),
              yielding the exact on-shell field-momentum balance
                d/dt int P_i d^3x = -int [ T^{00}_flat d_i Phi + T^{ii}_flat d_i Psi ] d^3x + O(eps^2).
            - Static sourced TEGR field equations from L_stat = (1/(16 pi G))[2|grad Psi|^2
              - 4 grad Phi . grad Psi] - Phi T^{00} - Psi T^{ii}:
                nabla^2 Psi = 4 pi G T^{00},    nabla^2 Phi = 4 pi G (T^{00} + T^{ii}),
              contrasted with Type-2 positive elasticity (c3 = +1):
                nabla^2 Psi = 4 pi G * (1/2)(T^{00} + T^{ii}),
                nabla^2 Phi = 4 pi G * ((3/2) T^{00} + (1/2) T^{ii}).
            - Exact analytic Laue/virial cancellation int T^{ii} d^3x == 0 for two trapped-light
              equilibrium cavities: (a) surface-tension shell (2/3 radiation + 1/3 2D tension wall),
              (b) volume-bag cavity (3/4 radiation + 1/4 negative-pressure bag), contrasted with
              executable unbalanced source controls (zero wall tension eta_b = 0 on the 2/3-rad
              shell -> M_Phi/M_Psi = 5/3; pure radiation with no wall -> M_Phi/M_Psi = 2, gamma_eff = 1/2).
        (2) Global C^infinity real-analytic 3D relativistic Q-ball standing-wave knots (zero artificial
            walls, U(s) = (1/2) s - (1/2) s^2 + (1/6) s^3, solved globally on [0, 35] via pure-NumPy
            sinh-mapped even-Chebyshev spectral collocation with exact parity f'(0) = 0 and linear Robin
            Yukawa decay BC f'(R)+(kap+1/R)f(R)=0 (<= 1e-13 absolute endpoint defect on returned profiles),
            zero spline knots / zero tail splice, direct 2nd-order scalar ODE residual < 1e-9 across all
            14,001 grid+midpoint evaluations, independently cross-checked by scipy.integrate.solve_bvp on r_max = 40):
            - Thick-wall knot (w = 0.85, E = 63.630265, r_rms = 2.931749, grad = 20.17%) vs. thin-wall
              knot (w = 0.62, E = 871.286887, r_rms = 6.022224, grad = 13.66%, 13.69x mass ratio):
              both satisfy |int T^{ii} d^3x| / E_tot < 1e-12, exhibit a large strictly negative internal
              core split (Phi(0) - Psi(0))/G = -4 pi int r T^{ii}(r) dr (-9.85 and -32.99), and unify
              outside to |M_Phi / M_Psi - 1| < 1e-12 (gamma_eff = 1, composition-independent WEP).

  P20B: Live Wave-Field Free Fall & Deflection Without Imposing Any Geodesic Law:
        (1) Live 3+1D axisymmetric (r, z) symplectic velocity-Verlet evolution (Nr=44, Nz=96, dr=dz=0.25)
            of the w = 0.85 3D Q-ball in linear coframe gradients (Phi = g_phi z, Psi = g_psi z, g = 1e-4)
            using ONLY the covariant curved-metric scalar field PDE (zero particle axioms!):
            - TEGR (g_phi = g_psi = g): |a_z/g + 1| < 0.01 and |(dP_z/dt)/(M g) + 1| < 0.01 (actual ~-0.998).
            - Clock-only (g_phi = g, g_psi = 0): |a_z/g + 1| < 0.01 and |(dP_z/dt)/(M g) + 1| < 0.01 (actual ~-0.997).
            - Ruler-only (g_phi = 0, g_psi = g): |a_z/g| < 0.002 and |(dP_z/dt)/(M g)| < 0.002 (>99.8% live
              dynamical cancellation of the spatial ruler-stretch force by internal virial balance!).
            - Symplectic time-reversibility (80 steps forward + momentum flip + 80 steps back)
              verified to < 1e-12 (actual ~2.5e-15) relative field/momentum error; sampled Hamiltonian drift
              dH/H < 1e-6 (actual ~4.2e-7).
        (2) Out-of-equilibrium compressed 3D lump control (f(1.25 r) in Ruler-only Phi=0, Psi=g z):
            breaking virial balance immediately turns on a large anomalous Psi-force
            (dP_z/dt)/(E g) > 0.08 (actual ~+0.095) matching predicted -int(T^{ii})/E (~+0.100, |diff| < 0.01,
            and exact continuum Derrick scaling (alpha^2 - 1) f_grad / ((1 - f_grad) + alpha^2 f_grad) = +0.1019;
            vs. |(dP_z/dt)/(M g)| < 0.002 at scale=1.0).
        (3) Live unbound massless wavepacket (U = 0, 128x256 grid dx=0.25, dz=0.125, dt=0.01, 400 steps,
            exact 2D-FFT positive-frequency carrier along x in transverse z-gradient, zero geodesic axiom,
            sampled dH/H < 1e-7, actual ~3.4e-8):
            - Live canonical momentum rate (dP_z/dt)/(E g) matches -(g_phi + g_psi)/g within < 0.005
              (-2, -4/3, -1, -1; actual ~0.07% error).
            - Live coordinate centroid acceleration a_z/g matches exact Shapiro-corrected relativistic
              optics -(g_phi + g_psi)/g * (1 - 2 <k_z^2 / k^2>) to < 0.1% (< 0.001, strictly enforced
              in both producer and validator on stored and recomputed errors; actual ~0.058% at dt=0.01,
              ~0.075% at dt=0.005, ~0.081% in the exact-time limit -- meeting the < 0.1% target does not
              require space-time error cancellation).

  P20C: Live Two-Body Mutual 0PN Free Fall of Two Unequal-Mass 3D Field Knots on One Shared
        Flat (W = 0) Teleparallel Brane (ZERO Fixed External Field, ZERO Imposed Geodesic Law):
        - Two distinct complex scalar species (psi_1 at w_1 = 0.85, M_1 ~ 63.7; psi_2 at w_2 = 0.78,
          M_2 ~ 103.8; mass ratio M_2/M_1 ~ 1.630) coupled identically to ONE shared live axisymmetric
          3D coframe (Phi, Psi) on Nr=44, Nz=180 (dr=dz=0.30, Z in [-26.85, +26.85], G = 1e-6).
        - Pure-NumPy DST-I + Thomas tridiagonal interior axisymmetric Poisson solver (zero SuperLU/BLAS
          version drift!) with cell-center axisymmetric ring-Green outer boundary conditions (zeroed
          boundary-source rim columns omit ~4.24e-7 initially in paired runs and < 1e-5 [actual <= ~3.11e-6]
          maximum across all paired and single-knot control Poisson solves, both recorded explicitly).
          Potentials are sourced at each step by predictor-synchronized full-step leading O(G^0) flat-background
          stress densities (T^{00}, T^{ii}), and centroids are sampled at synchronized full-step momenta.
        - Two separations (R0 = 14.0 and R0 = 18.0) in TEGR, each paired with dedicated single-knot
          live self-force controls (only1, only2): enforces approximate mutual 0PN attraction
          |a_i/Newt - 1| < 0.005 (< 0.5%, actual ~0.25%), approximate action-reaction
          |(|a_1/a_2|/(M_2/M_1)) - 1| < 0.001 (< 0.1%, actual ~0.035%), and approximate 1/R^2 scaling
          R_0 = 14 -> 18 within < 0.001 (< 0.1%, actual ~0.013%).
        - Discriminating non-TEGR live two-body control (Type-2 positive elasticity c3 = +1 at R0 = 14.0):
          enforces live |a_i/Newt - 1.5| < 0.01 (< 1%, G_eff = 3 G / 2, matching P19B/P20A) while
          P20B's massless packet bends at only 2/3 x GR relative to G_eff.

Scope / Open items explicitly outside Probe 20:
  - Quasi-static 0PN linearized TEGR/NGR Poisson constraints with O(G^0) flat-background sources
    are used in P20C (no retarded 2.5PN gravitational-wave radiation or 1PN frame dragging); two
    distinct scalar species isolate pure gravitational attraction from direct short-range phase
    overlap; nonlinear strong-field TEGR/GR, spin-1/2 axial-torsion coupling, and cosmological-
    constant balance remain open for Items 2-4.
"""

from __future__ import annotations

import functools
import hashlib
import json
import math
import os
import pathlib
import sys
import time
from typing import Any, Dict, Iterable, List, Tuple

import numpy as np
import numpy.polynomial.chebyshev as np_cheb
import scipy.integrate as spi
import scipy.special as spsp
import sympy as sp

SCRIPT_PATH = pathlib.Path(__file__).resolve()
RESULTS_DIR = SCRIPT_PATH.parent.parent / "results"
JSON_OUT = RESULTS_DIR / "probe20_3d_teleparallel_0pn_two_knot_freefall_results.json"
STDOUT_OUT = RESULTS_DIR / "probe20_3d_teleparallel_0pn_two_knot_freefall_stdout.txt"

HEX_CHARS = frozenset("0123456789abcdef")
G_TWOBODY = 1.0e-6
G_UNIFORM = 1.0e-4
BVP_R_MAX = 35.0


def compute_script_sha256(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def is_strict_int(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def is_valid_sha256_hex(val: Any) -> bool:
    return isinstance(val, str) and len(val) == 64 and all(ch in HEX_CHARS for ch in val)


def is_valid_script_path(val: Any) -> bool:
    return isinstance(val, str) and len(val) > 0 and val == val.strip() and "\x00" not in val


def is_finite_real(val: Any) -> bool:
    if isinstance(val, (bool, np.bool_, np.timedelta64, np.datetime64)):
        return False
    if not isinstance(val, (int, float, np.floating, np.integer)):
        return False
    if isinstance(val, np.floating) and np.finfo(type(val)).nmant > 52:
        return False
    try:
        return math.isfinite(float(val))
    except OverflowError:
        return False


def has_exact_keys(obj: Any, keys: Iterable[str]) -> bool:
    return isinstance(obj, dict) and set(obj.keys()) == set(keys)


def all_numeric_leaves_finite(obj: Any, max_depth: int = 16) -> bool:
    stack: List[Tuple[Any, int]] = [(obj, 0)]
    while stack:
        cur, depth = stack.pop()
        if depth > max_depth:
            return False
        if cur is None or isinstance(cur, bool) or isinstance(cur, str):
            continue
        if isinstance(cur, (int, float, np.integer, np.floating)):
            if not is_finite_real(cur):
                return False
            continue
        if isinstance(cur, dict):
            for k, v in cur.items():
                if not isinstance(k, str):
                    return False
                stack.append((v, depth + 1))
            continue
        if isinstance(cur, (list, tuple)):
            for item in cur:
                stack.append((item, depth + 1))
            continue
        return False
    return True


def _simpson_fsum(y: np.ndarray, dx: float) -> float:
    """Deterministic composite Simpson's rule (odd number of points) accumulated via math.fsum."""
    n = len(y)
    weights = np.empty(n, dtype=np.float64)
    weights[0] = 1.0
    weights[-1] = 1.0
    weights[1:-1:2] = 4.0
    weights[2:-2:2] = 2.0
    return float((dx / 3.0) * math.fsum((weights * y).tolist()))


# =============================================================================
# Shared Global C^infinity Even-Chebyshev 3D Q-Ball Spectral Solver
# (plus Independent scipy.integrate.solve_bvp Reference on r_max = 40.0)
# =============================================================================

def _cheb_diff_matrix(n_nodes: int) -> Tuple[np.ndarray, np.ndarray]:
    k = np.arange(n_nodes + 1, dtype=np.float64)
    x = -np.cos(math.pi * k / n_nodes)
    c = np.ones(n_nodes + 1, dtype=np.float64)
    c[0] = 2.0
    c[n_nodes] = 2.0
    c *= ((-1.0) ** k)
    X = np.tile(x[:, None], (1, n_nodes + 1))
    dX = X - X.T
    D = (c[:, None] / c[None, :]) / (dX + np.eye(n_nodes + 1))
    D -= np.diag(np.sum(D, axis=1))
    return x, D


def solve_3d_qball_cheb_family(
    r_grid: np.ndarray,
    r_max: float = BVP_R_MAX,
    n_even: int = 160,
    alpha: float = 2.4,
) -> Dict[float, Tuple[float, float, np.ndarray, np.ndarray]]:
    """
    Pure-NumPy global C^infinity real-analytic sinh-mapped even-Chebyshev spectral
    collocation solver for the 3D Q-ball ODE:
      f'' + (2/r) f' + (w^2 - 1) f + 2 f^3 - f^5 = 0,
      f'(0) = 0 (exact even parity),  f'(r_max) + (sqrt(1 - w^2) + 1/r_max) f(r_max) = 0 (linear Robin BC).
    Uses smooth analytic map r(u) = r_max * sinh(alpha * u) / sinh(alpha), u in [0, 1],
    and 6-step damped-Newton continuation across w in (0.85, 0.78, 0.72, 0.67, 0.64, 0.62).
    Returns dict mapping w in (0.85, 0.78, 0.62) -> (f0, max_direct_scalar_ode_res, f, f'),
    where max_direct_scalar_ode_res evaluates the direct 2nd-order scalar ODE using the
    exact analytic 1st and 2nd derivatives of the single global C^infinity profile f(r)
    across BOTH r_grid and all midpoints (zero spline knots / zero f'' jumps).
    """
    n_full = 2 * n_even
    sh_a = math.sinh(alpha)
    u_full, du_full = _cheb_diff_matrix(n_full)
    du2_full = du_full @ du_full
    idx = np.arange(n_even, n_full + 1)
    u = u_full[idx]
    du1 = np.zeros((n_even + 1, n_even + 1), dtype=np.float64)
    du2 = np.zeros((n_even + 1, n_even + 1), dtype=np.float64)
    du1[:, 0] = du_full[idx, n_even]
    du2[:, 0] = du2_full[idx, n_even]
    for k in range(1, n_even + 1):
        du1[:, k] = du_full[idx, n_even + k] + du_full[idx, n_even - k]
        du2[:, k] = du2_full[idx, n_even + k] + du2_full[idx, n_even - k]

    r = r_max * np.sinh(alpha * u) / sh_a
    ru = (r_max * alpha / sh_a) * np.cosh(alpha * u)
    ruu = (r_max * alpha * alpha / sh_a) * np.sinh(alpha * u)
    D1 = du1 / ru[:, None]
    D2 = (du2 - (ruu / ru)[:, None] * du1) / ((ru * ru)[:, None])

    r_mid = 0.5 * (r_grid[:-1] + r_grid[1:])
    r_all = np.unique(np.concatenate([r_grid, r_mid]))
    u_all = np.arcsinh(sh_a * r_all / r_max) / alpha
    ru_all = (r_max * alpha / sh_a) * np.cosh(alpha * u_all)
    ruu_all = (r_max * alpha * alpha / sh_a) * np.sinh(alpha * u_all)

    u_grid = np.arcsinh(sh_a * r_grid / r_max) / alpha
    ru_grid = (r_max * alpha / sh_a) * np.cosh(alpha * u_grid)

    kap0 = math.sqrt(1.0 - 0.85 * 0.85)
    f_cur = math.sqrt(1.85) * 0.95 / (1.0 + np.exp(np.clip((r - 2.0) * kap0, -60.0, 60.0)))
    out: Dict[float, Tuple[float, float, np.ndarray, np.ndarray]] = {}

    for wv in (0.85, 0.78, 0.72, 0.67, 0.64, 0.62):
        kap = math.sqrt(1.0 - wv * wv)
        L = np.zeros((n_even + 1, n_even + 1), dtype=np.float64)
        L[0, :] = 3.0 * D2[0, :]
        L[0, 0] += (wv * wv - 1.0)
        L[1:n_even, :] = D2[1:n_even, :] + (2.0 / r[1:n_even, None]) * D1[1:n_even, :]
        L[1:n_even, 1:n_even] += (wv * wv - 1.0) * np.eye(n_even - 1)
        L[n_even, :] = D1[n_even, :]
        L[n_even, n_even] += (kap + 1.0 / r_max)

        def _res(fv: np.ndarray) -> np.ndarray:
            F = L @ fv
            F[:n_even] += 2.0 * (fv[:n_even] ** 3) - (fv[:n_even] ** 5)
            return F

        converged = False
        for _ in range(30):
            F = _res(f_cur)
            if float(np.max(np.abs(F))) < 1.0e-13:
                converged = True
                break
            J = L.copy()
            J[:n_even, :n_even] += np.diag(6.0 * (f_cur[:n_even] ** 2) - 5.0 * (f_cur[:n_even] ** 4))
            df = np.linalg.solve(J, -F)
            step = 1.0
            n0 = float(np.linalg.norm(F))
            while step > 1.0e-4:
                f_try = f_cur + step * df
                if f_try[0] > 0.3 and float(np.linalg.norm(_res(f_try))) < n0:
                    f_cur = f_try
                    break
                step *= 0.5
            else:
                f_cur = f_cur + df
        if not converged and float(np.max(np.abs(_res(f_cur)))) >= 1.0e-11:
            raise RuntimeError(f"Chebyshev 3D Q-ball spectral solver failed to converge for w={wv}")

        if wv in (0.85, 0.78, 0.62):
            f_full = np.concatenate([f_cur[::-1], f_cur[1:]])
            v_ext = np.concatenate([f_full, f_full[-2:0:-1]])
            coeffs = np.fft.rfft(v_ext).real / n_full
            coeffs[0] *= 0.5
            coeffs[-1] *= 0.5
            coeffs[1::2] = 0.0  # exact even parity f'(0) = 0
            c1 = np_cheb.chebder(coeffs, m=1)
            c2 = np_cheb.chebder(coeffs, m=2)

            fv_a = np_cheb.chebval(u_all, coeffs)
            fu_a = np_cheb.chebval(u_all, c1)
            fuu_a = np_cheb.chebval(u_all, c2)
            fp_a = fu_a / ru_all
            fpp_a = (fuu_a - (ruu_all / ru_all) * fu_a) / (ru_all * ru_all)

            res_a = np.empty_like(r_all)
            if r_all[0] == 0.0:
                res_a[0] = 3.0 * fpp_a[0] + (wv * wv - 1.0) * fv_a[0] + 2.0 * (fv_a[0] ** 3) - (fv_a[0] ** 5)
                res_a[1:] = fpp_a[1:] + (2.0 / r_all[1:]) * fp_a[1:] + (wv * wv - 1.0) * fv_a[1:] + 2.0 * (fv_a[1:] ** 3) - (fv_a[1:] ** 5)
            else:
                res_a[:] = fpp_a + (2.0 / r_all) * fp_a + (wv * wv - 1.0) * fv_a + 2.0 * (fv_a ** 3) - (fv_a ** 5)
            max_direct_res = float(np.max(np.abs(res_a)))

            f_g = np_cheb.chebval(u_grid, coeffs)
            fp_g = np_cheb.chebval(u_grid, c1) / ru_grid
            out[wv] = (float(f_g[0]), max_direct_res, f_g, fp_g)
    return out


def solve_3d_qball_bvp(
    w: float,
    r_grid: np.ndarray,
    r_max: float = 40.0,
    n_init: int = 401,
    tol: float = 2.0e-10,
) -> Tuple[float, float, np.ndarray, np.ndarray]:
    """
    Independent first-order singular collocation reference solver (scipy.integrate.solve_bvp)
    used exclusively by validator reference checks on a distinct outer radius r_max = 40.0.
    """
    kap = math.sqrt(1.0 - w * w)
    r_mesh = np.linspace(0.0, r_max, n_init)
    f_amp = math.sqrt(1.0 + w) * 0.95
    r_est = 2.0 if w > 0.70 else 6.0
    ex = np.exp(np.clip((r_mesh - r_est) * kap, -60.0, 60.0))
    fg = f_amp / (1.0 + ex)
    fpg = -fg * kap * ex / (1.0 + ex)
    fpg[0] = 0.0

    s_sing = np.array([[0.0, 0.0], [0.0, -2.0]], dtype=np.float64)

    def ode_fun(r: np.ndarray, y: np.ndarray) -> np.ndarray:
        f_, fp_ = y[0], y[1]
        return np.vstack([fp_, -(w * w - 1.0) * f_ - 2.0 * (f_ ** 3) + (f_ ** 5)])

    def bc_fun(ya: np.ndarray, yb: np.ndarray) -> np.ndarray:
        return np.array([ya[1], yb[1] + (kap + 1.0 / r_max) * yb[0]], dtype=np.float64)

    bvp = spi.solve_bvp(ode_fun, bc_fun, r_mesh, np.vstack([fg, fpg]), S=s_sing, tol=tol, max_nodes=25000)
    if not bvp.success:
        raise RuntimeError(f"3D Q-ball solve_bvp failed to converge for w={w}: {bvp.message}")

    y_eval = bvp.sol(r_grid)
    yd_eval = bvp.sol.derivative()(r_grid)
    f = y_eval[0].copy()
    fp = y_eval[1].copy()
    fpp = yd_eval[1].copy()

    res = np.empty_like(r_grid)
    if r_grid[0] == 0.0:
        res[0] = 3.0 * fpp[0] + (w * w - 1.0) * f[0] + 2.0 * (f[0] ** 3) - (f[0] ** 5)
        res[1:] = fpp[1:] + (2.0 / r_grid[1:]) * fp[1:] + (w * w - 1.0) * f[1:] + 2.0 * (f[1:] ** 3) - (f[1:] ** 5)
    else:
        res[:] = fpp + (2.0 / r_grid) * fp + (w * w - 1.0) * f + 2.0 * (f ** 3) - (f ** 5)
    max_res = float(np.max(np.abs(res)))
    return float(f[0]), max_res, f, fp


# =============================================================================
# P20A: Field Force Identity, Laue/Virial Theorem, & TEGR Exterior Potentials
# =============================================================================

def run_p20a_virial_and_tegr_sourcing(
    r_tab: np.ndarray,
    qball_cache: Dict[float, Tuple[float, float, np.ndarray, np.ndarray]],
) -> Dict[str, Any]:
    # 1. Symbolic covariant matter Lagrangian expansion & exact on-shell force density
    t, x, y, z, eps = sp.symbols("t x y z eps", real=True)
    Phi = sp.Function("Phi")(x, y, z)
    Psi = sp.Function("Psi")(x, y, z)
    u = sp.Function("u")(t, x, y, z)
    U = sp.Function("U")(u)

    g00 = -(1 + 2 * eps * Phi)
    gsp = 1 - 2 * eps * Psi
    sqrt_mg = sp.sqrt(-g00 * gsp ** 3)
    ut, ux, uy, uz = sp.diff(u, t), sp.diff(u, x), sp.diff(u, y), sp.diff(u, z)
    L_cov = sqrt_mg * (sp.Rational(1, 2) * ut ** 2 / (-g00) - sp.Rational(1, 2) * (ux ** 2 + uy ** 2 + uz ** 2) / gsp - U)
    L1 = sp.expand(sp.diff(sp.series(L_cov, eps, 0, 2).removeO(), eps).subs(eps, 0))
    T00_flat = sp.Rational(1, 2) * (ut ** 2 + ux ** 2 + uy ** 2 + uz ** 2) + U
    Tii_flat = sp.Rational(3, 2) * ut ** 2 - sp.Rational(1, 2) * (ux ** 2 + uy ** 2 + uz ** 2) - 3 * U
    L1_exact = bool(sp.expand(L1 + Phi * T00_flat + Psi * Tii_flat) == 0)
    dL_dx_exp = sp.expand(sp.diff(L1, Phi) * sp.diff(Phi, x) + sp.diff(L1, Psi) * sp.diff(Psi, x))
    force_density_exact = bool(sp.expand(dL_dx_exp + T00_flat * sp.diff(Phi, x) + Tii_flat * sp.diff(Psi, x)) == 0)

    # 2. Exact static sourced Poisson systems for TEGR (c3 = -1) vs. Type-2 positive elasticity (c3 = +1)
    lapPhi, lapPsi, T00_s, Tii_s, piG4 = sp.symbols("lapPhi lapPsi T00 Tii piG4", real=True)
    sol_tegr = sp.solve([4 * lapPsi - 4 * piG4 * T00_s, 4 * lapPhi - 4 * lapPsi - 4 * piG4 * Tii_s], [lapPhi, lapPsi])
    tegr_poisson_exact = bool(
        sp.simplify(sol_tegr[lapPsi] - piG4 * T00_s) == 0
        and sp.simplify(sol_tegr[lapPhi] - piG4 * (T00_s + Tii_s)) == 0
    )
    sol_pos = sp.solve([4 * lapPhi - 4 * lapPsi - 4 * piG4 * T00_s, -4 * lapPhi + 12 * lapPsi - 4 * piG4 * Tii_s], [lapPhi, lapPsi])
    pos_c3_poisson_exact = bool(
        sp.simplify(sol_pos[lapPsi] - piG4 * sp.Rational(1, 2) * (T00_s + Tii_s)) == 0
        and sp.simplify(sol_pos[lapPhi] - piG4 * (sp.Rational(3, 2) * T00_s + sp.Rational(1, 2) * Tii_s)) == 0
    )

    # 3. Analytic trapped-light cavity Laue/virial proofs + unbalanced source controls
    R_s, C_s, sig_s, B_s, eta_b, E_r = sp.symbols("R C sig B eta_b E_r", positive=True)
    # (a) Surface-tension shell: E_rad = C/R, E_surf = 4 pi sig R^2
    E_surf_tot = C_s / R_s + 4 * sp.pi * sig_s * R_s ** 2
    R_eq_surf = sp.solve(sp.diff(E_surf_tot, R_s), R_s)[0]
    E_rad_eq_s = sp.simplify((C_s / R_s).subs(R_s, R_eq_surf))
    E_wall_eq_s = sp.simplify((4 * sp.pi * sig_s * R_s ** 2).subs(R_s, R_eq_surf))
    E_tot_eq_s = sp.simplify(E_rad_eq_s + E_wall_eq_s)
    Tii_surf_eq = sp.simplify(E_rad_eq_s - 2 * E_wall_eq_s)
    # (b) Volume-bag cavity: E_rad = C/R, E_bag = (4/3) pi B R^3
    E_bag_tot = C_s / R_s + sp.Rational(4, 3) * sp.pi * B_s * R_s ** 3
    R_eq_bag = sp.solve(sp.diff(E_bag_tot, R_s), R_s)[0]
    E_rad_eq_b = sp.simplify((C_s / R_s).subs(R_s, R_eq_bag))
    E_vol_eq_b = sp.simplify((sp.Rational(4, 3) * sp.pi * B_s * R_s ** 3).subs(R_s, R_eq_bag))
    E_tot_eq_b = sp.simplify(E_rad_eq_b + E_vol_eq_b)
    Tii_bag_eq = sp.simplify(E_rad_eq_b - 3 * E_vol_eq_b)
    # (c) Unbalanced controls: tensionless 2/3-rad shell (eta_b=0 -> 5/3) AND pure radiation (no wall -> M_Phi/M_Psi=2, gamma_eff=1/2)
    unbal_shell_ratio = sp.simplify(1 + (E_rad_eq_s - eta_b * 2 * E_wall_eq_s) / E_tot_eq_s)
    pure_rad_M_Phi = sp.simplify(sol_tegr[lapPhi].subs({T00_s: E_r, Tii_s: E_r}) / piG4)
    pure_rad_M_Psi = sp.simplify(sol_tegr[lapPsi].subs({T00_s: E_r, Tii_s: E_r}) / piG4)
    analytic_cavities_ok = bool(
        Tii_surf_eq == 0
        and sp.simplify(E_rad_eq_s / E_tot_eq_s - sp.Rational(2, 3)) == 0
        and Tii_bag_eq == 0
        and sp.simplify(E_rad_eq_b / E_tot_eq_b - sp.Rational(3, 4)) == 0
        and sp.simplify(unbal_shell_ratio.subs(eta_b, 1) - 1) == 0
        and sp.simplify(unbal_shell_ratio.subs(eta_b, 0) - sp.Rational(5, 3)) == 0
        and sp.simplify(pure_rad_M_Phi / pure_rad_M_Psi - 2) == 0
        and sp.simplify(pure_rad_M_Psi / pure_rad_M_Phi - sp.Rational(1, 2)) == 0
    )

    # 4. Smooth C^2 3D Q-ball knots: thick-wall (w = 0.85) vs. thin-wall (w = 0.62) on [0, 35]
    dr_tab = float(r_tab[1] - r_tab[0])
    w_vol = 4.0 * math.pi * (r_tab ** 2)
    knot_rows: List[Dict[str, Any]] = []
    for cname, wv in (("thick_wall_w0p85", 0.85), ("thin_wall_w0p62", 0.62)):
        f0, max_res, f, fp = qball_cache[wv]
        U_f = 0.5 * (f ** 2) - 0.5 * (f ** 4) + (1.0 / 6.0) * (f ** 6)
        u_kin = 0.5 * (wv * wv) * (f ** 2)
        u_grad = 0.5 * (fp ** 2)
        T00 = u_kin + u_grad + U_f
        Tii = 3.0 * u_kin - u_grad - 3.0 * U_f

        E_tot = _simpson_fsum(w_vol * T00, dr_tab)
        I_kin = _simpson_fsum(w_vol * u_kin, dr_tab)
        I_grad = _simpson_fsum(w_vol * u_grad, dr_tab)
        I_pot = _simpson_fsum(w_vol * U_f, dr_tab)
        I_Tii = _simpson_fsum(w_vol * Tii, dr_tab)
        r_rms = math.sqrt(_simpson_fsum(w_vol * T00 * (r_tab ** 2), dr_tab) / E_tot)
        core_split = -_simpson_fsum(4.0 * math.pi * r_tab * Tii, dr_tab)
        robin_bc_defect = abs(float(fp[-1]) + (math.sqrt(1.0 - wv * wv) + 1.0 / BVP_R_MAX) * float(f[-1]))
        M_Phi = E_tot + I_Tii
        M_Psi = E_tot
        knot_rows.append({
            "case": cname,
            "omega": float(wv),
            "bvp_r_max": float(BVP_R_MAX),
            "f0": float(f0),
            "max_ode_residual": float(max_res),
            "robin_bc_abs_defect": float(robin_bc_defect),
            "E_tot": float(E_tot),
            "r_rms": float(r_rms),
            "frac_kin": float(I_kin / E_tot),
            "frac_grad": float(I_grad / E_tot),
            "frac_pot": float(I_pot / E_tot),
            "virial_int_Tii_over_E": float(I_Tii / E_tot),
            "core_Phi_minus_Psi_over_G": float(core_split),
            "exterior_M_Phi_over_M_Psi": float(M_Phi / M_Psi),
        })

    mass_ratio_thin_thick = knot_rows[1]["E_tot"] / knot_rows[0]["E_tot"]
    passed = bool(
        L1_exact
        and force_density_exact
        and tegr_poisson_exact
        and pos_c3_poisson_exact
        and analytic_cavities_ok
        and all(1.0e-15 < r["max_ode_residual"] < 1.0e-9 for r in knot_rows)
        and all(0.0 <= r["robin_bc_abs_defect"] <= 1.0e-13 for r in knot_rows)
        and all(abs((r["frac_kin"] + r["frac_grad"] + r["frac_pot"]) - 1.0) < 1.0e-13 for r in knot_rows)
        and all(abs((3.0 * r["frac_kin"] - r["frac_grad"] - 3.0 * r["frac_pot"]) - r["virial_int_Tii_over_E"]) < 1.0e-13 for r in knot_rows)
        and all(abs(3.0 * r["frac_kin"] - r["frac_grad"] - 3.0 * r["frac_pot"]) < 1.0e-12 for r in knot_rows)
        and all(abs(r["virial_int_Tii_over_E"]) < 1.0e-12 for r in knot_rows)
        and all(r["core_Phi_minus_Psi_over_G"] < -5.0 for r in knot_rows)
        and all(abs(r["exterior_M_Phi_over_M_Psi"] - 1.0) < 1.0e-12 for r in knot_rows)
    )
    return {
        "module": "P20A",
        "executed_ok": True,
        "passed": passed,
        "symbolic_identities": {
            "covariant_L1_equals_minus_Phi_T00_minus_Psi_Tii": L1_exact,
            "on_shell_field_force_density_exact": force_density_exact,
            "tegr_static_poisson_sources_exact": tegr_poisson_exact,
            "pos_c3_static_poisson_sources_exact": pos_c3_poisson_exact,
            "analytic_trapped_light_cavities_and_pure_rad_exact": analytic_cavities_ok,
        },
        "smooth_3d_qball_knots": {
            "thin_over_thick_mass_ratio": float(mass_ratio_thin_thick),
            "knots": knot_rows,
        },
        "diagnostics": {"all_finite": True},
    }


# =============================================================================
# P20B: Live Wave-Field Free Fall & Deflection (Zero Imposed Geodesic Axiom!)
# =============================================================================

def _evolve_3d_axisym_qball_uniform(
    f_tab: np.ndarray,
    r_tab: np.ndarray,
    w_q: float,
    g_phi: float,
    g_psi: float,
    radial_scale: float = 1.0,
    dt: float = 0.05,
    n_steps: int = 160,
    check_reversibility: bool = False,
) -> Dict[str, float]:
    dr = 0.25
    dz = 0.25
    Nr = 44
    Nz = 96
    r = (np.arange(Nr) + 0.5) * dr
    z = (np.arange(Nz) - 0.5 * (Nz - 1)) * dz
    RR, ZZ = np.meshgrid(r, z, indexing="ij")
    V = np.broadcast_to((2.0 * math.pi * r[:, None]) * (dr * dz), (Nr, Nz)).copy()
    r_face = (np.arange(Nr - 1) + 1.0) * dr

    f_init = np.interp(radial_scale * np.sqrt(RR ** 2 + ZZ ** 2), r_tab, f_tab, right=0.0)
    Phi = g_phi * ZZ
    Psi = g_psi * ZZ
    alpha = ((1.0 - 2.0 * Psi) ** 1.5) / np.sqrt(1.0 + 2.0 * Phi)
    beta = np.sqrt((1.0 + 2.0 * Phi) * (1.0 - 2.0 * Psi))
    gamU = np.sqrt(1.0 + 2.0 * Phi) * ((1.0 - 2.0 * Psi) ** 1.5)
    beta_r = 0.5 * (beta[:-1, :] + beta[1:, :])
    beta_z = 0.5 * (beta[:, :-1] + beta[:, 1:])

    def force(u_: np.ndarray, v_: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        lap_u = np.zeros_like(u_)
        lap_v = np.zeros_like(v_)
        fr_u = (r_face[:, None] * beta_r) * (u_[1:, :] - u_[:-1, :]) / dr
        fr_v = (r_face[:, None] * beta_r) * (v_[1:, :] - v_[:-1, :]) / dr
        lap_u[:-1, :] += fr_u / (r[:-1, None] * dr)
        lap_u[1:, :] -= fr_u / (r[1:, None] * dr)
        lap_v[:-1, :] += fr_v / (r[:-1, None] * dr)
        lap_v[1:, :] -= fr_v / (r[1:, None] * dr)
        fz_u = beta_z * (u_[:, 1:] - u_[:, :-1]) / dz
        fz_v = beta_z * (v_[:, 1:] - v_[:, :-1]) / dz
        lap_u[:, :-1] += fz_u / dz
        lap_u[:, 1:] -= fz_u / dz
        lap_v[:, :-1] += fz_v / dz
        lap_v[:, 1:] -= fz_v / dz
        s_ = u_ * u_ + v_ * v_
        dU = 1.0 - 2.0 * s_ + s_ * s_
        return lap_u - gamU * dU * u_, lap_v - gamU * dU * v_

    def diag_obs(u_: np.ndarray, v_: np.ndarray, pu_: np.ndarray, pv_: np.ndarray) -> Tuple[float, float, float]:
        s_ = u_ * u_ + v_ * v_
        U_val = 0.5 * s_ - 0.5 * s_ * s_ + (1.0 / 6.0) * (s_ ** 3)
        kin = 0.5 * (pu_ * pu_ + pv_ * pv_) / alpha
        pot = gamU * U_val
        gr = np.zeros_like(u_)
        er = 0.5 * beta_r * (((u_[1:, :] - u_[:-1, :]) / dr) ** 2 + ((v_[1:, :] - v_[:-1, :]) / dr) ** 2)
        gr[:-1, :] += 0.5 * (r_face[:, None] / r[:-1, None]) * er
        gr[1:, :] += 0.5 * (r_face[:, None] / r[1:, None]) * er
        ez = 0.5 * beta_z * (((u_[:, 1:] - u_[:, :-1]) / dz) ** 2 + ((v_[:, 1:] - v_[:, :-1]) / dz) ** 2)
        gr[:, :-1] += 0.5 * ez
        gr[:, 1:] += 0.5 * ez
        ed = kin + gr + pot
        H_tot = float(np.sum(V * ed))
        Z_cm = float(np.sum(V * ed * ZZ) / H_tot)
        uz_c = np.zeros_like(u_)
        vz_c = np.zeros_like(v_)
        uz_c[:, 1:-1] = (u_[:, 2:] - u_[:, :-2]) / (2.0 * dz)
        vz_c[:, 1:-1] = (v_[:, 2:] - v_[:, :-2]) / (2.0 * dz)
        Pz = float(-np.sum(V * (pu_ * uz_c + pv_ * vz_c)))
        return H_tot, Z_cm, Pz

    s0 = f_init * f_init
    U0 = 0.5 * s0 - 0.5 * s0 * s0 + (1.0 / 6.0) * (s0 ** 3)
    k0 = 0.5 * (w_q * w_q) * s0
    gr0 = np.zeros_like(f_init)
    er0 = 0.5 * ((f_init[1:, :] - f_init[:-1, :]) / dr) ** 2
    gr0[:-1, :] += 0.5 * (r_face[:, None] / r[:-1, None]) * er0
    gr0[1:, :] += 0.5 * (r_face[:, None] / r[1:, None]) * er0
    ez0 = 0.5 * ((f_init[:, 1:] - f_init[:, :-1]) / dz) ** 2
    gr0[:, :-1] += 0.5 * ez0
    gr0[:, 1:] += 0.5 * ez0
    E_flat0 = float(np.sum(V * (k0 + gr0 + U0)))
    Tii_flat0 = float(np.sum(V * (3.0 * k0 - gr0 - 3.0 * U0)))

    u = f_init.copy()
    v = np.zeros_like(u)
    pu = np.zeros_like(u)
    pv = -alpha * w_q * f_init
    u0_save, v0_save, pu0_save, pv0_save = u.copy(), v.copy(), pu.copy(), pv.copy()

    H0, Z0, P0 = diag_obs(u, v, pu, pv)
    fu, fv = force(u, v)
    ts = [0.0]
    zs = [Z0]
    ps = [P0]
    max_dH_rel = 0.0
    sample_stride = 10 if n_steps >= 40 else 1
    for st in range(1, n_steps + 1):
        pu += 0.5 * dt * fu
        pv += 0.5 * dt * fv
        u += dt * pu / alpha
        v += dt * pv / alpha
        fu, fv = force(u, v)
        pu += 0.5 * dt * fu
        pv += 0.5 * dt * fv
        if st % sample_stride == 0:
            Ht, Zt, Pt = diag_obs(u, v, pu, pv)
            ts.append(st * dt)
            zs.append(Zt)
            ps.append(Pt)
            max_dH_rel = max(max_dH_rel, abs(Ht - H0) / H0)

    ts_a = np.array(ts, dtype=np.float64)
    a_centroid = 2.0 * float(np.polyfit(ts_a, np.array(zs, dtype=np.float64), 2)[0])
    dP_dt = float(np.polyfit(ts_a, np.array(ps, dtype=np.float64), 1)[0])

    rev_err = 0.0
    if check_reversibility:
        ur, vr, pur, pvr = u0_save.copy(), v0_save.copy(), pu0_save.copy(), pv0_save.copy()
        n_rev = 80
        fur, fvr = force(ur, vr)
        for _ in range(n_rev):
            pur += 0.5 * dt * fur
            pvr += 0.5 * dt * fvr
            ur += dt * pur / alpha
            vr += dt * pvr / alpha
            fur, fvr = force(ur, vr)
            pur += 0.5 * dt * fur
            pvr += 0.5 * dt * fvr
        pur = -pur
        pvr = -pvr
        fur, fvr = force(ur, vr)
        for _ in range(n_rev):
            pur += 0.5 * dt * fur
            pvr += 0.5 * dt * fvr
            ur += dt * pur / alpha
            vr += dt * pvr / alpha
            fur, fvr = force(ur, vr)
            pur += 0.5 * dt * fur
            pvr += 0.5 * dt * fvr
        pur = -pur
        pvr = -pvr
        num_e = math.sqrt(float(np.sum(V * ((ur - u0_save) ** 2 + (vr - v0_save) ** 2 + (pur - pu0_save) ** 2 + (pvr - pv0_save) ** 2))))
        den_e = math.sqrt(float(np.sum(V * (u0_save ** 2 + v0_save ** 2 + pu0_save ** 2 + pv0_save ** 2))))
        rev_err = num_e / den_e

    return {
        "H0": float(H0),
        "E_flat0": float(E_flat0),
        "Tii_flat0_over_E": float(Tii_flat0 / E_flat0),
        "a_centroid": float(a_centroid),
        "dP_dt_over_M": float(dP_dt / H0),
        "max_rel_dH": float(max_dH_rel),
        "reversibility_rel_err": float(rev_err),
    }


@functools.lru_cache(maxsize=1)
def _build_massless_packet_initial() -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, float]:
    dx = 0.25
    dz = 0.125
    Nx = 128
    Nz = 256
    xl = (np.arange(Nx) - 0.5 * (Nx - 1)) * dx
    zl = (np.arange(Nz) - 0.5 * (Nz - 1)) * dz
    XL, ZL = np.meshgrid(xl, zl, indexing="ij")
    kx = 2.0 * math.pi * np.fft.fftfreq(Nx, d=dx)
    kz = 2.0 * math.pi * np.fft.fftfreq(Nz, d=dz)
    KX, KZ = np.meshgrid(kx, kz, indexing="ij")
    OM = np.sqrt(KX ** 2 + KZ ** 2)
    kx_r = 2.0 * math.pi * np.fft.rfftfreq(Nx, d=dx)

    kx0 = 2.0 * math.pi * 16.0 / (Nx * dx)
    sig = 2.2
    psi0 = np.exp(-0.5 * ((XL + 4.0) ** 2 + ZL ** 2) / (sig ** 2)) * np.exp(1j * kx0 * XL)
    psi0_hat = np.fft.fft2(psi0)
    psi0_hat[KX <= 0.0] = 0.0
    e_k = (OM ** 2) * (np.abs(psi0_hat) ** 2)
    sin2_theta_avg = float(np.sum(e_k * (KZ ** 2) / np.maximum(OM ** 2, 1.0e-30)) / np.sum(e_k))

    psi0_clean = np.fft.ifft2(psi0_hat)
    dpsi_t0 = np.fft.ifft2(-1j * OM * psi0_hat)
    return ZL, kx_r, psi0_clean.real.copy(), psi0_clean.imag.copy(), dpsi_t0.real.copy(), dpsi_t0.imag.copy(), sin2_theta_avg


def _evolve_massless_wavepacket(g_phi: float, g_psi: float, dt: float = 0.01, n_steps: int = 400) -> Dict[str, float]:
    dz = 0.125
    Nx = 128
    ZL, kx_r, u0, v0, dut0, dvt0, sin2_theta_avg = _build_massless_packet_initial()
    kx2_r = (kx_r ** 2)[:, None]

    Phi = g_phi * ZL
    Psi = g_psi * ZL
    alpha = ((1.0 - 2.0 * Psi) ** 1.5) / np.sqrt(1.0 + 2.0 * Phi)
    beta = np.sqrt((1.0 + 2.0 * Phi) * (1.0 - 2.0 * Psi))
    beta_z = 0.5 * (beta[:, :-1] + beta[:, 1:])

    u = u0.copy()
    v = v0.copy()
    pu = alpha * dut0
    pv = alpha * dvt0

    def force(u_: np.ndarray, v_: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        lap_u = -beta * np.fft.irfft(kx2_r * np.fft.rfft(u_, axis=0), n=Nx, axis=0)
        lap_v = -beta * np.fft.irfft(kx2_r * np.fft.rfft(v_, axis=0), n=Nx, axis=0)
        fz_u = beta_z * (u_[:, 1:] - u_[:, :-1]) / dz
        fz_v = beta_z * (v_[:, 1:] - v_[:, :-1]) / dz
        lap_u[:, :-1] += fz_u / dz
        lap_u[:, 1:] -= fz_u / dz
        lap_v[:, :-1] += fz_v / dz
        lap_v[:, 1:] -= fz_v / dz
        return lap_u, lap_v

    def obs(u_: np.ndarray, v_: np.ndarray, pu_: np.ndarray, pv_: np.ndarray) -> Tuple[float, float, float]:
        kin = 0.5 * (pu_ * pu_ + pv_ * pv_) / alpha
        ux = np.fft.irfft(1j * kx_r[:, None] * np.fft.rfft(u_, axis=0), n=Nx, axis=0)
        vx = np.fft.irfft(1j * kx_r[:, None] * np.fft.rfft(v_, axis=0), n=Nx, axis=0)
        gx = 0.5 * beta * (ux * ux + vx * vx)
        gz = np.zeros_like(u_)
        ez = 0.5 * beta_z * (((u_[:, 1:] - u_[:, :-1]) / dz) ** 2 + ((v_[:, 1:] - v_[:, :-1]) / dz) ** 2)
        gz[:, :-1] += 0.5 * ez
        gz[:, 1:] += 0.5 * ez
        ed = kin + gx + gz
        Et = float(np.sum(ed))
        Zcm = float(np.sum(ed * ZL) / Et)
        uz_c = np.zeros_like(u_)
        vz_c = np.zeros_like(v_)
        uz_c[:, 1:-1] = (u_[:, 2:] - u_[:, :-2]) / (2.0 * dz)
        vz_c[:, 1:-1] = (v_[:, 2:] - v_[:, :-2]) / (2.0 * dz)
        Pz = float(-np.sum(pu_ * uz_c + pv_ * vz_c))
        return Et, Zcm, Pz

    fu, fv = force(u, v)
    H0, Z0, P0 = obs(u, v, pu, pv)
    ts = [0.0]
    zs = [Z0]
    ps = [P0]
    max_dH = 0.0
    for st in range(1, n_steps + 1):
        pu += 0.5 * dt * fu
        pv += 0.5 * dt * fv
        u += dt * pu / alpha
        v += dt * pv / alpha
        fu, fv = force(u, v)
        pu += 0.5 * dt * fu
        pv += 0.5 * dt * fv
        if st % 20 == 0:
            Ht, Zt, Pt = obs(u, v, pu, pv)
            ts.append(st * dt)
            zs.append(Zt)
            ps.append(Pt)
            max_dH = max(max_dH, abs(Ht - H0) / H0)

    ts_a = np.array(ts, dtype=np.float64)
    a_z = 2.0 * float(np.polyfit(ts_a, np.array(zs, dtype=np.float64), 2)[0])
    dP_dt = float(np.polyfit(ts_a, np.array(ps, dtype=np.float64), 1)[0])
    shapiro_factor = 1.0 - 2.0 * sin2_theta_avg
    return {
        "a_centroid": float(a_z),
        "dP_dt_over_E": float(dP_dt / H0),
        "sin2_theta_avg": float(sin2_theta_avg),
        "shapiro_factor": float(shapiro_factor),
        "max_rel_dH": float(max_dH),
    }


def run_p20b_live_wave_freefall(
    r_tab: np.ndarray,
    qball_cache: Dict[float, Tuple[float, float, np.ndarray, np.ndarray]],
) -> Dict[str, Any]:
    _, _, f_q85, _ = qball_cache[0.85]

    qball_cases = [
        ("tegr_phi_plus_psi", G_UNIFORM, G_UNIFORM, -1.0, True),
        ("clock_only_phi", G_UNIFORM, 0.0, -1.0, False),
        ("ruler_only_psi", 0.0, G_UNIFORM, 0.0, False),
    ]
    qball_rows: List[Dict[str, Any]] = []
    rev_err_tegr = 0.0
    for cname, gp, gs, exp_ag, do_rev in qball_cases:
        res = _evolve_3d_axisym_qball_uniform(f_q85, r_tab, 0.85, gp, gs, radial_scale=1.0, dt=0.05, n_steps=160, check_reversibility=do_rev)
        if do_rev:
            rev_err_tegr = res["reversibility_rel_err"]
        qball_rows.append({
            "case": cname,
            "g_phi_over_g0": float(gp / G_UNIFORM),
            "g_psi_over_g0": float(gs / G_UNIFORM),
            "expected_a_over_g0": float(exp_ag),
            "a_centroid_over_g0": float(res["a_centroid"] / G_UNIFORM),
            "dP_dt_over_M_g0": float(res["dP_dt_over_M"] / G_UNIFORM),
            "max_rel_dH": float(res["max_rel_dH"]),
        })

    nonvir_rows: List[Dict[str, Any]] = []
    for cname, scl in (("equilibrium_scale_1p00", 1.0), ("compressed_scale_1p25", 1.25)):
        res = _evolve_3d_axisym_qball_uniform(f_q85, r_tab, 0.85, 0.0, G_UNIFORM, radial_scale=scl, dt=0.02, n_steps=10, check_reversibility=False)
        pred_f = -res["Tii_flat0_over_E"]
        meas_f = res["dP_dt_over_M"] / G_UNIFORM
        nonvir_rows.append({
            "case": cname,
            "radial_scale": float(scl),
            "predicted_minus_Tii_over_E": float(pred_f),
            "measured_dP_dt_over_M_g0": float(meas_f),
            "abs_diff": float(abs(meas_f - pred_f)),
        })

    light_cases = [
        ("tegr_gamma_1", G_UNIFORM, G_UNIFORM, -2.0),
        ("pos_c3_gamma_1_3", G_UNIFORM, G_UNIFORM / 3.0, -4.0 / 3.0),
        ("clock_only_gamma_0", G_UNIFORM, 0.0, -1.0),
        ("ruler_only_psi", 0.0, G_UNIFORM, -1.0),
    ]
    light_rows: List[Dict[str, Any]] = []
    for cname, gp, gs, exp_mom in light_cases:
        res = _evolve_massless_wavepacket(gp, gs, dt=0.01, n_steps=400)
        a_over_g = res["a_centroid"] / G_UNIFORM
        mom_over_g = res["dP_dt_over_E"] / G_UNIFORM
        pred_shapiro_a = exp_mom * res["shapiro_factor"]
        light_rows.append({
            "case": cname,
            "g_phi_over_g0": float(gp / G_UNIFORM),
            "g_psi_over_g0": float(gs / G_UNIFORM),
            "expected_momentum_rate_over_g0": float(exp_mom),
            "measured_dP_dt_over_E_g0": float(mom_over_g),
            "sin2_theta_avg": float(res["sin2_theta_avg"]),
            "predicted_shapiro_a_over_g0": float(pred_shapiro_a),
            "measured_a_centroid_over_g0": float(a_over_g),
            "shapiro_rel_err": float(abs(a_over_g - pred_shapiro_a) / abs(pred_shapiro_a)),
            "max_rel_dH": float(res["max_rel_dH"]),
        })

    passed = bool(
        abs(qball_rows[0]["a_centroid_over_g0"] + 1.0) < 0.01
        and abs(qball_rows[0]["dP_dt_over_M_g0"] + 1.0) < 0.01
        and abs(qball_rows[1]["a_centroid_over_g0"] + 1.0) < 0.01
        and abs(qball_rows[1]["dP_dt_over_M_g0"] + 1.0) < 0.01
        and abs(qball_rows[2]["a_centroid_over_g0"]) < 0.002
        and abs(qball_rows[2]["dP_dt_over_M_g0"]) < 0.002
        and all(1.0e-9 < r["max_rel_dH"] < 1.0e-6 for r in qball_rows)
        and 1.0e-16 < rev_err_tegr < 1.0e-12
        and abs(nonvir_rows[0]["measured_dP_dt_over_M_g0"]) < 0.002
        and nonvir_rows[1]["measured_dP_dt_over_M_g0"] > 0.08
        and nonvir_rows[1]["abs_diff"] < 0.01
        and all(abs(r["measured_dP_dt_over_E_g0"] - r["expected_momentum_rate_over_g0"]) < 0.005 for r in light_rows)
        and all(1.0e-6 < r["shapiro_rel_err"] < 1.0e-3 for r in light_rows)
        and all(1.0e-9 < r["max_rel_dH"] < 1.0e-7 for r in light_rows)
    )
    return {
        "module": "P20B",
        "executed_ok": True,
        "passed": passed,
        "g0": float(G_UNIFORM),
        "live_3d_qball_freefall": {
            "tegr_symplectic_reversibility_rel_err": float(rev_err_tegr),
            "cases": qball_rows,
        },
        "non_virial_ruler_only_control": {
            "cases": nonvir_rows,
        },
        "live_massless_wavepacket_deflection": {
            "cases": light_rows,
        },
        "diagnostics": {"all_finite": True},
    }


# =============================================================================
# P20C: Live Two-Body Mutual 0PN Free Fall on One Shared Flat Teleparallel Brane
# =============================================================================

def _dst1_axis1(arr: np.ndarray) -> np.ndarray:
    """Pure-NumPy exact Discrete Sine Transform (DST-I) along axis=1."""
    k_rows, m_cols = arr.shape
    n2 = 2 * (m_cols + 1)
    buf = np.zeros((k_rows, n2), dtype=np.float64)
    buf[:, 1:m_cols + 1] = arr
    buf[:, m_cols + 2:] = -arr[:, ::-1]
    return -0.5 * np.fft.rfft(buf, axis=1)[:, 1:m_cols + 1].imag


def run_p20c_live_two_body_0pn(
    r_tab: np.ndarray,
    qball_cache: Dict[float, Tuple[float, float, np.ndarray, np.ndarray]],
) -> Dict[str, Any]:
    _, _, f_q1, _ = qball_cache[0.85]
    _, _, f_q2, _ = qball_cache[0.78]

    dr = 0.30
    dz = 0.30
    Nr = 44
    Nz = 180  # Z in [-26.85, +26.85]
    r = (np.arange(Nr) + 0.5) * dr
    z = (np.arange(Nz) - 0.5 * (Nz - 1)) * dz
    RR, ZZ = np.meshgrid(r, z, indexing="ij")
    V = np.broadcast_to((2.0 * math.pi * r[:, None]) * (dr * dz), (Nr, Nz)).copy()
    r_face = (np.arange(Nr - 1) + 1.0) * dr

    # Pure-NumPy DST-I + Thomas tridiagonal axisymmetric Poisson solver (zero SuperLU/BLAS version drift!)
    Nr_in = Nr - 1
    M_z = Nz - 2
    m_idx = np.arange(1, M_z + 1, dtype=np.float64)
    lam_z = -(4.0 / (dz * dz)) * (np.sin(0.5 * math.pi * m_idx / (M_z + 1)) ** 2)
    c_plus = (r[:Nr_in] + 0.5 * dr) / (r[:Nr_in] * dr * dr)
    c_minus = np.zeros(Nr_in, dtype=np.float64)
    c_minus[1:] = (r[1:Nr_in] - 0.5 * dr) / (r[1:Nr_in] * dr * dr)
    diag_r = -(c_plus + c_minus)

    b_inv = np.empty((Nr_in, M_z), dtype=np.float64)
    l_fac = np.zeros((Nr_in, M_z), dtype=np.float64)
    b_cur = diag_r[0] + lam_z
    b_inv[0, :] = 1.0 / b_cur
    for j in range(1, Nr_in):
        lf = c_minus[j] * b_inv[j - 1, :]
        l_fac[j, :] = lf
        b_cur = (diag_r[j] + lam_z) - lf * c_plus[j - 1]
        b_inv[j, :] = 1.0 / b_cur

    # Cell-center axisymmetric ring-Green boundary matrix (omitting boundary-rim self columns)
    bmask = np.zeros((Nr, Nz), dtype=bool)
    bmask[Nr - 1, :] = True
    bmask[:, 0] = True
    bmask[:, Nz - 1] = True
    b_idx = np.flatnonzero(bmask.ravel())
    rb = RR.ravel()[b_idx][:, None]
    zb = ZZ.ravel()[b_idx][:, None]
    rs = RR.ravel()[None, :]
    zs = ZZ.ravel()[None, :]
    denom_b = np.sqrt((rb + rs) ** 2 + (zb - zs) ** 2)
    m_b = np.minimum((4.0 * rb * rs) / (denom_b ** 2 + 1.0e-30), 1.0 - 1.0e-12)
    G_bmat = -(2.0 / math.pi) * spsp.ellipk(m_b) / np.maximum(denom_b, 1.0e-12) * V.ravel()[None, :]
    G_bmat[:, b_idx] = 0.0

    def solve_poisson_3d(src_2d: np.ndarray) -> np.ndarray:
        # Pure-NumPy elementwise contraction (no BLAS dgemv variance across environments)
        src_flat = src_2d.ravel()
        b_vals = G_TWOBODY * np.sum(G_bmat * src_flat[None, :], axis=1)
        phi = np.zeros((Nr, Nz), dtype=np.float64)
        phi.ravel()[b_idx] = b_vals

        rhs_in = 4.0 * math.pi * G_TWOBODY * src_2d[:Nr_in, 1:-1]
        rhs_in[:, 0] -= phi[:Nr_in, 0] / (dz * dz)
        rhs_in[:, -1] -= phi[:Nr_in, Nz - 1] / (dz * dz)
        rhs_in[Nr_in - 1, :] -= c_plus[Nr_in - 1] * phi[Nr - 1, 1:-1]

        fh = _dst1_axis1(rhs_in)
        for j in range(1, Nr_in):
            fh[j, :] -= l_fac[j, :] * fh[j - 1, :]
        xh = np.empty_like(fh)
        xh[Nr_in - 1, :] = fh[Nr_in - 1, :] * b_inv[Nr_in - 1, :]
        for j in range(Nr_in - 2, -1, -1):
            xh[j, :] = (fh[j, :] - c_plus[j] * xh[j + 1, :]) * b_inv[j, :]
        phi[:Nr_in, 1:-1] = (2.0 / (M_z + 1)) * _dst1_axis1(xh)
        return phi

    def _run_pair(R0: float, mode: str, c3_mode: str, dt: float = 0.06, n_steps: int = 120) -> Tuple[float, float, float, float, float, float]:
        z1_0 = -0.5 * R0
        z2_0 = +0.5 * R0
        f1 = np.interp(np.sqrt(RR ** 2 + (ZZ - z1_0) ** 2), r_tab, f_q1, right=0.0) if mode in ("both", "only1") else np.zeros_like(RR)
        f2 = np.interp(np.sqrt(RR ** 2 + (ZZ - z2_0) ** 2), r_tab, f_q2, right=0.0) if mode in ("both", "only2") else np.zeros_like(RR)
        u1 = f1.copy()
        v1 = np.zeros_like(u1)
        u2 = f2.copy()
        v2 = np.zeros_like(u2)
        pu1 = np.zeros_like(u1)
        pv1 = -0.85 * f1
        pu2 = np.zeros_like(u2)
        pv2 = -0.78 * f2

        def field_T00_Tii(u_: np.ndarray, v_: np.ndarray, pu_: np.ndarray, pv_: np.ndarray, alpha_: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
            # Leading O(G^0) flat-background stress-energy sourcing O(G) potentials (O(G^2) feedback is 1PN).
            s_ = u_ * u_ + v_ * v_
            U_val = 0.5 * s_ - 0.5 * s_ * s_ + (1.0 / 6.0) * (s_ ** 3)
            kin = 0.5 * (pu_ * pu_ + pv_ * pv_) / (alpha_ * alpha_)
            gr = np.zeros_like(u_)
            er = 0.5 * (((u_[1:, :] - u_[:-1, :]) / dr) ** 2 + ((v_[1:, :] - v_[:-1, :]) / dr) ** 2)
            gr[:-1, :] += 0.5 * (r_face[:, None] / r[:-1, None]) * er
            gr[1:, :] += 0.5 * (r_face[:, None] / r[1:, None]) * er
            ez = 0.5 * (((u_[:, 1:] - u_[:, :-1]) / dz) ** 2 + ((v_[:, 1:] - v_[:, :-1]) / dz) ** 2)
            gr[:, :-1] += 0.5 * ez
            gr[:, 1:] += 0.5 * ez
            return kin + gr + U_val, 3.0 * kin - gr - 3.0 * U_val

        def solve_pots(T00_s: np.ndarray, Tii_s: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
            if c3_mode == "tegr":
                Psi_ = solve_poisson_3d(T00_s)
                Phi_ = solve_poisson_3d(T00_s + Tii_s)
            else:
                Psi_ = solve_poisson_3d(0.5 * (T00_s + Tii_s))
                Phi_ = solve_poisson_3d(1.5 * T00_s + 0.5 * Tii_s)
            return Phi_, Psi_

        def f_one(u_: np.ndarray, v_: np.ndarray, br_: np.ndarray, bz_: np.ndarray, gU_: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
            fu = np.zeros_like(u_)
            fv = np.zeros_like(v_)
            fr_u = (r_face[:, None] * br_) * (u_[1:, :] - u_[:-1, :]) / dr
            fr_v = (r_face[:, None] * br_) * (v_[1:, :] - v_[:-1, :]) / dr
            fu[:-1, :] += fr_u / (r[:-1, None] * dr)
            fu[1:, :] -= fr_u / (r[1:, None] * dr)
            fv[:-1, :] += fr_v / (r[:-1, None] * dr)
            fv[1:, :] -= fr_v / (r[1:, None] * dr)
            fz_u = bz_ * (u_[:, 1:] - u_[:, :-1]) / dz
            fz_v = bz_ * (v_[:, 1:] - v_[:, :-1]) / dz
            fu[:, :-1] += fz_u / dz
            fu[:, 1:] -= fz_u / dz
            fv[:, :-1] += fz_v / dz
            fv[:, 1:] -= fz_v / dz
            s_ = u_ * u_ + v_ * v_
            dU = 1.0 - 2.0 * s_ + s_ * s_
            return fu - gU_ * dU * u_, fv - gU_ * dU * v_

        def eval_metric(
            u1_: np.ndarray, v1_: np.ndarray, pu1_: np.ndarray, pv1_: np.ndarray,
            u2_: np.ndarray, v2_: np.ndarray, pu2_: np.ndarray, pv2_: np.ndarray,
            alpha_old: np.ndarray,
        ) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, np.ndarray, np.ndarray]:
            T00_1_, Tii_1_ = field_T00_Tii(u1_, v1_, pu1_, pv1_, alpha_old)
            T00_2_, Tii_2_ = field_T00_Tii(u2_, v2_, pu2_, pv2_, alpha_old)
            tot_T00_ = T00_1_ + T00_2_
            step_rim = float(np.sum((V * tot_T00_)[bmask]) / np.sum(V * tot_T00_))
            Phi_, Psi_ = solve_pots(tot_T00_, Tii_1_ + Tii_2_)
            a_ = ((1.0 - 2.0 * Psi_) ** 1.5) / np.sqrt(1.0 + 2.0 * Phi_)
            b_ = np.sqrt((1.0 + 2.0 * Phi_) * (1.0 - 2.0 * Psi_))
            gU_ = np.sqrt(1.0 + 2.0 * Phi_) * ((1.0 - 2.0 * Psi_) ** 1.5)
            br_ = 0.5 * (b_[:-1, :] + b_[1:, :])
            bz_ = 0.5 * (b_[:, :-1] + b_[:, 1:])
            return a_, br_, bz_, gU_, step_rim, T00_1_, T00_2_

        ones = np.ones_like(RR)
        T00_1, Tii_1 = field_T00_Tii(u1, v1, pu1, pv1, ones)
        T00_2, Tii_2 = field_T00_Tii(u2, v2, pu2, pv2, ones)
        Phi, Psi = solve_pots(T00_1 + T00_2, Tii_1 + Tii_2)
        alpha = ((1.0 - 2.0 * Psi) ** 1.5) / np.sqrt(1.0 + 2.0 * Phi)
        pv1 = -alpha * 0.85 * f1
        pv2 = -alpha * 0.78 * f2

        alpha, br, bz, gU, init_rim_frac, T00_1_0, T00_2_0 = eval_metric(u1, v1, pu1, pv1, u2, v2, pu2, pv2, alpha)
        f1u, f1v = f_one(u1, v1, br, bz, gU)
        f2u, f2v = f_one(u2, v2, br, bz, gU)
        M1 = float(np.sum(V * T00_1_0))
        M2 = float(np.sum(V * T00_2_0))
        max_rim_frac = init_rim_frac

        ts = [0.0]
        z1s = [float(np.sum(V * T00_1_0 * ZZ) / M1) if M1 > 0.0 else 0.0]
        z2s = [float(np.sum(V * T00_2_0 * ZZ) / M2) if M2 > 0.0 else 0.0]
        for st in range(1, n_steps + 1):
            pu1 += 0.5 * dt * f1u
            pv1 += 0.5 * dt * f1v
            pu2 += 0.5 * dt * f2u
            pv2 += 0.5 * dt * f2v
            u1 += dt * pu1 / alpha
            v1 += dt * pv1 / alpha
            u2 += dt * pu2 / alpha
            v2 += dt * pv2 / alpha
            # Predictor full-step momenta at t + dt so the Poisson source is synchronized at t + dt!
            f1u_p, f1v_p = f_one(u1, v1, br, bz, gU)
            f2u_p, f2v_p = f_one(u2, v2, br, bz, gU)
            pu1_p = pu1 + 0.5 * dt * f1u_p
            pv1_p = pv1 + 0.5 * dt * f1v_p
            pu2_p = pu2 + 0.5 * dt * f2u_p
            pv2_p = pv2 + 0.5 * dt * f2v_p
            alpha, br, bz, gU, step_rim, _, _ = eval_metric(u1, v1, pu1_p, pv1_p, u2, v2, pu2_p, pv2_p, alpha)
            if step_rim > max_rim_frac:
                max_rim_frac = step_rim
            f1u, f1v = f_one(u1, v1, br, bz, gU)
            f2u, f2v = f_one(u2, v2, br, bz, gU)
            pu1 += 0.5 * dt * f1u
            pv1 += 0.5 * dt * f1v
            pu2 += 0.5 * dt * f2u
            pv2 += 0.5 * dt * f2v
            if st % 10 == 0:
                # Sample centroids AFTER the second half-kick with synchronized full-step momenta!
                ts.append(st * dt)
                if M1 > 0.0:
                    T00_1_s, _ = field_T00_Tii(u1, v1, pu1, pv1, alpha)
                    z1s.append(float(np.sum(V * T00_1_s * ZZ) / np.sum(V * T00_1_s)))
                if M2 > 0.0:
                    T00_2_s, _ = field_T00_Tii(u2, v2, pu2, pv2, alpha)
                    z2s.append(float(np.sum(V * T00_2_s * ZZ) / np.sum(V * T00_2_s)))
        ts_a = np.array(ts, dtype=np.float64)
        a1 = 2.0 * float(np.polyfit(ts_a, np.array(z1s, dtype=np.float64), 2)[0]) if M1 > 0.0 else 0.0
        a2 = 2.0 * float(np.polyfit(ts_a, np.array(z2s, dtype=np.float64), 2)[0]) if M2 > 0.0 else 0.0
        return M1, M2, a1, a2, init_rim_frac, max_rim_frac

    run_specs = [
        ("tegr_R14", 14.0, "tegr", 1.0),
        ("tegr_R18", 18.0, "tegr", 1.0),
        ("pos_c3_plus1_R14", 14.0, "pos_c3", 1.5),
    ]
    pair_rows: List[Dict[str, Any]] = []
    for cname, R0_v, c3m, exp_mult in run_specs:
        M1, M2, a1_b, a2_b, init_rim, max_rim_b = _run_pair(R0_v, "both", c3m)
        _, _, a1_s, _, _, max_rim_s1 = _run_pair(R0_v, "only1", c3m)
        _, _, _, a2_s, _, max_rim_s2 = _run_pair(R0_v, "only2", c3m)
        max_rim_all = max(max_rim_b, max_rim_s1, max_rim_s2)
        a1_net = a1_b - a1_s
        a2_net = a2_b - a2_s
        a1_newt = +G_TWOBODY * M2 / (R0_v ** 2)
        a2_newt = -G_TWOBODY * M1 / (R0_v ** 2)
        m_ratio = M2 / M1
        act_react = abs(a1_net / a2_net) / m_ratio
        pair_rows.append({
            "case": cname,
            "R0": float(R0_v),
            "gravity_law": c3m,
            "expected_G_eff_over_G": float(exp_mult),
            "initial_boundary_rim_omitted_mass_frac": float(init_rim),
            "max_boundary_rim_omitted_mass_frac": float(max_rim_all),
            "M1": float(M1),
            "M2": float(M2),
            "M2_over_M1": float(m_ratio),
            "a1_both": float(a1_b),
            "a1_self": float(a1_s),
            "a1_net": float(a1_net),
            "a1_newton": float(a1_newt),
            "a1_net_over_newton": float(a1_net / a1_newt),
            "a2_both": float(a2_b),
            "a2_self": float(a2_s),
            "a2_net": float(a2_net),
            "a2_newton": float(a2_newt),
            "a2_net_over_newton": float(a2_net / a2_newt),
            "action_reaction_ratio": float(act_react),
        })

    r14, r18, rpos = pair_rows[0], pair_rows[1], pair_rows[2]
    inv_sq_expected = (18.0 / 14.0) ** 2
    inv_sq_a1_ratio = (r14["a1_net"] / r18["a1_net"]) / inv_sq_expected
    inv_sq_a2_ratio = (r14["a2_net"] / r18["a2_net"]) / inv_sq_expected

    passed = bool(
        abs(r14["a1_net_over_newton"] - 1.0) < 0.005
        and abs(r14["a2_net_over_newton"] - 1.0) < 0.005
        and abs(r14["action_reaction_ratio"] - 1.0) < 0.001
        and abs(r18["a1_net_over_newton"] - 1.0) < 0.005
        and abs(r18["a2_net_over_newton"] - 1.0) < 0.005
        and abs(r18["action_reaction_ratio"] - 1.0) < 0.001
        and abs(inv_sq_a1_ratio - 1.0) < 0.001
        and abs(inv_sq_a2_ratio - 1.0) < 0.001
        and abs(rpos["a1_net_over_newton"] - 1.5) < 0.01
        and abs(rpos["a2_net_over_newton"] - 1.5) < 0.01
        and abs(rpos["action_reaction_ratio"] - 1.0) < 0.001
        and abs(r14["a1_self"] / r14["a1_net"]) < 0.005
        and abs(r14["a2_self"] / r14["a2_net"]) < 0.005
        and abs(r18["a1_self"] / r18["a1_net"]) < 0.01
        and abs(r18["a2_self"] / r18["a2_net"]) < 0.01
        and abs(rpos["a1_self"] / rpos["a1_net"]) < 0.005
        and abs(rpos["a2_self"] / rpos["a2_net"]) < 0.005
        and all(
            0.0 < r["initial_boundary_rim_omitted_mass_frac"] <= r["max_boundary_rim_omitted_mass_frac"] < 1.0e-5
            for r in pair_rows
        )
    )
    return {
        "module": "P20C",
        "executed_ok": True,
        "passed": passed,
        "G_const": float(G_TWOBODY),
        "grid_Nr": int(Nr),
        "grid_Nz": int(Nz),
        "grid_dr_dz": float(dr),
        "inv_sq_scaling_R14_to_R18": {
            "expected_R18_over_R14_sq": float(inv_sq_expected),
            "a1_ratio_over_inv_sq": float(inv_sq_a1_ratio),
            "a2_ratio_over_inv_sq": float(inv_sq_a2_ratio),
        },
        "two_body_runs": pair_rows,
        "diagnostics": {"all_finite": True},
    }


# =============================================================================
# Validation, Formatting, & Main Entrypoint
# =============================================================================

@functools.lru_cache(maxsize=1)
def _independent_qball_reference() -> Tuple[Dict[str, float], Dict[str, float]]:
    """
    Cached independent cross-method reference: solves the 3D Q-ball ODE via
    scipy.integrate.solve_bvp on a distinct outer radius r_max = 40.0 (different
    algorithm and domain from the production even-Chebyshev spectral solver on [0, 35]).
    """
    r_ref = np.linspace(0.0, 40.0, 8001)
    dr_ref = float(r_ref[1] - r_ref[0])
    w_vol = 4.0 * math.pi * (r_ref ** 2)
    out: List[Dict[str, float]] = []
    for wv in (0.85, 0.62):
        f0, max_res, f, fp = solve_3d_qball_bvp(wv, r_ref, r_max=40.0, n_init=401, tol=2.0e-10)
        U_f = 0.5 * (f ** 2) - 0.5 * (f ** 4) + (1.0 / 6.0) * (f ** 6)
        u_kin = 0.5 * (wv * wv) * (f ** 2)
        u_grad = 0.5 * (fp ** 2)
        T00 = u_kin + u_grad + U_f
        Tii = 3.0 * u_kin - u_grad - 3.0 * U_f
        E_tot = _simpson_fsum(w_vol * T00, dr_ref)
        I_kin = _simpson_fsum(w_vol * u_kin, dr_ref)
        I_grad = _simpson_fsum(w_vol * u_grad, dr_ref)
        I_pot = _simpson_fsum(w_vol * U_f, dr_ref)
        I_Tii = _simpson_fsum(w_vol * Tii, dr_ref)
        r_rms = math.sqrt(_simpson_fsum(w_vol * T00 * (r_ref ** 2), dr_ref) / E_tot)
        core_split = -_simpson_fsum(4.0 * math.pi * r_ref * Tii, dr_ref)
        out.append({
            "f0": f0, "max_res": max_res, "E_tot": E_tot, "r_rms": r_rms,
            "frac_kin": I_kin / E_tot, "frac_grad": I_grad / E_tot, "frac_pot": I_pot / E_tot,
            "virial": I_Tii / E_tot, "core_split": core_split,
        })
    return out[0], out[1]


@functools.lru_cache(maxsize=1)
def _independent_p20c_initial_prep_reference() -> Dict[float, Tuple[float, float, float, float]]:
    """
    Cached independent cross-method reference for P20C initial masses (M1, M2),
    paired initial boundary-rim omitted mass fraction, and max initial boundary-rim
    omitted mass fraction across all three preparations (both, only1, only2) at
    R0 = 14.0 and R0 = 18.0, built from the r_max = 40.0 solve_bvp profiles.
    """
    r_ref = np.linspace(0.0, 40.0, 8001)
    _, _, f_q1, _ = solve_3d_qball_bvp(0.85, r_ref, r_max=40.0, n_init=401, tol=2.0e-10)
    _, _, f_q2, _ = solve_3d_qball_bvp(0.78, r_ref, r_max=40.0, n_init=401, tol=2.0e-10)

    dr = 0.30
    dz = 0.30
    Nr = 44
    Nz = 180
    r = (np.arange(Nr) + 0.5) * dr
    z = (np.arange(Nz) - 0.5 * (Nz - 1)) * dz
    RR, ZZ = np.meshgrid(r, z, indexing="ij")
    V = np.broadcast_to((2.0 * math.pi * r[:, None]) * (dr * dz), (Nr, Nz)).copy()
    r_face = (np.arange(Nr - 1) + 1.0) * dr
    bmask = np.zeros((Nr, Nz), dtype=bool)
    bmask[Nr - 1, :] = True
    bmask[:, 0] = True
    bmask[:, Nz - 1] = True

    def _init_t00(f_: np.ndarray, wv: float) -> np.ndarray:
        s_ = f_ * f_
        U_val = 0.5 * s_ - 0.5 * s_ * s_ + (1.0 / 6.0) * (s_ ** 3)
        kin = 0.5 * (wv * wv) * s_
        gr = np.zeros_like(f_)
        er = 0.5 * (((f_[1:, :] - f_[:-1, :]) / dr) ** 2)
        gr[:-1, :] += 0.5 * (r_face[:, None] / r[:-1, None]) * er
        gr[1:, :] += 0.5 * (r_face[:, None] / r[1:, None]) * er
        ez = 0.5 * (((f_[:, 1:] - f_[:, :-1]) / dz) ** 2)
        gr[:, :-1] += 0.5 * ez
        gr[:, 1:] += 0.5 * ez
        return kin + gr + U_val

    out: Dict[float, Tuple[float, float, float, float]] = {}
    for R0_v in (14.0, 18.0):
        f1 = np.interp(np.sqrt(RR ** 2 + (ZZ + 0.5 * R0_v) ** 2), r_ref, f_q1, right=0.0)
        f2 = np.interp(np.sqrt(RR ** 2 + (ZZ - 0.5 * R0_v) ** 2), r_ref, f_q2, right=0.0)
        t1 = _init_t00(f1, 0.85)
        t2 = _init_t00(f2, 0.78)
        m1 = float(np.sum(V * t1))
        m2 = float(np.sum(V * t2))
        tot = t1 + t2
        init_rim_both = float(np.sum((V * tot)[bmask]) / np.sum(V * tot))
        init_rim_only1 = float(np.sum((V * t1)[bmask]) / m1)
        init_rim_only2 = float(np.sum((V * t2)[bmask]) / m2)
        init_rim_all_max = max(init_rim_both, init_rim_only1, init_rim_only2)
        out[R0_v] = (m1, m2, init_rim_both, init_rim_all_max)
    return out


def evaluate_run_valid(modules: Dict[str, Any]) -> Tuple[bool, bool, bool, int, int]:
    expected = ("P20A", "P20B", "P20C")
    if not has_exact_keys(modules, expected):
        return False, False, False, 0, len(expected)
    if not all_numeric_leaves_finite(modules, max_depth=14):
        return False, False, False, 0, len(expected)
    if not all(isinstance(modules.get(k), dict) and modules[k].get("module") == k for k in expected):
        return False, False, False, 0, len(expected)

    exec_flags = [modules[k].get("executed_ok") is True for k in expected]
    pass_flags = [modules[k].get("passed") is True for k in expected]
    all_exec_ok = all(exec_flags)
    passed_count = sum(1 for p in pass_flags if p)
    all_passed = all(pass_flags) and all_exec_ok
    if not all_passed:
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    p20a, p20b, p20c = modules["P20A"], modules["P20B"], modules["P20C"]
    refs = _independent_qball_reference()

    # --- P20A validation ---
    if not has_exact_keys(p20a, ("module", "executed_ok", "passed", "symbolic_identities", "smooth_3d_qball_knots", "diagnostics")):
        return all_exec_ok, all_passed, False, passed_count, len(expected)
    a_sy, a_kn, a_dg = p20a["symbolic_identities"], p20a["smooth_3d_qball_knots"], p20a["diagnostics"]
    if not (
        has_exact_keys(a_sy, (
            "covariant_L1_equals_minus_Phi_T00_minus_Psi_Tii", "on_shell_field_force_density_exact",
            "tegr_static_poisson_sources_exact", "pos_c3_static_poisson_sources_exact",
            "analytic_trapped_light_cavities_and_pure_rad_exact",
        ))
        and has_exact_keys(a_kn, ("thin_over_thick_mass_ratio", "knots"))
        and has_exact_keys(a_dg, ("all_finite",))
    ):
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    exp_knots = (("thick_wall_w0p85", 0.85), ("thin_wall_w0p62", 0.62))
    klist = a_kn["knots"]
    kn_ok = isinstance(klist, list) and len(klist) == len(exp_knots) and is_finite_real(a_kn["thin_over_thick_mass_ratio"])
    if kn_ok:
        req_k = (
            "case", "omega", "bvp_r_max", "f0", "max_ode_residual", "robin_bc_abs_defect",
            "E_tot", "r_rms", "frac_kin", "frac_grad", "frac_pot", "virial_int_Tii_over_E",
            "core_Phi_minus_Psi_over_G", "exterior_M_Phi_over_M_Psi",
        )
        num_k = req_k[1:]
        for row, (ec, ew), ref in zip(klist, exp_knots, refs):
            if not has_exact_keys(row, req_k) or row["case"] != ec or not all(is_finite_real(row[k]) for k in num_k):
                kn_ok = False
                break
            fk = float(row["frac_kin"])
            fg = float(row["frac_grad"])
            fp = float(row["frac_pot"])
            f_sum = fk + fg + fp
            vir = float(row["virial_int_Tii_over_E"])
            vir_from_f = 3.0 * fk - fg - 3.0 * fp
            m_rat = float(row["exterior_M_Phi_over_M_Psi"])
            robin_def = float(row["robin_bc_abs_defect"])
            if not (
                float(row["omega"]) == ew
                and float(row["bvp_r_max"]) == BVP_R_MAX
                and abs(float(row["f0"]) - ref["f0"]) < 1.0e-10
                and 1.0e-15 < float(row["max_ode_residual"]) < 1.0e-9
                and 0.0 <= robin_def <= 1.0e-13
                and abs(float(row["E_tot"]) - ref["E_tot"]) <= 1.0e-9 * ref["E_tot"]
                and abs(float(row["r_rms"]) - ref["r_rms"]) <= 1.0e-9 * ref["r_rms"]
                and 0.0 < fk < 1.0
                and 0.0 < fg < 1.0
                and 0.0 < fp < 1.0
                and abs(fk - ref["frac_kin"]) < 1.0e-9
                and abs(fg - ref["frac_grad"]) < 1.0e-9
                and abs(fp - ref["frac_pot"]) < 1.0e-9
                and abs(f_sum - 1.0) < 1.0e-13
                and abs(vir_from_f - vir) < 1.0e-13
                and abs(vir) < 1.0e-12
                and abs(vir_from_f) < 1.0e-12
                and float(row["core_Phi_minus_Psi_over_G"]) < -5.0
                and abs(float(row["core_Phi_minus_Psi_over_G"]) - ref["core_split"]) <= 1.0e-8 * abs(ref["core_split"])
                and abs(m_rat - (1.0 + vir)) < 1.0e-15
                and abs(m_rat - 1.0) < 1.0e-12
                and abs((1.0 + vir) - 1.0) < 1.0e-12
            ):
                kn_ok = False
                break
    if kn_ok:
        e0_v = float(klist[0]["E_tot"])
        e1_v = float(klist[1]["E_tot"])
        if e0_v <= 0.0:
            kn_ok = False
        else:
            exp_mr = e1_v / e0_v
            if abs(float(a_kn["thin_over_thick_mass_ratio"]) - exp_mr) > 1.0e-13 * exp_mr or exp_mr < 10.0:
                kn_ok = False

    a_ok = bool(
        kn_ok
        and all(a_sy[k] is True for k in a_sy)
        and a_dg["all_finite"] is True
    )

    # --- P20B validation ---
    if not has_exact_keys(p20b, ("module", "executed_ok", "passed", "g0", "live_3d_qball_freefall", "non_virial_ruler_only_control", "live_massless_wavepacket_deflection", "diagnostics")):
        return all_exec_ok, all_passed, False, passed_count, len(expected)
    b_qb, b_nv, b_lt, b_dg = p20b["live_3d_qball_freefall"], p20b["non_virial_ruler_only_control"], p20b["live_massless_wavepacket_deflection"], p20b["diagnostics"]
    if not (
        is_finite_real(p20b["g0"]) and float(p20b["g0"]) == G_UNIFORM
        and has_exact_keys(b_qb, ("tegr_symplectic_reversibility_rel_err", "cases"))
        and has_exact_keys(b_nv, ("cases",))
        and has_exact_keys(b_lt, ("cases",))
        and has_exact_keys(b_dg, ("all_finite",))
    ):
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    exp_qb = (
        ("tegr_phi_plus_psi", 1.0, 1.0, -1.0, 0.01),
        ("clock_only_phi", 1.0, 0.0, -1.0, 0.01),
        ("ruler_only_psi", 0.0, 1.0, 0.0, 0.002),
    )
    qbl = b_qb["cases"]
    qb_ok = (
        is_finite_real(b_qb["tegr_symplectic_reversibility_rel_err"])
        and 1.0e-16 < float(b_qb["tegr_symplectic_reversibility_rel_err"]) < 1.0e-12
        and isinstance(qbl, list) and len(qbl) == len(exp_qb)
    )
    if qb_ok:
        req_qb = ("case", "g_phi_over_g0", "g_psi_over_g0", "expected_a_over_g0", "a_centroid_over_g0", "dP_dt_over_M_g0", "max_rel_dH")
        for row, (ec, egp, egs, eexp, etol) in zip(qbl, exp_qb):
            if not has_exact_keys(row, req_qb) or row["case"] != ec or not all(is_finite_real(row[k]) for k in req_qb[1:]):
                qb_ok = False
                break
            if not (
                float(row["g_phi_over_g0"]) == egp
                and float(row["g_psi_over_g0"]) == egs
                and float(row["expected_a_over_g0"]) == eexp
                and abs(float(row["a_centroid_over_g0"]) - eexp) < etol
                and abs(float(row["dP_dt_over_M_g0"]) - eexp) < etol
                and 1.0e-9 < float(row["max_rel_dH"]) < 1.0e-6
            ):
                qb_ok = False
                break

    # Independent Derrick scaling reference for non-virial w=0.85 lump:
    # -int(Tii(alpha))/E(alpha) = (alpha^2 - 1) * f_grad / ((1 - f_grad) + alpha^2 * f_grad)
    fg_ref = refs[0]["frac_grad"]
    exp_nv = (("equilibrium_scale_1p00", 1.0), ("compressed_scale_1p25", 1.25))
    nvl = b_nv["cases"]
    nv_ok = isinstance(nvl, list) and len(nvl) == len(exp_nv)
    if nv_ok:
        req_nv = ("case", "radial_scale", "predicted_minus_Tii_over_E", "measured_dP_dt_over_M_g0", "abs_diff")
        for row, (ec, es) in zip(nvl, exp_nv):
            if not has_exact_keys(row, req_nv) or row["case"] != ec or not all(is_finite_real(row[k]) for k in req_nv[1:]):
                nv_ok = False
                break
            pred_v = float(row["predicted_minus_Tii_over_E"])
            meas_v = float(row["measured_dP_dt_over_M_g0"])
            ad_v = float(row["abs_diff"])
            ad_ops = abs(meas_v - pred_v)
            derrick_pred = ((es * es - 1.0) * fg_ref) / ((1.0 - fg_ref) + es * es * fg_ref)
            if not (
                float(row["radial_scale"]) == es
                and abs(pred_v) <= 3.0
                and abs(pred_v - derrick_pred) < 0.005
                and 0.0 <= ad_v < 0.01
                and 0.0 <= ad_ops < 0.01
                and abs(ad_v - ad_ops) < 1.0e-15
            ):
                nv_ok = False
                break
        if nv_ok and not (abs(float(nvl[0]["measured_dP_dt_over_M_g0"])) < 0.002 and float(nvl[1]["measured_dP_dt_over_M_g0"]) > 0.08):
            nv_ok = False

    exp_sin2 = _build_massless_packet_initial()[6]
    exp_lt = (
        ("tegr_gamma_1", 1.0, 1.0, -2.0),
        ("pos_c3_gamma_1_3", 1.0, 1.0 / 3.0, -4.0 / 3.0),
        ("clock_only_gamma_0", 1.0, 0.0, -1.0),
        ("ruler_only_psi", 0.0, 1.0, -1.0),
    )
    ltl = b_lt["cases"]
    lt_ok = isinstance(ltl, list) and len(ltl) == len(exp_lt)
    if lt_ok:
        req_lt = (
            "case", "g_phi_over_g0", "g_psi_over_g0", "expected_momentum_rate_over_g0",
            "measured_dP_dt_over_E_g0", "sin2_theta_avg", "predicted_shapiro_a_over_g0",
            "measured_a_centroid_over_g0", "shapiro_rel_err", "max_rel_dH",
        )
        for row, (ec, egp, egs, emom) in zip(ltl, exp_lt):
            if not has_exact_keys(row, req_lt) or row["case"] != ec or not all(is_finite_real(row[k]) for k in req_lt[1:]):
                lt_ok = False
                break
            st_gp = float(row["g_phi_over_g0"])
            st_gs = float(row["g_psi_over_g0"])
            st_emom = float(row["expected_momentum_rate_over_g0"])
            st_pshap = float(row["predicted_shapiro_a_over_g0"])
            s2 = float(row["sin2_theta_avg"])
            # Guard ALL denominators and gradient/momentum fields strictly BEFORE any division!
            if not (
                abs(st_gp - egp) < 1.0e-15
                and abs(st_gs - egs) < 1.0e-15
                and abs(st_emom - emom) < 1.0e-15
                and 0.0 < s2 < 0.05
                and abs(s2 - exp_sin2) < 1.0e-13
                and abs(st_pshap) > 0.5
            ):
                lt_ok = False
                break
            mom_refs = (emom, st_emom, -(st_gp + st_gs))
            pshap = emom * (1.0 - 2.0 * s2)
            pshap_refs = (st_pshap,) + tuple(
                mr_ * (1.0 - 2.0 * s2_) for mr_ in mom_refs for s2_ in (s2, exp_sin2)
            )
            ma = float(row["measured_a_centroid_over_g0"])
            mm = float(row["measured_dP_dt_over_E_g0"])
            sre = abs(ma - pshap) / abs(pshap)
            if not (
                all(abs(mm - mr_) < 0.005 for mr_ in mom_refs)
                and abs(st_pshap - pshap) < 1.0e-14
                and abs(float(row["shapiro_rel_err"]) - sre) < 1.0e-14
                and all(1.0e-6 < abs(ma - pr_) / abs(pr_) < 1.0e-3 for pr_ in pshap_refs)
                and 1.0e-6 < float(row["shapiro_rel_err"]) < 1.0e-3
                and 1.0e-9 < float(row["max_rel_dH"]) < 1.0e-7
            ):
                lt_ok = False
                break

    b_ok = bool(qb_ok and nv_ok and lt_ok and b_dg["all_finite"] is True)

    # --- P20C validation ---
    if not has_exact_keys(p20c, ("module", "executed_ok", "passed", "G_const", "grid_Nr", "grid_Nz", "grid_dr_dz", "inv_sq_scaling_R14_to_R18", "two_body_runs", "diagnostics")):
        return all_exec_ok, all_passed, False, passed_count, len(expected)
    c_sc, c_runs, c_dg = p20c["inv_sq_scaling_R14_to_R18"], p20c["two_body_runs"], p20c["diagnostics"]
    if not (
        is_finite_real(p20c["G_const"]) and float(p20c["G_const"]) == G_TWOBODY
        and is_strict_int(p20c["grid_Nr"]) and p20c["grid_Nr"] == 44
        and is_strict_int(p20c["grid_Nz"]) and p20c["grid_Nz"] == 180
        and is_finite_real(p20c["grid_dr_dz"]) and float(p20c["grid_dr_dz"]) == 0.30
        and has_exact_keys(c_sc, ("expected_R18_over_R14_sq", "a1_ratio_over_inv_sq", "a2_ratio_over_inv_sq"))
        and has_exact_keys(c_dg, ("all_finite",))
    ):
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    prep_refs = _independent_p20c_initial_prep_reference()
    exp_pairs = (
        ("tegr_R14", 14.0, "tegr", 1.0, 0.005, 0.005),
        ("tegr_R18", 18.0, "tegr", 1.0, 0.005, 0.01),
        ("pos_c3_plus1_R14", 14.0, "pos_c3", 1.5, 0.01, 0.005),
    )
    pr_ok = isinstance(c_runs, list) and len(c_runs) == len(exp_pairs)
    if pr_ok:
        req_pr = (
            "case", "R0", "gravity_law", "expected_G_eff_over_G",
            "initial_boundary_rim_omitted_mass_frac", "max_boundary_rim_omitted_mass_frac",
            "M1", "M2", "M2_over_M1",
            "a1_both", "a1_self", "a1_net", "a1_newton", "a1_net_over_newton",
            "a2_both", "a2_self", "a2_net", "a2_newton", "a2_net_over_newton", "action_reaction_ratio",
        )
        num_pr = tuple(k for k in req_pr if k not in ("case", "gravity_law"))
        for row, (ec, er0, elaw, emult, etol, eself) in zip(c_runs, exp_pairs):
            if not has_exact_keys(row, req_pr) or row["case"] != ec or row["gravity_law"] != elaw or not all(is_finite_real(row[k]) for k in num_pr):
                pr_ok = False
                break
            m1, m2 = float(row["M1"]), float(row["M2"])
            init_rim = float(row["initial_boundary_rim_omitted_mass_frac"])
            max_rim = float(row["max_boundary_rim_omitted_mass_frac"])
            ref_m1, ref_m2, ref_init_rim, ref_init_rim_all_max = prep_refs[er0]
            a1b, a1s, a1n = float(row["a1_both"]), float(row["a1_self"]), float(row["a1_net"])
            a2b, a2s, a2n = float(row["a2_both"]), float(row["a2_self"]), float(row["a2_net"])
            a1_diff = a1b - a1s
            a2_diff = a2b - a2s
            st_a1_nw = float(row["a1_newton"])
            st_a2_nw = float(row["a2_newton"])
            st_mr = float(row["M2_over_M1"])
            # Guard ALL denominators strictly BEFORE dividing!
            if not (
                60.0 < m1 < 68.0
                and 100.0 < m2 < 108.0
                and st_mr > 1.0
                and a1n > 1.0e-12
                and a1_diff > 1.0e-12
                and a2n < -1.0e-12
                and a2_diff < -1.0e-12
                and st_a1_nw > 1.0e-12
                and st_a2_nw < -1.0e-12
            ):
                pr_ok = False
                break
            a1_nw = +G_TWOBODY * m2 / (er0 ** 2)
            a2_nw = -G_TWOBODY * m1 / (er0 ** 2)
            a1_nw_ref = +G_TWOBODY * ref_m2 / (er0 ** 2)
            a2_nw_ref = -G_TWOBODY * ref_m1 / (er0 ** 2)
            mr = m2 / m1
            mr_ref = ref_m2 / ref_m1
            a1_cands = (a1n, a1_diff)
            a2_cands = (a2n, a2_diff)
            a1_nw_cands = (a1_nw, st_a1_nw, a1_nw_ref)
            a2_nw_cands = (a2_nw, st_a2_nw, a2_nw_ref)
            mr_cands = (mr, st_mr, mr_ref)
            if not (
                float(row["R0"]) == er0
                and float(row["expected_G_eff_over_G"]) == emult
                and abs(m1 - ref_m1) <= 1.0e-7 * ref_m1
                and abs(m2 - ref_m2) <= 1.0e-7 * ref_m2
                and 0.0 < init_rim <= max_rim < 1.0e-5
                and max_rim >= ref_init_rim_all_max * (1.0 - 1.0e-6)
                and abs(init_rim - ref_init_rim) <= 1.0e-6 * ref_init_rim
                and abs(st_mr - mr) < 1.0e-13
                and abs(a1n - a1_diff) <= 1.0e-14 * abs(a1n)
                and abs(a2n - a2_diff) <= 1.0e-14 * abs(a2n)
                and abs(st_a1_nw - a1_nw) <= 1.0e-14 * abs(a1_nw)
                and abs(st_a2_nw - a2_nw) <= 1.0e-14 * abs(a2_nw)
                and abs(float(row["a1_net_over_newton"]) - a1n / a1_nw) < 1.0e-13
                and abs(float(row["a2_net_over_newton"]) - a2n / a2_nw) < 1.0e-13
                and abs(float(row["action_reaction_ratio"]) - abs(a1n / a2n) / mr) < 1.0e-13
                and all(abs(x1 / nw1 - emult) < etol for x1 in a1_cands for nw1 in a1_nw_cands)
                and all(abs(x2 / nw2 - emult) < etol for x2 in a2_cands for nw2 in a2_nw_cands)
                and abs(float(row["a1_net_over_newton"]) - emult) < etol
                and abs(float(row["a2_net_over_newton"]) - emult) < etol
                and all(abs(abs(x1 / x2) / mr_ - 1.0) < 0.001 for x1 in a1_cands for x2 in a2_cands for mr_ in mr_cands)
                and abs(float(row["action_reaction_ratio"]) - 1.0) < 0.001
                and all(abs(a1s / x1) < eself for x1 in a1_cands)
                and all(abs(a2s / x2) < eself for x2 in a2_cands)
            ):
                pr_ok = False
                break
        # Cross-control fixed-preparation invariant between tegr_R14 and pos_c3_plus1_R14:
        if pr_ok and not (
            abs(float(c_runs[2]["M1"]) - float(c_runs[0]["M1"])) <= 1.0e-12
            and abs(float(c_runs[2]["M2"]) - float(c_runs[0]["M2"])) <= 1.0e-12
            and abs(
                float(c_runs[2]["initial_boundary_rim_omitted_mass_frac"])
                - float(c_runs[0]["initial_boundary_rim_omitted_mass_frac"])
            ) <= 1.0e-15
        ):
            pr_ok = False

    sc_ok = False
    if pr_ok and all(is_finite_real(c_sc[k]) for k in ("expected_R18_over_R14_sq", "a1_ratio_over_inv_sq", "a2_ratio_over_inv_sq")):
        a1_14 = float(c_runs[0]["a1_net"])
        a2_14 = float(c_runs[0]["a2_net"])
        a1_18 = float(c_runs[1]["a1_net"])
        a2_18 = float(c_runs[1]["a2_net"])
        a1_14_d = float(c_runs[0]["a1_both"]) - float(c_runs[0]["a1_self"])
        a2_14_d = float(c_runs[0]["a2_both"]) - float(c_runs[0]["a2_self"])
        a1_18_d = float(c_runs[1]["a1_both"]) - float(c_runs[1]["a1_self"])
        a2_18_d = float(c_runs[1]["a2_both"]) - float(c_runs[1]["a2_self"])
        st_exp_inv = float(c_sc["expected_R18_over_R14_sq"])
        if a1_18 > 1.0e-12 and a2_18 < -1.0e-12 and a1_18_d > 1.0e-12 and a2_18_d < -1.0e-12 and st_exp_inv > 1.0:
            exp_inv = (18.0 / 14.0) ** 2
            re_a1 = (a1_14 / a1_18) / exp_inv
            re_a2 = (a2_14 / a2_18) / exp_inv
            inv_cands = (exp_inv, st_exp_inv)
            sc_ok = bool(
                abs(st_exp_inv - exp_inv) < 1.0e-14
                and abs(float(c_sc["a1_ratio_over_inv_sq"]) - re_a1) < 1.0e-13
                and abs(float(c_sc["a2_ratio_over_inv_sq"]) - re_a2) < 1.0e-13
                and abs(float(c_sc["a1_ratio_over_inv_sq"]) - 1.0) < 0.001
                and abs(float(c_sc["a2_ratio_over_inv_sq"]) - 1.0) < 0.001
                and all(abs((x14 / x18) / iv - 1.0) < 0.001 for x14 in (a1_14, a1_14_d) for x18 in (a1_18, a1_18_d) for iv in inv_cands)
                and all(abs((x14 / x18) / iv - 1.0) < 0.001 for x14 in (a2_14, a2_14_d) for x18 in (a2_18, a2_18_d) for iv in inv_cands)
            )

    c_ok = bool(pr_ok and sc_ok and c_dg["all_finite"] is True)
    run_valid = bool(all_passed and a_ok and b_ok and c_ok)
    return all_exec_ok, all_passed, run_valid, passed_count, len(expected)


def evaluate_record_valid(results: Dict[str, Any], expected_script: Any = None, expected_sha256: Any = None) -> bool:
    req_root = ("probe", "script", "script_sha256", "elapsed_seconds", "modules", "overall")
    req_ov = ("module_count", "passed_count", "all_modules_executed_ok", "all_modules_passed", "run_valid")
    if not has_exact_keys(results, req_root) or not all_numeric_leaves_finite(results, max_depth=16):
        return False
    if not (is_valid_script_path(results["script"]) and is_valid_sha256_hex(results["script_sha256"])):
        return False
    exp_script_val = str(SCRIPT_PATH) if expected_script is None else expected_script
    exp_sha_val = compute_script_sha256(SCRIPT_PATH) if expected_sha256 is None else expected_sha256
    if not (is_valid_script_path(exp_script_val) and is_valid_sha256_hex(exp_sha_val)):
        return False
    if results["probe"] != "Probe 20" or results["script"] != exp_script_val or results["script_sha256"] != exp_sha_val:
        return False
    if not (is_finite_real(results["elapsed_seconds"]) and float(results["elapsed_seconds"]) >= 0.0):
        return False
    ov = results["overall"]
    if not has_exact_keys(ov, req_ov):
        return False
    all_exec_ok, all_passed, run_valid, passed_count, mod_count = evaluate_run_valid(results["modules"])
    return bool(
        run_valid
        and is_strict_int(ov["module_count"]) and ov["module_count"] == mod_count
        and is_strict_int(ov["passed_count"]) and ov["passed_count"] == passed_count
        and ov["all_modules_executed_ok"] is all_exec_ok
        and ov["all_modules_passed"] is all_passed
        and ov["run_valid"] is run_valid
    )


def format_stdout(results: Dict[str, Any]) -> str:
    m = results["modules"]
    a, b, c = m["P20A"], m["P20B"], m["P20C"]
    ov = results["overall"]
    a_sy = a["symbolic_identities"]
    k0, k1 = a["smooth_3d_qball_knots"]["knots"]
    qb_t, qb_c, qb_r = b["live_3d_qball_freefall"]["cases"]
    nv_eq, nv_cm = b["non_virial_ruler_only_control"]["cases"]
    lt_t, lt_p, lt_c, lt_r = b["live_massless_wavepacket_deflection"]["cases"]
    r14, r18, rpos = c["two_body_runs"]
    sc = c["inv_sq_scaling_R14_to_R18"]

    lines = [
        "=== Probe 20: Live 3+1D Dynamical 0PN Free Fall of Two Field Knots on a Flat (W = 0) Teleparallel Brane ===",
        f"script_sha256: {results['script_sha256']}",
        "",
        f"[P20A] Covariant Field Force, Laue Virial Balance, & TEGR Exterior Unification: {'PASS' if a['passed'] else 'FAIL'}",
        f"  Symbolic: L1=-(Phi T00 + Psi Tii) ({a_sy['covariant_L1_equals_minus_Phi_T00_minus_Psi_Tii']}), "
        f"force density exact ({a_sy['on_shell_field_force_density_exact']}), TEGR & c3=+1 Poisson sources exact ({a_sy['tegr_static_poisson_sources_exact']}, {a_sy['pos_c3_static_poisson_sources_exact']}), "
        f"cavities (shell 2/3, bag 3/4) & pure-rad (2x, gam=1/2) exact ({a_sy['analytic_trapped_light_cavities_and_pure_rad_exact']})",
        f"  Global C^inf even-Chebyshev 3D Q-balls on [0,35] (mass ratio {a['smooth_3d_qball_knots']['thin_over_thick_mass_ratio']:.2f}x): "
        f"w=0.85 (E={k0['E_tot']:.2f}, grad={100*k0['frac_grad']:.1f}%, scalar_ode_res={k0['max_ode_residual']:.2e}, int(Tii)/E={k0['virial_int_Tii_over_E']:.2e}, core (Phi-Psi)/G={k0['core_Phi_minus_Psi_over_G']:.2f}, ext M_Phi/M_Psi={k0['exterior_M_Phi_over_M_Psi']:.12f}); "
        f"w=0.62 (E={k1['E_tot']:.2f}, grad={100*k1['frac_grad']:.1f}%, scalar_ode_res={k1['max_ode_residual']:.2e}, int(Tii)/E={k1['virial_int_Tii_over_E']:.2e}, core={k1['core_Phi_minus_Psi_over_G']:.2f}, ext={k1['exterior_M_Phi_over_M_Psi']:.12f})",
        "",
        f"[P20B] Live Wave-Field Free Fall & Deflection (Zero Imposed Geodesic Law): {'PASS' if b['passed'] else 'FAIL'}",
        f"  Live 3+1D Q-ball (max dH/H={max(qb_t['max_rel_dH'], qb_c['max_rel_dH'], qb_r['max_rel_dH']):.2e} < 1e-6, rev={b['live_3d_qball_freefall']['tegr_symplectic_reversibility_rel_err']:.2e}): "
        f"TEGR a_z/g={qb_t['a_centroid_over_g0']:+.5f}, clock-only={qb_c['a_centroid_over_g0']:+.5f}, ruler-only={qb_r['a_centroid_over_g0']:+.5f} (Psi cancels live!)",
        f"  Non-virial ruler-only control (Phi=0, Psi=gz): eq scale=1.00 -> (dP/dt)/(Mg)={nv_eq['measured_dP_dt_over_M_g0']:+.5f}; "
        f"compressed scale=1.25 -> {nv_cm['measured_dP_dt_over_M_g0']:+.5f} (pred -int(Tii)/E={nv_cm['predicted_minus_Tii_over_E']:+.5f})",
        f"  Live massless packet (U=0, zero geodesic axiom, max dH/H={max(lt_t['max_rel_dH'], lt_p['max_rel_dH'], lt_c['max_rel_dH'], lt_r['max_rel_dH']):.2e} < 1e-7): "
        f"momentum rate (dP/dt)/(Eg) TEGR={lt_t['measured_dP_dt_over_E_g0']:+.5f}, c3=+1={lt_p['measured_dP_dt_over_E_g0']:+.5f}, "
        f"clock={lt_c['measured_dP_dt_over_E_g0']:+.5f}, ruler={lt_r['measured_dP_dt_over_E_g0']:+.5f}; "
        f"centroid a_z/g={lt_t['measured_a_centroid_over_g0']:+.5f} vs Shapiro-corrected {lt_t['predicted_shapiro_a_over_g0']:+.5f} (rel err={lt_t['shapiro_rel_err']:.2e})",
        "",
        f"[P20C] Live Two-Body Mutual 0PN Free Fall (Shared Flat W=0 Coframe, Zero External Field): {'PASS' if c['passed'] else 'FAIL'}",
        f"  Grid Nr={c['grid_Nr']}xNz={c['grid_Nz']} (dr=dz={c['grid_dr_dz']:.2f}), DST-I+Thomas solver, predictor-synchronized O(G^0) source & centroids, "
        f"max rim-omitted mass (all paired+control solves)={max(r14['max_boundary_rim_omitted_mass_frac'], r18['max_boundary_rim_omitted_mass_frac'], rpos['max_boundary_rim_omitted_mass_frac']):.2e} (<1e-5, paired init={max(r14['initial_boundary_rim_omitted_mass_frac'], r18['initial_boundary_rim_omitted_mass_frac'], rpos['initial_boundary_rim_omitted_mass_frac']):.2e})",
        f"  TEGR R0=14 (M1={r14['M1']:.2f}, M2={r14['M2']:.2f}, M2/M1={r14['M2_over_M1']:.4f}): a1/Newt={r14['a1_net_over_newton']:.5f} (self/net={abs(r14['a1_self']/r14['a1_net']):.2e}), "
        f"a2/Newt={r14['a2_net_over_newton']:.5f}, approx action-reaction={r14['action_reaction_ratio']:.5f}",
        f"  TEGR R0=18: a1/Newt={r18['a1_net_over_newton']:.5f} (self/net={abs(r18['a1_self']/r18['a1_net']):.2e}), "
        f"a2/Newt={r18['a2_net_over_newton']:.5f}, approx action-reaction={r18['action_reaction_ratio']:.5f}; "
        f"1/R^2 scaling R14->R18: a1={sc['a1_ratio_over_inv_sq']:.5f}, a2={sc['a2_ratio_over_inv_sq']:.5f}",
        f"  Pos-elast c3=+1 live 2-body control (R0=14): a1/Newt={rpos['a1_net_over_newton']:.5f}, a2/Newt={rpos['a2_net_over_newton']:.5f} (predicted G_eff/G=1.50000)",
        "  Scope note: quasi-static 0PN linearized TEGR/NGR constraints on imposed W=0 flat brane with two distinct scalar species and O(G^0) flat-background sources (boundary-rim columns omitted); 1PN/2.5PN retardation, nonlinear TEGR/GR, spinor-torsion coupling, and CC balance remain open for Items 2-4.",
        "",
        f"OVERALL: {ov['passed_count']}/{ov['module_count']} PASS | all_exec_ok={ov['all_modules_executed_ok']} | run_valid={ov['run_valid']}",
    ]
    return "\n".join(lines) + "\n"


def write_atomic_text(path: pathlib.Path, content: str) -> None:
    tmp_path = path.parent / f".{path.name}.tmp.{os.getpid()}"
    try:
        with open(tmp_path, "w", encoding="utf-8") as fh:
            fh.write(content)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_path, path)
    finally:
        if tmp_path.exists():
            try:
                tmp_path.unlink()
            except OSError:
                pass


def build_shared_qball_cache() -> Tuple[np.ndarray, Dict[float, Tuple[float, float, np.ndarray, np.ndarray]]]:
    r_tab = np.linspace(0.0, BVP_R_MAX, 7001)
    cache = solve_3d_qball_cheb_family(r_tab, r_max=BVP_R_MAX, n_even=160, alpha=2.4)
    return r_tab, cache


def main() -> int:
    t0 = time.perf_counter()
    script_sha = compute_script_sha256(SCRIPT_PATH)

    r_tab, qball_cache = build_shared_qball_cache()
    modules = {
        "P20A": run_p20a_virial_and_tegr_sourcing(r_tab, qball_cache),
        "P20B": run_p20b_live_wave_freefall(r_tab, qball_cache),
        "P20C": run_p20c_live_two_body_0pn(r_tab, qball_cache),
    }
    all_exec_ok, all_passed, run_valid, passed_count, mod_count = evaluate_run_valid(modules)
    elapsed = time.perf_counter() - t0

    results: Dict[str, Any] = {
        "probe": "Probe 20",
        "script": str(SCRIPT_PATH),
        "script_sha256": script_sha,
        "elapsed_seconds": float(elapsed),
        "modules": modules,
        "overall": {
            "module_count": int(mod_count),
            "passed_count": int(passed_count),
            "all_modules_executed_ok": bool(all_exec_ok),
            "all_modules_passed": bool(all_passed),
            "run_valid": bool(run_valid),
        },
    }

    record_ok = evaluate_record_valid(results, expected_script=str(SCRIPT_PATH), expected_sha256=script_sha)
    if not record_ok:
        sys.stderr.write("ERROR: Probe 20 failed strict record validation before staging outputs.\n")
        return 1

    json_text = json.dumps(results, indent=2, allow_nan=False) + "\n"
    stdout_text = format_stdout(results)

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    write_atomic_text(JSON_OUT, json_text)
    write_atomic_text(STDOUT_OUT, stdout_text)
    sys.stdout.write(stdout_text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
