#!/usr/bin/env python3
"""
Probe 21: Strong-Field Flat-Brane (W = 0) Teleparallel Horizon Dichotomy,
          Complete Born-Infeld f(T) Interior & 16-Component Eikonal Kill Wall,
          & Surviving Local-Lorentz-Invariant Ceilings (Step 2 Item 2)
================================================================================

Following the 10 December 2026 standing research rule (use known textbook solutions
only as brief calibration baselines; attack open, non-trivial questions unique to
our flat W = 0 brane/bulk assembly), Probe 21 tests what happens when our flat-brane
Teleparallel grain frame enters strong black-hole gravity with a finite brane-strain
(Born-Infeld / melting) ceiling across three modules:

  P21A: Flat (W = 0) Brane Horizon Dichotomy, Antisymmetric Grain-Torque Lock, &
        Brief Pure-TEGR Strong-Field Calibration:
        (1) Brief pure-TEGR calibration baseline (exact SymPy + rationalized GL):
            - Exact Schwarzschild solves nonlinear TEGR EL_A = EL_B = 0 in the Frozen-Clock
              Static good tetrad (A = sqrt(1 - 2M/r), B = 1/A) AND EL_A = EL_B = EL_v = 0 in
              the Tilted-Grain (Painleve-Gullstrand, PG) flat-slice good tetrad
              (A = 1, B = 1, v = sqrt(2M/r), flat 3D space slices, proper grain clock = 1).
            - Exact identity R_GR(A, B) == -T_TEGR(A, B) + B_div(A, B) for arbitrary (A(r), B(r)),
              where B_div = (2/e) d_mu(e T^mu) and T_mu = T^rho_{rho mu}.
            - Rationalized cancellation-free Schwarzschild null deflection (4-point Richardson
              over b = 1000, 2000, 4000, 8000) reproduces exact 2PN = 15*pi/4 within < 1e-9
              (using the known 1PN = 4/b leading term), plus exact photon-sphere critical
              impact parameter b_crit = 3*sqrt(3)*M and Kretschmann K = 48 M^2/r^6.
        (2) Assembly-unique Horizon Strain Dichotomy (exact SymPy):
            - Frozen-Clock Static frame: T_static(r) = (4/r^2)*((1 - M/r)/sqrt(1 - 2M/r) - 1)
              diverges as (1 - 2M/r)^(-1/2) -> +oo RIGHT AT the event horizon r -> 2M.
            - Tilted-Grain (PG) flat-slice frame: t^2(r) = v^2(r) = -9 M / (2 r^3) stay
              completely finite right across the horizon (|t^2(2M)| = |v^2(2M)| = 9/(16 M^2),
              a^2 == 0), while their TEGR sum cancels identically to T_PG(r) == 0 everywhere
              outside r = 0.
        (3) Full 16-component antisymmetric f(T) grain-torque lock (exact SymPy):
            - Naive diagonal spherical tetrad fails (1 nonzero: E_[12] = -1/(2 tan(th))).
            - Static Frozen-Clock good tetrad satisfies 6/6 antisymmetric f(T) equations (0 nonzero).
            - Tilted-Grain (PG) good tetrad has 1 nonzero antisymmetric component E_[01] = -v(r)/r
              multiplying f''(T) T'(r), forcing T = const wherever v*f''(T) != 0; asymptotic
              flatness selects T == 0 (stealth Schwarzschild; cannot regulate r = 0).

  P21B: Complete Nonlinear Born-Infeld f(T) Interiors (cap vs. soft) & Flat-Slice PG
        Positive-Definite Strain Control -- Both Static Branches Are Horizonless
        and End in Naked Curvature Singularities:
        (1) Exact weak-field 1PN/2PN immunity & leading deflection theorem for f(T) = T + eps T^2:
            - Exact symbolic reduction of L = A*B*r^2*f(T_stat) to EL_A, EL_B AND globally regular
              Born-Infeld variables (h = w/(1 - w), j = sqrt(1 + 2*k*T)/(1 - w) - 1, where
              k = -1/lam for cap and k = +1/lam for soft):
                j^2 - h^2 = 4*k/r^2,   dr/dj = r*(h + j)/((1 + j)*(1 + j + h)),   dlnA/dj = 1/(h*(1 + j)).
            - At fixed ADM mass M = 1 (u = 1/r), exact ZERO metric shift at u^1..u^4 (1PN & 2PN
              identically untouched); exact O(u^5..u^7) shifts:
                delta(-g_tt)/eps = (8/5) u^5 + (58/15) u^6 + (54/7) u^7,
                delta(g_rr)/eps  = -8 u^5 - (222/5) u^6 - (2474/15) u^7;
              exact leading light-deflection shift delta_alpha / (eps M^3 / b^5) = -128/15,
              cross-checked numerically via centered cancellation-free GL to < 1e-9.
        (2) Globally regular RK4 integration of BOTH Born-Infeld branches (M = 1, lam*M^2 in {100, 10, 1}),
            with normalized trajectory-level raw Euler-Lagrange residuals (< 1e-4 over uniform interior
            sampling windows: 0.05 < r < 35 & 1 + j > 0.05 on cap; 0.05 < h < 5 & -0.85 < h < -0.05 on soft)
            and independent scipy DOP853 validator cross-checks from r_out = 60 M:
            - cap branch f_-(T) = lam*(1 - sqrt(1 - 2T/lam)) (k = -1/lam, f'' > 0):
              * Shifts the photon-sphere critical impact parameter b_crit downward (-0.016%,
                -0.161%, -1.771%; reported strictly as critical impact parameter since no horizon forms).
              * The G_T = 0 point (j = 0) is a REGULAR point of the ODE (not a physical barrier!).
                Integrating smoothly in s = -ln(1 + j) past j = 0 all the way to r -> 0+ shows:
                NO event horizon ever forms (B(r) stays strictly finite and approaches B -> 1;
                lapse stays strictly positive A(0+) > 0, exponentially redshifted at large lam:
                ~2.19e-45, ~4.77e-6, ~0.0728 for lam = 100, 10, 1); the Born-Infeld torsion ceiling
                T -> lam/2 IS reached at finite proper distance dl from j = 0 (3.95, 3.67, 2.50 M),
                YET the center r -> 0+ is STILL a softened NAKED CURVATURE SINGULARITY with exact
                symbolic asymptotic Kretschmann scalar lim_{r->0+} (K * r^2 / lam) == 8 (softer than
                GR's 48 M^2/r^6, yet singular and unhidden by any horizon!).
            - soft branch f_+(T) = lam*(sqrt(1 + 2T/lam) - 1) (k = +1/lam, f'' < 0):
              * Shifts the photon-sphere critical impact parameter b_crit upward (+0.016%, +0.158%,
                +1.472%).
              * Integrating smoothly in h across h = 0 (w = 1/B = 0, dP_A/dw == 0 identically)
                reveals a horizonless finite-curvature throat (r_th > 2M, A(r_th) > 0.04, finite K_th),
                followed at finite proper distance Delta_l (0.136, 0.243, 0.244 M as h -> -1) by a
                finite-radius NAKED CURVATURE SINGULARITY (r -> r_sing > r_th, w -> -oo, T -> +oo,
                K -> +oo while lapse stays strictly positive A_sing ~ 0.0048, 0.0403, 0.2033 > 0!).
        (3) Flat-slice PG positive-definite strain ceiling control L = T_PG + c4 (v^2_tor)^2:
            - SymPy proves r^2 T_PG = 2 d/dr(r v^2) drops out of EL_v as a pure boundary term,
              leaving EL_v = -12 c4 (r v' + 2 v)^2 (r^2 v'' + 2 r v' - 2 v) / r^2 = 0, which is
              incompatible with asymptotic v = sqrt(2M/r).

  P21C: KILL-FIRST 16-COMPONENT ON-SHELL STABILITY WALL & SURVIVING LOCAL-LORENTZ CEILINGS:
        (1) Exact + gravitational-wave kinetic calibration (SymPy):
            - On e = diag(1, 1+h, 1-h, 1), T_TEGR = 2*(-h_t^2 + h_z^2) + O(h^3), fixing the
              physical positive-kinetic action sign to L_phys = -e f(T)/(16 pi G) for f_T(0) = 1.
        (2) Exact ALL-TERMS on-shell constrained local-Lorentz action & FULL 16-component coupled
            metric + Lorentz high-k eikonal instability proof (SymPy):
            - Keeping the complete second-order local-Lorentz expansion on ANY on-shell static
              background (A(r), B(r)), including BOTH (1/2) e f_TT (delta_1 T)^2 AND the previously
              omitted symplectic term f_T delta_2(e T) =IBP= -2 f_TT T_0'(r) e delta_2(T^r),
              yields an exact Hermitian 6x6 Fourier operator whose Block 1 (bx, by, txy) determinant is
                det(B1) = -4 A B (T_0')^2 * (A C_perp k_perp^2 + C_t Omega^2)^2,
              where C_t = -4(B - 1)/(r A B), C_perp = -2(r A' - (B - 1) A)/(r A B).
            - In the FULL 17x17 consistent-order Douglis-Nirenberg eikonal symbol (scaling H = tilde_H/k,
              Omega = O(1), and auxiliary torsion scalar psi = delta_1 T = O(1) so ALL 10 symmetric rows
              INCLUDING the O(k) symmetric stress source 2*f_TT*T_0'*delta_1(S_{(rho nu)}^r)[Omega] and
              induced metric response f_T*delta_G[tilde_H], all 6 antisymmetric rows, and the O(k) scalar
              constraint delta_1 T[Omega] = 0 enter homogeneously at the exact same O(k^1) order!):
              * Exact identity S^{(0)}_{11}^mu == 0 => delta G_{11}[H] = O(k^1).
              * Exact all-3D identity k_0 dS_{[01]}^r + A^2 k_y dS_{[12]}^r + A^2 k_z dS_{[13]}^r
                == (i A^2 / (4 B^2)) delta G_{11}[H] identically across all 16 modes (H, Omega).
              * Evaluated on TWO EXACT ON-SHELL BORN-INFELD RATIONAL BACKGROUND JETS (h = 4, r = 5, A = 1;
                cap j = 3 with k = -175/4, f_T = 5/4, f_TT = 21875/256; soft j = 5 with k = +225/4,
                f_T = 5/6, f_TT = -3125/96; EL_A = EL_B = 0 identically) at generic 3D (k_x=3, k_y=4, k_z=5):
                the 17x17 consistent-order symbol has generic rank 12 (with 4 exact diffeomorphism null
                modes on tilde_H), drops rank by 2 (12 -> 10) on the exact GR lightcone
                k_0^2 = A^2 (k_x^2/B^2 + k_y^2 + k_z^2), AND drops rank by 2 (12 -> 10) at the purely
                imaginary elliptic root k_0 = +/- i A k_perp / sqrt(2*(h + j)) for BOTH on-shell BI
                branches. The elliptic kernel contains two distinct polarizations: (i) a psi = 0
                polarization (bx = (k_0/A) Phi, txy = k_y Phi, txz = k_z Phi) whose Lorentz symmetric
                source delta_1(S_{(rho nu)}^r)[Omega] is independently conserved and excites nonzero
                O(k) torsion delta T^a_{mu nu} (under Omega = O(1)), and (ii) a psi = 1 polarization
                whose combined symmetric source T_0' delta_1(S_{(rho nu)}^r)[Omega] + i k_mu S^{(0)}_{(rho nu)}^mu psi
                is conserved as a whole (while the two terms individually have opposite nonzero divergences)!
            - On BOTH actual on-shell Born-Infeld backgrounds (cap AND soft), exact algebra proves
                c_perp^2(j, h) == -1 / (2*(h + j)) < 0 EVERYWHERE
              (since h = sqrt(j^2 + 4/(lam r^2)) > |j| on cap and j = sqrt(h^2 + 4/(lam r^2)) > |h|
              on soft => h + j > 0 everywhere!), killing BOTH static BI f(T) branches by an
              exponential short-wavelength elliptic (Hadamard / gradient) instability
              ~ exp(+A k_perp t / sqrt(2*(h + j))) independent of the sign of f''!
            - In the weak-field limit, C_t^2 = 16 M^2 / r^4 + O(M^3/r^5) -> 0 (vanishing kinetic
              coefficient; fixing a strong-coupling scale requires higher-order interaction terms).
            - On Tilted-Grain PG stealth Schwarzschild (T_0 == 0, T_0' == 0), the T_0' delta S
              symplectic term vanishes identically and delta_1 T[omega] has ZERO d_t omega terms.
        (3) Surviving local-Lorentz-invariant strong-field ceilings & exact physical proper-time
            classification of EiBI endpoints (exact SymPy):
            - Restoring B_div into R_eff = -T + B_div restores exact local Lorentz invariance
              (omega^T eta + eta omega == 0 => delta_1 g == 0 => zero awakened Lorentz modes).
            - First-principles 4x4 Eddington-inspired Born-Infeld (EiBI) Palatini-tetrad ceiling
              (S = (1/(8 pi G kap)) int [sqrt(-det(g + kap R(Gamma))) - sqrt(-g)] d^4x + S_m[g]):
              * Exact vacuum GR reduction (T^{mu nu} = 0 => q = g => exact Schwarzschild, including
                its vacuum central singularity, with 0 extra propagating DOFs).
              * Exact low-density GR Friedmann limit H^2 = (8 pi G / 3) rho + O(kap rho^2).
              * Exact physical proper-time classification of high-density endpoints (x = 8 pi G kap rho):
                - kap < 0 (x = -1, rho_max = 1/(8 pi G |kap|)): SIMPLE zero kap*H^2 = -(2/3)(1+x)
                  (radiation) and -(8/9)(1+x) (dust) => H ~ sqrt(1+x) => exact FINITE physical
                  proper-time bounce for BOTH radiation and dust (auxiliary metric q degenerates there).
                - kap > 0 (x = +3, radiation): DOUBLE zero kap*H^2 = +(1/54)(3 - x)^2 + O((3-x)^3)
                  => H ~ (3 - x) => INFINITE physical proper time (asymptotic loitering state, NOT
                  a finite-time bounce!).

Scope / Open items explicitly outside Probe 21:
  - Spherical symmetry, high-k eikonal 16-component linear perturbation analysis on static on-shell
    backgrounds, and homogeneous isotropic collapsing cores (full rotating Kerr tetrads, nonlinear
    3+1D coupled matter+EiBI collapse, higher-order strong-coupling scale computation, spin-1/2
    axial-torsion Item 3, and cosmological-constant Item 4 remain open).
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
import scipy.integrate as spi
import sympy as sp

SCRIPT_PATH = pathlib.Path(__file__).resolve()
RESULTS_DIR = SCRIPT_PATH.parent.parent / "results"
JSON_OUT = RESULTS_DIR / "probe21_3d_teleparallel_strongfield_ceiling_results.json"
STDOUT_OUT = RESULTS_DIR / "probe21_3d_teleparallel_strongfield_ceiling_stdout.txt"

HEX_CHARS = frozenset("0123456789abcdef")
M_UNIT = 1.0
B_CRIT_GR = 3.0 * math.sqrt(3.0)
TWO_PN_GR = 15.0 * math.pi / 4.0
DEFLECTION_BI_COEFF = -128.0 / 15.0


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


# =============================================================================
# Shared Symbolic Geometry & Globally Regular Born-Infeld Solvers
# =============================================================================

def _torsion_package(e_mat: sp.Matrix, coords: Tuple[sp.Symbol, ...]) -> Dict[str, Any]:
    eta = sp.diag(-1, 1, 1, 1)
    e_inv = sp.simplify(e_mat.inv())
    g = sp.simplify(e_mat.T * eta * e_mat)
    g_inv = sp.simplify(g.inv())
    T_a = [
        [
            [sp.simplify(sp.diff(e_mat[a, nu], coords[mu]) - sp.diff(e_mat[a, mu], coords[nu])) for nu in range(4)]
            for mu in range(4)
        ]
        for a in range(4)
    ]
    T_up = [
        [
            [sp.simplify(sum(e_inv[rho, a] * T_a[a][mu][nu] for a in range(4))) for nu in range(4)]
            for mu in range(4)
        ]
        for rho in range(4)
    ]
    T_dn = [
        [
            [sp.simplify(sum(g[rho, sig] * T_up[sig][mu][nu] for sig in range(4))) for nu in range(4)]
            for mu in range(4)
        ]
        for rho in range(4)
    ]
    T_uuu = [
        [
            [
                sp.simplify(
                    sum(g_inv[mu, m] * g_inv[nu, n] * T_up[rho][m][n] for m in range(4) for n in range(4))
                )
                for nu in range(4)
            ]
            for mu in range(4)
        ]
        for rho in range(4)
    ]
    T_vec = [sp.simplify(sum(T_up[rho][rho][mu] for rho in range(4))) for mu in range(4)]
    I1 = sp.simplify(sum(T_uuu[a][b][c] * T_dn[a][b][c] for a in range(4) for b in range(4) for c in range(4)))
    I2 = sp.simplify(sum(T_uuu[a][b][c] * T_dn[b][a][c] for a in range(4) for b in range(4) for c in range(4)))
    I3 = sp.simplify(sum(g_inv[m, n] * T_vec[m] * T_vec[n] for m in range(4) for n in range(4)))
    v2 = sp.simplify(I3)
    t2 = sp.simplify(sp.Rational(1, 2) * (I1 + I2) - sp.Rational(1, 2) * I3)
    a2 = sp.simplify(-sp.Rational(1, 18) * (I1 - 2 * I2))
    T_tegr = sp.simplify(sp.Rational(1, 4) * I1 + sp.Rational(1, 2) * I2 - I3)
    return {
        "g": g,
        "g_inv": g_inv,
        "T_dn": T_dn,
        "T_vec": T_vec,
        "T_tegr": T_tegr,
        "t2": t2,
        "v2": v2,
        "a2": a2,
    }


def _antisym_fT_radial_components(pkg: Dict[str, Any]) -> List[Tuple[int, int, Any]]:
    g = pkg["g"]
    g_inv = pkg["g_inv"]
    T_dn = pkg["T_dn"]
    T_vec = pkg["T_vec"]

    def S_dn(a: int, b: int, c: int) -> Any:
        return (
            sp.Rational(1, 4) * (T_dn[a][b][c] + T_dn[b][a][c] - T_dn[c][a][b])
            + sp.Rational(1, 2) * (g[a, c] * T_vec[b] - g[a, b] * T_vec[c])
        )

    nonzero: List[Tuple[int, int, Any]] = []
    for rho in range(4):
        for mu in range(rho + 1, 4):
            s_rm = sp.simplify(sum(g_inv[1, c] * S_dn(rho, mu, c) for c in range(4)))
            s_mr = sp.simplify(sum(g_inv[1, c] * S_dn(mu, rho, c) for c in range(4)))
            diff = sp.simplify(s_rm - s_mr)
            if diff != 0:
                nonzero.append((rho, mu, diff))
    return nonzero


def _schwarzschild_null_deflection(b_val: float, n_gl: int = 96) -> float:
    """Cancellation-free rationalized Gauss-Legendre Schwarzschild null deflection for M = 1."""
    rm = b_val - 1.0 - 1.5 / b_val
    for _ in range(18):
        fv = rm ** 3 - (b_val ** 2) * rm + 2.0 * (b_val ** 2)
        fpv = 3.0 * (rm ** 2) - (b_val ** 2)
        rm -= fv / fpv
    xi, wi = np.polynomial.legendre.leggauss(n_gl)
    s = 0.5 * (xi + 1.0)
    w = 0.5 * wi
    u = 1.0 - s * s
    a = np.sqrt(1.0 + u)
    d = np.sqrt((1.0 + u) - (2.0 / rm) * (1.0 + u + u * u))
    integrand = (8.0 / rm) * (1.0 + u + u * u) / (d * a * (d + a))
    return float(np.sum(w * integrand))


def _numerical_bi_pert_deflection_coeff(eps_test: float = 5.0e-6, n_gl: int = 96) -> float:
    """Centered cancellation-free Gauss-Legendre deflection slope for ds^2 = -(1 + 8/5 eps u^5)dt^2 + (1 - 8 eps u^5)dr^2 + r^2 dphi^2."""
    xi, wi = np.polynomial.legendre.leggauss(n_gl)
    th_g = 0.25 * math.pi * (xi + 1.0)
    w_g = 0.25 * math.pi * wi
    s = np.sin(th_g)
    s5 = s ** 5
    q_poly = (1.0 + s + s ** 2 + s ** 3 + s ** 4) / (1.0 + s)

    def _dphi(ep: float) -> float:
        ea = (8.0 / 5.0) * ep
        eb = -8.0 * ep
        denom = np.sqrt(1.0 + ea * q_poly / (1.0 + ea * s5))
        return float(np.sum(w_g * 2.0 * (np.sqrt(1.0 + eb * s5) / denom - 1.0)))

    return (_dphi(+eps_test) - _dphi(-eps_test)) / (2.0 * eps_test)


def _bi_kretschmann_exact(r_v: float, j_v: float, h_v: float) -> float:
    """Exact orthonormal Kretschmann scalar K(r, j, h) derived symbolically in P21B from (dr/dj, dlnA/dj)."""
    hp1 = h_v + 1.0
    hpj = h_v + j_v
    r2 = r_v * r_v
    R2323 = (2.0 * h_v + 1.0) / (r2 * hp1 * hp1)
    R1212 = (
        h_v ** 3 + h_v * h_v * j_v - 2.0 * h_v * j_v * j_v - h_v * j_v
        - 2.0 * j_v ** 3 - 2.0 * j_v * j_v - j_v
    ) / (r2 * (hp1 ** 3) * hpj)
    R0202 = -h_v * (hpj + 1.0) / (r2 * hp1 * hp1 * hpj)
    R0101 = -(
        h_v ** 3 - 2.0 * h_v * h_v * j_v * j_v - 2.0 * h_v * h_v * j_v + 2.0 * h_v * h_v
        - 4.0 * h_v * j_v ** 3 - 7.0 * h_v * j_v * j_v - 2.0 * h_v * j_v + h_v
        - 2.0 * j_v ** 4 - 4.0 * j_v ** 3 - 4.0 * j_v * j_v - j_v
    ) / (r2 * (hp1 ** 3) * hpj * hpj)
    return 4.0 * (R0101 * R0101 + 2.0 * R0202 * R0202 + 2.0 * R1212 * R1212 + R2323 * R2323)


def _trajectory_raw_el_residual(traj: List[Tuple[float, float, float, float]], k_val: float) -> float:
    """
    Independently verify that an integrated trajectory [(u_i, r_i, lnA_i, w_i), ...] solves
    the raw static f(T) Euler-Lagrange equations EL_B = 0 and EL_A = 0 directly in (r, A, w=1/B)
    using 4th-order 5-point uniform-step differentiation on the parameter u (ZERO reliance on
    the (j, h) ODE formulas!).
    """
    if len(traj) < 9:
        return 1.0

    pts: List[Tuple[float, float, float, float, float, float, float, float, float]] = []
    for i in range(2, len(traj) - 2):
        us = [traj[i + m][0] for m in (-2, -1, 0, 1, 2)]
        du = us[1] - us[0]
        if abs(du) < 1.0e-12 or any(abs((us[m + 1] - us[m]) - du) > 1.0e-9 * abs(du) for m in range(4)):
            continue
        rs = [traj[i + m][1] for m in (-2, -1, 0, 1, 2)]
        las = [traj[i + m][2] for m in (-2, -1, 0, 1, 2)]
        dr_du = (rs[0] - 8.0 * rs[1] + 8.0 * rs[3] - rs[4]) / (12.0 * du)
        dla_du = (las[0] - 8.0 * las[1] + 8.0 * las[3] - las[4]) / (12.0 * du)
        if abs(dr_du) < 1.0e-5:
            continue
        r1, w1 = traj[i][1], traj[i][3]
        a_s = dla_du / dr_du
        T_v = 2.0 * (1.0 - w1) * (2.0 * r1 * w1 * a_s - (1.0 - w1)) / (r1 * r1)
        arg = 1.0 + 2.0 * k_val * T_v
        if arg <= 1.0e-5:
            continue
        sq = math.sqrt(arg)
        f_v = (sq - 1.0) / k_val
        fT = 1.0 / sq
        P_A = 4.0 * r1 * (1.0 - w1) * fT
        pts.append((traj[i][0], r1, w1, a_s, T_v, f_v, fT, P_A, dr_du))

    if len(pts) < 10:
        return 1.0

    checked = 0
    max_res = 0.0
    for i in range(2, len(pts) - 2):
        us = [pts[i + m][0] for m in (-2, -1, 0, 1, 2)]
        du = us[1] - us[0]
        if abs(du) < 1.0e-12 or any(abs((us[m + 1] - us[m]) - du) > 1.0e-9 * abs(du) for m in range(4)):
            continue
        _, r1, w1, a1, T1, f1, fT1, _, dr_du = pts[i]
        elB_raw = abs(f1 - fT1 * (((1.0 - 2.0 * w1) / (1.0 - w1)) * T1 + 2.0 * (1.0 - w1) / (r1 * r1)))
        elB_sc = max(abs(f1), abs(fT1 * T1), 2.0 * abs(fT1 * (1.0 - w1) / (r1 * r1)), 1.0)
        Ps = [pts[i + m][7] for m in (-2, -1, 0, 1, 2)]
        dPA_dr = ((Ps[0] - 8.0 * Ps[1] + 8.0 * Ps[3] - Ps[4]) / (12.0 * du)) / dr_du
        rhs_A = -4.0 * fT1 * (r1 * w1 * a1 - (1.0 - w1))
        elA_raw = abs(dPA_dr - rhs_A)
        elA_sc = max(abs(dPA_dr), abs(rhs_A), 1.0)
        max_res = max(max_res, elB_raw / elB_sc, elA_raw / elA_sc)
        checked += 1
    if checked < 10:
        return 1.0
    return float(max_res)


def _solve_bi_static_cap_rk4(lam_val: float, r_out: float = 40.0, r_stop: float = 1.0e-5) -> Dict[str, float]:
    """
    Globally regular RK4 integration of the Born-Infeld cap branch
      f_-(T) = lam*(1 - sqrt(1 - 2*T/lam))  (k = -1/lam)
    in the regular coordinate s = -ln(1 + j), continuing smoothly PAST the regular turning
    point j = 0 (s = 0) all the way to r = r_stop -> 0+.
    """
    k_val = -1.0 / lam_val
    u0 = 1.0 / r_out
    eps_bi = 1.0 / (2.0 * lam_val)
    A_init = math.sqrt(1.0 - 2.0 * u0) + eps_bi * (0.8 * (u0 ** 5) + (41.0 / 15.0) * (u0 ** 6))
    B_init = 1.0 / math.sqrt(1.0 - 2.0 * u0) + eps_bi * (-4.0 * (u0 ** 5) - (91.0 / 5.0) * (u0 ** 6))
    w0 = 1.0 / B_init
    h0 = w0 / (1.0 - w0)
    j0 = math.sqrt(h0 * h0 - 4.0 / (lam_val * r_out * r_out))

    sc = -math.log(1.0 + j0)
    rc = r_out
    lnAc = math.log(A_init)
    lc = 0.0

    def rhs_s(sv: float, rv: float) -> Tuple[float, float, float, float, float, float]:
        opj = math.exp(-sv)
        jv = opj - 1.0
        hv = math.sqrt(jv * jv + 4.0 / (lam_val * rv * rv))
        dr = -rv * (hv + jv) / (opj + hv)
        da = -1.0 / hv
        dl = -((1.0 + hv) / hv) * dr
        return dr, da, dl, jv, hv, opj

    r_hist = [rc]
    b_hist = [rc / math.exp(lnAc)]
    j0_info: Dict[str, float] = {}
    reached_r_stop = False
    el_traj: List[Tuple[float, float, float, float]] = []
    max_cperp2 = -1.0e9

    for _ in range(300000):
        dr1, da1, dl1, j1, h1, opj1 = rhs_s(sc, rc)
        max_cperp2 = max(max_cperp2, -1.0 / (2.0 * (h1 + j1)))
        if 0.05 < rc < 35.0 and opj1 > 0.05:
            el_traj.append((sc, rc, lnAc, h1 / (1.0 + h1)))
        ds = 0.005 if sc < 3.0 else 0.01
        if sc < 0.0 and sc + ds > 0.0:
            ds = -sc
        if rc + ds * dr1 < r_stop and dr1 < 0.0:
            ds = max(1.0e-12, (r_stop - rc) / dr1)
        dr2, da2, dl2, _, _, _ = rhs_s(sc + 0.5 * ds, rc + 0.5 * ds * dr1)
        dr3, da3, dl3, _, _, _ = rhs_s(sc + 0.5 * ds, rc + 0.5 * ds * dr2)
        dr4, da4, dl4, _, _, _ = rhs_s(sc + ds, rc + ds * dr3)
        rc_new = rc + (ds / 6.0) * (dr1 + 2.0 * dr2 + 2.0 * dr3 + dr4)
        lnAc_new = lnAc + (ds / 6.0) * (da1 + 2.0 * da2 + 2.0 * da3 + da4)
        lc_new = lc + (ds / 6.0) * (dl1 + 2.0 * dl2 + 2.0 * dl3 + dl4)
        sc_new = sc + ds

        if rc_new <= r_stop:
            frac = (rc - r_stop) / max(rc - rc_new, 1.0e-30)
            sc = sc + frac * ds
            rc = r_stop
            lnAc = lnAc + frac * (lnAc_new - lnAc)
            lc = lc + frac * (lc_new - lc)
            reached_r_stop = True
            break

        rc, lnAc, lc, sc = rc_new, lnAc_new, lc_new, sc_new
        if sc <= 0.0:
            r_hist.append(rc)
            b_hist.append(rc / math.exp(lnAc))
        if abs(sc) < 1.0e-12 and not j0_info:
            h_j0 = math.sqrt(4.0 / (lam_val * rc * rc))
            j0_info = {
                "r_at_j0": float(rc),
                "A_at_j0": float(math.exp(lnAc)),
                "B_at_j0": float(1.0 + 1.0 / h_j0),
                "T_over_lam_at_j0": float(0.5 * (1.0 - 1.0 / ((1.0 + h_j0) ** 2))),
                "l_at_j0": float(lc),
            }

    if not j0_info or not reached_r_stop or rc != r_stop:
        raise RuntimeError(f"cap RK4 integration did not cross r_stop={r_stop} for lam={lam_val}")

    opj_end = math.exp(-sc)
    j_end = opj_end - 1.0
    h_end = math.sqrt(j_end * j_end + 4.0 / (lam_val * rc * rc))
    sq_end = opj_end / (1.0 + h_end)
    T_end_over_lam = 0.5 * (1.0 - sq_end * sq_end)
    K_end = _bi_kretschmann_exact(rc, j_end, h_end)
    max_el_res = _trajectory_raw_el_residual(el_traj, k_val)
    max_cperp2 = max(max_cperp2, -1.0 / (2.0 * (h_end + j_end)))

    idx_m = int(np.argmin(b_hist))
    i0 = max(0, idx_m - 1)
    i2 = min(len(r_hist) - 1, idx_m + 1)
    if i2 - i0 == 2:
        p = np.polyfit(np.array(r_hist[i0:i2 + 1]), np.array(b_hist[i0:i2 + 1]), 2)
        r_ph = float(-p[1] / (2.0 * p[0]))
        b_crit = float(p[0] * r_ph * r_ph + p[1] * r_ph + p[2])
    else:
        r_ph = float(r_hist[idx_m])
        b_crit = float(b_hist[idx_m])

    return {
        "lam": float(lam_val),
        "r_ph": float(r_ph),
        "b_crit": float(b_crit),
        "b_crit_rel_shift": float((b_crit - B_CRIT_GR) / B_CRIT_GR),
        "r_at_j0": j0_info["r_at_j0"],
        "A_at_j0": j0_info["A_at_j0"],
        "B_at_j0": j0_info["B_at_j0"],
        "T_over_lam_at_j0": j0_info["T_over_lam_at_j0"],
        "r_terminal": float(rc),
        "dl_j0_to_r1e5": float(lc - j0_info["l_at_j0"]),
        "A_at_r1e5": float(math.exp(lnAc)),
        "B_at_r1e5": float(1.0 + 1.0 / h_end),
        "T_over_lam_at_r1e5": float(T_end_over_lam),
        "one_minus_2T_over_lam_at_r1e5": float(sq_end * sq_end),
        "K_r2_over_lam_at_r1e5": float(K_end * rc * rc / lam_val),
        "max_cperp2_along_profile": float(max_cperp2),
        "max_normalized_el_residual": float(max_el_res),
    }


def _solve_bi_static_soft_rk4(lam_val: float, r_out: float = 40.0) -> Dict[str, float]:
    """
    Globally regular RK4 integration of the Born-Infeld soft branch
      f_+(T) = lam*(sqrt(1 + 2*T/lam) - 1)  (k = +1/lam)
    directly in the regular variable h = w/(1 - w) from h_out smoothly ACROSS the horizonless
    throat h = 0 (w = 0) to h = -40/41 (w = -40) and h = -0.9999 (approaching h -> -1, w -> -oo).
    """
    k_val = 1.0 / lam_val
    u0 = 1.0 / r_out
    eps_bi = -1.0 / (2.0 * lam_val)
    A_init = math.sqrt(1.0 - 2.0 * u0) + eps_bi * (0.8 * (u0 ** 5) + (41.0 / 15.0) * (u0 ** 6))
    B_init = 1.0 / math.sqrt(1.0 - 2.0 * u0) + eps_bi * (-4.0 * (u0 ** 5) - (91.0 / 5.0) * (u0 ** 6))
    w0 = 1.0 / B_init
    h0 = w0 / (1.0 - w0)

    hc = h0
    rc = r_out
    lnAc = math.log(A_init)
    lc = 0.0

    def rhs_h(hv: float, rv: float) -> Tuple[float, float, float, float]:
        jv = math.sqrt(hv * hv + 4.0 / (lam_val * rv * rv))
        den = jv * (1.0 + jv) * (1.0 + jv + hv) + (jv - hv) * ((jv + hv) ** 2)
        dr = rv * hv * (jv + hv) / den
        da = (1.0 + jv + hv) / den
        dl = -rv * (1.0 + hv) * (jv + hv) / den
        return dr, da, dl, jv

    r_hist = [rc]
    b_hist = [rc / math.exp(lnAc)]
    throat_info: Dict[str, float] = {}
    w40_info: Dict[str, float] = {}
    reached_end = False
    h_w40 = -40.0 / 41.0
    h_end = -0.9999
    el_traj_ext: List[Tuple[float, float, float, float]] = []
    el_traj_int: List[Tuple[float, float, float, float]] = []
    max_cperp2 = -1.0e9

    for _ in range(300000):
        dr1, da1, dl1, j1 = rhs_h(hc, rc)
        max_cperp2 = max(max_cperp2, -1.0 / (2.0 * (hc + j1)))
        if 0.05 < hc < 5.0 and rc < 35.0:
            el_traj_ext.append((hc, rc, lnAc, hc / (1.0 + hc)))
        elif -0.85 < hc < -0.05:
            el_traj_int.append((hc, rc, lnAc, hc / (1.0 + hc)))
        if hc >= 5.0:
            dh = -0.02
        elif hc >= -0.85:
            dh = -0.002
        else:
            dh = -min(0.001, 0.02 * (1.0 + hc))
        if hc > 0.0 and hc + dh < 0.0:
            dh = -hc
        elif hc > h_w40 and hc + dh < h_w40:
            dh = h_w40 - hc
        elif hc > h_end and hc + dh < h_end:
            dh = h_end - hc

        dr2, da2, dl2, _ = rhs_h(hc + 0.5 * dh, rc + 0.5 * dh * dr1)
        dr3, da3, dl3, _ = rhs_h(hc + 0.5 * dh, rc + 0.5 * dh * dr2)
        dr4, da4, dl4, _ = rhs_h(hc + dh, rc + dh * dr3)
        rc += (dh / 6.0) * (dr1 + 2.0 * dr2 + 2.0 * dr3 + dr4)
        lnAc += (dh / 6.0) * (da1 + 2.0 * da2 + 2.0 * da3 + da4)
        lc += (dh / 6.0) * (dl1 + 2.0 * dl2 + 2.0 * dl3 + dl4)
        hc += dh

        if hc >= 0.0:
            r_hist.append(rc)
            b_hist.append(rc / math.exp(lnAc))
        if abs(hc) < 1.0e-12 and not throat_info:
            j_th = math.sqrt(4.0 / (lam_val * rc * rc))
            T_th_over_lam = 0.5 * (((1.0 + j_th) ** 2) - 1.0)
            K_th = _bi_kretschmann_exact(rc, j_th, 0.0)
            max_cperp2 = max(max_cperp2, -1.0 / (2.0 * j_th))
            throat_info = {
                "l_throat": float(lc),
                "r_throat": float(rc),
                "A_at_throat": float(math.exp(lnAc)),
                "T_over_lam_at_throat": float(T_th_over_lam),
                "K_at_throat": float(K_th),
            }
        if abs(hc - h_w40) < 1.0e-12 and not w40_info:
            j_40 = math.sqrt(hc * hc + 4.0 / (lam_val * rc * rc))
            sq_40 = (1.0 + j_40) / (1.0 + hc)
            w40_info = {
                "delta_l_to_w_minus40": float(lc - throat_info["l_throat"]),
                "r_at_w_minus40": float(rc),
                "A_at_w_minus40": float(math.exp(lnAc)),
                "T_over_lam_at_w_minus40": float(0.5 * (sq_40 * sq_40 - 1.0)),
                "K_at_w_minus40": float(_bi_kretschmann_exact(rc, j_40, hc)),
            }
        if abs(hc - h_end) < 1.0e-12:
            reached_end = True
            break

    if not throat_info or not w40_info or not reached_end:
        raise RuntimeError(f"soft RK4 integration did not reach throat + terminal h={h_end} for lam={lam_val}")

    j_e = math.sqrt(hc * hc + 4.0 / (lam_val * rc * rc))
    K_end = _bi_kretschmann_exact(rc, j_e, hc)
    max_el_res = max(
        _trajectory_raw_el_residual(el_traj_ext, k_val),
        _trajectory_raw_el_residual(el_traj_int, k_val),
    )
    max_cperp2 = max(max_cperp2, -1.0 / (2.0 * (hc + j_e)))

    idx_m = int(np.argmin(b_hist))
    i0 = max(0, idx_m - 1)
    i2 = min(len(r_hist) - 1, idx_m + 1)
    if i2 - i0 == 2:
        p = np.polyfit(np.array(r_hist[i0:i2 + 1]), np.array(b_hist[i0:i2 + 1]), 2)
        r_ph = float(-p[1] / (2.0 * p[0]))
        b_crit = float(p[0] * r_ph * r_ph + p[1] * r_ph + p[2])
    else:
        r_ph = float(r_hist[idx_m])
        b_crit = float(b_hist[idx_m])

    return {
        "lam": float(lam_val),
        "r_ph": float(r_ph),
        "b_crit": float(b_crit),
        "b_crit_rel_shift": float((b_crit - B_CRIT_GR) / B_CRIT_GR),
        **throat_info,
        **w40_info,
        "delta_l_to_h_m0p9999": float(lc - throat_info["l_throat"]),
        "r_at_h_m0p9999": float(rc),
        "A_at_h_m0p9999": float(math.exp(lnAc)),
        "K_at_h_m0p9999": float(K_end),
        "max_cperp2_along_profile": float(max_cperp2),
        "max_normalized_el_residual": float(max_el_res),
    }


# =============================================================================
# P21A: Horizon Dichotomy, Antisymmetric Grain-Torque Lock, & TEGR Calibration
# =============================================================================

def run_p21a_horizon_dichotomy_and_torque_lock() -> Dict[str, Any]:
    r, M, th, ph = sp.symbols("r M th ph", real=True, positive=True)
    coords = (sp.Symbol("t"), r, th, ph)
    A = sp.Function("A")(r)
    B = sp.Function("B")(r)
    v = sp.Function("v")(r)

    e_diag = sp.diag(A, B, r, r * sp.sin(th))
    e_stat = sp.Matrix([
        [A, 0, 0, 0],
        [0, B * sp.sin(th) * sp.cos(ph), r * sp.cos(th) * sp.cos(ph), -r * sp.sin(th) * sp.sin(ph)],
        [0, B * sp.sin(th) * sp.sin(ph), r * sp.cos(th) * sp.sin(ph), r * sp.sin(th) * sp.cos(ph)],
        [0, B * sp.cos(th), -r * sp.sin(th), 0],
    ])
    e_pgg = sp.Matrix([
        [A, 0, 0, 0],
        [v * sp.sin(th) * sp.cos(ph), B * sp.sin(th) * sp.cos(ph), r * sp.cos(th) * sp.cos(ph), -r * sp.sin(th) * sp.sin(ph)],
        [v * sp.sin(th) * sp.sin(ph), B * sp.sin(th) * sp.sin(ph), r * sp.cos(th) * sp.sin(ph), r * sp.sin(th) * sp.cos(ph)],
        [v * sp.cos(th), B * sp.cos(th), -r * sp.sin(th), 0],
    ])

    pkg_diag = _torsion_package(e_diag, coords)
    pkg_stat = _torsion_package(e_stat, coords)
    pkg_pgg = _torsion_package(e_pgg, coords)

    # 1. Exact pure-TEGR calibration on BOTH static and PG Schwarzschild + R_GR == -T + B_div
    T_stat_gen = pkg_stat["T_tegr"]
    L_stat_tegr = A * B * (r ** 2) * T_stat_gen
    sub_s = {A: sp.sqrt(1 - 2 * M / r), B: 1 / sp.sqrt(1 - 2 * M / r)}
    tegr_stat_el_zero = bool(
        sp.simplify((sp.diff(L_stat_tegr, A) - sp.diff(sp.diff(L_stat_tegr, sp.diff(A, r)), r)).subs(sub_s).doit()) == 0
        and sp.simplify(sp.diff(L_stat_tegr, B).subs(sub_s).doit()) == 0
    )

    T_pgg_gen = pkg_pgg["T_tegr"]
    L_pgg_tegr = A * B * (r ** 2) * T_pgg_gen
    sub_pg = {A: sp.Integer(1), B: sp.Integer(1), v: sp.sqrt(2 * M / r)}
    tegr_pg_el_zero = bool(
        all(
            sp.simplify((sp.diff(L_pgg_tegr, var) - sp.diff(sp.diff(L_pgg_tegr, sp.diff(var, r)), r)).subs(sub_pg).doit()) == 0
            for var in (A, B, v)
        )
    )

    det_e = A * B * (r ** 2) * sp.sin(th)
    T_up_r = sp.simplify(pkg_stat["g_inv"][1, 1] * pkg_stat["T_vec"][1])
    B_div_stat = sp.simplify((2 / det_e) * sp.diff(det_e * T_up_r, r))
    R_gr = sp.simplify(
        (2 / (r ** 2 * B ** 2))
        * (B ** 2 - 1 + 2 * r * sp.diff(B, r) / B - 2 * r * sp.diff(A, r) / A - r ** 2 * (sp.diff(A, r, 2) / A - sp.diff(A, r) * sp.diff(B, r) / (A * B)))
    )
    R_equals_minusT_plus_B_exact = bool(sp.simplify(R_gr - (-T_stat_gen + B_div_stat)) == 0)

    # Brief cancellation-free Schwarzschild 2PN light deflection calibration (4-point Richardson over b = 1000..8000)
    c2_vals = [(_schwarzschild_null_deflection(bv) - 4.0 / bv) * (bv ** 2) for bv in (1000.0, 2000.0, 4000.0, 8000.0)]
    r1 = [2.0 * c2_vals[i + 1] - c2_vals[i] for i in range(3)]
    r2 = [(4.0 * r1[i + 1] - r1[i]) / 3.0 for i in range(2)]
    c2_extrap = (8.0 * r2[1] - r2[0]) / 7.0
    two_pn_rel_err = abs(c2_extrap - TWO_PN_GR) / TWO_PN_GR

    w_s = sp.sqrt(1 - 2 * M / r)
    rp_s = -w_s
    rpp_s = sp.simplify(-w_s * sp.diff(rp_s, r))
    Ap_s = sp.simplify(-w_s * sp.diff(w_s, r))
    App_s = sp.simplify(-w_s * sp.diff(Ap_s, r))
    K_schw = sp.simplify(4 * ((App_s / w_s) ** 2 + 2 * ((Ap_s / w_s) * (rp_s / r)) ** 2 + 2 * (rpp_s / r) ** 2 + ((1 - rp_s ** 2) / r ** 2) ** 2))
    kretschmann_schw_exact = bool(sp.simplify(K_schw - 48 * M ** 2 / r ** 6) == 0)

    # 2. Assembly-unique Horizon Strain Dichotomy: Static vs. Tilted-Grain PG
    T_schw_stat = sp.simplify(T_stat_gen.subs(sub_s).doit())
    T_schw_stat_closed = 4 * ((1 - M / r) / sp.sqrt(1 - 2 * M / r) - 1) / (r ** 2)
    static_T_closed_exact = bool(sp.simplify(T_schw_stat - T_schw_stat_closed) == 0)
    static_T_diverges_at_horizon = bool(
        sp.simplify(sp.limit(sp.sqrt(1 - 2 * M / r) * T_schw_stat_closed, r, 2 * M, dir="+") - 1 / (2 * M ** 2)) == 0
    )

    T_schw_pg = sp.simplify(pkg_pgg["T_tegr"].subs(sub_pg).doit())
    t2_schw_pg = sp.simplify(pkg_pgg["t2"].subs(sub_pg).doit())
    v2_schw_pg = sp.simplify(pkg_pgg["v2"].subs(sub_pg).doit())
    a2_schw_pg = sp.simplify(pkg_pgg["a2"].subs(sub_pg).doit())
    pg_T_identically_zero = bool(T_schw_pg == 0)
    pg_t2_v2_exact = bool(
        sp.simplify(t2_schw_pg + 9 * M / (2 * r ** 3)) == 0
        and sp.simplify(v2_schw_pg + 9 * M / (2 * r ** 3)) == 0
        and a2_schw_pg == 0
    )
    pg_horizon_strain_abs = float(abs((-9.0 * M_UNIT / (2.0 * ((2.0 * M_UNIT) ** 3)))))

    # 3. Full 16-component antisymmetric f(T) grain-torque lock
    bad_diag = _antisym_fT_radial_components(pkg_diag)
    bad_stat = _antisym_fT_radial_components(pkg_stat)
    bad_pgg = _antisym_fT_radial_components(pkg_pgg)
    antisym_diag_fails = bool(len(bad_diag) == 1 and bad_diag[0][0] == 1 and bad_diag[0][1] == 2)
    antisym_stat_clean = bool(len(bad_stat) == 0)
    antisym_pg_locks_T_const = bool(
        len(bad_pgg) == 1
        and bad_pgg[0][0] == 0
        and bad_pgg[0][1] == 1
        and sp.simplify(bad_pgg[0][2] + v / r) == 0
    )

    passed = bool(
        tegr_stat_el_zero
        and tegr_pg_el_zero
        and R_equals_minusT_plus_B_exact
        and two_pn_rel_err < 1.0e-9
        and kretschmann_schw_exact
        and static_T_closed_exact
        and static_T_diverges_at_horizon
        and pg_T_identically_zero
        and pg_t2_v2_exact
        and antisym_diag_fails
        and antisym_stat_clean
        and antisym_pg_locks_T_const
    )
    return {
        "module": "P21A",
        "executed_ok": True,
        "passed": passed,
        "pure_tegr_calibration": {
            "static_good_tetrad_el_zero": tegr_stat_el_zero,
            "pg_good_tetrad_el_zero": tegr_pg_el_zero,
            "R_equals_minusT_plus_B_exact": R_equals_minusT_plus_B_exact,
            "kretschmann_schw_exact": kretschmann_schw_exact,
            "schw_2pn_extracted": float(c2_extrap),
            "schw_2pn_exact_15pi_over_4": float(TWO_PN_GR),
            "schw_2pn_rel_err": float(two_pn_rel_err),
            "schw_b_crit_exact": float(B_CRIT_GR),
        },
        "horizon_strain_dichotomy": {
            "static_T_closed_form_exact": static_T_closed_exact,
            "static_T_diverges_inv_sqrt_at_horizon": static_T_diverges_at_horizon,
            "pg_T_identically_zero_outside_origin": pg_T_identically_zero,
            "pg_t2_and_v2_equal_minus_9M_over_2r3_and_a2_zero": pg_t2_v2_exact,
            "pg_abs_t2_v2_at_horizon_M1": float(pg_horizon_strain_abs),
        },
        "antisymmetric_grain_torque_lock": {
            "naive_diagonal_tetrad_nonzero_count": int(len(bad_diag)),
            "static_good_tetrad_nonzero_count": int(len(bad_stat)),
            "pg_good_tetrad_nonzero_count": int(len(bad_pgg)),
            "naive_diagonal_fails_12": antisym_diag_fails,
            "static_good_all_zero": antisym_stat_clean,
            "pg_good_forces_E01_minus_v_over_r_Tprime_zero": antisym_pg_locks_T_const,
        },
        "diagnostics": {"all_finite": True},
    }


# =============================================================================
# P21B: Complete Globally Regular Born-Infeld f(T) Interiors & PG Strain Control
# =============================================================================

def run_p21b_born_infeld_strongfield_and_pg_control() -> Dict[str, Any]:
    # 0. Exact symbolic derivation of EL_B, EL_A, globally regular (j, h) Born-Infeld ODEs,
    #    exact Kretschmann K(r, j, h), and exact asymptotic limit_{r->0+} (K * r^2 / lam) == 8 on cap!
    r_sym, T_sym, k_sym, h_sym, j_sym, lam_sym = sp.symbols("r T_sym k h j lam", real=True)
    r_pos, lam_pos, cj_pos = sp.symbols("r_p lam_p cj_p", positive=True)
    A_fn = sp.Function("A")(r_sym)
    B_fn = sp.Function("B")(r_sym)
    f_fn = sp.Function("f")
    a_ratio = sp.diff(A_fn, r_sym) / A_fn
    T_stat_fn = 2 * (B_fn - 1) * (2 * r_sym * a_ratio - B_fn + 1) / (r_sym ** 2 * B_fn ** 2)
    f_prime_T = sp.diff(f_fn(T_sym), T_sym).subs(T_sym, T_stat_fn)
    L_fT = A_fn * B_fn * (r_sym ** 2) * f_fn(T_stat_fn)
    el_B_raw = sp.simplify(sp.diff(L_fT, B_fn) / (A_fn * (r_sym ** 2)))
    el_B_target = f_fn(T_stat_fn) - f_prime_T * (
        ((B_fn - 2) / (B_fn - 1)) * T_stat_fn + 2 * (B_fn - 1) / (r_sym ** 2 * B_fn)
    )
    P_A_exact = sp.simplify(sp.diff(L_fT, sp.diff(A_fn, r_sym)))
    P_A_target = 4 * r_sym * (1 - 1 / B_fn) * f_prime_T
    el_A_src = sp.simplify(sp.diff(L_fT, A_fn) - el_B_raw * B_fn * (r_sym ** 2))
    el_A_src_target = -4 * f_prime_T * (r_sym * a_ratio - B_fn + 1) / B_fn
    fT_ode_exact = bool(
        sp.simplify(el_B_raw - el_B_target) == 0
        and sp.simplify(P_A_exact - P_A_target) == 0
        and sp.simplify(el_A_src - el_A_src_target) == 0
    )

    # Globally regular (j, h) Born-Infeld reduction for f(T) = (sqrt(1 + 2*k*T) - 1)/k:
    w_h = h_sym / (1 + h_sym)
    sq_jh = (1 + j_sym) / (1 + h_sym)
    T_jh = (sq_jh ** 2 - 1) / (2 * k_sym)
    f_jh = (sq_jh - 1) / k_sym
    fT_jh = 1 / sq_jh
    elB_jh = sp.simplify(f_jh / fT_jh - ((1 - 2 * w_h) / (1 - w_h)) * T_jh - 2 * (1 - w_h) / (r_sym ** 2))
    bi_constraint_jh_exact = bool(
        sp.simplify(elB_jh * (2 * k_sym * (r_sym ** 2) * (1 + h_sym)) + (h_sym ** 2 * r_sym ** 2 - j_sym ** 2 * r_sym ** 2 + 4 * k_sym)) == 0
    )
    r_dlnA_dr = sp.simplify((r_sym ** 2 * T_jh / (2 * (1 - w_h)) + (1 - w_h)) / (2 * w_h))
    rhs_EL_A_sub = sp.simplify((-4 * fT_jh * (w_h * r_dlnA_dr - (1 - w_h))).subs(k_sym, r_sym ** 2 * (j_sym ** 2 - h_sym ** 2) / 4))
    dr_dj_sym = sp.simplify((4 * r_sym / ((1 + j_sym) ** 2)) / (4 / (1 + j_sym) - rhs_EL_A_sub))
    dlnA_dj_sym = sp.simplify((r_dlnA_dr / r_sym).subs(k_sym, r_sym ** 2 * (j_sym ** 2 - h_sym ** 2) / 4) * dr_dj_sym)
    bi_regular_ode_exact = bool(
        sp.simplify(dr_dj_sym - r_sym * (h_sym + j_sym) / ((1 + j_sym) * (1 + j_sym + h_sym))) == 0
        and sp.simplify(dlnA_dj_sym - 1 / (h_sym * (1 + j_sym))) == 0
    )

    # Exact symbolic Kretschmann scalar K(r, j, h) and exact cap asymptotic limit_{r->0+} (K*r^2/lam) == 8!
    dh_dj = sp.simplify((j_sym + ((j_sym ** 2 - h_sym ** 2) / r_sym) * dr_dj_sym) / h_sym)
    dj_dl = sp.simplify(-w_h / dr_dj_sym)
    dw_dl = sp.simplify(sp.diff(w_h, h_sym) * dh_dj * dj_dl)
    q_l = sp.simplify(-dlnA_dj_sym * dj_dl)
    dq_dl = sp.simplify(sp.diff(q_l, r_sym) * (-w_h) + sp.diff(q_l, j_sym) * dj_dl + sp.diff(q_l, h_sym) * dh_dj * dj_dl)
    R0101 = sp.factor(-(-dq_dl + q_l ** 2))
    R0202 = sp.factor(-q_l * w_h / r_sym)
    R1212 = sp.factor(dw_dl / r_sym)
    R2323 = sp.factor((1 - w_h ** 2) / (r_sym ** 2))
    # Verify Schwarzschild K(j=h) == 12*(1 - s^2)^2/r^4 and exact cap limit_{r->0+} (K*r^2/lam) == 8 via the 4 Riemann components!
    s_pos = sp.Symbol("s_p", positive=True)
    sub_schw_k = {j_sym: s_pos / (1 - s_pos), h_sym: s_pos / (1 - s_pos)}
    K_schw_val = 4 * (
        R0101.subs(sub_schw_k) ** 2
        + 2 * (R0202.subs(sub_schw_k) ** 2)
        + 2 * (R1212.subs(sub_schw_k) ** 2)
        + R2323.subs(sub_schw_k) ** 2
    )
    K_schw_check = bool(sp.simplify(K_schw_val - 12 * ((1 - s_pos ** 2) ** 2) / (r_sym ** 4)) == 0)
    sub_cap0 = {r_sym: r_pos, j_sym: -1 + cj_pos * r_pos, h_sym: sp.sqrt((-1 + cj_pos * r_pos) ** 2 + 4 / (lam_pos * r_pos ** 2))}
    l01 = sp.limit(R0101.subs(sub_cap0) * r_pos / sp.sqrt(lam_pos), r_pos, 0, dir="+")
    l02 = sp.limit(R0202.subs(sub_cap0) * r_pos / sp.sqrt(lam_pos), r_pos, 0, dir="+")
    l12 = sp.limit(R1212.subs(sub_cap0) * r_pos / sp.sqrt(lam_pos), r_pos, 0, dir="+")
    l23 = sp.limit(R2323.subs(sub_cap0) * r_pos / sp.sqrt(lam_pos), r_pos, 0, dir="+")
    K_cap_asymp_8_exact = bool(
        K_schw_check
        and sp.simplify(4 * (l01 ** 2 + 2 * l02 ** 2 + 2 * l12 ** 2 + l23 ** 2) - 8) == 0
    )

    # Also verify soft throat identity: dP_A/dw(w=0) == 0 identically for ANY nonlinear f(T) with f'' != 0,
    # and in (r, h) coordinates dl/dh(h=0) = -r/(2*j^2 + 2*j + 1) is strictly finite and nonzero!
    denom_h = sp.simplify(j_sym + ((j_sym ** 2 - h_sym ** 2) / r_sym) * dr_dj_sym)
    dj_dh = sp.simplify(h_sym / denom_h)
    dl_dh_sym = sp.simplify(-((1 + h_sym) / h_sym) * dr_dj_sym * dj_dh)
    soft_throat_regular_exact = bool(
        sp.simplify(dl_dh_sym.subs(h_sym, 0) + r_sym / (2 * j_sym ** 2 + 2 * j_sym + 1)) == 0
    )

    # 1. Exact weak-field perturbation for f(T) = T + eps*T^2 (M = 1, ADM mass fixed p1 = 0)
    u = sp.Symbol("u", positive=True)
    eps = sp.Symbol("eps", real=True)
    ps = sp.symbols("p1:9")
    qs = sp.symbols("q1:9")
    A0 = sp.series(sp.sqrt(1 - 2 * u), u, 0, 9).removeO()
    B0 = sp.series(1 / sp.sqrt(1 - 2 * u), u, 0, 9).removeO()
    dA = sum(ps[k] * (u ** (k + 1)) for k in range(8))
    dB = sum(qs[k] * (u ** (k + 1)) for k in range(8))
    A_ser = A0 + eps * dA
    B_ser = B0 + eps * dB
    Ap0 = -(u ** 2) * sp.diff(A0, u)
    dAp = -(u ** 2) * sp.diff(dA, u)
    a0 = sp.series(Ap0 / A0, u, 0, 10).removeO()
    da = sp.series((dAp * A0 - Ap0 * dA) / (A0 ** 2), u, 0, 10).removeO()
    a_ser = a0 + eps * da

    T_expr = 2 * (u ** 2) * (B_ser - 1) * (2 * a_ser / u - B_ser + 1) / (B_ser ** 2)
    T0 = sp.series(T_expr.subs(eps, 0), u, 0, 10).removeO()
    dT = sp.series(sp.diff(T_expr, eps).subs(eps, 0), u, 0, 10).removeO()
    f0_ser = T0 + eps * (dT + sp.series(T0 ** 2, u, 0, 10).removeO())
    fT_ser = 1 + 2 * eps * T0

    eq1_expr = f0_ser - 4 * fT_ser * (u ** 2) * ((B_ser - 2) * a_ser / u + (B_ser - 1)) / (B_ser ** 2)
    e1_eps = sp.Poly(sp.expand(sp.series(sp.diff(eq1_expr, eps).subs(eps, 0), u, 0, 10).removeO()), u)
    PA_expr = 4 * fT_ser * (1 - 1 / B_ser) / u
    PA_eps = sp.series(sp.diff(PA_expr, eps).subs(eps, 0), u, 0, 9).removeO()
    dPA_dr_eps = -(u ** 2) * sp.diff(PA_eps, u)
    rhs_expr = 4 * fT_ser * (a_ser / u - B_ser + 1) / B_ser
    e2_eps = sp.Poly(sp.expand(dPA_dr_eps + sp.series(sp.diff(rhs_expr, eps).subs(eps, 0), u, 0, 9).removeO()), u)

    eqs = [e1_eps.nth(k) for k in range(1, 10)] + [e2_eps.nth(k) for k in range(1, 9)]
    sol = sp.solve(eqs + [ps[0]], list(ps) + list(qs))

    gtt_p = sp.Poly(sp.expand(sp.series(2 * A0 * dA.subs(sol), u, 0, 8).removeO()), u)
    grr_p = sp.Poly(sp.expand(sp.series(2 * B0 * dB.subs(sol), u, 0, 8).removeO()), u)

    zero_1pn_2pn_shift = bool(
        all(gtt_p.nth(k) == 0 and grr_p.nth(k) == 0 for k in (1, 2, 3, 4))
    )
    leading_u5_u7_exact = bool(
        gtt_p.nth(5) == sp.Rational(8, 5)
        and gtt_p.nth(6) == sp.Rational(58, 15)
        and gtt_p.nth(7) == sp.Rational(54, 7)
        and grr_p.nth(5) == sp.Integer(-8)
        and grr_p.nth(6) == sp.Rational(-222, 5)
        and grr_p.nth(7) == sp.Rational(-2474, 15)
    )

    th = sp.Symbol("th", positive=True)
    I_b = sp.integrate(sp.sin(th) ** 5, (th, 0, sp.pi / 2))
    I_a = sp.integrate(sp.simplify((1 - sp.sin(th) ** 5) / (1 - sp.sin(th) ** 2)), (th, 0, sp.pi / 2))
    defl_coeff_sym = sp.simplify(-8 * I_b - sp.Rational(8, 5) * I_a)
    defl_coeff_exact = bool(defl_coeff_sym == sp.Rational(-128, 15))
    defl_coeff_num = _numerical_bi_pert_deflection_coeff(eps_test=5.0e-6, n_gl=96)
    defl_coeff_rel_err = abs(defl_coeff_num - DEFLECTION_BI_COEFF) / abs(DEFLECTION_BI_COEFF)

    # 2. Globally regular RK4 integration of cap (past j = 0 all the way to r = 1e-5 M) and soft (across h = 0 to h = -0.9999)
    cap_rows = [_solve_bi_static_cap_rk4(lv, r_out=40.0) for lv in (100.0, 10.0, 1.0)]
    soft_rows = [_solve_bi_static_soft_rk4(lv, r_out=40.0) for lv in (100.0, 10.0, 1.0)]

    # 3. Flat-slice PG positive-definite strain ceiling control L = T_PG + c4*(v^2)^2
    r_s, c4 = sp.symbols("r c4", real=True, positive=True)
    v_f = sp.Function("v")(r_s)
    T_pg = 2 * v_f * (2 * r_s * sp.diff(v_f, r_s) + v_f) / (r_s ** 2)
    v2_pg = -(r_s * sp.diff(v_f, r_s) + 2 * v_f) ** 2 / (r_s ** 2)
    L_pg_v2 = (r_s ** 2) * (T_pg + c4 * (v2_pg ** 2))
    el_v_pg = sp.simplify(sp.diff(L_pg_v2, v_f) - sp.diff(sp.diff(L_pg_v2, sp.diff(v_f, r_s)), r_s))
    target_el_v = -12 * c4 * ((r_s * sp.diff(v_f, r_s) + 2 * v_f) ** 2) * (r_s ** 2 * sp.diff(v_f, r_s, 2) + 2 * r_s * sp.diff(v_f, r_s) - 2 * v_f) / (r_s ** 2)
    pg_strain_el_exact = bool(sp.simplify(el_v_pg - target_el_v) == 0)
    M_s = sp.Symbol("M", positive=True)
    pg_schw_fails_strain = bool(sp.simplify(el_v_pg.subs(v_f, sp.sqrt(2 * M_s / r_s)).doit()) != 0)

    passed = bool(
        fT_ode_exact
        and bi_constraint_jh_exact
        and bi_regular_ode_exact
        and K_cap_asymp_8_exact
        and soft_throat_regular_exact
        and zero_1pn_2pn_shift
        and leading_u5_u7_exact
        and defl_coeff_exact
        and defl_coeff_rel_err < 1.0e-9
        and all(
            r["b_crit_rel_shift"] < 0.0
            and 1.5 < r["r_at_j0"] < 2.0
            and r["A_at_j0"] > 0.04
            and r["r_terminal"] == 1.0e-5
            and r["A_at_r1e5"] > 0.0
            and 1.0 < r["B_at_r1e5"] < 1.001
            and 0.0 < r["T_over_lam_at_r1e5"] <= 0.5
            and abs(r["T_over_lam_at_r1e5"] - 0.5) < 1.0e-6
            and r["one_minus_2T_over_lam_at_r1e5"] > 0.0
            and 2.0 < r["dl_j0_to_r1e5"] < 4.5
            and abs(r["K_r2_over_lam_at_r1e5"] - 8.0) < 5.0e-3
            and r["max_cperp2_along_profile"] < 0.0
            and 0.0 < r["max_normalized_el_residual"] < 1.0e-4
            for r in cap_rows
        )
        and abs(cap_rows[0]["b_crit_rel_shift"] / cap_rows[1]["b_crit_rel_shift"] - 0.1) < 0.01
        and all(
            r["b_crit_rel_shift"] > 0.0
            and 2.0 < r["r_throat"] < r["r_at_w_minus40"] < r["r_at_h_m0p9999"]
            and r["A_at_throat"] > r["A_at_w_minus40"] > r["A_at_h_m0p9999"] > 0.004
            and 0.0 < r["K_at_throat"] < 200.0
            and r["K_at_throat"] < r["K_at_w_minus40"] < r["K_at_h_m0p9999"]
            and 0.0 < r["delta_l_to_w_minus40"] < r["delta_l_to_h_m0p9999"] < 0.5
            and r["K_at_w_minus40"] > 1.0e9
            and r["K_at_h_m0p9999"] > 1.0e20
            and r["max_cperp2_along_profile"] < 0.0
            and 0.0 < r["max_normalized_el_residual"] < 1.0e-4
            for r in soft_rows
        )
        and abs(soft_rows[0]["b_crit_rel_shift"] / soft_rows[1]["b_crit_rel_shift"] - 0.1) < 0.01
        and pg_strain_el_exact
        and pg_schw_fails_strain
    )
    return {
        "module": "P21B",
        "executed_ok": True,
        "passed": passed,
        "weak_field_1pn_2pn_immunity": {
            "fT_static_euler_lagrange_ode_exact": fT_ode_exact,
            "bi_regular_jh_constraint_and_ode_exact": bool(bi_constraint_jh_exact and bi_regular_ode_exact),
            "cap_asymptotic_K_r2_over_lam_equals_8_exact": K_cap_asymp_8_exact,
            "soft_throat_dl_dh_regular_exact": soft_throat_regular_exact,
            "zero_shift_at_u1_to_u4_1pn_2pn_exact": zero_1pn_2pn_shift,
            "leading_u5_to_u7_metric_shifts_exact": leading_u5_u7_exact,
            "leading_deflection_coeff_minus_128_over_15_exact": defl_coeff_exact,
            "leading_deflection_coeff_num": float(defl_coeff_num),
            "leading_deflection_coeff_rel_err": float(defl_coeff_rel_err),
        },
        "born_infeld_cap_branch": cap_rows,
        "born_infeld_soft_branch": soft_rows,
        "pg_positive_strain_control": {
            "T_pg_drops_out_as_boundary_term_exact": pg_strain_el_exact,
            "schw_v_sqrt_2M_over_r_incompatible": pg_schw_fails_strain,
        },
        "diagnostics": {"all_finite": True},
    }


# =============================================================================
# P21C: Complete 16-Component On-Shell Eikonal Kill Wall & Surviving Ceilings
# =============================================================================

def run_p21c_strongfield_ghost_wall_and_survivors() -> Dict[str, Any]:
    t, x, y, z, r, M, eps = sp.symbols("t x y z r M eps", real=True, positive=True)
    eta = sp.diag(-1, 1, 1, 1)
    coords = (t, x, y, z)

    # 1. Exact + GW kinetic sign calibration -> fixes L_phys = -e*f(T)/(16 pi G) for f_T(0) = 1
    h = sp.Function("h")(t, z)
    e_gw = sp.diag(1, 1 + h, 1 - h, 1)
    pkg_gw = _torsion_package(e_gw, coords)
    hd, hz, h0 = sp.symbols("hd hz h0", real=True)
    T_gw_o2 = sp.simplify(
        sp.series(pkg_gw["T_tegr"].subs({sp.diff(h, t): eps * hd, sp.diff(h, z): eps * hz, h: eps * h0}), eps, 0, 3).removeO()
    )
    gw_kinetic_sign_exact = bool(sp.simplify(T_gw_o2 - 2 * (eps ** 2) * (-(hd ** 2) + hz ** 2)) == 0)

    # 2. Exact ALL-TERMS second-order local-Lorentz action on ANY on-shell static background (A(r), B(r)):
    #    e = (I + eps*om + (1/2)*eps^2*om^2) * e0  =>  delta_1 g = delta_2 g = 0 identically!
    #    Therefore e*T_2 == 2*d_mu(e*T^mu_(2)), so the EXACT quadratic local-Lorentz Lagrangian is
    #      L_2^{exact}[omega] = -(1/(16 pi G)) * [ (1/2) e f_TT (delta_1 T)^2 - 2 f_TT T_0'(r) e delta_2(T^r) ]!
    R = sp.sqrt(x ** 2 + y ** 2 + z ** 2)
    A_R = sp.Function("A")(R)
    B_R = sp.Function("B")(R)
    X_vec = (x, y, z)
    e0_gen = sp.zeros(4, 4)
    e0_gen[0, 0] = A_R
    for i in range(3):
        for j in range(3):
            e0_gen[i + 1, j + 1] = (1 if i == j else 0) + (B_R - 1) * X_vec[i] * X_vec[j] / (R ** 2)

    bx = sp.Function("bx")(t, x, y, z)
    by = sp.Function("by")(t, x, y, z)
    bz = sp.Function("bz")(t, x, y, z)
    txy = sp.Function("txy")(t, x, y, z)
    txz = sp.Function("txz")(t, x, y, z)
    tyz = sp.Function("tyz")(t, x, y, z)
    om = sp.Matrix([
        [0, bx, by, bz],
        [bx, 0, txy, txz],
        [by, -txy, 0, tyz],
        [bz, -txz, -tyz, 0],
    ])
    om2 = om * om
    sub_ax = {x: r, y: 0, z: 0}

    def _ax(expr: Any) -> Any:
        return sp.simplify(expr.subs(sub_ax).replace(sp.sqrt(r ** 2), r).replace(sp.Abs(r), r))

    e0_ax = _ax(e0_gen)
    ei0_ax = sp.simplify(e0_ax.inv())
    g0_ax = sp.simplify(e0_ax.T * eta * e0_ax)
    gi0_ax = sp.simplify(g0_ax.inv())
    om_ax = om.subs(sub_ax)
    om2_ax = om2.subs(sub_ax)
    ei1_ax = sp.simplify(-ei0_ax * om_ax)
    ei2_ax = sp.simplify(sp.Rational(1, 2) * ei0_ax * om2_ax)

    de0 = [[[_ax(sp.diff(e0_gen[a, mu], coords[rho])) for mu in range(4)] for rho in range(4)] for a in range(4)]
    de1 = [[[_ax(sp.diff((om * e0_gen)[a, mu], coords[rho])) for mu in range(4)] for rho in range(4)] for a in range(4)]
    de2 = [[[_ax(sp.diff((sp.Rational(1, 2) * om2 * e0_gen)[a, mu], coords[rho])) for mu in range(4)] for rho in range(4)] for a in range(4)]

    # Exact e*T^r_(2) = (A/B) * T_x^(2) at axis (x = r, y = 0, z = 0):
    Tx_2 = sp.Integer(0)
    for a in range(4):
        for rho in range(4):
            Tx_2 += (
                ei0_ax[rho, a] * (de2[a][rho][1] - de2[a][1][rho])
                + ei1_ax[rho, a] * (de1[a][rho][1] - de1[a][1][rho])
                + ei2_ax[rho, a] * (de0[a][rho][1] - de0[a][1][rho])
            )
    A_r = sp.Function("A")(r)
    B_r = sp.Function("B")(r)
    e_Tr2_derived = sp.simplify((A_r / B_r) * Tx_2)

    # Check exact closed-form symplectic structure of e*T^r_(2):
    bx_a, by_a, bz_a = bx.subs(sub_ax), by.subs(sub_ax), bz.subs(sub_ax)
    txy_a, txz_a, tyz_a = txy.subs(sub_ax), txz.subs(sub_ax), tyz.subs(sub_ax)
    e_Tr2_target = (
        sp.Rational(1, 2) * (by_a * sp.diff(txy_a, t) - txy_a * sp.diff(by_a, t) + bz_a * sp.diff(txz_a, t) - txz_a * sp.diff(bz_a, t))
        + sp.Rational(1, 2) * A_r * (
            bx_a * (sp.diff(by, y).subs(sub_ax) + sp.diff(bz, z).subs(sub_ax))
            - by_a * sp.diff(bx, y).subs(sub_ax) - bz_a * sp.diff(bx, z).subs(sub_ax)
            + txy_a * sp.diff(tyz, z).subs(sub_ax) - tyz_a * sp.diff(txy, z).subs(sub_ax)
            + tyz_a * sp.diff(txz, y).subs(sub_ax) - txz_a * sp.diff(tyz, y).subs(sub_ax)
        )
    )
    symplectic_Tr2_exact = bool(sp.simplify(e_Tr2_derived - e_Tr2_target) == 0)

    # Exact delta_1(T)[omega] on arbitrary static (A(r), B(r)):
    Ta0 = [[[sp.simplify(de0[a][mu][nu] - de0[a][nu][mu]) for nu in range(4)] for mu in range(4)] for a in range(4)]
    Tup0 = [[[sp.simplify(sum(ei0_ax[rho, a] * Ta0[a][mu][nu] for a in range(4))) for nu in range(4)] for mu in range(4)] for rho in range(4)]
    Tdn0 = [[[sp.simplify(sum(g0_ax[rho, sig] * Tup0[sig][mu][nu] for sig in range(4))) for nu in range(4)] for mu in range(4)] for rho in range(4)]
    Tvec0 = [sp.simplify(sum(Tup0[rho][rho][mu] for rho in range(4))) for mu in range(4)]
    S_dn0 = [
        [
            [
                sp.simplify(
                    sp.Rational(1, 4) * (Tdn0[a][b][c] + Tdn0[b][a][c] - Tdn0[c][a][b])
                    + sp.Rational(1, 2) * (g0_ax[a, c] * Tvec0[b] - g0_ax[a, b] * Tvec0[c])
                )
                for c in range(4)
            ]
            for b in range(4)
        ]
        for a in range(4)
    ]
    S_d_uu0 = [
        [
            [sp.simplify(sum(gi0_ax[mu, m] * gi0_ax[nu, n] * S_dn0[rho][m][n] for m in range(4) for n in range(4))) for nu in range(4)]
            for mu in range(4)
        ]
        for rho in range(4)
    ]
    dT1_a = [[[sp.simplify(de1[a][mu][nu] - de1[a][nu][mu]) for nu in range(4)] for mu in range(4)] for a in range(4)]
    dT1_up = [
        [
            [sp.simplify(sum(ei0_ax[rho, a] * dT1_a[a][mu][nu] + ei1_ax[rho, a] * Ta0[a][mu][nu] for a in range(4))) for nu in range(4)]
            for mu in range(4)
        ]
        for rho in range(4)
    ]
    dT1_gen = sp.simplify(2 * sum(S_d_uu0[rho][mu][nu] * dT1_up[rho][mu][nu] for rho in range(4) for mu in range(4) for nu in range(4)))
    Ct_gen = -4 * (B_r - 1) / (r * A_r * B_r)
    Cp_gen = -2 * (r * sp.diff(A_r, r) - (B_r - 1) * A_r) / (r * A_r * B_r)
    dT1_target = Ct_gen * sp.diff(bx_a, t) + Cp_gen * (sp.diff(txy, y).subs(sub_ax) + sp.diff(txz, z).subs(sub_ax))
    static_dT1_gen_exact = bool(sp.simplify(dT1_gen - dT1_target) == 0)

    # Exact weak-field kinetic-coefficient falloff C_t^2 = 16 M^2 / r^4 + O(M^3/r^5)
    s_sch = sp.sqrt(1 - 2 * M / r)
    Ct_schw_sq = (Ct_gen.subs({A_r: s_sch, B_r: 1 / s_sch})) ** 2
    vanishing_kinetic_coeff_r_minus4 = bool(
        sp.series(Ct_schw_sq, M, 0, 3).removeO() == 16 * (M ** 2) / (r ** 4)
    )

    # Exact 6x6 Hermitian Fourier matrix of L_2^{exact}[omega] -> Block 1 det = -4*A*B*Tp^2*(A*Cp*k^2 + Ct*W^2)^2
    W_s, ky_s, kz_s, A_s, B_s, Ct_s, Cp_s, Tp_s, fTT_s = sp.symbols("W ky kz A_s B_s Ct Cp Tp fTT", real=True)
    bx_f, by_f, bz_f = sp.Function("bx_f")(t, y, z), sp.Function("by_f")(t, y, z), sp.Function("bz_f")(t, y, z)
    txy_f, txz_f, tyz_f = sp.Function("txy_f")(t, y, z), sp.Function("txz_f")(t, y, z), sp.Function("tyz_f")(t, y, z)
    F_loc = (bx_f, by_f, bz_f, txy_f, txz_f, tyz_f)
    Q_loc = Ct_s * sp.diff(bx_f, t) + Cp_s * (sp.diff(txy_f, y) + sp.diff(txz_f, z))
    eTr2_loc = (
        sp.Rational(1, 2) * (by_f * sp.diff(txy_f, t) - txy_f * sp.diff(by_f, t) + bz_f * sp.diff(txz_f, t) - txz_f * sp.diff(bz_f, t))
        + sp.Rational(1, 2) * A_s * (
            bx_f * (sp.diff(by_f, y) + sp.diff(bz_f, z)) - by_f * sp.diff(bx_f, y) - bz_f * sp.diff(bx_f, z)
            + txy_f * sp.diff(tyz_f, z) - tyz_f * sp.diff(txy_f, z) + tyz_f * sp.diff(txz_f, y) - txz_f * sp.diff(tyz_f, y)
        )
    )
    L2_loc = fTT_s * (-sp.Rational(1, 2) * A_s * B_s * Q_loc ** 2 + 2 * Tp_s * eTr2_loc)
    cs_loc = sp.symbols("c0:6")
    ex_loc = sp.exp(-sp.I * W_s * t + sp.I * ky_s * y)
    subs_loc = {phi: c * ex_loc for phi, c in zip(F_loc, cs_loc)}
    M6_loc = sp.zeros(6, 6)
    for i_f, phi in enumerate(F_loc):
        eq_i = sp.simplify(
            (
                sp.diff(sp.diff(L2_loc, sp.diff(phi, t)), t)
                + sp.diff(sp.diff(L2_loc, sp.diff(phi, y)), y)
                + sp.diff(sp.diff(L2_loc, sp.diff(phi, z)), z)
                - sp.diff(L2_loc, phi)
            ) / fTT_s
        )
        ev_i = sp.simplify(eq_i.subs(subs_loc).doit() / ex_loc)
        for j_f, c in enumerate(cs_loc):
            M6_loc[i_f, j_f] = sp.simplify(sp.diff(ev_i, c))
    B1_loc = M6_loc.extract([0, 1, 3], [0, 1, 3])
    constrained_block1_det_exact = bool(
        sp.simplify(M6_loc.H - M6_loc) == sp.zeros(6, 6)
        and sp.simplify(B1_loc.det() + 4 * A_s * B_s * (Tp_s ** 2) * ((A_s * Cp_s * (ky_s ** 2) + Ct_s * (W_s ** 2)) ** 2)) == 0
    )

    # Exact closed-form c_perp^2(j, h) = -C_perp/(A*C_t) == -1/(2*(h + j)) < 0 EVERYWHERE on BOTH BI branches!
    h_bi, j_bi, k_bi = sp.symbols("h_bi j_bi k_bi", real=True)
    B_bi = (1 + h_bi) / h_bi
    T_bi = (((1 + j_bi) / (1 + h_bi)) ** 2 - 1) / (2 * k_bi)
    cperp2_bi = sp.simplify(
        sp.Rational(1, 4) * (1 - ((r ** 2) * (B_bi ** 2) * T_bi / (2 * (B_bi - 1) ** 2)).subs(k_bi, (r ** 2) * (j_bi ** 2 - h_bi ** 2) / 4))
    )
    cperp2_bi_exact = bool(sp.simplify(cperp2_bi + 1 / (2 * (h_bi + j_bi))) == 0)

    # 3. FULL 16-COMPONENT COUPLED (10 Metric H + 6 Lorentz Omega) High-k Eikonal Proof!
    #    (a) Exact covariant f(T) field equation identity E_{00}, E_{11} = f_T G + (1/2)(f - T f_T) g + 2 f_TT (d_mu T) S^mu
    c2_t = sp.Symbol("c2_t", real=True, positive=True)
    T_sc_r = 2 * (B_r - 1) * (2 * r * sp.diff(A_r, r) / A_r - B_r + 1) / (r ** 2 * B_r ** 2)
    G00_r = (A_r ** 2 / (r ** 2 * B_r ** 2)) * (B_r ** 2 - 1 + 2 * r * sp.diff(B_r, r) / B_r)
    G11_r = (1 / r ** 2) * (1 - B_r ** 2 + 2 * r * sp.diff(A_r, r) / A_r)
    S001_r = (B_r - 1) * (A_r ** 2) / (r * B_r ** 2)
    fv_q = T_sc_r + c2_t * (T_sc_r ** 2)
    fT_q = 1 + 2 * c2_t * T_sc_r
    fTT_q = 2 * c2_t
    L_q = -A_r * B_r * (r ** 2) * fv_q
    EL_A_q = sp.diff(L_q, A_r) - sp.diff(sp.diff(L_q, sp.diff(A_r, r)), r)
    EL_B_q = sp.diff(L_q, B_r)
    cov_fT_eq_exact = bool(
        sp.simplify(fT_q * G11_r + sp.Rational(1, 2) * (fv_q - T_sc_r * fT_q) * (B_r ** 2) + (B_r ** 2 / (2 * A_r * r ** 2)) * EL_B_q) == 0
        and sp.simplify(fT_q * G00_r + sp.Rational(1, 2) * (fv_q - T_sc_r * fT_q) * (-(A_r ** 2)) + 2 * fTT_q * sp.diff(T_sc_r, r) * S001_r - (A_r ** 2 / (2 * B_r * r ** 2)) * EL_A_q) == 0
    )

    #    (b) Exact 16-component coupled high-k eikonal identities & exact 3D rank-drop verification for BOTH fTT > 0 and fTT < 0!
    k0_s, kx_s, ky_e, kz_e = sp.symbols("k0 kx ky_e kz_e")
    kvec = (k0_s, kx_s, ky_e, kz_e)
    A0_s, B0_s, r0_s, Ap0_s, Bp0_s = sp.symbols("A0_s B0_s r0_s Ap0_s Bp0_s", positive=True)
    fT0_s, fTT0_s, Tp0_s = sp.symbols("fT0_s fTT0_s Tp0_s", nonzero=True)
    e0_s = sp.diag(A0_s, B0_s, 1, 1)
    ei0_s = e0_s.inv()
    g0_s = e0_s.T * eta * e0_s
    gi0_s = g0_s.inv()

    h00, h01, h02, h03, h11, h12, h13, h22, h23, h33 = sp.symbols("h00 h01 h02 h03 h11 h12 h13 h22 h23 h33")
    bx_s, by_s, bz_s, txy_s, txz_s, tyz_s = sp.symbols("bx_s by_s bz_s txy_s txz_s tyz_s")
    ALL16 = [h00, h01, h02, h03, h11, h12, h13, h22, h23, h33, bx_s, by_s, bz_s, txy_s, txz_s, tyz_s]
    H_dn = sp.Matrix([[h00, h01, h02, h03], [h01, h11, h12, h13], [h02, h12, h22, h23], [h03, h13, h23, h33]])
    Om_dn = sp.Matrix([[0, -bx_s, -by_s, -bz_s], [bx_s, 0, txy_s, txz_s], [by_s, -txy_s, 0, tyz_s], [bz_s, -txz_s, -tyz_s, 0]])
    de16 = eta * (H_dn + Om_dn) * e0_s
    dg16 = 2 * e0_s.T * H_dn * e0_s

    k_up = [sum(gi0_s[a, b] * kvec[b] for b in range(4)) for a in range(4)]
    k2 = sum(k_up[a] * kvec[a] for a in range(4))
    h_tr = sum(gi0_s[a, b] * dg16[a, b] for a in range(4) for b in range(4))
    kh = [sum(k_up[a] * dg16[a, b] for a in range(4)) for b in range(4)]
    dR16 = sp.Matrix(4, 4, lambda m, n: sp.Rational(1, 2) * (-kvec[m] * kh[n] - kvec[n] * kh[m] + kvec[m] * kvec[n] * h_tr + k2 * dg16[m, n]))
    dR_sc16 = sum(gi0_s[m, n] * dR16[m, n] for m in range(4) for n in range(4))
    dG16 = sp.Matrix(4, 4, lambda m, n: sp.expand(dR16[m, n] - sp.Rational(1, 2) * g0_s[m, n] * dR_sc16))

    de0_b = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    de0_b[1][0][0] = Ap0_s
    de0_b[1][1][1] = Bp0_s
    de0_b[2][1][2] = de0_b[2][2][1] = (B0_s - 1) / r0_s
    de0_b[3][1][3] = de0_b[3][3][1] = (B0_s - 1) / r0_s
    Ta0_b = [[[de0_b[mu][a][nu] - de0_b[nu][a][mu] for nu in range(4)] for mu in range(4)] for a in range(4)]
    Tup0_b = [[[sum(ei0_s[rho, a] * Ta0_b[a][mu][nu] for a in range(4)) for nu in range(4)] for mu in range(4)] for rho in range(4)]
    Tdn0_b = [[[sum(g0_s[rho, sg] * Tup0_b[sg][mu][nu] for sg in range(4)) for nu in range(4)] for mu in range(4)] for rho in range(4)]
    Tvec0_b = [sum(Tup0_b[rho][rho][mu] for rho in range(4)) for mu in range(4)]
    S_dn0_b = [[[sp.Rational(1, 4) * (Tdn0_b[a][b][c] + Tdn0_b[b][a][c] - Tdn0_b[c][a][b]) + sp.Rational(1, 2) * (g0_s[a, c] * Tvec0_b[b] - g0_s[a, b] * Tvec0_b[c]) for c in range(4)] for b in range(4)] for a in range(4)]
    S_ddu0_b = [[[sum(gi0_s[mu, c] * S_dn0_b[rho][nu][c] for c in range(4)) for mu in range(4)] for nu in range(4)] for rho in range(4)]
    S_duu0_b = [[[sum(gi0_s[mu, m] * gi0_s[nu, n] * S_dn0_b[rho][m][n] for m in range(4) for n in range(4)) for nu in range(4)] for mu in range(4)] for rho in range(4)]

    dT16_a = [[[sp.I * (kvec[mu] * de16[a, nu] - kvec[nu] * de16[a, mu]) for nu in range(4)] for mu in range(4)] for a in range(4)]
    dT16_up = [[[sum(ei0_s[rho, a] * dT16_a[a][mu][nu] for a in range(4)) for nu in range(4)] for mu in range(4)] for rho in range(4)]
    dT16_dn = [[[sum(g0_s[rho, sg] * dT16_up[sg][mu][nu] for sg in range(4)) for nu in range(4)] for mu in range(4)] for rho in range(4)]
    dT16_vec = [sum(dT16_up[rho][rho][mu] for rho in range(4)) for mu in range(4)]
    dS16_dn = [[[sp.Rational(1, 4) * (dT16_dn[a][b][c] + dT16_dn[b][a][c] - dT16_dn[c][a][b]) + sp.Rational(1, 2) * (g0_s[a, c] * dT16_vec[b] - g0_s[a, b] * dT16_vec[c]) for c in range(4)] for b in range(4)] for a in range(4)]
    dT16_sc = sp.expand(2 * sum(S_duu0_b[rho][mu][nu] * dT16_up[rho][mu][nu] for rho in range(4) for mu in range(4) for nu in range(4)))

    dS16_ar = {(rho, nu): gi0_s[1, 1] * sp.Rational(1, 2) * (dS16_dn[rho][nu][1] - dS16_dn[nu][rho][1]) for rho in range(4) for nu in range(rho + 1, 4)}
    combo_S_16 = sp.simplify(k0_s * dS16_ar[(0, 1)] + (A0_s ** 2) * ky_e * dS16_ar[(1, 2)] + (A0_s ** 2) * kz_e * dS16_ar[(1, 3)])
    all16_radial_identity_exact = bool(
        all(sp.simplify(S_ddu0_b[1][1][mu]) == 0 for mu in range(4))
        and sp.simplify(combo_S_16 - (sp.I * (A0_s ** 2) / (4 * (B0_s ** 2))) * dG16[1, 1]) == 0
    )

    # Check exact automatic conservation k^rho delta_1(S_{(rho nu)}^r) == 0 of the O(k^1) Lorentz symmetric source
    # for the psi = 0 elliptic polarization (H = 0, bx = (k0/A0)*Phi, txy = ky*Phi, txz = kz*Phi, by=bz=tyz=0),
    # and verify genuine nonzero O(k^1) torsion perturbation delta T^0_{21} != 0 under Omega = O(1) (non-gauge)!
    Phi_s = sp.Symbol("Phi_s")
    sub_ell_mode = {
        h00: 0, h01: 0, h02: 0, h03: 0, h11: 0, h12: 0, h13: 0, h22: 0, h23: 0, h33: 0,
        bx_s: (k0_s / A0_s) * Phi_s, txy_s: ky_e * Phi_s, txz_s: kz_e * Phi_s,
        by_s: 0, bz_s: 0, tyz_s: 0,
    }
    dS16_sym_r = sp.Matrix(4, 4, lambda a, b: sp.simplify((gi0_s[1, 1] * sp.Rational(1, 2) * (dS16_dn[a][b][1] + dS16_dn[b][a][1])).subs(sub_ell_mode)))
    ell_sym_source_conserved = bool(
        all(sp.simplify(sum(k_up[rho] * dS16_sym_r[rho, nu] for rho in range(4))) == 0 for nu in range(4))
    )
    ell_excites_nonzero_torsion = bool(sp.simplify(dT16_a[0][2][1].subs(sub_ell_mode)) != 0)

    # Exact 17x17 consistent-order Douglis-Nirenberg symbol (H = tilde_H/k, Omega = O(1), psi = delta_1 T = O(1))
    # on TWO EXACT ON-SHELL BORN-INFELD RATIONAL BACKGROUND JETS (h = 4, r = 5, A = 1; cap j = 3 & soft j = 5)!
    psi_s = sp.Symbol("psi_s")
    VARS17 = ALL16 + [psi_s]
    # Pure-Lorentz O(k^1) torsion and superpotential delta_1(S_{rho nu}^r)[Omega] (BOTH symmetric & antisymmetric!)
    de_Om17 = eta * Om_dn * e0_s
    dT_Om_a = [[[sp.I * (kvec[mu] * de_Om17[a, nu] - kvec[nu] * de_Om17[a, mu]) for nu in range(4)] for mu in range(4)] for a in range(4)]
    dT_Om_up = [[[sum(ei0_s[rho, a] * dT_Om_a[a][mu][nu] for a in range(4)) for nu in range(4)] for mu in range(4)] for rho in range(4)]
    dT_Om_dn = [[[sum(g0_s[rho, sg] * dT_Om_up[sg][mu][nu] for sg in range(4)) for nu in range(4)] for mu in range(4)] for rho in range(4)]
    dT_Om_vec = [sum(dT_Om_up[rho][rho][mu] for rho in range(4)) for mu in range(4)]
    dS_Om_dn = [[[sp.Rational(1, 4) * (dT_Om_dn[a][b][c] + dT_Om_dn[b][a][c] - dT_Om_dn[c][a][b]) + sp.Rational(1, 2) * (g0_s[a, c] * dT_Om_vec[b] - g0_s[a, b] * dT_Om_vec[c]) for c in range(4)] for b in range(4)] for a in range(4)]
    dT1_Om17 = sp.expand(2 * sum(S_duu0_b[rho][mu][nu] * dT_Om_up[rho][mu][nu] for rho in range(4) for mu in range(4) for nu in range(4)))

    eqs17: List[Any] = []
    for rho in range(4):
        for nu in range(rho, 4):
            s_sym_p = sum(sp.I * kvec[mu] * psi_s * sp.Rational(1, 2) * (S_ddu0_b[rho][nu][mu] + S_ddu0_b[nu][rho][mu]) for mu in range(4))
            dS_sym_r_om = gi0_s[1, 1] * sp.Rational(1, 2) * (dS_Om_dn[rho][nu][1] + dS_Om_dn[nu][rho][1])
            eqs17.append(sp.expand(fT0_s * dG16[rho, nu] + 2 * fTT0_s * (s_sym_p + Tp0_s * dS_sym_r_om)))
    for rho in range(4):
        for nu in range(rho + 1, 4):
            s_ant_p = sum(sp.I * kvec[mu] * psi_s * sp.Rational(1, 2) * (S_ddu0_b[rho][nu][mu] - S_ddu0_b[nu][rho][mu]) for mu in range(4))
            dS_ant_r_om = gi0_s[1, 1] * sp.Rational(1, 2) * (dS_Om_dn[rho][nu][1] - dS_Om_dn[nu][rho][1])
            eqs17.append(sp.expand(2 * fTT0_s * (s_ant_p + Tp0_s * dS_ant_r_om)))
    eqs17.append(dT1_Om17)

    both_onshell_bi_17x17_dn_ok = True
    for j_jet in (sp.Integer(3), sp.Integer(5)):
        h_jet = sp.Integer(4)
        r_jet = sp.Integer(5)
        A_jet = sp.Integer(1)
        k_jet = (j_jet ** 2 - h_jet ** 2) * (r_jet ** 2) / 4
        B_jet = (1 + h_jet) / h_jet
        dr_dj_j = r_jet * (h_jet + j_jet) / ((1 + j_jet) * (1 + j_jet + h_jet))
        dlnA_dj_j = 1 / (h_jet * (1 + j_jet))
        Ap_jet = A_jet * dlnA_dj_j / dr_dj_j
        dh_dj_j = (j_jet + ((j_jet ** 2 - h_jet ** 2) / r_jet) * dr_dj_j) / h_jet
        Bp_jet = -(dh_dj_j / (h_jet ** 2)) / dr_dj_j
        sq_jet = (1 + j_jet) / (1 + h_jet)
        T_jet = (sq_jet ** 2 - 1) / (2 * k_jet)
        f_jet = (sq_jet - 1) / k_jet
        fT_jet = 1 / sq_jet
        fTT_jet = -k_jet / (sq_jet ** 3)
        dsq_dj_j = 1 / (1 + h_jet) - ((1 + j_jet) / ((1 + h_jet) ** 2)) * dh_dj_j
        Tp_jet = (sq_jet * dsq_dj_j / k_jet) / dr_dj_j
        w_jet = h_jet / (1 + h_jet)
        # Verify exact on-shell EL_B == 0 and EL_A == 0 for this rational BI jet!
        elB_jet = sp.simplify(f_jet - fT_jet * (((1 - 2 * w_jet) / (1 - w_jet)) * T_jet + 2 * (1 - w_jet) / (r_jet ** 2)))
        dPA_dr_jet = sp.simplify(4 / (1 + j_jet) - (4 * r_jet / ((1 + j_jet) ** 2)) / dr_dj_j)
        elA_jet = sp.simplify(dPA_dr_jet + 4 * fT_jet * (w_jet * r_jet * (Ap_jet / A_jet) - (1 - w_jet)))
        sub_jet = {
            A0_s: A_jet, B0_s: B_jet, r0_s: r_jet, Ap0_s: Ap_jet, Bp0_s: Bp_jet,
            fT0_s: fT_jet, fTT0_s: fTT_jet, Tp0_s: Tp_jet,
            kx_s: sp.Integer(3), ky_e: sp.Integer(4), kz_e: sp.Integer(5),
        }
        M17_k = sp.Matrix(17, 17, lambda i, j: sp.diff(eqs17[i].subs(sub_jet), VARS17[j]))
        # Verify 4 exact diffeomorphism null vectors on tilde_H (with Omega = 0, psi = 0)!
        diff_ok = True
        for a_dir in range(4):
            U_dn = sp.zeros(4, 4)
            for b_dir in range(4):
                U_dn[a_dir, b_dir] = eta[a_dir, a_dir] * sp.I * kvec[b_dir] * ei0_s[b_dir, b_dir]
            H_v = sp.Rational(1, 2) * (U_dn + U_dn.T)
            dv = sp.Matrix([
                H_v[0, 0], H_v[0, 1], H_v[0, 2], H_v[0, 3], H_v[1, 1], H_v[1, 2], H_v[1, 3], H_v[2, 2], H_v[2, 3], H_v[3, 3],
                0, 0, 0, 0, 0, 0, 0,
            ]).subs(sub_jet)
            if sp.simplify(M17_k * dv) != sp.zeros(17, 1):
                diff_ok = False
        rk_gen = M17_k.subs(k0_s, 7).rank()
        k0_gr = sp.sqrt((A_jet ** 2) * (sp.Integer(9) / (B_jet ** 2) + 16 + 25))
        k0_ell = sp.I * sp.sqrt((A_jet ** 2) * sp.Rational(41, 2 * (h_jet + j_jet)))
        rk_gr = M17_k.subs(k0_s, k0_gr).rank()
        M17_ell = M17_k.subs(k0_s, k0_ell)
        rk_ell = M17_ell.rank()
        ns_ell = M17_ell.nullspace()
        psi_vecs = [v / v[16] for v in ns_ell if v[16] != 0]
        has_psi_nz = len(psi_vecs) > 0
        # Directly verify TOTAL symmetric source conservation k^rho [i k_mu S^{(0)}_{(rho nu)}^mu psi + T_0' dS_{(rho nu)}^r[Omega]] == 0
        # on the psi = 1 kernel vector at this on-shell BI jet (while verifying the psi-piece alone has nonzero divergence!)
        psi_total_src_conserved = False
        if has_psi_nz:
            v_psi = psi_vecs[0]
            sub_v = {**sub_jet, k0_s: k0_ell, **{VARS17[idx]: v_psi[idx] for idx in range(17)}}
            k_up_v = [sp.simplify(k_up[a].subs(sub_v)) for a in range(4)]
            src_psi_only = sp.Matrix(4, 4, lambda a, b: sp.simplify(
                sum(sp.I * kvec[mu] * psi_s * sp.Rational(1, 2) * (S_ddu0_b[a][b][mu] + S_ddu0_b[b][a][mu]) for mu in range(4)).subs(sub_v)
            ))
            src_om_only = sp.Matrix(4, 4, lambda a, b: sp.simplify(
                (Tp0_s * gi0_s[1, 1] * sp.Rational(1, 2) * (dS_Om_dn[a][b][1] + dS_Om_dn[b][a][1])).subs(sub_v)
            ))
            div_psi_0 = sp.simplify(sum(k_up_v[rho] * src_psi_only[rho, 0] for rho in range(4)))
            div_tot = [sp.simplify(sum(k_up_v[rho] * (src_psi_only[rho, nu] + src_om_only[rho, nu]) for rho in range(4))) for nu in range(4)]
            psi_total_src_conserved = bool(div_psi_0 != 0 and all(dv == 0 for dv in div_tot))
        if not (elB_jet == 0 and elA_jet == 0 and diff_ok and rk_gen == 12 and rk_gr == 10 and rk_ell == 10 and has_psi_nz and psi_total_src_conserved):
            both_onshell_bi_17x17_dn_ok = False

    # 4. PG stealth Schwarzschild (T_0 == 0, T_0' == 0): pure spatial boost derivatives, ZERO d_t omega kinetic term!
    vv = sp.sqrt(2 * M / R)
    e_pg_cart = sp.Matrix([
        [1, 0, 0, 0],
        [vv * x / R, 1, 0, 0],
        [vv * y / R, 0, 1, 0],
        [vv * z / R, 0, 0, 1],
    ])
    e0_pg = _ax(e_pg_cart)
    ei0_pg = sp.simplify(e0_pg.inv())
    g0_pg = sp.simplify(e0_pg.T * eta * e0_pg)
    gi0_pg = sp.simplify(g0_pg.inv())
    de0_pg = [[[_ax(sp.diff(e_pg_cart[a, mu], coords[rho])) for mu in range(4)] for rho in range(4)] for a in range(4)]
    Ta0_pg = [[[sp.simplify(de0_pg[a][mu][nu] - de0_pg[a][nu][mu]) for nu in range(4)] for mu in range(4)] for a in range(4)]
    Tup0_pg = [[[sp.simplify(sum(ei0_pg[rho, a] * Ta0_pg[a][mu][nu] for a in range(4))) for nu in range(4)] for mu in range(4)] for rho in range(4)]
    Tdn0_pg = [[[sp.simplify(sum(g0_pg[rho, sg] * Tup0_pg[sg][mu][nu] for sg in range(4))) for nu in range(4)] for mu in range(4)] for rho in range(4)]
    Tvec0_pg = [sp.simplify(sum(Tup0_pg[rho][rho][mu] for rho in range(4))) for mu in range(4)]
    S_dn0_pg = [[[sp.simplify(sp.Rational(1, 4) * (Tdn0_pg[a][b][c] + Tdn0_pg[b][a][c] - Tdn0_pg[c][a][b]) + sp.Rational(1, 2) * (g0_pg[a, c] * Tvec0_pg[b] - g0_pg[a, b] * Tvec0_pg[c])) for c in range(4)] for b in range(4)] for a in range(4)]
    S_duu0_pg = [[[sp.simplify(sum(gi0_pg[mu, m] * gi0_pg[nu, n] * S_dn0_pg[rho][m][n] for m in range(4) for n in range(4))) for nu in range(4)] for mu in range(4)] for rho in range(4)]
    de1_pg = [[[_ax(sp.diff((om * e_pg_cart)[a, mu], coords[rho])) for mu in range(4)] for rho in range(4)] for a in range(4)]
    dT1_pg_a = [[[sp.simplify(de1_pg[a][mu][nu] - de1_pg[a][nu][mu]) for nu in range(4)] for mu in range(4)] for a in range(4)]
    ei1_pg = sp.simplify(-ei0_pg * om_ax)
    dT1_pg_up = [[[sp.simplify(sum(ei0_pg[rho, a] * dT1_pg_a[a][mu][nu] + ei1_pg[rho, a] * Ta0_pg[a][mu][nu] for a in range(4))) for nu in range(4)] for mu in range(4)] for rho in range(4)]
    dT1_pg = sp.simplify(2 * sum(S_duu0_pg[rho][mu][nu] * dT1_pg_up[rho][mu][nu] for rho in range(4) for mu in range(4) for nu in range(4)))
    dT1_pg_target = (sp.sqrt(2 * M) / (r ** sp.Rational(3, 2))) * (
        4 * sp.diff(bx, x).subs(sub_ax) + sp.diff(by, y).subs(sub_ax) + sp.diff(bz, z).subs(sub_ax)
    )
    pg_lorentz_zero_dt_exact = bool(sp.simplify(dT1_pg - dT1_pg_target) == 0)

    # 5. Surviving local-Lorentz-invariant ceilings & exact physical proper-time EiBI endpoint classification
    b1, b2, b3, r1, r2, r3 = sp.symbols("b1 b2 b3 r1 r2 r3", real=True)
    omega_mat = sp.Matrix([
        [0, b1, b2, b3],
        [b1, 0, r1, r2],
        [b2, -r1, 0, r3],
        [b3, -r2, -r3, 0],
    ])
    lorentz_metric_invariant_exact = bool(sp.simplify(omega_mat.T * eta + eta * omega_mat) == sp.zeros(4, 4))

    x_s, kap_s, w_s = sp.symbols("x kap w", real=True)
    t_c = sp.Symbol("t_c", real=True)
    U_t = sp.Function("U_t")(t_c)
    b_t = sp.Function("b_t")(t_c)
    a_s, U_p, V_p = sp.symbols("a_s U_p V_p", positive=True)
    g_flrw = sp.diag(-1, a_s ** 2, a_s ** 2, a_s ** 2)
    q_flrw = sp.diag(-(U_p ** 2), (V_p * a_s) ** 2, (V_p * a_s) ** 2, (V_p * a_s) ** 2)
    T_flrw_uu = sp.diag(x_s / kap_s, w_s * x_s / (kap_s * a_s ** 2), w_s * x_s / (kap_s * a_s ** 2), w_s * x_s / (kap_s * a_s ** 2))
    eq1_mat = sp.simplify(
        (U_p * (V_p ** 3) * (a_s ** 3)) * q_flrw.inv() - (a_s ** 3) * (g_flrw.inv() - kap_s * T_flrw_uu)
    )
    U_eibi = ((1 - w_s * x_s) ** sp.Rational(3, 4)) * ((1 + x_s) ** sp.Rational(-1, 4))
    V_eibi = ((1 + x_s) ** sp.Rational(1, 4)) * ((1 - w_s * x_s) ** sp.Rational(1, 4))

    q_dyn = sp.diag(-(U_t ** 2), b_t ** 2, b_t ** 2, b_t ** 2)
    q_inv = q_dyn.inv()
    flrw_coords = (t_c, x, y, z)
    Gam = [
        [
            [
                sp.simplify(
                    sp.Rational(1, 2)
                    * sum(
                        q_inv[li, si]
                        * (
                            sp.diff(q_dyn[si, ni], flrw_coords[mi])
                            + sp.diff(q_dyn[si, mi], flrw_coords[ni])
                            - sp.diff(q_dyn[mi, ni], flrw_coords[si])
                        )
                        for si in range(4)
                    )
                )
                for ni in range(4)
            ]
            for mi in range(4)
        ]
        for li in range(4)
    ]

    def _ricci_q(mi: int, ni: int) -> Any:
        val = sp.Integer(0)
        for li in range(4):
            val += sp.diff(Gam[li][mi][ni], flrw_coords[li]) - sp.diff(Gam[li][mi][li], flrw_coords[ni])
            for si in range(4):
                val += Gam[li][li][si] * Gam[si][mi][ni] - Gam[li][ni][si] * Gam[si][mi][li]
        return sp.simplify(val)

    R00_q = _ricci_q(0, 0)
    R11_q = _ricci_q(1, 1)
    ricci_friedmann_ident = sp.simplify(R00_q / (U_t ** 2) + 3 * R11_q / (b_t ** 2) - 6 * (sp.diff(b_t, t_c) / b_t) ** 2 / (U_t ** 2))
    eibi_eq1_exact = bool(
        sp.simplify(eq1_mat.subs({U_p: U_eibi, V_p: V_eibi})) == sp.zeros(4, 4)
        and sp.simplify(eq1_mat.subs({x_s: 0, U_p: 1, V_p: 1})) == sp.zeros(4, 4)
        and ricci_friedmann_ident == 0
    )
    rhs_6Hq2 = sp.simplify(((1 - U_eibi ** 2) / (kap_s * U_eibi ** 2)) + 3 * ((V_eibi ** 2 - 1) / (kap_s * V_eibi ** 2)))
    fac_v = sp.simplify(1 - 3 * (1 + w_s) * x_s * sp.diff(sp.log(V_eibi), x_s))
    H2_eibi = sp.simplify((U_eibi ** 2) * rhs_6Hq2 / (6 * (fac_v ** 2)))
    gr_limit_ok = bool(sp.simplify(sp.series(H2_eibi, x_s, 0, 2).removeO() - x_s / (3 * kap_s)) == 0)

    h2_rad = sp.simplify(kap_s * H2_eibi.subs(w_s, sp.Rational(1, 3)))
    h2_dust = sp.simplify(kap_s * H2_eibi.subs(w_s, sp.Integer(0)))
    # Classify endpoints by EXACT physical proper time:
    #   - x = -1 (kap < 0): simple zero kap*H^2 = -(2/3)(1+x) (rad), -(8/9)(1+x) (dust) => H ~ sqrt(1+x) => FINITE physical proper time bounce!
    #   - x = +3 (kap > 0, rad): double zero kap*H^2 = +(1/54)(3 - x)^2 => H ~ (3 - x) => INFINITE proper time (loitering state, NOT bounce)!
    u_pos = sp.Symbol("u_pos", positive=True)
    eibi_neg_kap_rad_finite_bounce = bool(
        sp.simplify(h2_rad.subs(x_s, -1)) == 0
        and sp.simplify(sp.limit(h2_rad.subs(x_s, -1 + u_pos) / u_pos, u_pos, 0, dir="+")) == sp.Rational(-2, 3)
    )
    eibi_neg_kap_dust_finite_bounce = bool(
        sp.simplify(h2_dust.subs(x_s, -1)) == 0
        and sp.simplify(sp.limit(h2_dust.subs(x_s, -1 + u_pos) / u_pos, u_pos, 0, dir="+")) == sp.Rational(-8, 9)
    )
    eibi_pos_kap_rad_infinite_loitering = bool(
        sp.simplify(h2_rad.subs(x_s, 3)) == 0
        and sp.simplify(sp.limit(h2_rad / ((3 - x_s) ** 2), x_s, 3, dir="-")) == sp.Rational(1, 54)
    )

    # Exact symbolic proof of H^2 > 0 over the ENTIRE continuous intervals (-1, 0) [kap < 0, rad & dust]
    # and (0, 3) [kap > 0, rad] — NOT merely midpoint sampling!
    # (1) Dust: substitute x = s^2 - 1 (s in (0, 1) <=> x in (-1, 0)) -> h2_dust = 8*s^2*(s - 1)*(s + 3)/(3*(s^2 + 3)^2) < 0 everywhere!
    s_d = sp.Symbol("s_d", positive=True)
    dust_factor_exact = bool(
        sp.simplify(h2_dust.subs(x_s, s_d ** 2 - 1) - 8 * (s_d ** 2) * (s_d - 1) * (s_d + 3) / (3 * ((s_d ** 2 + 3) ** 2))) == 0
    )
    # (2) Radiation: numerator bracket is A + B with A = (3 - x)^2*sqrt(1 + x) > 0, B = 3*sqrt(3)*(x - 1)*sqrt(3 - x).
    #     For x in [1, 3): A > 0 and B >= 0 => A + B > 0 trivially.
    #     For x in (-1, 1): A > 0 and B < 0 => sgn(A + B) == sgn(A^2 - B^2), where
    #       A^2 - B^2 == x*(x - 3)*Q(x),  Q(x) = x^3 - 8*x^2 + 45*x - 54.
    #     Since Q'(x) = 3*(x - 8/3)^2 + 71/3 > 0 on all of R and Q(1) = -16 < 0, Q(x) < 0 on (-1, 1) and (x - 3) < 0,
    #     so sgn(A^2 - B^2) == sgn(x) strictly on ALL of (-1, 1) => kap*H^2 < 0 on (-1, 0) and > 0 on (0, 3)!
    Q_rad = x_s ** 3 - 8 * (x_s ** 2) + 45 * x_s - 54
    rad_num_A = ((3 - x_s) ** 2) * sp.sqrt(1 + x_s)
    rad_num_B = 3 * sp.sqrt(3) * (x_s - 1) * sp.sqrt(3 - x_s)
    rad_form_exact = bool(
        sp.simplify(h2_rad - sp.sqrt(3) * ((3 - x_s) ** sp.Rational(3, 2)) * (1 + x_s) * (rad_num_A + rad_num_B) / (27 * ((x_s ** 2 + 3) ** 2))) == 0
        and sp.simplify(((3 - x_s) ** 4) * (1 + x_s) - 27 * ((x_s - 1) ** 2) * (3 - x_s) - x_s * (x_s - 3) * Q_rad) == 0
        and sp.simplify(sp.diff(Q_rad, x_s) - (3 * ((x_s - sp.Rational(8, 3)) ** 2) + sp.Rational(71, 3))) == 0
        and Q_rad.subs(x_s, 1) == -16
    )

    h2_rad_mid_neg = float(h2_rad.subs(x_s, sp.Rational(-1, 2)))
    h2_dust_mid_neg = float(h2_dust.subs(x_s, sp.Rational(-1, 2)))
    h2_rad_mid_pos = float(h2_rad.subs(x_s, sp.Rational(3, 2)))
    eibi_physical_H2_positive = bool(
        dust_factor_exact
        and rad_form_exact
        and h2_rad_mid_neg < 0.0 and h2_dust_mid_neg < 0.0 and h2_rad_mid_pos > 0.0
    )

    passed = bool(
        gw_kinetic_sign_exact
        and symplectic_Tr2_exact
        and static_dT1_gen_exact
        and constrained_block1_det_exact
        and cperp2_bi_exact
        and cov_fT_eq_exact
        and all16_radial_identity_exact
        and ell_sym_source_conserved
        and ell_excites_nonzero_torsion
        and both_onshell_bi_17x17_dn_ok
        and vanishing_kinetic_coeff_r_minus4
        and pg_lorentz_zero_dt_exact
        and lorentz_metric_invariant_exact
        and eibi_eq1_exact
        and gr_limit_ok
        and eibi_neg_kap_rad_finite_bounce
        and eibi_neg_kap_dust_finite_bounce
        and eibi_pos_kap_rad_infinite_loitering
        and eibi_physical_H2_positive
    )
    return {
        "module": "P21C",
        "executed_ok": True,
        "passed": passed,
        "fT_perturbation_kill_wall": {
            "gw_kinetic_sign_L_phys_minus_e_fT_exact": gw_kinetic_sign_exact,
            "all_terms_symplectic_Tr2_exact": symplectic_Tr2_exact,
            "general_static_delta1_T_exact": static_dT1_gen_exact,
            "constrained_block1_det_elliptic_exact": constrained_block1_det_exact,
            "cperp2_equals_minus_1_over_2_h_plus_j_exact": cperp2_bi_exact,
            "covariant_fT_field_eq_exact": cov_fT_eq_exact,
            "all16_radial_G11_identity_exact": all16_radial_identity_exact,
            "psi0_elliptic_lorentz_source_conserved_and_nongauge": bool(ell_sym_source_conserved and ell_excites_nonzero_torsion),
            "onshell_bi_17x17_dn_rank_drop_and_psi1_total_source_conserved_exact": both_onshell_bi_17x17_dn_ok,
            "weak_field_kinetic_coeff_16M2_over_r4_exact": vanishing_kinetic_coeff_r_minus4,
            "pg_stealth_zero_dt_kinetic_and_zero_Tprime_exact": pg_lorentz_zero_dt_exact,
        },
        "surviving_local_lorentz_ceilings": {
            "metric_and_R_eff_minusT_plus_B_lorentz_invariant_exact": lorentz_metric_invariant_exact,
            "eibi_aux_metric_and_ricci_friedmann_exact": eibi_eq1_exact,
            "eibi_low_density_gr_friedmann_exact": gr_limit_ok,
            "eibi_neg_kap_radiation_finite_time_bounce_exact": eibi_neg_kap_rad_finite_bounce,
            "eibi_neg_kap_dust_finite_time_bounce_exact": eibi_neg_kap_dust_finite_bounce,
            "eibi_pos_kap_radiation_infinite_time_loitering_exact": eibi_pos_kap_rad_infinite_loitering,
            "eibi_H2_strictly_positive_below_rho_max": eibi_physical_H2_positive,
            "eibi_kapH2_rad_at_x_minus0p5": float(h2_rad_mid_neg),
            "eibi_kapH2_dust_at_x_minus0p5": float(h2_dust_mid_neg),
            "eibi_kapH2_rad_at_x_plus1p5": float(h2_rad_mid_pos),
        },
        "diagnostics": {"all_finite": True},
    }


# =============================================================================
# Independent Non-Circular DOP853 Validator, Formatting, & Main Entrypoint
# =============================================================================

@functools.lru_cache(maxsize=1)
def _independent_strongfield_reference() -> Dict[str, Any]:
    """
    Genuinely independent validator cross-check: uses scipy.integrate.solve_ivp (DOP853,
    rtol=1e-12, atol=1e-13) starting from a distinct outer radius r_out = 60.0 M (never
    calling the production RK4 routines), plus independent closed-form EiBI midpoints.
    """
    r_out_ref = 60.0
    u0 = 1.0 / r_out_ref

    def _schw_dl(rv: float) -> float:
        sq = math.sqrt(rv * (rv - 2.0))
        return sq + 2.0 * math.log(math.sqrt(rv) + math.sqrt(rv - 2.0))

    dl_40_60 = _schw_dl(60.0) - _schw_dl(40.0)

    cap_refs: List[Dict[str, float]] = []
    for lv in (100.0, 10.0, 1.0):
        eps_bi = 1.0 / (2.0 * lv)
        A0 = math.sqrt(1.0 - 2.0 * u0) + eps_bi * (0.8 * (u0 ** 5) + (41.0 / 15.0) * (u0 ** 6))
        B0 = 1.0 / math.sqrt(1.0 - 2.0 * u0) + eps_bi * (-4.0 * (u0 ** 5) - (91.0 / 5.0) * (u0 ** 6))
        w0 = 1.0 / B0
        h0 = w0 / (1.0 - w0)
        j0 = math.sqrt(h0 * h0 - 4.0 / (lv * r_out_ref * r_out_ref))
        s0 = -math.log(1.0 + j0)

        def ode_cap(sv: float, yv: np.ndarray, lam_v: float = lv) -> List[float]:
            rv = float(yv[0])
            opj = math.exp(-sv)
            jv = opj - 1.0
            hv = math.sqrt(jv * jv + 4.0 / (lam_v * rv * rv))
            dr = -rv * (hv + jv) / (opj + hv)
            da = -1.0 / hv
            dl = -((1.0 + hv) / hv) * dr
            return [dr, da, dl]

        def ev_j0(sv: float, yv: np.ndarray) -> float:
            return sv

        def ev_rmin(sv: float, yv: np.ndarray) -> float:
            return float(yv[0]) - 1.0e-5

        ev_rmin.terminal = True  # type: ignore[attr-defined]
        sol = spi.solve_ivp(
            ode_cap, [s0, 500.0], [r_out_ref, math.log(A0), 0.0],
            method="DOP853", rtol=1.0e-12, atol=1.0e-13, dense_output=True, events=[ev_j0, ev_rmin],
        )
        if not sol.success or sol.status != 1 or len(sol.t_events[0]) == 0 or len(sol.t_events[1]) == 0:
            raise RuntimeError(f"DOP853 cap reference failed for lam={lv}")
        # Photon-sphere critical impact parameter b_crit = min(r / A) over s in [s0, 0]
        s_grid = np.linspace(s0, 0.0, 2000)
        y_grid = sol.sol(s_grid)
        b_grid = y_grid[0] / np.exp(y_grid[1])
        idx_m = int(np.argmin(b_grid))
        s_fine = np.linspace(s_grid[max(0, idx_m - 2)], s_grid[min(len(s_grid) - 1, idx_m + 2)], 200)
        y_fine = sol.sol(s_fine)
        b_fine = y_fine[0] / np.exp(y_fine[1])
        jm = int(np.argmin(b_fine))
        r_ph_ref = float(y_fine[0, jm])
        b_crit_ref = float(b_fine[jm])

        r_j0, lnA_j0, l_j0 = [float(x) for x in sol.y_events[0][0]]
        r_e, lnA_e, l_e = [float(x) for x in sol.y_events[1][0]]
        s_e = float(sol.t_events[1][0])
        h_j0 = math.sqrt(4.0 / (lv * r_j0 * r_j0))
        opj_e = math.exp(-s_e)
        j_e = opj_e - 1.0
        h_e = math.sqrt(j_e * j_e + 4.0 / (lv * r_e * r_e))
        sq_e = opj_e / (1.0 + h_e)
        cap_refs.append({
            "r_ph": r_ph_ref,
            "b_crit": b_crit_ref,
            "r_at_j0": r_j0,
            "A_at_j0": math.exp(lnA_j0),
            "B_at_j0": 1.0 + 1.0 / h_j0,
            "T_over_lam_at_j0": 0.5 * (1.0 - 1.0 / ((1.0 + h_j0) ** 2)),
            "dl_j0_to_r1e5": l_e - l_j0,
            "A_at_r1e5": math.exp(lnA_e),
            "B_at_r1e5": 1.0 + 1.0 / h_e,
            "T_over_lam_at_r1e5": 0.5 * (1.0 - sq_e * sq_e),
            "one_minus_2T_over_lam_at_r1e5": sq_e * sq_e,
            "K_r2_over_lam_at_r1e5": _bi_kretschmann_exact(r_e, j_e, h_e) * r_e * r_e / lv,
            "max_cperp2": -1.0 / (2.0 * (h_e + j_e)),
        })

    soft_refs: List[Dict[str, float]] = []
    h_w40 = -40.0 / 41.0
    h_end = -0.9999
    for lv in (100.0, 10.0, 1.0):
        eps_bi = -1.0 / (2.0 * lv)
        A0 = math.sqrt(1.0 - 2.0 * u0) + eps_bi * (0.8 * (u0 ** 5) + (41.0 / 15.0) * (u0 ** 6))
        B0 = 1.0 / math.sqrt(1.0 - 2.0 * u0) + eps_bi * (-4.0 * (u0 ** 5) - (91.0 / 5.0) * (u0 ** 6))
        w0 = 1.0 / B0
        h0 = w0 / (1.0 - w0)

        def ode_soft(hv: float, yv: np.ndarray, lam_v: float = lv) -> List[float]:
            rv = float(yv[0])
            jv = math.sqrt(hv * hv + 4.0 / (lam_v * rv * rv))
            den = jv * (1.0 + jv) * (1.0 + jv + hv) + (jv - hv) * ((jv + hv) ** 2)
            return [rv * hv * (jv + hv) / den, (1.0 + jv + hv) / den, -rv * (1.0 + hv) * (jv + hv) / den]

        sol = spi.solve_ivp(
            ode_soft, [h0, h_end], [r_out_ref, math.log(A0), 0.0],
            method="DOP853", rtol=1.0e-12, atol=1.0e-13, dense_output=True,
        )
        if not sol.success or sol.status != 0 or abs(float(sol.t[-1]) - h_end) > 1.0e-12:
            raise RuntimeError(f"DOP853 soft reference did not reach terminal h={h_end} for lam={lv}")
        h_grid = np.linspace(h0, 0.0, 2000)
        y_grid = sol.sol(h_grid)
        b_grid = y_grid[0] / np.exp(y_grid[1])
        idx_m = int(np.argmin(b_grid))
        h_fine = np.linspace(h_grid[max(0, idx_m - 2)], h_grid[min(len(h_grid) - 1, idx_m + 2)], 200)
        y_fine = sol.sol(h_fine)
        b_fine = y_fine[0] / np.exp(y_fine[1])
        jm = int(np.argmin(b_fine))
        r_ph_ref = float(y_fine[0, jm])
        b_crit_ref = float(b_fine[jm])

        r_th, lnA_th, l_th = [float(x) for x in sol.sol(0.0)]
        r_40, lnA_40, l_40 = [float(x) for x in sol.sol(h_w40)]
        r_e, lnA_e, l_e = [float(x) for x in sol.sol(h_end)]
        j_th = math.sqrt(4.0 / (lv * r_th * r_th))
        j_40 = math.sqrt(h_w40 * h_w40 + 4.0 / (lv * r_40 * r_40))
        sq_40 = (1.0 + j_40) / (1.0 + h_w40)
        j_e = math.sqrt(h_end * h_end + 4.0 / (lv * r_e * r_e))
        u40 = 1.0 / 40.0
        B40 = 1.0 / math.sqrt(1.0 - 2.0 * u40) + eps_bi * (-4.0 * (u40 ** 5) - (91.0 / 5.0) * (u40 ** 6))
        h40 = (1.0 / B40) / (1.0 - 1.0 / B40)
        j40 = math.sqrt(h40 * h40 + 4.0 / (lv * 1600.0))
        soft_refs.append({
            "r_ph": r_ph_ref,
            "b_crit": b_crit_ref,
            "l_throat_40": l_th - dl_40_60,
            "r_throat": r_th,
            "A_at_throat": math.exp(lnA_th),
            "T_over_lam_at_throat": 0.5 * (((1.0 + j_th) ** 2) - 1.0),
            "K_at_throat": _bi_kretschmann_exact(r_th, j_th, 0.0),
            "delta_l_to_w_minus40": l_40 - l_th,
            "r_at_w_minus40": r_40,
            "A_at_w_minus40": math.exp(lnA_40),
            "T_over_lam_at_w_minus40": 0.5 * (sq_40 * sq_40 - 1.0),
            "K_at_w_minus40": _bi_kretschmann_exact(r_40, j_40, h_w40),
            "delta_l_to_h_m0p9999": l_e - l_th,
            "r_at_h_m0p9999": r_e,
            "A_at_h_m0p9999": math.exp(lnA_e),
            "K_at_h_m0p9999": _bi_kretschmann_exact(r_e, j_e, h_end),
            "max_cperp2": -1.0 / (2.0 * (h40 + j40)),
        })

    d_coeff_ref = _numerical_bi_pert_deflection_coeff(eps_test=2.5e-6, n_gl=64)

    def eibi_rad_num(xv: float) -> float:
        s1 = math.sqrt(1.0 + xv)
        s3 = math.sqrt(3.0 - xv)
        num = math.sqrt(3.0) * (s3 ** 3) * (1.0 + xv) * ((xv * xv - 6.0 * xv + 9.0) * s1 + 3.0 * math.sqrt(3.0) * (xv - 1.0) * s3)
        return num / (27.0 * ((xv * xv + 3.0) ** 2))

    def eibi_dust_num(xv: float) -> float:
        return 8.0 * (1.0 + xv) * (xv + 2.0 * math.sqrt(1.0 + xv) - 2.0) / (3.0 * ((xv + 4.0) ** 2))

    return {
        "cap": cap_refs,
        "soft": soft_refs,
        "defl_coeff": d_coeff_ref,
        "eibi_rad_m0p5": eibi_rad_num(-0.5),
        "eibi_dust_m0p5": eibi_dust_num(-0.5),
        "eibi_rad_p1p5": eibi_rad_num(1.5),
    }


def evaluate_run_valid(modules: Dict[str, Any]) -> Tuple[bool, bool, bool, int, int]:
    expected = ("P21A", "P21B", "P21C")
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

    p21a, p21b, p21c = modules["P21A"], modules["P21B"], modules["P21C"]
    refs = _independent_strongfield_reference()

    # --- P21A validation ---
    if not has_exact_keys(
        p21a,
        ("module", "executed_ok", "passed", "pure_tegr_calibration", "horizon_strain_dichotomy", "antisymmetric_grain_torque_lock", "diagnostics"),
    ):
        return all_exec_ok, all_passed, False, passed_count, len(expected)
    a_cal = p21a["pure_tegr_calibration"]
    a_hd = p21a["horizon_strain_dichotomy"]
    a_tq = p21a["antisymmetric_grain_torque_lock"]
    a_dg = p21a["diagnostics"]
    if not (
        has_exact_keys(
            a_cal,
            (
                "static_good_tetrad_el_zero", "pg_good_tetrad_el_zero", "R_equals_minusT_plus_B_exact",
                "kretschmann_schw_exact", "schw_2pn_extracted", "schw_2pn_exact_15pi_over_4",
                "schw_2pn_rel_err", "schw_b_crit_exact",
            ),
        )
        and has_exact_keys(
            a_hd,
            (
                "static_T_closed_form_exact", "static_T_diverges_inv_sqrt_at_horizon",
                "pg_T_identically_zero_outside_origin", "pg_t2_and_v2_equal_minus_9M_over_2r3_and_a2_zero",
                "pg_abs_t2_v2_at_horizon_M1",
            ),
        )
        and has_exact_keys(
            a_tq,
            (
                "naive_diagonal_tetrad_nonzero_count", "static_good_tetrad_nonzero_count",
                "pg_good_tetrad_nonzero_count", "naive_diagonal_fails_12",
                "static_good_all_zero", "pg_good_forces_E01_minus_v_over_r_Tprime_zero",
            ),
        )
        and has_exact_keys(a_dg, ("all_finite",))
    ):
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    a_ok = False
    if all(is_finite_real(a_cal[k]) for k in ("schw_2pn_extracted", "schw_2pn_exact_15pi_over_4", "schw_2pn_rel_err", "schw_b_crit_exact")) and is_finite_real(a_hd["pg_abs_t2_v2_at_horizon_M1"]):
        c2_ext = float(a_cal["schw_2pn_extracted"])
        c2_ex = float(a_cal["schw_2pn_exact_15pi_over_4"])
        c2_re = float(a_cal["schw_2pn_rel_err"])
        if abs(c2_ex - TWO_PN_GR) < 1.0e-14 and c2_ex > 1.0:
            re_ref = abs(c2_ext - TWO_PN_GR) / TWO_PN_GR
            re_st = abs(c2_ext - c2_ex) / c2_ex
            a_ok = bool(
                a_cal["static_good_tetrad_el_zero"] is True
                and a_cal["pg_good_tetrad_el_zero"] is True
                and a_cal["R_equals_minusT_plus_B_exact"] is True
                and a_cal["kretschmann_schw_exact"] is True
                and abs(float(a_cal["schw_b_crit_exact"]) - B_CRIT_GR) < 1.0e-14
                and 0.0 <= c2_re < 1.0e-9
                and 0.0 <= re_ref < 1.0e-9
                and 0.0 <= re_st < 1.0e-9
                and abs(c2_re - re_ref) < 1.0e-14
                and a_hd["static_T_closed_form_exact"] is True
                and a_hd["static_T_diverges_inv_sqrt_at_horizon"] is True
                and a_hd["pg_T_identically_zero_outside_origin"] is True
                and a_hd["pg_t2_and_v2_equal_minus_9M_over_2r3_and_a2_zero"] is True
                and abs(float(a_hd["pg_abs_t2_v2_at_horizon_M1"]) - 0.5625) < 1.0e-14
                and is_strict_int(a_tq["naive_diagonal_tetrad_nonzero_count"]) and a_tq["naive_diagonal_tetrad_nonzero_count"] == 1
                and is_strict_int(a_tq["static_good_tetrad_nonzero_count"]) and a_tq["static_good_tetrad_nonzero_count"] == 0
                and is_strict_int(a_tq["pg_good_tetrad_nonzero_count"]) and a_tq["pg_good_tetrad_nonzero_count"] == 1
                and a_tq["naive_diagonal_fails_12"] is True
                and a_tq["static_good_all_zero"] is True
                and a_tq["pg_good_forces_E01_minus_v_over_r_Tprime_zero"] is True
                and a_dg["all_finite"] is True
            )

    # --- P21B validation ---
    if not has_exact_keys(
        p21b,
        ("module", "executed_ok", "passed", "weak_field_1pn_2pn_immunity", "born_infeld_cap_branch", "born_infeld_soft_branch", "pg_positive_strain_control", "diagnostics"),
    ):
        return all_exec_ok, all_passed, False, passed_count, len(expected)
    b_wf = p21b["weak_field_1pn_2pn_immunity"]
    b_cap = p21b["born_infeld_cap_branch"]
    b_soft = p21b["born_infeld_soft_branch"]
    b_pg = p21b["pg_positive_strain_control"]
    b_dg = p21b["diagnostics"]
    if not (
        has_exact_keys(
            b_wf,
            (
                "fT_static_euler_lagrange_ode_exact", "bi_regular_jh_constraint_and_ode_exact",
                "cap_asymptotic_K_r2_over_lam_equals_8_exact", "soft_throat_dl_dh_regular_exact",
                "zero_shift_at_u1_to_u4_1pn_2pn_exact", "leading_u5_to_u7_metric_shifts_exact",
                "leading_deflection_coeff_minus_128_over_15_exact", "leading_deflection_coeff_num",
                "leading_deflection_coeff_rel_err",
            ),
        )
        and has_exact_keys(b_pg, ("T_pg_drops_out_as_boundary_term_exact", "schw_v_sqrt_2M_over_r_incompatible"))
        and has_exact_keys(b_dg, ("all_finite",))
        and isinstance(b_cap, list) and len(b_cap) == 3
        and isinstance(b_soft, list) and len(b_soft) == 3
    ):
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    wf_ok = False
    if is_finite_real(b_wf["leading_deflection_coeff_num"]) and is_finite_real(b_wf["leading_deflection_coeff_rel_err"]):
        dnum = float(b_wf["leading_deflection_coeff_num"])
        dre = float(b_wf["leading_deflection_coeff_rel_err"])
        dre_calc = abs(dnum - DEFLECTION_BI_COEFF) / abs(DEFLECTION_BI_COEFF)
        wf_ok = bool(
            b_wf["fT_static_euler_lagrange_ode_exact"] is True
            and b_wf["bi_regular_jh_constraint_and_ode_exact"] is True
            and b_wf["cap_asymptotic_K_r2_over_lam_equals_8_exact"] is True
            and b_wf["soft_throat_dl_dh_regular_exact"] is True
            and b_wf["zero_shift_at_u1_to_u4_1pn_2pn_exact"] is True
            and b_wf["leading_u5_to_u7_metric_shifts_exact"] is True
            and b_wf["leading_deflection_coeff_minus_128_over_15_exact"] is True
            and 0.0 <= dre < 1.0e-9
            and 0.0 <= dre_calc < 1.0e-9
            and abs(dre - dre_calc) < 1.0e-14
            and abs(dnum - refs["defl_coeff"]) < 1.0e-8
        )

    req_cap = (
        "lam", "r_ph", "b_crit", "b_crit_rel_shift",
        "r_at_j0", "A_at_j0", "B_at_j0", "T_over_lam_at_j0",
        "r_terminal", "dl_j0_to_r1e5", "A_at_r1e5", "B_at_r1e5", "T_over_lam_at_r1e5",
        "one_minus_2T_over_lam_at_r1e5",
        "K_r2_over_lam_at_r1e5", "max_cperp2_along_profile", "max_normalized_el_residual",
    )
    cap_ok = True
    for row, ref, elam in zip(b_cap, refs["cap"], (100.0, 10.0, 1.0)):
        if not has_exact_keys(row, req_cap) or not all(is_finite_real(row[k]) for k in req_cap):
            cap_ok = False
            break
        bc = float(row["b_crit"])
        bsh = float(row["b_crit_rel_shift"])
        bsh_c = (bc - B_CRIT_GR) / B_CRIT_GR
        if not (
            float(row["lam"]) == elam
            and float(row["r_terminal"]) == 1.0e-5
            and abs(float(row["r_ph"]) - ref["r_ph"]) < 1.0e-3
            and abs(bc - ref["b_crit"]) < 5.0e-5
            and abs(bsh - bsh_c) < 1.0e-13
            and bsh < 0.0 and bsh_c < 0.0
            and 1.5 < float(row["r_at_j0"]) < 2.0
            and abs(float(row["r_at_j0"]) - ref["r_at_j0"]) < 1.0e-4
            and float(row["A_at_j0"]) > 0.04
            and abs(float(row["A_at_j0"]) - ref["A_at_j0"]) < 1.0e-4
            and float(row["B_at_j0"]) > 1.0
            and abs(float(row["B_at_j0"]) - ref["B_at_j0"]) < 1.0e-3
            and 0.0 < float(row["T_over_lam_at_j0"]) < 0.5
            and abs(float(row["T_over_lam_at_j0"]) - ref["T_over_lam_at_j0"]) < 1.0e-4
            and float(row["dl_j0_to_r1e5"]) > 2.0
            and abs(float(row["dl_j0_to_r1e5"]) - ref["dl_j0_to_r1e5"]) < 5.0e-4
            and float(row["A_at_r1e5"]) > 0.0
            and float(row["A_at_r1e5"]) < float(row["A_at_j0"])
            and abs(float(row["A_at_r1e5"]) - ref["A_at_r1e5"]) <= 5.0e-3 * ref["A_at_r1e5"]
            and float(row["B_at_r1e5"]) > 1.0
            and abs(float(row["B_at_r1e5"]) - ref["B_at_r1e5"]) < 1.0e-5
            and 0.0 < float(row["T_over_lam_at_r1e5"]) <= 0.5
            and abs(float(row["T_over_lam_at_r1e5"]) - ref["T_over_lam_at_r1e5"]) < 1.0e-7
            and float(row["one_minus_2T_over_lam_at_r1e5"]) > 0.0
            and abs(float(row["one_minus_2T_over_lam_at_r1e5"]) - ref["one_minus_2T_over_lam_at_r1e5"]) <= 5.0e-2 * ref["one_minus_2T_over_lam_at_r1e5"]
            and abs(float(row["T_over_lam_at_r1e5"]) - 0.5 * (1.0 - float(row["one_minus_2T_over_lam_at_r1e5"]))) <= 1.0e-15
            and abs(float(row["K_r2_over_lam_at_r1e5"]) - ref["K_r2_over_lam_at_r1e5"]) < 1.0e-4
            and float(row["max_cperp2_along_profile"]) < 0.0
            and abs(float(row["max_cperp2_along_profile"]) - ref["max_cperp2"]) <= 1.0e-3 * abs(ref["max_cperp2"])
            and 0.0 < float(row["max_normalized_el_residual"]) < 1.0e-4
        ):
            cap_ok = False
            break
    if cap_ok:
        sh0 = float(b_cap[0]["b_crit_rel_shift"])
        sh1 = float(b_cap[1]["b_crit_rel_shift"])
        sh0_c = (float(b_cap[0]["b_crit"]) - B_CRIT_GR) / B_CRIT_GR
        sh1_c = (float(b_cap[1]["b_crit"]) - B_CRIT_GR) / B_CRIT_GR
        if not (sh1 < -1.0e-6 and sh1_c < -1.0e-6 and all(abs(x0 / x1 - 0.1) < 0.01 for x0 in (sh0, sh0_c) for x1 in (sh1, sh1_c))):
            cap_ok = False

    req_soft = (
        "lam", "r_ph", "b_crit", "b_crit_rel_shift",
        "l_throat", "r_throat", "A_at_throat", "T_over_lam_at_throat", "K_at_throat",
        "delta_l_to_w_minus40", "r_at_w_minus40", "A_at_w_minus40", "T_over_lam_at_w_minus40", "K_at_w_minus40",
        "delta_l_to_h_m0p9999", "r_at_h_m0p9999", "A_at_h_m0p9999", "K_at_h_m0p9999",
        "max_cperp2_along_profile", "max_normalized_el_residual",
    )
    soft_ok = True
    for row, ref, elam in zip(b_soft, refs["soft"], (100.0, 10.0, 1.0)):
        if not has_exact_keys(row, req_soft) or not all(is_finite_real(row[k]) for k in req_soft):
            soft_ok = False
            break
        bc = float(row["b_crit"])
        bsh = float(row["b_crit_rel_shift"])
        bsh_c = (bc - B_CRIT_GR) / B_CRIT_GR
        if not (
            float(row["lam"]) == elam
            and abs(float(row["r_ph"]) - ref["r_ph"]) < 1.0e-3
            and abs(bc - ref["b_crit"]) < 5.0e-5
            and abs(bsh - bsh_c) < 1.0e-13
            and bsh > 0.0 and bsh_c > 0.0
            and 2.0 < float(row["r_throat"]) < float(row["r_at_w_minus40"]) < float(row["r_at_h_m0p9999"])
            and float(row["A_at_throat"]) > float(row["A_at_w_minus40"]) > float(row["A_at_h_m0p9999"]) > 0.004
            and 0.0 < float(row["T_over_lam_at_throat"]) < float(row["T_over_lam_at_w_minus40"])
            and 0.0 < float(row["K_at_throat"]) < float(row["K_at_w_minus40"]) < float(row["K_at_h_m0p9999"])
            and 0.0 < float(row["delta_l_to_w_minus40"]) < float(row["delta_l_to_h_m0p9999"]) < 0.5
            and abs(float(row["l_throat"]) - ref["l_throat_40"]) < 1.0e-3
            and abs(float(row["r_throat"]) - ref["r_throat"]) < 1.0e-4
            and abs(float(row["A_at_throat"]) - ref["A_at_throat"]) < 1.0e-4
            and abs(float(row["T_over_lam_at_throat"]) - ref["T_over_lam_at_throat"]) <= 1.0e-3 * ref["T_over_lam_at_throat"]
            and abs(float(row["K_at_throat"]) - ref["K_at_throat"]) <= 1.0e-3 * ref["K_at_throat"]
            and abs(float(row["delta_l_to_w_minus40"]) - ref["delta_l_to_w_minus40"]) < 1.0e-4
            and abs(float(row["r_at_w_minus40"]) - ref["r_at_w_minus40"]) < 1.0e-4
            and abs(float(row["A_at_w_minus40"]) - ref["A_at_w_minus40"]) < 1.0e-4
            and abs(float(row["T_over_lam_at_w_minus40"]) - ref["T_over_lam_at_w_minus40"]) <= 1.0e-3 * ref["T_over_lam_at_w_minus40"]
            and abs(float(row["K_at_w_minus40"]) - ref["K_at_w_minus40"]) <= 1.0e-3 * ref["K_at_w_minus40"]
            and abs(float(row["delta_l_to_h_m0p9999"]) - ref["delta_l_to_h_m0p9999"]) < 1.0e-4
            and abs(float(row["r_at_h_m0p9999"]) - ref["r_at_h_m0p9999"]) < 1.0e-4
            and abs(float(row["A_at_h_m0p9999"]) - ref["A_at_h_m0p9999"]) < 1.0e-4
            and float(row["K_at_h_m0p9999"]) > 1.0e20
            and abs(float(row["K_at_h_m0p9999"]) - ref["K_at_h_m0p9999"]) <= 1.0e-3 * ref["K_at_h_m0p9999"]
            and float(row["max_cperp2_along_profile"]) < 0.0
            and abs(float(row["max_cperp2_along_profile"]) - ref["max_cperp2"]) <= 1.0e-3 * abs(ref["max_cperp2"])
            and 0.0 < float(row["max_normalized_el_residual"]) < 1.0e-4
        ):
            soft_ok = False
            break
    if soft_ok:
        sh0 = float(b_soft[0]["b_crit_rel_shift"])
        sh1 = float(b_soft[1]["b_crit_rel_shift"])
        sh0_c = (float(b_soft[0]["b_crit"]) - B_CRIT_GR) / B_CRIT_GR
        sh1_c = (float(b_soft[1]["b_crit"]) - B_CRIT_GR) / B_CRIT_GR
        if not (sh1 > 1.0e-6 and sh1_c > 1.0e-6 and all(abs(x0 / x1 - 0.1) < 0.01 for x0 in (sh0, sh0_c) for x1 in (sh1, sh1_c))):
            soft_ok = False

    b_ok = bool(
        wf_ok
        and cap_ok
        and soft_ok
        and b_pg["T_pg_drops_out_as_boundary_term_exact"] is True
        and b_pg["schw_v_sqrt_2M_over_r_incompatible"] is True
        and b_dg["all_finite"] is True
    )

    # --- P21C validation ---
    if not has_exact_keys(
        p21c,
        ("module", "executed_ok", "passed", "fT_perturbation_kill_wall", "surviving_local_lorentz_ceilings", "diagnostics"),
    ):
        return all_exec_ok, all_passed, False, passed_count, len(expected)
    c_kw = p21c["fT_perturbation_kill_wall"]
    c_sv = p21c["surviving_local_lorentz_ceilings"]
    c_dg = p21c["diagnostics"]
    if not (
        has_exact_keys(
            c_kw,
            (
                "gw_kinetic_sign_L_phys_minus_e_fT_exact", "all_terms_symplectic_Tr2_exact",
                "general_static_delta1_T_exact", "constrained_block1_det_elliptic_exact",
                "cperp2_equals_minus_1_over_2_h_plus_j_exact", "covariant_fT_field_eq_exact",
                "all16_radial_G11_identity_exact", "psi0_elliptic_lorentz_source_conserved_and_nongauge",
                "onshell_bi_17x17_dn_rank_drop_and_psi1_total_source_conserved_exact", "weak_field_kinetic_coeff_16M2_over_r4_exact",
                "pg_stealth_zero_dt_kinetic_and_zero_Tprime_exact",
            ),
        )
        and has_exact_keys(
            c_sv,
            (
                "metric_and_R_eff_minusT_plus_B_lorentz_invariant_exact", "eibi_aux_metric_and_ricci_friedmann_exact",
                "eibi_low_density_gr_friedmann_exact", "eibi_neg_kap_radiation_finite_time_bounce_exact",
                "eibi_neg_kap_dust_finite_time_bounce_exact", "eibi_pos_kap_radiation_infinite_time_loitering_exact",
                "eibi_H2_strictly_positive_below_rho_max",
                "eibi_kapH2_rad_at_x_minus0p5", "eibi_kapH2_dust_at_x_minus0p5", "eibi_kapH2_rad_at_x_plus1p5",
            ),
        )
        and has_exact_keys(c_dg, ("all_finite",))
    ):
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    c_ok = bool(
        all(c_kw[k] is True for k in c_kw)
        and c_sv["metric_and_R_eff_minusT_plus_B_lorentz_invariant_exact"] is True
        and c_sv["eibi_aux_metric_and_ricci_friedmann_exact"] is True
        and c_sv["eibi_low_density_gr_friedmann_exact"] is True
        and c_sv["eibi_neg_kap_radiation_finite_time_bounce_exact"] is True
        and c_sv["eibi_neg_kap_dust_finite_time_bounce_exact"] is True
        and c_sv["eibi_pos_kap_radiation_infinite_time_loitering_exact"] is True
        and c_sv["eibi_H2_strictly_positive_below_rho_max"] is True
        and is_finite_real(c_sv["eibi_kapH2_rad_at_x_minus0p5"])
        and is_finite_real(c_sv["eibi_kapH2_dust_at_x_minus0p5"])
        and is_finite_real(c_sv["eibi_kapH2_rad_at_x_plus1p5"])
        and float(c_sv["eibi_kapH2_rad_at_x_minus0p5"]) < 0.0
        and float(c_sv["eibi_kapH2_dust_at_x_minus0p5"]) < 0.0
        and float(c_sv["eibi_kapH2_rad_at_x_plus1p5"]) > 0.0
        and abs(float(c_sv["eibi_kapH2_rad_at_x_minus0p5"]) - refs["eibi_rad_m0p5"]) < 1.0e-13
        and abs(float(c_sv["eibi_kapH2_dust_at_x_minus0p5"]) - refs["eibi_dust_m0p5"]) < 1.0e-13
        and abs(float(c_sv["eibi_kapH2_rad_at_x_plus1p5"]) - refs["eibi_rad_p1p5"]) < 1.0e-13
        and c_dg["all_finite"] is True
    )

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
    if results["probe"] != "Probe 21" or results["script"] != exp_script_val or results["script_sha256"] != exp_sha_val:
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
    a, b, c = m["P21A"], m["P21B"], m["P21C"]
    ov = results["overall"]
    a_cal, a_hd, a_tq = a["pure_tegr_calibration"], a["horizon_strain_dichotomy"], a["antisymmetric_grain_torque_lock"]
    b_wf = b["weak_field_1pn_2pn_immunity"]
    c0, c1, c2 = b["born_infeld_cap_branch"]
    s0, s1, s2 = b["born_infeld_soft_branch"]
    c_kw, c_sv = c["fT_perturbation_kill_wall"], c["surviving_local_lorentz_ceilings"]

    lines = [
        "=== Probe 21: Strong-Field Flat-Brane (W = 0) Teleparallel Horizon Dichotomy & Born-Infeld Ceiling Kill Test ===",
        f"script_sha256: {results['script_sha256']}",
        "",
        f"[P21A] Horizon Strain Dichotomy, Grain-Torque Lock, & Pure-TEGR Calibration: {'PASS' if a['passed'] else 'FAIL'}",
        f"  TEGR calibration: static/PG EL=0 ({a_cal['static_good_tetrad_el_zero']}, {a_cal['pg_good_tetrad_el_zero']}), R=-T+B ({a_cal['R_equals_minusT_plus_B_exact']}), K=48M^2/r^6 ({a_cal['kretschmann_schw_exact']}), 2PN={a_cal['schw_2pn_extracted']:.10f} vs 15pi/4={a_cal['schw_2pn_exact_15pi_over_4']:.10f} (rel err={a_cal['schw_2pn_rel_err']:.2e})",
        f"  Horizon dichotomy: static T->+oo at r->2M ({a_hd['static_T_diverges_inv_sqrt_at_horizon']}); PG flat-slice T==0 identically ({a_hd['pg_T_identically_zero_outside_origin']}) with finite t^2=v^2=-9M/(2r^3) (|strain(2M)|={a_hd['pg_abs_t2_v2_at_horizon_M1']:.4f}, a^2=0)",
        f"  Antisymmetric f(T) torque lock: naive diag={a_tq['naive_diagonal_tetrad_nonzero_count']} nonzero, static good={a_tq['static_good_tetrad_nonzero_count']}, PG good={a_tq['pg_good_tetrad_nonzero_count']} (E_[01]=-v/r -> forces T=const, stealth T=0)",
        "",
        f"[P21B] Complete Born-Infeld f(T) Interiors (cap vs. soft) & PG Strain Control: {'PASS' if b['passed'] else 'FAIL'}",
        f"  Weak-field immunity: ZERO 1PN/2PN shift ({b_wf['zero_shift_at_u1_to_u4_1pn_2pn_exact']}), O(u^5..u^7) exact ({b_wf['leading_u5_to_u7_metric_shifts_exact']}), deflection coeff={b_wf['leading_deflection_coeff_num']:.8f} vs -128/15 (rel err={b_wf['leading_deflection_coeff_rel_err']:.2e})",
        f"  BI cap (f''>0, k=-1/lam): photon-sphere b_crit shift {100*c0['b_crit_rel_shift']:+.4f}%/{100*c1['b_crit_rel_shift']:+.4f}%/{100*c2['b_crit_rel_shift']:+.4f}% (lam=100/10/1); regular j=0 at r={c0['r_at_j0']:.4f}/{c1['r_at_j0']:.4f}/{c2['r_at_j0']:.4f} continues to r=1e-5 with NO horizon (B->1, A={c0['A_at_r1e5']:.2e}/{c1['A_at_r1e5']:.2e}/{c2['A_at_r1e5']:.4f} > 0, T/lam->0.5), ending in softened NAKED SINGULARITY K*r^2/lam={c0['K_r2_over_lam_at_r1e5']:.4f}/{c1['K_r2_over_lam_at_r1e5']:.4f}/{c2['K_r2_over_lam_at_r1e5']:.4f} -> 8",
        f"  BI soft (f''<0, k=+1/lam): photon-sphere b_crit shift {100*s0['b_crit_rel_shift']:+.4f}%/{100*s1['b_crit_rel_shift']:+.4f}%/{100*s2['b_crit_rel_shift']:+.4f}%; smooth throat r_th={s0['r_throat']:.4f}/{s1['r_throat']:.4f}/{s2['r_throat']:.4f} (A={s0['A_at_throat']:.4f}/{s1['A_at_throat']:.4f}/{s2['A_at_throat']:.4f}, K_th={s2['K_at_throat']:.2f} at lam=1), approaching finite-radius NAKED SINGULARITY (sampled at h=-0.9999: Delta_l={s0['delta_l_to_h_m0p9999']:.4f}/{s1['delta_l_to_h_m0p9999']:.4f}/{s2['delta_l_to_h_m0p9999']:.4f}, A={s0['A_at_h_m0p9999']:.4f}/{s1['A_at_h_m0p9999']:.4f}/{s2['A_at_h_m0p9999']:.4f} > 0, K={s2['K_at_h_m0p9999']:.2e} at lam=1)",
        f"  PG positive strain L=T+c4(v^2)^2: T_PG drops out ({b['pg_positive_strain_control']['T_pg_drops_out_as_boundary_term_exact']}), incompatible with v=sqrt(2M/r) ({b['pg_positive_strain_control']['schw_v_sqrt_2M_over_r_incompatible']})",
        "",
        f"[P21C] Full 17x17 Consistent-Order On-Shell Eikonal Kill Wall & Surviving Ceilings: {'PASS' if c['passed'] else 'FAIL'}",
        f"  All-terms local-Lorentz & on-shell 17x17 Douglis-Nirenberg symbol: GW sign ({c_kw['gw_kinetic_sign_L_phys_minus_e_fT_exact']}), exact symplectic Tr2 ({c_kw['all_terms_symplectic_Tr2_exact']}), constrained Block1 det ({c_kw['constrained_block1_det_elliptic_exact']}), on-shell BI 17x17 rank drop (12->10) & psi=1 total-source conservation for BOTH cap & soft ({c_kw['onshell_bi_17x17_dn_rank_drop_and_psi1_total_source_conserved_exact']}), exact c_perp^2 = -1/(2*(h+j)) < 0 everywhere ({c_kw['cperp2_equals_minus_1_over_2_h_plus_j_exact']}) -> ELLIPTIC INSTABILITY kills BOTH BI branches!",
        f"  Weak-field kinetic coeff C_t^2~16M^2/r^4 ({c_kw['weak_field_kinetic_coeff_16M2_over_r4_exact']}); PG stealth zero d_t kinetic & T'=0 ({c_kw['pg_stealth_zero_dt_kinetic_and_zero_Tprime_exact']})",
        f"  Survivors: R_eff=-T+B_div Lorentz-invariant ({c_sv['metric_and_R_eff_minusT_plus_B_lorentz_invariant_exact']}); EiBI Palatini ceiling (0 extra DOFs, GR limit={c_sv['eibi_low_density_gr_friedmann_exact']}) has FINITE-proper-time bounce at x=-1 (kap<0) for rad & dust ({c_sv['eibi_neg_kap_radiation_finite_time_bounce_exact']}, {c_sv['eibi_neg_kap_dust_finite_time_bounce_exact']}) vs. INFINITE-proper-time loitering at x=3 (kap>0, rad: {c_sv['eibi_pos_kap_radiation_infinite_time_loitering_exact']})",
        "  Scope note: spherical symmetry, high-k 16-component eikonal perturbations on static on-shell backgrounds, and homogeneous collapsing cores (vacuum EiBI retains Schwarzschild's central singularity); Kerr tetrads, 3+1D coupled matter+EiBI collapse, spin-1/2 axial torsion (Item 3), and CC balance (Item 4) remain open.",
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


def main() -> int:
    t0 = time.perf_counter()
    script_sha = compute_script_sha256(SCRIPT_PATH)

    modules = {
        "P21A": run_p21a_horizon_dichotomy_and_torque_lock(),
        "P21B": run_p21b_born_infeld_strongfield_and_pg_control(),
        "P21C": run_p21c_strongfield_ghost_wall_and_survivors(),
    }
    all_exec_ok, all_passed, run_valid, passed_count, mod_count = evaluate_run_valid(modules)
    elapsed = time.perf_counter() - t0

    results: Dict[str, Any] = {
        "probe": "Probe 21",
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
        sys.stderr.write("ERROR: Probe 21 failed strict record validation before staging outputs.\n")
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
