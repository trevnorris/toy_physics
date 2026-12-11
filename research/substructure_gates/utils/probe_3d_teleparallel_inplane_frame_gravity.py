#!/usr/bin/env python3
"""
Probe 19: In-Plane (W = 0) Teleparallel Frame Gravity -- Local-Lorentz Uniqueness,
          Full 16-Component Helicity/Hamiltonian Stability, & Linearized GR Equivalence
========================================================================================

Verifies the linearized 3+1D Teleparallel ("flat brane, twisted local grain frames", with
out-of-plane displacement W = 0 imposed in this in-plane preparation) gravity mechanism in
(-, +, +, +) signature (eta = diag(-1, +1, +1, +1)), starting from a perturbed coframe
e^a_mu = delta^a_mu + phi^a_mu (lowered phi_{a mu} = eta_{ab} phi^b_mu, metric perturbation
h_{mu nu} = phi_{mu nu} + phi_{nu mu}, local 4D orientation perturbation
w_{mu nu} = (1/2)(phi_{mu nu} - phi_{nu mu}), torsion T_{a mu nu} = d_mu phi_{a nu} - d_nu phi_{a mu})
and the general 3-parameter parity-even quadratic New General Relativity (NGR) Lagrangian
(with overall positive gravitational stiffness 1/(16 pi G)):

    L_NGR = -(c1 * I1 + c2 * I2 + c3 * I3),
      I1 = T_{a mu nu} T^{a mu nu},  I2 = T_{a mu nu} T^{mu a nu},  I3 = T^mu_{mu nu} T_lam^{lam nu}.

Parameterizing the healthy luminal +/x tensor normalization 2 c1 + c2 = 1 by
A = 4 c1 - 2 c2 and B = 2 c1 + c2 + c3 = 1 + c3 (so c1 = (A+2)/8, c2 = (2-A)/4, c3 = B-1):

  P19A: Local-Lorentz Uniqueness, Full 16-Component Helicity/Hamiltonian Stability,
        & Position-Space Equivalence to Fierz-Pauli:
        (1) On a common generic 4D wavevector k_mu over all 6 antisymmetric local grain rotations
            w_{a mu}, L_NGR(w) == 0 identically iff c2 = 2 c1 and c3 = -4 c1 (TEGR line 1/4:1/2:-1).
            In position space, L_TEGR(w) is a nontrivial total divergence (nonzero pointwise, e.g.
            w_{12} = x^1, w_{32} = x^3 gives L_TEGR = +2, while all 16 Euler-Lagrange equations vanish).
        (2) Full 16x16 Hessian for k = (k0, 0, 0, k3) decouples identically into 5 SO(2) helicity
            blocks for ALL (c1, c2, c3): tensor(2) + pseudoscalar(1) + scalar(5) + vecX(4) + vecY(4).
            - Pseudoscalar (0^-, r_3): L_pseudo = A (dot_r3^2 - (d_z r3)^2), so no pseudoscalar
              ghost requires A >= 0 (which enforces c1 = (A+2)/8 >= 1/4 > 0).
            - Vector (+/-1, 4x4, k3 != 0): fixing exact linearized diffeomorphism gauge p_{13} = 0 and solving
              the exact non-dynamical spatial constraint p_{10} (d^2 L / dp_{10}^2 = 4 c1 k3^2 != 0) yields the
              canonical Hamiltonian density H_vec = (1/2) qdot^T K qdot + (1/2) (d_z q)^T G (d_z q) on q = (p_{01}, p_{31}) with
                K = diag(-2 B,  4 A / (A + 2)),    G = diag(-4 A / (A + 2),  +2 B).
              Because K_{00} G_{11} = -4 B^2 < 0 and K_{11} G_{00} = -(4 A/(A+2))^2 < 0, H_vec is
              NEVER bounded below (positive-definite) for any A != 0, B != 0 (A != -2, covering all four
              nonzero quadrants). Thus a ghost-free pseudoscalar + bounded-below vector Hamiltonian forces A = 0 OR B = 0!
            - Isolated boost/space slice identity L(b_1) = -B dot_b1^2 + A (d_z b_1)^2,
              L(r_1) = +A dot_r1^2 - B (d_z r_1)^2 is also verified as the algebraic origin of (A, B).
        (3) Full 16-component position-space equivalence (zero gauge fixing, zero plane-wave assumption):
            evaluating literal sp.diff on L_TEGR(1/4, 1/2, -1) - L_FP(h) over all 64 symbolic first
            derivatives P_{lam a mu} and all 160 symmetric second derivatives Q_{lam sig a mu} yields
            16/16 identically zero Euler-Lagrange residuals with 64/64 nonzero canonical-momentum
            difference entries (nontrivial boundary divergence d_mu B^mu), plus generic 4D plane-wave match.

  P19B: Complete Branch Classification (TEGR vs. Type-2 Positive Elasticity c3 = +1 vs. Type-3 Axial),
        Static gamma_PPN, & In-Plane (W = 0) +/x Shear Waves:
        (1) Full 5-mode scalar sector (Phi, Psi, E_3, S, b_3) with exact diff invariance (xi_0, xi_3):
            for k3 != 0, fixing exact Newtonian gauge E_3 = S = 0 (gauge determinant -k3^2/2) while
            KEEPING the antisymmetric longitudinal boost b_3 and eliminating constraints (Phi, b_3)
            (elimination determinant -4 k3^4 B^2) yields for all (c1, c2, c3) with 2 c1 + c2 + c3 != 0
            and (2 c1 + c2)(2 c1 + c2 + 3 c3) != 0:
              L_eff^scalar(Psi) = [2 (2 c1 + c2)(2 c1 + c2 + 3 c3) / (2 c1 + c2 + c3)] (dot_Psi^2 - (d_z Psi)^2).
            - At TEGR (A = 0, B = 0: 1/4, 1/2, -1): scalar Hessian rank drops from 3 to 2 (0 propagating
              scalar modes; Phi acts as a Lagrange multiplier giving nabla^2 Psi = 4 pi G rho,
              gamma_PPN = +1, c_eff(Phi) = -2 matching attractive Newtonian -1/(8 pi G)|grad Phi|^2 - rho Phi).
            - At Type-2 positive elasticity (A = 0, B = 2: 1/4, 1/2, +1): vector sector is a pure
              1+1D field-strength constraint -(c3+1)(k0 p_{01} - k3 p_{31})^2 (0 vector dof), while the
              full 5-mode scalar sector propagates 1 extra healthy-sign (+4) massless LUMINAL Spin-0
              scalar gravity wave at speed 1.0 c (on-shell k0 = k3 with Phi = -Psi, b_3 = 2 Psi verified
              directly against ALL 16/16 EL equations; off-shell the Psi equation remains). Note:
              restricting artificially to b_3 = 0 combines the diagonal vacuum Phi equation (Phi = Psi for
              k3 != 0) with the antisymmetric EL equation dL/db_3 = -4 k0 k3 (Phi + Psi) = 0, forcing
              k0 Psi = 0 and killing any diagonal-only traveling wave.
            - Static pressureless (P = 0, standard decaying BCs) sourced PPN sector:
                gamma_PPN = c3 / (2 c1 + c2 + 2 c3),
                c_eff(Phi) = -(2 c1 + c2)(2 c1 + c2 + 3 c3) / (2 c1 + c2 + 2 c3).
              Here 2 c1 + c2 + 2 c3 != 0 is required for a FINITE ratio gamma_PPN = Psi / Phi and
              finite c_eff(Phi) (at 2 c1 + c2 + 2 c3 = 0, e.g. c3 = -1/2 on 2 c1 + c2 = 1, the static
              (Phi, Psi) Hessian remains invertible with det = -4, so rho != 0 IS supported via Phi = 0
              and nabla^2 Psi = 8 pi G rho while Psi/Phi is undefined), whereas (2 c1 + c2)(2 c1 + c2 + 3 c3) != 0
              is required for the static (Phi, Psi) system to support a mass source rho != 0 (at the
              degenerate point c3 = -1/3 on 2 c1 + c2 = 1, L_stat = -(2/3)|grad(Phi + Psi)|^2 has identical
              Phi/Psi variations, genuinely forcing rho = 0!).
              On the A = 0 line (1/4, 1/2, c3), EVERY finite non-negative c3 >= 0 satisfies
              0 <= gamma_PPN(c3) = c3/(1 + 2 c3) < 1/2 (strict infimum distance from unity as c3 -> +oo
              is 21,739.13 in units of Cassini's reported 1-sigma uncertainty sigma_Cassini = 2.3e-5,
              proving c3 < 0 is mandatory to approach gamma_PPN = 1!). Specifically c3 = +1 stays
              statically attractive (c_eff = -4/3, G_eff = 3 G / 2) but crashes gamma_PPN to +1/3
              (distance from unity = 28,985.5 in units of sigma_Cassini = 2.3e-5, Bertotti et al. 2003).
            - At Type-3 axial branch (B = 0, A > 0): 0 vector dof, 0 scalar dof (gamma_PPN = 1), and
              1 extra healthy massless luminal axial-torsion pseudoscalar mode +A (dot_r3^2 - (d_z r3)^2),
              eliminated uniquely at TEGR (A = B = 0).
        (2) Pure in-plane (W = 0 imposed) +/x shear waves h_{11} = -h_{22} = 2 h_+, h_{12} = 2 h_x
            satisfy L_GW^TEGR = +2[(d_t h_+)^2 - (d_z h_+)^2 + (d_t h_x)^2 - (d_z h_x)^2] == L_GW^FP
            (positive kinetic energy, exact wave speed c, zero 4D bulk displacement).

  P19C: Harmonic-Gauge Tree-Level Exchange, Irreducible Torsion & Diagonal-Frame Axial Vanishing,
        and Linearized Weak-Field Geodesic Benchmark:
        (1) Direct harmonic-gauge identity L_FP - (1/2)(d^mu hbar_{mu nu})^2 == (k^2/4)(-h^2 + h_tr^2/2)
            and exact D = 4 trace-reversal involution K^2 = I_10, giving conserved-source exchange
            numerator C(T1, T2) = T1_{mu nu} T2^{mu nu} - (1/2) T1 T2 with equal-energy ratios vs.
            static-static: mass-mass 1x, mass-light 2x, parallel light 0x, antiparallel light 8x
            (4x mass-light), perpendicular light 2x.
        (2) Exact 24-component symbolic irreducible torsion identity in (-, +, +, +) (eps_{0123} = +1):
              T_TEGR = (2/3) t^2 - (2/3) v^2 + (3/2) a^2,
            plus exact algebraic proof that axial torsion a_mu == 0 identically for ANY prescribed
            static diagonal coframe phi = diag(-Phi(x,y,z), -Psi_1(x,y,z), -Psi_2(x,y,z), -Psi_3(x,y,z))
            (linking physical source polarization to this coframe or minimal spinor-torsion coupling is
            a separate assumption outside this frame-level identity).
        (3) Prescribed linearized static isotropic metric ds^2 = -(1 + 2 Phi) dt^2 + (1 - 2 Psi)(dr^2 + r^2 dtheta^2)
            with Phi = -GM/r, Psi = gamma Phi, and imposed test-particle worldline action S_p = -m int sqrt(-ds^2):
            - Test mass m cancels identically, giving exact coordinate radial acceleration from rest
              d^2 r / dt^2 = -(GM/r^2)/(1 + 2 gamma GM/r) and circular Kepler frequency
              Omega^2 r^3 / (GM) = 1 / (1 + gamma GM/r) for this prescribed metric (matching 0PN at O(GM/r)).
            - Cancellation-free composite Gauss-Legendre (math.fsum) null-ray deflection at eps = GM/r_min = 1e-6
              reproducing leading O(GM/b) bending 2(1 + gamma)(GM/b) to 3.14e-6 relative: TEGR (gamma = 1)
              -> 4.0000126 GM/b (1.000003x leading GR 4 GM/b), positive elasticity c3 = +1 (gamma = 1/3)
              -> 2.6666750 GM/b (0.666669x leading GR), clock-only (gamma = 0) -> 2.0000063 GM/b (0.500002x).

Scope / Open items explicitly outside Probe 19:
  - Nonlinear TEGR/GR field equations, exact O((GM/b)^2) Schwarzschild 2PN bending (15 pi / 4),
    spinor-torsion coupling and dynamical coframe selection by unpolarized vs. polarized sources,
    cosmological-constant balance, and dynamical sourcing of phi_{a mu} by two localized trapped-light
    knots / draining mouths remain open for Step 2.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import pathlib
import sys
import time
from typing import Any, Dict, Iterable, List, Tuple

import numpy as np
import sympy as sp

SCRIPT_PATH = pathlib.Path(__file__).resolve()
RESULTS_DIR = SCRIPT_PATH.parent.parent / "results"
JSON_OUT = RESULTS_DIR / "probe19_3d_teleparallel_inplane_frame_gravity_results.json"
STDOUT_OUT = RESULTS_DIR / "probe19_3d_teleparallel_inplane_frame_gravity_stdout.txt"

# Bertotti, Iess & Tortora (2003), Nature 425, 374: gamma - 1 = (2.1 +/- 2.3)e-5 (1-sigma uncertainty)
SIGMA_CASSINI = 2.3e-5
EPS_WEAK_FIELD = 1.0e-6  # GM / r_min for linearized weak-field geodesic benchmark
HEX_CHARS = frozenset("0123456789abcdef")


def compute_script_sha256(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def is_strict_int(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def is_valid_sha256_hex(val: Any) -> bool:
    return isinstance(val, str) and len(val) == 64 and all(ch in HEX_CHARS for ch in val)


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


def _levi_civita(i: int, j: int, k: int, l: int) -> int:
    arr = (i, j, k, l)
    if len(set(arr)) < 4:
        return 0
    inv = 0
    for p in range(4):
        for q in range(p + 1, 4):
            if arr[p] > arr[q]:
                inv += 1
    return 1 if (inv % 2 == 0) else -1


def _null_deflection_linearized_metric(eps_rmin: float, gamma_val: float, n_pts: int = 64, panels: int = 4) -> Tuple[float, float]:
    """
    Cancellation-free composite Gauss-Legendre quadrature (with math.fsum) of exact null
    geodesic deflection on ds^2 = -(1 - 2 mu/r) dt^2 + (1 + 2 gamma mu/r)(dr^2 + r^2 dtheta^2),
    where eps_rmin = mu / r_min.
    """
    xg, wg = np.polynomial.legendre.leggauss(n_pts)
    edges = np.linspace(0.0, 0.5 * math.pi, panels + 1)
    terms: List[float] = []
    denom_rmin = 1.0 + 2.0 * gamma_val * eps_rmin
    c_rmin = denom_rmin / (1.0 - 2.0 * eps_rmin)
    for i in range(panels):
        mid = 0.5 * (float(edges[i]) + float(edges[i + 1]))
        half = 0.5 * (float(edges[i + 1]) - float(edges[i]))
        for xk, wk in zip(xg, wg):
            psi = mid + half * float(xk)
            u = math.sin(psi)
            one_plus_u = 1.0 + u
            delta_u = (2.0 * eps_rmin * (1.0 + gamma_val)) / ((1.0 - 2.0 * eps_rmin * u) * denom_rmin)
            d_val = one_plus_u - delta_u
            integrand = delta_u / (math.sqrt(d_val) * (math.sqrt(one_plus_u) + math.sqrt(d_val)))
            terms.append(2.0 * half * float(wk) * integrand)
    dtheta = math.fsum(terms)
    gm_over_b = eps_rmin / math.sqrt(c_rmin)
    return float(dtheta), float(gm_over_b)


def _ngr_plane_wave_L(phi_mat: sp.Matrix, k_vec: Tuple[Any, Any, Any, Any], c1: Any, c2: Any, c3: Any) -> sp.Expr:
    eta = sp.diag(-1, 1, 1, 1)
    T = [[[k_vec[m] * phi_mat[a, n] - k_vec[n] * phi_mat[a, m] for n in range(4)] for m in range(4)] for a in range(4)]
    v = [sum(eta[m, m] * T[m][m][n] for m in range(4)) for n in range(4)]
    i1 = sum(eta[a, a] * eta[m, m] * eta[n, n] * T[a][m][n] ** 2 for a in range(4) for m in range(4) for n in range(4))
    i2 = sum(eta[a, a] * eta[m, m] * eta[n, n] * T[a][m][n] * T[m][a][n] for a in range(4) for m in range(4) for n in range(4))
    i3 = sum(eta[n, n] * v[n] ** 2 for n in range(4))
    return sp.expand(-(c1 * i1 + c2 * i2 + c3 * i3))


# =============================================================================
# P19A: Local-Lorentz Uniqueness, Full 16-Comp Hamiltonian Stability, & EL Proof
# =============================================================================

def run_p19a_local_lorentz_and_equivalence() -> Dict[str, Any]:
    eta = sp.diag(-1, 1, 1, 1)
    c1, c2, c3 = sp.symbols("c1 c2 c3", real=True)
    k0, k1, k2, k3 = sp.symbols("k0 k1 k2 k3", real=True)
    k_gen = (k0, k1, k2, k3)

    # 1. Pure antisymmetric local grain rotation w_{a mu} on a common generic 4D wavevector k_mu:
    #    L_NGR(w) == 0 uniquely locks c2 = 2 c1, c3 = -4 c1 (TEGR line 1/4 : 1/2 : -1).
    b1, b2, b3, r1, r2, r3 = sp.symbols("b1 b2 b3 r1 r2 r3", real=True)
    w_mat = sp.Matrix([
        [0, b1, b2, b3],
        [-b1, 0, r3, -r2],
        [-b2, -r3, 0, r1],
        [-b3, r2, -r1, 0],
    ])
    L_rot_pw = _ngr_plane_wave_L(w_mat, k_gen, c1, c2, c3)
    poly_rot = sp.Poly(L_rot_pw, k0, k1, k2, k3, b1, b2, b3, r1, r2, r3)
    sol_rot = sp.solve(poly_rot.coeffs(), (c2, c3), dict=True)
    rot_pw_unique_ok = bool(
        len(sol_rot) == 1
        and sp.simplify(sol_rot[0][c2] - 2 * c1) == 0
        and sp.simplify(sol_rot[0][c3] + 4 * c1) == 0
        and sp.expand(L_rot_pw.subs({c1: sp.Rational(1, 4), c2: sp.Rational(1, 2), c3: -1})) == 0
    )

    # Explicit position-space boundary-term witness: w_{12} = x^1, w_{32} = x^3 (h = 0) gives L_TEGR = +2 pointwise
    t, x, y, z = sp.symbols("t x y z", real=True)
    coords = (t, x, y, z)

    def _eval_ngr_real(phi_m: sp.Matrix) -> sp.Expr:
        Tm = [[[sp.diff(phi_m[a, n], coords[m]) - sp.diff(phi_m[a, m], coords[n]) for n in range(4)] for m in range(4)] for a in range(4)]
        vm = [sum(eta[m, m] * Tm[m][m][n] for m in range(4)) for n in range(4)]
        i1 = sum(eta[a, a] * eta[m, m] * eta[n, n] * Tm[a][m][n] ** 2 for a in range(4) for m in range(4) for n in range(4))
        i2 = sum(eta[a, a] * eta[m, m] * eta[n, n] * Tm[a][m][n] * Tm[m][a][n] for a in range(4) for m in range(4) for n in range(4))
        i3 = sum(eta[n, n] * vm[n] ** 2 for n in range(4))
        return sp.expand(-(c1 * i1 + c2 * i2 + c3 * i3))

    w_witness = sp.Matrix([[0, 0, 0, 0], [0, 0, x, 0], [0, -x, 0, -z], [0, 0, z, 0]])
    L_witness_tegr = sp.simplify(_eval_ngr_real(w_witness).subs({c1: sp.Rational(1, 4), c2: sp.Rational(1, 2), c3: -1}))
    witness_ok = bool(L_witness_tegr == 2)

    # Isolated real-space boost-vs-space rotation slice identity (algebraic origin of A, B):
    b1_f = sp.Function("b1")(t, z)
    r1_f = sp.Function("r1")(t, z)
    L_b1 = _eval_ngr_real(sp.Matrix([[0, b1_f, 0, 0], [-b1_f, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]))
    L_r1 = _eval_ngr_real(sp.Matrix([[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, r1_f], [0, 0, -r1_f, 0]]))
    A_expr = 4 * c1 - 2 * c2
    B_expr = 2 * c1 + c2 + c3
    swap_exact = bool(
        sp.expand(L_b1 - (-B_expr * sp.diff(b1_f, t) ** 2 + A_expr * sp.diff(b1_f, z) ** 2)) == 0
        and sp.expand(L_r1 - (A_expr * sp.diff(r1_f, t) ** 2 - B_expr * sp.diff(r1_f, z) ** 2)) == 0
    )

    # 2. Full 16x16 helicity-block decoupling & constraint-solved vector Hamiltonian stability proof!
    hp, hx, r3_s = sp.symbols("hp hx r3_s", real=True)
    Phi_s, Psi_s, E3_s, S_s, b3_s = sp.symbols("Phi_s Psi_s E3_s S_s b3_s", real=True)
    p01, p10, p31, p13 = sp.symbols("p01 p10 p31 p13", real=True)
    p02, p20, p32, p23 = sp.symbols("p02 p20 p32 p23", real=True)
    phi_16 = sp.Matrix([
        [-Phi_s, p01, p02, S_s + b3_s],
        [p10, -Psi_s + hp, hx + r3_s, p13],
        [p20, hx - r3_s, -Psi_s - hp, p23],
        [S_s - b3_s, p31, p32, -Psi_s + E3_s],
    ])
    L_16_z = _ngr_plane_wave_L(phi_16, (k0, 0, 0, k3), c1, c2, c3)

    blocks = [
        ("tensor2", [hp, hx]),
        ("pseudo1", [r3_s]),
        ("scalar5", [Phi_s, Psi_s, E3_s, S_s, b3_s]),
        ("vecX4", [p01, p10, p31, p13]),
        ("vecY4", [p02, p20, p32, p23]),
    ]
    all_v = [v for _, vs in blocks for v in vs]
    H16 = sp.Matrix([[sp.diff(L_16_z, u, w) for w in all_v] for u in all_v])
    off_block_zero = True
    idx = 0
    spans: List[Tuple[int, int]] = []
    for _, vs in blocks:
        spans.append((idx, idx + len(vs)))
        idx += len(vs)
    for i1_s, (a1, b1_s) in enumerate(spans):
        for i2_s, (a2, b2_s) in enumerate(spans):
            if i1_s != i2_s and H16[a1:b1_s, a2:b2_s] != sp.zeros(b1_s - a1, b2_s - a2):
                off_block_zero = False

    # Pseudoscalar (0^-) exact Lagrangian: A (k0^2 - k3^2) r3^2 -> ghost-free iff A >= 0 (forcing c1 = (A+2)/8 > 0)
    L_pseudo = sp.expand(sp.Rational(1, 2) * H16[2, 2] * r3_s ** 2)
    pseudo_exact = bool(sp.expand(L_pseudo - A_expr * (k0 ** 2 - k3 ** 2) * r3_s ** 2) == 0)

    # Vector-x (4x4): verify exact diff null vector xi_1 = (0, k0, 0, k3), fix gauge p13 = 0,
    # eliminate exact non-dynamical spatial constraint p10 (d^2 L / dp10^2 = 4 c1 k3^2), and
    # prove canonical Hamiltonian H_vec = (1/2) qdot^T K qdot + (1/2) (d_z q)^T G (d_z q) has
    # K = diag(-2 B, 4 A/(A+2)) and G = diag(-4 A/(A+2), +2 B) under healthy tensor norm 2 c1 + c2 = 1.
    H4_vx = H16[8:12, 8:12]
    diff_vx_ok = bool(sp.simplify(H4_vx * sp.Matrix([0, k0, 0, k3])) == sp.zeros(4, 1))
    L_vx3 = sp.expand(L_16_z.subs({
        hp: 0, hx: 0, r3_s: 0, Phi_s: 0, Psi_s: 0, E3_s: 0, S_s: 0, b3_s: 0,
        p13: 0, p02: 0, p20: 0, p32: 0, p23: 0,
    }))
    p10_constraint_ok = bool(sp.expand(sp.diff(L_vx3, p10, 2) - 4 * c1 * k3 ** 2) == 0)
    sol_p10 = sp.solve(sp.diff(L_vx3, p10), p10)[0]
    L_vx2 = sp.expand(L_vx3.subs(p10, sol_p10))
    A_s, B_s = sp.symbols("A_s B_s", real=True)
    sub_AB = {c1: (2 + A_s) / 8, c2: (2 - A_s) / 4, c3: B_s - 1}
    H2_vx_AB = sp.Matrix([[sp.factor(sp.diff(L_vx2, u, w).subs(sub_AB)) for w in (p01, p31)] for u in (p01, p31)])
    K_vec = H2_vx_AB.applyfunc(lambda e: sp.factor(sp.Poly(e, k0, k3).coeff_monomial(k0 ** 2)))
    G_vec = H2_vx_AB.applyfunc(lambda e: sp.factor(-sp.Poly(e, k0, k3).coeff_monomial(k3 ** 2)))
    K_expected = sp.diag(-2 * B_s, 4 * A_s / (A_s + 2))
    G_expected = sp.diag(-4 * A_s / (A_s + 2), 2 * B_s)
    vec_ham_exact = bool(
        K_vec == K_expected
        and G_vec == G_expected
        and sp.factor(K_vec[0, 0] * G_vec[1, 1] + 4 * B_s ** 2) == 0
        and sp.factor(K_vec[1, 1] * G_vec[0, 0] + (4 * A_s / (A_s + 2)) ** 2) == 0
    )

    # Representative (A, B) instability witnesses across 3 quadrants (the general K/G proof covers all 4 nonzero
    # quadrants including A < 0, B < 0; note the reduced dispersion remains luminal with negative-energy directions):
    # (1) A=1, B=-1 (K positive-definite, G strictly negative-definite -- unbounded-below static gradient energy)
    # (2) A=1, B=+2 (both K and G indefinite -- negative-energy directions in both kinetic and gradient terms)
    # (3) A=-1, B=+2 (K strictly negative-definite, G positive-definite -- vector and pseudoscalar kinetic ghosts)
    ham_specs = [
        ("A_pos_B_neg_G_neg_def", 1.0, -1.0, "K_pos_def_G_neg_def_unbounded_below"),
        ("A_pos_B_pos_indefinite_KG", 1.0, 2.0, "K_and_G_both_indefinite_negative_energy"),
        ("A_neg_B_pos_kinetic_ghosts", -1.0, 2.0, "K_neg_def_vector_and_pseudoscalar_ghosts"),
    ]
    ham_witnesses: List[Dict[str, Any]] = []
    for cname, av, bv, diag_lbl in ham_specs:
        c1_v = (2.0 + av) / 8.0
        c2_v = (2.0 - av) / 4.0
        c3_v = bv - 1.0
        k00 = -2.0 * bv
        k11 = 4.0 * av / (av + 2.0)
        g00 = -k11
        g11 = -k00
        ham_witnesses.append({
            "case": cname,
            "A": float(av),
            "B": float(bv),
            "c1": float(c1_v),
            "c2": float(c2_v),
            "c3": float(c3_v),
            "K_diag_00": float(k00),
            "K_diag_11": float(k11),
            "G_diag_00": float(g00),
            "G_diag_11": float(g11),
            "pseudoscalar_kinetic_A": float(av),
            "diagnosis": diag_lbl,
        })

    # 3. Full 16-component position-space Euler-Lagrange equivalence of L_TEGR(phi) - L_FP(h)
    P = [[[sp.Symbol(f"P_{l}_{a}_{m}") for m in range(4)] for a in range(4)] for l in range(4)]
    T_p = [[[P[m][a][n] - P[n][a][m] for n in range(4)] for m in range(4)] for a in range(4)]
    v_p = [sum(eta[m, m] * T_p[m][m][n] for m in range(4)) for n in range(4)]
    I1_p = sum(eta[a, a] * eta[m, m] * eta[n, n] * T_p[a][m][n] ** 2 for a in range(4) for m in range(4) for n in range(4))
    I2_p = sum(eta[a, a] * eta[m, m] * eta[n, n] * T_p[a][m][n] * T_p[m][a][n] for a in range(4) for m in range(4) for n in range(4))
    I3_p = sum(eta[n, n] * v_p[n] ** 2 for n in range(4))
    L_tegr_p = -(sp.Rational(1, 4) * I1_p + sp.Rational(1, 2) * I2_p - I3_p)

    H_p = [[[P[l][m][n] + P[l][n][m] for n in range(4)] for m in range(4)] for l in range(4)]
    H_tr_p = [sum(eta[m, m] * H_p[l][m][m] for m in range(4)) for l in range(4)]
    divH_p = [sum(eta[m, m] * H_p[m][m][n] for m in range(4)) for n in range(4)]
    L_fp_p = sp.Rational(1, 4) * (
        -sum(eta[l, l] * eta[m, m] * eta[n, n] * H_p[l][m][n] ** 2 for l in range(4) for m in range(4) for n in range(4))
        + 2 * sum(eta[n, n] * divH_p[n] ** 2 for n in range(4))
        - 2 * sum(eta[n, n] * divH_p[n] * H_tr_p[n] for n in range(4))
        + sum(eta[l, l] * H_tr_p[l] ** 2 for l in range(4))
    )

    Q: Dict[Tuple[int, int, int, int], sp.Symbol] = {}
    for l in range(4):
        for s in range(l, 4):
            for a in range(4):
                for m in range(4):
                    sym = sp.Symbol(f"Q_{l}_{s}_{a}_{m}")
                    Q[(l, s, a, m)] = sym
                    Q[(s, l, a, m)] = sym

    D_p = L_tegr_p - L_fp_p
    el_zero_count = 0
    nz_pi_count = 0
    for a in range(4):
        for m in range(4):
            el_expr = sp.Integer(0)
            for l in range(4):
                pi_lam = sp.expand(sp.diff(D_p, P[l][a][m]))
                if pi_lam != 0:
                    nz_pi_count += 1
                    subs_map = {
                        P[r][b][n]: Q[(l, r, b, n)]
                        for r in range(4)
                        for b in range(4)
                        for n in range(4)
                        if P[r][b][n] in pi_lam.free_symbols
                    }
                    el_expr += pi_lam.xreplace(subs_map)
            if sp.expand(el_expr) == 0:
                el_zero_count += 1

    phi_sym = [[sp.Symbol(f"phi_{a}_{m}") for m in range(4)] for a in range(4)]
    pw_subs = {P[l][a][m]: k_gen[l] * phi_sym[a][m] for l in range(4) for a in range(4) for m in range(4)}
    pw_match = bool(sp.expand(D_p.xreplace(pw_subs)) == 0)

    passed = bool(
        rot_pw_unique_ok
        and witness_ok
        and swap_exact
        and off_block_zero
        and pseudo_exact
        and diff_vx_ok
        and p10_constraint_ok
        and vec_ham_exact
        and el_zero_count == 16
        and nz_pi_count == 64
        and pw_match
    )
    return {
        "module": "P19A",
        "executed_ok": True,
        "passed": passed,
        "local_lorentz_uniqueness": {
            "plane_wave_pure_rotation_vanishes_uniquely_at_tegr": rot_pw_unique_ok,
            "position_space_rotation_divergence_witness_L_eq_2": witness_ok,
            "isolated_boost_space_slice_swap_exact": swap_exact,
            "tegr_ratio_c1_c2_c3": "[1/4, 1/2, -1]",
        },
        "full_16comp_hamiltonian_stability": {
            "exact_5block_helicity_decoupling": off_block_zero,
            "pseudoscalar_kinetic_A_exact": pseudo_exact,
            "vector_diff_invariance_and_p10_constraint_exact": bool(diff_vx_ok and p10_constraint_ok),
            "vector_K_G_opposite_sign_theorem_exact": vec_ham_exact,
            "AB_nonzero_instability_witnesses": ham_witnesses,
        },
        "full_16_component_equivalence": {
            "position_space_el_zero_count": int(el_zero_count),
            "canonical_momentum_diff_nonzero_entries": int(nz_pi_count),
            "plane_wave_4d_16comp_exact_match": pw_match,
        },
        "diagnostics": {"all_finite": True},
    }


# =============================================================================
# P19B: Complete Branch Spectrum (TEGR vs. Type-2 c3=+1 vs. Type-3) & W=0 GW
# =============================================================================

def run_p19b_branches_gamma_and_gw() -> Dict[str, Any]:
    eta = sp.diag(-1, 1, 1, 1)
    c1, c2, c3 = sp.symbols("c1 c2 c3", real=True)
    k0, k3 = sp.symbols("k0 k3", real=True)
    k_z = (k0, 0, 0, k3)

    # 1. Full 5-mode scalar sector (Phi, Psi, E3, S, b3) with exact diff symmetry (xi_0, xi_3)
    Phi, Psi, E3, S, b3 = sp.symbols("Phi Psi E3 S b3", real=True)
    phi_sc5 = sp.Matrix([
        [-Phi, 0, 0, S + b3],
        [0, -Psi, 0, 0],
        [0, 0, -Psi, 0],
        [S - b3, 0, 0, -Psi + E3],
    ])
    L_sc5 = _ngr_plane_wave_L(phi_sc5, k_z, c1, c2, c3)
    vars5 = [Phi, Psi, E3, S, b3]
    H5 = sp.Matrix([[sp.diff(L_sc5, u, w) for w in vars5] for u in vars5])
    v_xi0 = sp.Matrix([-k0, 0, 0, k3 / 2, k3 / 2])
    v_xi3 = sp.Matrix([0, 0, k3, k0 / 2, -k0 / 2])
    sc_diff_ok = bool(sp.simplify(H5 * v_xi0) == sp.zeros(5, 1) and sp.simplify(H5 * v_xi3) == sp.zeros(5, 1))

    # Fix exact Newtonian diff gauge E3 = 0, S = 0 while KEEPING b3 (0 dropped field equations!)
    L_sc3 = sp.expand(L_sc5.subs({E3: 0, S: 0}))
    sol_Pb = sp.solve([sp.diff(L_sc3, Phi), sp.diff(L_sc3, b3)], [Phi, b3])
    L_eff_Psi = sp.factor(L_sc3.subs(sol_Pb))
    L_eff_target = 2 * (2 * c1 + c2) * (2 * c1 + c2 + 3 * c3) / (2 * c1 + c2 + c3) * (k0 ** 2 - k3 ** 2) * Psi ** 2
    scalar_luminal_exact = bool(sp.simplify(L_eff_Psi - L_eff_target) == 0)

    # Verify directly on ALL 16/16 Euler-Lagrange equations of L_NGR(1/4, 1/2, c3) that the luminal
    # Spin-0 scalar wave (Phi = -Psi, b3 = (1 + 3 c3)/(1 + c3) * Psi at k0 = k3) solves ALL 16 EL equations!
    phi16 = [[sp.Symbol(f"q_{a}_{m}", real=True) for m in range(4)] for a in range(4)]
    L16 = _ngr_plane_wave_L(sp.Matrix(phi16), k_z, c1, c2, c3)
    EL16 = [[sp.diff(L16, phi16[a][m]) for m in range(4)] for a in range(4)]
    sub_wave = {phi16[a][m]: 0 for a in range(4) for m in range(4)}
    sub_wave[phi16[0][0]] = Psi  # -Phi with Phi = -Psi
    sub_wave[phi16[1][1]] = -Psi
    sub_wave[phi16[2][2]] = -Psi
    sub_wave[phi16[3][3]] = -Psi
    sub_wave[phi16[0][3]] = Psi * (1 + 3 * c3) / (1 + c3)
    sub_wave[phi16[3][0]] = -Psi * (1 + 3 * c3) / (1 + c3)
    sub_wave[c1] = sp.Rational(1, 4)
    sub_wave[c2] = sp.Rational(1, 2)
    sub_wave[k0] = k3
    all16_el_scalar_wave_ok = bool(all(sp.simplify(EL16[a][m].subs(sub_wave)) == 0 for a in range(4) for m in range(4)))

    # Document exact diagonal-ansatz (b3 = 0) antisymmetric EL obstruction at (1/4, 1/2, +1):
    # dL/db3|_{b3=0, E3=S=0} = -4 k0 k3 (Phi + Psi), forcing k0*Psi = 0 once Phi = Psi.
    el_b3_diag = sp.factor(sp.diff(L_sc3, b3).subs({c1: sp.Rational(1, 4), c2: sp.Rational(1, 2), c3: 1, b3: 0}))
    diag_obstruction_ok = bool(sp.expand(el_b3_diag + 4 * k0 * k3 * (Phi + Psi)) == 0)

    # Check exact ranks and Type-2 / Type-3 / TEGR branch properties:
    tegr_sub = {c1: sp.Rational(1, 4), c2: sp.Rational(1, 2), c3: -1}
    pos_sub = {c1: sp.Rational(1, 4), c2: sp.Rational(1, 2), c3: 1}
    type3_sub = {c1: sp.Rational(3, 8), c2: sp.Rational(1, 4), c3: -1}  # A = +1, B = 0, 2c1+c2 = 1

    rank_sc_tegr = int(H5.subs(tegr_sub).rank())
    rank_sc_pos = int(H5.subs(pos_sub).rank())
    rank_sc_type3 = int(H5.subs(type3_sub).rank())

    # Check Type-2 (A=0) and Type-3 (B=0) reduced vector constraints (0 propagating vector modes on both lines!)
    p01, p10, p31 = sp.symbols("p01 p10 p31", real=True)
    phi_vx = sp.Matrix([[0, p01, 0, 0], [p10, 0, 0, 0], [0, 0, 0, 0], [0, p31, 0, 0]])
    L_vx_A0 = _ngr_plane_wave_L(phi_vx, k_z, sp.Rational(1, 4), sp.Rational(1, 2), c3)
    sol_p10_A0 = sp.solve(sp.diff(L_vx_A0, p10), p10)[0]
    L_vx_eff_A0 = sp.factor(L_vx_A0.subs(p10, sol_p10_A0))
    type2_vec_constraint_ok = bool(sp.expand(L_vx_eff_A0 + (c3 + 1) * (k0 * p01 - k3 * p31) ** 2) == 0)

    s01, b1_v = sp.symbols("s01 b1_v", real=True)
    L_vx_B0 = _ngr_plane_wave_L(
        sp.Matrix([[0, s01 + b1_v, 0, 0], [s01 - b1_v, 0, 0, 0], [0, 0, 0, 0], [0, p31, 0, 0]]),
        k_z, c1, c2, -2 * c1 - c2,
    )
    sol_s01_B0 = sp.solve(sp.diff(L_vx_B0, s01), s01)[0]
    L_vx_eff_B0 = sp.factor(L_vx_B0.subs(s01, sol_s01_B0))
    type3_vec_constraint_ok = bool(sp.expand(L_vx_eff_B0 - sp.Rational(1, 2) * (2 * c1 - c2) * (k0 * p31 - 2 * k3 * b1_v) ** 2) == 0)

    # 2. Static pressureless (P = 0, standard decaying BCs) scalar sector: gamma_PPN & c_eff(Phi)
    t, x, y, z = sp.symbols("t x y z", real=True)
    coords = (t, x, y, z)

    def _eval_ngr_real(phi_m: sp.Matrix) -> sp.Expr:
        Tm = [[[sp.diff(phi_m[a, n], coords[m]) - sp.diff(phi_m[a, m], coords[n]) for n in range(4)] for m in range(4)] for a in range(4)]
        vm = [sum(eta[m, m] * Tm[m][m][n] for m in range(4)) for n in range(4)]
        i1 = sum(eta[a, a] * eta[m, m] * eta[n, n] * Tm[a][m][n] ** 2 for a in range(4) for m in range(4) for n in range(4))
        i2 = sum(eta[a, a] * eta[m, m] * eta[n, n] * Tm[a][m][n] * Tm[m][a][n] for a in range(4) for m in range(4) for n in range(4))
        i3 = sum(eta[n, n] * vm[n] ** 2 for n in range(4))
        return sp.expand(-(c1 * i1 + c2 * i2 + c3 * i3))

    def _eval_fp_real(h_m: sp.Matrix) -> sp.Expr:
        h_tr = sum(eta[m, m] * h_m[m, m] for m in range(4))
        div_h = [sum(eta[m, m] * sp.diff(h_m[m, n], coords[m]) for m in range(4)) for n in range(4)]
        t1 = sum(eta[l, l] * eta[m, m] * eta[n, n] * sp.diff(h_m[m, n], coords[l]) ** 2 for l in range(4) for m in range(4) for n in range(4))
        t2 = sum(eta[n, n] * div_h[n] ** 2 for n in range(4))
        t3 = sum(eta[n, n] * div_h[n] * sp.diff(h_tr, coords[n]) for n in range(4))
        t4 = sum(eta[l, l] * sp.diff(h_tr, coords[l]) ** 2 for l in range(4))
        return sp.expand(sp.Rational(1, 4) * (-t1 + 2 * t2 - 2 * t3 + t4))

    Phi_f = sp.Function("Phi")(x, y, z)
    Psi_f = sp.Function("Psi")(x, y, z)
    L_stat = _eval_ngr_real(sp.diag(-Phi_f, -Psi_f, -Psi_f, -Psi_f))
    c_dPhi2 = sp.simplify(L_stat.coeff(sp.diff(Phi_f, x), 2))
    c_dPhi_dPsi = sp.simplify(L_stat.coeff(sp.diff(Phi_f, x), 1).coeff(sp.diff(Psi_f, x), 1))
    c_dPsi2 = sp.simplify(L_stat.coeff(sp.diff(Psi_f, x), 2))
    gamma_expr = sp.simplify(-c_dPhi_dPsi / (2 * c_dPsi2))
    gamma_exact = bool(sp.simplify(gamma_expr - c3 / (2 * c1 + c2 + 2 * c3)) == 0)
    c_eff_expr = sp.simplify(c_dPhi2 + c_dPhi_dPsi * gamma_expr + c_dPsi2 * gamma_expr ** 2)
    c_eff_factored = -(2 * c1 + c2) * (2 * c1 + c2 + 3 * c3) / (2 * c1 + c2 + 2 * c3)
    c_eff_nondeg_exact = bool(sp.simplify(c_eff_expr - c_eff_factored) == 0)
    # Verify degenerate static collapse at c3 = -1/3 on A=0 (2c1+c2+3c3 = 0): L_stat = -(2/3)|grad(Phi + Psi)|^2 -> forces rho = 0!
    L_stat_deg = sp.expand(L_stat.subs({c1: sp.Rational(1, 4), c2: sp.Rational(1, 2), c3: -sp.Rational(1, 3)}))
    L_stat_deg_target = sp.expand(-sp.Rational(2, 3) * sum((sp.diff(Phi_f, c) + sp.diff(Psi_f, c)) ** 2 for c in (x, y, z)))
    deg_c3_minus_third_ok = bool(sp.expand(L_stat_deg - L_stat_deg_target) == 0 and c_eff_expr.subs({c1: sp.Rational(1, 4), c2: sp.Rational(1, 2), c3: -sp.Rational(1, 3)}) == 0)

    # On A=0 line (2c1+c2=1): gamma(c3) = c3/(1+2c3) = 1/2 - 1/(2(1+2c3)) < 1/2 for ALL finite c3 >= 0!
    gamma_A0_bound_ok = bool(
        sp.simplify(gamma_expr.subs({c1: sp.Rational(1, 4), c2: sp.Rational(1, 2)}) - (sp.Rational(1, 2) - 1 / (2 * (1 + 2 * c3)))) == 0
    )

    tegr_gamma = float(sp.N(gamma_expr.subs(tegr_sub), 20))
    tegr_ceff = float(sp.N(c_eff_expr.subs(tegr_sub), 20))
    tegr_static_ok = bool(
        sp.simplify(c_dPhi2.subs(tegr_sub)) == 0
        and sp.simplify(gamma_expr.subs(tegr_sub)) == 1
        and sp.simplify(c_eff_expr.subs(tegr_sub)) == -2
        and rank_sc_tegr == 2
        and rank_sc_type3 == 2
        and rank_sc_pos == 3
    )

    pos_gamma = float(sp.N(gamma_expr.subs(pos_sub), 20))
    pos_ceff = float(sp.N(c_eff_expr.subs(pos_sub), 20))
    pos_scalar_kin = float(sp.N((2 * (2 * c1 + c2) * (2 * c1 + c2 + 3 * c3) / (2 * c1 + c2 + c3)).subs(pos_sub), 20))
    pos_cassini_units = abs(pos_gamma - 1.0) / SIGMA_CASSINI
    # Strict infimum of |gamma - 1| / sigma_Cassini over all finite c3 >= 0 on A = 0 (approached as c3 -> +oo):
    nonneg_c3_inf_cassini_units = 0.5 / SIGMA_CASSINI

    # 3. Pure in-plane (W = 0 imposed) +/x shear waves along z: h_{11} = -h_{22} = 2 h_+, h_{12} = 2 h_x
    hp_f = sp.Function("hp")(t, z)
    hx_f = sp.Function("hx")(t, z)
    phi_gw = sp.Matrix([[0, 0, 0, 0], [0, hp_f, hx_f, 0], [0, hx_f, -hp_f, 0], [0, 0, 0, 0]])
    L_gw_tegr = sp.expand(_eval_ngr_real(phi_gw).subs(tegr_sub))
    L_gw_fp = _eval_fp_real(2 * phi_gw)
    L_gw_target = sp.expand(
        2 * (sp.diff(hp_f, t) ** 2 - sp.diff(hp_f, z) ** 2)
        + 2 * (sp.diff(hx_f, t) ** 2 - sp.diff(hx_f, z) ** 2)
    )
    gw_exact = bool(sp.expand(L_gw_tegr - L_gw_target) == 0 and sp.expand(L_gw_tegr - L_gw_fp) == 0)

    passed = bool(
        sc_diff_ok
        and scalar_luminal_exact
        and all16_el_scalar_wave_ok
        and diag_obstruction_ok
        and type2_vec_constraint_ok
        and type3_vec_constraint_ok
        and gamma_exact
        and c_eff_nondeg_exact
        and deg_c3_minus_third_ok
        and gamma_A0_bound_ok
        and tegr_static_ok
        and gw_exact
    )
    return {
        "module": "P19B",
        "executed_ok": True,
        "passed": passed,
        "full_scalar_and_branch_spectrum": {
            "scalar_5mode_diff_invariance_exact": sc_diff_ok,
            "full_scalar_L_eff_formula": "2*(2*c1+c2)*(2*c1+c2+3*c3)/(2*c1+c2+c3)*(dot_Psi^2-(d_z Psi)^2)",
            "full_scalar_L_eff_exact": scalar_luminal_exact,
            "type2_luminal_scalar_solves_all_16_EL": all16_el_scalar_wave_ok,
            "diagonal_b3_zero_antisymmetric_obstruction_exact": diag_obstruction_ok,
            "type2_A0_vector_pure_constraint_exact": type2_vec_constraint_ok,
            "type3_B0_vector_pure_constraint_exact": type3_vec_constraint_ok,
            "rank_scalar_H5_tegr": rank_sc_tegr,
            "rank_scalar_H5_type2_pos_c3": rank_sc_pos,
            "rank_scalar_H5_type3_axial": rank_sc_type3,
            "type2_pos_c3_scalar_kinetic_coeff": pos_scalar_kin,
            "type2_pos_c3_scalar_speed_over_c": 1.0,
        },
        "static_pressureless_ppn_and_minus_one_sign": {
            "gamma_ppn_formula": "c3 / (2*c1 + c2 + 2*c3)",
            "gamma_ppn_formula_exact": gamma_exact,
            "c_eff_sourced_nondeg_formula": "-(2*c1+c2)*(2*c1+c2+3*c3)/(2*c1+c2+2*c3)",
            "c_eff_sourced_nondeg_exact": c_eff_nondeg_exact,
            "degenerate_c3_minus_third_forces_rho_zero_exact": deg_c3_minus_third_ok,
            "nonneg_c3_strictly_below_half_on_A0_exact": gamma_A0_bound_ok,
            "tegr_kills_scalar_and_locks_gamma1": tegr_static_ok,
            "tegr_gamma_ppn": tegr_gamma,
            "tegr_c_eff_phi2": tegr_ceff,
            "pos_elast_c3_plus1_gamma_ppn": pos_gamma,
            "pos_elast_c3_plus1_c_eff_phi2": pos_ceff,
            "pos_elast_c3_plus1_abs_gamma_minus_1_over_sigma_cassini": pos_cassini_units,
            "nonneg_c3_inf_abs_gamma_minus_1_over_sigma_cassini": nonneg_c3_inf_cassini_units,
        },
        "inplane_shear_waves": {
            "gw_w_displacement_imposed_zero": True,
            "tegr_gw_matches_fp_positive_kinetic_speed_c": gw_exact,
            "gw_kinetic_coeff_tegr": 2.0,
            "gw_speed_over_c": 1.0,
        },
        "diagnostics": {"all_finite": True},
    }


# =============================================================================
# P19C: Tree-Level Exchange, Irreducible Torsion & Weak-Field Geodesics
# =============================================================================

def run_p19c_exchange_torsion_and_weak_field() -> Dict[str, Any]:
    eta = sp.diag(-1, 1, 1, 1)

    # 1. Harmonic-gauge kinetic operator & D = 4 trace-reversal involution K^2 = I_10
    k = sp.symbols("k0 k1 k2 k3", real=True)
    s = [[sp.Symbol(f"s_{min(m, n)}_{max(m, n)}", real=True) for n in range(4)] for m in range(4)]
    h_tr_s = sum(eta[m, m] * s[m][m] for m in range(4))
    hbar_s = [[s[m][n] - sp.Rational(1, 2) * eta[m, n] * h_tr_s for n in range(4)] for m in range(4)]
    div_s = [sum(eta[m, m] * k[m] * s[m][n] for m in range(4)) for n in range(4)]
    div_hbar = [sum(eta[m, m] * k[m] * hbar_s[m][n] for m in range(4)) for n in range(4)]
    k2 = sum(eta[l, l] * k[l] ** 2 for l in range(4))
    L_fp_pw = sp.Rational(1, 4) * (
        -k2 * sum(eta[m, m] * eta[n, n] * s[m][n] ** 2 for m in range(4) for n in range(4))
        + 2 * sum(eta[n, n] * div_s[n] ** 2 for n in range(4))
        - 2 * sum(eta[n, n] * div_s[n] * k[n] * h_tr_s for n in range(4))
        + k2 * h_tr_s ** 2
    )
    L_gf_pw = -sp.Rational(1, 2) * sum(eta[n, n] * div_hbar[n] ** 2 for n in range(4))
    L_hg_target = sp.Rational(1, 4) * k2 * (
        -sum(eta[m, m] * eta[n, n] * s[m][n] ** 2 for m in range(4) for n in range(4))
        + sp.Rational(1, 2) * h_tr_s ** 2
    )
    hg_kinetic_ok = bool(sp.expand(L_fp_pw + L_gf_pw - L_hg_target) == 0)

    pairs = [(i, j) for i in range(4) for j in range(i, 4)]
    K_mat = sp.zeros(10, 10)
    for p_idx, (m, n) in enumerate(pairs):
        for q_idx, (r, s_idx) in enumerate(pairs):
            mult = 2 if r != s_idx else 1
            k_val = (
                sp.Rational(1, 2) * ((1 if (m == r and n == s_idx) else 0) + (1 if (m == s_idx and n == r) else 0))
                - sp.Rational(1, 2) * eta[m, n] * eta[r, s_idx]
            )
            K_mat[p_idx, q_idx] = k_val * mult
    involution_ok = bool((K_mat * K_mat) == sp.eye(10))

    # Conserved-source exchange numerator C(T1, T2) = T1_{mu nu} T2^{mu nu} - (1/2) T1 T2
    def _exchange_C(T1: sp.Matrix, T2: sp.Matrix) -> sp.Expr:
        tr1 = sum(eta[m, m] * T1[m, m] for m in range(4))
        tr2 = sum(eta[m, m] * T2[m, m] for m in range(4))
        contr = sum(eta[m, m] * eta[n, n] * T1[m, n] * T2[m, n] for m in range(4) for n in range(4))
        return sp.simplify(contr - sp.Rational(1, 2) * tr1 * tr2)

    m1, m2, M, E1, E2 = sp.symbols("m1 m2 M E1 E2", positive=True)
    T_m1 = sp.diag(m1, 0, 0, 0)
    T_m2 = sp.diag(m2, 0, 0, 0)
    T_M = sp.diag(M, 0, 0, 0)
    T_gp1 = sp.Matrix([[E1, 0, 0, -E1], [0, 0, 0, 0], [0, 0, 0, 0], [-E1, 0, 0, E1]])
    T_gp2 = sp.Matrix([[E2, 0, 0, -E2], [0, 0, 0, 0], [0, 0, 0, 0], [-E2, 0, 0, E2]])
    T_gm2 = sp.Matrix([[E2, 0, 0, E2], [0, 0, 0, 0], [0, 0, 0, 0], [E2, 0, 0, E2]])
    T_gx2 = sp.Matrix([[E2, -E2, 0, 0], [-E2, E2, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]])

    c_mm = _exchange_C(T_m1, T_m2)
    c_mg = _exchange_C(T_M, T_gp1)
    c_pp = _exchange_C(T_gp1, T_gp2)
    c_pm = _exchange_C(T_gp1, T_gm2)
    c_px = _exchange_C(T_gp1, T_gx2)
    exchange_ok = bool(
        sp.simplify(c_mm - sp.Rational(1, 2) * m1 * m2) == 0
        and sp.simplify(c_mg - M * E1) == 0
        and c_pp == 0
        and sp.simplify(c_pm - 4 * E1 * E2) == 0
        and sp.simplify(c_px - E1 * E2) == 0
    )

    # 2. Irreducible torsion decomposition on all 24 symbolic components + axial vanishing on prescribed diagonal coframe
    T24 = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for a in range(4):
        for m in range(4):
            for n in range(m + 1, 4):
                sym = sp.Symbol(f"t_{a}_{m}_{n}", real=True)
                T24[a][m][n] = sym
                T24[a][n][m] = -sym
    v24 = [sum(eta[m, m] * T24[m][m][n] for m in range(4)) for n in range(4)]
    t24 = [
        [
            [
                sp.Rational(1, 2) * (T24[a][m][n] + T24[m][a][n])
                + sp.Rational(1, 6) * (eta[a, n] * v24[m] + eta[m, n] * v24[a])
                - sp.Rational(1, 3) * eta[a, m] * v24[n]
                for n in range(4)
            ]
            for m in range(4)
        ]
        for a in range(4)
    ]
    a24 = [sp.Integer(0) for _ in range(4)]
    for mu in range(4):
        acc = sp.Integer(0)
        for n in range(4):
            for r in range(4):
                for s_idx in range(4):
                    lc = _levi_civita(mu, n, r, s_idx)
                    if lc != 0:
                        acc += lc * eta[n, n] * eta[r, r] * eta[s_idx, s_idx] * T24[n][r][s_idx]
        a24[mu] = sp.Rational(1, 6) * acc

    I1_24 = sum(eta[a, a] * eta[m, m] * eta[n, n] * T24[a][m][n] ** 2 for a in range(4) for m in range(4) for n in range(4))
    I2_24 = sum(eta[a, a] * eta[m, m] * eta[n, n] * T24[a][m][n] * T24[m][a][n] for a in range(4) for m in range(4) for n in range(4))
    I3_24 = sum(eta[n, n] * v24[n] ** 2 for n in range(4))
    T_tegr_24 = sp.Rational(1, 4) * I1_24 + sp.Rational(1, 2) * I2_24 - I3_24
    t_sq = sum(eta[a, a] * eta[m, m] * eta[n, n] * t24[a][m][n] ** 2 for a in range(4) for m in range(4) for n in range(4))
    a_sq = sum(eta[m, m] * a24[m] ** 2 for m in range(4))
    decomp_24_ok = bool(sp.expand(T_tegr_24 - (sp.Rational(2, 3) * t_sq - sp.Rational(2, 3) * I3_24 + sp.Rational(3, 2) * a_sq)) == 0)

    t_s, x_s, y_s, z_s = sp.symbols("t x y z", real=True)
    coords_s = (t_s, x_s, y_s, z_s)
    Phi_s = sp.Function("Phi")(x_s, y_s, z_s)
    Psi1_s = sp.Function("Psi1")(x_s, y_s, z_s)
    Psi2_s = sp.Function("Psi2")(x_s, y_s, z_s)
    Psi3_s = sp.Function("Psi3")(x_s, y_s, z_s)
    phi_diag = sp.diag(-Phi_s, -Psi1_s, -Psi2_s, -Psi3_s)
    T_diag = [[[sp.diff(phi_diag[a, n], coords_s[m]) - sp.diff(phi_diag[a, m], coords_s[n]) for n in range(4)] for m in range(4)] for a in range(4)]
    a_diag = []
    for mu in range(4):
        acc = sp.Integer(0)
        for n in range(4):
            for r in range(4):
                for s_idx in range(4):
                    lc = _levi_civita(mu, n, r, s_idx)
                    if lc != 0:
                        acc += lc * eta[n, n] * eta[r, r] * eta[s_idx, s_idx] * T_diag[n][r][s_idx]
        a_diag.append(sp.simplify(sp.Rational(1, 6) * acc))
    axial_zero_ok = bool(all(expr == 0 for expr in a_diag))

    # 3. Prescribed linearized isotropic metric: worldline radial acceleration from rest & Kepler circular orbit
    r_sym, mu_sym, gam_sym, m_test, rd_sym, thd_sym = sp.symbols("r mu gam m_test rdot thdot", positive=True)
    Phi_r = -mu_sym / r_sym
    Psi_r = gam_sym * Phi_r
    g00 = -(1 + 2 * Phi_r)
    grr = 1 - 2 * Psi_r
    gthth = (1 - 2 * Psi_r) * r_sym ** 2
    L_p = -m_test * sp.sqrt(-g00 - grr * rd_sym ** 2 - gthth * thd_sym ** 2)
    dL_dr_rest = sp.simplify(sp.diff(L_p, r_sym).subs({rd_sym: 0, thd_sym: 0}))
    coeff_rddot = sp.simplify(sp.diff(L_p, rd_sym, 2).subs({rd_sym: 0, thd_sym: 0}))
    a_r_exact = sp.simplify(dL_dr_rest / coeff_rddot)
    a_r_expected = -(mu_sym / r_sym ** 2) / (1 + 2 * gam_sym * mu_sym / r_sym)
    omega_sq_exact = sp.simplify(sp.diff(-g00, r_sym) / sp.diff(gthth, r_sym))
    omega_sq_expected = (mu_sym / r_sym ** 3) / (1 + gam_sym * mu_sym / r_sym)
    worldline_metric_ok = bool(
        m_test not in a_r_exact.free_symbols
        and sp.simplify(a_r_exact - a_r_expected) == 0
        and sp.simplify(omega_sq_exact - omega_sq_expected) == 0
    )

    # Leading O(eps) light deflection coefficient 2*(1 + gamma): int_0^{pi/2} 1/(1 + sin psi) dpsi = 1
    psi_sym, t_ha = sp.symbols("psi t_ha", real=True)
    antideriv = -2 / (1 + sp.tan(psi_sym / 2))
    deriv_check = sp.simplify((sp.diff(antideriv, psi_sym) - 1 / (1 + sp.sin(psi_sym))).rewrite(sp.exp))
    int_0_pi2 = sp.simplify(antideriv.subs(psi_sym, sp.pi / 2) - antideriv.subs(psi_sym, 0))
    int_weier = sp.integrate(2 / (1 + t_ha) ** 2, (t_ha, 0, 1))
    light_leading_ok = bool(deriv_check == 0 and int_0_pi2 == 1 and int_weier == 1)

    model_specs = [
        ("tegr_gamma_1", 1.0),
        ("pos_elast_c3_plus1_gamma_1_3", 1.0 / 3.0),
        ("clock_only_gamma_0", 0.0),
    ]
    rows: List[Dict[str, Any]] = []
    for cname, gval in model_specs:
        dtheta, gm_over_b = _null_deflection_linearized_metric(EPS_WEAK_FIELD, gval)
        def_coeff = dtheta / gm_over_b
        lead = 2.0 * (1.0 + gval)
        rel_diff = abs(def_coeff - lead) / lead
        kep_ratio = 1.0 / (1.0 + gval * EPS_WEAK_FIELD)
        rows.append({
            "case": cname,
            "gamma_ppn": float(gval),
            "kepler_omega_sq_r3_over_GM": float(kep_ratio),
            "deflection_rad": float(dtheta),
            "deflection_over_GM_over_b": float(def_coeff),
            "leading_analytic_2_1_plus_gamma": float(lead),
            "ratio_to_leading_gr_4GM_over_b": float(def_coeff / 4.0),
            "rel_diff_from_leading": float(rel_diff),
        })

    ratios_map = {
        "static_static": 1.0,
        "static_light": 2.0,
        "parallel_light": 0.0,
        "antiparallel_light": 8.0,
        "perpendicular_light": 2.0,
    }
    passed = bool(
        hg_kinetic_ok
        and involution_ok
        and exchange_ok
        and decomp_24_ok
        and axial_zero_ok
        and worldline_metric_ok
        and light_leading_ok
        and all(r["rel_diff_from_leading"] < 1.0e-5 for r in rows)
    )
    return {
        "module": "P19C",
        "executed_ok": True,
        "passed": passed,
        "harmonic_gauge_exchange": {
            "harmonic_gauge_kinetic_identity_exact": hg_kinetic_ok,
            "harmonic_gauge_involution_K2_eq_I10": involution_ok,
            "equal_energy_exchange_couplings_exact": exchange_ok,
            "ratios_to_static_static": ratios_map,
        },
        "irreducible_torsion_and_diagonal_coframe": {
            "decomp_24comp_exact": decomp_24_ok,
            "decomp_formula": "T_TEGR = (2/3)*t^2 - (2/3)*v^2 + (3/2)*a^2",
            "prescribed_static_diagonal_coframe_axial_zero": axial_zero_ok,
        },
        "weak_field_geodesic_benchmark": {
            "eps_test": float(EPS_WEAK_FIELD),
            "worldline_mass_cancels_and_rest_accel_kepler_exact": worldline_metric_ok,
            "light_bending_leading_exact": light_leading_ok,
            "model_comparison": rows,
        },
        "diagnostics": {"all_finite": True},
    }


# =============================================================================
# Validation, Formatting, & Main Entrypoint
# =============================================================================

def evaluate_run_valid(modules: Dict[str, Any]) -> Tuple[bool, bool, bool, int, int]:
    expected = ("P19A", "P19B", "P19C")
    if not has_exact_keys(modules, expected):
        return False, False, False, 0, len(expected)
    if not all_numeric_leaves_finite(modules, max_depth=12):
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

    p19a, p19b, p19c = modules["P19A"], modules["P19B"], modules["P19C"]

    # --- P19A validation ---
    if not has_exact_keys(p19a, ("module", "executed_ok", "passed", "local_lorentz_uniqueness", "full_16comp_hamiltonian_stability", "full_16_component_equivalence", "diagnostics")):
        return all_exec_ok, all_passed, False, passed_count, len(expected)
    a_ll, a_hs, a_eq, a_dg = p19a["local_lorentz_uniqueness"], p19a["full_16comp_hamiltonian_stability"], p19a["full_16_component_equivalence"], p19a["diagnostics"]
    if not (
        has_exact_keys(a_ll, ("plane_wave_pure_rotation_vanishes_uniquely_at_tegr", "position_space_rotation_divergence_witness_L_eq_2", "isolated_boost_space_slice_swap_exact", "tegr_ratio_c1_c2_c3"))
        and has_exact_keys(a_hs, ("exact_5block_helicity_decoupling", "pseudoscalar_kinetic_A_exact", "vector_diff_invariance_and_p10_constraint_exact", "vector_K_G_opposite_sign_theorem_exact", "AB_nonzero_instability_witnesses"))
        and has_exact_keys(a_eq, ("position_space_el_zero_count", "canonical_momentum_diff_nonzero_entries", "plane_wave_4d_16comp_exact_match"))
        and has_exact_keys(a_dg, ("all_finite",))
    ):
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    exp_wits = (
        ("A_pos_B_neg_G_neg_def", 1.0, -1.0, "K_pos_def_G_neg_def_unbounded_below"),
        ("A_pos_B_pos_indefinite_KG", 1.0, 2.0, "K_and_G_both_indefinite_negative_energy"),
        ("A_neg_B_pos_kinetic_ghosts", -1.0, 2.0, "K_neg_def_vector_and_pseudoscalar_ghosts"),
    )
    wlist = a_hs["AB_nonzero_instability_witnesses"]
    wit_ok = isinstance(wlist, list) and len(wlist) == len(exp_wits)
    if wit_ok:
        req_w = ("case", "A", "B", "c1", "c2", "c3", "K_diag_00", "K_diag_11", "G_diag_00", "G_diag_11", "pseudoscalar_kinetic_A", "diagnosis")
        num_w = ("A", "B", "c1", "c2", "c3", "K_diag_00", "K_diag_11", "G_diag_00", "G_diag_11", "pseudoscalar_kinetic_A")
        for row, (ec, ea, eb, ed) in zip(wlist, exp_wits):
            if not has_exact_keys(row, req_w) or not all(is_finite_real(row[k]) for k in num_w):
                wit_ok = False
                break
            ek00 = -2.0 * eb
            ek11 = 4.0 * ea / (ea + 2.0)
            if not (
                row["case"] == ec
                and row["diagnosis"] == ed
                and float(row["A"]) == ea
                and float(row["B"]) == eb
                and abs(float(row["c1"]) - (2.0 + ea) / 8.0) < 1.0e-15
                and abs(float(row["c2"]) - (2.0 - ea) / 4.0) < 1.0e-15
                and abs(float(row["c3"]) - (eb - 1.0)) < 1.0e-15
                and abs(float(row["K_diag_00"]) - ek00) < 1.0e-15
                and abs(float(row["K_diag_11"]) - ek11) < 1.0e-15
                and abs(float(row["G_diag_00"]) + ek11) < 1.0e-15
                and abs(float(row["G_diag_11"]) + ek00) < 1.0e-15
                and float(row["pseudoscalar_kinetic_A"]) == ea
            ):
                wit_ok = False
                break

    a_ok = bool(
        wit_ok
        and a_ll["plane_wave_pure_rotation_vanishes_uniquely_at_tegr"] is True
        and a_ll["position_space_rotation_divergence_witness_L_eq_2"] is True
        and a_ll["isolated_boost_space_slice_swap_exact"] is True
        and a_ll["tegr_ratio_c1_c2_c3"] == "[1/4, 1/2, -1]"
        and a_hs["exact_5block_helicity_decoupling"] is True
        and a_hs["pseudoscalar_kinetic_A_exact"] is True
        and a_hs["vector_diff_invariance_and_p10_constraint_exact"] is True
        and a_hs["vector_K_G_opposite_sign_theorem_exact"] is True
        and is_strict_int(a_eq["position_space_el_zero_count"]) and a_eq["position_space_el_zero_count"] == 16
        and is_strict_int(a_eq["canonical_momentum_diff_nonzero_entries"]) and a_eq["canonical_momentum_diff_nonzero_entries"] == 64
        and a_eq["plane_wave_4d_16comp_exact_match"] is True
        and a_dg["all_finite"] is True
    )

    # --- P19B validation ---
    if not has_exact_keys(p19b, ("module", "executed_ok", "passed", "full_scalar_and_branch_spectrum", "static_pressureless_ppn_and_minus_one_sign", "inplane_shear_waves", "diagnostics")):
        return all_exec_ok, all_passed, False, passed_count, len(expected)
    b_fs, b_st, b_gw, b_dg = p19b["full_scalar_and_branch_spectrum"], p19b["static_pressureless_ppn_and_minus_one_sign"], p19b["inplane_shear_waves"], p19b["diagnostics"]
    if not (
        has_exact_keys(b_fs, (
            "scalar_5mode_diff_invariance_exact", "full_scalar_L_eff_formula", "full_scalar_L_eff_exact",
            "type2_luminal_scalar_solves_all_16_EL", "diagonal_b3_zero_antisymmetric_obstruction_exact",
            "type2_A0_vector_pure_constraint_exact", "type3_B0_vector_pure_constraint_exact",
            "rank_scalar_H5_tegr", "rank_scalar_H5_type2_pos_c3", "rank_scalar_H5_type3_axial",
            "type2_pos_c3_scalar_kinetic_coeff", "type2_pos_c3_scalar_speed_over_c",
        ))
        and has_exact_keys(b_st, (
            "gamma_ppn_formula", "gamma_ppn_formula_exact",
            "c_eff_sourced_nondeg_formula", "c_eff_sourced_nondeg_exact",
            "degenerate_c3_minus_third_forces_rho_zero_exact",
            "nonneg_c3_strictly_below_half_on_A0_exact",
            "tegr_kills_scalar_and_locks_gamma1", "tegr_gamma_ppn", "tegr_c_eff_phi2",
            "pos_elast_c3_plus1_gamma_ppn", "pos_elast_c3_plus1_c_eff_phi2",
            "pos_elast_c3_plus1_abs_gamma_minus_1_over_sigma_cassini",
            "nonneg_c3_inf_abs_gamma_minus_1_over_sigma_cassini",
        ))
        and has_exact_keys(b_gw, ("gw_w_displacement_imposed_zero", "tegr_gw_matches_fp_positive_kinetic_speed_c", "gw_kinetic_coeff_tegr", "gw_speed_over_c"))
        and has_exact_keys(b_dg, ("all_finite",))
    ):
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    b_fs_nums = ("type2_pos_c3_scalar_kinetic_coeff", "type2_pos_c3_scalar_speed_over_c")
    b_st_nums = (
        "tegr_gamma_ppn", "tegr_c_eff_phi2", "pos_elast_c3_plus1_gamma_ppn", "pos_elast_c3_plus1_c_eff_phi2",
        "pos_elast_c3_plus1_abs_gamma_minus_1_over_sigma_cassini",
        "nonneg_c3_inf_abs_gamma_minus_1_over_sigma_cassini",
    )
    b_gw_nums = ("gw_kinetic_coeff_tegr", "gw_speed_over_c")
    exp_pos_gam = 1.0 / 3.0
    exp_pos_ceff = -4.0 / 3.0
    exp_cassini = abs(exp_pos_gam - 1.0) / SIGMA_CASSINI
    exp_inf_cassini = 0.5 / SIGMA_CASSINI

    b_ok = bool(
        all(is_finite_real(b_fs[k]) for k in b_fs_nums)
        and all(is_finite_real(b_st[k]) for k in b_st_nums)
        and all(is_finite_real(b_gw[k]) for k in b_gw_nums)
        and b_fs["scalar_5mode_diff_invariance_exact"] is True
        and b_fs["full_scalar_L_eff_formula"] == "2*(2*c1+c2)*(2*c1+c2+3*c3)/(2*c1+c2+c3)*(dot_Psi^2-(d_z Psi)^2)"
        and b_fs["full_scalar_L_eff_exact"] is True
        and b_fs["type2_luminal_scalar_solves_all_16_EL"] is True
        and b_fs["diagonal_b3_zero_antisymmetric_obstruction_exact"] is True
        and b_fs["type2_A0_vector_pure_constraint_exact"] is True
        and b_fs["type3_B0_vector_pure_constraint_exact"] is True
        and is_strict_int(b_fs["rank_scalar_H5_tegr"]) and b_fs["rank_scalar_H5_tegr"] == 2
        and is_strict_int(b_fs["rank_scalar_H5_type2_pos_c3"]) and b_fs["rank_scalar_H5_type2_pos_c3"] == 3
        and is_strict_int(b_fs["rank_scalar_H5_type3_axial"]) and b_fs["rank_scalar_H5_type3_axial"] == 2
        and float(b_fs["type2_pos_c3_scalar_kinetic_coeff"]) == 4.0
        and float(b_fs["type2_pos_c3_scalar_speed_over_c"]) == 1.0
        and b_st["gamma_ppn_formula"] == "c3 / (2*c1 + c2 + 2*c3)"
        and b_st["gamma_ppn_formula_exact"] is True
        and b_st["c_eff_sourced_nondeg_formula"] == "-(2*c1+c2)*(2*c1+c2+3*c3)/(2*c1+c2+2*c3)"
        and b_st["c_eff_sourced_nondeg_exact"] is True
        and b_st["degenerate_c3_minus_third_forces_rho_zero_exact"] is True
        and b_st["nonneg_c3_strictly_below_half_on_A0_exact"] is True
        and b_st["tegr_kills_scalar_and_locks_gamma1"] is True
        and float(b_st["tegr_gamma_ppn"]) == 1.0
        and float(b_st["tegr_c_eff_phi2"]) == -2.0
        and abs(float(b_st["pos_elast_c3_plus1_gamma_ppn"]) - exp_pos_gam) < 1.0e-15
        and abs(float(b_st["pos_elast_c3_plus1_c_eff_phi2"]) - exp_pos_ceff) < 1.0e-15
        and abs(float(b_st["pos_elast_c3_plus1_abs_gamma_minus_1_over_sigma_cassini"]) - exp_cassini) <= 1.0e-14 * exp_cassini
        and abs(float(b_st["nonneg_c3_inf_abs_gamma_minus_1_over_sigma_cassini"]) - exp_inf_cassini) <= 1.0e-14 * exp_inf_cassini
        and b_gw["gw_w_displacement_imposed_zero"] is True
        and b_gw["tegr_gw_matches_fp_positive_kinetic_speed_c"] is True
        and float(b_gw["gw_kinetic_coeff_tegr"]) == 2.0
        and float(b_gw["gw_speed_over_c"]) == 1.0
        and b_dg["all_finite"] is True
    )

    # --- P19C validation ---
    if not has_exact_keys(p19c, ("module", "executed_ok", "passed", "harmonic_gauge_exchange", "irreducible_torsion_and_diagonal_coframe", "weak_field_geodesic_benchmark", "diagnostics")):
        return all_exec_ok, all_passed, False, passed_count, len(expected)
    c_hg, c_it, c_wf, c_dg = p19c["harmonic_gauge_exchange"], p19c["irreducible_torsion_and_diagonal_coframe"], p19c["weak_field_geodesic_benchmark"], p19c["diagnostics"]
    if not (
        has_exact_keys(c_hg, ("harmonic_gauge_kinetic_identity_exact", "harmonic_gauge_involution_K2_eq_I10", "equal_energy_exchange_couplings_exact", "ratios_to_static_static"))
        and has_exact_keys(c_it, ("decomp_24comp_exact", "decomp_formula", "prescribed_static_diagonal_coframe_axial_zero"))
        and has_exact_keys(c_wf, ("eps_test", "worldline_mass_cancels_and_rest_accel_kepler_exact", "light_bending_leading_exact", "model_comparison"))
        and has_exact_keys(c_dg, ("all_finite",))
    ):
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    exp_ratios = {
        "static_static": 1.0,
        "static_light": 2.0,
        "parallel_light": 0.0,
        "antiparallel_light": 8.0,
        "perpendicular_light": 2.0,
    }
    rmap = c_hg["ratios_to_static_static"]
    ratios_ok = bool(
        has_exact_keys(rmap, exp_ratios.keys())
        and all(is_finite_real(rmap[k]) and float(rmap[k]) == v for k, v in exp_ratios.items())
    )

    exp_models = (
        ("tegr_gamma_1", 1.0),
        ("pos_elast_c3_plus1_gamma_1_3", 1.0 / 3.0),
        ("clock_only_gamma_0", 0.0),
    )
    mlist = c_wf["model_comparison"]
    wf_rows_ok = isinstance(mlist, list) and len(mlist) == len(exp_models) and is_finite_real(c_wf["eps_test"]) and float(c_wf["eps_test"]) == EPS_WEAK_FIELD
    if wf_rows_ok:
        req_mr = (
            "case", "gamma_ppn", "kepler_omega_sq_r3_over_GM", "deflection_rad",
            "deflection_over_GM_over_b", "leading_analytic_2_1_plus_gamma",
            "ratio_to_leading_gr_4GM_over_b", "rel_diff_from_leading",
        )
        num_mr = (
            "gamma_ppn", "kepler_omega_sq_r3_over_GM", "deflection_rad",
            "deflection_over_GM_over_b", "leading_analytic_2_1_plus_gamma",
            "ratio_to_leading_gr_4GM_over_b", "rel_diff_from_leading",
        )
        for row, (ecase, egam) in zip(mlist, exp_models):
            if not has_exact_keys(row, req_mr) or row["case"] != ecase or not all(is_finite_real(row[k]) for k in num_mr):
                wf_rows_ok = False
                break
            dth_ind, gmb_ind = _null_deflection_linearized_metric(EPS_WEAK_FIELD, egam, n_pts=48, panels=6)
            coeff_ind = dth_ind / gmb_ind
            lead_ind = 2.0 * (1.0 + egam)
            rel_ind = abs(coeff_ind - lead_ind) / lead_ind
            kep_ind = 1.0 / (1.0 + egam * EPS_WEAK_FIELD)
            if not (
                abs(float(row["gamma_ppn"]) - egam) < 1.0e-15
                and abs(float(row["kepler_omega_sq_r3_over_GM"]) - kep_ind) < 1.0e-15
                and abs(float(row["deflection_rad"]) - dth_ind) <= 1.0e-13 * dth_ind
                and abs(float(row["deflection_over_GM_over_b"]) - coeff_ind) <= 1.0e-13 * coeff_ind
                and abs(float(row["leading_analytic_2_1_plus_gamma"]) - lead_ind) < 1.0e-15
                and abs(float(row["ratio_to_leading_gr_4GM_over_b"]) - coeff_ind / 4.0) < 1.0e-13
                and float(row["rel_diff_from_leading"]) > 0.0
                and abs(float(row["rel_diff_from_leading"]) - abs(float(row["deflection_over_GM_over_b"]) - float(row["leading_analytic_2_1_plus_gamma"])) / float(row["leading_analytic_2_1_plus_gamma"])) <= 1.0e-15
                and abs(float(row["rel_diff_from_leading"]) - rel_ind) <= 1.0e-8 * rel_ind
                and float(row["rel_diff_from_leading"]) < 1.0e-5
            ):
                wf_rows_ok = False
                break

    c_ok = bool(
        ratios_ok
        and wf_rows_ok
        and c_hg["harmonic_gauge_kinetic_identity_exact"] is True
        and c_hg["harmonic_gauge_involution_K2_eq_I10"] is True
        and c_hg["equal_energy_exchange_couplings_exact"] is True
        and c_it["decomp_24comp_exact"] is True
        and c_it["decomp_formula"] == "T_TEGR = (2/3)*t^2 - (2/3)*v^2 + (3/2)*a^2"
        and c_it["prescribed_static_diagonal_coframe_axial_zero"] is True
        and c_wf["worldline_mass_cancels_and_rest_accel_kepler_exact"] is True
        and c_wf["light_bending_leading_exact"] is True
        and c_dg["all_finite"] is True
    )

    run_valid = bool(all_passed and a_ok and b_ok and c_ok)
    return all_exec_ok, all_passed, run_valid, passed_count, len(expected)


def evaluate_record_valid(results: Dict[str, Any], expected_script: Any = None, expected_sha256: Any = None) -> bool:
    req_root = ("probe", "script", "script_sha256", "elapsed_seconds", "modules", "overall")
    req_ov = ("module_count", "passed_count", "all_modules_executed_ok", "all_modules_passed", "run_valid")
    if not has_exact_keys(results, req_root) or not all_numeric_leaves_finite(results, max_depth=14):
        return False
    # Validate provenance field types independently of explicit expected_* arguments
    if not (isinstance(results["script"], str) and len(results["script"]) > 0 and is_valid_sha256_hex(results["script_sha256"])):
        return False
    exp_script_val = str(SCRIPT_PATH) if expected_script is None else expected_script
    exp_sha_val = compute_script_sha256(SCRIPT_PATH) if expected_sha256 is None else expected_sha256
    if not (isinstance(exp_script_val, str) and len(exp_script_val) > 0 and is_valid_sha256_hex(exp_sha_val)):
        return False
    if results["probe"] != "Probe 19" or results["script"] != exp_script_val or results["script_sha256"] != exp_sha_val:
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
    a, b, c = m["P19A"], m["P19B"], m["P19C"]
    ov = results["overall"]
    a_ll = a["local_lorentz_uniqueness"]
    a_hs = a["full_16comp_hamiltonian_stability"]
    a_eq = a["full_16_component_equivalence"]
    b_fs = b["full_scalar_and_branch_spectrum"]
    b_st = b["static_pressureless_ppn_and_minus_one_sign"]
    b_gw = b["inplane_shear_waves"]
    c_hg = c["harmonic_gauge_exchange"]
    c_it = c["irreducible_torsion_and_diagonal_coframe"]
    c_wf = c["weak_field_geodesic_benchmark"]
    r_tegr, r_pos, r_clk = c_wf["model_comparison"]

    lines = [
        "=== Probe 19: In-Plane (W = 0 Imposed) Teleparallel Frame Gravity (Linearized 3+1D Equivalence) ===",
        f"script_sha256: {results['script_sha256']}",
        "",
        f"[P19A] Local-Lorentz Uniqueness, Full 16-Comp Hamiltonian Stability, & EL Equivalence: {'PASS' if a['passed'] else 'FAIL'}",
        f"  Common-k 4D plane-wave L_NGR(w)=0 uniquely locks TEGR {a_ll['tegr_ratio_c1_c2_c3']} ({a_ll['plane_wave_pure_rotation_vanishes_uniquely_at_tegr']}); "
        f"position-space witness L_TEGR(w)=+2 ({a_ll['position_space_rotation_divergence_witness_L_eq_2']}) confirms nontrivial boundary divergence",
        f"  Full 16x16 decoupling ({a_hs['exact_5block_helicity_decoupling']}): pseudoscalar A>=0 ({a_hs['pseudoscalar_kinetic_A_exact']}) + "
        f"constraint-solved vector H_vec (k3!=0) K=-G_swap theorem ({a_hs['vector_K_G_opposite_sign_theorem_exact']}) force A=0 or B=0 for bounded-below H",
        f"  Full 16-comp position-space EL(L_TEGR - L_FP)=0: {a_eq['position_space_el_zero_count']}/16 zero "
        f"({a_eq['canonical_momentum_diff_nonzero_entries']}/64 nonzero canonical-momentum diff); 4D plane-wave match: {a_eq['plane_wave_4d_16comp_exact_match']}",
        "",
        f"[P19B] Full 5-Mode Scalar/Branch Spectrum, Static P=0 gamma_PPN, & W=0 +/x Waves: {'PASS' if b['passed'] else 'FAIL'}",
        f"  TEGR (A=B=0): scalar H5 generic off-shell rank={b_fs['rank_scalar_H5_tegr']} (0 scalar dof), static P=0 gamma_PPN={b_st['tegr_gamma_ppn']:.1f}, "
        f"c_eff(Phi)={b_st['tegr_c_eff_phi2']:.1f} ({b_st['tegr_kills_scalar_and_locks_gamma1']}); Type-3 (B=0,A>0) adds 1 axial mode (generic off-shell rank={b_fs['rank_scalar_H5_type3_axial']})",
        f"  Type-2 pos-elast (1/4,1/2,+1): vector pure constraint ({b_fs['type2_A0_vector_pure_constraint_exact']}), full 5-mode scalar (k3!=0, generic off-shell rank={b_fs['rank_scalar_H5_type2_pos_c3']}, drops to 2 on-shell) "
        f"propagates 1 luminal (+{b_fs['type2_pos_c3_scalar_kinetic_coeff']:.0f}, {b_fs['type2_pos_c3_scalar_speed_over_c']:.1f} c) Spin-0 wave solving 16/16 EL on-shell ({b_fs['type2_luminal_scalar_solves_all_16_EL']})",
        f"  Static P=0 finite-gamma sourced PPN (finite gamma requires 2c1+c2+2c3!=0; rho!=0 requires (2c1+c2)(2c1+c2+3c3)!=0; c3=-1/3 forces rho=0: {b_st['degenerate_c3_minus_third_forces_rho_zero_exact']}): "
        f"on A=0, all finite c3>=0 satisfy gamma<1/2 ({b_st['nonneg_c3_strictly_below_half_on_A0_exact']}, > {b_st['nonneg_c3_inf_abs_gamma_minus_1_over_sigma_cassini']:.1f} sigma_Cassini inf); "
        f"c3=+1 stays attractive (c_eff={b_st['pos_elast_c3_plus1_c_eff_phi2']:.4f}) with gamma_PPN={b_st['pos_elast_c3_plus1_gamma_ppn']:.6f} ({b_st['pos_elast_c3_plus1_abs_gamma_minus_1_over_sigma_cassini']:.1f} x sigma_Cassini=2.3e-5)",
        f"  In-plane (W=0 imposed) +/x shear waves: matches FP with positive kinetic coeff {b_gw['gw_kinetic_coeff_tegr']:.1f} and speed {b_gw['gw_speed_over_c']:.1f} c ({b_gw['tegr_gw_matches_fp_positive_kinetic_speed_c']})",
        "",
        f"[P19C] Tree-Level Exchange, Irreducible Torsion, & Prescribed-Metric Geodesics: {'PASS' if c['passed'] else 'FAIL'}",
        f"  Harmonic gauge K^2=I_10 ({c_hg['harmonic_gauge_involution_K2_eq_I10']}), equal-energy conserved-source exchange ratios vs static-static: "
        f"mass-mass={c_hg['ratios_to_static_static']['static_static']:.1f}x, mass-light={c_hg['ratios_to_static_static']['static_light']:.1f}x, "
        f"par-light={c_hg['ratios_to_static_static']['parallel_light']:.1f}x, antipar-light={c_hg['ratios_to_static_static']['antiparallel_light']:.1f}x, perp-light={c_hg['ratios_to_static_static']['perpendicular_light']:.1f}x",
        f"  24-comp torsion {c_it['decomp_formula']} ({c_it['decomp_24comp_exact']}); axial a_mu=0 on prescribed static diagonal coframe ({c_it['prescribed_static_diagonal_coframe_axial_zero']})",
        f"  Prescribed linearized metric (eps=GM/r_min={c_wf['eps_test']:.0e}; rest d^2r/dt^2 & Kepler exact={c_wf['worldline_mass_cancels_and_rest_accel_kepler_exact']}, leading O(GM/b) exact={c_wf['light_bending_leading_exact']}): "
        f"TEGR Delta_theta/(GM/b)={r_tegr['deflection_over_GM_over_b']:.7f} ({r_tegr['ratio_to_leading_gr_4GM_over_b']:.6f}x leading GR 4GM/b), "
        f"c3=+1 -> {r_pos['deflection_over_GM_over_b']:.7f} ({r_pos['ratio_to_leading_gr_4GM_over_b']:.6f}x), "
        f"clock-only -> {r_clk['deflection_over_GM_over_b']:.7f} ({r_clk['ratio_to_leading_gr_4GM_over_b']:.6f}x)",
        "  Scope note: linearized 3+1D NGR/TEGR spectrum and prescribed comparison metrics only (TEGR/FP equivalence holds at TEGR coefficients; W=0 & geodesic worldline imposed); nonlinear GR/TEGR 2PN terms, spinor-torsion coupling, CC balance, and dynamical 2-knot sourcing remain open for Step 2.",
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
        "P19A": run_p19a_local_lorentz_and_equivalence(),
        "P19B": run_p19b_branches_gamma_and_gw(),
        "P19C": run_p19c_exchange_torsion_and_weak_field(),
    }
    all_exec_ok, all_passed, run_valid, passed_count, mod_count = evaluate_run_valid(modules)
    elapsed = time.perf_counter() - t0

    results: Dict[str, Any] = {
        "probe": "Probe 19",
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
        sys.stderr.write("ERROR: Probe 19 failed strict record validation before staging outputs.\n")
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
