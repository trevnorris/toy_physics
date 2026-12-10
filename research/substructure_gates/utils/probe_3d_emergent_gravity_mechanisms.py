#!/usr/bin/env python3
"""
Probe 16: First-Principles Head-to-Head Derivation & Stress Test of Emergent Metric Mechanisms
(Mechanism 1: 4+1D Brane Bending / Warped-Bulk w-Sinking vs. Mechanism 2: 4D Condensate
Orientation Frame / Tetrad Dislocation Elasticity + Sakharov G_ind SM Species Balance +
vDVZ & Weinberg-Witten No-Go Gates).

Deterministic, 0 AST Assert nodes, 0 script-level RNG.

Modules:
  P16A: Mechanism 1 -- 4+1D brane embedding g_{mu nu} = G_{AB}(X) d_mu X^A d_nu X^B (NO 4D GR input):
        (1) Flat 4+1D bulk static dimple W(r): exact symbolic proof that g_00 = -1 and Gamma^r_00 = 0
            identically (EXACT ZERO 0PN Newtonian gravity), plus exact Flamm-paraboloid null-geodesic
            deflection vs full Schwarzschild GR across eps = r_s/b in {1e-5..1e-2} (proving Flamm gives
            1/2 of GR's 4GM/(c^2 b) light bending at leading O(eps) order and zero 0PN fall).
        (2) Lorentz-invariant warped 4+1D bulk ds_5^2 = exp(-2kw) eta_{mu nu} dx^mu dx^nu + dw^2:
            exact symbolic weak-field proof that prescribed W(r) = (r_s/(2k))/r yields test-particle 0PN
            coefficient a = -GM/r^2, BUT conformal factor exp(-2kw) sets gamma_PPN = -1 and cancels out of
            null geodesics identically -- killing 1PN O(r_s/b) light bending to EXACT ZERO (leaving only
            O(eps^2/(k b)^2) slope bending, verified by quadrature) plus 0 independent Spin-2 polarizations
            (1 embedding scalar displacement DOF only).
        (3) Anisotropic warped bulk (A(w)=exp(-k_t w), B(w)=exp(+k_x w)): symbolic proof that forcing
            gamma_PPN = k_x/k_t = +1 forces coordinate light speed c(w) = exp(-2 k_t w) to vary across
            w-slices, excluding a common boost symmetry while supplying 0 independent Spin-2 polarizations.
        (4) Honest RS2 contrast: exact symbolic verification of the 5D bulk-graviton volcano zero mode
            psi_0(w) = sqrt(k)(1 + k|w|)^(-3/2) (norm 1, exact jump -3k, G_4 = k G_5), proving RS2
            Spin-2 gravity comes from 5D bulk metric gravitons rather than brane bending W(x).

  P16B: Mechanism 2 -- 4D condensate orientation frame / tetrad e^a_mu = delta^a_mu + (1/2)h_{a mu} + w_{a mu}
        (16 real components, NO curved-metric R(g) input; purely quadratic torsion/dislocation curl
        L_TE(c1,c2,c3) = -(c1 T_{lmn}T^{lmn} + c2 T_{lmn}T^{mln} + c3 T^m_{mn}T_r^{rn})):
        (1) Full 3+1D 16x16 symbolic momentum-space operator derivation proving that at the UNIQUE
            ratio (c1,c2,c3) = (1/4, 1/2, -1):
            (a) ALL 6 antisymmetric frame-twist components w_{mu nu} decouple identically (exact
                local Lorentz symmetry emerges without putting it in by hand);
            (b) the 10x10 symmetric block matches linearized Einstein-Hilbert Fierz-Pauli identically
                over all 4-momenta k_mu (exact nullity 6 + 4 = 10 off-shell, 2 positive-energy
                massless helicity +-2 modes on-shell at speed c, linearized static gamma_PPN = +1).
        (2) Exact constraint-eliminated detuning spectrum & static PPN gamma_PPN(c3) = c3/(2 c3 + 1):
            eliminating the non-dynamical shift/scalar constraints across general (c1, c2, c3) with
            A = 2 c1 + c2 and A + c3 != 0 yields L_scalar = 2 A ((A + 3 c3)/(A + c3))(w^2 - p^2) t^2:
            c3=-0.98 -> physical scalar ghost (-194) + 905 sigma Cassini fail; c3=-1.02 -> healthy
            quadratic luminal scalar (+206), still killed by Cassini at 837 sigma; naive (0.5,0,0) has a
            physical vector ghost (-1) with healthy scalar (+2); c1=0.26 has physical vector + scalar
            ghosts (-0.02, -5049/25); c2=0.52 has physical vector + axial + scalar ghosts (-0.02/-0.0408,
            -0.04, -5049/25).
        (3) Exact symbolic 4x4 Clifford Dirac-operator local-Lorentz covariance test: bare frame Dirac
            operator i gamma^a e_a^mu d_mu breaks local SO(1,3) by a nonzero derivative obstruction, while
            a transforming spin connection delta(Omega_mu) = -d_mu(delta_S) restores exact covariance
            (with honest scope note that independent spin-connection covariance alone leaves all three
            covariant torsion terms Lorentz invariant, and minimal Levi-Civita Dirac coupling fixes only
            the induced Ricci contribution rather than forbidding an independent bare torsion term).

  P16C: Sakharov G_ind Full Standard-Model Background-Action Species Balance & UV Scale Audit:
        (1) Algebraic 1-loop Seeley-DeWitt weights under a common Schwinger proper-time cutoff with zero
            bare EH term (+1 minimal Spin-0, 0 conformal Spin-0, +1 Weyl Spin-1/2, -4 massless Spin-1 gauge,
            in units of Lambda_UV^2 / (192 pi^2); regulator-dependent background-action coefficient).
        (2) Exact Standard-Model generation scan (1, 2, 3, 4 generations, with/without nu_R, minimal vs
            conformal Higgs): proves 12 SM gauge bosons (-48) overwhelm 1 or 2 generations (-29, -14, -12,
            WRONG repulsive sign G_ind < 0 with signed 10 TeV ratios!), and N_gen = 3 is the EXACT minimum
            generation count flipping G_ind positive (+1 without nu_R, +4 with 3 nu_R for minimal Higgs;
            exact 0 cancellation with undefined G_ind/G_N for 3-gen + 3 nu_R + conformal Higgs!).
        (3) Hard UV-scale & Geometry-3 hierarchy audit: quantifies Lambda_UV = 3.070 M_Pl (SM+3nu_R) and
            6.140 M_Pl (SM), proves a 10 TeV dissolution scale makes G_ind ~1.40e31x too strong (requiring
            N_Dvali ~ 5.6e31 hidden Weyl modes), and computes Geometry-3 k L = ln(M_Pl / v_EW) = 38.442.

  P16D: Exact vDVZ Discontinuity, Weinberg-Witten 10x10 Rotation Selection Rule & Scorecard:
        (1) Exact symbolic static-exchange propagator proof comparing massless Spin-2 (c_tr = -1/2 ->
            gamma_PPN = 1), massive Fierz-Pauli m_g -> 0+ (c_tr = -1/3 -> 3/4 GR light bending,
            gamma_PPN = 1/2, killed by Cassini), and naive trace-free-less symmetric tensor (c_tr = 0 ->
            1/2 GR light bending, gamma_PPN = 0, killed by Cassini).
        (2) Exact symbolic 10x10 SO(3) rotation representation proof of the Weinberg-Witten (1980)
            head-on reflection selection rule on symmetric rank-2 tensors T^{mu nu}: explicit Hermitian
            J_z^{(T)} spectrum is {-2, -1, -1, 0, 0, 0, 0, +1, +1, +2} (max |m_z| = 2), proving Spin-1
            reflection (|Delta J_z| = 2) is ALLOWED while Spin-2 reflection (|Delta J_z| = 4) forces
            <p',+2|T^{mu nu}(0)|p,+2> = 0 identically (combined with forward-limit continuity for the full
            Weinberg-Witten no-go argument).
        (3) Quantitative Mechanism 1 vs Mechanism 2 gate scorecard.
"""

from __future__ import annotations

import hashlib
import json
import math
import pathlib
import sys
import time
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
import scipy.integrate as spi
import scipy.optimize as spo
import sympy as sp

SCRIPT_PATH = pathlib.Path(__file__).resolve()
RESULTS_DIR = SCRIPT_PATH.parent.parent / "results"
JSON_OUT = RESULTS_DIR / "probe16_3d_emergent_gravity_mechanisms_results.json"
STDOUT_OUT = RESULTS_DIR / "probe16_3d_emergent_gravity_mechanisms_stdout.txt"

# Physical constants (CODATA 2018 / PDG rounded reference values)
M_PL_GEV = 1.220890e19       # Non-reduced Planck mass sqrt(hbar c / G_N) in GeV
V_EW_GEV = 246.21965         # Electroweak Higgs VEV in GeV
LAMBDA_10TEV_GEV = 1.0e4     # 10 TeV reference scale
CASSINI_GAMMA_EXP = 1.000021
CASSINI_GAMMA_SIGMA = 2.3e-5


def compute_script_sha256(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def is_strict_bool(val: Any) -> bool:
    return isinstance(val, bool)


def is_strict_int(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def is_finite_real(val: Any) -> bool:
    if isinstance(val, bool) or not isinstance(val, (int, float, np.floating, np.integer)):
        return False
    try:
        return math.isfinite(float(val))
    except OverflowError:
        return False


def all_numeric_leaves_finite(obj: Any) -> bool:
    """Recursively verify every non-bool numeric leaf is finite (handles OverflowError cleanly)."""
    if obj is None or isinstance(obj, bool):
        return True
    if isinstance(obj, (int, float, np.integer, np.floating)):
        try:
            return math.isfinite(float(obj))
        except OverflowError:
            return False
    if isinstance(obj, str):
        return True
    if isinstance(obj, dict):
        return all(all_numeric_leaves_finite(v) for v in obj.values())
    if isinstance(obj, (list, tuple)):
        return all(all_numeric_leaves_finite(v) for v in obj)
    return False


def safe_max_finite(vals: Sequence[Any]) -> Tuple[bool, float]:
    """Check finiteness of every element BEFORE taking max (NaN-safe, operand-order independent)."""
    if len(vals) == 0:
        return False, 0.0
    parsed: List[float] = []
    for v in vals:
        if not is_finite_real(v):
            return False, 0.0
        parsed.append(float(v))
    return True, max(parsed)


def safe_min_finite(vals: Sequence[Any]) -> Tuple[bool, float]:
    """Check finiteness of every element BEFORE taking min (NaN-safe, operand-order independent)."""
    if len(vals) == 0:
        return False, 0.0
    parsed: List[float] = []
    for v in vals:
        if not is_finite_real(v):
            return False, 0.0
        parsed.append(float(v))
    return True, min(parsed)


# =============================================================================
# MODULE P16A: Mechanism 1 -- 4+1D Brane Embedding (Flat vs Warped vs Anisotropic vs RS2)
# =============================================================================

def _exact_schwarzschild_deflection(eps: float) -> Tuple[float, float]:
    """
    Exact null-geodesic deflection angle Delta_phi_GR for Schwarzschild metric
    ds^2 = -(1 - r_s/r)dt^2 + (1 - r_s/r)^(-1) dr^2 + r^2 dphi^2
    with dimensionless parameter eps = r_s / b = 2GM / (c^2 b) < 2/(3 sqrt(3)).

    Solves cubic eps * x^3 - x^2 + 1 = 0 where x = b * u = b / r.
    Using exact substitution x = x_m * (1 - t^2) removes endpoint singularities completely!
    """
    # Bracketed root finding on [1, sqrt(3)] across 0 < eps < 2/(3 sqrt(3)):
    # f(x) = eps * x^3 - x^2 + 1 satisfies f(1) = eps > 0 and f(sqrt(3)) = 3*sqrt(3)*eps - 2 < 0,
    # keeping x_hi = sqrt(3) bounded even as eps -> 0+ (zero OverflowError for tiny eps!).
    # Note: verified for weak-to-moderate fields (away from the logarithmic photon-sphere divergence eps -> 2/(3 sqrt(3))-).
    def f_cubic(x: float) -> float:
        return eps * (x ** 3) - (x ** 2) + 1.0

    x_hi = math.sqrt(3.0)
    x_m = float(spo.brentq(f_cubic, 1.0, x_hi, xtol=1.0e-15, rtol=1.0e-15, maxiter=200))
    cubic_res = abs(f_cubic(x_m))

    # Exact cancellation-free substitution x = x_m * sin(theta), theta in [0, pi/2]:
    # Since 1 - x_m^2 + eps * x_m^3 = 0:
    #   1 - x^2 + eps * x^3 = (x_m^2 - x^2) * (1 - eps * x_m * (1 + sin(theta) + sin^2(theta)) / (1 + sin(theta)))
    # The factor sqrt(x_m^2 - x^2) = x_m cos(theta) cancels dx = x_m cos(theta) dtheta identically!
    def integrand(theta: float) -> float:
        s = math.sin(theta)
        h = eps * x_m * (1.0 + s + s * s) / (1.0 + s)
        sq = math.sqrt(max(0.0, 1.0 - h))
        return h / (sq * (1.0 + sq))

    val, _ = spi.quad(integrand, 0.0, 0.5 * math.pi, epsabs=1.0e-14, epsrel=1.0e-12, limit=400)
    return 2.0 * val, cubic_res


def _exact_flamm_deflection(eps: float) -> float:
    """
    Exact null-geodesic deflection angle for static flat-4D-bulk Flamm paraboloid
    W(r) = 2 sqrt(r_s (r - r_s)), giving g_00 = -1, g_rr = (1 - r_s/r)^(-1), g_phiphi = r^2.
    Null equation: (dx/dphi)^2 = (1 - eps*x)*(1 - x^2), x = b/r in [0, 1].
    With x = sin(theta): Delta_phi = 2 int_0^{pi/2} dtheta / sqrt(1 - eps sin(theta)) - pi.
    """
    def integrand(theta: float) -> float:
        s = math.sin(theta)
        # Cancellation-free integrand for (1/sqrt(1 - eps*s) - 1) = eps*s / (sqrt(1-eps*s)*(1+sqrt(1-eps*s)))
        sq = math.sqrt(1.0 - eps * s)
        return (eps * s) / (sq * (1.0 + sq))

    val, _ = spi.quad(integrand, 0.0, 0.5 * math.pi, epsabs=1.0e-14, epsrel=1.0e-12, limit=200)
    return 2.0 * val


def _exact_warped_brane_deflection(eps: float, kb: float) -> float:
    """
    Exact null-geodesic deflection for Lorentz-invariant warped 4+1D bulk
    ds_5^2 = exp(-2 k w) eta_{mu nu} dx^mu dx^nu + dw^2
    with static brane dimple W(r) = alpha_W / r where k * alpha_W = r_s / 2 = GM/c^2
    (chosen so g_00 = -exp(-2 k W) = -(1 - r_s/r + ...) reproduces EXACT 0PN free fall!).

    Because exp(-2 k W) cancels out of ds^2 = 0 identically, null rays obey:
      -dt^2 + (1 + exp(2 k W) (W')^2) dr^2 + r^2 dphi^2 = 0.
    In dimensionless x = b/r = sin(theta), k*W = (eps/2)*x, W'(r) = -alpha_W/r^2 = -(eps/(2 k b))*x^2,
    so exp(2 k W) (W')^2 = exp(eps*x) * (eps^2 / (4 * kb^2)) * x^4.
    Exact deflection (cancellation-free):
      Delta_phi = 2 * int_0^{pi/2} (sqrt(1 + g(sin theta)) - 1) dtheta
                = 2 * int_0^{pi/2} g(sin theta) / (sqrt(1 + g(sin theta)) + 1) dtheta.
    """
    pref = (eps * eps) / (4.0 * kb * kb)

    def integrand(theta: float) -> float:
        s = math.sin(theta)
        g_val = pref * math.exp(eps * s) * (s ** 4)
        return g_val / (math.sqrt(1.0 + g_val) + 1.0)

    val, _ = spi.quad(integrand, 0.0, 0.5 * math.pi, epsabs=1.0e-14, epsrel=1.0e-12, limit=200)
    return 2.0 * val


def run_p16a_brane_embedding_gravity() -> Dict[str, Any]:
    # ------------------------------------------------------------------
    # 1. Symbolic proofs for Flat Bulk, Warped Bulk, and Anisotropic Bulk
    # ------------------------------------------------------------------
    r, k, k_t, k_x, alpha_w, r_s, w_sym = sp.symbols("r k k_t k_x alpha_w r_s w", positive=True)
    W_fn = sp.Function("W")(r)

    # (a) Flat 4+1D bulk induced metric for arbitrary static W(r):
    g00_flat = sp.Integer(-1)
    grr_flat = 1 + sp.diff(W_fn, r) ** 2
    gamma_r_00_flat = sp.simplify(-sp.Rational(1, 2) * (1 / grr_flat) * sp.diff(g00_flat, r))
    flat_zero_0pn_exact = bool(gamma_r_00_flat == 0)

    # Check Flamm paraboloid W(r) = 2 sqrt(r_s (r - r_s)) yields exact Schwarzschild g_rr = 1/(1 - r_s/r)
    W_flamm = 2 * sp.sqrt(r_s * (r - r_s))
    grr_flamm = sp.simplify(1 + sp.diff(W_flamm, r) ** 2)
    grr_schw = 1 / (1 - r_s / r)
    flamm_grr_exact = bool(sp.simplify(grr_flamm - grr_schw) == 0)

    # (b) Lorentz-invariant warped bulk ds_5^2 = exp(-2kw) eta_{mu nu} dx^mu dx^nu + dw^2
    # Static dimple W(r) = alpha_w / r with k * alpha_w = r_s / 2
    W_dimple = (r_s / (2 * k)) / r
    g00_warped = -sp.exp(-2 * k * W_dimple)
    gxx_warped_conf = sp.exp(-2 * k * W_dimple)  # tangential component; radial adds (W')^2 = O(1/r^4)
    grr_warped = sp.exp(-2 * k * W_dimple) + sp.diff(W_dimple, r) ** 2

    # Expand in small parameter u = 1/r around u = 0 to O(u^2)
    u = sp.Symbol("u", positive=True)
    g00_series = sp.series(g00_warped.subs(r, 1 / u), u, 0, 3).removeO()
    gxx_series = sp.series(gxx_warped_conf.subs(r, 1 / u), u, 0, 3).removeO()
    grr_series = sp.series(grr_warped.subs(r, 1 / u), u, 0, 3).removeO()

    # Standard isotropic PPN metric: g_00 = -(1 - 2 U), g_ij = (1 + 2 gamma_PPN U) delta_ij with U = r_s u / 2
    # Extract linear u coefficients:
    c_g00_u = sp.simplify(sp.expand(g00_series).coeff(u, 1))   # should be +r_s (since g_00 = -1 + r_s*u)
    c_gxx_u = sp.simplify(sp.expand(gxx_series).coeff(u, 1))   # should be -r_s (since g_xx = 1 - r_s*u)
    c_grr_u = sp.simplify(sp.expand(grr_series).coeff(u, 1))   # should also be -r_s (slope is O(u^4))

    gamma_ppn_warped_sym = sp.simplify(c_gxx_u / c_g00_u)  # in -(1 - 2U) and (1 + 2*gamma*U): coeff ratio is +gamma?
    # Careful sign check: g_00 = -1 + 2U => coeff(u,1) = +r_s = +2U/u.
    # g_ij = +1 + 2*gamma*U => coeff(u,1) = +gamma*r_s = +2*gamma*U/u.
    # Therefore gamma_PPN = c_gxx_u / c_g00_u = (-r_s) / (+r_s) = -1!
    warped_0pn_exact = bool(sp.simplify(c_g00_u - r_s) == 0)
    warped_gamma_minus_one_exact = bool(
        sp.simplify(gamma_ppn_warped_sym + 1) == 0
        and sp.simplify(c_grr_u - c_gxx_u) == 0
    )

    # Check exact Christoffel 0PN acceleration for warped bulk: Gamma^r_00 = -(1/2) g^{rr} d_r g_00
    gamma_r_00_warped = sp.simplify(-sp.Rational(1, 2) * (1 / grr_warped) * sp.diff(g00_warped, r))
    gamma_r_00_warped_lead = sp.series(gamma_r_00_warped.subs(r, 1 / u), u, 0, 3).removeO()
    warped_accel_exact = bool(sp.simplify(sp.expand(gamma_r_00_warped_lead).coeff(u, 2) - r_s / 2) == 0)

    # Verify conformal cancellation of null light-cone speed in warped bulk (when slope W' -> 0):
    # ds^2 = exp(-2kW)(-dt^2 + dx^2) = 0 => |dx/dt| = 1 identically (zero O(r_s/b) refraction!)
    c_conf_sq = sp.simplify((-g00_warped) / gxx_warped_conf)
    warped_conformal_c_unity = bool(c_conf_sq == 1)

    # (c) Anisotropic warped bulk: ds_5^2 = -exp(-2 k_t w) dt^2 + exp(+2 k_x w) dx^2 + dw^2
    W_aniso = (r_s / (2 * k_t)) / r
    g00_aniso = -sp.exp(-2 * k_t * W_aniso)
    gxx_aniso = sp.exp(2 * k_x * W_aniso)
    c_aniso_u = sp.simplify(sp.expand(sp.series(gxx_aniso.subs(r, 1 / u), u, 0, 2).removeO()).coeff(u, 1))
    c0_aniso_u = sp.simplify(sp.expand(sp.series(g00_aniso.subs(r, 1 / u), u, 0, 2).removeO()).coeff(u, 1))
    gamma_ppn_aniso = sp.simplify(c_aniso_u / c0_aniso_u)  # = k_x / k_t
    c_local_aniso_w = sp.simplify(sp.sqrt((-(-sp.exp(-2 * k_t * w_sym))) / sp.exp(2 * k_x * w_sym)))
    # At k_x = k_t (required for gamma_PPN = +1): c(w) = exp(-2 k_t w), d/dw c(w) = -2 k_t c(w) != 0
    aniso_gamma_condition_ok = bool(sp.simplify(gamma_ppn_aniso - k_x / k_t) == 0)
    aniso_lorentz_broken = bool(sp.simplify(sp.diff(c_local_aniso_w.subs(k_x, k_t), w_sym) + 2 * k_t * sp.exp(-2 * k_t * w_sym)) == 0)

    # (d) RS2 5D bulk-graviton volcano zero mode contrast:
    # V_RS(w) = (15/4) k^2 / (1 + k w)^2  for w > 0, plus -3 k delta(w)
    psi0_pos = sp.sqrt(k) * (1 + k * w_sym) ** (-sp.Rational(3, 2))
    V_rs_pos = sp.Rational(15, 4) * k**2 / (1 + k * w_sym) ** 2
    rs2_schrod_res = sp.simplify(-sp.diff(psi0_pos, w_sym, 2) + V_rs_pos * psi0_pos)
    rs2_jump_lhs = sp.simplify(2 * sp.diff(psi0_pos, w_sym).subs(w_sym, 0))  # psi'(0+) - psi'(0-) = 2 psi'(0+)
    rs2_jump_rhs = sp.simplify(-3 * k * psi0_pos.subs(w_sym, 0))
    rs2_norm = sp.simplify(2 * sp.integrate(psi0_pos ** 2, (w_sym, 0, sp.oo)))
    rs2_zero_mode_exact = bool(
        rs2_schrod_res == 0
        and sp.simplify(rs2_jump_lhs - rs2_jump_rhs) == 0
        and sp.simplify(rs2_norm - 1) == 0
    )

    # ------------------------------------------------------------------
    # 2. Numerical Null-Geodesic Comparison Table across eps = r_s / b
    # ------------------------------------------------------------------
    eps_grid = [1.0e-5, 1.0e-4, 1.0e-3, 1.0e-2]
    kb_ref = 10.0
    deflection_rows: List[Dict[str, Any]] = []
    max_cubic_res = 0.0
    max_flamm_asymp_rel_err = 0.0
    max_gr_asymp_rel_err = 0.0
    max_warped_asymp_rel_err = 0.0

    for eps in eps_grid:
        dphi_gr, c_res = _exact_schwarzschild_deflection(eps)
        dphi_flamm = _exact_flamm_deflection(eps)
        dphi_warped = _exact_warped_brane_deflection(eps, kb_ref)

        # Leading + NLO asymptotics:
        gr_nlo = 2.0 * eps + (15.0 * math.pi / 16.0) * (eps ** 2)
        flamm_nlo = eps + (3.0 * math.pi / 16.0) * (eps ** 2)
        warped_lo = (3.0 * math.pi / 64.0) * (eps ** 2) / (kb_ref ** 2)

        gr_rel = abs(dphi_gr - gr_nlo) / abs(dphi_gr)
        flamm_rel = abs(dphi_flamm - flamm_nlo) / abs(dphi_flamm)
        warped_rel = abs(dphi_warped - warped_lo) / abs(dphi_warped)

        max_cubic_res = max(max_cubic_res, c_res)
        if eps <= 1.0e-4:
            max_gr_asymp_rel_err = max(max_gr_asymp_rel_err, gr_rel)
            max_flamm_asymp_rel_err = max(max_flamm_asymp_rel_err, flamm_rel)
            max_warped_asymp_rel_err = max(max_warped_asymp_rel_err, warped_rel)

        deflection_rows.append({
            "eps_rs_over_b": float(eps),
            "dphi_GR_rad": float(dphi_gr),
            "dphi_Flamm_rad": float(dphi_flamm),
            "dphi_warped_kb10_rad": float(dphi_warped),
            "flamm_over_GR": float(dphi_flamm / dphi_gr),
            "warped_over_GR": float(dphi_warped / dphi_gr),
            "gr_nlo_rel_err": float(gr_rel),
            "flamm_nlo_rel_err": float(flamm_rel),
            "warped_lo_rel_err": float(warped_rel),
        })

    # Cassini tension for warped conformal gamma_PPN = -1:
    cassini_sigma_warped = abs((-1.0) - CASSINI_GAMMA_EXP) / CASSINI_GAMMA_SIGMA
    # Check weakest-field ratio Flamm / GR -> 0.500000 and Warped / GR < 1e-7 at eps=1e-5
    r0 = deflection_rows[0]
    flamm_half_ok = abs(r0["flamm_over_GR"] - 0.5) < 1.0e-4
    warped_zero_1pn_ok = r0["warped_over_GR"] < 1.0e-7

    all_fin = all_numeric_leaves_finite(deflection_rows) and is_finite_real(cassini_sigma_warped)
    passed = bool(
        all_fin
        and flat_zero_0pn_exact
        and flamm_grr_exact
        and warped_0pn_exact
        and warped_gamma_minus_one_exact
        and warped_accel_exact
        and warped_conformal_c_unity
        and aniso_gamma_condition_ok
        and aniso_lorentz_broken
        and rs2_zero_mode_exact
        and max_cubic_res < 1.0e-14
        and max_gr_asymp_rel_err < 1.0e-6
        and max_flamm_asymp_rel_err < 1.0e-6
        and max_warped_asymp_rel_err < 1.0e-3
        and flamm_half_ok
        and warped_zero_1pn_ok
        and cassini_sigma_warped > 8.0e4
    )

    return {
        "module": "P16A",
        "executed_ok": True,
        "passed": passed,
        "flat_bulk_static_dimple": {
            "exact_zero_0pn_gamma_r00": flat_zero_0pn_exact,
            "flamm_paraboloid_grr_exact": flamm_grr_exact,
            "weak_field_flamm_over_GR_eps1e5": float(r0["flamm_over_GR"]),
            "verdict": "KILLED: 0PN = 0 identically for any static W(r), and Flamm paraboloid light bending is 1/2 of Schwarzschild GR at leading O(eps) order (0.4955 at eps=0.01).",
        },
        "lorentz_invariant_warped_bulk": {
            "exact_0pn_g00_match": warped_0pn_exact,
            "exact_0pn_accel_match": warped_accel_exact,
            "exact_gamma_ppn": -1.0,
            "exact_gamma_ppn_minus_one": warped_gamma_minus_one_exact,
            "conformal_null_c_unity": warped_conformal_c_unity,
            "cassini_tension_sigma": float(cassini_sigma_warped),
            "weak_field_warped_over_GR_eps1e5_kb10": float(r0["warped_over_GR"]),
            "independent_spin2_polarizations": 0,
            "embedding_scalar_displacement_dofs": 1,
            "scope_note": "Prescribed test profile W(r) = (r_s/(2k))/r tests induced test-particle 0PN acceleration and light bending; brane source dynamics and two-mouth free fall remain unmodeled.",
            "verdict": "KILLED: prescribed 1/r dimple gives test-particle 0PN coefficient, but gamma_PPN = -1 kills O(r_s/b) 1PN light bending completely (8.7e4 sigma Cassini kill) + 0 independent Spin-2 polarizations.",
        },
        "anisotropic_warped_bulk": {
            "gamma_ppn_formula": "k_x / k_t",
            "gamma_condition_exact": aniso_gamma_condition_ok,
            "breaks_4plus1d_boost_invariance_at_gamma1": aniso_lorentz_broken,
            "independent_spin2_polarizations": 0,
            "verdict": "KILLED: forcing gamma_PPN = +1 via k_x = k_t makes coordinate light speed c(w) = exp(-2 k_t w) vary across w-slices, excluding a common boost symmetry while supplying 0 independent Spin-2 polarizations.",
        },
        "rs2_bulk_graviton_contrast": {
            "volcano_zero_mode_exact": rs2_zero_mode_exact,
            "requires_5d_bulk_spin2_metric": True,
            "effective_4d_relation": "G_4 = k * G_5",
        },
        "deflection_table": deflection_rows,
        "diagnostics": {
            "max_cubic_root_residual": float(max_cubic_res),
            "max_gr_asymp_rel_err_eps_le_1e4": float(max_gr_asymp_rel_err),
            "max_flamm_asymp_rel_err_eps_le_1e4": float(max_flamm_asymp_rel_err),
            "max_warped_asymp_rel_err_eps_le_1e4": float(max_warped_asymp_rel_err),
            "all_finite": all_fin,
        },
    }


# =============================================================================
# MODULE P16B: Mechanism 2 -- 4D Orientation Frame / Tetrad Dislocation Elasticity
# =============================================================================

def _build_16d_teleparallel_symbolic_matrix() -> Tuple[
    sp.Matrix, sp.Matrix, List[Tuple[int, int]], List[Tuple[int, int]], Tuple[sp.Symbol, ...]
]:
    """
    Construct the EXACT 16x16 momentum-space quadratic form M_TE(k; c1, c2, c3) for
      L_TE = -(c1 T_{lmn} T^{lmn} + c2 T_{lmn} T^{mln} + c3 T^m_{mn} T_r^{rn})
    in signature eta = diag(-1, 1, 1, 1), expressed in the 10+6 orthogonal basis:
      - First 10 coordinates: symmetric metric perturbation h_{mu nu} (mu <= nu)
      - Last 6 coordinates: antisymmetric frame twist omega_{mu nu} (mu < nu)
    where f_{mu nu} = (1/2) h_{mu nu} + omega_{mu nu} (f_{a mu} = eta_{ab} f^b_mu),
    and linearized torsion in Fourier space (d_mu -> i k_mu) is:
      T_{lmn} = i (k_m f_{ln} - k_n f_{lm}).
    Since real Lagrangian density in k-space takes Re(T* T) with |i|^2 = +1:
      L_TE(k) = -(c1 T_{lmn} T^{lmn} + c2 T_{lmn} T^{mln} + c3 v_n v^n)
    evaluated with real amplitude vector q in R^{16} (dropping overall factor 1/(16 pi G)).
    Note: With T_{lmn} = k_m f_{ln} - k_n f_{lm} (real Fourier amplitude after |i|^2 = +1):
    Wait -- check sign carefully!
    In position space: d_mu f(x) -> i k_mu f_k e^{ikx}. For a real mode f(x) = a cos(kx),
    (d_0 f)^2 average = (1/2) omega^2 a^2, while (d_z f)^2 average = (1/2) k_z^2 a^2.
    For eta = diag(-1,1,1,1):
      (d_m f)(d^m f) = -(d_0 f)^2 + (d_z f)^2  -->  (-omega^2 + k_z^2) * (1/2) a^2 = k_m k^m * (1/2) a^2!
    So replacing d_m -> k_m directly (with NO extra minus sign!) preserves exact Lorentzian signs:
      T_{lmn}(k) = k_m f_{ln} - k_n f_{lm}
      L_TE(k) = -(c1 T_{lmn} T^{lmn} + c2 T_{lmn} T^{mln} + c3 v_n v^n)
    Check TT mode h_{12} with k = (w, 0, 0, kz):
      T_{102} = w * h12/2, T_{120} = -w * h12/2, T_{201} = w * h12/2, T_{210} = -w * h12/2
      I1 = 4 * (-1) * (w h12 / 2)^2 + 4 * (+1) * (kz h12 / 2)^2 = (-w^2 + kz^2) h12^2
      I2 = 2 * (-1) * (-w h12 / 2)^2 + 2 * (+1) * (-kz h12 / 2)^2 = (-w^2 + kz^2) h12^2 / 2
      -(1/4 I1 + 1/2 I2) = +(1/2)(w^2 - kz^2) h12^2!
    And linearized Einstein-Hilbert in same convention (d_m -> k_m):
      L_EH = (1/4)( -k_l h_{mn} k^l h^{mn} + 2 k_m h^{mn} k_l h^l_n - 2 k_m h^{mn} k_n h + k_l h k^l h )
    Check TT mode h_{12}:
      -k_l h_{mn} k^l h^{mn} = -2 * (-w^2 + kz^2) h12^2 = +2(w^2 - kz^2) h12^2
      L_EH = (1/4) * 2 (w^2 - kz^2) h12^2 = +(1/2)(w^2 - kz^2) h12^2!
    EXACT MATCH INCLUDING OVERALL FACTOR 1/2 (in units of 1/(16 pi G))!
    """
    eta = [-1, 1, 1, 1]
    k0, k1, k2, k3 = sp.symbols("k0 k1 k2 k3", real=True)
    kvec = [k0, k1, k2, k3]
    c1, c2, c3 = sp.symbols("c1 c2 c3", real=True)

    sym_pairs = [(m, n) for m in range(4) for n in range(m, 4)]      # 10 symmetric components
    anti_pairs = [(m, n) for m in range(4) for n in range(m + 1, 4)] # 6 antisymmetric components

    h_syms = [sp.Symbol(f"h_{m}{n}", real=True) for (m, n) in sym_pairs]
    w_syms = [sp.Symbol(f"w_{m}{n}", real=True) for (m, n) in anti_pairs]
    all_vars = h_syms + w_syms

    # Build 4x4 f_{a mu} = (1/2) h_{a mu} + omega_{a mu}
    h_mat = [[sp.Integer(0) for _ in range(4)] for _ in range(4)]
    for idx, (m, n) in enumerate(sym_pairs):
        h_mat[m][n] = h_syms[idx]
        h_mat[n][m] = h_syms[idx]

    w_mat = [[sp.Integer(0) for _ in range(4)] for _ in range(4)]
    for idx, (m, n) in enumerate(anti_pairs):
        w_mat[m][n] = w_syms[idx]
        w_mat[n][m] = -w_syms[idx]

    f_mat = [[sp.Rational(1, 2) * h_mat[m][n] + w_mat[m][n] for n in range(4)] for m in range(4)]

    # Build T_{l m n} = k_m f_{l n} - k_n f_{l m}
    T = [
        [[kvec[m] * f_mat[l][n] - kvec[n] * f_mat[l][m] for n in range(4)] for m in range(4)]
        for l in range(4)
    ]

    # Build I1, I2, I3
    I1 = sp.Integer(0)
    I2 = sp.Integer(0)
    for l in range(4):
        for m in range(4):
            for n in range(4):
                metric_fac = eta[l] * eta[m] * eta[n]
                I1 += metric_fac * T[l][m][n] * T[l][m][n]
                I2 += metric_fac * T[l][m][n] * T[m][l][n]

    v_vec = [
        sum(eta[m] * T[m][m][n] for m in range(4))
        for n in range(4)
    ]
    I3 = sum(eta[n] * v_vec[n] * v_vec[n] for n in range(4))

    L_TE = -(c1 * I1 + c2 * I2 + c3 * I3)

    # Build exact linearized Einstein-Hilbert L_EH on h_mat (in units of 1/(16 pi G)):
    # L_EH = (1/4)(-k^2 h_{mn}h^{mn} + 2 (k.h)_n (k.h)^n - 2 (k.h).k * h_tr + k^2 h_tr^2)
    k_sq = sum(eta[m] * kvec[m] ** 2 for m in range(4))
    h_tr = sum(eta[m] * h_mat[m][m] for m in range(4))
    h_sq = sum(eta[m] * eta[n] * h_mat[m][n] ** 2 for m in range(4) for n in range(4))
    kh = [sum(eta[m] * kvec[m] * h_mat[m][n] for m in range(4)) for n in range(4)]
    kh_sq = sum(eta[n] * kh[n] ** 2 for n in range(4))
    kkh = sum(eta[n] * kvec[n] * kh[n] for n in range(4))
    L_EH = sp.Rational(1, 4) * (-k_sq * h_sq + 2 * kh_sq - 2 * kkh * h_tr + k_sq * h_tr ** 2)

    # Extract exact Hessian matrices H_{ij} = (1/2) d^2 L / (dq_i dq_j) so L = q^T H q
    # Computing via linear extraction of quadratic form is much faster than nested diff:
    L_TE_poly = sp.Poly(sp.expand(L_TE), *all_vars)
    L_EH_poly = sp.Poly(sp.expand(L_EH), *all_vars)

    def poly_to_sym_matrix(poly: sp.Poly, nvars: int) -> sp.Matrix:
        rows = [[sp.Integer(0) for _ in range(nvars)] for _ in range(nvars)]
        for monom, coeff in poly.terms():
            nz = [(idx, p) for idx, p in enumerate(monom) if p > 0]
            if len(nz) == 1 and nz[0][1] == 2:
                i = nz[0][0]
                rows[i][i] = coeff
            elif len(nz) == 2 and nz[0][1] == 1 and nz[1][1] == 1:
                i, j = nz[0][0], nz[1][0]
                rows[i][j] = sp.Rational(1, 2) * coeff
                rows[j][i] = sp.Rational(1, 2) * coeff
        return sp.Matrix(rows)

    M_TE = poly_to_sym_matrix(L_TE_poly, 16)
    M_EH = poly_to_sym_matrix(L_EH_poly, 16)
    return M_TE, M_EH, sym_pairs, anti_pairs, (k0, k1, k2, k3, c1, c2, c3)


def _verify_dirac_local_lorentz_spin_connection() -> Dict[str, Any]:
    """
    Explicit 4x4 Clifford-algebra symbolic test in 3+1D:
    Under an infinitesimal x-dependent local Lorentz rotation Lambda^a_b(x) = delta^a_b + theta^a_b(x),
    test whether:
      (1) Bare frame Dirac operator D_bare = i gamma^a e_a^mu d_mu transforms covariantly:
          S(x) D_bare S(x)^{-1} - D_bare' != 0 (fails by explicit derivative term -(i/4) gamma^a (d_a theta_{bc}) sigma^{bc}!)
      (2) Spin-connection covariant Dirac operator D_cov = i gamma^a e_a^mu (d_mu + (1/4) omega_mu^{bc} gamma_{[b}gamma_{c]})
          transforms with EXACT ZERO residual when omega_mu^{bc} transforms as a local SO(1,3) gauge connection!
    """
    # Standard Dirac representation for signature (-,+,+,+): {gamma^a, gamma^b} = -2 eta^{ab} I
    # Wait: let's use standard {gamma^a, gamma^b} = +2 eta^{ab} or -2 eta^{ab}; choose {gamma^a, gamma^b} = -2 eta^{ab} I
    # so (gamma^0)^2 = +I, (gamma^i)^2 = -I (exact Bjorken-Drell / Peskin-Schroeder matrices!).
    I2 = sp.eye(2)
    Z2 = sp.zeros(2)
    sx = sp.Matrix([[0, 1], [1, 0]])
    sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    sz = sp.Matrix([[1, 0], [0, -1]])

    g0 = sp.Matrix.vstack(sp.Matrix.hstack(I2, Z2), sp.Matrix.hstack(Z2, -I2))
    g1 = sp.Matrix.vstack(sp.Matrix.hstack(Z2, sx), sp.Matrix.hstack(-sx, Z2))
    g2 = sp.Matrix.vstack(sp.Matrix.hstack(Z2, sy), sp.Matrix.hstack(-sy, Z2))
    g3 = sp.Matrix.vstack(sp.Matrix.hstack(Z2, sz), sp.Matrix.hstack(-sz, Z2))
    gammas = [g0, g1, g2, g3]
    eta = [-1, 1, 1, 1]

    # Verify exact Clifford algebra {gamma^a, gamma^b} = -2 eta^{ab} I4
    I4 = sp.eye(4)
    clifford_ok = True
    for a in range(4):
        for b in range(4):
            lhs = gammas[a] * gammas[b] + gammas[b] * gammas[a]
            rhs = -2 * eta[a] * (1 if a == b else 0) * I4
            if sp.simplify(lhs - rhs) != sp.zeros(4):
                clifford_ok = False

    # Spinor generator for Lorentz transformation delta(psi) = (1/4) theta_{bc} (1/2)[gamma^b, gamma^c] psi
    # Check standard commutator [Sigma^{bc}, gamma^a] = -(eta^{ba} gamma^c - eta^{ca} gamma^b)
    # Using Sigma^{bc} = (1/4)[gamma^b, gamma^c] with {gamma^a, gamma^b} = -2 eta^{ab}:
    # Compute [Sigma^{bc}, gamma^a] explicitly to lock exact sign!
    def sigma_gen(b: int, c: int) -> sp.Matrix:
        return sp.Rational(1, 4) * (gammas[b] * gammas[c] - gammas[c] * gammas[b])

    # Test infinitesimal local Lorentz transformation parameter theta_{bc}(x) (1 boost theta_{01} + 1 rot theta_{12}):
    th01, th12 = sp.symbols("th01 th12", real=True)
    dth01_0, dth01_1, dth12_2, dth12_3 = sp.symbols("dth01_0 dth01_1 dth12_2 dth12_3", real=True)

    # Antisymmetric parameter matrix theta_{bc} (lower indices):
    th_low = [[sp.Integer(0) for _ in range(4)] for _ in range(4)]
    th_low[0][1] = th01
    th_low[1][0] = -th01
    th_low[1][2] = th12
    th_low[2][1] = -th12

    # Derivative d_mu theta_{bc} (nonzero along mu=0,1,2,3)
    dth_low = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    dth_low[0][0][1], dth_low[0][1][0] = dth01_0, -dth01_0
    dth_low[1][0][1], dth_low[1][1][0] = dth01_1, -dth01_1
    dth_low[2][1][2], dth_low[2][2][1] = dth12_2, -dth12_2
    dth_low[3][1][2], dth_low[3][2][1] = dth12_3, -dth12_3

    # Spinor generator delta_S = (1/2) theta_{bc} Sigma^{bc} (one lower + one upper pair!)
    # With {gamma^a, gamma^b} = -2 eta^{ab} I and Sigma^{bc} = (1/4)[gamma^b, gamma^c]:
    #   [Sigma^{bc}, gamma^a] = eta^{ba} gamma^c - eta^{ca} gamma^b
    #   => [delta_S, gamma^a] = (1/2) theta_{bc} (eta^{ba} gamma^c - eta^{ca} gamma^b) = sum_b (eta^{aa} theta_{ab}) gamma^b = theta^a{}_b gamma^b!
    delta_S = sp.zeros(4)
    for b in range(4):
        for c in range(4):
            delta_S += sp.Rational(1, 2) * th_low[b][c] * sigma_gen(b, c)

    lorentz_vector_cov_ok = True
    for a in range(4):
        lhs = sp.simplify(delta_S * gammas[a] - gammas[a] * delta_S)
        rhs = sum(((eta[a] * th_low[a][b]) * gammas[b] for b in range(4)), sp.zeros(4))
        if sp.simplify(lhs - rhs) != sp.zeros(4):
            lorentz_vector_cov_ok = False

    # Direct covariant transformation test around flat frame e_a^mu = delta_a^mu, Omega_mu = 0:
    # Under psi' = (1 + delta_S) psi and frame transformation gamma^a e'_a^mu = (1 + delta_S)(gamma^a e_a^mu)(1 - delta_S):
    #   D_bare' (1 + delta_S) psi - (1 + delta_S) D_bare psi = +i gamma^a (d_a delta_S) psi  (!= 0!)
    # Adding spin connection Omega_mu transforming as delta(Omega_mu) = -d_mu(delta_S):
    #   D_cov' (1 + delta_S) psi - (1 + delta_S) D_cov psi = +i gamma^a (d_a delta_S + delta_Omega_a) psi == 0!
    d_delta_S = []
    for mu in range(4):
        mat = sp.zeros(4)
        for b in range(4):
            for c in range(4):
                mat += sp.Rational(1, 2) * dth_low[mu][b][c] * sigma_gen(b, c)
        d_delta_S.append(mat)

    ob_bare = sum((sp.I * gammas[a] * d_delta_S[a] for a in range(4)), sp.zeros(4))
    bare_fails_local_lorentz = bool(sp.simplify(ob_bare) != sp.zeros(4))

    delta_Omega = [-d_delta_S[mu] for mu in range(4)]
    ob_cov = sum((sp.I * gammas[a] * (d_delta_S[a] + delta_Omega[a]) for a in range(4)), sp.zeros(4))
    cov_restores_local_lorentz = bool(sp.simplify(ob_cov) == sp.zeros(4))

    return {
        "clifford_algebra_exact": clifford_ok,
        "spinor_vector_commutator_exact": lorentz_vector_cov_ok,
        "bare_frame_dirac_breaks_local_lorentz": bare_fails_local_lorentz,
        "spin_connection_dirac_exact_local_lorentz": cov_restores_local_lorentz,
    }


def run_p16b_condensate_tetrad_dislocation() -> Dict[str, Any]:
    M_TE, M_EH, sym_pairs, anti_pairs, syms = _build_16d_teleparallel_symbolic_matrix()
    k0, k1, k2, k3, c1, c2, c3 = syms

    # 1. Exact GR-equivalent point (c1, c2, c3) = (1/4, 1/2, -1):
    gr_subs = {c1: sp.Rational(1, 4), c2: sp.Rational(1, 2), c3: sp.Integer(-1)}
    M_TE_gr = M_TE.subs(gr_subs).applyfunc(sp.expand)
    M_diff = (M_TE_gr - M_EH).applyfunc(sp.simplify)
    exact_match_eh_all_16x16 = bool(M_diff == sp.zeros(16))

    # Specifically verify all 6 antisymmetric rows/cols vanish identically at (1/4, 1/2, -1):
    M_hw_gr = M_TE_gr[:10, 10:]
    M_ww_gr = M_TE_gr[10:, 10:]
    omega_decouples_exact = bool(M_hw_gr == sp.zeros(10, 6) and M_ww_gr == sp.zeros(6, 6))

    # 2. Prove UNIQUENESS of (c1, c2, c3) = alpha * (1/4, 1/2, -1) for exact local Lorentz decoupling!
    # Solve M_TE[0:16, 10:16] == 0 at a generic numerical momentum k = (2, 3, 5, 7) (linear system in c1,c2,c3)
    k_gen = {k0: sp.Integer(2), k1: sp.Integer(3), k2: sp.Integer(5), k3: sp.Integer(7)}
    M_omega_cols = M_TE[:, 10:].subs(k_gen)
    eqs_decouple = [sp.expand(M_omega_cols[i, j]) for i in range(16) for j in range(6) if M_omega_cols[i, j] != 0]
    sol_unique = sp.solve(eqs_decouple, [c1, c2, c3], dict=True)
    # Should give single 1-parameter ray: {c1: -c3/4, c2: -c3/2} (i.e. c1:c2:c3 = 1/4 : 1/2 : -1)
    unique_ray_exact = False
    if len(sol_unique) == 1:
        s0 = sol_unique[0]
        # Substitute c3 = -1 and verify c1 = 1/4, c2 = 1/2
        c1_at_m1 = sp.simplify(s0.get(c1, c1).subs(c3, -1))
        c2_at_m1 = sp.simplify(s0.get(c2, c2).subs(c3, -1))
        unique_ray_exact = bool(c1_at_m1 == sp.Rational(1, 4) and c2_at_m1 == sp.Rational(1, 2))

    # 3. Off-shell rank & nullspace at generic k = (2, 3, 5, 7) for GR point:
    M_gr_kgen = M_TE_gr.subs(k_gen)
    rank_gr_offshell = int(M_gr_kgen.rank())
    nullity_gr_offshell = 16 - rank_gr_offshell  # must be 6 (local Lorentz) + 4 (diffeo) = 10!

    # Verify explicitly that all 4 linearized diffeo vectors delta h_{mu nu} = k_mu xi_nu + k_nu xi_mu are in nullspace!
    diffeo_null_ok = True
    k_num = [2, 3, 5, 7]
    for alpha in range(4):
        vec = [sp.Integer(0) for _ in range(16)]
        for idx, (m, n) in enumerate(sym_pairs):
            val = (k_num[m] if n == alpha else 0) + (k_num[n] if m == alpha else 0)
            vec[idx] = sp.Integer(val)
        if M_gr_kgen * sp.Matrix(vec) != sp.zeros(16, 1):
            diffeo_null_ok = False

    # 4. Pure time-derivative kinetic matrix K(c1, c2, c3) at k = (1, 0, 0, 0):
    # L_kin = dot_q^T K dot_q. Positive eigenvalues = healthy kinetic energy, negative = GHOST!
    k_time = {k0: sp.Integer(1), k1: sp.Integer(0), k2: sp.Integer(0), k3: sp.Integer(0)}
    K_sym = M_TE.subs(k_time).applyfunc(sp.simplify)

    # Check exact GR kinetic matrix eigenvalues at k = (1,0,0,0):
    # Note: In GR, h_{11}, h_{22}, h_{33}, h_{12}, h_{13}, h_{23} carry 5 positive TT/trace-free modes
    # and 1 negative conformal-factor mode (the famous GR conformal factor sign, which is non-dynamical/constrained
    # by the Hamiltonian constraint!). Wait -- let's verify BOTH:
    # (a) Exact on-shell physical propagation for k = (w, 0, 0, kz) at GR point:
    #     - TT modes h_+ = (h_11 - h_22)/2 and h_x = h_12 have EXACT dispersion + (w^2 - kz^2) > 0 (speed c, 2 healthy modes!)
    #     - All 6 w_{mu nu} modes have 0 kinetic energy (strictly decoupled!)
    # (b) Exact 6x6 antisymmetric omega-omega kinetic block K_ww(c1, c2, c3) at k = (1, 0, 0, 0):
    K_ww_sym = K_sym[10:, 10:]
    # Inspect symbolic diagonal entries for boosts w_{01},w_{02},w_{03} vs rotations w_{12},w_{13},w_{23}!
    # anti_pairs order: (0,1), (0,2), (0,3), (1,2), (1,3), (2,3)
    k_ww_is_diag = bool(K_ww_sym.is_diagonal())
    boost_kin_sym = sp.simplify(K_ww_sym[0, 0])   # w_{01} kinetic coeff
    rot_kin_sym = sp.simplify(K_ww_sym[3, 3])     # w_{12} kinetic coeff

    # Check exact eigenvalues for all 6 omega modes across test parameter sets:
    # Note also check the 2-parameter (c1, c2, c3) ghost theorem on the full 16x16 K_sym and omega-block!
    # Also check spatial propagation on a z-propagating wave k = (w, 0, 0, kz) for ALL 6 omega modes
    # (after removing non-dynamical constraints or directly on the transverse spin-1 / spin-0 twist sectors!).
    # Let's specifically check the decoupled transverse spin-1 pair (w_{01}, w_{13}) vs pure-rotation w_{12}!
    # Wait: for wave along z (k = (w,0,0,kz)), by SO(2) symmetry around z:
    #   - Helicity +-2 sector: {h_+, h_x} (2 modes, purely in h)
    #   - Helicity 0 antisymmetric parity-odd (axial rotation around z): {w_{12}} (1 pure mode, COMPLETELY decoupled from h!)
    #   - Helicity +-1 sector: {h_{01}, h_{13}, w_{01}, w_{13}} (and identical x<->y copy {h_{02}, h_{23}, w_{02}, w_{23}})!
    # OH!! Checking the exact SO(2)-decoupled helicity sectors at k = (w, 0, 0, kz) is SO CLEAN AND RIGOROUS!!
    # Let's compute exact dispersions and kinetic signs in EVERY helicity sector (j_z = +-2, j_z = 0_odd, j_z = +-1)!
    w_freq, kz_sym = sp.symbols("w_freq kz", real=True)
    M_z = M_TE.subs({k0: w_freq, k1: sp.Integer(0), k2: sp.Integer(0), k3: kz_sym}).applyfunc(sp.expand)

    # Indices in sym_pairs / anti_pairs:
    idx_h = {pair: i for i, pair in enumerate(sym_pairs)}
    idx_w = {pair: 10 + i for i, pair in enumerate(anti_pairs)}

    # (i) Helicity +-2 mode h_{12} (purely decoupled from all other 15 variables!):
    row_h12 = M_z[idx_h[(1, 2)], :]
    h12_decoupled = all(row_h12[j] == 0 for j in range(16) if j != idx_h[(1, 2)])
    L_h12_sym = sp.factor(M_z[idx_h[(1, 2)], idx_h[(1, 2)]])
    # Check at GR (1/4, 1/2, -1): L_h12 = (1/2)*(w_freq^2 - kz^2)!
    gr_h12_exact = bool(sp.simplify(L_h12_sym.subs(gr_subs) - sp.Rational(1, 2) * (w_freq**2 - kz_sym**2)) == 0)

    # Also check h_+ = (h_11 - h_22)/2 gives exact same (1/2)*(w^2 - kz^2) at GR:
    v_plus = sp.zeros(16, 1)
    v_plus[idx_h[(1, 1)]] = sp.Integer(1)
    v_plus[idx_h[(2, 2)]] = sp.Integer(-1)
    # Note: for h_11 = +h_+, h_22 = -h_+, kinetic energy of h_+ matches h_12 up to norm factor 2:
    # (h_11^2 + h_22^2) = 2 h_+^2 = 2 h_12^2 (since h_{12} appears twice as (1,2) and (2,1)).
    L_hplus_gr = sp.simplify((v_plus.T * M_z.subs(gr_subs) * v_plus)[0, 0])
    gr_hplus_exact = bool(sp.simplify(L_hplus_gr - sp.Rational(1, 2) * (w_freq**2 - kz_sym**2)) == 0)

    # (ii) Helicity 0 parity-odd pure axial rotation mode w_{12} (COMPLETELY decoupled from all other 15 vars!):
    row_w12 = M_z[idx_w[(1, 2)], :]
    w12_decoupled = all(row_w12[j] == 0 for j in range(16) if j != idx_w[(1, 2)])
    L_w12_sym = sp.factor(M_z[idx_w[(1, 2)], idx_w[(1, 2)]])
    # Let's check: L_w12 = 2*(2*c1 - c2)*(w_freq^2 - kz^2)  [or exact coeff from SymPy!]
    w12_kin_coeff_sym = sp.simplify(sp.expand(L_w12_sym).coeff(w_freq, 2))
    w12_grad_coeff_sym = sp.simplify(sp.expand(L_w12_sym).coeff(kz_sym, 2))
    w12_speed_sq_unity = bool(sp.simplify(w12_kin_coeff_sym + w12_grad_coeff_sym) == 0)

    # (iii) Helicity +-1 sector {h_{01}, h_{13}, w_{01}, w_{13}} (exact 4x4 decoupled block!):
    vec_idx = [idx_h[(0, 1)], idx_h[(1, 3)], idx_w[(0, 1)], idx_w[(1, 3)]]
    vec_decoupled = all(
        M_z[i, j] == 0 for i in vec_idx for j in range(16) if j not in vec_idx
    )
    M_vec4 = M_z.extract(vec_idx, vec_idx)
    # Kinetic matrix (w_freq^2 coeff) of this 4x4 vector block:
    K_vec4 = M_vec4.applyfunc(lambda expr: sp.simplify(sp.expand(expr).coeff(w_freq, 2)))

    # At GR point, K_vec4 should have ONLY 1 nonzero entry? Wait: check rank of M_vec4 at GR!
    # At GR, w_{01} and w_{13} decouple (rows/cols 2,3 = 0), and on {h_{01}, h_{13}} the 2x2 block is
    #   (1/2) * [[kz^2, w*kz], [w*kz, w^2]]? Wait -- rank 1 (non-dynamical constraint, ZERO propagating vector modes!!).
    # Let's verify exact rank of M_vec4 at GR for generic (w_freq=2, kz=3)!
    M_vec4_gr_rank = int(M_vec4.subs(gr_subs).subs({w_freq: 2, kz_sym: 3}).rank())
    # Determinant of the 2x2 h-subblock at GR must be 0 identically for all (w_freq, kz):
    M_vec2_gr = M_vec4[:2, :2].subs(gr_subs)
    gr_vec_no_prop_modes = bool(sp.simplify(M_vec2_gr.det()) == 0 and M_vec4_gr_rank == 1)

    # (iv) Exact static scalar decoupling & PPN gamma(c3) along c1=1/4, c2=1/2:
    # At w=0, kz=1, {h00, h11, h22} decouples identically from all other 13 components!
    st_idx = [idx_h[(0, 0)], idx_h[(1, 1)], idx_h[(2, 2)]]
    M_stat_c3 = M_z.subs({w_freq: sp.Integer(0), kz_sym: sp.Integer(1), c1: sp.Rational(1, 4), c2: sp.Rational(1, 2)})
    static_scalar_decoupled = all(
        M_stat_c3[i, j] == 0 for i in st_idx for j in range(16) if j not in st_idx
    )
    M_st3 = M_stat_c3.extract(st_idx, st_idx)
    sol_st3 = M_st3.LUsolve(sp.Matrix([1, 0, 0]))
    gamma_ppn_c3_sym = sp.simplify(sol_st3[1] / sol_st3[0])
    gamma_ppn_c3_exact = bool(sp.simplify(gamma_ppn_c3_sym - c3 / (2 * c3 + 1)) == 0)
    gamma_ppn_c3_at_gr = float(gamma_ppn_c3_sym.subs(c3, -1))
    gamma_ppn_c3_m098 = float(gamma_ppn_c3_sym.subs(c3, sp.Rational(-49, 50)))
    gamma_ppn_c3_m102 = float(gamma_ppn_c3_sym.subs(c3, sp.Rational(-51, 50)))
    cassini_sigma_m098 = abs(gamma_ppn_c3_m098 - CASSINI_GAMMA_EXP) / CASSINI_GAMMA_SIGMA
    cassini_sigma_m102 = abs(gamma_ppn_c3_m102 - CASSINI_GAMMA_EXP) / CASSINI_GAMMA_SIGMA

    # (v) EXACT CONSTRAINT-ELIMINATED REDUCED QUADRATIC ACTIONS (physical propagating modes,
    #     NOT unconstrained fixed-metric slices!):
    #   (a) General (c1, c2, c3) scalar reduction (A = 2 c1 + c2, A + c3 != 0):
    #       Gauge-fix f_{a3} = 0 (h33 = 0, w03 = -h03/2) and isotropic transverse trace h11 = h22 = 2 t,
    #       then solve the non-dynamical scalar constraints dL/dh00 = 0, dL/dh03 = 0 across general (c1,c2,c3).
    #       Result: L_scalar_red(c1,c2,c3) = 2 * A * ((A + 3 c3) / (A + c3)) * (w^2 - kz^2) * t^2!
    #         - GR (0.25, 0.50, -1.00):    A + c3 = 0 -> scalar decouples (None)
    #         - naive (0.50, 0, 0):        coeff = +2 (healthy scalar, but physical vector ghost -1)
    #         - c1 = 0.26 (0.26,0.5,-1):   coeff = -5049/25 = -201.96 (PHYSICAL SCALAR GHOST + vector ghost!)
    #         - c2 = 0.52 (0.25,0.52,-1):  coeff = -5049/25 = -201.96 (PHYSICAL SCALAR GHOST + vector + axial ghosts!)
    #         - c3 = -0.98 (0.25,0.5,-0.98): coeff = -194 < 0  --> PHYSICAL LUMINAL SCALAR GHOST + 905 sigma Cassini fail
    #         - c3 = -1.02 (0.25,0.5,-1.02): coeff = +206 > 0  --> HEALTHY LUMINAL SCALAR AT QUADRATIC ORDER,
    #           ruled out instead by Cassini gamma = 51/52 at 837 sigma!
    h00_s, h03_s, t_s = sp.symbols("h00_s h03_s t_s", real=True)
    q_sc = sp.zeros(16, 1)
    q_sc[idx_h[(0, 0)]] = h00_s
    q_sc[idx_h[(1, 1)]] = 2 * t_s
    q_sc[idx_h[(2, 2)]] = 2 * t_s
    q_sc[idx_h[(0, 3)]] = h03_s
    q_sc[idx_w[(0, 3)]] = -h03_s / 2
    L_sc_gen = sp.expand((q_sc.T * M_z * q_sc)[0, 0])
    sol_sc_constr = sp.solve([sp.diff(L_sc_gen, h00_s), sp.diff(L_sc_gen, h03_s)], [h00_s, h03_s])
    L_sc_red = sp.factor(sp.simplify(L_sc_gen.subs(sol_sc_constr)))
    A_sym = 2 * c1 + c2
    scalar_coeff_sym = 2 * A_sym * ((A_sym + 3 * c3) / (A_sym + c3))
    expected_L_sc_red = scalar_coeff_sym * (w_freq**2 - kz_sym**2) * (t_s ** 2)
    scalar_red_formula_exact = bool(sp.simplify(L_sc_red - expected_L_sc_red) == 0)
    scalar_red_coeff_m098 = float(scalar_coeff_sym.subs({c1: sp.Rational(1, 4), c2: sp.Rational(1, 2), c3: sp.Rational(-49, 50)}))
    scalar_red_coeff_m102 = float(scalar_coeff_sym.subs({c1: sp.Rational(1, 4), c2: sp.Rational(1, 2), c3: sp.Rational(-51, 50)}))

    #   (b) Helicity-1 vector reduction (gauge-fixing f_{13} = 0 => w13 = -h13/2, leaving [f01, f10, f31]):
    #       Verify f10 has ZERO w_freq^2 term identically across all (c1, c2, c3), eliminate non-dynamical f10
    #       via dL_vec/df10 = 0, and inspect the exact 2x2 reduced operator H2_red(w, kz) on (f01, f31):
    #         - Along (1/4, 1/2, c3): L_vec_red = -(1 + c3)*(w*f01 - kz*f31)^2 (pure constraint, det=0, 0 vectors!)
    #         - Naive (0.5, 0, 0), c1=0.26, c2=0.52: det(H2_red) != 0 with NEGATIVE reduced kinetic eigenvalue!
    f01_s, f10_s, f31_s = sp.symbols("f01_s f10_s f31_s", real=True)
    q_vec = sp.zeros(16, 1)
    q_vec[idx_h[(0, 1)]] = f01_s + f10_s
    q_vec[idx_w[(0, 1)]] = (f01_s - f10_s) / 2
    q_vec[idx_h[(1, 3)]] = f31_s
    q_vec[idx_w[(1, 3)]] = -f31_s / 2
    L_vec_full = sp.expand((q_vec.T * M_z * q_vec)[0, 0])
    f10_is_nondynamical = bool(sp.simplify(sp.expand(sp.diff(L_vec_full, f10_s, 2)).coeff(w_freq, 2)) == 0)
    sol_f10 = sp.solve(sp.diff(L_vec_full, f10_s), f10_s)[0]
    L_vec_red_sym = sp.simplify(L_vec_full.subs(f10_s, sol_f10))
    L_vec_red_c3_line = sp.factor(L_vec_red_sym.subs({c1: sp.Rational(1, 4), c2: sp.Rational(1, 2)}))
    vec_red_c3_pure_constraint = bool(
        sp.simplify(L_vec_red_c3_line + (1 + c3) * (w_freq * f01_s - kz_sym * f31_s) ** 2) == 0
    )

    # (vi) Evaluate exact constraint-eliminated spectra & Cassini status across all 6 models!
    test_models = [
        ("GR_teleparallel_unique", 0.25, 0.50, -1.00, "GHOST_FREE_AND_CASSINI_PASS"),
        ("naive_pure_Tsq_elastic", 0.50, 0.00, 0.00, "PHYSICAL_VECTOR_GHOST"),
        ("detuned_1pct_torsion_c1", 0.26, 0.50, -1.00, "PHYSICAL_VECTOR_AND_SCALAR_GHOSTS"),
        ("detuned_1pct_torsion_c2", 0.25, 0.52, -1.00, "PHYSICAL_VECTOR_AXIAL_AND_SCALAR_GHOSTS"),
        ("detuned_pos2pct_trace_c3", 0.25, 0.50, -0.98, "PHYSICAL_SCALAR_GHOST_AND_CASSINI_FAIL"),
        ("detuned_neg2pct_trace_c3", 0.25, 0.50, -1.02, "HEALTHY_QUADRATIC_SCALAR_BUT_CASSINI_FAIL"),
    ]
    model_rows: List[Dict[str, Any]] = []
    for label, v1, v2, v3, expected_class in test_models:
        subs_num = {c1: sp.Rational(str(v1)), c2: sp.Rational(str(v2)), c3: sp.Rational(str(v3))}
        tt_kin = float(sp.expand(L_h12_sym.subs(subs_num)).coeff(w_freq, 2))
        w12_kin = float(w12_kin_coeff_sym.subs(subs_num))
        K_v4_np = np.array(K_vec4.subs(subs_num).tolist(), dtype=float)
        K_ww_np = np.array(K_ww_sym.subs(subs_num).tolist(), dtype=float)
        v4_eigs = sorted([float(x) for x in np.linalg.eigvalsh(K_v4_np)])
        ww_eigs = sorted([float(x) for x in np.linalg.eigvalsh(K_ww_np)])
        M_v4_rank = int(M_vec4.subs(subs_num).subs({w_freq: 2, kz_sym: 3}).rank())

        # Reduced 2x2 vector operator after eliminating non-dynamical f10:
        Lr_num = sp.expand(L_vec_red_sym.subs(subs_num))
        H2_red = sp.Matrix([[sp.simplify(sp.diff(Lr_num, u1, u2) / 2) for u2 in (f01_s, f31_s)] for u1 in (f01_s, f31_s)])
        K2_red_np = np.array(H2_red.applyfunc(lambda e: sp.expand(e).coeff(w_freq, 2)).tolist(), dtype=float)
        k2_red_eigs = sorted([float(x) for x in np.linalg.eigvalsh(K2_red_np)])
        h2_red_det_at_2_3 = float(H2_red.det().subs({w_freq: 2, kz_sym: 3}))
        has_prop_vec_ghost = bool(abs(h2_red_det_at_2_3) > 1.0e-12 and any(ev < -1.0e-12 for ev in k2_red_eigs))
        has_prop_axial_ghost = bool(w12_kin < -1.0e-12)

        # Reduced luminal scalar coefficient from general formula 2*A*(A + 3*c3)/(A + c3) whenever A + c3 != 0:
        a_plus_c3_exact = sp.simplify((A_sym + c3).subs(subs_num))
        if a_plus_c3_exact != 0:
            sc_coeff: Any = float(scalar_coeff_sym.subs(subs_num))
            has_prop_scalar_ghost = bool(sc_coeff < -1.0e-12)
        else:
            sc_coeff = None
            has_prop_scalar_ghost = False

        has_physical_quadratic_ghost = bool(
            (tt_kin <= 0.0) or has_prop_vec_ghost or has_prop_axial_ghost or has_prop_scalar_ghost
        )

        model_rows.append({
            "label": label,
            "c1": float(v1),
            "c2": float(v2),
            "c3": float(v3),
            "tt_spin2_kin_coeff": float(tt_kin),
            "w12_axial_kin_coeff": float(w12_kin),
            "K_ww_eigs_unconstrained": ww_eigs,
            "K_vec4_eigs_unconstrained": v4_eigs,
            "M_vec4_offshell_rank": int(M_v4_rank),
            "K2_vec_reduced_eigs": k2_red_eigs,
            "H2_vec_reduced_det_w2_p3": float(h2_red_det_at_2_3),
            "scalar_reduced_kin_coeff": sc_coeff,
            "has_prop_vector_ghost": has_prop_vec_ghost,
            "has_prop_axial_ghost": has_prop_axial_ghost,
            "has_prop_scalar_ghost": has_prop_scalar_ghost,
            "has_physical_quadratic_ghost": has_physical_quadratic_ghost,
            "physical_classification": expected_class,
        })

    # Verify exact physical classification across all 6 rows:
    # - GR (row 0): 0 physical ghosts, rank 1 vector block, tt = 0.5
    # - naive, c1=0.26, c2=0.52, c3=-0.98 (rows 1..4): genuine physical quadratic ghost!
    # - c3=-1.02 (row 5): NO quadratic ghost (healthy luminal scalar +206), ruled out by Cassini (837 sigma)!
    gr_row = model_rows[0]
    ghost_rows = model_rows[1:5]
    healthy_scalar_row = model_rows[5]
    gr_ghost_free_ok = (
        abs(gr_row["tt_spin2_kin_coeff"] - 0.5) < 1.0e-14
        and abs(gr_row["w12_axial_kin_coeff"]) < 1.0e-14
        and max(abs(x) for x in gr_row["K_ww_eigs_unconstrained"]) < 1.0e-14
        and min(gr_row["K_vec4_eigs_unconstrained"]) >= -1.0e-14
        and max(abs(x) for x in gr_row["K2_vec_reduced_eigs"]) < 1.0e-14
        and abs(gr_row["H2_vec_reduced_det_w2_p3"]) < 1.0e-14
        and gr_row["M_vec4_offshell_rank"] == 1
        and (gr_row["has_physical_quadratic_ghost"] is False)
    )
    four_detuned_have_physical_ghost = all(r["has_physical_quadratic_ghost"] is True for r in ghost_rows)
    c3_m102_healthy_scalar_cassini_fail = bool(
        healthy_scalar_row["has_physical_quadratic_ghost"] is False
        and healthy_scalar_row["scalar_reduced_kin_coeff"] is not None
        and abs(float(healthy_scalar_row["scalar_reduced_kin_coeff"]) - 206.0) < 1.0e-12
        and cassini_sigma_m102 > 800.0
    )

    # Also prove symbolically the general omega-block kinetic sign theorem:
    sol_kin_zero = sp.solve(
        [boost_kin_sym, rot_kin_sym, sp.expand(L_h12_sym).coeff(w_freq, 2) - sp.Rational(1, 2)],
        [c1, c2, c3],
        dict=True,
    )
    kin_zero_gives_unique_gr = bool(
        len(sol_kin_zero) == 1
        and sol_kin_zero[0][c1] == sp.Rational(1, 4)
        and sol_kin_zero[0][c2] == sp.Rational(1, 2)
        and sol_kin_zero[0][c3] == sp.Integer(-1)
    )

    # 5. Dirac spin-connection local Lorentz covariance check (with honest scope note!):
    dirac_cov = _verify_dirac_local_lorentz_spin_connection()
    dirac_cov["scope_note"] = (
        "Proves local SO(1,3) covariance of the minimal Dirac operator requires a transforming spin connection "
        "delta(Omega_mu) = -d_mu(delta_S). An independent transforming spin connection makes all three covariantly "
        "formed torsion invariants separately local-Lorentz invariant, so covariance alone does not fix (1/4,1/2,-1). "
        "Minimal Levi-Civita Dirac coupling fixes the induced 1-loop Ricci contribution R(e) = -T_TEGR + total div, "
        "but does not forbid adding an independent bare covariant torsion-squared term unless bare torsion terms "
        "vanish or pure Weitzenbock (Omega=0) local-Lorentz invariance is imposed."
    )

    all_fin = (
        all_numeric_leaves_finite(model_rows)
        and all(is_finite_real(v) for v in (
            gamma_ppn_c3_at_gr, gamma_ppn_c3_m098, gamma_ppn_c3_m102,
            cassini_sigma_m098, cassini_sigma_m102,
            scalar_red_coeff_m098, scalar_red_coeff_m102,
        ))
    )
    passed = bool(
        all_fin
        and exact_match_eh_all_16x16
        and omega_decouples_exact
        and unique_ray_exact
        and rank_gr_offshell == 6
        and nullity_gr_offshell == 10
        and diffeo_null_ok
        and h12_decoupled
        and gr_h12_exact
        and gr_hplus_exact
        and w12_decoupled
        and w12_speed_sq_unity
        and vec_decoupled
        and gr_vec_no_prop_modes
        and static_scalar_decoupled
        and gamma_ppn_c3_exact
        and abs(gamma_ppn_c3_at_gr - 1.0) < 1.0e-14
        and cassini_sigma_m098 > 800.0
        and cassini_sigma_m102 > 800.0
        and scalar_red_formula_exact
        and abs(scalar_red_coeff_m098 + 194.0) < 1.0e-12
        and abs(scalar_red_coeff_m102 - 206.0) < 1.0e-12
        and f10_is_nondynamical
        and vec_red_c3_pure_constraint
        and k_ww_is_diag
        and kin_zero_gives_unique_gr
        and gr_ghost_free_ok
        and four_detuned_have_physical_ghost
        and c3_m102_healthy_scalar_cassini_fail
        and dirac_cov["clifford_algebra_exact"]
        and dirac_cov["spinor_vector_commutator_exact"]
        and dirac_cov["bare_frame_dirac_breaks_local_lorentz"]
        and dirac_cov["spin_connection_dirac_exact_local_lorentz"]
    )

    return {
        "module": "P16B",
        "executed_ok": True,
        "passed": passed,
        "unique_teleparallel_gr_point": {
            "c1_c2_c3_unique_ratio": [0.25, 0.50, -1.00],
            "exact_16x16_match_linearized_EH": exact_match_eh_all_16x16,
            "all_6_antisym_twists_decouple_exact": omega_decouples_exact,
            "unique_local_lorentz_ray_proved": unique_ray_exact,
            "offshell_rank": int(rank_gr_offshell),
            "offshell_nullity": int(nullity_gr_offshell),
            "diffeo_4_null_vectors_verified": diffeo_null_ok,
            "helicity2_h12_decoupled_and_speed_c": bool(h12_decoupled and gr_h12_exact),
            "helicity2_hplus_speed_c": gr_hplus_exact,
            "w12_axial_block_decoupled": w12_decoupled,
            "vec4_helicity1_block_decoupled": vec_decoupled,
            "helicity1_vector_sector_zero_prop_modes": gr_vec_no_prop_modes,
        },
        "static_ppn_c3_detuning": {
            "static_scalar_block_decoupled": static_scalar_decoupled,
            "gamma_ppn_formula": "c3 / (2*c3 + 1)",
            "gamma_ppn_formula_exact": gamma_ppn_c3_exact,
            "gamma_ppn_at_gr_c3_m1": float(gamma_ppn_c3_at_gr),
            "gamma_ppn_at_c3_m098": float(gamma_ppn_c3_m098),
            "gamma_ppn_at_c3_m102": float(gamma_ppn_c3_m102),
            "cassini_sigma_at_c3_m098": float(cassini_sigma_m098),
            "cassini_sigma_at_c3_m102": float(cassini_sigma_m102),
        },
        "reduced_constraint_spectrum": {
            "K_ww_exact_diagonal": k_ww_is_diag,
            "boost_w0i_kin_formula": str(boost_kin_sym),
            "rotation_wij_kin_formula": str(rot_kin_sym),
            "w12_axial_speed_sq_unity": w12_speed_sq_unity,
            "zero_omega_kin_plus_TT_norm_forces_unique_GR": kin_zero_gives_unique_gr,
            "f10_shift_nondynamical_exact": f10_is_nondynamical,
            "c3_line_reduced_vector_pure_constraint": vec_red_c3_pure_constraint,
            "general_reduced_scalar_formula": "2 * A * ((A + 3*c3) / (A + c3)) * (w^2 - kz^2) * t^2  [A = 2*c1 + c2]",
            "general_reduced_scalar_formula_exact": scalar_red_formula_exact,
            "scalar_reduced_coeff_at_c3_m098": float(scalar_red_coeff_m098),
            "scalar_reduced_coeff_at_c3_m102": float(scalar_red_coeff_m102),
            "gr_point_ghost_free": gr_ghost_free_ok,
            "four_detuned_models_have_physical_ghost": four_detuned_have_physical_ghost,
            "c3_m102_healthy_quadratic_scalar_fails_cassini": c3_m102_healthy_scalar_cassini_fail,
            "model_scan": model_rows,
        },
        "dirac_local_lorentz_covariance": dirac_cov,
        "diagnostics": {
            "all_finite": all_fin,
        },
    }


# =============================================================================
# MODULE P16C: Sakharov G_ind Standard-Model Species Balance & UV Scale Audit
# =============================================================================

def run_p16c_sakharov_sm_species_and_hierarchy() -> Dict[str, Any]:
    """
    Exact S^4 heat-kernel induced Einstein-Hilbert coefficient (common proper-time cutoff Lambda_UV,
    zero bare EH term, matching Probe 14 P14D exact coefficients):
      1 / (16 pi G_ind) = C_EH * Lambda_UV^2
    where in units of 1 / (192 pi^2):
      w_scalar(xi) = 1 - 6*xi   (per real Spin-0 scalar; +1 for minimal xi=0, 0 for conformal xi=1/6)
      w_weyl       = +1         (per 2-component Weyl Spin-1/2 fermion; Dirac = 2 Weyl = +2)
      w_gauge      = -4         (per massless 2-polarization Spin-1 gauge boson; NEGATIVE!)

    Independent exact symbolic verification of the S^4 heat-kernel a1/R coefficients from
    Seeley-DeWitt formulas (standard Vassilevich 2003 / Christensen-Duff 1979 / Probe 14 P14D):
      - Real scalar (-nabla^2 + xi R): Tr(a_1)/R = (1/6 - xi), boson sign (+1/2) -> (1/6 - xi)/(32 pi^2) = (1 - 6 xi)/(192 pi^2)
      - 4-comp Dirac (-nabla^2 + R/4): Tr(a_1)/R = 4*(1/6 - 1/4) = -1/3, fermion sign (-1/2) -> (+1/3)/(32 pi^2) = +2/(192 pi^2)
      - Massless Spin-1 (transverse 1-form minus ghost): Tr(a_1)/R = -2/3, boson sign (+1/2) -> (-2/3)/(32 pi^2) = -4/(192 pi^2)
    Note: Exact 1-loop Euclidean effective action coefficient of +sqrt(g) R is:
      c_EH = (sign_stat / (32 pi^2)) * (Tr(a_1)/R) * Lambda_UV^2
    where sign_stat = +1 for bosons (contributing +1/(32 pi^2) Tr(a_1) to L_eff = -Gamma_E)
    and sign_stat = -1 for fermions (contributing -1/(32 pi^2) Tr(a_1) to L_eff).
    Check against P14D verified numbers:
      - Scalar (xi=0): (+1)/(32 pi^2) * (1/6) = +1/(192 pi^2) [EXACT MATCH P14D]
      - Dirac (4-comp): (-1)/(32 pi^2) * (-1/3) = +1/(96 pi^2) = +2/(192 pi^2) [EXACT MATCH P14D]
      - Gauge (2-pol): (+1)/(32 pi^2) * (-2/3) = -1/(48 pi^2) = -4/(192 pi^2) [EXACT MATCH P14D]
    """
    # Exact symbolic derivation of single-species weights in units of 1/(192 pi^2):
    xi = sp.Symbol("xi", real=True)
    c_scalar = sp.simplify((sp.Integer(1) / (32 * sp.pi**2)) * (sp.Rational(1, 6) - xi))
    c_dirac = sp.simplify((sp.Integer(-1) / (32 * sp.pi**2)) * (4 * (sp.Rational(1, 6) - sp.Rational(1, 4))))
    c_weyl = sp.simplify(c_dirac / 2)
    # Spin-1 transverse gauge field on S^4: vector (-nabla^2 + Ric) has c0=4, Tr(a1)/R = 4*(1/6) - 1 = -1/3;
    # subtract 2 Faddeev-Popov real scalar ghosts (c0=2, Tr(a1)/R = 2*(1/6) = +1/3):
    # net c0 = 4 - 2 = 2, net Tr(a1)/R = -1/3 - 1/3 = -2/3!
    tr_a1_vec_minus_ghosts = (4 * sp.Rational(1, 6) - 1) - 2 * sp.Rational(1, 6)
    c_gauge = sp.simplify((sp.Integer(1) / (32 * sp.pi**2)) * tr_a1_vec_minus_ghosts)

    unit = sp.Integer(1) / (192 * sp.pi**2)
    w_scalar_min = int(sp.simplify(c_scalar.subs(xi, 0) / unit))
    w_scalar_conf = int(sp.simplify(c_scalar.subs(xi, sp.Rational(1, 6)) / unit))
    w_weyl = int(sp.simplify(c_weyl / unit))
    w_gauge = int(sp.simplify(c_gauge / unit))
    weights_exact = bool(
        w_scalar_min == 1
        and w_scalar_conf == 0
        and w_weyl == 1
        and w_gauge == -4
        and sp.simplify(tr_a1_vec_minus_ghosts + sp.Rational(2, 3)) == 0
    )

    # Match 1/(16 pi G_N) = M_Pl^2 / (16 pi) = (W_net / (192 pi^2)) * Lambda_UV^2
    # => Lambda_UV / M_Pl = sqrt(12 pi / W_net) for W_net > 0!
    # Check QED (1 gauge + 3 Dirac = 6 Weyl): W_net = -4 + 6 = +2 -> sqrt(12 pi / 2) = sqrt(6 pi) = 4.3416075!
    scenarios = [
        # (label, n_gauge, n_weyl, n_real_higgs, xi_val)
        ("QED_3lep", 1, 6, 0, 0.0),
        ("SM_1gen_no_nuR_minH", 12, 15, 4, 0.0),
        ("SM_2gen_no_nuR_minH", 12, 30, 4, 0.0),
        ("SM_2gen_with_nuR_minH", 12, 32, 4, 0.0),
        ("SM_3gen_no_nuR_minH", 12, 45, 4, 0.0),
        ("SM_3gen_with_3nuR_minH", 12, 48, 4, 0.0),
        ("SM_3gen_no_nuR_confH", 12, 45, 4, 1.0 / 6.0),
        ("SM_3gen_with_3nuR_confH", 12, 48, 4, 1.0 / 6.0),
        ("SM_4gen_with_4nuR_minH", 12, 64, 4, 0.0),
    ]

    table_rows: List[Dict[str, Any]] = []
    by_label: Dict[str, Dict[str, Any]] = {}
    for label, ng, nw, nh, xival in scenarios:
        # Exact rational W_net using integer/6 arithmetic
        higgs_contrib = float(nh) * (1.0 - 6.0 * xival)
        w_net = float(w_gauge * ng + w_weyl * nw) + higgs_contrib
        # Snap exact integer/zero within 1e-12
        if abs(w_net - round(w_net)) < 1.0e-12:
            w_net = float(round(w_net))
        c_eh_val = w_net / (192.0 * math.pi ** 2)
        # Always-finite inverse stiffness ratio G_N / G_ind(10 TeV) = W * (Lambda_10TeV / M_Pl)^2 / (12 pi):
        gn_over_gind_10tev = (w_net / (12.0 * math.pi)) * ((LAMBDA_10TEV_GEV / M_PL_GEV) ** 2)
        if w_net > 0.0:
            sign_str = "POSITIVE_ATTRACTIVE"
            lam_over_mpl: Any = float(math.sqrt(12.0 * math.pi / w_net))
            lam_gev: Any = float(lam_over_mpl * M_PL_GEV)
            g_ind_at_10tev_over_gn: Any = float((12.0 * math.pi / w_net) * ((M_PL_GEV / LAMBDA_10TEV_GEV) ** 2))
        elif w_net < 0.0:
            sign_str = "NEGATIVE_REPULSIVE_WRONG_SIGN"
            lam_over_mpl = None
            lam_gev = None
            # Signed induced coupling ratio at Lambda = 10 TeV (negative = repulsive wrong-sign gravity):
            g_ind_at_10tev_over_gn = float((12.0 * math.pi / w_net) * ((M_PL_GEV / LAMBDA_10TEV_GEV) ** 2))
        else:
            sign_str = "EXACT_ZERO_CANCELLATION"
            lam_over_mpl = None
            lam_gev = None
            # At W = 0, 1/G_ind = 0 identically so G_ind / G_N is undefined (None, NOT 0.0):
            g_ind_at_10tev_over_gn = None

        row = {
            "label": label,
            "n_gauge": int(ng),
            "n_weyl": int(nw),
            "n_real_higgs": int(nh),
            "xi_higgs": float(xival),
            "W_net_units_1_over_192pi2": float(w_net),
            "C_EH": float(c_eh_val),
            "gravity_sign": sign_str,
            "Lambda_UV_over_M_Pl": lam_over_mpl,
            "Lambda_UV_GeV": lam_gev,
            "G_ind_at_10TeV_over_G_N": g_ind_at_10tev_over_gn,
            "G_N_over_G_ind_at_10TeV": float(gn_over_gind_10tev),
        }
        table_rows.append(row)
        by_label[label] = row

    # Verify the remarkable 3-generation sign-flip theorem:
    gen1_neg = by_label["SM_1gen_no_nuR_minH"]["W_net_units_1_over_192pi2"] == -29.0
    gen2_neg = (
        by_label["SM_2gen_no_nuR_minH"]["W_net_units_1_over_192pi2"] == -14.0
        and by_label["SM_2gen_with_nuR_minH"]["W_net_units_1_over_192pi2"] == -12.0
    )
    gen3_pos_minH = (
        by_label["SM_3gen_no_nuR_minH"]["W_net_units_1_over_192pi2"] == 1.0
        and by_label["SM_3gen_with_3nuR_minH"]["W_net_units_1_over_192pi2"] == 4.0
    )
    gen3_conf_check = (
        by_label["SM_3gen_no_nuR_confH"]["W_net_units_1_over_192pi2"] == -3.0
        and by_label["SM_3gen_with_3nuR_confH"]["W_net_units_1_over_192pi2"] == 0.0
    )
    qed_match_p14d = abs(by_label["QED_3lep"]["Lambda_UV_over_M_Pl"] - math.sqrt(6.0 * math.pi)) < 1.0e-12

    # Compute Dvali hidden Weyl species count needed to make Lambda_UV = 10 TeV match G_N:
    # W_req = 12 pi * (M_Pl / Lambda_10TeV)^2
    w_req_10tev = 12.0 * math.pi * ((M_PL_GEV / LAMBDA_10TEV_GEV) ** 2)
    # Subtract SM+3nuR (+4) to get extra Weyl modes needed:
    n_dvali_weyl_10tev = w_req_10tev - 4.0

    # Geometry-3 warped separation k*L = ln(M_Pl / v_EW) and Planck-to-electron topological overlap M_0 L:
    kl_ew_to_mpl = math.log(M_PL_GEV / V_EW_GEV)
    kl_10tev_to_mpl = math.log(M_PL_GEV / LAMBDA_10TEV_GEV)

    all_fin = (
        all_numeric_leaves_finite(table_rows)
        and is_finite_real(n_dvali_weyl_10tev)
        and is_finite_real(kl_ew_to_mpl)
        and is_finite_real(kl_10tev_to_mpl)
    )

    passed = bool(
        all_fin
        and weights_exact
        and gen1_neg
        and gen2_neg
        and gen3_pos_minH
        and gen3_conf_check
        and qed_match_p14d
        and by_label["SM_3gen_with_3nuR_minH"]["G_ind_at_10TeV_over_G_N"] > 1.0e31
        and abs(kl_ew_to_mpl - 38.444) < 0.01
    )

    return {
        "module": "P16C",
        "executed_ok": True,
        "passed": passed,
        "heat_kernel_weights_units_1_over_192pi2": {
            "minimal_real_spin0": w_scalar_min,
            "conformal_real_spin0": w_scalar_conf,
            "weyl_spin_half": w_weyl,
            "massless_spin1_gauge": w_gauge,
            "symbolic_weights_exact": weights_exact,
        },
        "sm_generation_sign_flip": {
            "gen1_wrong_sign_verified": gen1_neg,
            "gen2_wrong_sign_verified": gen2_neg,
            "gen3_minimum_positive_count_minH": gen3_pos_minH,
            "gen3_conformal_higgs_cancellation_verified": gen3_conf_check,
            "qed_matches_p14d_sqrt_6pi": qed_match_p14d,
            "species_table": table_rows,
        },
        "uv_scale_and_geometry3_hierarchy": {
            "sm_3gen_minH_Lambda_UV_over_M_Pl": float(by_label["SM_3gen_no_nuR_minH"]["Lambda_UV_over_M_Pl"]),
            "sm_3gen_3nuR_minH_Lambda_UV_over_M_Pl": float(by_label["SM_3gen_with_3nuR_minH"]["Lambda_UV_over_M_Pl"]),
            "G_ind_at_10TeV_over_G_N_sm3nuR": float(by_label["SM_3gen_with_3nuR_minH"]["G_ind_at_10TeV_over_G_N"]),
            "n_dvali_extra_weyl_modes_for_10TeV_cutoff": float(n_dvali_weyl_10tev),
            "geometry3_warped_kL_246GeV_to_MPl": float(kl_ew_to_mpl),
            "geometry3_warped_kL_10TeV_to_MPl": float(kl_10tev_to_mpl),
            "scope_qualification": (
                "Algebraic 1-loop background-action Seeley-DeWitt curvature coefficients under a common Schwinger "
                "proper-time UV cutoff with zero bare Einstein-Hilbert term (regulator-dependent quadratic UV term; "
                "does not supply condensate dynamics or an independent numerical S^4 spectral extrapolation)."
            ),
        },
        "diagnostics": {
            "all_finite": all_fin,
        },
    }


# =============================================================================
# MODULE P16D: vDVZ Discontinuity, Weinberg-Witten 10x10 Spin-2 Theorem & Scorecard
# =============================================================================

def run_p16d_vdvz_weinberg_witten_and_scorecard(
    p16a: Dict[str, Any],
    p16b: Dict[str, Any],
    p16c: Dict[str, Any],
) -> Dict[str, Any]:
    # ------------------------------------------------------------------
    # 1. Exact Symbolic Static-Exchange Propagator Proof (Massless vs Massive vDVZ vs Naive)
    # ------------------------------------------------------------------
    # Tensor numerator P_{mn,ab}(c_tr) = (1/2)(eta_{ma}eta_{nb} + eta_{mb}eta_{na}) + c_tr * eta_{mn} eta_{ab}
    #   - Massless Spin-2 (GR, 2 helicities):           c_tr = -1/2
    #   - Massive Fierz-Pauli m_g -> 0+ (vDVZ, 5 hel):  c_tr = -1/3
    #   - Naive trace-free-less symmetric tensor:       c_tr = 0
    eta = [-1, 1, 1, 1]
    c_tr = sp.Symbol("c_tr", real=True)
    m1, m2, E_gam = sp.symbols("m1 m2 E_gam", positive=True)

    # Stress-energy tensors (upper indices T^{mu nu}):
    #   Dust particle 1: T1^{00} = m1
    #   Dust particle 2: T2^{00} = m2
    #   Null photon along +z: Tgam^{00} = E_gam, Tgam^{33} = E_gam, Tgam^{03} = Tgam^{30} = E_gam (traceless: -E + E = 0!)
    T1 = sp.zeros(4)
    T1[0, 0] = m1
    T2 = sp.zeros(4)
    T2[0, 0] = m2
    Tgam = sp.zeros(4)
    Tgam[0, 0] = E_gam
    Tgam[3, 3] = E_gam
    Tgam[0, 3] = E_gam
    Tgam[3, 0] = E_gam

    # Verify photon stress tensor is strictly traceless (eta_{mn} Tgam^{mn} = 0):
    photon_traceless = bool(sum(eta[m] * Tgam[m, m] for m in range(4)) == 0)

    def contract_exchange(TA: sp.Matrix, TB: sp.Matrix, ctr: sp.Expr) -> sp.Expr:
        # Contraction TA^{mn} P_{mn,ab}(ctr) TB^{ab} = TA_{mn} TB^{mn} + ctr * (TA^m_m)(TB^a_a)
        term1 = sum(eta[m] * eta[n] * TA[m, n] * TB[m, n] for m in range(4) for n in range(4))
        trA = sum(eta[m] * TA[m, m] for m in range(4))
        trB = sum(eta[a] * TB[a, a] for a in range(4))
        return sp.simplify(term1 + ctr * trA * trB)

    amp_dust_dust = contract_exchange(T1, T2, c_tr)     # = (1 + c_tr) * m1 * m2
    amp_dust_gam = contract_exchange(T1, Tgam, c_tr)    # = m1 * E_gam  (independent of c_tr because photon is traceless!)

    # Effective light-bending ratio relative to Newtonian dust-dust force normalized to G_N:
    # In GR (c_tr = -1/2): amp_dd = (1/2) m1 m2, amp_dg = m1 E_gam => ratio R = (amp_dg / E_gam) / (amp_dd / m2) = 2.
    # In general PPN, light deflection is proportional to (1 + gamma_PPN) / 2 times GR,
    # so (1 + gamma_PPN) / 2 = R(c_tr) / R(-1/2) = (1/2) / (1 + c_tr)  ==>  gamma_PPN(c_tr) = -2*c_tr / (1 + c_tr)!
    # Check directly from metric components h_{00} and h_{ij} sourced by T1^{00} = m1:
    #   h_{mn} proportional to P_{mn,00} * m1 = (delta_m^0 delta_n^0 + c_tr * eta_{mn} * eta_{00}) * m1
    #                                         = (delta_m^0 delta_n^0 - c_tr * eta_{mn}) * m1
    #   => h_{00} = (1 + c_tr) * m1,  h_{ii} = -c_tr * m1!
    #   => gamma_PPN = h_{ii} / h_{00} = -c_tr / (1 + c_tr)!
    # WAIT A SECOND! Check that!
    #   At c_tr = -1/2 (GR):       h_{00} = +1/2, h_{ii} = +1/2  => gamma_PPN = +1, (1+gamma)/2 = 1.00 (4GM/c^2b)!
    #   At c_tr = -1/3 (vDVZ):     h_{00} = +2/3, h_{ii} = +1/3  => gamma_PPN = +1/2, (1+gamma)/2 = 3/4 (3GM/c^2b)!
    #   At c_tr = 0    (naive):    h_{00} = +1,   h_{ii} = 0     => gamma_PPN = 0, (1+gamma)/2 = 1/2 (2GM/c^2b)!
    # Let's check R(c_tr)/R(-1/2):
    #   R(c_tr) = 1 / (1 + c_tr); R(-1/2) = 2 => R(c_tr)/R(-1/2) = 1 / (2*(1 + c_tr)).
    #   And (1 + gamma_PPN)/2 = (1 - c_tr/(1+c_tr))/2 = 1 / (2*(1+c_tr))! EXACT IDENTITY!!
    h00_coeff = sp.simplify(1 + c_tr)
    hii_coeff = sp.simplify(-c_tr)
    gamma_ppn_ctr = sp.simplify(hii_coeff / h00_coeff)
    light_bend_over_gr = sp.simplify((1 + gamma_ppn_ctr) / 2)
    amp_ratio_over_gr = sp.simplify((amp_dust_gam / E_gam) / (amp_dust_dust / m2) / 2)
    vdvz_identity_exact = bool(sp.simplify(light_bend_over_gr - amp_ratio_over_gr) == 0)

    vdvz_cases = [
        ("massless_spin2_GR", sp.Rational(-1, 2), 1.0, 1.0),
        ("massive_FP_vDVZ_limit", sp.Rational(-1, 3), 0.5, 0.75),
        ("naive_no_trace_tensor", sp.Integer(0), 0.0, 0.5),
    ]
    vdvz_rows: List[Dict[str, Any]] = []
    vdvz_exact_ok = True
    for label, ctr_val, exp_gamma, exp_bend in vdvz_cases:
        g_val = float(gamma_ppn_ctr.subs(c_tr, ctr_val))
        b_val = float(light_bend_over_gr.subs(c_tr, ctr_val))
        sigma_cassini = abs(g_val - CASSINI_GAMMA_EXP) / CASSINI_GAMMA_SIGMA
        if abs(g_val - exp_gamma) > 1.0e-14 or abs(b_val - exp_bend) > 1.0e-14:
            vdvz_exact_ok = False
        vdvz_rows.append({
            "label": label,
            "c_trace": float(ctr_val),
            "gamma_PPN": g_val,
            "light_bending_over_GR": b_val,
            "cassini_tension_sigma": float(sigma_cassini),
        })

    # ------------------------------------------------------------------
    # 2. Exact Symbolic 10x10 SO(3) Representation Proof of Weinberg-Witten (1980)
    # ------------------------------------------------------------------
    # Construct the explicit 10x10 rotation matrix D_T(theta) acting on symmetric 4x4 tensors T^{mu nu}
    # under spatial rotation R_z(theta) around the z-axis:
    #   T' = R_z(theta) * T * R_z(theta)^T
    theta = sp.Symbol("theta", real=True)
    Rz = sp.Matrix([
        [1, 0, 0, 0],
        [0, sp.cos(theta), -sp.sin(theta), 0],
        [0, sp.sin(theta), sp.cos(theta), 0],
        [0, 0, 0, 1],
    ])

    sym_pairs = [(m, n) for m in range(4) for n in range(m, 4)]
    t_vars = [sp.Symbol(f"t_{m}{n}") for (m, n) in sym_pairs]
    T_mat = sp.zeros(4)
    for idx, (m, n) in enumerate(sym_pairs):
        T_mat[m, n] = t_vars[idx]
        T_mat[n, m] = t_vars[idx]

    T_rot = (Rz * T_mat * Rz.T).applyfunc(sp.expand)
    # Extract 10x10 representation matrix D_T(theta)
    D_T = sp.zeros(10)
    for i, (m, n) in enumerate(sym_pairs):
        expr = T_rot[m, n]
        for j, tv in enumerate(t_vars):
            D_T[i, j] = sp.simplify(sp.diff(expr, tv))

    # Exact Hermitian generator J_z^{(T)} = i * d/d(theta) D_T(theta)|_{theta=0}
    # Check: D_T(theta) = exp(-i theta J_z^{(T)}) => J_z = i * (d D_T / d theta)|_0
    Jz_T = (sp.I * D_T.diff(theta).subs(theta, 0)).applyfunc(sp.simplify)
    # Note: in the non-orthonormal coordinate basis {t_00, t_01, ...}, Jz_T is similar to a Hermitian matrix
    # (exact orthogonal basis scales off-diagonal components by sqrt(2)). Let's transform to the exact
    # Frobenius-orthonormal symmetric tensor basis (diag weight 1, off-diag weight sqrt(2)):
    W_orth = sp.diag(*[1 if m == n else sp.sqrt(2) for (m, n) in sym_pairs])
    Jz_T_orth = (W_orth * Jz_T * W_orth.inv()).applyfunc(sp.simplify)
    jz_hermitian = bool(sp.simplify(Jz_T_orth - Jz_T_orth.H) == sp.zeros(10))

    # Exact symbolic eigenvalues (with multiplicities) of Jz_T_orth:
    eig_dict = Jz_T_orth.eigenvals()
    eigs_sorted: List[int] = []
    for ev, mult in eig_dict.items():
        eigs_sorted.extend([int(sp.simplify(ev))] * int(mult))
    eigs_sorted.sort()
    expected_eigs = [-2, -1, -1, 0, 0, 0, 0, 1, 1, 2]
    ww_spectrum_exact = bool(eigs_sorted == expected_eigs)

    # Verify exact Weinberg-Witten selection rule:
    # For massless particle with helicity h, head-on reflection p=(E,0,0,E) -> p'=(E,0,0,-E) flips
    # J_z from +h to -h, requiring operator matrix element with Delta_Jz = 2*h!
    #   - Spin-1 photon (h = +-1): |Delta_Jz| = 2 IN spectrum => ALLOWED!
    #   - Spin-2 graviton (h = +-2): |Delta_Jz| = 4 NOT IN spectrum => FORBIDDEN (<p',+2|T^{mu nu}|p,+2> = 0 identically!)
    # Exact symbolic proof for ALL rotation angles theta via u = exp(i * theta):
    # Rewrite D_T(theta) as a Laurent polynomial matrix in u = exp(i * theta), so
    # det(D_T(u) - u^(-m) I_10) is an exact symbolic rational function of u!
    #   - Spin-1 reflection (m = 2): vanishes IDENTICALLY for all u (and (Jz - 2 I) has det = 0)!
    #   - Spin-2 reflection (m = 4): NONZERO identically as a rational function of u (and (Jz - 4 I) has det != 0)!
    u_rot = sp.Symbol("u_rot", nonzero=True)
    D_T_u = D_T.applyfunc(sp.expand_trig).subs({
        sp.cos(theta): (u_rot + 1 / u_rot) / 2,
        sp.sin(theta): (u_rot - 1 / u_rot) / (2 * sp.I),
    }).applyfunc(sp.cancel)

    ww_spin2_gen_det = sp.simplify((Jz_T_orth - 4 * sp.eye(10)).det())
    ww_spin2_rot_det_u = sp.factor(sp.cancel((D_T_u - (u_rot ** (-4)) * sp.eye(10)).det()))
    ww_spin2_only_zero_vec = bool(ww_spin2_gen_det != 0 and ww_spin2_rot_det_u != 0)

    ww_spin1_gen_det = sp.simplify((Jz_T_orth - 2 * sp.eye(10)).det())
    ww_spin1_rot_det_u = sp.cancel((D_T_u - (u_rot ** (-2)) * sp.eye(10)).det())
    ww_spin1_nonzero_vec = bool(ww_spin1_gen_det == 0 and ww_spin1_rot_det_u == 0)

    # ------------------------------------------------------------------
    # 3. Quantitative Head-to-Head Scorecard (Directly Linked to P16A-P16C)
    # ------------------------------------------------------------------
    scorecard = {
        "mechanism_1_flat_bulk_dimple": {
            "0pn_free_fall": "FAIL (exact 0 for any static W(r))",
            "1pn_cassini_gamma_1": "FAIL (leading-order 1/2 light bending for prescribed Flamm r_s; 0PN = 0)",
            "ligo_2_spin2_waves": "FAIL (0 independent Spin-2 polarizations)",
            "overall_status": "KILLED",
        },
        "mechanism_1_lorentz_warped_bulk_bending": {
            "0pn_free_fall": "PRESCRIBED TEST PROFILE ONLY (imposed W=(r_s/2k)/r yields test-particle -GM/r^2; source law and two-mouth fall unmodeled)",
            "1pn_cassini_gamma_1": f"FAIL (gamma_PPN = -1, 0 O(r_s/b) light bending, {p16a['lorentz_invariant_warped_bulk']['cassini_tension_sigma']:.2e} sigma)",
            "ligo_2_spin2_waves": "FAIL (0 independent Spin-2 polarizations; 1 embedding displacement DOF only)",
            "overall_status": "KILLED (requires 5D bulk Spin-2 gravitons as in RS2 rather than pure brane bending)",
        },
        "mechanism_2_naive_detuned_tetrad": {
            "0pn_free_fall": "NONZERO STATIC RESPONSE (linearized static solution retains a nonzero Newtonian response on the c3-detuning line)",
            "1pn_cassini_gamma_1": "FAIL (gamma_PPN = c3/(2c3+1): c3=-0.98 gives 905 sigma; c3=-1.02 gives 837 sigma despite healthy quadratic scalar +206)",
            "ghost_freedom": "MIXED / KILLED (naive has vector ghost -1; c1=0.26 has vector + scalar ghosts; c2=0.52 has vector + axial + scalar ghosts; c3=-0.98 has scalar ghost -194; c3=-1.02 has healthy quadratic scalar +206 but fails Cassini)",
            "overall_status": "KILLED (either physical quadratic ghost or Cassini 1PN kill)",
        },
        "mechanism_2_local_lorentz_tetrad_plus_sakharov": {
            "0pn_free_fall": "LINEARIZED STATIC MATCH AT TEGR (full nonlinear condensate source & two-mouth dynamics open)",
            "1pn_cassini_gamma_1": "PASS (exact linearized gamma_PPN = +1, 4GM/c^2b at unique TEGR ray (1/4, 1/2, -1))",
            "ligo_2_spin2_waves": "PASS (exact 2 positive-energy helicity +-2 modes at speed c; 0 propagating vectors/scalars)",
            "ghost_freedom": "PASS at unique TEGR ratio (1/4, 1/2, -1); requires pure Weitzenbock (Omega=0) local-SO(1,3) symmetry or zero bare torsion alongside minimal Levi-Civita Dirac coupling (which fixes only the induced 1-loop Ricci contribution, not an arbitrary bare covariant torsion term)",
            "G_ind_sign_from_3gen_SM": "BACKGROUND-ACTION SIGN PASS (1-loop common-cutoff weight flips negative -> positive at N_gen = 3 for minimal Higgs; requires Planck-stiff core ~3-6 M_Pl or ~5.6e31 Dvali modes)",
            "weinberg_witten_context": "P16D proves the head-on rotation selection rule (<p',+2|T^{mu nu}|p,+2>=0); combined with forward-limit continuity, standard escape paths are diffeomorphism-gauge pseudotensor energy, bulk gravitons, or UV Lorentz breaking",
            "overall_status": "CONDITIONAL SURVIVOR (linearized TEGR + background-action Sakharov sign viable; full microscopic dynamics, UV completion, and two-mouth 0PN derivation remain open)",
        },
    }

    # Cross-check links back to P16A, P16B, P16C:
    upstream_ok = bool(
        p16a.get("passed") is True
        and p16b.get("passed") is True
        and p16c.get("passed") is True
    )
    all_fin = all_numeric_leaves_finite(vdvz_rows) and all_numeric_leaves_finite(eigs_sorted)

    passed = bool(
        all_fin
        and upstream_ok
        and photon_traceless
        and vdvz_identity_exact
        and vdvz_exact_ok
        and jz_hermitian
        and ww_spectrum_exact
        and ww_spin2_only_zero_vec
        and ww_spin1_nonzero_vec
    )

    return {
        "module": "P16D",
        "executed_ok": True,
        "passed": passed,
        "vdvz_propagator_gate": {
            "photon_traceless_exact": photon_traceless,
            "gamma_ppn_formula": "-c_tr / (1 + c_tr)",
            "amplitude_vs_metric_identity_exact": vdvz_identity_exact,
            "cases_exact": vdvz_exact_ok,
            "cases": vdvz_rows,
        },
        "weinberg_witten_spin2_gate": {
            "Jz_10x10_hermitian_exact": jz_hermitian,
            "Jz_spectrum_10x10": eigs_sorted,
            "max_abs_mz_in_T_munu": 2,
            "spectrum_exact": ww_spectrum_exact,
            "spin1_reflection_deltaJz2_allowed": ww_spin1_nonzero_vec,
            "spin2_reflection_deltaJz4_forbidden": ww_spin2_only_zero_vec,
            "scope_note": "Verifies the exact SO(3) head-on reflection rotation selection rule (<p',+2|T^{mu nu}(0)|p,+2> = 0); the full Weinberg-Witten no-go argument combines this with Lorentz-covariant continuity to the nonzero forward limit <p,+2|T^{00}(0)|p,+2> != 0.",
        },
        "head_to_head_scorecard": scorecard,
        "diagnostics": {
            "upstream_modules_passed": upstream_ok,
            "all_finite": all_fin,
        },
    }


# =============================================================================
# Validation, Formatting, & Main Entrypoint
# =============================================================================

def evaluate_run_valid(modules: Dict[str, Any]) -> Tuple[bool, bool, bool, int, int]:
    expected = ("P16A", "P16B", "P16C", "P16D")
    if not isinstance(modules, dict) or not all_numeric_leaves_finite(modules):
        return False, False, False, 0, len(expected)

    if not all(isinstance(modules.get(k), dict) for k in expected):
        return False, False, False, 0, len(expected)

    exec_flags = [modules[k].get("executed_ok") is True for k in expected]
    pass_flags = [modules[k].get("passed") is True for k in expected]
    all_exec_ok = all(exec_flags)
    passed_count = sum(1 for p in pass_flags if p)
    all_passed = all(pass_flags) and all_exec_ok

    if not all_passed:
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    p16a = modules["P16A"]
    p16b = modules["P16B"]
    p16c = modules["P16C"]
    p16d = modules["P16D"]

    # --- P16A independent predicate & quadrature replay ---
    a_flat = p16a.get("flat_bulk_static_dimple")
    a_warp = p16a.get("lorentz_invariant_warped_bulk")
    a_aniso = p16a.get("anisotropic_warped_bulk")
    a_rs2 = p16a.get("rs2_bulk_graviton_contrast")
    a_rows = p16a.get("deflection_table")
    a_diag = p16a.get("diagnostics")
    if not all(isinstance(d, dict) for d in (a_flat, a_warp, a_aniso, a_rs2, a_diag)) or not isinstance(a_rows, list) or len(a_rows) != 4:
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    expected_eps = [1.0e-5, 1.0e-4, 1.0e-3, 1.0e-2]
    kb_ref = 10.0
    a_rows_ok = True
    exp_max_cubic = 0.0
    exp_max_gr_err = 0.0
    exp_max_flamm_err = 0.0
    exp_max_warped_err = 0.0

    for row, exp_e in zip(a_rows, expected_eps):
        if not isinstance(row, dict):
            a_rows_ok = False
            break
        if not all(is_finite_real(row.get(k)) for k in (
            "eps_rs_over_b", "dphi_GR_rad", "dphi_Flamm_rad", "dphi_warped_kb10_rad",
            "flamm_over_GR", "warped_over_GR", "gr_nlo_rel_err", "flamm_nlo_rel_err", "warped_lo_rel_err",
        )):
            a_rows_ok = False
            break
        exp_gr, exp_cres = _exact_schwarzschild_deflection(exp_e)
        exp_flamm = _exact_flamm_deflection(exp_e)
        exp_warp = _exact_warped_brane_deflection(exp_e, kb_ref)
        exp_gr_nlo = 2.0 * exp_e + (15.0 * math.pi / 16.0) * (exp_e ** 2)
        exp_flamm_nlo = exp_e + (3.0 * math.pi / 16.0) * (exp_e ** 2)
        exp_warp_lo = (3.0 * math.pi / 64.0) * (exp_e ** 2) / (kb_ref ** 2)
        exp_gr_rel = abs(exp_gr - exp_gr_nlo) / abs(exp_gr)
        exp_flamm_rel = abs(exp_flamm - exp_flamm_nlo) / abs(exp_flamm)
        exp_warp_rel = abs(exp_warp - exp_warp_lo) / abs(exp_warp)

        exp_max_cubic = max(exp_max_cubic, exp_cres)
        if exp_e <= 1.0e-4:
            exp_max_gr_err = max(exp_max_gr_err, exp_gr_rel)
            exp_max_flamm_err = max(exp_max_flamm_err, exp_flamm_rel)
            exp_max_warped_err = max(exp_max_warped_err, exp_warp_rel)

        if not (
            abs(float(row["eps_rs_over_b"]) - exp_e) < 1.0e-15
            and abs(float(row["dphi_GR_rad"]) - exp_gr) <= 1.0e-11 * exp_gr
            and abs(float(row["dphi_Flamm_rad"]) - exp_flamm) <= 1.0e-11 * exp_flamm
            and abs(float(row["dphi_warped_kb10_rad"]) - exp_warp) <= 1.0e-11 * exp_warp
            and abs(float(row["flamm_over_GR"]) - exp_flamm / exp_gr) < 1.0e-12
            and abs(float(row["warped_over_GR"]) - exp_warp / exp_gr) < 1.0e-12
            and abs(float(row["gr_nlo_rel_err"]) - exp_gr_rel) < 1.0e-11
            and abs(float(row["flamm_nlo_rel_err"]) - exp_flamm_rel) < 1.0e-11
            and abs(float(row["warped_lo_rel_err"]) - exp_warp_rel) < 1.0e-10
        ):
            a_rows_ok = False
            break

    exp_cassini_warped = abs((-1.0) - CASSINI_GAMMA_EXP) / CASSINI_GAMMA_SIGMA
    a_ok = bool(
        a_rows_ok
        and a_flat.get("exact_zero_0pn_gamma_r00") is True
        and a_flat.get("flamm_paraboloid_grr_exact") is True
        and is_finite_real(a_flat.get("weak_field_flamm_over_GR_eps1e5"))
        and abs(float(a_flat["weak_field_flamm_over_GR_eps1e5"]) - float(a_rows[0]["flamm_over_GR"])) < 1.0e-14
        and abs(float(a_rows[0]["flamm_over_GR"]) - 0.5) < 1.0e-4
        and a_warp.get("exact_0pn_g00_match") is True
        and a_warp.get("exact_0pn_accel_match") is True
        and a_warp.get("exact_gamma_ppn_minus_one") is True
        and a_warp.get("conformal_null_c_unity") is True
        and is_finite_real(a_warp.get("exact_gamma_ppn"))
        and abs(float(a_warp["exact_gamma_ppn"]) + 1.0) < 1.0e-14
        and is_finite_real(a_warp.get("cassini_tension_sigma"))
        and abs(float(a_warp["cassini_tension_sigma"]) - exp_cassini_warped) < 1.0e-8
        and float(a_warp["cassini_tension_sigma"]) > 8.0e4
        and is_finite_real(a_warp.get("weak_field_warped_over_GR_eps1e5_kb10"))
        and abs(float(a_warp["weak_field_warped_over_GR_eps1e5_kb10"]) - float(a_rows[0]["warped_over_GR"])) < 1.0e-14
        and float(a_rows[0]["warped_over_GR"]) < 1.0e-7
        and is_strict_int(a_warp.get("independent_spin2_polarizations"))
        and a_warp.get("independent_spin2_polarizations") == 0
        and is_strict_int(a_warp.get("embedding_scalar_displacement_dofs"))
        and a_warp.get("embedding_scalar_displacement_dofs") == 1
        and a_aniso.get("gamma_condition_exact") is True
        and a_aniso.get("breaks_4plus1d_boost_invariance_at_gamma1") is True
        and is_strict_int(a_aniso.get("independent_spin2_polarizations"))
        and a_aniso.get("independent_spin2_polarizations") == 0
        and a_rs2.get("volcano_zero_mode_exact") is True
        and a_diag.get("all_finite") is True
        and is_finite_real(a_diag.get("max_cubic_root_residual"))
        and 0.0 <= float(a_diag["max_cubic_root_residual"]) < 1.0e-14
        and abs(float(a_diag["max_cubic_root_residual"]) - exp_max_cubic) < 1.0e-14
        and is_finite_real(a_diag.get("max_gr_asymp_rel_err_eps_le_1e4"))
        and abs(float(a_diag["max_gr_asymp_rel_err_eps_le_1e4"]) - exp_max_gr_err) < 1.0e-11
        and float(a_diag["max_gr_asymp_rel_err_eps_le_1e4"]) < 1.0e-6
        and is_finite_real(a_diag.get("max_flamm_asymp_rel_err_eps_le_1e4"))
        and abs(float(a_diag["max_flamm_asymp_rel_err_eps_le_1e4"]) - exp_max_flamm_err) < 1.0e-11
        and float(a_diag["max_flamm_asymp_rel_err_eps_le_1e4"]) < 1.0e-6
        and is_finite_real(a_diag.get("max_warped_asymp_rel_err_eps_le_1e4"))
        and abs(float(a_diag["max_warped_asymp_rel_err_eps_le_1e4"]) - exp_max_warped_err) < 1.0e-10
        and float(a_diag["max_warped_asymp_rel_err_eps_le_1e4"]) < 1.0e-3
    )

    # --- P16B independent predicate replay (strict type guards, zero uncaught exceptions) ---
    b_u = p16b.get("unique_teleparallel_gr_point")
    b_st = p16b.get("static_ppn_c3_detuning")
    b_r = p16b.get("reduced_constraint_spectrum")
    b_d = p16b.get("dirac_local_lorentz_covariance")
    b_diag = p16b.get("diagnostics")
    if not all(isinstance(d, dict) for d in (b_u, b_st, b_r, b_d, b_diag)):
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    b_scan = b_r.get("model_scan")
    # (label, c1, c2, c3, exp_rank, exp_vec_ghost, exp_ax_ghost, exp_sc_ghost, exp_any_ghost, exp_sc_coeff, exp_class)
    expected_b_rows = [
        ("GR_teleparallel_unique", 0.25, 0.50, -1.00, 1, False, False, False, False, None, "GHOST_FREE_AND_CASSINI_PASS"),
        ("naive_pure_Tsq_elastic", 0.50, 0.00, 0.00, 3, True, False, False, True, 2.0, "PHYSICAL_VECTOR_GHOST"),
        ("detuned_1pct_torsion_c1", 0.26, 0.50, -1.00, 3, True, False, True, True, -5049.0 / 25.0, "PHYSICAL_VECTOR_AND_SCALAR_GHOSTS"),
        ("detuned_1pct_torsion_c2", 0.25, 0.52, -1.00, 3, True, True, True, True, -5049.0 / 25.0, "PHYSICAL_VECTOR_AXIAL_AND_SCALAR_GHOSTS"),
        ("detuned_pos2pct_trace_c3", 0.25, 0.50, -0.98, 2, False, False, True, True, -194.0, "PHYSICAL_SCALAR_GHOST_AND_CASSINI_FAIL"),
        ("detuned_neg2pct_trace_c3", 0.25, 0.50, -1.02, 2, False, False, False, False, 206.0, "HEALTHY_QUADRATIC_SCALAR_BUT_CASSINI_FAIL"),
    ]
    b_scan_ok = isinstance(b_scan, list) and len(b_scan) == len(expected_b_rows)
    if b_scan_ok:
        for idx_r, (row, exp_tup) in enumerate(zip(b_scan, expected_b_rows)):
            elbl, ec1, ec2, ec3, erank, e_vg, e_ag, e_sg, e_any, e_sc, e_cls = exp_tup
            if not isinstance(row, dict) or not isinstance(row.get("label"), str) or row.get("label") != elbl:
                b_scan_ok = False
                break
            if not isinstance(row.get("physical_classification"), str) or row.get("physical_classification") != e_cls:
                b_scan_ok = False
                break
            ww_e = row.get("K_ww_eigs_unconstrained")
            v4_e = row.get("K_vec4_eigs_unconstrained")
            k2_e = row.get("K2_vec_reduced_eigs")
            if not (
                isinstance(ww_e, list) and len(ww_e) == 6 and all(is_finite_real(x) for x in ww_e)
                and isinstance(v4_e, list) and len(v4_e) == 4 and all(is_finite_real(x) for x in v4_e)
                and isinstance(k2_e, list) and len(k2_e) == 2 and all(is_finite_real(x) for x in k2_e)
            ):
                b_scan_ok = False
                break
            if not (
                is_finite_real(row.get("c1")) and abs(float(row["c1"]) - ec1) < 1.0e-14
                and is_finite_real(row.get("c2")) and abs(float(row["c2"]) - ec2) < 1.0e-14
                and is_finite_real(row.get("c3")) and abs(float(row["c3"]) - ec3) < 1.0e-14
                and is_finite_real(row.get("tt_spin2_kin_coeff"))
                and is_finite_real(row.get("w12_axial_kin_coeff"))
                and is_finite_real(row.get("H2_vec_reduced_det_w2_p3"))
                and is_strict_int(row.get("M_vec4_offshell_rank"))
                and row["M_vec4_offshell_rank"] == erank
                and is_strict_bool(row.get("has_prop_vector_ghost"))
                and is_strict_bool(row.get("has_prop_axial_ghost"))
                and is_strict_bool(row.get("has_prop_scalar_ghost"))
                and is_strict_bool(row.get("has_physical_quadratic_ghost"))
                and ("scalar_reduced_kin_coeff" in row)
            ):
                b_scan_ok = False
                break
            # Check exact scalar_reduced_kin_coeff (explicit key presence + None vs finite value):
            sc_val = row["scalar_reduced_kin_coeff"]
            if e_sc is None:
                if sc_val is not None:
                    b_scan_ok = False
                    break
            else:
                if not (is_finite_real(sc_val) and abs(float(sc_val) - e_sc) < 1.0e-12):
                    b_scan_ok = False
                    break
            # Recompute TT, axial, K_ww, K_vec4, K2_red, and det(H2_red) directly from (ec1, ec2, ec3):
            exp_tt = ec1 + 0.5 * ec2
            exp_w12 = 4.0 * ec1 - 2.0 * ec2
            exp_boost = -2.0 * ec1 - ec2 - ec3
            exp_ww = sorted([exp_boost, exp_boost, exp_boost, exp_w12, exp_w12, exp_w12])
            exp_v4 = sorted([0.0, 1.25 * exp_boost, exp_tt, exp_w12])
            exp_k2 = sorted([exp_boost, (4.0 * ec1 * ec1 - ec2 * ec2) / (2.0 * ec1)])
            exp_det23 = -(2.0 * ec1 - ec2) * (2.0 * ec1 + ec2) * 25.0 * (2.0 * ec1 + ec2 + ec3) / (2.0 * ec1)
            if not (
                abs(float(row["tt_spin2_kin_coeff"]) - exp_tt) < 1.0e-14
                and abs(float(row["w12_axial_kin_coeff"]) - exp_w12) < 1.0e-14
                and all(abs(float(a_v) - b_v) < 1.0e-13 for a_v, b_v in zip(ww_e, exp_ww))
                and all(abs(float(a_v) - b_v) < 1.0e-13 for a_v, b_v in zip(v4_e, exp_v4))
                and all(abs(float(a_v) - b_v) < 1.0e-13 for a_v, b_v in zip(k2_e, exp_k2))
                and abs(float(row["H2_vec_reduced_det_w2_p3"]) - exp_det23) < 1.0e-12
            ):
                b_scan_ok = False
                break
            recomp_vg = bool(abs(float(row["H2_vec_reduced_det_w2_p3"])) > 1.0e-12 and any(float(x) < -1.0e-12 for x in k2_e))
            recomp_ag = bool(float(row["w12_axial_kin_coeff"]) < -1.0e-12)
            recomp_sg = bool(sc_val is not None and float(sc_val) < -1.0e-12)
            recomp_any = bool((float(row["tt_spin2_kin_coeff"]) <= 0.0) or recomp_vg or recomp_ag or recomp_sg)
            if not (
                recomp_vg == e_vg == row["has_prop_vector_ghost"]
                and recomp_ag == e_ag == row["has_prop_axial_ghost"]
                and recomp_sg == e_sg == row["has_prop_scalar_ghost"]
                and recomp_any == e_any == row["has_physical_quadratic_ghost"]
            ):
                b_scan_ok = False
                break
            if idx_r == 0:
                # Strict GR bounds matching producer (< 1e-14 on ALL zero entries, rejecting -5e-14!):
                exp_gr_v4 = [0.0, 0.0, 0.0, 0.5]
                if not (
                    max(abs(float(x)) for x in ww_e) < 1.0e-14
                    and all(abs(float(a_v) - b_v) < 1.0e-14 for a_v, b_v in zip(v4_e, exp_gr_v4))
                    and max(abs(float(x)) for x in k2_e) < 1.0e-14
                    and abs(float(row["H2_vec_reduced_det_w2_p3"])) < 1.0e-14
                ):
                    b_scan_ok = False
                    break

    exp_sig_m098 = abs((49.0 / 48.0) - CASSINI_GAMMA_EXP) / CASSINI_GAMMA_SIGMA
    exp_sig_m102 = abs((51.0 / 52.0) - CASSINI_GAMMA_EXP) / CASSINI_GAMMA_SIGMA

    b_ratio = b_u.get("c1_c2_c3_unique_ratio")
    b_ratio_ok = (
        isinstance(b_ratio, list)
        and len(b_ratio) == 3
        and all(is_finite_real(x) for x in b_ratio)
        and abs(float(b_ratio[0]) - 0.25) < 1.0e-14
        and abs(float(b_ratio[1]) - 0.50) < 1.0e-14
        and abs(float(b_ratio[2]) + 1.00) < 1.0e-14
    )

    b_ok = bool(
        b_scan_ok
        and b_ratio_ok
        and b_u.get("exact_16x16_match_linearized_EH") is True
        and b_u.get("all_6_antisym_twists_decouple_exact") is True
        and b_u.get("unique_local_lorentz_ray_proved") is True
        and is_strict_int(b_u.get("offshell_rank")) and b_u.get("offshell_rank") == 6
        and is_strict_int(b_u.get("offshell_nullity")) and b_u.get("offshell_nullity") == 10
        and b_u.get("diffeo_4_null_vectors_verified") is True
        and b_u.get("helicity2_h12_decoupled_and_speed_c") is True
        and b_u.get("helicity2_hplus_speed_c") is True
        and b_u.get("w12_axial_block_decoupled") is True
        and b_u.get("vec4_helicity1_block_decoupled") is True
        and b_u.get("helicity1_vector_sector_zero_prop_modes") is True
        and b_st.get("static_scalar_block_decoupled") is True
        and b_st.get("gamma_ppn_formula") == "c3 / (2*c3 + 1)"
        and b_st.get("gamma_ppn_formula_exact") is True
        and is_finite_real(b_st.get("gamma_ppn_at_gr_c3_m1"))
        and abs(float(b_st["gamma_ppn_at_gr_c3_m1"]) - 1.0) < 1.0e-14
        and is_finite_real(b_st.get("gamma_ppn_at_c3_m098"))
        and abs(float(b_st["gamma_ppn_at_c3_m098"]) - 49.0 / 48.0) < 1.0e-14
        and is_finite_real(b_st.get("gamma_ppn_at_c3_m102"))
        and abs(float(b_st["gamma_ppn_at_c3_m102"]) - 51.0 / 52.0) < 1.0e-14
        and is_finite_real(b_st.get("cassini_sigma_at_c3_m098"))
        and abs(float(b_st["cassini_sigma_at_c3_m098"]) - exp_sig_m098) < 1.0e-9
        and is_finite_real(b_st.get("cassini_sigma_at_c3_m102"))
        and abs(float(b_st["cassini_sigma_at_c3_m102"]) - exp_sig_m102) < 1.0e-9
        and b_r.get("K_ww_exact_diagonal") is True
        and b_r.get("boost_w0i_kin_formula") == "-2*c1 - c2 - c3"
        and b_r.get("rotation_wij_kin_formula") == "4*c1 - 2*c2"
        and b_r.get("w12_axial_speed_sq_unity") is True
        and b_r.get("zero_omega_kin_plus_TT_norm_forces_unique_GR") is True
        and b_r.get("f10_shift_nondynamical_exact") is True
        and b_r.get("c3_line_reduced_vector_pure_constraint") is True
        and b_r.get("general_reduced_scalar_formula") == "2 * A * ((A + 3*c3) / (A + c3)) * (w^2 - kz^2) * t^2  [A = 2*c1 + c2]"
        and b_r.get("general_reduced_scalar_formula_exact") is True
        and is_finite_real(b_r.get("scalar_reduced_coeff_at_c3_m098"))
        and abs(float(b_r["scalar_reduced_coeff_at_c3_m098"]) + 194.0) < 1.0e-12
        and is_finite_real(b_r.get("scalar_reduced_coeff_at_c3_m102"))
        and abs(float(b_r["scalar_reduced_coeff_at_c3_m102"]) - 206.0) < 1.0e-12
        and b_r.get("gr_point_ghost_free") is True
        and b_r.get("four_detuned_models_have_physical_ghost") is True
        and b_r.get("c3_m102_healthy_quadratic_scalar_fails_cassini") is True
        and b_d.get("clifford_algebra_exact") is True
        and b_d.get("spinor_vector_commutator_exact") is True
        and b_d.get("bare_frame_dirac_breaks_local_lorentz") is True
        and b_d.get("spin_connection_dirac_exact_local_lorentz") is True
        and b_diag.get("all_finite") is True
    )

    # --- P16C independent predicate replay (checks every species count, sign label, and signed ratio!) ---
    c_w = p16c.get("heat_kernel_weights_units_1_over_192pi2")
    c_s = p16c.get("sm_generation_sign_flip")
    c_h = p16c.get("uv_scale_and_geometry3_hierarchy")
    c_diag = p16c.get("diagnostics")
    if not all(isinstance(d, dict) for d in (c_w, c_s, c_h, c_diag)):
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    c_table = c_s.get("species_table")
    # label -> (n_gauge, n_weyl, n_real_higgs, xi_higgs)
    expected_c_specs = {
        "QED_3lep": (1, 6, 0, 0.0),
        "SM_1gen_no_nuR_minH": (12, 15, 4, 0.0),
        "SM_2gen_no_nuR_minH": (12, 30, 4, 0.0),
        "SM_2gen_with_nuR_minH": (12, 32, 4, 0.0),
        "SM_3gen_no_nuR_minH": (12, 45, 4, 0.0),
        "SM_3gen_with_3nuR_minH": (12, 48, 4, 0.0),
        "SM_3gen_no_nuR_confH": (12, 45, 4, 1.0 / 6.0),
        "SM_3gen_with_3nuR_confH": (12, 48, 4, 1.0 / 6.0),
        "SM_4gen_with_4nuR_minH": (12, 64, 4, 0.0),
    }
    c_rows_ok = isinstance(c_table, list) and len(c_table) == len(expected_c_specs)
    if c_rows_ok:
        seen_c = set()
        for row in c_table:
            if not isinstance(row, dict):
                c_rows_ok = False
                break
            lbl = row.get("label")
            if not isinstance(lbl, str) or lbl not in expected_c_specs:
                c_rows_ok = False
                break
            seen_c.add(lbl)
            eng, enw, enh, exi = expected_c_specs[lbl]
            if not (
                is_strict_int(row.get("n_gauge")) and row.get("n_gauge") == eng
                and is_strict_int(row.get("n_weyl")) and row.get("n_weyl") == enw
                and is_strict_int(row.get("n_real_higgs")) and row.get("n_real_higgs") == enh
                and is_finite_real(row.get("xi_higgs")) and abs(float(row["xi_higgs"]) - exi) < 1.0e-14
            ):
                c_rows_ok = False
                break
            exp_wnet = float(-4 * eng + enw) + float(enh) * (1.0 - 6.0 * exi)
            if abs(exp_wnet - round(exp_wnet)) < 1.0e-12:
                exp_wnet = float(round(exp_wnet))
            exp_gn_over_gind = (exp_wnet / (12.0 * math.pi)) * ((LAMBDA_10TEV_GEV / M_PL_GEV) ** 2)
            if not (
                is_finite_real(row.get("W_net_units_1_over_192pi2"))
                and is_finite_real(row.get("C_EH"))
                and is_finite_real(row.get("G_N_over_G_ind_at_10TeV"))
                and float(row["W_net_units_1_over_192pi2"]) == exp_wnet
                and abs(float(row["C_EH"]) - exp_wnet / (192.0 * math.pi ** 2)) < 1.0e-15
                and abs(float(row["G_N_over_G_ind_at_10TeV"]) - exp_gn_over_gind) <= 1.0e-12 * max(abs(exp_gn_over_gind), 1.0e-40)
            ):
                c_rows_ok = False
                break
            if exp_wnet > 0.0:
                exp_lam = math.sqrt(12.0 * math.pi / exp_wnet)
                exp_lam_gev = exp_lam * M_PL_GEV
                exp_g_ratio = (12.0 * math.pi / exp_wnet) * ((M_PL_GEV / LAMBDA_10TEV_GEV) ** 2)
                if not (
                    row.get("gravity_sign") == "POSITIVE_ATTRACTIVE"
                    and is_finite_real(row.get("Lambda_UV_over_M_Pl"))
                    and abs(float(row["Lambda_UV_over_M_Pl"]) - exp_lam) < 1.0e-12
                    and is_finite_real(row.get("Lambda_UV_GeV"))
                    and abs(float(row["Lambda_UV_GeV"]) - exp_lam_gev) <= 1.0e-12 * exp_lam_gev
                    and is_finite_real(row.get("G_ind_at_10TeV_over_G_N"))
                    and abs(float(row["G_ind_at_10TeV_over_G_N"]) - exp_g_ratio) <= 1.0e-12 * exp_g_ratio
                ):
                    c_rows_ok = False
                    break
            elif exp_wnet < 0.0:
                exp_g_ratio = (12.0 * math.pi / exp_wnet) * ((M_PL_GEV / LAMBDA_10TEV_GEV) ** 2)
                if not (
                    row.get("gravity_sign") == "NEGATIVE_REPULSIVE_WRONG_SIGN"
                    and ("Lambda_UV_over_M_Pl" in row) and row["Lambda_UV_over_M_Pl"] is None
                    and ("Lambda_UV_GeV" in row) and row["Lambda_UV_GeV"] is None
                    and is_finite_real(row.get("G_ind_at_10TeV_over_G_N"))
                    and abs(float(row["G_ind_at_10TeV_over_G_N"]) - exp_g_ratio) <= 1.0e-12 * abs(exp_g_ratio)
                ):
                    c_rows_ok = False
                    break
            else:
                if not (
                    row.get("gravity_sign") == "EXACT_ZERO_CANCELLATION"
                    and ("Lambda_UV_over_M_Pl" in row) and row["Lambda_UV_over_M_Pl"] is None
                    and ("Lambda_UV_GeV" in row) and row["Lambda_UV_GeV"] is None
                    and ("G_ind_at_10TeV_over_G_N" in row) and row["G_ind_at_10TeV_over_G_N"] is None
                ):
                    c_rows_ok = False
                    break
        if len(seen_c) != len(expected_c_specs):
            c_rows_ok = False

    exp_sm3_lam = math.sqrt(12.0 * math.pi / 1.0)
    exp_sm3nu_lam = math.sqrt(12.0 * math.pi / 4.0)
    exp_sm3nu_10tev = (12.0 * math.pi / 4.0) * ((M_PL_GEV / LAMBDA_10TEV_GEV) ** 2)
    exp_dvali = 12.0 * math.pi * ((M_PL_GEV / LAMBDA_10TEV_GEV) ** 2) - 4.0
    exp_kl_ew = math.log(M_PL_GEV / V_EW_GEV)
    exp_kl_10t = math.log(M_PL_GEV / LAMBDA_10TEV_GEV)

    c_ok = bool(
        c_rows_ok
        and c_w.get("symbolic_weights_exact") is True
        and is_strict_int(c_w.get("minimal_real_spin0")) and c_w.get("minimal_real_spin0") == 1
        and is_strict_int(c_w.get("conformal_real_spin0")) and c_w.get("conformal_real_spin0") == 0
        and is_strict_int(c_w.get("weyl_spin_half")) and c_w.get("weyl_spin_half") == 1
        and is_strict_int(c_w.get("massless_spin1_gauge")) and c_w.get("massless_spin1_gauge") == -4
        and c_s.get("gen1_wrong_sign_verified") is True
        and c_s.get("gen2_wrong_sign_verified") is True
        and c_s.get("gen3_minimum_positive_count_minH") is True
        and c_s.get("gen3_conformal_higgs_cancellation_verified") is True
        and c_s.get("qed_matches_p14d_sqrt_6pi") is True
        and is_finite_real(c_h.get("sm_3gen_minH_Lambda_UV_over_M_Pl"))
        and abs(float(c_h["sm_3gen_minH_Lambda_UV_over_M_Pl"]) - exp_sm3_lam) < 1.0e-12
        and is_finite_real(c_h.get("sm_3gen_3nuR_minH_Lambda_UV_over_M_Pl"))
        and abs(float(c_h["sm_3gen_3nuR_minH_Lambda_UV_over_M_Pl"]) - exp_sm3nu_lam) < 1.0e-12
        and is_finite_real(c_h.get("G_ind_at_10TeV_over_G_N_sm3nuR"))
        and abs(float(c_h["G_ind_at_10TeV_over_G_N_sm3nuR"]) - exp_sm3nu_10tev) <= 1.0e-12 * exp_sm3nu_10tev
        and is_finite_real(c_h.get("n_dvali_extra_weyl_modes_for_10TeV_cutoff"))
        and abs(float(c_h["n_dvali_extra_weyl_modes_for_10TeV_cutoff"]) - exp_dvali) <= 1.0e-12 * exp_dvali
        and is_finite_real(c_h.get("geometry3_warped_kL_246GeV_to_MPl"))
        and abs(float(c_h["geometry3_warped_kL_246GeV_to_MPl"]) - exp_kl_ew) < 1.0e-12
        and is_finite_real(c_h.get("geometry3_warped_kL_10TeV_to_MPl"))
        and abs(float(c_h["geometry3_warped_kL_10TeV_to_MPl"]) - exp_kl_10t) < 1.0e-12
        and c_diag.get("all_finite") is True
    )

    # --- P16D independent predicate replay ---
    d_v = p16d.get("vdvz_propagator_gate")
    d_w = p16d.get("weinberg_witten_spin2_gate")
    d_sc = p16d.get("head_to_head_scorecard")
    d_diag = p16d.get("diagnostics")
    if not all(isinstance(d, dict) for d in (d_v, d_w, d_sc, d_diag)):
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    req_sc_keys = (
        "mechanism_1_flat_bulk_dimple",
        "mechanism_1_lorentz_warped_bulk_bending",
        "mechanism_2_naive_detuned_tetrad",
        "mechanism_2_local_lorentz_tetrad_plus_sakharov",
    )
    d_sc_ok = (
        all(isinstance(d_sc.get(k), dict) for k in req_sc_keys)
        and isinstance(d_sc["mechanism_1_flat_bulk_dimple"].get("overall_status"), str)
        and d_sc["mechanism_1_flat_bulk_dimple"]["overall_status"].startswith("KILLED")
        and isinstance(d_sc["mechanism_1_lorentz_warped_bulk_bending"].get("overall_status"), str)
        and d_sc["mechanism_1_lorentz_warped_bulk_bending"]["overall_status"].startswith("KILLED")
        and isinstance(d_sc["mechanism_2_naive_detuned_tetrad"].get("0pn_free_fall"), str)
        and d_sc["mechanism_2_naive_detuned_tetrad"]["0pn_free_fall"].startswith("NONZERO STATIC RESPONSE")
        and isinstance(d_sc["mechanism_2_naive_detuned_tetrad"].get("overall_status"), str)
        and d_sc["mechanism_2_naive_detuned_tetrad"]["overall_status"].startswith("KILLED")
        and isinstance(d_sc["mechanism_2_local_lorentz_tetrad_plus_sakharov"].get("overall_status"), str)
        and d_sc["mechanism_2_local_lorentz_tetrad_plus_sakharov"]["overall_status"].startswith("CONDITIONAL SURVIVOR")
    )

    d_cases = d_v.get("cases")
    expected_vdvz = [
        ("massless_spin2_GR", -0.5, 1.0, 1.0),
        ("massive_FP_vDVZ_limit", -1.0 / 3.0, 0.5, 0.75),
        ("naive_no_trace_tensor", 0.0, 0.0, 0.5),
    ]
    d_cases_ok = isinstance(d_cases, list) and len(d_cases) == 3
    if d_cases_ok:
        for row, (elbl, ectr, egam, ebend) in zip(d_cases, expected_vdvz):
            if not isinstance(row, dict) or not isinstance(row.get("label"), str) or row.get("label") != elbl:
                d_cases_ok = False
                break
            exp_sig = abs(egam - CASSINI_GAMMA_EXP) / CASSINI_GAMMA_SIGMA
            if not (
                is_finite_real(row.get("c_trace"))
                and is_finite_real(row.get("gamma_PPN"))
                and is_finite_real(row.get("light_bending_over_GR"))
                and is_finite_real(row.get("cassini_tension_sigma"))
                and abs(float(row["c_trace"]) - ectr) < 1.0e-14
                and abs(float(row["gamma_PPN"]) - egam) < 1.0e-14
                and abs(float(row["light_bending_over_GR"]) - ebend) < 1.0e-14
                and abs(float(row["cassini_tension_sigma"]) - exp_sig) < 1.0e-8
            ):
                d_cases_ok = False
                break

    d_spec = d_w.get("Jz_spectrum_10x10")
    d_spec_ok = (
        isinstance(d_spec, list)
        and len(d_spec) == 10
        and all(not isinstance(x, bool) and isinstance(x, int) for x in d_spec)
        and d_spec == [-2, -1, -1, 0, 0, 0, 0, 1, 1, 2]
    )
    d_ok = bool(
        d_cases_ok
        and d_sc_ok
        and d_v.get("photon_traceless_exact") is True
        and d_v.get("amplitude_vs_metric_identity_exact") is True
        and d_v.get("cases_exact") is True
        and d_w.get("Jz_10x10_hermitian_exact") is True
        and d_w.get("spectrum_exact") is True
        and d_spec_ok
        and is_strict_int(d_w.get("max_abs_mz_in_T_munu"))
        and d_w.get("max_abs_mz_in_T_munu") == 2
        and d_w.get("spin1_reflection_deltaJz2_allowed") is True
        and d_w.get("spin2_reflection_deltaJz4_forbidden") is True
        and d_diag.get("upstream_modules_passed") is True
        and d_diag.get("all_finite") is True
    )

    run_valid = bool(all_passed and a_ok and b_ok and c_ok and d_ok)
    return all_exec_ok, all_passed, run_valid, passed_count, len(expected)


def format_stdout(results: Dict[str, Any]) -> str:
    m = results["modules"]
    a = m["P16A"]
    b = m["P16B"]
    c = m["P16C"]
    d = m["P16D"]
    ov = results["overall"]

    a_r0 = a["deflection_table"][0]
    b_r = b["reduced_constraint_spectrum"]
    c_tbl = {row["label"]: row for row in c["sm_generation_sign_flip"]["species_table"]}
    d_vdvz = {row["label"]: row for row in d["vdvz_propagator_gate"]["cases"]}

    lines = [
        "=== Probe 16: Head-to-Head Emergent Metric Mechanisms (Brane Bending vs 4D Frame Tetrad) ===",
        f"script_sha256: {results['script_sha256']}",
        "",
        f"[P16A] Mechanism 1 (4+1D Brane Embedding: Flat vs Warped vs Anisotropic vs RS2): {'PASS' if a['passed'] else 'FAIL'}",
        f"  Flat-bulk static dimple: Gamma^r_00==0 ({a['flat_bulk_static_dimple']['exact_zero_0pn_gamma_r00']}), "
        f"Flamm g_rr exact ({a['flat_bulk_static_dimple']['flamm_paraboloid_grr_exact']}), "
        f"Flamm/GR@1e-5 = {a_r0['flamm_over_GR']:.6f} (leading-order 1/2 GR, 0PN = 0)",
        f"  Warped Lorentz bulk (prescribed 1/r W): 0PN test-particle coeff ({a['lorentz_invariant_warped_bulk']['exact_0pn_accel_match']}), "
        f"gamma_PPN = {a['lorentz_invariant_warped_bulk']['exact_gamma_ppn']:+.1f} "
        f"(Cassini {a['lorentz_invariant_warped_bulk']['cassini_tension_sigma']:.3e} sigma), "
        f"warped/GR@1e-5,kb=10 = {a_r0['warped_over_GR']:.3e}, Spin-2 pols = {a['lorentz_invariant_warped_bulk']['independent_spin2_polarizations']}",
        f"  Anisotropic bulk (k_x=k_t): breaks boost inv ({a['anisotropic_warped_bulk']['breaks_4plus1d_boost_invariance_at_gamma1']}), "
        f"Spin-2 pols = {a['anisotropic_warped_bulk']['independent_spin2_polarizations']}; "
        f"RS2 5D bulk-graviton zero mode exact ({a['rs2_bulk_graviton_contrast']['volcano_zero_mode_exact']})",
        "",
        f"[P16B] Mechanism 2 (4D Orientation Frame / Tetrad Dislocation Elasticity): {'PASS' if b['passed'] else 'FAIL'}",
        f"  Unique TEGR ray (1/4, 1/2, -1): 16x16 == EH ({b['unique_teleparallel_gr_point']['exact_16x16_match_linearized_EH']}), "
        f"6 omega decouple ({b['unique_teleparallel_gr_point']['all_6_antisym_twists_decouple_exact']}), "
        f"unique ray ({b['unique_teleparallel_gr_point']['unique_local_lorentz_ray_proved']}), "
        f"rank/nullity = {b['unique_teleparallel_gr_point']['offshell_rank']}/{b['unique_teleparallel_gr_point']['offshell_nullity']}",
        f"  Reduced constraint spectrum: L_scalar = {b_r['general_reduced_scalar_formula']} "
        f"(c3=-0.98 -> {b_r['scalar_reduced_coeff_at_c3_m098']:+.0f} GHOST [{b['static_ppn_c3_detuning']['cassini_sigma_at_c3_m098']:.0f} sig], "
        f"c3=-1.02 -> {b_r['scalar_reduced_coeff_at_c3_m102']:+.0f} healthy scalar [{b['static_ppn_c3_detuning']['cassini_sigma_at_c3_m102']:.0f} sig])",
        f"  Audit: GR ghost-free ({b_r['gr_point_ghost_free']}), "
        f"4 detuned/naive models have physical ghosts ({b_r['four_detuned_models_have_physical_ghost']}), "
        f"c3=-1.02 healthy scalar fails Cassini ({b_r['c3_m102_healthy_quadratic_scalar_fails_cassini']})",
        f"  Dirac covariance: bare frame breaks local SO(1,3) ({b['dirac_local_lorentz_covariance']['bare_frame_dirac_breaks_local_lorentz']}), "
        f"transforming spin connection restores covariance ({b['dirac_local_lorentz_covariance']['spin_connection_dirac_exact_local_lorentz']})",
        "",
        f"[P16C] Sakharov G_ind Full SM Background-Action Species Balance & UV Scale: {'PASS' if c['passed'] else 'FAIL'}",
        f"  Single-species weights (1/(192pi^2)): scalar_min={c['heat_kernel_weights_units_1_over_192pi2']['minimal_real_spin0']:+d}, "
        f"weyl={c['heat_kernel_weights_units_1_over_192pi2']['weyl_spin_half']:+d}, "
        f"gauge={c['heat_kernel_weights_units_1_over_192pi2']['massless_spin1_gauge']:+d}",
        f"  SM generation flip (12 gauge = -48): "
        f"1-gen = {c_tbl['SM_1gen_no_nuR_minH']['W_net_units_1_over_192pi2']:+.0f} (10TeV G_ind/G_N={c_tbl['SM_1gen_no_nuR_minH']['G_ind_at_10TeV_over_G_N']:.2e}), "
        f"2-gen+nuR = {c_tbl['SM_2gen_with_nuR_minH']['W_net_units_1_over_192pi2']:+.0f} (<0), "
        f"3-gen = {c_tbl['SM_3gen_no_nuR_minH']['W_net_units_1_over_192pi2']:+.0f}, "
        f"3-gen+3nuR = {c_tbl['SM_3gen_with_3nuR_minH']['W_net_units_1_over_192pi2']:+.0f} (>0!)",
        f"  Conformal Higgs (xi=1/6): 3-gen = {c_tbl['SM_3gen_no_nuR_confH']['W_net_units_1_over_192pi2']:+.0f}, "
        f"3-gen+3nuR = {c_tbl['SM_3gen_with_3nuR_confH']['W_net_units_1_over_192pi2']:+.0f} (1/G_ind = 0, G_ind/G_N = None)",
        f"  UV scale: SM+3nuR Lambda_UV = {c['uv_scale_and_geometry3_hierarchy']['sm_3gen_3nuR_minH_Lambda_UV_over_M_Pl']:.4f} M_Pl; "
        f"10 TeV -> G_ind/G_N = {c['uv_scale_and_geometry3_hierarchy']['G_ind_at_10TeV_over_G_N_sm3nuR']:.3e}; "
        f"Geom-3 kL(246GeV->M_Pl) = {c['uv_scale_and_geometry3_hierarchy']['geometry3_warped_kL_246GeV_to_MPl']:.3f}",
        "",
        f"[P16D] vDVZ Discontinuity & Weinberg-Witten 10x10 Rotation Selection Rule: {'PASS' if d['passed'] else 'FAIL'}",
        f"  Propagator bending/GR: GR(c=-1/2)={d_vdvz['massless_spin2_GR']['light_bending_over_GR']:.2f} (gamma=1.0), "
        f"vDVZ(c=-1/3)={d_vdvz['massive_FP_vDVZ_limit']['light_bending_over_GR']:.2f} (gamma=0.5, {d_vdvz['massive_FP_vDVZ_limit']['cassini_tension_sigma']:.2e} sigma), "
        f"naive(c=0)={d_vdvz['naive_no_trace_tensor']['light_bending_over_GR']:.2f} (gamma=0.0)",
        f"  Weinberg-Witten 10x10 Jz(T) spectrum = {d['weinberg_witten_spin2_gate']['Jz_spectrum_10x10']} "
        f"(max |m_z|={d['weinberg_witten_spin2_gate']['max_abs_mz_in_T_munu']}): "
        f"Spin-1 |dJz|=2 allowed ({d['weinberg_witten_spin2_gate']['spin1_reflection_deltaJz2_allowed']}), "
        f"Spin-2 |dJz|=4 forbidden ({d['weinberg_witten_spin2_gate']['spin2_reflection_deltaJz4_forbidden']})",
        "",
        f"OVERALL: {ov['passed_count']}/{ov['module_count']} PASS | all_exec_ok={ov['all_modules_executed_ok']} | run_valid={ov['run_valid']}",
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    t0 = time.perf_counter()
    script_sha = compute_script_sha256(SCRIPT_PATH)

    p16a = run_p16a_brane_embedding_gravity()
    p16b = run_p16b_condensate_tetrad_dislocation()
    p16c = run_p16c_sakharov_sm_species_and_hierarchy()
    p16d = run_p16d_vdvz_weinberg_witten_and_scorecard(p16a, p16b, p16c)

    modules = {
        "P16A": p16a,
        "P16B": p16b,
        "P16C": p16c,
        "P16D": p16d,
    }
    all_exec_ok, all_passed, run_valid, passed_count, mod_count = evaluate_run_valid(modules)
    elapsed = time.perf_counter() - t0

    results: Dict[str, Any] = {
        "probe": "Probe 16",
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

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    JSON_OUT.write_text(json.dumps(results, indent=2, sort_keys=False, allow_nan=False) + "\n", encoding="utf-8")
    stdout_text = format_stdout(results)
    STDOUT_OUT.write_text(stdout_text, encoding="utf-8")
    sys.stdout.write(stdout_text)
    return 0 if run_valid else 1


if __name__ == "__main__":
    raise SystemExit(main())
