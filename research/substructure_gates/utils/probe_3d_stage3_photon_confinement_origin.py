#!/usr/bin/env python3
"""
Probe 28 (Stage 3, Mystery #3, Part 1, v4): Microscopic Origin of 5D Dual-Meissner
Photon Confinement Z(w) — Head-to-Head Kill Tests of Candidates 3A, 3B, & 3C.

Scope note: These modules perform conditional EFT derivations, spectral/BVP
calculations, and structural kill-tests comparing three microscopic hardware
candidates for trapping a massless 4D photon on our Hybrid-1C 5D brane inside
Probe 27's super-stiff, inviscid 4D superfluid bulk:
  - Candidate 3A ("No Brane, No Photon"): direct condensate gauge stiffness
    Z(w) = |v(w)|^2 / v_0^2 = sech^{2p}(w/w_0) -> 0 (plus finite-floor MUST-FAIL).
  - Candidate 3B (Pure 1-Loop Induced QED): photon kinetic term induced by
    vacuum polarization of our Stage-2 Geometry-3 5D bilayer charged fermions
    (charged 5D bulk MUST-FAIL vs. bulk-subtracted / isolated-zero-mode bridge).
  - Candidate 3C (Confining 4D Bulk — Dual-Meissner / Dvali-Shifman): gauge-
    invariant 5D Dubovsky-Rubakov dual 2-form Stueckelberg action
    L_DR = -(1/4)(F - B)^2 - (1/(12 M_d^2)) H^2 + (1/2) Sigma^{MN}(F - B)_{MN}
    (d_M Sigma^{MN} = J^N supported inside the unconfined slab) driven by a live
    nonlinear bulk magnetic monopole condensate phi_mag(w) melted inside the
    brane slab (vs. bulk-Higgs & unconfined MUST-FAIL controls).

Open items left for Mystery #3 Part 2 & later steps: exact alpha_EM ~ 1/137
derivation, static bimetallic-strip bending W(x) under asymmetric Z(w),
electric-charge WEP sensitivity beta_alpha = d ln(alpha_EM)/d ln(H), dynamical
Volovik q selection (Mystery #4), microscopic SO(3,1) link origin, absolute G,
and 0PN free fall of two draining mouths.

Modules and paired PASS / MUST-FAIL controls:

  P28A — Candidate 3A ("No Brane, No Photon": Z(w) = sech^{2p}(w/w_0)) vs.
         Finite-Floor 3A-floor MUST-FAIL:
    1. Raw SymPy SUSY Poeschl-Teller derivation for Z = sech^{2p}(w/w_0):
       proves exact V_A = p^2 - p(p+1) sech^2, V_w = p^2 - p(p-1) sech^2,
       physical SL zero mode -(Z f_0')' = 0 on f_0 = 1 and canonical zero mode
       (-d_w^2 + V_A^{target}) sqrt(Z) = 0, exact p=1 reflectionless partner
       V_w = 1, exact p=2 bound KK mode M_1^2 = 3/w_0^2, and Z_b = 4 w_0/3.
    2. Live 1D SL spectrum (p=2, w_0=1, L=16 vs 24, base vs fine): zero mode
       M_0^2 = 0 (up to ~4e-13 floating-point roundoff on L=24), M_1^2 = 3.0001
       (converging at O(h^2) toward 3), continuum threshold ~4.0, asymmetric
       charge universality Q_L / Q_R = 1.000000000000 (w_L = -0.6, w_R = +0.3),
       and 4D 1/r Coulomb potential (force slope -2.0000 at r = 10..20).
    3. 3A-floor MUST-FAIL (Z(w) = f + (1-f) sech^4(w), f = 0.05): computes BOTH
       the floor-free thin-brane scale r_c^{thin} = Z_b/(2f) = 40/3 (collapsing
       only the floored excess gives 12.6667) AND the exact matched smooth-profile
       small-q crossover C_sm = int(Z - f^2/Z) dw = 1.399256 (r_c^{sm} = 13.99256).
       Verifies exact infinite-bulk Si/Ci DGP 4D -> 5D crossover slopes (noting
       a point source in the smooth profile recovers local 5D for r << w_0), live
       multi-radius SL KK sums (r = 10, 20, 40 across L = 240 -> 360 at fixed grid
       spacing) converging toward DGP(C_sm, f) with live 5D-leakage slope
       p_kk(20->40) = -1.686 (vs DGP -1.726), and the conditional galactic floor
       bound Z_bulk/Z_0 < 3.20e-41 for r_c >= 10 kpc at H_eff = (10 TeV)^-1.
    4. Three hardware stress/kill walls on 3A-exact:
       (a) Bulk strong-coupling wall: dimensionless 5D effective coupling
           g_eff(mu, w) = e_4 sqrt(Z_b mu / Z(w)) hits 4 pi at |w_sc|/w_0 =
           2.477 (mu w_0 = 1) and 2.123 (mu w_0 = 4).
       (b) High-B condensate melting: live 1D nonlinear condensate BVP in a
           separate imposed confining slab well (finite-well critical field
           B_crit^{well} = 0.94060 at N=400, 0.94060 at N=800, < 1.0 homogeneous)
           survives at B = 0.5 (v_peak = 0.855), melts to v == 0 at B = 1.2 >
           B_crit^{well} (MUST-FAIL), and enhances under E = 0.5 (v_peak = 1.116).
       (c) Probe 27 bulk-subtracted induced gravity: subtracting a gapless bulk
           (V_0 = 0, MUST-FAIL) diverges linearly with box width L (4.66 -> 7.58),
           while matched gapped bulk (V_0 = 4, canonical Neumann on both H_A and
           reference H_0) is box-converged to ~1e-7 (dc_ph = -1.3557 -> -1.3538
           on grid refinement, approaching the infinite-line reflectionless trace
           -1.3524).

  P28B — Candidate 3B (Pure 1-Loop Induced QED from 5D Charged Fermions):
    1. Live odd-grid SUSY Geometry-3 5D bilayer Dirac spectrum across
       L = 8, 12, 16 (matched spacing) + exact 5D continuum Schwinger bulk
       polarization integral Z_bulk^{1-loop}(Lam=16, M_bulk=2.6) = 5.6270e-2.
    2. 3B-bulk MUST-FAIL (charged 5D bulk fermions): total 1/e^2(L) diverges
       linearly with box width L (slope matches exact continuum integral to
       1.14e-6), giving zero-momentum thin-brane DGP crossover benchmark
       r_c = 0.7659 = 0.383 H_0 and zero-momentum benchmark V(10*H_0)/V_4D =
       0.0243 (microscopic — finite-momentum polarization enters already at
       q = 1/(10 H_0) = 2.7 m_0 as well as for r <= H_0; cutoff-matched 1C scale
       gives 1.29e-34 m, thickness-matched 10 TeV scale gives 7.56e-21 m, and
       electron-mass log benchmark gives 9.64e-34 m — all microscopic; a jointly
       calibrated physical Lam_grain * H_0 ~ 10^15 bilayer calculation remains open).
    3. Bulk-subtracted excess & isolated zero-mode bridge: every live slab
       spectrum contains charged bulk modes, so bulk-subtracted excess d_brane =
       0.086194 (converged to ~1e-9 across L = 12 -> 16) differs from the
       isolated light zero mode E_1(m_0^2/Lam^2)/(12 pi^2) = 0.109278 by the
       heavy-continuum spectral shift (-0.023085). A truly neutral-bulk model
       requires separate bulk/brane charge assignments plus confinement (3A/3C);
       with 1C's Lam_grain = 1.874e19 GeV, the leading-log 4D contribution per
       electron-mass unit-charge Dirac flavor is 1/alpha = 10.964 (requiring
       sum Q_i^2 = 12.50 to reach 137.036; exact flavor spectrum left to Part 2).

  P28C — Candidate 3C (Confining 4D Bulk — 5D Dual-Meissner / Dvali-Shifman):
    1. Raw SymPy derivation directly from ONE gauge-invariant 5D Dubovsky-Rubakov
       dual 2-form Stueckelberg action L_DR = -(1/4)(F - B)^2 - (1/(12 M_d^2)) H^2
       + (1/2) Sigma^{MN}(F - B)_{MN} (with d_M Sigma^{MN} = J^N supported inside
       the unconfined slab |w| < H/2):
       - Transverse 2-form sector (B_{0y}, B_{zy}, B_{wy}, source-free): direct
         Legendre transform + Gauss constraint EL(b_0) = 0 proves strictly
         positive Hamiltonian H >= 0 (sum of 6 squares for M_d > 0); direct
         combination q EL(b_0) + om EL(b_z) = 0 proves exact 4D Lorentz-covariant
         wave operator [-d_w((1/M_d^2) d_w) + 1] h_0 = (om^2 - q^2)(1/M_d^2) h_0
         for arbitrary M_d(w) (scope: transverse sector, not all 6 polarizations).
       - Static electric-source sector (A_0, B_{0||}, B_{0w}, Sigma^{0||},
         Sigma^{0w}): proves exact 1-form gauge invariance under A -> A + d_g,
         B -> B + d(d_g), exact Bianchi/current consistency q EL(b_par) -
         d_w EL(b_w) + EL(phi) == 0 for arbitrary M_d(w), derives the exact
         unconfined-interior source equation -tilde_phi'' + q^2 tilde_phi =
         rho_Sigma = q Sigma_par - Sigma_w', AND derives the exact bulk confining
         interface law -tilde_phi'/tilde_phi = q^2 / sqrt(q^2 + M_b^2) assuming
         the flux sheet Sigma^{MN} itself vanishes in the bulk |w| > H/2 (vs.
         bulk-Higgs -phi'/phi = sqrt(q^2 + M_b^2) from E_higgs).
    2. Two-branch reciprocal static Green function G_3C(q; w_1, w_0) (both
       w_1 <= w_0 and w_1 >= w_0 branches): proves exact reciprocity G_L(u, v) ==
       G_R(v, u), exact IR 4D Coulomb residue lim_{q->0} q^2 G_3C = 1/(H + 2/M_b)
       on BOTH branches (exact 4D 1/r to r = oo, zero 5D leakage, exact Q_L = Q_R
       universality, effective thickness H + 2/M_b), unconfined M_b -> 0 MUST-FAIL
       (1/(2q) -> 5D 1/r^2), and bulk-Higgs MUST-FAIL (finite massive static
       response: 0.75 at w=0 vs 0.63 at w=0.6, position-dependent screened
       response with zero 1/q^2 Coulomb pole).
    3. Live machine-precision real-space 3D Coulomb transform V_3C(r) vs.
       zero-cancellation Cauchy-contour spectral V_Higgs(r) MUST-FAIL (~1e-13
       relative accuracy across r = 0.2..30, cross-checked against direct Fourier
       quadrature at r = 1): transitions cleanly from short-range 5D 1/r^2
       (r = 0.2: V/V_5D = 1.015) through r = 5 (V/V_4D = 1.000097) to exact 4D
       1/r at r = 15, 30 (V_3C/V_4D = 1.000000, potential slope -1.000000), while
       Bulk-Higgs decays exponentially to V_Higgs(30)/V_4D = 7.237769e-14.
    4. Live nonlinear 1D-w bulk magnetic monopole condensate BVP (Newton banded
       solver, residual <= 1e-12, grid base vs fine on both symmetric & 25%
       asymmetric slabs, and three boxes L = 24, 30, 36) melted inside 1C slab
       of width H_s = 1, 2, 4, 6, 8:
       - Thin wall H_s = 1 MUST-FAIL gives massive photon m_gamma = 1.0864.
       - Thick slab H_s = 4, 6, 8 PASS suppresses phi_center as exp(-m_in H_s/2)
         (ratio 0.13538 vs e^-2 = 0.13534) and suppresses photon mass m_gamma via
         the Rayleigh law C_0 sqrt(m_in H_s) M_b exp(-m_in H_s/2) down to
         1.967e-3 (ratio 0.1534 vs sqrt(8/6) e^-2 = 0.1563, C_0 -> 0.733).
       - Full-grid flatness across ALL cells in central core |w| <= 1 and inner
         half-slab |w| <= 2: at H_s = 8 symmetric core dev = 5.25e-6, and under
         25% wall asymmetry core dev = 2.43e-4 (half-slab 3.71e-3, grid-verified).
       - Single transverse dual-photon bulk-subtracted trace dTr = +0.189312 is
         stable to 3.0e-11 across L = 24, 30, 36 (grid change 3.0e-3).
       - Order-of-magnitude physical benchmarks at M_b = 10 TeV: finite-H_s=8
         C_0(8) Rayleigh extrapolation to a Proca solar-wind benchmark gives
         m_in H_s >= 147.1 (naive log 142.8; mathematical Rayleigh floor for
         clipped phi >= 1e-12 is 2e-12, though double-precision stencil rounding
         loses resolution well before that floor — saved H_s = 8 mass 1.97e-3
         sits safely above it), and condensation-energy electric deconfinement
         benchmark carrying exact E_crit/M_b^2 = sqrt(2)/4 gives E_crit/E_S =
         4.10e+13 (assuming unit bulk-to-brane field normalization; no applied E
         in the BVP).
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import time
import warnings
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import scipy.integrate as spi
import scipy.linalg as sla
import scipy.optimize as spo
import scipy.special as spsp
import sympy as sp

SCRIPT_PATH = Path(__file__).resolve()
REPO_ROOT = SCRIPT_PATH.parents[3]
RESULTS_DIR = REPO_ROOT / "research" / "substructure_gates" / "results"
RESULTS_JSON = RESULTS_DIR / "probe28_3d_stage3_photon_confinement_origin_results.json"
STDOUT_TXT = RESULTS_DIR / "probe28_3d_stage3_photon_confinement_origin_stdout.txt"

PROBE_VERSION = "probe28_v4"

# Shared physical & Stage-2/3 reference constants (imported from Probes 26-27)
P28_C_GRAIN_1C = 16.0
P28_MPL_RED_GEV = 2.435e18
P28_LAM_GRAIN_OVER_MPL_SUB = math.sqrt(96.0 * (math.pi ** 2) / P28_C_GRAIN_1C)
P28_LAM_GRAIN_GEV = P28_LAM_GRAIN_OVER_MPL_SUB * P28_MPL_RED_GEV
P28_THICK_INV_H0_GEV = 1.0e4
P28_HBARC_GEV_M = 1.973269804e-16
P28_ALPHA_EM_INV = 137.035999084
P28_ALPHA_EM = 1.0 / P28_ALPHA_EM_INV
P28_E4 = math.sqrt(4.0 * math.pi * P28_ALPHA_EM)
P28_ME_GEV = 0.51099895e-3
P28_KPC_10_M = 10.0 * 3.085677581491367e19
P28_RYUTOV_MGAMMA_GEV = 1.0e-27  # 10^-18 eV solar-wind photon mass bound

# P28A parameters (3A-exact p=2 sech^4 vs 3A-floor MUST-FAIL)
P28A_P = 2
P28A_W0 = 1.0
P28A_L_BASE = 16.0
P28A_L_WIDE = 24.0
P28A_N_BASE = 800
P28A_N_FINE = 1200
P28A_Z_FLOOR = 0.05
P28A_DGP_L_BASE = 240.0
P28A_DGP_L_WIDE = 360.0
P28A_DGP_N_BASE = 1800
P28A_DGP_R_LIST = (10.0, 20.0, 40.0)
P28A_LAM_IG = 16.0

# P28B parameters (exact Stage-2/3 Geometry-3 bilayer fermion)
P28B_H0 = 2.0
P28B_DW = 0.20
P28B_M_BULK = 2.6
P28B_LAM = 16.0
P28B_L_LIST = (8.0, 12.0, 16.0)
P28B_DENSITY_BASE = 45
P28B_DENSITY_FINE = 55

# P28C parameters (5D dual-Meissner confining bulk)
P28C_H_STEP = 2.0
P28C_MB_STEP = 2.0
P28C_R_LIST = (0.2, 1.0, 5.0, 15.0, 30.0)
P28C_HS_SCAN = (1.0, 2.0, 4.0, 6.0, 8.0)
P28C_L_BVP_BASE = 24.0
P28C_L_BVP_MID = 30.0
P28C_L_BVP_WIDE = 36.0
P28C_N_BVP_BASE = 800
P28C_N_BVP_FINE = 1200
P28C_G_PORTAL = 8.0
P28C_MU_B2 = 4.0
P28C_LAM_PHI = 4.0
P28C_EDGE_W = 0.25
P28C_ASYM_TEST = 0.25
P28C_LAM_IG = 16.0
P28C_BVP_FLOOR = 1.0e-12


def _is_finite_real(val: Any) -> bool:
    if not isinstance(val, (int, float)) or isinstance(val, bool):
        return False
    try:
        fv = float(val)
    except (TypeError, ValueError, OverflowError):
        return False
    return math.isfinite(fv)


def _in_range(val: Any, lo: float, hi: float) -> bool:
    return _is_finite_real(val) and lo <= float(val) <= hi


def _is_bool(val: Any, expected: bool) -> bool:
    return isinstance(val, bool) and val is expected


def _safe_log_ratio(num: float, den: float) -> float | None:
    if not (math.isfinite(num) and math.isfinite(den) and num > 0.0 and den > 0.0):
        return None
    rat = num / den
    if not (math.isfinite(rat) and rat > 0.0):
        return None
    return math.log(rat)


def compute_script_sha256() -> str:
    return hashlib.sha256(SCRIPT_PATH.read_bytes()).hexdigest()


def _safe_sech_pow(x: np.ndarray | float, power: int) -> Any:
    """Overflow-free evaluation of sech(x)^power = (2 e^{-|x|} / (1 + e^{-2|x|}))^power."""
    ax = np.abs(x)
    s = 2.0 * np.exp(-ax) / (1.0 + np.exp(-2.0 * ax))
    return s ** power


def _schwinger_W(x: np.ndarray) -> np.ndarray:
    """Exact Schwinger proper-time induced-gravity weight W(x) = exp(-x) - x * E_1(x)."""
    arr = np.asarray(x, dtype=np.float64)
    out = np.ones_like(arr)
    mask = arr > 1.0e-14
    xm = arr[mask]
    out[mask] = np.exp(-xm) - xm * spsp.exp1(xm)
    return out


def _v_dgp_exact(r_val: float, z_b: float, z_fl: float) -> float:
    """Exact infinite-bulk DGP 3D real-space potential for G(k) = 1 / (z_b k^2 + 2 z_fl k)."""
    rc = z_b / (2.0 * z_fl)
    x = r_val / rc
    si_v, ci_v = spsp.sici(x)
    return float((1.0 / (2.0 * (math.pi ** 2) * z_b * r_val)) * (ci_v * math.sin(x) + (0.5 * math.pi - si_v) * math.cos(x)))


def _p28a_c_smooth_exact(z_fl: float = P28A_Z_FLOOR, p_pow: int = P28A_P, w0: float = P28A_W0) -> float:
    """Exact small-q matched DGP capacitance C_smooth = int_{-oo}^{oo} (Z(w) - f^2/Z(w)) dw."""
    def _ig(w_v: float) -> float:
        zv = z_fl + (1.0 - z_fl) * float(_safe_sech_pow(w_v / w0, 2 * p_pow))
        return zv - (z_fl * z_fl) / zv

    val, _ = spi.quad(_ig, -40.0 * w0, 40.0 * w0, epsabs=1.0e-14, epsrel=1.0e-13)
    return float(val)


def _solve_z_sl(
    l_dom: float,
    n_pts: int,
    z_func: Any,
    need_vecs: bool = True,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Cell-centered finite-volume SUSY Sturm-Liouville solver for -d_w(Z d_w f) = M^2 Z f
    on [-l_dom/2, +l_dom/2] with Neumann BC (exact discrete constant zero mode f_0 = const).
    """
    h = l_dom / float(n_pts)
    wc = -0.5 * l_dom + (np.arange(n_pts, dtype=np.float64) + 0.5) * h
    we = -0.5 * l_dom + np.arange(n_pts + 1, dtype=np.float64) * h
    zc = z_func(wc)
    ze = z_func(we)
    inv_h2 = 1.0 / (h * h)
    diag = np.zeros(n_pts, dtype=np.float64)
    diag[1:] += ze[1:-1] * inv_h2
    diag[:-1] += ze[1:-1] * inv_h2
    off = -ze[1:-1] * inv_h2
    inv_sq = 1.0 / np.sqrt(zc)
    d_sym = diag * inv_sq * inv_sq
    o_sym = off * inv_sq[:-1] * inv_sq[1:]
    if need_vecs:
        ev, vecs = sla.eigh_tridiagonal(d_sym, o_sym)
    else:
        ev = sla.eigh_tridiagonal(d_sym, o_sym, eigvals_only=True)
        vecs = np.zeros((0, 0), dtype=np.float64)
    if abs(float(ev[0])) > 1.0e-8 or float(ev[1]) <= 0.0:
        raise RuntimeError(f"Unexpected SL spectrum: ev0={ev[0]}, ev1={ev[1]}")
    return np.maximum(ev, 0.0), vecs, wc, zc


# =============================================================================
# MODULE P28A: CANDIDATE 3A ("NO BRANE, NO PHOTON": Z = sech^{2p}) VS 3A-FLOOR
# =============================================================================

def _compute_p28a_condensate_photon() -> Dict[str, Any]:
    # --- 1. Raw SymPy SUSY Poeschl-Teller Factorization for Z(w) = sech^{2p}(w/w0) ---
    w_s = sp.Symbol("w_s", real=True)
    p_s, w0_s = sp.symbols("p_s w0_s", positive=True)
    sqZ_s = sp.sech(w_s / w0_s) ** p_s
    s_fn = sp.simplify(sp.diff(sqZ_s, w_s) / sqZ_s)
    # Canonical psi = sqrt(Z) f: -(Z f')'/sqrt(Z) = -psi'' + (sqZ''/sqZ) psi -> V_A = s^2 + s', partner V_w = s^2 - s'
    V_A_sym = sp.simplify(sp.diff(sqZ_s, w_s, 2) / sqZ_s)
    V_A_target = (p_s ** 2 - p_s * (p_s + 1) * sp.sech(w_s / w0_s) ** 2) / (w0_s ** 2)
    V_w_sym = sp.simplify(s_fn ** 2 - sp.diff(s_fn, w_s))
    V_w_target = (p_s ** 2 - p_s * (p_s - 1) * sp.sech(w_s / w0_s) ** 2) / (w0_s ** 2)
    pt_va_exact = bool(sp.simplify(V_A_sym - V_A_target) == 0)
    pt_vw_exact = bool(sp.simplify(V_w_sym - V_w_target) == 0)
    p1_refl_exact = bool(sp.simplify(V_w_sym.subs(p_s, 1) - 1 / (w0_s ** 2)) == 0)
    # Non-tautological zero-mode checks: physical SL -(Z f_0')' = 0 on f_0 = 1 AND canonical -d_w^2 + V_A_target on sqZ_s!
    Z_s = sp.sech(w_s / w0_s) ** (2 * p_s)
    zero_mode_exact = bool(
        sp.simplify(-sp.diff(Z_s * sp.diff(sp.Integer(1), w_s), w_s)) == 0
        and sp.simplify(-sp.diff(sqZ_s, w_s, 2) + V_A_target * sqZ_s) == 0
    )
    psi1_p2 = sp.sech(w_s / w0_s) * sp.tanh(w_s / w0_s)
    p2_m1_exact = bool(
        sp.simplify(
            (-sp.diff(psi1_p2, w_s, 2) + V_A_sym.subs(p_s, P28A_P) * psi1_p2)
            - (3 / (w0_s ** 2)) * psi1_p2
        ) == 0
    )
    zb_p2_sym = sp.integrate(sp.sech(w_s / w0_s).rewrite(sp.exp) ** (2 * P28A_P), (w_s, -sp.oo, sp.oo))
    zb_p2_exact = bool(sp.simplify(zb_p2_sym - sp.Rational(4, 3) * w0_s) == 0)
    z_b_exact = float(zb_p2_sym.subs(w0_s, P28A_W0))
    m1_sq_exact = float((2 * P28A_P - 1) / (P28A_W0 ** 2))
    gap_sq_exact = float((P28A_P ** 2) / (P28A_W0 ** 2))

    # --- 2. Live 1D SL Spectrum (p=2, w0=1), Asymmetric Charge Universality, & 3D Coulomb Law ---
    def _solve_3a_exact_bundle(l_dom: float, n_pts: int) -> Dict[str, float]:
        h = l_dom / float(n_pts)
        wc = -0.5 * l_dom + (np.arange(n_pts, dtype=np.float64) + 0.5) * h
        sech2 = _safe_sech_pow(wc / P28A_W0, 2)
        va = (P28A_P ** 2 - P28A_P * (P28A_P + 1) * sech2) / (P28A_W0 ** 2)
        vw = (P28A_P ** 2 - P28A_P * (P28A_P - 1) * sech2) / (P28A_W0 ** 2)
        inv_h2 = 1.0 / (h * h)
        evA, vecsA, _, zc = _solve_z_sl(
            l_dom, n_pts, lambda x: _safe_sech_pow(x / P28A_W0, 2 * P28A_P), need_vecs=True
        )
        # Asymmetric normalized Gaussian fermion profiles at w_L = -0.6 w0 and w_R = +0.3 w0
        rho_L = np.exp(-0.5 * ((wc + 0.6 * P28A_W0) / (0.15 * P28A_W0)) ** 2)
        rho_L /= float(np.sum(rho_L) * h)
        rho_R = np.exp(-0.5 * ((wc - 0.3 * P28A_W0) / (0.15 * P28A_W0)) ** 2)
        rho_R /= float(np.sum(rho_R) * h)
        inv_sqzh = 1.0 / np.sqrt(zc * h)
        gL = (rho_L * h * inv_sqzh) @ vecsA
        gR = (rho_R * h * inv_sqzh) @ vecsA
        q_ratio_lr = float(abs(gL[0]) / abs(gR[0]))
        g0_sq = float(gL[0] ** 2)
        # Live real-space 3D Coulomb potential V(r) = (1/(4 pi r)) sum gL_n^2 exp(-M_n r)
        # Note: evA[0] = 0 algebraically for Neumann SL; clamp tiny O(1e-13) roundoff on L=24 only for reporting?
        # Keep raw evA[0] in the sum to expose finite-precision roundoff honestly (v_r10 shifts by ~6.7e-6 on L=24).
        m_n = np.sqrt(evA)
        v_r10 = float(np.sum((gL ** 2) * np.exp(-m_n * 10.0)) / (4.0 * math.pi * 10.0))
        f_r10 = float(np.sum((gL ** 2) * (1.0 + m_n * 10.0) * np.exp(-m_n * 10.0)) / (4.0 * math.pi * 100.0))
        f_r20 = float(np.sum((gL ** 2) * (1.0 + m_n * 20.0) * np.exp(-m_n * 20.0)) / (4.0 * math.pi * 400.0))
        p_force_10_20 = math.log(f_r20 / f_r10) / math.log(20.0 / 10.0)
        v4_r10 = 1.0 / (4.0 * math.pi * z_b_exact * 10.0)

        # Probe 27 bulk-subtracted induced gravity check on canonical Poeschl-Teller operators
        # (gapless bulk V0=0 MUST-FAIL vs matched gapped bulk V0=p^2/w0^2 PASS).
        # Note: transforming Neumann f'=0 via psi=sqrt(Z)*f yields an order-one Robin BC psi'/psi = -2 tanh(w)
        # at w = +-L/2; here canonical Neumann is applied identically to both H_A and its matched bulk reference H_0,
        # which converges to the infinite-line reflectionless phase-shift trace (-1.3524 at Lam=16).
        d_dir = np.full(n_pts, 2.0 * inv_h2, dtype=np.float64)
        o_dir = np.full(n_pts - 1, -inv_h2, dtype=np.float64)
        d_neu = np.full(n_pts, 2.0 * inv_h2, dtype=np.float64)
        d_neu[0] = inv_h2
        d_neu[-1] = inv_h2
        evA_can = np.maximum(sla.eigh_tridiagonal(d_neu + va, o_dir, eigvals_only=True), 0.0)
        evw_can = np.maximum(sla.eigh_tridiagonal(d_dir + vw, o_dir, eigvals_only=True), 0.0)
        ev0_gapless_A = np.maximum(sla.eigh_tridiagonal(d_neu, o_dir, eigvals_only=True), 0.0)
        ev0_gapless_w = np.maximum(sla.eigh_tridiagonal(d_dir, o_dir, eigvals_only=True), 0.0)
        ev0_gapped_A = np.maximum(sla.eigh_tridiagonal(d_neu + gap_sq_exact, o_dir, eigvals_only=True), 0.0)
        ev0_gapped_w = np.maximum(sla.eigh_tridiagonal(d_dir + gap_sq_exact, o_dir, eigvals_only=True), 0.0)
        lam2 = P28A_LAM_IG ** 2
        dc_vs_gapless = float(
            -4.0 * (np.sum(_schwinger_W(evA_can / lam2)) - np.sum(_schwinger_W(ev0_gapless_A / lam2)))
            + (np.sum(_schwinger_W(evw_can / lam2)) - np.sum(_schwinger_W(ev0_gapless_w / lam2)))
        )
        dc_vs_gapped = float(
            -4.0 * (np.sum(_schwinger_W(evA_can / lam2)) - np.sum(_schwinger_W(ev0_gapped_A / lam2)))
            + (np.sum(_schwinger_W(evw_can / lam2)) - np.sum(_schwinger_W(ev0_gapped_w / lam2)))
        )
        return {
            "ev0": float(evA[0]),
            "ev1": float(evA[1]),
            "ev2_cont": float(evA[2]),
            "q_ratio_lr": q_ratio_lr,
            "g0_sq": g0_sq,
            "v_r10_over_v4d": float(v_r10 / v4_r10),
            "p_force_10_20": float(p_force_10_20),
            "dc_ig_vs_gapless_mustfail": dc_vs_gapless,
            "dc_ig_vs_gapped_pass": dc_vs_gapped,
        }

    ex_base = _solve_3a_exact_bundle(P28A_L_BASE, P28A_N_BASE)
    ex_fine = _solve_3a_exact_bundle(P28A_L_BASE, P28A_N_FINE)
    n_wide_3a = int(round(P28A_N_BASE * (P28A_L_WIDE / P28A_L_BASE)))
    ex_wide = _solve_3a_exact_bundle(P28A_L_WIDE, n_wide_3a)

    ev1_grid_conv = abs(ex_base["ev1"] - ex_fine["ev1"]) / ex_base["ev1"]
    ev1_box_conv = abs(ex_base["ev1"] - ex_wide["ev1"]) / ex_base["ev1"]
    ig_gapped_grid_conv = abs(ex_base["dc_ig_vs_gapped_pass"] - ex_fine["dc_ig_vs_gapped_pass"]) / abs(ex_base["dc_ig_vs_gapped_pass"])
    ig_gapped_box_conv = abs(ex_base["dc_ig_vs_gapped_pass"] - ex_wide["dc_ig_vs_gapped_pass"]) / abs(ex_base["dc_ig_vs_gapped_pass"])
    ig_gapless_box_ratio = ex_wide["dc_ig_vs_gapless_mustfail"] / ex_base["dc_ig_vs_gapless_mustfail"]

    # --- 3. 3A-floor MUST-FAIL: Matched Smooth-Profile DGP vs Live Multi-Radius KK Sum ---
    # Exact small-q matched capacitance for Z(w) = f + (1-f) sech^{2p}(w/w0) is C_sm = int (Z - f^2/Z) dw!
    c_smooth = _p28a_c_smooth_exact(P28A_Z_FLOOR, P28A_P, P28A_W0)
    rc_thin = z_b_exact / (2.0 * P28A_Z_FLOOR)
    rc_smooth = c_smooth / (2.0 * P28A_Z_FLOOR)
    # Infinite-bulk DGP asymptotic slopes using matched C_smooth (a finite Neumann box returns to 1/r for r >> L)
    r_4d_a, r_4d_b = 0.05 * rc_smooth, 0.10 * rc_smooth
    r_5d_a, r_5d_b = 10.0 * rc_smooth, 20.0 * rc_smooth
    v_dgp_4a, v_dgp_4b = _v_dgp_exact(r_4d_a, c_smooth, P28A_Z_FLOOR), _v_dgp_exact(r_4d_b, c_smooth, P28A_Z_FLOOR)
    v_dgp_5a, v_dgp_5b = _v_dgp_exact(r_5d_a, c_smooth, P28A_Z_FLOOR), _v_dgp_exact(r_5d_b, c_smooth, P28A_Z_FLOOR)
    p_pot_4d_dgp = math.log(v_dgp_4b / v_dgp_4a) / math.log(r_4d_b / r_4d_a)
    p_pot_5d_dgp = math.log(v_dgp_5b / v_dgp_5a) / math.log(r_5d_b / r_5d_a)

    # Live multi-radius discrete SL KK sum (midpoint point source) on L = 240 & L = 360
    def _solve_3a_floor_kk_scan(l_dom: float, n_pts: int, r_list: Tuple[float, ...]) -> Dict[float, float]:
        h = l_dom / float(n_pts)
        evf, vecsf, _, zc = _solve_z_sl(
            l_dom,
            n_pts,
            lambda x: P28A_Z_FLOOR + (1.0 - P28A_Z_FLOOR) * _safe_sech_pow(x / P28A_W0, 2 * P28A_P),
            need_vecs=True,
        )
        # Symmetric midpoint point-like source across the two central cells bracketing w = 0
        mid = n_pts // 2
        g0_vec = 0.5 * (
            vecsf[mid - 1, :] / math.sqrt(float(zc[mid - 1]) * h)
            + vecsf[mid, :] / math.sqrt(float(zc[mid]) * h)
        )
        mn = np.sqrt(evf)
        return {
            rv: float(np.sum((g0_vec ** 2) * np.exp(-mn * rv)) / (4.0 * math.pi * rv))
            for rv in r_list
        }

    kk_l240 = _solve_3a_floor_kk_scan(P28A_DGP_L_BASE, P28A_DGP_N_BASE, P28A_DGP_R_LIST)
    kk_l360 = _solve_3a_floor_kk_scan(P28A_DGP_L_WIDE, int(round(P28A_DGP_N_BASE * 1.5)), P28A_DGP_R_LIST)
    kk_scan: Dict[str, Dict[str, float]] = {}
    for rv in P28A_DGP_R_LIST:
        v_sm = _v_dgp_exact(rv, c_smooth, P28A_Z_FLOOR)
        v_4r = 1.0 / (4.0 * math.pi * c_smooth * rv)
        kk_scan[f"r_{rv:.1f}"] = {
            "r": float(rv),
            "v_kk_l240": kk_l240[rv],
            "v_kk_l360": kk_l360[rv],
            "v_dgp_smooth": v_sm,
            "v_4d_ref": v_4r,
            "kk_l360_vs_dgp_rel_err": float(abs(kk_l360[rv] - v_sm) / v_sm),
            "leakage_v_over_v4d": float(kk_l360[rv] / v_4r),
        }
    p_kk_20_40 = math.log(kk_l360[40.0] / kk_l360[20.0]) / math.log(40.0 / 20.0)
    p_dgp_20_40 = math.log(
        _v_dgp_exact(40.0, c_smooth, P28A_Z_FLOOR) / _v_dgp_exact(20.0, c_smooth, P28A_Z_FLOOR)
    ) / math.log(40.0 / 20.0)

    # Conditional galactic bound on constant Z_bulk / Z_0 requiring r_c >= 10 kpc at H_eff = hbar c / (10 TeV)
    h_eff_10tev_m = P28_HBARC_GEV_M / P28_THICK_INV_H0_GEV
    z_bulk_galactic_max = h_eff_10tev_m / (2.0 * P28_KPC_10_M)

    # --- 4. Strong-Coupling Wall (Explicit 5D Scale mu*w0) & Live High-B Melting BVP ---
    # Dimensionless 5D effective coupling at scale mu: g_eff(mu, w) = e_4 * sqrt(Z_b * mu / Z(w))
    # = e_4 * sqrt((4/3) * (mu w0)) * cosh^2(w/w0) hits 4 pi at:
    w_sc_mu1 = math.acosh(math.sqrt((4.0 * math.pi) / (P28_E4 * math.sqrt(z_b_exact * 1.0 / P28A_W0))))
    g_eff_at_wsc_mu1 = P28_E4 * math.sqrt(z_b_exact * 1.0 / P28A_W0) * (math.cosh(w_sc_mu1) ** 2)
    w_sc_mu4 = math.acosh(math.sqrt((4.0 * math.pi) / (P28_E4 * math.sqrt(z_b_exact * 4.0 / P28A_W0))))

    # Live 1D nonlinear condensate profile in a separate imposed confining slab well (|w|<4):
    #   L = -(1/2)(v')^2 - (1/2) m^2(w) v^2 - (1/4) v^4 - (1/2) v^2 (B^2 - E^2)
    # Finite-well critical field B_crit_well = sqrt(-lam_min(-d_w^2 + 1 - 2 env)) < 1.0 (homogeneous),
    # checked on both N=400 and N=800 grids to quantify discretization convergence.
    def _finite_well_bcrit(n_m: int, l_m: float = 20.0) -> float:
        hm = l_m / float(n_m)
        wcm = -0.5 * l_m + (np.arange(n_m, dtype=np.float64) + 0.5) * hm
        envm = 0.5 * (np.tanh((wcm + 4.0) / 0.3) - np.tanh((wcm - 4.0) / 0.3))
        dm = np.full(n_m, 2.0 / (hm * hm), dtype=np.float64) + (1.0 - 2.0 * envm)
        dm[0] -= 1.0 / (hm * hm)
        dm[-1] -= 1.0 / (hm * hm)
        evm = sla.eigh_tridiagonal(dm, np.full(n_m - 1, -1.0 / (hm * hm), dtype=np.float64), eigvals_only=True)
        return float(math.sqrt(-float(evm[0])))

    n_melt, l_melt = 400, 20.0
    h_melt = l_melt / float(n_melt)
    wc_melt = -0.5 * l_melt + (np.arange(n_melt, dtype=np.float64) + 0.5) * h_melt
    env_melt = 0.5 * (np.tanh((wc_melt + 4.0) / 0.3) - np.tanh((wc_melt - 4.0) / 0.3))
    b_crit_well = _finite_well_bcrit(n_melt, l_melt)
    b_crit_well_fine = _finite_well_bcrit(2 * n_melt, l_melt)

    def _solve_3a_melting_bvp(b_val: float, e_val: float) -> Tuple[float, float]:
        m2_w = (1.0 - 2.0 * env_melt) + (b_val ** 2 - e_val ** 2)
        v = np.maximum(env_melt, 1.0e-3)
        f_res = np.ones_like(v)
        for _ in range(50):
            lap = np.zeros_like(v)
            lap[1:-1] = (v[2:] - 2.0 * v[1:-1] + v[:-2]) / (h_melt * h_melt)
            lap[0] = (v[1] - v[0]) / (h_melt * h_melt)
            lap[-1] = (v[-2] - v[-1]) / (h_melt * h_melt)
            f_res = -lap + m2_w * v + (v ** 3)
            if float(np.linalg.norm(f_res, np.inf)) < 1.0e-12:
                break
            dj = np.full(n_melt, 2.0 / (h_melt * h_melt), dtype=np.float64) + m2_w + 3.0 * (v ** 2)
            dj[0] = 1.0 / (h_melt * h_melt) + m2_w[0] + 3.0 * (v[0] ** 2)
            dj[-1] = 1.0 / (h_melt * h_melt) + m2_w[-1] + 3.0 * (v[-1] ** 2)
            oj = np.full(n_melt - 1, -1.0 / (h_melt * h_melt), dtype=np.float64)
            ab = np.zeros((3, n_melt), dtype=np.float64)
            ab[0, 1:] = oj
            ab[1, :] = dj
            ab[2, :-1] = oj
            v += sla.solve_banded((1, 1), ab, -f_res)
            v = np.maximum(v, 0.0)
        return float(v[n_melt // 2]), float(np.linalg.norm(f_res, np.inf))

    v_b0, res_b0 = _solve_3a_melting_bvp(0.0, 0.0)
    v_b05, res_b05 = _solve_3a_melting_bvp(0.5, 0.0)
    v_b12, res_b12 = _solve_3a_melting_bvp(1.2, 0.0)
    v_e05, res_e05 = _solve_3a_melting_bvp(0.0, 0.5)

    return {
        "sympy_poeschl_teller": {
            "v_a_exact": pt_va_exact,
            "v_w_exact": pt_vw_exact,
            "p1_reflectionless_exact": p1_refl_exact,
            "zero_mode_exact": zero_mode_exact,
            "p2_m1_sq_eq_3_exact": p2_m1_exact,
            "z_b_p2_eq_4_over_3_exact": zb_p2_exact,
        },
        "exact_3a_base": ex_base,
        "exact_3a_fine": ex_fine,
        "exact_3a_wide": ex_wide,
        "ev1_grid_conv_rel": float(ev1_grid_conv),
        "ev1_box_conv_rel": float(ev1_box_conv),
        "ig_gapped_grid_conv_rel": float(ig_gapped_grid_conv),
        "ig_gapped_box_conv_rel": float(ig_gapped_box_conv),
        "ig_gapless_wide_over_base_ratio": float(ig_gapless_box_ratio),
        "floor_mustfail_dgp": {
            "z_floor": float(P28A_Z_FLOOR),
            "c_smooth_exact": float(c_smooth),
            "r_c_thin_brane": float(rc_thin),
            "r_c_smooth_matched": float(rc_smooth),
            "p_pot_4d_dgp_asymp": float(p_pot_4d_dgp),
            "p_pot_5d_dgp_asymp": float(p_pot_5d_dgp),
            "p_pot_kk_l360_20_40": float(p_kk_20_40),
            "p_pot_dgp_smooth_20_40": float(p_dgp_20_40),
            "kk_scan": kk_scan,
            "galactic_10kpc_zbulk_upper_bound_10tev": float(z_bulk_galactic_max),
        },
        "hardware_stress_3a": {
            "w_sc_mu_w0_1": float(w_sc_mu1),
            "g_eff_at_w_sc_mu1": float(g_eff_at_wsc_mu1),
            "w_sc_mu_w0_4": float(w_sc_mu4),
            "b_crit_finite_well_n400": b_crit_well,
            "b_crit_finite_well_n800": b_crit_well_fine,
            "b0_v_peak": v_b0,
            "b0_resid": res_b0,
            "b05_v_peak": v_b05,
            "b05_resid": res_b05,
            "b12_melted_v_peak": v_b12,
            "b12_resid": res_b12,
            "e05_enhanced_v_peak": v_e05,
            "e05_resid": res_e05,
        },
    }


def _check_p28a(a: Dict[str, Any]) -> bool:
    exp_top = {
        "sympy_poeschl_teller", "exact_3a_base", "exact_3a_fine", "exact_3a_wide",
        "ev1_grid_conv_rel", "ev1_box_conv_rel", "ig_gapped_grid_conv_rel", "ig_gapped_box_conv_rel",
        "ig_gapless_wide_over_base_ratio", "floor_mustfail_dgp", "hardware_stress_3a", "passed",
    }
    if not isinstance(a, dict) or set(a.keys()) != exp_top:
        return False
    sy, eb, ef, ew, fl, hs = (
        a["sympy_poeschl_teller"], a["exact_3a_base"], a["exact_3a_fine"],
        a["exact_3a_wide"], a["floor_mustfail_dgp"], a["hardware_stress_3a"],
    )
    if not all(isinstance(x, dict) for x in (sy, eb, ef, ew, fl, hs)):
        return False

    exp_sy = {"v_a_exact", "v_w_exact", "p1_reflectionless_exact", "zero_mode_exact", "p2_m1_sq_eq_3_exact", "z_b_p2_eq_4_over_3_exact"}
    if set(sy.keys()) != exp_sy or not all(_is_bool(sy[k], True) for k in exp_sy):
        return False

    m1_sq_exp = float((2 * P28A_P - 1) / (P28A_W0 ** 2))
    gap_sq_exp = float((P28A_P ** 2) / (P28A_W0 ** 2))
    zb_ex = (4.0 / 3.0) * P28A_W0
    exp_ex = {"ev0", "ev1", "ev2_cont", "q_ratio_lr", "g0_sq", "v_r10_over_v4d", "p_force_10_20", "dc_ig_vs_gapless_mustfail", "dc_ig_vs_gapped_pass"}
    for d_ex in (eb, ef, ew):
        if set(d_ex.keys()) != exp_ex or not all(_is_finite_real(d_ex[k]) for k in exp_ex):
            return False
        v_zero_lb = float(d_ex["g0_sq"]) * zb_ex * math.exp(-math.sqrt(max(float(d_ex["ev0"]), 0.0)) * 10.0)
        if not (_in_range(d_ex["ev0"], 0.0, 1.0e-8)
                and _in_range(d_ex["ev1"], m1_sq_exp - 0.01, m1_sq_exp + 0.01)
                and _in_range(d_ex["ev2_cont"], gap_sq_exp - 0.01, gap_sq_exp + 0.10)
                and abs(float(d_ex["q_ratio_lr"]) - 1.0) < 1.0e-10
                and abs(float(d_ex["g0_sq"]) - 1.0 / zb_ex) < 1.0e-4
                and _in_range(d_ex["v_r10_over_v4d"], v_zero_lb - 1.0e-12, 1.0 + 1.0e-4)
                and _in_range(d_ex["p_force_10_20"], -2.0 - 1.0e-4, -2.0 + 1.0e-12)
                and _in_range(d_ex["dc_ig_vs_gapless_mustfail"], 3.0, 15.0)
                and _in_range(d_ex["dc_ig_vs_gapped_pass"], -2.0, -0.8)):
            return False

    err_b = abs(float(eb["ev1"]) - m1_sq_exp)
    err_f = abs(float(ef["ev1"]) - m1_sq_exp)
    if err_f <= 0.0 or not (1.8 <= err_b / err_f <= 3.0):
        return False
    ev1_g_rec = abs(float(eb["ev1"]) - float(ef["ev1"])) / float(eb["ev1"])
    ev1_b_rec = abs(float(eb["ev1"]) - float(ew["ev1"])) / float(eb["ev1"])
    ig_g_rec = abs(float(eb["dc_ig_vs_gapped_pass"]) - float(ef["dc_ig_vs_gapped_pass"])) / abs(float(eb["dc_ig_vs_gapped_pass"]))
    ig_b_rec = abs(float(eb["dc_ig_vs_gapped_pass"]) - float(ew["dc_ig_vs_gapped_pass"])) / abs(float(eb["dc_ig_vs_gapped_pass"]))
    ig_gl_rec = float(ew["dc_ig_vs_gapless_mustfail"]) / float(eb["dc_ig_vs_gapless_mustfail"])
    if not (_in_range(a["ev1_grid_conv_rel"], 0.0, 1.0e-3)
            and abs(float(a["ev1_grid_conv_rel"]) - ev1_g_rec) < 1.0e-12
            and _in_range(a["ev1_box_conv_rel"], 0.0, 1.0e-4)
            and abs(float(a["ev1_box_conv_rel"]) - ev1_b_rec) < 1.0e-12
            and _in_range(a["ig_gapped_grid_conv_rel"], 0.0, 1.0e-2)
            and abs(float(a["ig_gapped_grid_conv_rel"]) - ig_g_rec) < 1.0e-12
            and _in_range(a["ig_gapped_box_conv_rel"], 0.0, 1.0e-4)
            and abs(float(a["ig_gapped_box_conv_rel"]) - ig_b_rec) < 1.0e-12
            and _in_range(a["ig_gapless_wide_over_base_ratio"], 1.4, 2.0)
            and abs(float(a["ig_gapless_wide_over_base_ratio"]) - ig_gl_rec) < 1.0e-12):
        return False

    # Floor MUST-FAIL matched smooth-profile DGP & live multi-radius KK checks
    exp_fl = {
        "z_floor", "c_smooth_exact", "r_c_thin_brane", "r_c_smooth_matched",
        "p_pot_4d_dgp_asymp", "p_pot_5d_dgp_asymp",
        "p_pot_kk_l360_20_40", "p_pot_dgp_smooth_20_40",
        "kk_scan", "galactic_10kpc_zbulk_upper_bound_10tev",
    }
    if set(fl.keys()) != exp_fl or not isinstance(fl["kk_scan"], dict):
        return False
    if not all(_is_finite_real(fl[k]) for k in exp_fl if k != "kk_scan"):
        return False
    c_sm_exp = _p28a_c_smooth_exact(P28A_Z_FLOOR, P28A_P, P28A_W0)
    rc_thin_exp = zb_ex / (2.0 * P28A_Z_FLOOR)
    rc_sm_exp = c_sm_exp / (2.0 * P28A_Z_FLOOR)
    gal_exp = (P28_HBARC_GEV_M / P28_THICK_INV_H0_GEV) / (2.0 * P28_KPC_10_M)
    p_dgp_20_40_exp = math.log(
        _v_dgp_exact(40.0, c_sm_exp, P28A_Z_FLOOR) / _v_dgp_exact(20.0, c_sm_exp, P28A_Z_FLOOR)
    ) / math.log(2.0)

    kks = fl["kk_scan"]
    exp_rk = {f"r_{rv:.1f}" for rv in P28A_DGP_R_LIST}
    exp_krow = {"r", "v_kk_l240", "v_kk_l360", "v_dgp_smooth", "v_4d_ref", "kk_l360_vs_dgp_rel_err", "leakage_v_over_v4d"}
    if set(kks.keys()) != exp_rk:
        return False
    prev_v360: float | None = None
    prev_leak: float | None = None
    for rv in P28A_DGP_R_LIST:
        row = kks[f"r_{rv:.1f}"]
        if not isinstance(row, dict) or set(row.keys()) != exp_krow or not all(_is_finite_real(row[k]) for k in exp_krow):
            return False
        vsm_e = _v_dgp_exact(rv, c_sm_exp, P28A_Z_FLOOR)
        v4_e = 1.0 / (4.0 * math.pi * c_sm_exp * rv)
        rel_e = abs(float(row["v_kk_l360"]) - vsm_e) / vsm_e
        lk_e = float(row["v_kk_l360"]) / v4_e
        if not (abs(float(row["r"]) - rv) < 1.0e-12
                and _in_range(row["v_kk_l240"], 0.8 * vsm_e, 1.3 * vsm_e)
                and _in_range(row["v_kk_l360"], 0.8 * vsm_e, 1.2 * vsm_e)
                and abs(float(row["v_kk_l360"]) - vsm_e) < abs(float(row["v_kk_l240"]) - vsm_e)
                and abs(float(row["v_dgp_smooth"]) - vsm_e) / vsm_e < 1.0e-12
                and abs(float(row["v_4d_ref"]) - v4_e) / v4_e < 1.0e-12
                and _in_range(row["kk_l360_vs_dgp_rel_err"], 0.0, 0.06)
                and abs(float(row["kk_l360_vs_dgp_rel_err"]) - rel_e) < 1.0e-12
                and _in_range(row["leakage_v_over_v4d"], 0.05, 0.70)
                and abs(float(row["leakage_v_over_v4d"]) - lk_e) < 1.0e-12):
            return False
        if prev_v360 is not None and not (float(row["v_kk_l360"]) < prev_v360 and float(row["leakage_v_over_v4d"]) < prev_leak):
            return False
        prev_v360 = float(row["v_kk_l360"])
        prev_leak = float(row["leakage_v_over_v4d"])

    lr_kk = _safe_log_ratio(float(kks["r_40.0"]["v_kk_l360"]), float(kks["r_20.0"]["v_kk_l360"]))
    if lr_kk is None:
        return False
    p_kk_rec = lr_kk / math.log(2.0)
    p4d_asym_exp = math.log(
        _v_dgp_exact(0.10 * rc_sm_exp, c_sm_exp, P28A_Z_FLOOR) / _v_dgp_exact(0.05 * rc_sm_exp, c_sm_exp, P28A_Z_FLOOR)
    ) / math.log(2.0)
    p5d_asym_exp = math.log(
        _v_dgp_exact(20.0 * rc_sm_exp, c_sm_exp, P28A_Z_FLOOR) / _v_dgp_exact(10.0 * rc_sm_exp, c_sm_exp, P28A_Z_FLOOR)
    ) / math.log(2.0)
    if not (abs(float(fl["z_floor"]) - P28A_Z_FLOOR) < 1.0e-12
            and abs(float(fl["c_smooth_exact"]) - c_sm_exp) < 1.0e-12
            and abs(float(fl["r_c_thin_brane"]) - rc_thin_exp) < 1.0e-12
            and abs(float(fl["r_c_smooth_matched"]) - rc_sm_exp) < 1.0e-12
            and -2.0 < float(fl["p_pot_4d_dgp_asymp"]) < -1.0
            and abs(float(fl["p_pot_4d_dgp_asymp"]) - p4d_asym_exp) < 1.0e-12
            and -2.0 < float(fl["p_pot_5d_dgp_asymp"]) < -1.0
            and abs(float(fl["p_pot_5d_dgp_asymp"]) - p5d_asym_exp) < 1.0e-12
            and _in_range(fl["p_pot_kk_l360_20_40"], -1.85, -1.50)
            and abs(float(fl["p_pot_kk_l360_20_40"]) - p_kk_rec) < 1.0e-12
            and abs(float(fl["p_pot_dgp_smooth_20_40"]) - p_dgp_20_40_exp) < 1.0e-12
            and abs(float(fl["galactic_10kpc_zbulk_upper_bound_10tev"]) - gal_exp) / gal_exp < 1.0e-12):
        return False

    # Strong-coupling & high-B melting checks (discrete max principle bounds peaks by 1, sqrt(0.75), sqrt(1.25)!)
    exp_hs = {
        "w_sc_mu_w0_1", "g_eff_at_w_sc_mu1", "w_sc_mu_w0_4",
        "b_crit_finite_well_n400", "b_crit_finite_well_n800",
        "b0_v_peak", "b0_resid", "b05_v_peak", "b05_resid",
        "b12_melted_v_peak", "b12_resid", "e05_enhanced_v_peak", "e05_resid",
    }
    if set(hs.keys()) != exp_hs or not all(_is_finite_real(hs[k]) for k in exp_hs):
        return False
    wsc1_exp = math.acosh(math.sqrt((4.0 * math.pi) / (P28_E4 * math.sqrt(zb_ex / P28A_W0))))
    wsc4_exp = math.acosh(math.sqrt((4.0 * math.pi) / (P28_E4 * math.sqrt(4.0 * zb_ex / P28A_W0))))
    if not (abs(float(hs["w_sc_mu_w0_1"]) - wsc1_exp) < 1.0e-12
            and abs(float(hs["g_eff_at_w_sc_mu1"]) - 4.0 * math.pi) < 1.0e-10
            and abs(float(hs["w_sc_mu_w0_4"]) - wsc4_exp) < 1.0e-12
            and _in_range(hs["b_crit_finite_well_n400"], 0.90, 0.98)
            and _in_range(hs["b_crit_finite_well_n800"], 0.90, 0.98)
            and abs(float(hs["b_crit_finite_well_n400"]) - float(hs["b_crit_finite_well_n800"])) < 1.0e-4
            and _in_range(hs["b0_v_peak"], 0.98, 1.0)
            and _in_range(hs["b05_v_peak"], 0.84, math.sqrt(0.75))
            and _in_range(hs["b12_melted_v_peak"], 0.0, 1.0e-10)
            and _in_range(hs["e05_enhanced_v_peak"], 1.10, math.sqrt(1.25))
            and all(_in_range(hs[rk], 0.0, 1.0e-10) for rk in ("b0_resid", "b05_resid", "b12_resid", "e05_resid"))):
        return False
    return True


def run_p28a() -> Dict[str, Any]:
    res = _compute_p28a_condensate_photon()
    res["passed"] = False
    res["passed"] = _check_p28a(res)
    return res


# =============================================================================
# MODULE P28B: CANDIDATE 3B (PURE 1-LOOP INDUCED QED FROM 5D CHARGED FERMIONS)
# =============================================================================

def _z_bulk_5d_1loop_exact(lam_v: float, m_b: float) -> float:
    """Exact 5D continuum Schwinger bulk vacuum polarization Z_bulk = (1/(12 pi^2)) int (ds/s) e^(-s M^2)/sqrt(4 pi s)."""
    val, _ = spi.quad(
        lambda u: math.exp(-u * ((m_b / lam_v) ** 2)) / (u * math.sqrt(4.0 * math.pi * u)),
        1.0, np.inf, epsabs=1.0e-13, epsrel=1.0e-13,
    )
    return float((lam_v / (12.0 * (math.pi ** 2))) * val)


def _solve_geo3_dirac_spectrum(l_dom: float, n_odd: int, m_bulk: float = P28B_M_BULK) -> Tuple[np.ndarray, float]:
    """
    Exact odd-grid spectral SUSY 5D Dirac bilayer operator A = d_w + M(w) on [-L/2, L/2]
    matching Probes 24-27. Returns positive/non-negative squared Dirac masses M_n^2 and lightest mass m_0.
    """
    w = np.linspace(-0.5 * l_dom, 0.5 * l_dom, n_odd, endpoint=False)
    k = 2.0 * math.pi * np.fft.fftfreq(n_odd, d=l_dom / float(n_odd))
    f_mat = np.fft.fft(np.eye(n_odd))
    dw = np.real(np.fft.ifft((1j * k)[:, None] * f_mat, axis=0))
    m_prof = m_bulk * (
        1.0 - np.tanh((w + 0.5 * P28B_H0) / P28B_DW) + np.tanh((w - 0.5 * P28B_H0) / P28B_DW)
    )
    a_op = dw + np.diag(m_prof)
    ev_p = np.maximum(sla.eigvalsh(a_op.T @ a_op), 0.0)
    ev_m = np.maximum(sla.eigvalsh(a_op @ a_op.T), 0.0)
    # Algebraic numerical consistency guard for A^T A vs A A^T singular-value pairing (not an operator test)
    if float(np.max(np.abs(ev_p - ev_m))) > 1.0e-8:
        raise RuntimeError("Numerical matrix pairing mismatch between A^T A and A A^T")
    return ev_p, float(math.sqrt(float(ev_p[0])))


def _compute_p28b_induced_qed() -> Dict[str, Any]:
    lam2 = P28B_LAM ** 2
    z_bulk_exact = _z_bulk_5d_1loop_exact(P28B_LAM, P28B_M_BULK)

    def _inv_e2_sum(ev_sq: np.ndarray) -> float:
        return float(np.sum(spsp.exp1(np.maximum(ev_sq, 1.0e-30) / lam2)) / (12.0 * (math.pi ** 2)))

    box_scan: Dict[str, Dict[str, float]] = {}
    for l_dom in P28B_L_LIST:
        n_odd = int(round(P28B_DENSITY_BASE * l_dom)) | 1
        ev_slab, m0 = _solve_geo3_dirac_spectrum(l_dom, n_odd)
        # Exact uniform bulk reference on same odd periodic grid (k_n^2 + M_bulk^2)
        k_u = 2.0 * math.pi * np.fft.fftfreq(n_odd, d=l_dom / float(n_odd))
        ev_unif = (k_u ** 2) + (P28B_M_BULK ** 2)
        inv_e2_tot = _inv_e2_sum(ev_slab)
        inv_e2_unif = _inv_e2_sum(ev_unif)
        bulk_dens_meas = inv_e2_unif / l_dom
        brane_excess = inv_e2_tot - inv_e2_unif
        zero_mode_only = float(spsp.exp1((m0 ** 2) / lam2) / (12.0 * (math.pi ** 2)))
        box_scan[f"L_{l_dom:.1f}"] = {
            "L": float(l_dom),
            "n_odd": int(n_odd),
            "m0": m0,
            "inv_e2_total": inv_e2_tot,
            "inv_e2_uniform_bulk": inv_e2_unif,
            "bulk_density_measured": bulk_dens_meas,
            "bulk_density_rel_err": float(abs(bulk_dens_meas - z_bulk_exact) / z_bulk_exact),
            "brane_excess_inv_e2": brane_excess,
            "zero_mode_only_inv_e2": zero_mode_only,
        }

    # Fine-grid check at L = 12
    n_fine_12 = int(round(P28B_DENSITY_FINE * 12.0)) | 1
    ev_f12, _ = _solve_geo3_dirac_spectrum(12.0, n_fine_12)
    k_f12 = 2.0 * math.pi * np.fft.fftfreq(n_fine_12, d=12.0 / float(n_fine_12))
    d_brane_fine = _inv_e2_sum(ev_f12) - _inv_e2_sum((k_f12 ** 2) + (P28B_M_BULK ** 2))
    d_brane_l12 = box_scan["L_12.0"]["brane_excess_inv_e2"]
    d_brane_l16 = box_scan["L_16.0"]["brane_excess_inv_e2"]
    d_brane_grid_conv = abs(d_brane_l12 - d_brane_fine) / abs(d_brane_l12)
    d_brane_box_conv = abs(d_brane_l12 - d_brane_l16) / abs(d_brane_l12)

    slope_meas = (box_scan["L_16.0"]["inv_e2_total"] - box_scan["L_8.0"]["inv_e2_total"]) / (16.0 - 8.0)
    slope_rel_err = abs(slope_meas - z_bulk_exact) / z_bulk_exact

    # Zero-momentum thin-brane DGP crossover benchmark for charged 5D bulk MUST-FAIL
    # (note: r_c < H_0/2 is microscopic, so finite-momentum bilayer structure enters for r <= H_0!)
    rc_code = d_brane_l12 / (2.0 * z_bulk_exact)
    rc_over_h0 = rc_code / P28B_H0
    v_dgp_10h = _v_dgp_exact(10.0 * P28B_H0, d_brane_l12, z_bulk_exact)
    v_4d_10h = 1.0 / (4.0 * math.pi * d_brane_l12 * 10.0 * P28B_H0)
    v_drop_10h = v_dgp_10h / v_4d_10h

    # Three explicit physical crossover benchmarks (the live code has Lam*H_0 = 32 vs physical 1C Lam_grain*H_0 ~ 10^15):
    #   1. Cutoff-matched scaling (mapping Lam = 16 -> Lam_grain, which sets H_0^-1 = 5.86e17 GeV)
    #   2. Thickness-matched scaling (mapping H_0 = 2 -> (10 TeV)^-1, preserving measured r_c/H_0 = 0.383)
    #   3. Electron-mass 4D log + light-bulk benchmark at Lam_grain
    rc_phys_cutoff_1c_m = (rc_code * (P28B_LAM / P28_LAM_GRAIN_GEV)) * P28_HBARC_GEV_M
    rc_phys_thickness_10tev_m = rc_over_h0 * (P28_HBARC_GEV_M / P28_THICK_INV_H0_GEV)

    # Leading-log 4D bridge per electron-mass unit-charge Dirac flavor at Lam_grain = 7.695 M_Pl:
    e1_me_lamg = float(spsp.exp1((P28_ME_GEV / P28_LAM_GRAIN_GEV) ** 2))
    inv_alpha_per_dirac = e1_me_lamg / (3.0 * math.pi)
    sum_q2_for_137 = P28_ALPHA_EM_INV / inv_alpha_per_dirac
    # Electron-log + light-bulk benchmark r_c = (1/(4 pi alpha_per_Dirac)) / (2 Z_bulk^{phys}(M<<Lam)):
    z_bulk_phys_1c = P28_LAM_GRAIN_GEV / (12.0 * (math.pi ** 2.5))
    rc_phys_electron_log_m = ((inv_alpha_per_dirac / (4.0 * math.pi)) / (2.0 * z_bulk_phys_1c)) * P28_HBARC_GEV_M

    return {
        "z_bulk_5d_exact_analytic": z_bulk_exact,
        "box_scan": box_scan,
        "d_brane_l12_fine": d_brane_fine,
        "d_brane_grid_conv_rel": float(d_brane_grid_conv),
        "d_brane_box_conv_rel": float(d_brane_box_conv),
        "total_slope_l8_l16": float(slope_meas),
        "total_slope_vs_exact_rel_err": float(slope_rel_err),
        "dgp_leakage_mustfail": {
            "rc_dgp_zero_mom_code": float(rc_code),
            "rc_over_h0": float(rc_over_h0),
            "v_dgp_over_v4d_at_10h0": float(v_drop_10h),
            "rc_phys_cutoff_matched_1c_m": float(rc_phys_cutoff_1c_m),
            "rc_phys_thickness_matched_10tev_m": float(rc_phys_thickness_10tev_m),
            "rc_phys_electron_log_benchmark_m": float(rc_phys_electron_log_m),
        },
        "brane_only_1c_bridge": {
            "lam_grain_gev": float(P28_LAM_GRAIN_GEV),
            "e1_me_over_lam_grain": e1_me_lamg,
            "inv_alpha_em_per_electron_mass_dirac": float(inv_alpha_per_dirac),
            "sum_q2_needed_for_137": float(sum_q2_for_137),
        },
    }


def _check_p28b(b: Dict[str, Any]) -> bool:
    exp_top = {
        "z_bulk_5d_exact_analytic", "box_scan", "d_brane_l12_fine",
        "d_brane_grid_conv_rel", "d_brane_box_conv_rel",
        "total_slope_l8_l16", "total_slope_vs_exact_rel_err",
        "dgp_leakage_mustfail", "brane_only_1c_bridge", "passed",
    }
    if not isinstance(b, dict) or set(b.keys()) != exp_top:
        return False
    bs, dg, br = b["box_scan"], b["dgp_leakage_mustfail"], b["brane_only_1c_bridge"]
    if not all(isinstance(x, dict) for x in (bs, dg, br)):
        return False

    z_an_exp = _z_bulk_5d_1loop_exact(P28B_LAM, P28B_M_BULK)
    if not (_is_finite_real(b["z_bulk_5d_exact_analytic"])
            and abs(float(b["z_bulk_5d_exact_analytic"]) - z_an_exp) / z_an_exp < 1.0e-12):
        return False

    exp_ls = {f"L_{lv:.1f}" for lv in P28B_L_LIST}
    exp_row = {
        "L", "n_odd", "m0", "inv_e2_total", "inv_e2_uniform_bulk",
        "bulk_density_measured", "bulk_density_rel_err",
        "brane_excess_inv_e2", "zero_mode_only_inv_e2",
    }
    if set(bs.keys()) != exp_ls:
        return False
    prev_tot: float | None = None
    lam2 = P28B_LAM ** 2
    for lv in P28B_L_LIST:
        row = bs[f"L_{lv:.1f}"]
        if not isinstance(row, dict) or set(row.keys()) != exp_row:
            return False
        if not (type(row["n_odd"]) is int and row["n_odd"] == (int(round(P28B_DENSITY_BASE * lv)) | 1)):
            return False
        if not all(_is_finite_real(row[k]) for k in exp_row if k != "n_odd"):
            return False
        # Range-check m0 BEFORE squaring so huge finite floats (e.g. 1e308) never trigger OverflowError!
        # Also verify the exact prescribed periodic uniform-bulk momentum sum directly!
        n_exp = int(round(P28B_DENSITY_BASE * lv)) | 1
        k_u_exp = 2.0 * math.pi * np.fft.fftfreq(n_exp, d=lv / float(n_exp))
        unif_sum_exp = float(np.sum(spsp.exp1(((k_u_exp ** 2) + (P28B_M_BULK ** 2)) / lam2)) / (12.0 * (math.pi ** 2)))
        if not (abs(float(row["L"]) - lv) < 1.0e-12
                and _in_range(row["m0"], 0.0184, 0.0187)
                and _in_range(row["inv_e2_total"], 0.3, 1.5)
                and abs(float(row["inv_e2_uniform_bulk"]) - unif_sum_exp) < 1.0e-11):
            return False
        bd_rec = float(row["inv_e2_uniform_bulk"]) / lv
        bd_err_rec = abs(bd_rec - z_an_exp) / z_an_exp
        db_rec = float(row["inv_e2_total"]) - float(row["inv_e2_uniform_bulk"])
        zm_rec = float(spsp.exp1((float(row["m0"]) ** 2) / lam2) / (12.0 * (math.pi ** 2)))
        if not (abs(float(row["bulk_density_measured"]) - bd_rec) < 1.0e-12
                and _in_range(row["bulk_density_rel_err"], 0.0, 1.0e-6)
                and abs(float(row["bulk_density_rel_err"]) - bd_err_rec) < 1.0e-12
                and _in_range(row["brane_excess_inv_e2"], 0.05, 0.15)
                and abs(float(row["brane_excess_inv_e2"]) - db_rec) < 1.0e-12
                and abs(float(row["zero_mode_only_inv_e2"]) - zm_rec) < 1.0e-12
                and float(row["zero_mode_only_inv_e2"]) > float(row["brane_excess_inv_e2"])):
            return False
        if prev_tot is not None and not (float(row["inv_e2_total"]) > prev_tot + 0.15):
            return False
        prev_tot = float(row["inv_e2_total"])

    db12 = float(bs["L_12.0"]["brane_excess_inv_e2"])
    db16 = float(bs["L_16.0"]["brane_excess_inv_e2"])
    if not _is_finite_real(b["d_brane_l12_fine"]):
        return False
    dbg_rec = abs(db12 - float(b["d_brane_l12_fine"])) / abs(db12)
    dbb_rec = abs(db12 - db16) / abs(db12)
    sl_rec = (float(bs["L_16.0"]["inv_e2_total"]) - float(bs["L_8.0"]["inv_e2_total"])) / 8.0
    sl_err_rec = abs(sl_rec - z_an_exp) / z_an_exp
    if not (_in_range(b["d_brane_grid_conv_rel"], 0.0, 1.0e-5)
            and abs(float(b["d_brane_grid_conv_rel"]) - dbg_rec) < 1.0e-12
            and _in_range(b["d_brane_box_conv_rel"], 0.0, 1.0e-5)
            and abs(float(b["d_brane_box_conv_rel"]) - dbb_rec) < 1.0e-12
            and _is_finite_real(b["total_slope_l8_l16"])
            and abs(float(b["total_slope_l8_l16"]) - sl_rec) < 1.0e-12
            and _in_range(b["total_slope_vs_exact_rel_err"], 0.0, 1.0e-4)
            and abs(float(b["total_slope_vs_exact_rel_err"]) - sl_err_rec) < 1.0e-12):
        return False

    exp_dg = {
        "rc_dgp_zero_mom_code", "rc_over_h0", "v_dgp_over_v4d_at_10h0",
        "rc_phys_cutoff_matched_1c_m", "rc_phys_thickness_matched_10tev_m", "rc_phys_electron_log_benchmark_m",
    }
    exp_br = {
        "lam_grain_gev", "e1_me_over_lam_grain",
        "inv_alpha_em_per_electron_mass_dirac", "sum_q2_needed_for_137",
    }
    if set(dg.keys()) != exp_dg or set(br.keys()) != exp_br:
        return False
    if not (all(_is_finite_real(dg[k]) for k in exp_dg) and all(_is_finite_real(br[k]) for k in exp_br)):
        return False
    rc_exp = db12 / (2.0 * z_an_exp)
    vd_10 = _v_dgp_exact(10.0 * P28B_H0, db12, z_an_exp)
    v4_10 = 1.0 / (4.0 * math.pi * db12 * 10.0 * P28B_H0)
    rc_cut_exp = (rc_exp * (P28B_LAM / P28_LAM_GRAIN_GEV)) * P28_HBARC_GEV_M
    rc_thk_exp = (rc_exp / P28B_H0) * (P28_HBARC_GEV_M / P28_THICK_INV_H0_GEV)
    e1_exp = float(spsp.exp1((P28_ME_GEV / P28_LAM_GRAIN_GEV) ** 2))
    ia_exp = e1_exp / (3.0 * math.pi)
    sq2_exp = P28_ALPHA_EM_INV / ia_exp
    zb_phys_exp = P28_LAM_GRAIN_GEV / (12.0 * (math.pi ** 2.5))
    rc_elog_exp = ((ia_exp / (4.0 * math.pi)) / (2.0 * zb_phys_exp)) * P28_HBARC_GEV_M
    if not (_in_range(dg["rc_dgp_zero_mom_code"], 0.2, 1.5)
            and abs(float(dg["rc_dgp_zero_mom_code"]) - rc_exp) < 1.0e-12
            and _in_range(dg["rc_over_h0"], 0.1, 0.75)
            and abs(float(dg["rc_over_h0"]) - rc_exp / P28B_H0) < 1.0e-12
            and _in_range(dg["v_dgp_over_v4d_at_10h0"], 0.005, 0.10)
            and abs(float(dg["v_dgp_over_v4d_at_10h0"]) - vd_10 / v4_10) < 1.0e-12
            and _in_range(dg["rc_phys_cutoff_matched_1c_m"], 1.0e-36, 1.0e-32)
            and abs(float(dg["rc_phys_cutoff_matched_1c_m"]) - rc_cut_exp) / rc_cut_exp < 1.0e-12
            and _in_range(dg["rc_phys_thickness_matched_10tev_m"], 1.0e-22, 1.0e-19)
            and abs(float(dg["rc_phys_thickness_matched_10tev_m"]) - rc_thk_exp) / rc_thk_exp < 1.0e-12
            and _in_range(dg["rc_phys_electron_log_benchmark_m"], 1.0e-36, 1.0e-32)
            and abs(float(dg["rc_phys_electron_log_benchmark_m"]) - rc_elog_exp) / rc_elog_exp < 1.0e-12
            and abs(float(br["lam_grain_gev"]) - P28_LAM_GRAIN_GEV) / P28_LAM_GRAIN_GEV < 1.0e-12
            and abs(float(br["e1_me_over_lam_grain"]) - e1_exp) / e1_exp < 1.0e-12
            and _in_range(br["inv_alpha_em_per_electron_mass_dirac"], 8.0, 15.0)
            and abs(float(br["inv_alpha_em_per_electron_mass_dirac"]) - ia_exp) / ia_exp < 1.0e-12
            and _in_range(br["sum_q2_needed_for_137"], 8.0, 20.0)
            and abs(float(br["sum_q2_needed_for_137"]) - sq2_exp) / sq2_exp < 1.0e-12):
        return False
    return True


def run_p28b() -> Dict[str, Any]:
    res = _compute_p28b_induced_qed()
    res["passed"] = False
    res["passed"] = _check_p28b(res)
    return res


# =============================================================================
# MODULE P28C: CANDIDATE 3C (5D DUAL-MEISSNER CONFINING BULK / DVALI-SHIFMAN)
# =============================================================================

def _g_3c_exact(q_v: float, h_s: float = P28C_H_STEP, m_b: float = P28C_MB_STEP) -> float:
    """Overflow-safe hyperbolic-tangent midpoint propagator for 5D Dual-Meissner."""
    if m_b <= 0.0:
        return 0.5 / q_v
    if q_v < 1.0e-9 * min(1.0, m_b) and q_v * h_s < 1.0e-5:
        return (1.0 / (h_s + 2.0 / m_b)) / (q_v * q_v)
    arg = 0.5 * q_v * h_s
    th = math.tanh(arg) if arg < 40.0 else 1.0
    scale = max(q_v, m_b)
    qn, mn = q_v / scale, m_b / scale
    sqn = math.hypot(qn, mn)
    return ((qn * th + sqn) / (qn + sqn * th)) * (0.5 / q_v)


def _g_higgs_exact(q_v: float, h_s: float = P28C_H_STEP, m_b: float = P28C_MB_STEP) -> float:
    """Overflow-safe hyperbolic-tangent midpoint propagator for Bulk-Higgs MUST-FAIL."""
    if m_b <= 0.0:
        return 0.5 / q_v
    if q_v < 1.0e-8 * min(1.0, m_b) and q_v * h_s < 1.0e-5:
        return 0.25 * h_s + 0.5 / m_b
    arg = 0.5 * q_v * h_s
    th = math.tanh(arg) if arg < 40.0 else 1.0
    scale = max(q_v, m_b)
    qn, mn = q_v / scale, m_b / scale
    sqn = math.hypot(qn, mn)
    return ((qn + sqn * th) / (qn * th + sqn)) * (0.5 / q_v)


def _g_3c_offdiag_exact(q_v: float, h_s: float, m_b: float, w0: float, w1: float) -> float:
    """Exact analytic Sturm-Liouville Wronskian Green function G_3C(q; w1, w0) for arbitrary w0, w1 in [-H/2, H/2]."""
    lam = (q_v * q_v) / math.hypot(q_v, m_b)
    w_lo, w_hi = min(w0, w1), max(w0, w1)
    u_l = q_v * math.cosh(q_v * (w_lo + 0.5 * h_s)) + lam * math.sinh(q_v * (w_lo + 0.5 * h_s))
    u_r = q_v * math.cosh(q_v * (0.5 * h_s - w_hi)) + lam * math.sinh(q_v * (0.5 * h_s - w_hi))
    wr = 2.0 * q_v * (q_v * math.cosh(0.5 * q_v * h_s) + lam * math.sinh(0.5 * q_v * h_s)) * (
        q_v * math.sinh(0.5 * q_v * h_s) + lam * math.cosh(0.5 * q_v * h_s)
    )
    return float((u_l * u_r) / wr)


def _v_3c_realspace(r_val: float, q_max: float = 40.0) -> float:
    """Machine-precision 3D real-space Coulomb potential for 5D Dual-Meissner G_3C(q) via exponential subtraction."""
    heff = P28C_H_STEP + 2.0 / P28C_MB_STEP
    v_ref = math.atan(r_val) / (2.0 * (math.pi ** 2) * heff * r_val) + 1.0 / (4.0 * (math.pi ** 2) * r_val * r_val)

    def _integrand(q_v: float) -> float:
        if q_v < 1.0e-7:
            return (1.0 / heff) - 0.5
        return q_v * _g_3c_exact(q_v) - math.exp(-q_v) / (heff * q_v) - 0.5

    rem, _ = spi.quad(_integrand, 0.0, q_max, weight="sin", wvar=r_val, limit=400, epsabs=1.0e-13, epsrel=1.0e-12)
    return float(v_ref + rem / (2.0 * (math.pi ** 2) * r_val))


def _v_higgs_realspace_spectral(r_val: float, t_max: float = 80.0) -> float:
    """
    Zero-cancellation Cauchy-contour spectral potential (~1e-13 relative accuracy) for Bulk-Higgs MUST-FAIL:
      V_Higgs(r) = (c_pole / (2 pi r)) exp(-k0 r)
                 + (1/(2 pi^2 r)) int_{Mb}^{oo} [y sqrt(y^2 - Mb^2) / (2 (y^2 sin^2(yH/2) + (y^2-Mb^2) cos^2(yH/2)))] e^{-y r} dy
    where k0 in (0, Mb) solves k tan(k H/2) = sqrt(Mb^2 - k^2). Every term is strictly positive!
    """
    h_s, m_b = P28C_H_STEP, P28C_MB_STEP
    k0 = float(spo.brentq(lambda k: k * math.tan(0.5 * k * h_s) - math.sqrt(m_b * m_b - k * k), 1.0e-6, min(m_b - 1.0e-9, math.pi / h_s - 1.0e-6)))
    kap0 = math.sqrt(m_b * m_b - k0 * k0)
    df_k0 = (
        -math.sin(0.5 * k0 * h_s)
        - 0.5 * h_s * k0 * math.cos(0.5 * k0 * h_s)
        - (k0 / kap0) * math.cos(0.5 * k0 * h_s)
        - 0.5 * h_s * kap0 * math.sin(0.5 * k0 * h_s)
    )
    c_pole = -(k0 * math.cos(0.5 * k0 * h_s) + kap0 * math.sin(0.5 * k0 * h_s)) / (2.0 * df_k0)
    v_pole = (c_pole / (2.0 * math.pi * r_val)) * math.exp(-k0 * r_val)

    def _cut_integrand(t_v: float) -> float:
        y = m_b + t_v / r_val
        s = math.sqrt(max(y * y - m_b * m_b, 0.0))
        sn, cs = math.sin(0.5 * y * h_s), math.cos(0.5 * y * h_s)
        return (y * s / (2.0 * (y * y * sn * sn + s * s * cs * cs))) * math.exp(-m_b * r_val - t_v) / r_val

    v_cut, _ = spi.quad(_cut_integrand, 0.0, t_max, limit=400, epsabs=1.0e-30, epsrel=1.0e-13)
    return float(v_pole + v_cut / (2.0 * (math.pi ** 2) * r_val))


def _bulk_higgs_exact_q0(w_pos: float, h_s: float = P28C_H_STEP, m_b: float = P28C_MB_STEP) -> float:
    """Exact analytic static zero-momentum Bulk-Higgs Green function G_Higgs(q->0; w_pos, w_pos)."""
    # Solves -G'' = delta(w - w_pos) on [-H/2, H/2] with Robin BC G'(+-H/2) = -+ M_b G(+-H/2):
    # Linear in each half: left G_L(w) = A (w + H/2 + 1/M_b), right G_R(w) = B (H/2 + 1/M_b - w),
    # matching continuity and unit jump G_L' - G_R' = 1 gives exact closed form:
    a_half = 0.5 * h_s + 1.0 / m_b
    return float((a_half + w_pos) * (a_half - w_pos) / (2.0 * a_half))


def _compute_p28c_confining_bulk() -> Dict[str, Any]:
    # --- 1. Raw SymPy Derivations Directly from ONE Gauge-Invariant 5D Dubovsky-Rubakov Action ---
    # L_DR = -(1/4)(F - B)^2 - (1/(12 M_d(w)^2)) H^2 + (1/2) Sigma^{MN}(F - B)_{MN},  d_M Sigma^{MN} = J^N
    w_s, om_s, q_s = sp.symbols("w_s om_s q_s", positive=True)
    Md_s = sp.Function("Md_s")(w_s)
    b0_s, bz_s, bw_s = sp.Function("b0_s")(w_s), sp.Function("bz_s")(w_s), sp.Function("bw_s")(w_s)

    # (a) Transverse 2-form sector (B_{0y}, B_{zy}, B_{wy}, source-free) in unitary gauge (A_y = 0):
    #     Direct Legendre transform + Gauss constraint EL(b_0) = 0 -> strictly positive Hamiltonian!
    bz_t, bw_t = sp.Function("bz_t")(w_s), sp.Function("bw_t")(w_s)
    Pi_z, Pi_w = sp.Function("Pi_z")(w_s), sp.Function("Pi_w")(w_s)
    L_time = (
        sp.Rational(1, 2) * (b0_s ** 2 - bz_s ** 2 - bw_s ** 2)
        + sp.Rational(1, 2) / (Md_s ** 2) * (
            (bz_t - q_s * b0_s) ** 2
            + (sp.diff(b0_s, w_s) - bw_t) ** 2
            - (sp.diff(bz_s, w_s) - q_s * bw_s) ** 2
        )
    )
    pi_z_expr = sp.diff(L_time, bz_t)
    pi_w_expr = sp.diff(L_time, bw_t)
    vel_sol = sp.solve([sp.Eq(Pi_z, pi_z_expr), sp.Eq(Pi_w, pi_w_expr)], [bz_t, bw_t])
    H_can = sp.expand(sp.simplify((Pi_z * bz_t + Pi_w * bw_t - L_time).subs(vel_sol)))
    el_b0_can = sp.simplify(
        (sp.diff(L_time, b0_s) - sp.diff(sp.diff(L_time, sp.diff(b0_s, w_s)), w_s)).subs(vel_sol)
    )
    b0_sol = sp.solve(sp.Eq(el_b0_can, 0), b0_s)[0]
    H_ibp = sp.simplify((H_can - sp.diff(Pi_w * b0_s, w_s)).subs(b0_s, b0_sol))
    H_pos_target = (
        sp.Rational(1, 2) * (Md_s ** 2) * (Pi_z ** 2 + Pi_w ** 2)
        + sp.Rational(1, 2) * (q_s * Pi_z - sp.diff(Pi_w, w_s)) ** 2
        + sp.Rational(1, 2) * (bz_s ** 2 + bw_s ** 2)
        + sp.Rational(1, 2) / (Md_s ** 2) * (sp.diff(bz_s, w_s) - q_s * bw_s) ** 2
    )
    ham_pos_exact = bool(sp.simplify(H_ibp - H_pos_target) == 0)

    # (b) Exact 4D Lorentz-covariant wave equation directly from Euler-Lagrange equations of L_DR!
    h0_def = om_s * bz_s - q_s * b0_s
    h2_def = sp.diff(b0_s, w_s) - om_s * bw_s
    h1_def = sp.diff(bz_s, w_s) - q_s * bw_s
    L_freq = (
        sp.Rational(1, 2) * (b0_s ** 2 - bz_s ** 2 - bw_s ** 2)
        + sp.Rational(1, 2) / (Md_s ** 2) * (h0_def ** 2 + h2_def ** 2 - h1_def ** 2)
    )
    el_b0_f = sp.diff(L_freq, b0_s) - sp.diff(sp.diff(L_freq, sp.diff(b0_s, w_s)), w_s)
    el_bz_f = sp.diff(L_freq, bz_s) - sp.diff(sp.diff(L_freq, sp.diff(bz_s, w_s)), w_s)
    wave_op_target = -sp.diff((1 / (Md_s ** 2)) * sp.diff(h0_def, w_s), w_s) + h0_def - (om_s ** 2 - q_s ** 2) * (1 / (Md_s ** 2)) * h0_def
    dual_wave_lorentz_exact = bool(sp.simplify((q_s * el_b0_f + om_s * el_bz_f) + wave_op_target) == 0)

    # (c) Gauge-invariant Dubovsky-Rubakov static electric-source sector & exact wall BC derivation!
    #     E_DR = (1/2)[(q*phi - bp)^2 + (phi' - bw)^2] + (1/(2 Md^2))(bp' - q*bw)^2 - Sp*(q*phi - bp) - Sw*(phi' - bw)
    #     where (Sp, Sw) is the 2-form electric flux sheet with rho_Sigma = q*Sp - Sw' (supported in |w| < H/2)!
    H_sym, Mb_sym = sp.symbols("H_sym Mb_sym", positive=True)
    w0_sym, w1_sym = sp.symbols("w0_sym w1_sym", real=True)
    phi_f, bp_f, bw_st = sp.Function("phi_f")(w_s), sp.Function("bp_f")(w_s), sp.Function("bw_st")(w_s)
    Sp_f, Sw_f = sp.Function("Sp_f")(w_s), sp.Function("Sw_f")(w_s)
    lam_g = sp.Function("lam_g")(w_s)
    X_par_st = q_s * phi_f - bp_f
    X_w_st = sp.diff(phi_f, w_s) - bw_st
    h_st = sp.diff(bp_f, w_s) - q_s * bw_st
    E_DR_stat = (
        sp.Rational(1, 2) * (X_par_st ** 2 + X_w_st ** 2)
        + sp.Rational(1, 2) / (Md_s ** 2) * (h_st ** 2)
        - Sp_f * X_par_st
        - Sw_f * X_w_st
    )
    # 1. Exact 1-form gauge invariance under phi -> phi + lam_g, bp -> bp + q*lam_g, bw -> bw + lam_g'
    E_DR_shifted = E_DR_stat.subs({phi_f: phi_f + lam_g, bp_f: bp_f + q_s * lam_g, bw_st: bw_st + sp.diff(lam_g, w_s)}).doit()
    dr_1form_gauge_inv_exact = bool(sp.simplify(E_DR_shifted - E_DR_stat) == 0)

    # 2. Exact Bianchi / current consistency between A-EOM and B-EOM for arbitrary Md(w) and (Sp, Sw):
    el_dr_phi = sp.diff(E_DR_stat, phi_f) - sp.diff(sp.diff(E_DR_stat, sp.diff(phi_f, w_s)), w_s)
    el_dr_bp = sp.diff(E_DR_stat, bp_f) - sp.diff(sp.diff(E_DR_stat, sp.diff(bp_f, w_s)), w_s)
    el_dr_bw = sp.diff(E_DR_stat, bw_st)
    dr_bianchi_exact = bool(sp.simplify(q_s * el_dr_bp - sp.diff(el_dr_bw, w_s) + el_dr_phi) == 0)

    # 3. Unconfined interior (|w| < H/2, Md -> 0 => h_st = 0 => bp = q*chi, bw = chi', tilde_phi = phi - chi):
    #    Derives the exact interior point-source PDE -tilde_phi'' + q^2 tilde_phi = rho_Sigma = q*Sp - Sw'!
    tphi_f, chi_f = sp.Function("tphi_f")(w_s), sp.Function("chi_f")(w_s)
    el_phi_in = sp.simplify(el_dr_phi.subs({phi_f: tphi_f + chi_f, bp_f: q_s * chi_f, bw_st: sp.diff(chi_f, w_s)}).doit())
    rho_sigma = q_s * Sp_f - sp.diff(Sw_f, w_s)
    dr_interior_source_exact = bool(sp.simplify(el_phi_in - (-sp.diff(tphi_f, w_s, 2) + (q_s ** 2) * tphi_f - rho_sigma)) == 0)

    # 4. Bulk exterior (|w| > H/2, Md = Mb, Sigma = 0): exact confining Robin BC derivation!
    el_s_bp = el_dr_bp.subs({Md_s: Mb_sym, Sp_f: 0, Sw_f: 0}).doit()
    el_s_bw = el_dr_bw.subs({Md_s: Mb_sym, Sp_f: 0, Sw_f: 0}).doit()
    h_ode_ok = bool(
        sp.simplify((-sp.diff(el_s_bp, w_s) + q_s * el_s_bw) - (sp.diff(h_st, w_s, 2) - (q_s ** 2 + Mb_sym ** 2) * h_st) / (Mb_sym ** 2)) == 0
    )
    dw_rel_ok = bool(sp.simplify(el_s_bw + (X_w_st + (q_s / (Mb_sym ** 2)) * h_st)) == 0)
    dpar_rel_ok = bool(sp.simplify(el_s_bp + (X_par_st + (1 / (Mb_sym ** 2)) * sp.diff(h_st, w_s))) == 0)
    kap_s = sp.sqrt(q_s ** 2 + Mb_sym ** 2)
    h_plus = sp.Symbol("h_plus", positive=True)
    h_bulk_sol = h_plus * sp.exp(-kap_s * (w_s - H_sym / 2))
    Dw_edge = (-(q_s / (Mb_sym ** 2)) * h_bulk_sol).subs(w_s, H_sym / 2)
    Dpar_edge = (-(1 / (Mb_sym ** 2)) * sp.diff(h_bulk_sol, w_s)).subs(w_s, H_sym / 2)
    lam_3c_derived = sp.simplify(-q_s * Dw_edge / Dpar_edge)
    bc_3c_derived_exact = bool(h_ode_ok and dw_rel_ok and dpar_rel_ok and sp.simplify(lam_3c_derived - (q_s ** 2) / kap_s) == 0)

    # Bulk-Higgs MUST-FAIL action E_bulk_hg = (1/2)((q^2 + Mb^2) phi^2 + phi'^2) -> decaying bulk phi = phi_+ exp(-kap*(w-H/2))
    E_bulk_hg = sp.Rational(1, 2) * ((q_s ** 2 + Mb_sym ** 2) * (phi_f ** 2) + sp.diff(phi_f, w_s) ** 2)
    el_hg_bulk = sp.simplify(sp.diff(E_bulk_hg, phi_f) - sp.diff(sp.diff(E_bulk_hg, sp.diff(phi_f, w_s)), w_s))
    phi_plus = sp.Symbol("phi_plus", positive=True)
    phi_hg_sol = phi_plus * sp.exp(-kap_s * (w_s - H_sym / 2))
    hg_ode_ok = bool(sp.simplify(el_hg_bulk.subs(phi_f, phi_hg_sol).doit()) == 0)
    lam_hg_derived = sp.simplify((-sp.diff(phi_hg_sol, w_s) / phi_hg_sol).subs(w_s, H_sym / 2))
    bc_hg_derived_exact = bool(hg_ode_ok and sp.simplify(lam_hg_derived - kap_s) == 0)

    # (d) Two-branch reciprocal interior static Green function (-G'' + q^2 G = delta(w - w0) derived above)
    #     for general Robin admittance lam_s: G_left (w1 <= w0) and G_right (w1 >= w0)!
    lam_s = sp.Symbol("lam_s", positive=True)
    A1, B1, A2, B2 = sp.symbols("A1 B1 A2 B2")
    gl_g = A1 * sp.cosh(q_s * w_s) + B1 * sp.sinh(q_s * w_s)
    gr_g = A2 * sp.cosh(q_s * w_s) + B2 * sp.sinh(q_s * w_s)
    eqs_g = [
        gl_g.subs(w_s, w0_sym) - gr_g.subs(w_s, w0_sym),
        (sp.diff(gl_g, w_s) - sp.diff(gr_g, w_s)).subs(w_s, w0_sym) - 1,
        (sp.diff(gl_g, w_s) - lam_s * gl_g).subs(w_s, -H_sym / 2),
        (sp.diff(gr_g, w_s) + lam_s * gr_g).subs(w_s, H_sym / 2),
    ]
    sol_g = dict(zip([A1, B1, A2, B2], list(sp.linsolve(eqs_g, [A1, B1, A2, B2]))[0]))
    G_left_gen = sp.together(gl_g.subs(sol_g).subs(w_s, w1_sym))
    G_right_gen = sp.together(gr_g.subs(sol_g).subs(w_s, w1_sym))
    u_s, v_s = sp.symbols("u_s v_s", real=True)
    green_reciprocity_exact = bool(
        sp.simplify(G_left_gen.subs({w0_sym: u_s, w1_sym: v_s}) - G_right_gen.subs({w0_sym: v_s, w1_sym: u_s})) == 0
    )

    G_3c_left = G_left_gen.subs(lam_s, lam_3c_derived)
    G_3c_right = G_right_gen.subs(lam_s, lam_3c_derived)
    # Exact IR 4D Coulomb residue lim_{q->0} q^2 G_3C = 1 / (H + 2/Mb) on BOTH branches (arbitrary w0, w1)!
    ir_res_L = sp.simplify(sp.limit((q_s ** 2) * G_3c_left, q_s, 0))
    ir_res_R = sp.simplify(sp.limit((q_s ** 2) * G_3c_right, q_s, 0))
    ir_3c_exact = bool(
        sp.simplify(ir_res_L - 1 / (H_sym + 2 / Mb_sym)) == 0
        and sp.simplify(ir_res_R - 1 / (H_sym + 2 / Mb_sym)) == 0
    )
    asym_offdiag_g_left = float(G_3c_left.subs({q_s: 1, H_sym: P28C_H_STEP, Mb_sym: P28C_MB_STEP, w0_sym: sp.Rational(3, 5), w1_sym: -sp.Rational(3, 5)}))
    asym_offdiag_g_right = float(G_3c_right.subs({q_s: 1, H_sym: P28C_H_STEP, Mb_sym: P28C_MB_STEP, w0_sym: -sp.Rational(3, 5), w1_sym: sp.Rational(3, 5)}))
    # Unconfined Mb -> 0 MUST-FAIL limit gives 1/(2 q) -> 5D 1/r^2!
    unconf_3c = sp.simplify(sp.limit(G_3c_right.subs({w0_sym: 0, w1_sym: 0}), Mb_sym, 0))
    unconf_5d_exact = bool(sp.simplify(unconf_3c - 1 / (2 * q_s)) == 0)

    # Bulk-Higgs MUST-FAIL: finite zero-momentum screened static response (zero 1/q^2 pole) & position-dependent!
    G_hg_sym = G_right_gen.subs(lam_s, lam_hg_derived)
    hg_q0_center = float(sp.limit(G_hg_sym.subs({H_sym: P28C_H_STEP, Mb_sym: P28C_MB_STEP, w0_sym: 0, w1_sym: 0}), q_s, 0))
    hg_q0_off = float(sp.limit(G_hg_sym.subs({H_sym: P28C_H_STEP, Mb_sym: P28C_MB_STEP, w0_sym: sp.Rational(3, 5), w1_sym: sp.Rational(3, 5)}), q_s, 0))
    hg_screened_pos_dep = bool(
        abs(hg_q0_center - _bulk_higgs_exact_q0(0.0)) < 1.0e-12
        and abs(hg_q0_off - _bulk_higgs_exact_q0(0.6)) < 1.0e-12
        and hg_q0_off < 0.9 * hg_q0_center
    )

    # --- 2. Live Machine-Precision Real-Space 3D Coulomb Potential V_3C(r) vs Zero-Cancellation Spectral V_Higgs(r) ---
    heff_step = P28C_H_STEP + 2.0 / P28C_MB_STEP
    coul_scan: Dict[str, Dict[str, float]] = {}
    for rv in P28C_R_LIST:
        v3_b = _v_3c_realspace(rv, q_max=40.0)
        v3_f = _v_3c_realspace(rv, q_max=80.0)
        vh_b = _v_higgs_realspace_spectral(rv, t_max=80.0)
        vh_f = _v_higgs_realspace_spectral(rv, t_max=160.0)
        v4_r = 1.0 / (4.0 * math.pi * heff_step * rv)
        v5_r = 1.0 / (4.0 * (math.pi ** 2) * rv * rv)
        coul_scan[f"r_{rv:.1f}"] = {
            "r": float(rv),
            "v_3c": v3_b,
            "v_3c_quad_conv_rel": float(abs(v3_b - v3_f) / abs(v3_b)),
            "v_3c_over_v4d": float(v3_b / v4_r),
            "v_3c_over_v5d": float(v3_b / v5_r),
            "v_higgs_mustfail": vh_b,
            "v_higgs_quad_conv_rel": float(abs(vh_b - vh_f) / abs(vh_b)),
            "v_higgs_over_v4d": float(vh_b / v4_r),
        }
    p_pot_3c_15_30 = math.log(coul_scan["r_30.0"]["v_3c"] / coul_scan["r_15.0"]["v_3c"]) / math.log(30.0 / 15.0)
    # Cross-check Cauchy-contour spectral V_Higgs(r=1.0) against direct 3D Fourier-sine quadrature of _g_higgs_exact!
    rem_hg_r1, _ = spi.quad(
        lambda q_v: q_v * _g_higgs_exact(q_v) - 0.5, 0.0, 80.0, weight="sin", wvar=1.0, limit=400, epsabs=1.0e-13, epsrel=1.0e-12
    )
    v_hg_fourier_r1 = 1.0 / (4.0 * (math.pi ** 2)) + rem_hg_r1 / (2.0 * (math.pi ** 2))
    higgs_spec_vs_fourier_r1 = abs(coul_scan["r_1.0"]["v_higgs_mustfail"] - v_hg_fourier_r1) / abs(coul_scan["r_1.0"]["v_higgs_mustfail"])

    # --- 3. Live Nonlinear 1D-w Bulk Magnetic Condensate BVP & Dual-Photon Tunneling Spectrum ---
    def _solve_3c_nonlinear_slab(
        h_s: float, l_dom: float, n_pts: int, asym: float = 0.0, need_ig: bool = False
    ) -> Dict[str, float]:
        h = l_dom / float(n_pts)
        wc = -0.5 * l_dom + (np.arange(n_pts, dtype=np.float64) + 0.5) * h
        env = 0.5 * (np.tanh((wc + 0.5 * h_s) / P28C_EDGE_W) - np.tanh((wc - 0.5 * h_s) / P28C_EDGE_W))
        g_w = P28C_G_PORTAL * (1.0 + asym * np.tanh(wc / 0.5))
        m_eff2 = g_w * env - P28C_MU_B2
        phi = np.maximum(1.0 - env, 1.0e-5)
        f_norm = 1.0
        for _ in range(50):
            lap = np.zeros_like(phi)
            lap[1:-1] = (phi[2:] - 2.0 * phi[1:-1] + phi[:-2]) / (h * h)
            lap[0] = (phi[1] - phi[0]) / (h * h)
            lap[-1] = (phi[-2] - phi[-1]) / (h * h)
            f_v = -lap + m_eff2 * phi + P28C_LAM_PHI * (phi ** 3)
            f_norm = float(np.linalg.norm(f_v, np.inf))
            if f_norm < 1.0e-12:
                break
            dj = np.full(n_pts, 2.0 / (h * h), dtype=np.float64) + m_eff2 + 3.0 * P28C_LAM_PHI * (phi ** 2)
            dj[0] = 1.0 / (h * h) + m_eff2[0] + 3.0 * P28C_LAM_PHI * (phi[0] ** 2)
            dj[-1] = 1.0 / (h * h) + m_eff2[-1] + 3.0 * P28C_LAM_PHI * (phi[-1] ** 2)
            oj = np.full(n_pts - 1, -1.0 / (h * h), dtype=np.float64)
            ab = np.zeros((3, n_pts), dtype=np.float64)
            ab[0, 1:] = oj
            ab[1, :] = dj
            ab[2, :-1] = oj
            phi += sla.solve_banded((1, 1), ab, -f_v)
            phi = np.maximum(phi, P28C_BVP_FLOOR)

        # Solve exact dual-2-form photon SL operator: -d_w((1/Md^2) d_w H) + H = m^2 (1/Md^2) H with Md = 2 phi.
        # Geometric edge mean ze = sqrt(zc[:-1]*zc[1:]) gives exact canonical Schrodinger off-diagonal -1/h^2,
        # cancelling UV lattice dispersion against the uniform-bulk reference operator d0!
        md_c = 2.0 * phi
        zc = 1.0 / (md_c ** 2)
        ze = np.sqrt(zc[:-1] * zc[1:])
        inv_h2 = 1.0 / (h * h)
        diag = np.ones(n_pts, dtype=np.float64)
        diag[1:] += ze * inv_h2
        diag[:-1] += ze * inv_h2
        off = -ze * inv_h2
        isq = 1.0 / np.sqrt(zc)
        ev, vecs = sla.eigh_tridiagonal(diag * isq * isq, off * isq[:-1] * isq[1:])
        ev = np.maximum(ev, 0.0)
        h0_prof = vecs[:, 0] / np.sqrt(zc)
        h0_prof /= float(np.max(np.abs(h0_prof)))
        i_m2 = int(np.argmin(np.abs(wc + 2.0)))
        i_m1 = int(np.argmin(np.abs(wc + 1.0)))
        i_0 = int(np.argmin(np.abs(wc)))
        i_p1 = int(np.argmin(np.abs(wc - 1.0)))
        i_p2 = int(np.argmin(np.abs(wc - 2.0)))
        # Full-grid-cell max flatness across EVERY cell in |w| <= 1 and |w| <= 2 (not just 2 endpoints!)
        core_mask = np.abs(wc) <= 1.0 + 0.5 * h
        half_mask = np.abs(wc) <= 2.0 + 0.5 * h
        flat_core_all = float(np.max(np.abs(np.abs(h0_prof[core_mask]) - 1.0)))
        flat_half_all = float(np.max(np.abs(np.abs(h0_prof[half_mask]) - 1.0)))
        out: Dict[str, float] = {
            "H_s": float(h_s),
            "bvp_resid": f_norm,
            "phi_center": float(phi[n_pts // 2]),
            "phi_bulk_edge": float(phi[-1]),
            "m_gamma": float(math.sqrt(float(ev[0]))),
            "m1_gap": float(math.sqrt(float(ev[1]))),
            "H0_at_minus2": float(abs(h0_prof[i_m2])),
            "H0_at_minus1": float(abs(h0_prof[i_m1])),
            "H0_at_0": float(abs(h0_prof[i_0])),
            "H0_at_plus1": float(abs(h0_prof[i_p1])),
            "H0_at_plus2": float(abs(h0_prof[i_p2])),
            "flatness_core_1_dev": flat_core_all,
            "flatness_halfslab_2_dev": flat_half_all,
        }
        if need_ig:
            # Single transverse dual-photon operator bulk-subtracted Schwinger trace Delta Tr[W(M^2/Lam^2)]
            d0 = np.full(n_pts, 2.0 * inv_h2 + 4.0, dtype=np.float64)
            d0[0] = inv_h2 + 4.0
            d0[-1] = inv_h2 + 4.0
            ev0 = np.maximum(sla.eigh_tridiagonal(d0, np.full(n_pts - 1, -inv_h2, dtype=np.float64), eigvals_only=True), 0.0)
            lam2 = P28C_LAM_IG ** 2
            out["single_op_dtr_vs_gapped_bulk"] = float(np.sum(_schwinger_W(ev / lam2)) - np.sum(_schwinger_W(ev0 / lam2)))
        return out

    slab_scan: Dict[str, Dict[str, float]] = {}
    for hs_v in P28C_HS_SCAN:
        slab_scan[f"Hs_{hs_v:.1f}"] = _solve_3c_nonlinear_slab(
            hs_v, P28C_L_BVP_BASE, P28C_N_BVP_BASE, asym=0.0, need_ig=(hs_v == 8.0)
        )
    hs8_fine = _solve_3c_nonlinear_slab(8.0, P28C_L_BVP_BASE, P28C_N_BVP_FINE, asym=0.0, need_ig=True)
    n_mid_3c = int(round(P28C_N_BVP_BASE * (P28C_L_BVP_MID / P28C_L_BVP_BASE)))
    n_wide_3c = int(round(P28C_N_BVP_BASE * (P28C_L_BVP_WIDE / P28C_L_BVP_BASE)))
    hs8_mid_l30 = _solve_3c_nonlinear_slab(8.0, P28C_L_BVP_MID, n_mid_3c, asym=0.0, need_ig=True)
    hs8_wide_l36 = _solve_3c_nonlinear_slab(8.0, P28C_L_BVP_WIDE, n_wide_3c, asym=0.0, need_ig=True)
    hs8_asym = _solve_3c_nonlinear_slab(8.0, P28C_L_BVP_BASE, P28C_N_BVP_BASE, asym=P28C_ASYM_TEST, need_ig=True)
    hs8_asym_fine = _solve_3c_nonlinear_slab(8.0, P28C_L_BVP_BASE, P28C_N_BVP_FINE, asym=P28C_ASYM_TEST, need_ig=True)

    # Separate condensate decay ratio (phi_center ~ exp(-m_in H_s/2)) from Rayleigh photon-mass scaling
    # (m_gamma ~ C_0 * sqrt(m_in H_s) * M_b * exp(-m_in H_s/2), m_in = sqrt(g_portal - mu_b^2) = 2.0, M_b = 2.0)!
    m_in_code = math.sqrt(P28C_G_PORTAL - P28C_MU_B2)
    m_b_code = 2.0 * math.sqrt(P28C_MU_B2 / P28C_LAM_PHI)
    phi_ratio_4_6 = slab_scan["Hs_6.0"]["phi_center"] / slab_scan["Hs_4.0"]["phi_center"]
    phi_ratio_6_8 = slab_scan["Hs_8.0"]["phi_center"] / slab_scan["Hs_6.0"]["phi_center"]
    mg_ratio_4_6 = slab_scan["Hs_6.0"]["m_gamma"] / slab_scan["Hs_4.0"]["m_gamma"]
    mg_ratio_6_8 = slab_scan["Hs_8.0"]["m_gamma"] / slab_scan["Hs_6.0"]["m_gamma"]
    c0_hs4 = slab_scan["Hs_4.0"]["m_gamma"] / (math.sqrt(m_in_code * 4.0) * m_b_code * math.exp(-0.5 * m_in_code * 4.0))
    c0_hs6 = slab_scan["Hs_6.0"]["m_gamma"] / (math.sqrt(m_in_code * 6.0) * m_b_code * math.exp(-0.5 * m_in_code * 6.0))
    c0_hs8 = slab_scan["Hs_8.0"]["m_gamma"] / (math.sqrt(m_in_code * 8.0) * m_b_code * math.exp(-0.5 * m_in_code * 8.0))

    mg_grid_conv = abs(slab_scan["Hs_8.0"]["m_gamma"] - hs8_fine["m_gamma"]) / slab_scan["Hs_8.0"]["m_gamma"]
    mg_box_24_30_conv = abs(slab_scan["Hs_8.0"]["m_gamma"] - hs8_mid_l30["m_gamma"]) / slab_scan["Hs_8.0"]["m_gamma"]
    mg_box_24_36_conv = abs(slab_scan["Hs_8.0"]["m_gamma"] - hs8_wide_l36["m_gamma"]) / slab_scan["Hs_8.0"]["m_gamma"]
    asym_mg_grid_conv = abs(hs8_asym["m_gamma"] - hs8_asym_fine["m_gamma"]) / hs8_asym["m_gamma"]
    ig_3c_grid_conv = abs(slab_scan["Hs_8.0"]["single_op_dtr_vs_gapped_bulk"] - hs8_fine["single_op_dtr_vs_gapped_bulk"]) / abs(slab_scan["Hs_8.0"]["single_op_dtr_vs_gapped_bulk"])
    ig_3c_box_24_30_conv = abs(slab_scan["Hs_8.0"]["single_op_dtr_vs_gapped_bulk"] - hs8_mid_l30["single_op_dtr_vs_gapped_bulk"]) / abs(slab_scan["Hs_8.0"]["single_op_dtr_vs_gapped_bulk"])
    ig_3c_box_24_36_conv = abs(slab_scan["Hs_8.0"]["single_op_dtr_vs_gapped_bulk"] - hs8_wide_l36["single_op_dtr_vs_gapped_bulk"]) / abs(slab_scan["Hs_8.0"]["single_op_dtr_vs_gapped_bulk"])

    # Order-of-magnitude physical benchmarks at M_b = 10 TeV:
    #   1. Ryutov Proca solar-wind benchmark m_gamma < 10^-18 eV = 10^-27 GeV:
    #      - Naive unit-prefactor log benchmark: 2 * ln(M_b / m_gamma) = 142.76
    #      - Finite-Hs=8 C_0(8) Rayleigh extrapolation: C_0(8) sqrt(x) M_b exp(-x/2) = m_gamma -> x = 147.13
    #      - Note: rayleigh_math_floor_m_gamma_code = 2e-12 is the mathematical min(M_d) floor for clipped
    #        phi >= 1e-12, while double-precision stencil rounding loses resolution well before that floor.
    min_m_in_hs_naive = 2.0 * math.log(P28_THICK_INV_H0_GEV / P28_RYUTOV_MGAMMA_GEV)
    min_m_in_hs_rayleigh = float(
        spo.brentq(
            lambda x: c0_hs8 * math.sqrt(x) * P28_THICK_INV_H0_GEV * math.exp(-0.5 * x) - P28_RYUTOV_MGAMMA_GEV,
            100.0, 200.0,
        )
    )
    #   2. Bulk condensation energy Delta V = mu_b^4 / (4 lam_phi) -> E_crit^{code} = mu_b^2 / sqrt(2 lam_phi) = sqrt(2).
    #      Carry exact dimensionless code ratio E_crit^{code} / (M_b^{code})^2 = sqrt(2)/4 when mapping M_b = 2 -> 10 TeV!
    e_crit_code = P28C_MU_B2 / math.sqrt(2.0 * P28C_LAM_PHI)
    e_crit_over_mb2_ratio = e_crit_code / (m_b_code ** 2)
    e_schwinger_gev2 = (P28_ME_GEV ** 2) / P28_E4
    e_crit_10tev_over_schwinger = (e_crit_over_mb2_ratio * (P28_THICK_INV_H0_GEV ** 2)) / e_schwinger_gev2

    return {
        "sympy_5d_dual_meissner": {
            "hamiltonian_positive_definite_exact": ham_pos_exact,
            "dual_wave_4d_lorentz_exact": dual_wave_lorentz_exact,
            "dr_1form_gauge_inv_exact": dr_1form_gauge_inv_exact,
            "dr_bianchi_consistent_exact": dr_bianchi_exact,
            "dr_interior_source_eq_exact": dr_interior_source_exact,
            "static_confining_bc_derived_exact": bc_3c_derived_exact,
            "bulk_higgs_bc_derived_exact": bc_hg_derived_exact,
            "green_reciprocity_exact": green_reciprocity_exact,
            "ir_4d_coulomb_and_univ_exact": ir_3c_exact,
            "asym_offdiag_g_left": asym_offdiag_g_left,
            "asym_offdiag_g_right": asym_offdiag_g_right,
            "unconfined_mb0_5d_limit_exact": unconf_5d_exact,
            "bulk_higgs_q0_center": hg_q0_center,
            "bulk_higgs_q0_offcenter": hg_q0_off,
            "bulk_higgs_screened_pos_dep_mustfail": hg_screened_pos_dep,
        },
        "realspace_coulomb_scan": coul_scan,
        "p_pot_3c_15_30": float(p_pot_3c_15_30),
        "higgs_spectral_vs_fourier_r1_rel_err": float(higgs_spec_vs_fourier_r1),
        "nonlinear_bvp_slab_scan": slab_scan,
        "hs8_fine": hs8_fine,
        "hs8_mid_l30": hs8_mid_l30,
        "hs8_wide_l36": hs8_wide_l36,
        "hs8_asym_25pct": hs8_asym,
        "hs8_asym_25pct_fine": hs8_asym_fine,
        "phi_decay_ratio_4_6": float(phi_ratio_4_6),
        "phi_decay_ratio_6_8": float(phi_ratio_6_8),
        "m_gamma_decay_ratio_4_6": float(mg_ratio_4_6),
        "m_gamma_decay_ratio_6_8": float(mg_ratio_6_8),
        "c0_rayleigh_hs4": float(c0_hs4),
        "c0_rayleigh_hs6": float(c0_hs6),
        "c0_rayleigh_hs8": float(c0_hs8),
        "m_gamma_grid_conv_rel": float(mg_grid_conv),
        "m_gamma_box_24_30_conv_rel": float(mg_box_24_30_conv),
        "m_gamma_box_24_36_conv_rel": float(mg_box_24_36_conv),
        "asym_m_gamma_grid_conv_rel": float(asym_mg_grid_conv),
        "ig_3c_grid_conv_rel": float(ig_3c_grid_conv),
        "ig_3c_box_24_30_conv_rel": float(ig_3c_box_24_30_conv),
        "ig_3c_box_24_36_conv_rel": float(ig_3c_box_24_36_conv),
        "physical_thresholds_3c": {
            "min_m_in_hs_ryutov_naive_log": float(min_m_in_hs_naive),
            "min_m_in_hs_ryutov_rayleigh_extrap": float(min_m_in_hs_rayleigh),
            "rayleigh_math_floor_m_gamma_code": float(2.0 * P28C_BVP_FLOOR),
            "e_crit_code_benchmark": float(e_crit_code),
            "e_crit_over_mb2_code_ratio": float(e_crit_over_mb2_ratio),
            "e_schwinger_gev2": float(e_schwinger_gev2),
            "e_crit_10tev_over_schwinger": float(e_crit_10tev_over_schwinger),
        },
    }


def _check_p28c(c: Dict[str, Any]) -> bool:
    exp_top = {
        "sympy_5d_dual_meissner", "realspace_coulomb_scan", "p_pot_3c_15_30",
        "higgs_spectral_vs_fourier_r1_rel_err",
        "nonlinear_bvp_slab_scan", "hs8_fine", "hs8_mid_l30", "hs8_wide_l36",
        "hs8_asym_25pct", "hs8_asym_25pct_fine",
        "phi_decay_ratio_4_6", "phi_decay_ratio_6_8",
        "m_gamma_decay_ratio_4_6", "m_gamma_decay_ratio_6_8",
        "c0_rayleigh_hs4", "c0_rayleigh_hs6", "c0_rayleigh_hs8",
        "m_gamma_grid_conv_rel", "m_gamma_box_24_30_conv_rel", "m_gamma_box_24_36_conv_rel",
        "asym_m_gamma_grid_conv_rel",
        "ig_3c_grid_conv_rel", "ig_3c_box_24_30_conv_rel", "ig_3c_box_24_36_conv_rel",
        "physical_thresholds_3c", "passed",
    }
    if not isinstance(c, dict) or set(c.keys()) != exp_top:
        return False
    sy, cs, ss, hf, hm, hw, ha, haf, pt = (
        c["sympy_5d_dual_meissner"], c["realspace_coulomb_scan"], c["nonlinear_bvp_slab_scan"],
        c["hs8_fine"], c["hs8_mid_l30"], c["hs8_wide_l36"],
        c["hs8_asym_25pct"], c["hs8_asym_25pct_fine"], c["physical_thresholds_3c"],
    )
    if not all(isinstance(x, dict) for x in (sy, cs, ss, hf, hm, hw, ha, haf, pt)):
        return False

    exp_sy = {
        "hamiltonian_positive_definite_exact", "dual_wave_4d_lorentz_exact",
        "dr_1form_gauge_inv_exact", "dr_bianchi_consistent_exact", "dr_interior_source_eq_exact",
        "static_confining_bc_derived_exact", "bulk_higgs_bc_derived_exact",
        "green_reciprocity_exact", "ir_4d_coulomb_and_univ_exact",
        "asym_offdiag_g_left", "asym_offdiag_g_right",
        "unconfined_mb0_5d_limit_exact",
        "bulk_higgs_q0_center", "bulk_higgs_q0_offcenter", "bulk_higgs_screened_pos_dep_mustfail",
    }
    if set(sy.keys()) != exp_sy:
        return False
    hg_c_exp = _bulk_higgs_exact_q0(0.0)
    hg_o_exp = _bulk_higgs_exact_q0(0.6)
    g_off_exp = _g_3c_offdiag_exact(1.0, P28C_H_STEP, P28C_MB_STEP, 0.6, -0.6)
    if not (all(_is_bool(sy[k], True) for k in (
                "hamiltonian_positive_definite_exact", "dual_wave_4d_lorentz_exact",
                "dr_1form_gauge_inv_exact", "dr_bianchi_consistent_exact", "dr_interior_source_eq_exact",
                "static_confining_bc_derived_exact", "bulk_higgs_bc_derived_exact",
                "green_reciprocity_exact", "ir_4d_coulomb_and_univ_exact",
                "unconfined_mb0_5d_limit_exact", "bulk_higgs_screened_pos_dep_mustfail"))
            and _is_finite_real(sy["asym_offdiag_g_left"])
            and _is_finite_real(sy["asym_offdiag_g_right"])
            and abs(float(sy["asym_offdiag_g_left"]) - g_off_exp) < 1.0e-12
            and abs(float(sy["asym_offdiag_g_right"]) - g_off_exp) < 1.0e-12
            and _is_finite_real(sy["bulk_higgs_q0_center"])
            and _is_finite_real(sy["bulk_higgs_q0_offcenter"])
            and abs(float(sy["bulk_higgs_q0_center"]) - hg_c_exp) < 1.0e-12
            and abs(float(sy["bulk_higgs_q0_offcenter"]) - hg_o_exp) < 1.0e-12
            and float(sy["bulk_higgs_q0_offcenter"]) < float(sy["bulk_higgs_q0_center"])):
        return False

    # Real-space Coulomb scan checks (recompute exact V_3C & spectral V_Higgs, strict monotonic decrease!)
    exp_rs = {f"r_{rv:.1f}" for rv in P28C_R_LIST}
    exp_crow = {
        "r", "v_3c", "v_3c_quad_conv_rel", "v_3c_over_v4d", "v_3c_over_v5d",
        "v_higgs_mustfail", "v_higgs_quad_conv_rel", "v_higgs_over_v4d",
    }
    if set(cs.keys()) != exp_rs:
        return False
    heff = P28C_H_STEP + 2.0 / P28C_MB_STEP
    v4_bands = {0.2: (4.0, 6.0), 1.0: (1.05, 1.60), 5.0: (1.0, 1.002), 15.0: (1.0 - 1.0e-12, 1.00001), 30.0: (1.0 - 1.0e-12, 1.000001)}
    prev_v3: float | None = None
    prev_vh: float | None = None
    for rv in P28C_R_LIST:
        row = cs[f"r_{rv:.1f}"]
        if not isinstance(row, dict) or set(row.keys()) != exp_crow or not all(_is_finite_real(row[k]) for k in exp_crow):
            return False
        v4_r = 1.0 / (4.0 * math.pi * heff * rv)
        v5_r = 1.0 / (4.0 * (math.pi ** 2) * rv * rv)
        v3_exp = _v_3c_realspace(rv, q_max=40.0)
        vh_exp = _v_higgs_realspace_spectral(rv, t_max=80.0)
        lo_b, hi_b = v4_bands[rv]
        if not (abs(float(row["r"]) - rv) < 1.0e-12
                and float(row["v_3c"]) > 0.0
                and abs(float(row["v_3c"]) - v3_exp) / v3_exp < 1.0e-9
                and _in_range(row["v_3c_quad_conv_rel"], 0.0, 1.0e-9)
                and _in_range(row["v_3c_over_v4d"], lo_b, hi_b)
                and abs(float(row["v_3c_over_v4d"]) - float(row["v_3c"]) / v4_r) / max(float(row["v_3c_over_v4d"]), 1.0e-30) < 1.0e-12
                and abs(float(row["v_3c_over_v5d"]) - float(row["v_3c"]) / v5_r) / max(float(row["v_3c_over_v5d"]), 1.0e-30) < 1.0e-12
                and 0.0 < float(row["v_higgs_mustfail"]) < min(float(row["v_3c"]), v5_r)
                and abs(float(row["v_higgs_mustfail"]) - vh_exp) / vh_exp < 1.0e-9
                and _in_range(row["v_higgs_quad_conv_rel"], 0.0, 1.0e-9)
                and float(row["v_higgs_over_v4d"]) > 0.0
                and abs(float(row["v_higgs_over_v4d"]) - float(row["v_higgs_mustfail"]) / v4_r) / max(float(row["v_higgs_over_v4d"]), 1.0e-30) < 1.0e-12):
            return False
        if prev_v3 is not None and not (float(row["v_3c"]) < prev_v3 and float(row["v_higgs_mustfail"]) < prev_vh):
            return False
        prev_v3 = float(row["v_3c"])
        prev_vh = float(row["v_higgs_mustfail"])

    lr_3c = _safe_log_ratio(float(cs["r_30.0"]["v_3c"]), float(cs["r_15.0"]["v_3c"]))
    if lr_3c is None:
        return False
    p_pot_rec = lr_3c / math.log(2.0)
    rem_hg_chk, _ = spi.quad(
        lambda q_v: q_v * _g_higgs_exact(q_v) - 0.5, 0.0, 80.0, weight="sin", wvar=1.0, limit=400, epsabs=1.0e-13, epsrel=1.0e-12
    )
    vh_four_r1_chk = 1.0 / (4.0 * (math.pi ** 2)) + rem_hg_chk / (2.0 * (math.pi ** 2))
    hg_rel_r1_rec = abs(float(cs["r_1.0"]["v_higgs_mustfail"]) - vh_four_r1_chk) / abs(float(cs["r_1.0"]["v_higgs_mustfail"]))
    if not (abs(float(cs["r_0.2"]["v_3c_over_v5d"]) - 1.0) < 0.05
            and abs(float(cs["r_15.0"]["v_higgs_over_v4d"])) < 1.0e-5
            and abs(float(cs["r_30.0"]["v_higgs_over_v4d"])) < 1.0e-12
            and _is_finite_real(c["p_pot_3c_15_30"])
            and abs(float(c["p_pot_3c_15_30"]) + 1.0) < 1.0e-5
            and abs(float(c["p_pot_3c_15_30"]) - p_pot_rec) < 1.0e-12
            and _in_range(c["higgs_spectral_vs_fourier_r1_rel_err"], 0.0, 1.0e-12)
            and abs(float(c["higgs_spectral_vs_fourier_r1_rel_err"]) - hg_rel_r1_rec) < 1.0e-12):
        return False

    # Nonlinear BVP slab scan checks (enforce 0 < phi_center < 0.5, 0 < m_gamma < m1_gap, bvp_resid <= 1e-12!)
    exp_hs_keys = {f"Hs_{hv:.1f}" for hv in P28C_HS_SCAN}
    exp_bvp_no_ig = {
        "H_s", "bvp_resid", "phi_center", "phi_bulk_edge", "m_gamma", "m1_gap",
        "H0_at_minus2", "H0_at_minus1", "H0_at_0", "H0_at_plus1", "H0_at_plus2",
        "flatness_core_1_dev", "flatness_halfslab_2_dev",
    }
    exp_bvp_ig = exp_bvp_no_ig | {"single_op_dtr_vs_gapped_bulk"}
    if set(ss.keys()) != exp_hs_keys:
        return False

    def _bvp_flat_ok(row: Dict[str, Any], require_sym: bool) -> bool:
        hm2, hm1, h0, hp1, hp2 = (
            float(row["H0_at_minus2"]), float(row["H0_at_minus1"]), float(row["H0_at_0"]),
            float(row["H0_at_plus1"]), float(row["H0_at_plus2"]),
        )
        fc_lb = max(abs(hm1 - 1.0), abs(h0 - 1.0), abs(hp1 - 1.0))
        fh_lb = max(fc_lb, abs(hm2 - 1.0), abs(hp2 - 1.0))
        fc = float(row["flatness_core_1_dev"])
        fh = float(row["flatness_halfslab_2_dev"])
        sym_ok = (abs(hm1 - hp1) < 1.0e-3 and abs(hm2 - hp2) < 1.0e-3) if require_sym else True
        return (
            _in_range(hm2, 0.05, 1.000001)
            and _in_range(hm1, 0.4, 1.000001)
            and _in_range(h0, 0.99, 1.000001)
            and _in_range(hp1, 0.4, 1.000001)
            and _in_range(hp2, 0.05, 1.000001)
            and sym_ok
            and fc >= fc_lb - 1.0e-12
            and fh >= max(fc, fh_lb) - 1.0e-12
        )

    prev_mg: float | None = None
    prev_phi: float | None = None
    for hv in P28C_HS_SCAN:
        row = ss[f"Hs_{hv:.1f}"]
        req_k = exp_bvp_ig if hv == 8.0 else exp_bvp_no_ig
        if not isinstance(row, dict) or set(row.keys()) != req_k or not all(_is_finite_real(row[k]) for k in req_k):
            return False
        if not (abs(float(row["H_s"]) - hv) < 1.0e-12
                and _in_range(row["bvp_resid"], 0.0, 1.0e-12)
                and _in_range(row["phi_bulk_edge"], 0.999, 1.001)
                and _in_range(row["phi_center"], 1.0e-6, 0.5)
                and 0.0 < float(row["m_gamma"]) < float(row["m1_gap"])
                and _in_range(row["m1_gap"], 1.95, 2.05)
                and _in_range(row["flatness_core_1_dev"], 0.0, 0.5)
                and _in_range(row["flatness_halfslab_2_dev"], 0.0, 0.95)
                and _bvp_flat_ok(row, require_sym=True)):
            return False
        if hv == 8.0 and not _in_range(row["single_op_dtr_vs_gapped_bulk"], 0.1, 0.4):
            return False
        if prev_mg is not None and not (float(row["m_gamma"]) < prev_mg and float(row["phi_center"]) < prev_phi):
            return False
        prev_mg = float(row["m_gamma"])
        prev_phi = float(row["phi_center"])

    # Thin wall MUST-FAIL (0.8 < m_gamma < 1.5) vs Thick slab PASS (m_gamma < 5e-3, core < 1e-4, halfslab < 1e-3)
    if not (_in_range(ss["Hs_1.0"]["m_gamma"], 0.8, 1.5)
            and float(ss["Hs_8.0"]["m_gamma"]) < 5.0e-3
            and float(ss["Hs_8.0"]["flatness_core_1_dev"]) < 1.0e-4
            and float(ss["Hs_8.0"]["flatness_halfslab_2_dev"]) < 1.0e-3):
        return False

    for d_ex, is_asym in ((hf, False), (hm, False), (hw, False), (ha, True), (haf, True)):
        if set(d_ex.keys()) != exp_bvp_ig or not all(_is_finite_real(d_ex[k]) for k in exp_bvp_ig):
            return False
        if not (abs(float(d_ex["H_s"]) - 8.0) < 1.0e-12
                and _in_range(d_ex["bvp_resid"], 0.0, 1.0e-12)
                and _in_range(d_ex["phi_center"], 1.0e-6, 1.0e-2)
                and _in_range(d_ex["phi_bulk_edge"], 0.999, 1.001)
                and _in_range(d_ex["m_gamma"], 5.0e-4, 5.0e-3)
                and float(d_ex["m_gamma"]) < float(d_ex["m1_gap"])
                and _in_range(d_ex["single_op_dtr_vs_gapped_bulk"], 0.1, 0.4)
                and _bvp_flat_ok(d_ex, require_sym=(not is_asym))):
            return False
        if is_asym:
            if not (float(d_ex["flatness_core_1_dev"]) < 1.0e-3
                    and float(d_ex["flatness_halfslab_2_dev"]) < 1.0e-2
                    and _in_range(d_ex["m1_gap"], 1.4, 1.9)):
                return False
        else:
            if not (float(d_ex["flatness_core_1_dev"]) < 1.0e-4
                    and float(d_ex["flatness_halfslab_2_dev"]) < 1.0e-3
                    and _in_range(d_ex["m1_gap"], 1.95, 2.05)):
                return False

    # Separate condensate decay ratio (e^-2) vs Rayleigh photon-mass ratio (sqrt(H2/H1) e^-2)
    m_in_code = math.sqrt(P28C_G_PORTAL - P28C_MU_B2)
    m_b_code = 2.0 * math.sqrt(P28C_MU_B2 / P28C_LAM_PHI)
    exp_m2 = math.exp(-2.0)
    ray_46 = math.sqrt(6.0 / 4.0) * exp_m2
    ray_68 = math.sqrt(8.0 / 6.0) * exp_m2
    pr46 = float(ss["Hs_6.0"]["phi_center"]) / float(ss["Hs_4.0"]["phi_center"])
    pr68 = float(ss["Hs_8.0"]["phi_center"]) / float(ss["Hs_6.0"]["phi_center"])
    mr46 = float(ss["Hs_6.0"]["m_gamma"]) / float(ss["Hs_4.0"]["m_gamma"])
    mr68 = float(ss["Hs_8.0"]["m_gamma"]) / float(ss["Hs_6.0"]["m_gamma"])
    c0_4_rec = float(ss["Hs_4.0"]["m_gamma"]) / (math.sqrt(m_in_code * 4.0) * m_b_code * math.exp(-0.5 * m_in_code * 4.0))
    c0_6_rec = float(ss["Hs_6.0"]["m_gamma"]) / (math.sqrt(m_in_code * 6.0) * m_b_code * math.exp(-0.5 * m_in_code * 6.0))
    c0_8_rec = float(ss["Hs_8.0"]["m_gamma"]) / (math.sqrt(m_in_code * 8.0) * m_b_code * math.exp(-0.5 * m_in_code * 8.0))
    mg8 = float(ss["Hs_8.0"]["m_gamma"])
    mgg_rec = abs(mg8 - float(hf["m_gamma"])) / mg8
    mgb30_rec = abs(mg8 - float(hm["m_gamma"])) / mg8
    mgb36_rec = abs(mg8 - float(hw["m_gamma"])) / mg8
    amgg_rec = abs(float(ha["m_gamma"]) - float(haf["m_gamma"])) / float(ha["m_gamma"])
    dtr8 = float(ss["Hs_8.0"]["single_op_dtr_vs_gapped_bulk"])
    igg_rec = abs(dtr8 - float(hf["single_op_dtr_vs_gapped_bulk"])) / abs(dtr8)
    igb30_rec = abs(dtr8 - float(hm["single_op_dtr_vs_gapped_bulk"])) / abs(dtr8)
    igb36_rec = abs(dtr8 - float(hw["single_op_dtr_vs_gapped_bulk"])) / abs(dtr8)

    scalar_keys = (
        "phi_decay_ratio_4_6", "phi_decay_ratio_6_8",
        "m_gamma_decay_ratio_4_6", "m_gamma_decay_ratio_6_8",
        "c0_rayleigh_hs4", "c0_rayleigh_hs6", "c0_rayleigh_hs8",
        "m_gamma_grid_conv_rel", "m_gamma_box_24_30_conv_rel", "m_gamma_box_24_36_conv_rel",
        "asym_m_gamma_grid_conv_rel",
        "ig_3c_grid_conv_rel", "ig_3c_box_24_30_conv_rel", "ig_3c_box_24_36_conv_rel",
    )
    if not all(_is_finite_real(c[k]) for k in scalar_keys):
        return False
    if not (abs(pr46 - exp_m2) / exp_m2 < 5.0e-3
            and abs(pr68 - exp_m2) / exp_m2 < 2.0e-3
            and abs(mr46 - ray_46) / ray_46 < 5.0e-2
            and abs(mr68 - ray_68) / ray_68 < 3.0e-2
            and abs(float(c["phi_decay_ratio_4_6"]) - pr46) < 1.0e-12
            and abs(float(c["phi_decay_ratio_6_8"]) - pr68) < 1.0e-12
            and abs(float(c["m_gamma_decay_ratio_4_6"]) - mr46) < 1.0e-12
            and abs(float(c["m_gamma_decay_ratio_6_8"]) - mr68) < 1.0e-12
            and _in_range(c["c0_rayleigh_hs4"], 0.5, 1.0)
            and _in_range(c["c0_rayleigh_hs6"], 0.5, 1.0)
            and _in_range(c["c0_rayleigh_hs8"], 0.5, 1.0)
            and abs(float(c["c0_rayleigh_hs4"]) - c0_4_rec) < 1.0e-12
            and abs(float(c["c0_rayleigh_hs6"]) - c0_6_rec) < 1.0e-12
            and abs(float(c["c0_rayleigh_hs8"]) - c0_8_rec) < 1.0e-12
            and _in_range(c["m_gamma_grid_conv_rel"], 0.0, 1.0e-2)
            and abs(float(c["m_gamma_grid_conv_rel"]) - mgg_rec) < 1.0e-12
            and _in_range(c["m_gamma_box_24_30_conv_rel"], 0.0, 1.0e-5)
            and abs(float(c["m_gamma_box_24_30_conv_rel"]) - mgb30_rec) < 1.0e-12
            and _in_range(c["m_gamma_box_24_36_conv_rel"], 0.0, 1.0e-5)
            and abs(float(c["m_gamma_box_24_36_conv_rel"]) - mgb36_rec) < 1.0e-12
            and _in_range(c["asym_m_gamma_grid_conv_rel"], 0.0, 1.0e-2)
            and abs(float(c["asym_m_gamma_grid_conv_rel"]) - amgg_rec) < 1.0e-12
            and _in_range(c["ig_3c_grid_conv_rel"], 0.0, 1.0e-2)
            and abs(float(c["ig_3c_grid_conv_rel"]) - igg_rec) < 1.0e-12
            and _in_range(c["ig_3c_box_24_30_conv_rel"], 0.0, 1.0e-6)
            and abs(float(c["ig_3c_box_24_30_conv_rel"]) - igb30_rec) < 1.0e-12
            and _in_range(c["ig_3c_box_24_36_conv_rel"], 0.0, 1.0e-6)
            and abs(float(c["ig_3c_box_24_36_conv_rel"]) - igb36_rec) < 1.0e-12):
        return False

    # Physical thresholds
    exp_pt = {
        "min_m_in_hs_ryutov_naive_log", "min_m_in_hs_ryutov_rayleigh_extrap",
        "rayleigh_math_floor_m_gamma_code",
        "e_crit_code_benchmark", "e_crit_over_mb2_code_ratio",
        "e_schwinger_gev2", "e_crit_10tev_over_schwinger",
    }
    if set(pt.keys()) != exp_pt or not all(_is_finite_real(pt[k]) for k in exp_pt):
        return False
    ry_naive_exp = 2.0 * math.log(P28_THICK_INV_H0_GEV / P28_RYUTOV_MGAMMA_GEV)
    ry_ray_exp = float(
        spo.brentq(
            lambda x: c0_8_rec * math.sqrt(x) * P28_THICK_INV_H0_GEV * math.exp(-0.5 * x) - P28_RYUTOV_MGAMMA_GEV,
            100.0, 200.0,
        )
    )
    ec_exp = P28C_MU_B2 / math.sqrt(2.0 * P28C_LAM_PHI)
    er_exp = ec_exp / (m_b_code ** 2)
    es_exp = (P28_ME_GEV ** 2) / P28_E4
    rat_exp = (er_exp * (P28_THICK_INV_H0_GEV ** 2)) / es_exp
    if not (abs(float(pt["min_m_in_hs_ryutov_naive_log"]) - ry_naive_exp) < 1.0e-12
            and abs(float(pt["min_m_in_hs_ryutov_rayleigh_extrap"]) - ry_ray_exp) < 1.0e-10
            and abs(float(pt["rayleigh_math_floor_m_gamma_code"]) - 2.0 * P28C_BVP_FLOOR) < 1.0e-20
            and abs(float(pt["e_crit_code_benchmark"]) - ec_exp) < 1.0e-12
            and abs(float(pt["e_crit_over_mb2_code_ratio"]) - er_exp) < 1.0e-12
            and abs(float(pt["e_schwinger_gev2"]) - es_exp) / es_exp < 1.0e-12
            and abs(float(pt["e_crit_10tev_over_schwinger"]) - rat_exp) / rat_exp < 1.0e-12):
        return False
    return True


def run_p28c() -> Dict[str, Any]:
    res = _compute_p28c_confining_bulk()
    res["passed"] = False
    res["passed"] = _check_p28c(res)
    return res


# =============================================================================
# SHARED OFFLINE VALIDATOR & RECORD EVALUATION
# =============================================================================

def validate_results(p28a: Dict[str, Any], p28b: Dict[str, Any], p28c: Dict[str, Any]) -> bool:
    if not (_check_p28a(p28a) and _check_p28b(p28b) and _check_p28c(p28c)):
        return False
    if not (_is_bool(p28a.get("passed"), True) and _is_bool(p28b.get("passed"), True) and _is_bool(p28c.get("passed"), True)):
        return False
    return True


def evaluate_record_valid(record: Dict[str, Any]) -> bool:
    exp_rec = {
        "probe_version", "script_sha256", "elapsed_seconds", "warnings_count",
        "all_modules_executed_ok", "n_passed", "n_total", "run_valid", "modules",
    }
    if not isinstance(record, dict) or set(record.keys()) != exp_rec:
        return False
    if record.get("probe_version") != PROBE_VERSION:
        return False
    sha = record.get("script_sha256")
    if not (isinstance(sha, str) and re.fullmatch(r"[0-9a-f]{64}", sha) is not None and sha == compute_script_sha256()):
        return False
    elapsed = record.get("elapsed_seconds")
    if not (_is_finite_real(elapsed) and float(elapsed) >= 0.0):
        return False
    if not (type(record.get("warnings_count")) is int and record["warnings_count"] == 0):
        return False
    if not _is_bool(record.get("all_modules_executed_ok"), True):
        return False
    if not (type(record.get("n_passed")) is int and record["n_passed"] == 3):
        return False
    if not (type(record.get("n_total")) is int and record["n_total"] == 3):
        return False
    if not _is_bool(record.get("run_valid"), True):
        return False
    mods = record.get("modules")
    if not isinstance(mods, dict) or set(mods.keys()) != {"P28A", "P28B", "P28C"}:
        return False
    return validate_results(mods["P28A"], mods["P28B"], mods["P28C"])


def format_stdout_summary(record: Dict[str, Any]) -> str:
    a = record["modules"]["P28A"]
    b = record["modules"]["P28B"]
    c = record["modules"]["P28C"]

    eb = a["exact_3a_base"]
    fl = a["floor_mustfail_dgp"]
    k20 = fl["kk_scan"]["r_20.0"]
    hs = a["hardware_stress_3a"]

    bs = b["box_scan"]
    dg = b["dgp_leakage_mustfail"]
    br = b["brane_only_1c_bridge"]

    sy_c = c["sympy_5d_dual_meissner"]
    cs = c["realspace_coulomb_scan"]
    ss_c = c["nonlinear_bvp_slab_scan"]
    ha = c["hs8_asym_25pct"]
    pt = c["physical_thresholds_3c"]
    max_bvp_res = max(
        [float(ss_c[k]["bvp_resid"]) for k in ss_c]
        + [float(c[k]["bvp_resid"]) for k in ("hs8_fine", "hs8_mid_l30", "hs8_wide_l36", "hs8_asym_25pct", "hs8_asym_25pct_fine")]
    )

    lines: List[str] = [
        "=== PROBE 28 (STAGE 3, MYSTERY #3 PART 1, v4): MICROSCOPIC ORIGIN OF 5D PHOTON CONFINEMENT (3A vs 3B vs 3C) ===",
        f"version={record['probe_version']} | sha256={record['script_sha256'][:16]} | warnings={record['warnings_count']} | "
        f"passed={record['n_passed']}/{record['n_total']} | all_exec_ok={record['all_modules_executed_ok']} | run_valid={record['run_valid']}",
        "Scope: conditional EFT kill-tests of 3A (Z=sech^{2p}), 3B (1-loop 5D fermion polarization), & 3C (gauge-invariant 5D Dubovsky-Rubakov dual-Meissner confining bulk) importing 1C c_grain=16 (Lam_grain=7.695 M_Pl) & Stage-2 Geo-3 fermions. Exact alpha_EM, bimetallic asymmetric-Z static W, beta_alpha WEP, dynamical Volovik q, link origin, absolute G, & two-mouth free fall remain open.",
        "",
        f"[P28A] PASS={a['passed']} | 3A-Exact (Z=sech^4, SymPy={all(a['sympy_poeschl_teller'].values())}): M0^2={eb['ev0']:.1e}, M1^2={eb['ev1']:.5f} (g={a['ev1_grid_conv_rel']:.2e} b={a['ev1_box_conv_rel']:.2e}), gap={eb['ev2_cont']:.4f} | Q_L/Q_R={eb['q_ratio_lr']:.12f} | V(10)/V4D={eb['v_r10_over_v4d']:.6f} (p_F={eb['p_force_10_20']:.6f})",
        f"  3A-Floor MUST-FAIL (f={fl['z_floor']}, C_sm={fl['c_smooth_exact']:.4f}, r_c^sm={fl['r_c_smooth_matched']:.2f}): DGP asymp=({fl['p_pot_4d_dgp_asymp']:.3f}->{fl['p_pot_5d_dgp_asymp']:.3f}), live KK(L=360) p(20->40)={fl['p_pot_kk_l360_20_40']:.3f} (DGP={fl['p_pot_dgp_smooth_20_40']:.3f}), V(20)/V4D={k20['leakage_v_over_v4d']:.4f} (err={k20['kk_l360_vs_dgp_rel_err']:.2e}) | 10kpc/10TeV floor Z_bulk<{fl['galactic_10kpc_zbulk_upper_bound_10tev']:.2e}",
        f"  3A Hardware Walls: 5D g_eff=4pi at |w|/w0=({hs['w_sc_mu_w0_1']:.3f}@mu*w0=1, {hs['w_sc_mu_w0_4']:.3f}@mu*w0=4) | B-melting (B_c^well={hs['b_crit_finite_well_n400']:.5f}@N400, {hs['b_crit_finite_well_n800']:.5f}@N800): v(B=0,0.5,1.2)=({hs['b0_v_peak']:.3f}, {hs['b05_v_peak']:.3f}, {hs['b12_melted_v_peak']:.1e} MELTED!), E=0.5->{hs['e05_enhanced_v_peak']:.3f} | IG: gapless MUST-FAIL div={a['ig_gapless_wide_over_base_ratio']:.3f}x vs gapped dc={eb['dc_ig_vs_gapped_pass']:+.4f} (g={a['ig_gapped_grid_conv_rel']:.2e} b={a['ig_gapped_box_conv_rel']:.2e})",
        "",
        f"[P28B] PASS={b['passed']} | 3B-Bulk MUST-FAIL (5D Geo-3 fermions, Lam=16): exact Z_bulk={b['z_bulk_5d_exact_analytic']:.6e} | 1/e^2(L=8,12,16)=({bs['L_8.0']['inv_e2_total']:.4f}, {bs['L_12.0']['inv_e2_total']:.4f}, {bs['L_16.0']['inv_e2_total']:.4f}), slope_err={b['total_slope_vs_exact_rel_err']:.2e}",
        f"  3B-Bulk 5D Leakage Benchmarks: thin-brane r_c={dg['rc_dgp_zero_mom_code']:.4f} ({dg['rc_over_h0']:.3f}*H0), V(10*H0)/V4D={dg['v_dgp_over_v4d_at_10h0']:.4f} | cutoff-1C={dg['rc_phys_cutoff_matched_1c_m']:.2e} m, thick-10TeV={dg['rc_phys_thickness_matched_10tev_m']:.2e} m, e-log={dg['rc_phys_electron_log_benchmark_m']:.2e} m (all microscopic!)",
        f"  3B Excess & Bridge: bulk-sub d_brane={bs['L_12.0']['brane_excess_inv_e2']:.6f} (g={b['d_brane_grid_conv_rel']:.2e} b={b['d_brane_box_conv_rel']:.2e}) vs isolated zero-mode={bs['L_12.0']['zero_mode_only_inv_e2']:.6f} | 1C Lam_g={br['lam_grain_gev']:.2e} GeV -> 1/alpha_per_e-Dirac={br['inv_alpha_em_per_electron_mass_dirac']:.2f} (137 at sum Q^2={br['sum_q2_needed_for_137']:.2f})",
        "",
        f"[P28C] PASS={c['passed']} | 3C Gauge-Inv Dubovsky-Rubakov SymPy: H>=0={sy_c['hamiltonian_positive_definite_exact']}, 4DLor={sy_c['dual_wave_4d_lorentz_exact']}, 1FormInv={sy_c['dr_1form_gauge_inv_exact']}, Bianchi={sy_c['dr_bianchi_consistent_exact']}, SrcPDE={sy_c['dr_interior_source_eq_exact']}, BC_3C={sy_c['static_confining_bc_derived_exact']}, Recip={sy_c['green_reciprocity_exact']}, IR_4D+Univ={sy_c['ir_4d_coulomb_and_univ_exact']}, Mb->0_5D={sy_c['unconfined_mb0_5d_limit_exact']} | Bulk-Higgs MUST-FAIL screened+pos-dep={sy_c['bulk_higgs_screened_pos_dep_mustfail']} (G0: {sy_c['bulk_higgs_q0_center']:.4f} vs {sy_c['bulk_higgs_q0_offcenter']:.4f})",
        f"  3C Real-Space Coulomb (H=2, Mb=2 -> Heff=3): r=0.2 V/V5D={cs['r_0.2']['v_3c_over_v5d']:.4f} | r=5,15,30 V/V4D=({cs['r_5.0']['v_3c_over_v4d']:.6f}, {cs['r_15.0']['v_3c_over_v4d']:.6f}, {cs['r_30.0']['v_3c_over_v4d']:.6f}), p_pot={c['p_pot_3c_15_30']:.6f} | Spectral Bulk-Higgs MUST-FAIL V(15,30)/V4D=({cs['r_15.0']['v_higgs_over_v4d']:.2e}, {cs['r_30.0']['v_higgs_over_v4d']:.2e})",
        f"  3C Nonlinear BVP (max_res={max_bvp_res:.1e}): thin Hs=1 MUST-FAIL m_gam={ss_c['Hs_1.0']['m_gamma']:.4f} | thick Hs=4,6,8 m_gam=({ss_c['Hs_4.0']['m_gamma']:.2e}, {ss_c['Hs_6.0']['m_gamma']:.2e}, {ss_c['Hs_8.0']['m_gamma']:.2e}) [g={c['m_gamma_grid_conv_rel']:.2e} b30={c['m_gamma_box_24_30_conv_rel']:.1e} b36={c['m_gamma_box_24_36_conv_rel']:.1e}] | phi_r={c['phi_decay_ratio_6_8']:.5f} (e^-2={math.exp(-2.0):.5f}), mg_r={c['m_gamma_decay_ratio_6_8']:.5f} (Rayleigh={math.sqrt(8.0/6.0)*math.exp(-2.0):.5f}, C0={c['c0_rayleigh_hs8']:.3f})",
        f"  3C Full-Grid Flatness, Single-Op Trace, & 10TeV Bench: Hs=8 core(|w|<=1) dev={ss_c['Hs_8.0']['flatness_core_1_dev']:.2e}, 25% asym dev=({ha['flatness_core_1_dev']:.2e}@|w|<=1, {ha['flatness_halfslab_2_dev']:.2e}@|w|<=2, g_mg={c['asym_m_gamma_grid_conv_rel']:.2e}) | single-op dTr={ss_c['Hs_8.0']['single_op_dtr_vs_gapped_bulk']:+.6f} (g={c['ig_3c_grid_conv_rel']:.2e}, L24->30={c['ig_3c_box_24_30_conv_rel']:.1e}, L24->36={c['ig_3c_box_24_36_conv_rel']:.1e}) | Ryutov bench m_in*Hs>={pt['min_m_in_hs_ryutov_rayleigh_extrap']:.1f} (log {pt['min_m_in_hs_ryutov_naive_log']:.1f}), E_crit/E_S={pt['e_crit_10tev_over_schwinger']:.2e}",
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    t0 = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught_warnings:
        warnings.simplefilter("always")
        p28a = run_p28a()
        p28b = run_p28b()
        p28c = run_p28c()
    elapsed = time.perf_counter() - t0
    warnings_count = len(caught_warnings)

    n_passed = sum(1 for m in (p28a, p28b, p28c) if m.get("passed") is True)
    record: Dict[str, Any] = {
        "probe_version": PROBE_VERSION,
        "script_sha256": compute_script_sha256(),
        "elapsed_seconds": float(elapsed),
        "warnings_count": int(warnings_count),
        "all_modules_executed_ok": True,
        "n_passed": int(n_passed),
        "n_total": 3,
        "run_valid": False,
        "modules": {
            "P28A": p28a,
            "P28B": p28b,
            "P28C": p28c,
        },
    }
    record["run_valid"] = bool(validate_results(p28a, p28b, p28c) and warnings_count == 0)
    if not evaluate_record_valid(record):
        record["run_valid"] = False

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_JSON.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    summary = format_stdout_summary(record)
    STDOUT_TXT.write_text(summary, encoding="utf-8")
    print(summary, end="")
    return 0 if record["run_valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
