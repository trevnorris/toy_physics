#!/usr/bin/env python3
"""
Probe 27 (Stage 3, Mystery #2, v5): Slab Bending (W = 0) and Thickness Rigidity
(|alpha_w| < 10^-16) in Hybrid Candidate 1C — Bulk-Subtracted 5D Induced
Gravity, Self-Consistent Separation vs. Dilation Radion Couplings, Local-Clock
Bulk Balance, Domain-Wall Breathing Gap, and Inviscid vs. Metric-Coupled
Shear-Elastic 4D Bulk Dynamics + TEGR GW Coupling.

Scope note: These modules establish conditional EFT derivations, spectral
identities, and structural kill-walls linking Hybrid Candidate 1C (Probe 26)
to our 5D Geometry-3 slab (Probes 22, 25, 26). Probe 27 imports Probe 26's
fixed-g_4 = pi^2/2 1C grain-condensate coefficient (+16.0 in units of
Lam_grain^2/(192 pi^2)) and Stage-2's Geometry-3 confinement profiles Z(w) and
M(w). P27A varies the Levi-Civita curvature-coupled action F(sigma) R (since
R = -T + B, a teleparallel realization requires specifying the F(sigma) B
boundary-term coupling). P27C's GW shear test verifies the bulk wave equation
and w = 0 Israel junction condition alpha_s = 8 mu_5 / M_Pl^2 for a 5D
metric-coupled (continuous-h_ij) shear-elastic bulk action in SymPy (distinct
from a purely kinematic no-slip displacement condition u_i(z,0), which does not
source h_xy without specifying metric-strain coupling; the inviscid luminal
limit is a vanishing-traction / ideal-fluid bulk with no dynamical bulk TT
shear field). The microscopic origin of the SO(3,1) link connection, the
absolute value of G, the microscopic origin of Z(w) and alpha_EM (Mystery #3),
static bending under asymmetric Z(w) matter, dynamical Volovik q selection
(Mystery #4), and 0PN free fall of two draining mouths remain open.

Modules and paired PASS / MUST-FAIL controls:

  P27B — 5D Bulk-Subtracted Induced Gravity & 1C Scale-Separation Dilution
         (run first to hand BOTH matched deformation pairs to P27A):
    1. Live SUSY-factorized odd-grid spectral Geometry-3 bilayer Dirac solver:
       measures BOTH matching fermion mass derivatives directly from the same
       operator (anchored to the analytic Jackiw-Rebbi overlap integral):
         - Pure wall-separation breathing (fixed wall width & M_bulk):
           beta_m_sep = d ln(m_0)/d ln(H_0) ~ -5.2013 (grid & box converged).
         - Joint geometric dilation (all widths * s, M_bulk / s):
           beta_m_joint ~ -1.0007 (exact continuum dilation = -1.0!).
    2. Unsubtracted slab-envelope 5D photon KK sum (MUST-FAIL: linear negative
       Weyl runaway with continuum slope -H_slab/sqrt(pi) = -1.80541 ->
       -Lam^3 H_0 UV catastrophe that overwhelms 1C's +16.0 for thick branes)
       vs. exact resting-5D-bulk-subtracted Krein spectral trace (ZERO
       arbitrary slab mask; rectangular Q gives one Neumann zero mode in each
       box and identical positive spectra for Q^T Q, Q Q^T, reducing the photon
       weight to -3 times the relative Dirichlet trace with negligible finite-box
       endpoint term [s]):
         Delta c_ph(Lam) = -4 Tr[W(H_A/Lam^2) - W(H_A0/Lam^2)]
                           +1 Tr[W(H_w/Lam^2) - W(H_w0/Lam^2)]
         Delta c_f1(Lam) = +2 Tr[W(H_f/Lam^2) - W(H_f0/Lam^2)].
    3. Joint geometric dilation vs. pure wall-separation breathing derivatives
       d(Delta c)/d ln(H) (base-grid H_+- sums serialized across all cutoffs,
       plus fine/wide H_+- sums at Lam_ref = 16; base box L_ph=32 gives
       xiH_sep = -3.67e-5, wide L_ph=48 gives -3.72e-5, 1/D_ext^3 Richardson
       infinite-line estimate ~ -3.74e-5), plus consistent thick-brane Planck
       matching (Lam_grain/M_Pl = sqrt(96 pi^2 / 16.0) = 7.69530) reporting
       BOTH the joint AND pure-separation 10 TeV extrapolations and BOTH
       minimally coupled (beta_src = 0) massless Brans-Dicke floors
       (metric-slip xi_H^2/1e-16 vs. thickness-strain |xi_H|/1e-16) separately.

  P27A — Bulk-Pressure WEP Trap, Illustrative Domain-Wall Gap, & Live 3D
         Coupled Spherical F(sigma)R + Radion + Matter BVP (Matched Pairs!):
    1. Raw SymPy equilibrium variation: non-redshifted external bulk clamp
       gives alpha_w_clamp = +P_b / (H_0 eps'') (suppressed if eps'' grows at
       fixed P_b; O(1) benchmark P_b = H_0 eps'' gives alpha_w = +1.0 and
       WEP shift da/g = beta_m_sep * alpha_w = -5.20 in Probe 22's signed
       strain convention), whereas local-clock shared lapse (or self-bound
       P_b = 0) gives identically alpha_w(const Phi) == 0.
    2. Illustrative 1D self-bound phi^4 kink SL spectrum (N=400 vs 800; note:
       single-kink benchmark, not a computed gap for Geo-3 bilayer separation):
       translation zero mode ev_W -> 0 (4.00x O(dw^2) convergence) and gapped
       shape/breathing mode ev_H = 3/2 = 0.75 m_bulk^2 below continuum 2.0.
    3. Raw 4x4 SymPy derivation of 3-field curvature-coupled F(sigma) R +
       massive radion + matter (proving K_eff = K_H + (3/2) xi_H^2 M_Pl^2,
       m_eff^2 = (K_H / K_eff) m_H^2, pure BD gamma_PPN = (1+w_BD)/(2+w_BD),
       and universal 1/k^2 residue) + live 3D spherical coupled BVP (N_r = 600
       vs 1200) run on BOTH self-consistent deformation pairs from P27B:
         - Separation pair (beta_m_sep ~ -5.20, base-box xiH_sep(16) ~ -3.67e-5):
           m_H = 0 MUST-FAIL has small metric slip (gamma ~ 1.0004) YET O(1)
           WEP crash (eta_WEP ~ +1.93, |sigma/Phi| ~ 10.4); benchmark gapped
           m_H = 2.0, r = 10 PASS (gates: |gamma-1|<1e-7, |eta|<5e-5,
           |sigma/Phi|<5e-7) screens to |gamma-1| ~ 5e-12, eta_WEP = 1.67e-5,
           |sigma/Phi| = 1.53e-7 (Eotvos-ratio error vs asymptotic Yukawa
           0.46% base -> 0.12% fine, 4.00x O(dr^2)).
         - Joint-dilation pair (beta_m_joint ~ -1.00, xiH_joint(16) ~ -0.0660):
           m_H = 0 MUST-FAIL breaks BOTH gamma_PPN (~ 1.135) and eta_WEP
           (~ +1.01); benchmark gapped m_H = 2.0, r = 10 PASS screens to
           |gamma-1| ~ 2e-9, eta_WEP = 6.24e-7, |sigma/Phi| = 2.97e-8
           (Eotvos-ratio error 0.46% base -> 0.11% fine).
         - Strictly matched physical-scale table WITH explicit source geometry
           (exact metric ratio |sigma/Phi| = |q / (1 - xi q / 2)|):
           reports nuclear contact strain |sigma_nuc|, uniform-sphere zero-gap
           surface |sigma/Phi|_surf on r_EW = 38.6 um (10 TeV: 0.0465 joint /
           0.242 sep; 1 m sphere would still be 6.9e-11 / 3.6e-10) AND Earth
           R = 6371 km (1.71e-24 joint / 8.88e-24 sep), plus vacuum-gap
           exponents at d = 1 fm (m_eff * 1 fm = 2.85e+4 joint / 5.07e+4 sep).
           Quantitatively at 10 TeV, |sigma/Phi| < 1e-16 holds for zero-gap
           uniform spheres of radius R > 830 m (joint) / 1.9 km (sep) (such as
           Earth), or across a vacuum gap exceeding ~33.8 (joint) / 35.4 (sep)
           screening lengths outside a 38.6 um sphere (e.g. d = 1 fm >> 1e-18 m),
           whereas the thin Lam*H0=32 Planck slice gives 1.28e-59 even at zero
           gap on a 38.6 um sphere.

  P27C — Inviscid vs. Metric-Coupled Elastic 4D Bulk Coupled to Brane Bending
         (W), Breathing (delta H), and In-Plane TEGR Gravitational Waves:
    1. Raw 4+1D linearized acoustic bulk-fluid + brane kinematic BCs (equal
       exterior half-space impedances): proves w-parity decoupling and added
       masses Delta M_W = 2 rho_b / kappa_b, Delta M_H = rho_b / (2 kappa_b).
       Live 1D-w finite-volume FD bulk solver (base vs fine & L_w = 12 vs 18):
         - Super-stiff bulk (c_b = 10 c, PASS): trapped sub-bulk-sonic flexural
           mode (Im(omega) = 0), low-k omega ~ sqrt(sig/(2 rho_b)) k^(3/2);
           finite-box (L_w=12: om=0.02823, Madd=49.2x) and half-space
           (om=0.02800, Madd=50.0x) reported side-by-side on matched exteriors.
         - Homogeneous (k = 0) gapped breathing mode: outgoing radiative
           damping Im(omega_H) = -1.25 < 0 into finite-c_b bulk.
         - Soft bulk (c_b = 0.5 c < c_brane, MUST-FAIL): exhibits BOTH a
           slowed real trapped branch (omega = 0.4957 < c_b k) AND a leaky
           Cherenkov resonance (omega = 0.9977 - 0.1151 i).
    2. Static (omega = 0) 2D Navier-Lame bulk BVP in raw SymPy (free-slip and
       no-slip): universal incompressible K_el = 4 mu_b |k| (suppresses nonzero-k
       static dimples by exact ratio sig |k| / (4 mu_b + sig |k|), with small-k
       limit sig |k| / (4 mu_b), while growing as 1/|k| as k -> 0 with zero
       restoring stiffness at exact uniform k = 0 translation); pure inviscid
       fluid (mu_b = 0) has K_el = 0 (static W = 0 under Geo-3's asymmetric
       Z(w) remains open for Mystery #3).
    3. Coupled 5D bulk + brane-TEGR GW propagation (SymPy bulk-EOM & Israel
       junction verification):
         - Inviscid superfluid bulk (ideal fluid with no dynamical bulk TT shear
           field / vanishing-traction limit mu_5 -> 0+, rho_5 -> 0+, PASS):
           zero linear TT volume strain (d sqrt(g_3) = 0) and zero shear stress
           -> resting unforced bulk admits delta p = 0, delta v = 0, preserving
           exact c_GW^2 = 1.0 (vs. traceful MUST-FAIL d sqrt(g_3) = -3 Psi).
         - Metric-coupled (continuous-h_ij) 5D shear-elastic bulk action
           (mu_5 > 0, Israel junction alpha_s = 8 mu_5 / M_Pl^2, evaluated at
           conditional benchmark k = 1, alpha_s = 0.2): breaks c_GW = 1 BOTH
           ways — dispersive superluminal phase & group speed for c_T = 5 > c
           (v_ph^2 = 1.1952, v_g = 1.0043 > 1) and outgoing Cherenkov shear
           damping for c_T = 0.5 < c (omega = 0.9746 - 0.1729 i).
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
import scipy.linalg as sla
import scipy.optimize as spo
import scipy.sparse as sps
import scipy.sparse.linalg as spsla
import scipy.special as spsp
import sympy as sp

SCRIPT_PATH = Path(__file__).resolve()
REPO_ROOT = SCRIPT_PATH.parents[3]
RESULTS_DIR = REPO_ROOT / "research" / "substructure_gates" / "results"
RESULTS_JSON = RESULTS_DIR / "probe27_3d_stage3_slab_rigidity_1c_results.json"
STDOUT_TXT = RESULTS_DIR / "probe27_3d_stage3_slab_rigidity_1c_stdout.txt"

PROBE_VERSION = "probe27_v5"

# Exact Probe 25 / Probe 26 Geometry-3 slab & 1C condensate parameters
P27_GEO3_HSLAB = 3.2
P27_GEO3_EDGEW = 0.12
P27_GEO3_ASYMW = 0.35
P27_GEO3_ZBULK = 1.0e-3
P27_GEO3_H0 = 2.0
P27_GEO3_DW = 0.20
P27_GEO3_M_BULK = 2.6
P27_G4_1C = 0.5 * (math.pi ** 2)
P27_C_GRAIN_1C = 8.0 * (math.pi ** 2) / P27_G4_1C  # Exact fixed-g4 Probe 26 condensed 1C weight 2 N_chi W = 16.0
P27_LAM_LIST = (4.0, 8.0, 16.0, 32.0, 64.0)
P27_LAM_REF = 16.0
# Gapless 5D bulk photon needs a wide exterior box (L_ph = 32 -> 48, exterior margin 4.5..7.0 H_slab)
# so the 1/(L-H)^3 exterior-cavity Casimir image tail does not distort/flip xiH_sep; the gapped
# 5D bilayer fermion (M_bulk = 2.6) is already exponentially converged at L_f = 8 -> 10, while
# N_f = 441 -> 521 keeps Nyquist k_max well above Lam = 64.
P27_LDOM_PH_BASE = 32.0
P27_LDOM_PH_WIDE = 48.0
P27_NSL_BASE = 3200
P27_NSL_FINE = 4800
P27_LDOM_F_BASE = 8.0
P27_LDOM_F_WIDE = 10.0
P27_NF_BASE = 441
P27_NF_FINE = 521
P27_DH_REL = 0.01

# Physical reference scales (GeV) with CONSISTENT thick-brane bulk-subtracted Planck matching!
# In the thick-brane bulk-subtracted limit (Lam H0 >> 1), c_tot -> c_grain_1c = 16.0,
# so Lam_grain / M_Pl_red = sqrt(96 pi^2 / 16.0) = sqrt(6) * pi = 7.69529898...
P27_MPL_RED_GEV = 2.435e18
P27_LAM_GRAIN_OVER_MPL_SUB = math.sqrt(96.0 * (math.pi ** 2) / P27_C_GRAIN_1C)
P27_THICK_INV_H0_GEV = 1.0e4  # 10 TeV brane scale (Probe 25 benchmark)
P27_RHO_NUC_GEV4 = 0.2 ** 4
P27_EOTWASH_M = 38.6e-6
P27_EARTH_RADIUS_M = 6.371e6
P27_VAC_GAP_FM_M = 1.0e-15
P27_HBARC_GEV_M = 1.973269804e-16

# P27A BVP & kink parameters
P27A_KINK_L = 10.0
P27A_KINK_N_BASE = 400
P27A_KINK_N_FINE = 800
P27A_BVP_RMAX = 25.0
P27A_BVP_NR_BASE = 600
P27A_BVP_NR_FINE = 1200
P27A_BVP_RS = 1.0
P27A_BVP_R_EXT = 10.0
P27A_BVP_MH = 2.0

# P27C bulk-brane dynamics parameters
P27C_RHO_S = 1.0
P27C_SIG_B = 1.0
P27C_RHO_B = 5.0
P27C_CB_STIFF = 10.0
P27C_CB_SOFT = 0.5
P27C_RHO_B_SOFT = 0.2
P27C_LW_BASE = 12.0
P27C_LW_WIDE = 18.0
P27C_NW_BASE = 240
P27C_NW_FINE = 480
P27C_K_LIST = (0.2, 0.5, 1.0, 2.0)
P27C_EL_ALPHA_S = 0.2
P27C_EL_CT_STIFF = 5.0
P27C_EL_CT_SOFT = 0.5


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


def compute_script_sha256() -> str:
    return hashlib.sha256(SCRIPT_PATH.read_bytes()).hexdigest()


def _schwinger_W(x: np.ndarray) -> np.ndarray:
    """Exact Schwinger proper-time induced-gravity weight W(x) = exp(-x) - x * E_1(x)."""
    arr = np.asarray(x, dtype=np.float64)
    out = np.ones_like(arr)
    mask = arr > 1.0e-14
    xm = arr[mask]
    out[mask] = np.exp(-xm) - xm * spsp.exp1(xm)
    return out


# =============================================================================
# SHARED GEOMETRY-3 5D OPERATORS (EXACT PROBE 25/26 PROFILES)
# =============================================================================

def _slab_envelope(w: np.ndarray, h_slab: float = P27_GEO3_HSLAB, edge_w: float = P27_GEO3_EDGEW) -> np.ndarray:
    return 0.5 * (np.tanh((w + 0.5 * h_slab) / edge_w) - np.tanh((w - 0.5 * h_slab) / edge_w))


def _Z_geo3_profile(
    w: np.ndarray,
    h_slab: float = P27_GEO3_HSLAB,
    edge_w: float = P27_GEO3_EDGEW,
    asym_w: float = P27_GEO3_ASYMW,
    uniform_bulk: bool = False,
) -> np.ndarray:
    if uniform_bulk:
        return np.full_like(w, P27_GEO3_ZBULK)
    env = _slab_envelope(w, h_slab=h_slab, edge_w=edge_w)
    asym = 1.0 + 0.5 * np.tanh(w / asym_w)
    return P27_GEO3_ZBULK + (asym - P27_GEO3_ZBULK) * env


def _M_geo3_profile(
    w: np.ndarray,
    h0: float = P27_GEO3_H0,
    dw: float = P27_GEO3_DW,
    m_bulk: float = P27_GEO3_M_BULK,
    uniform_bulk: bool = False,
) -> np.ndarray:
    if uniform_bulk:
        return np.full_like(w, -m_bulk)
    xp = (w + 0.5 * h0) / dw
    xm = (w - 0.5 * h0) / dw
    return m_bulk * (np.tanh(xp) - np.tanh(xm) - 1.0)


def _solve_geo3_photon_susy(
    l_dom: float,
    n_sl: int,
    h_slab: float = P27_GEO3_HSLAB,
    edge_w: float = P27_GEO3_EDGEW,
    asym_w: float = P27_GEO3_ASYMW,
    uniform_bulk: bool = False,
    need_vecs: bool = False,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Cell-centered finite-volume SUSY Sturm-Liouville pair for 5D U(1) gauge field
    L = -(1/4) Z(w) F_{MN} F^{MN} on [-l_dom/2, +l_dom/2]:
      - Transverse 4D photon A_mu^perp (Neumann BC): H_A = Q^T Q (1 zero mode M_0 = 0, weight -4)
      - Longitudinal Stueckelberg A_w (Dirichlet BC): H_w = Q Q^T (isospectral M_n > 0, weight +1)
    Because both slab and uniform-bulk Neumann boxes carry one zero mode and H_A, H_w share
    identical positive spectra, the relative trace reduces to -3 Tr[W(H_w/Lam^2) - W(H_w0/Lam^2)].
    """
    h = l_dom / float(n_sl)
    wc = -0.5 * l_dom + (np.arange(n_sl, dtype=np.float64) + 0.5) * h
    we = -0.5 * l_dom + np.arange(n_sl + 1, dtype=np.float64) * h
    Zc = _Z_geo3_profile(wc, h_slab=h_slab, edge_w=edge_w, asym_w=asym_w, uniform_bulk=uniform_bulk)
    Ze = _Z_geo3_profile(we, h_slab=h_slab, edge_w=edge_w, asym_w=asym_w, uniform_bulk=uniform_bulk)

    inv_h2 = 1.0 / (h * h)
    diag = np.zeros(n_sl, dtype=np.float64)
    diag[1:] += Ze[1:-1] * inv_h2
    diag[:-1] += Ze[1:-1] * inv_h2
    off = -Ze[1:-1] * inv_h2

    inv_sq = 1.0 / np.sqrt(Zc)
    d_sym = diag * inv_sq * inv_sq
    o_sym = off * inv_sq[:-1] * inv_sq[1:]
    if need_vecs:
        ev, vecs = sla.eigh_tridiagonal(d_sym, o_sym)
        evA = np.maximum(ev, 0.0)
        w_env = _slab_envelope(wc, h_slab=h_slab, edge_w=edge_w)
        P_slab = np.sum(w_env[:, None] * (vecs ** 2), axis=0)
    else:
        ev = sla.eigh_tridiagonal(d_sym, o_sym, eigvals_only=True)
        evA = np.maximum(ev, 0.0)
        P_slab = np.zeros(0, dtype=np.float64)
    if abs(float(ev[0])) > 1.0e-8 or float(ev[1]) <= 1.0e-4:
        raise RuntimeError(f"Unexpected Geo-3 photon SL spectrum: ev0={ev[0]}, ev1={ev[1]}")
    return evA, evA[1:], P_slab, wc, Zc


def _fourier_diff_matrix_odd(n_pts: int, l_dom: float) -> Tuple[np.ndarray, np.ndarray]:
    w_grid = -0.5 * l_dom + (np.arange(n_pts, dtype=np.float64) + 0.5) * (l_dom / float(n_pts))
    dw = l_dom / float(n_pts)
    k_grid = 2.0 * math.pi * np.fft.fftfreq(n_pts, d=dw)
    F_mat = np.fft.fft(np.eye(n_pts, dtype=np.complex128), axis=0) / math.sqrt(float(n_pts))
    Dw = np.real(F_mat.conj().T @ np.diag(1j * k_grid) @ F_mat)
    return w_grid, Dw


def _solve_geo3_fermion_susy(
    l_dom: float,
    n_f: int,
    h0: float = P27_GEO3_H0,
    dw: float = P27_GEO3_DW,
    m_bulk: float = P27_GEO3_M_BULK,
    uniform_bulk: bool = False,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Exact SUSY-factorized 5D bilayer Dirac squared operator on an odd spectral
    grid (zero fermion doubling): A = D_w + diag(M(w)), H_L = A^T A, H_R = A A^T.
    """
    n_odd = n_f if (n_f % 2 == 1) else (n_f + 1)
    wf, Dw = _fourier_diff_matrix_odd(n_odd, l_dom)
    Mw = _M_geo3_profile(wf, h0=h0, dw=dw, m_bulk=m_bulk, uniform_bulk=uniform_bulk)
    A_op = Dw + np.diag(Mw)
    ev_L = sla.eigvalsh(A_op.T @ A_op)
    ev_R = sla.eigvalsh(A_op @ A_op.T)
    if float(ev_L[0]) < -1.0e-10 or float(np.max(np.abs(ev_L - ev_R))) > 1.0e-8:
        raise RuntimeError(f"Unexpected Geo-3 fermion spectrum: ev0={ev_L[0]}, LR_diff={np.max(np.abs(ev_L - ev_R))}")
    return np.maximum(ev_L, 0.0), wf, Mw


# =============================================================================
# MODULE P27B: 5D BULK-SUBTRACTED INDUCED GRAVITY & 1C SCALE-SEPARATION DILUTION
# =============================================================================

def _compute_p27b_bulk_subtracted_geo3() -> Dict[str, Any]:
    # --- 1. Live bilayer fermion mass derivatives for BOTH pure separation AND joint dilation ---
    def _measure_beta_m_pair(l_dom: float, n_f: int) -> Dict[str, float]:
        ev0, _, _ = _solve_geo3_fermion_susy(l_dom, n_f, h0=P27_GEO3_H0, dw=P27_GEO3_DW, m_bulk=P27_GEO3_M_BULK)
        # Pure wall-separation breathing (fixed dw, M_bulk)
        ev_sp, _, _ = _solve_geo3_fermion_susy(l_dom, n_f, h0=P27_GEO3_H0 * (1.0 + P27_DH_REL), dw=P27_GEO3_DW, m_bulk=P27_GEO3_M_BULK)
        ev_sm, _, _ = _solve_geo3_fermion_susy(l_dom, n_f, h0=P27_GEO3_H0 * (1.0 - P27_DH_REL), dw=P27_GEO3_DW, m_bulk=P27_GEO3_M_BULK)
        # Joint geometric dilation (h0 * s, dw * s, M_bulk / s -> continuum exact beta_m = -1)
        ev_jp, _, _ = _solve_geo3_fermion_susy(l_dom, n_f, h0=P27_GEO3_H0 * (1.0 + P27_DH_REL), dw=P27_GEO3_DW * (1.0 + P27_DH_REL), m_bulk=P27_GEO3_M_BULK / (1.0 + P27_DH_REL))
        ev_jm, _, _ = _solve_geo3_fermion_susy(l_dom, n_f, h0=P27_GEO3_H0 * (1.0 - P27_DH_REL), dw=P27_GEO3_DW * (1.0 - P27_DH_REL), m_bulk=P27_GEO3_M_BULK / (1.0 - P27_DH_REL))
        m0 = math.sqrt(float(ev0[0]))
        m_sp, m_sm = math.sqrt(float(ev_sp[0])), math.sqrt(float(ev_sm[0]))
        m_jp, m_jm = math.sqrt(float(ev_jp[0])), math.sqrt(float(ev_jm[0]))
        return {
            "m0": m0,
            "m_sep_plus": m_sp,
            "m_sep_minus": m_sm,
            "beta_m_sep": (math.log(m_sp) - math.log(m_sm)) / (2.0 * P27_DH_REL),
            "m_joint_plus": m_jp,
            "m_joint_minus": m_jm,
            "beta_m_joint": (math.log(m_jp) - math.log(m_jm)) / (2.0 * P27_DH_REL),
        }

    bm_base = _measure_beta_m_pair(P27_LDOM_F_BASE, P27_NF_BASE)
    bm_fine = _measure_beta_m_pair(P27_LDOM_F_BASE, P27_NF_FINE)
    n_f_wide = int(round(P27_NF_BASE * (P27_LDOM_F_WIDE / P27_LDOM_F_BASE))) | 1
    bm_wide = _measure_beta_m_pair(P27_LDOM_F_WIDE, n_f_wide)

    beta_m_sep_grid_conv = abs(bm_base["beta_m_sep"] - bm_fine["beta_m_sep"]) / abs(bm_base["beta_m_sep"])
    beta_m_sep_box_conv = abs(bm_base["beta_m_sep"] - bm_wide["beta_m_sep"]) / abs(bm_base["beta_m_sep"])
    beta_m_joint_grid_conv = abs(bm_base["beta_m_joint"] - bm_fine["beta_m_joint"]) / abs(bm_base["beta_m_joint"])
    beta_m_joint_box_conv = abs(bm_base["beta_m_joint"] - bm_wide["beta_m_joint"]) / abs(bm_base["beta_m_joint"])

    # --- 2. Bulk-subtracted Krein spectral traces vs unsubtracted envelope MUST-FAIL ---
    def _eval_spectra_bundle(
        l_dom_ph: float, n_sl: int, l_dom_f: float, n_f: int, need_unsub: bool = False
    ) -> Dict[str, Any]:
        evA, evw, P_ph, wc, Zc = _solve_geo3_photon_susy(l_dom_ph, n_sl, uniform_bulk=False, need_vecs=need_unsub)
        evA0, evw0, _, _, _ = _solve_geo3_photon_susy(l_dom_ph, n_sl, uniform_bulk=True, need_vecs=False)
        evf, wf, Mw = _solve_geo3_fermion_susy(l_dom_f, n_f, uniform_bulk=False)
        evf0, _, _ = _solve_geo3_fermion_susy(l_dom_f, n_f, uniform_bulk=True)

        # Analytic 1D heat-kernel integrals:
        #   Dirichlet photon potential is s^2 - s' where s = Z'/(2Z); on the line [s]_{-oo}^{+oo} = 0
        #   (at finite L=8 the omitted endpoint term [s] is ~1e-13).
        h_c = wc[1] - wc[0]
        sech_p = 1.0 / np.cosh((wc + 0.5 * P27_GEO3_HSLAB) / P27_GEO3_EDGEW)
        sech_m = 1.0 / np.cosh((wc - 0.5 * P27_GEO3_HSLAB) / P27_GEO3_EDGEW)
        env_p = 0.5 * (sech_p ** 2 - sech_m ** 2) / P27_GEO3_EDGEW
        env_v = _slab_envelope(wc)
        asym_v = 1.0 + 0.5 * np.tanh(wc / P27_GEO3_ASYMW)
        asym_p = (0.5 / P27_GEO3_ASYMW) / (np.cosh(wc / P27_GEO3_ASYMW) ** 2)
        Zp_exact = asym_p * env_v + (asym_v - P27_GEO3_ZBULK) * env_p
        int_Vsl = float(np.sum((Zp_exact / (2.0 * Zc)) ** 2) * h_c)
        c_hk_ph = 3.0 * int_Vsl / math.sqrt(math.pi)

        h_f = wf[1] - wf[0]
        int_dVf = float(np.sum(Mw ** 2 - P27_GEO3_M_BULK ** 2) * h_f)
        c_hk_f1 = -2.0 * int_dVf / math.sqrt(math.pi)

        scan: Dict[str, Dict[str, float]] = {}
        for lam in P27_LAM_LIST:
            dA = float(np.sum(_schwinger_W(evA / (lam * lam))) - np.sum(_schwinger_W(evA0 / (lam * lam))))
            dw_tr = float(np.sum(_schwinger_W(evw / (lam * lam))) - np.sum(_schwinger_W(evw0 / (lam * lam))))
            dc_ph = -4.0 * dA + 1.0 * dw_tr
            dc_f1 = 2.0 * float(np.sum(_schwinger_W(evf / (lam * lam))) - np.sum(_schwinger_W(evf0 / (lam * lam))))
            row: Dict[str, float] = {
                "Lam": float(lam),
                "Lam_H0": float(lam * P27_GEO3_H0),
                "dc_ph_sub": dc_ph,
                "dc_f1_sub": dc_f1,
                "dc_qed_sub": dc_ph + dc_f1,
                "lam_times_dc_ph": float(lam * dc_ph),
                "lam_times_dc_f1": float(lam * dc_f1),
            }
            if need_unsub:
                W_ph = _schwinger_W(evA / (lam * lam))
                unsub_ph = float(-4.0 * P_ph[0] * W_ph[0] - 3.0 * np.sum(P_ph[1:] * W_ph[1:]))
                row["unsub_ph_mustfail"] = unsub_ph
            scan[f"Lam_{lam:.1f}"] = row
        return {
            "int_Vsl": int_Vsl,
            "int_dVf": int_dVf,
            "c_hk_ph": c_hk_ph,
            "c_hk_f1": c_hk_f1,
            "scan": scan,
        }

    base_b = _eval_spectra_bundle(P27_LDOM_PH_BASE, P27_NSL_BASE, P27_LDOM_F_BASE, P27_NF_BASE, need_unsub=True)
    fine_b = _eval_spectra_bundle(P27_LDOM_PH_BASE, P27_NSL_FINE, P27_LDOM_F_BASE, P27_NF_FINE, need_unsub=False)
    n_sl_wide = int(round(P27_NSL_BASE * (P27_LDOM_PH_WIDE / P27_LDOM_PH_BASE)))
    wide_b = _eval_spectra_bundle(P27_LDOM_PH_WIDE, n_sl_wide, P27_LDOM_F_WIDE, n_f_wide, need_unsub=False)

    ref_k = f"Lam_{P27_LAM_REF:.1f}"
    grid_conv_rel = max(
        abs(base_b["scan"][ref_k]["dc_ph_sub"] - fine_b["scan"][ref_k]["dc_ph_sub"]) / abs(base_b["scan"][ref_k]["dc_ph_sub"]),
        abs(base_b["scan"][ref_k]["dc_f1_sub"] - fine_b["scan"][ref_k]["dc_f1_sub"]) / abs(base_b["scan"][ref_k]["dc_f1_sub"]),
    )
    box_conv_rel = max(
        abs(base_b["scan"][ref_k]["dc_ph_sub"] - wide_b["scan"][ref_k]["dc_ph_sub"]) / abs(base_b["scan"][ref_k]["dc_ph_sub"]),
        abs(base_b["scan"][ref_k]["dc_f1_sub"] - wide_b["scan"][ref_k]["dc_f1_sub"]) / abs(base_b["scan"][ref_k]["dc_f1_sub"]),
    )

    # --- 3. Live +-1% bulk-subtracted thickness derivatives (joint dilation & pure separation) ---
    def _eval_thickness_pair(
        l_dom_ph: float, n_sl: int, l_dom_f: float, n_f: int, h_scale: float, mode: str
    ) -> Dict[str, Tuple[float, float]]:
        evA0, evw0, _, _, _ = _solve_geo3_photon_susy(l_dom_ph, n_sl, uniform_bulk=True)
        if mode == "joint":
            evA, evw, _, _, _ = _solve_geo3_photon_susy(
                l_dom_ph, n_sl,
                h_slab=P27_GEO3_HSLAB * h_scale,
                edge_w=P27_GEO3_EDGEW * h_scale,
                asym_w=P27_GEO3_ASYMW * h_scale,
                uniform_bulk=False,
            )
            evf, _, _ = _solve_geo3_fermion_susy(
                l_dom_f, n_f,
                h0=P27_GEO3_H0 * h_scale,
                dw=P27_GEO3_DW * h_scale,
                m_bulk=P27_GEO3_M_BULK / h_scale,
                uniform_bulk=False,
            )
            evf0, _, _ = _solve_geo3_fermion_susy(
                l_dom_f, n_f,
                m_bulk=P27_GEO3_M_BULK / h_scale,
                uniform_bulk=True,
            )
        else:
            evA, evw, _, _, _ = _solve_geo3_photon_susy(
                l_dom_ph, n_sl,
                h_slab=P27_GEO3_HSLAB * h_scale,
                edge_w=P27_GEO3_EDGEW,
                asym_w=P27_GEO3_ASYMW,
                uniform_bulk=False,
            )
            evf, _, _ = _solve_geo3_fermion_susy(
                l_dom_f, n_f,
                h0=P27_GEO3_H0 * h_scale,
                dw=P27_GEO3_DW,
                m_bulk=P27_GEO3_M_BULK,
                uniform_bulk=False,
            )
            evf0, _, _ = _solve_geo3_fermion_susy(
                l_dom_f, n_f,
                m_bulk=P27_GEO3_M_BULK,
                uniform_bulk=True,
            )
        out: Dict[str, Tuple[float, float]] = {}
        for lam in P27_LAM_LIST:
            dA = float(np.sum(_schwinger_W(evA / (lam * lam))) - np.sum(_schwinger_W(evA0 / (lam * lam))))
            dw_tr = float(np.sum(_schwinger_W(evw / (lam * lam))) - np.sum(_schwinger_W(evw0 / (lam * lam))))
            dc_ph = -4.0 * dA + 1.0 * dw_tr
            dc_f1 = 2.0 * float(np.sum(_schwinger_W(evf / (lam * lam))) - np.sum(_schwinger_W(evf0 / (lam * lam))))
            out[f"Lam_{lam:.1f}"] = (dc_ph, dc_f1)
        return out

    jp_base = _eval_thickness_pair(P27_LDOM_PH_BASE, P27_NSL_BASE, P27_LDOM_F_BASE, P27_NF_BASE, 1.0 + P27_DH_REL, "joint")
    jm_base = _eval_thickness_pair(P27_LDOM_PH_BASE, P27_NSL_BASE, P27_LDOM_F_BASE, P27_NF_BASE, 1.0 - P27_DH_REL, "joint")
    sp_base = _eval_thickness_pair(P27_LDOM_PH_BASE, P27_NSL_BASE, P27_LDOM_F_BASE, P27_NF_BASE, 1.0 + P27_DH_REL, "sep")
    sm_base = _eval_thickness_pair(P27_LDOM_PH_BASE, P27_NSL_BASE, P27_LDOM_F_BASE, P27_NF_BASE, 1.0 - P27_DH_REL, "sep")

    # Fine-grid and wide-box verification for BOTH joint AND pure-separation derivatives at Lam_ref = 16.0!
    jp_fine = _eval_thickness_pair(P27_LDOM_PH_BASE, P27_NSL_FINE, P27_LDOM_F_BASE, P27_NF_FINE, 1.0 + P27_DH_REL, "joint")
    jm_fine = _eval_thickness_pair(P27_LDOM_PH_BASE, P27_NSL_FINE, P27_LDOM_F_BASE, P27_NF_FINE, 1.0 - P27_DH_REL, "joint")
    jp_wide = _eval_thickness_pair(P27_LDOM_PH_WIDE, n_sl_wide, P27_LDOM_F_WIDE, n_f_wide, 1.0 + P27_DH_REL, "joint")
    jm_wide = _eval_thickness_pair(P27_LDOM_PH_WIDE, n_sl_wide, P27_LDOM_F_WIDE, n_f_wide, 1.0 - P27_DH_REL, "joint")

    sp_fine = _eval_thickness_pair(P27_LDOM_PH_BASE, P27_NSL_FINE, P27_LDOM_F_BASE, P27_NF_FINE, 1.0 + P27_DH_REL, "sep")
    sm_fine = _eval_thickness_pair(P27_LDOM_PH_BASE, P27_NSL_FINE, P27_LDOM_F_BASE, P27_NF_FINE, 1.0 - P27_DH_REL, "sep")
    sp_wide = _eval_thickness_pair(P27_LDOM_PH_WIDE, n_sl_wide, P27_LDOM_F_WIDE, n_f_wide, 1.0 + P27_DH_REL, "sep")
    sm_wide = _eval_thickness_pair(P27_LDOM_PH_WIDE, n_sl_wide, P27_LDOM_F_WIDE, n_f_wide, 1.0 - P27_DH_REL, "sep")

    deriv_scan: Dict[str, Dict[str, float]] = {}
    for lam in P27_LAM_LIST:
        lk = f"Lam_{lam:.1f}"
        c0_ph = base_b["scan"][lk]["dc_ph_sub"]
        c0_f1 = base_b["scan"][lk]["dc_f1_sub"]
        c0_tot_1c = P27_C_GRAIN_1C + c0_ph + c0_f1
        d_ph_j = (jp_base[lk][0] - jm_base[lk][0]) / (2.0 * P27_DH_REL)
        d_f1_j = (jp_base[lk][1] - jm_base[lk][1]) / (2.0 * P27_DH_REL)
        d_ph_s = (sp_base[lk][0] - sm_base[lk][0]) / (2.0 * P27_DH_REL)
        d_f1_s = (sp_base[lk][1] - sm_base[lk][1]) / (2.0 * P27_DH_REL)
        xiH_joint = (d_ph_j + d_f1_j) / c0_tot_1c
        xiH_sep = (d_ph_s + d_f1_s) / c0_tot_1c
        deriv_scan[lk] = {
            "Lam": float(lam),
            "joint_h_plus_ph": float(jp_base[lk][0]),
            "joint_h_minus_ph": float(jm_base[lk][0]),
            "joint_h_plus_f1": float(jp_base[lk][1]),
            "joint_h_minus_f1": float(jm_base[lk][1]),
            "sep_h_plus_ph": float(sp_base[lk][0]),
            "sep_h_minus_ph": float(sm_base[lk][0]),
            "sep_h_plus_f1": float(sp_base[lk][1]),
            "sep_h_minus_f1": float(sm_base[lk][1]),
            "d_dc_ph_joint_dlnH": float(d_ph_j),
            "d_dc_f1_joint_dlnH": float(d_f1_j),
            "d_dc_ph_sep_dlnH": float(d_ph_s),
            "d_dc_f1_sep_dlnH": float(d_f1_s),
            "xiH_1c_joint": float(xiH_joint),
            "xiH_1c_sep": float(xiH_sep),
            "lam_times_xiH_1c_joint": float(lam * xiH_joint),
        }

    c0_fine_1c = P27_C_GRAIN_1C + fine_b["scan"][ref_k]["dc_ph_sub"] + fine_b["scan"][ref_k]["dc_f1_sub"]
    c0_wide_1c = P27_C_GRAIN_1C + wide_b["scan"][ref_k]["dc_ph_sub"] + wide_b["scan"][ref_k]["dc_f1_sub"]
    xiH_j_base = deriv_scan[ref_k]["xiH_1c_joint"]
    xiH_j_fine = ((jp_fine[ref_k][0] - jm_fine[ref_k][0]) + (jp_fine[ref_k][1] - jm_fine[ref_k][1])) / (2.0 * P27_DH_REL * c0_fine_1c)
    xiH_j_wide = ((jp_wide[ref_k][0] - jm_wide[ref_k][0]) + (jp_wide[ref_k][1] - jm_wide[ref_k][1])) / (2.0 * P27_DH_REL * c0_wide_1c)
    xiH_j_grid_conv = abs(xiH_j_base - xiH_j_fine) / abs(xiH_j_base)
    xiH_j_box_conv = abs(xiH_j_base - xiH_j_wide) / abs(xiH_j_base)

    xiH_s_base = deriv_scan[ref_k]["xiH_1c_sep"]
    xiH_s_fine = ((sp_fine[ref_k][0] - sm_fine[ref_k][0]) + (sp_fine[ref_k][1] - sm_fine[ref_k][1])) / (2.0 * P27_DH_REL * c0_fine_1c)
    xiH_s_wide = ((sp_wide[ref_k][0] - sm_wide[ref_k][0]) + (sp_wide[ref_k][1] - sm_wide[ref_k][1])) / (2.0 * P27_DH_REL * c0_wide_1c)
    xiH_s_grid_conv = abs(xiH_s_base - xiH_s_fine) / abs(xiH_s_base)
    xiH_s_box_conv = abs(xiH_s_base - xiH_s_wide) / abs(xiH_s_base)
    # 1 / D_ext^3 Richardson infinite-line estimate from L_ph = 32 (D_ext = 14.4) and L_ph = 48 (D_ext = 22.4):
    d_ext_1 = 0.5 * (P27_LDOM_PH_BASE - P27_GEO3_HSLAB)
    d_ext_2 = 0.5 * (P27_LDOM_PH_WIDE - P27_GEO3_HSLAB)
    xiH_s_inf_est = (xiH_s_wide * (d_ext_2 ** 3) - xiH_s_base * (d_ext_1 ** 3)) / ((d_ext_2 ** 3) - (d_ext_1 ** 3))

    # Analytic infinite-line heat-kernel pure-separation derivative d(c_hk_tot)/dlnH_sep:
    def _eval_hk_tot_sep(h_scale: float) -> Tuple[float, float]:
        h_a = 0.0005
        w_a = np.arange(-16.0, 16.0 + 0.5 * h_a, h_a, dtype=np.float64)
        sech_p = 1.0 / np.cosh((w_a + 0.5 * P27_GEO3_HSLAB * h_scale) / P27_GEO3_EDGEW)
        sech_m = 1.0 / np.cosh((w_a - 0.5 * P27_GEO3_HSLAB * h_scale) / P27_GEO3_EDGEW)
        env_v = _slab_envelope(w_a, h_slab=P27_GEO3_HSLAB * h_scale, edge_w=P27_GEO3_EDGEW)
        env_p = 0.5 * (sech_p ** 2 - sech_m ** 2) / P27_GEO3_EDGEW
        asym_v = 1.0 + 0.5 * np.tanh(w_a / P27_GEO3_ASYMW)
        asym_p = (0.5 / P27_GEO3_ASYMW) / (np.cosh(w_a / P27_GEO3_ASYMW) ** 2)
        Z_a = P27_GEO3_ZBULK + (asym_v - P27_GEO3_ZBULK) * env_v
        Zp_a = asym_p * env_v + (asym_v - P27_GEO3_ZBULK) * env_p
        cph_a = (3.0 / math.sqrt(math.pi)) * float(np.sum(((Zp_a / (2.0 * Z_a)) ** 2)) * h_a)
        M_a = _M_geo3_profile(w_a, h0=P27_GEO3_H0 * h_scale, dw=P27_GEO3_DW, m_bulk=P27_GEO3_M_BULK)
        cf1_a = (-2.0 / math.sqrt(math.pi)) * float(np.sum(M_a ** 2 - P27_GEO3_M_BULK ** 2) * h_a)
        return cph_a, cf1_a

    dh_hk = 1.0e-4
    hk_sp_p = _eval_hk_tot_sep(1.0 + dh_hk)
    hk_sp_m = _eval_hk_tot_sep(1.0 - dh_hk)
    d_c_hk_ph_sep = (hk_sp_p[0] - hk_sp_m[0]) / (2.0 * dh_hk)
    d_c_hk_f1_sep = (hk_sp_p[1] - hk_sp_m[1]) / (2.0 * dh_hk)
    d_c_hk_tot_sep = d_c_hk_ph_sep + d_c_hk_f1_sep

    # Consistent thick-brane bulk-subtracted 1C Planck matching (c_tot -> c_grain_1c = 16.0):
    #   Lam_grain / M_Pl_red = sqrt(96 pi^2 / 16.0) = 7.69529898...
    c_hk_tot = base_b["c_hk_ph"] + base_b["c_hk_f1"]
    hk_asymp_lam_xiH_joint = -c_hk_tot / P27_C_GRAIN_1C
    hk_asymp_lam_xiH_sep = d_c_hk_tot_sep / P27_C_GRAIN_1C
    lam_grain_gev = P27_LAM_GRAIN_OVER_MPL_SUB * P27_MPL_RED_GEV
    lam_H0_thick_10tev = lam_grain_gev / P27_THICK_INV_H0_GEV
    lam_code_thick_10tev = lam_H0_thick_10tev / P27_GEO3_H0
    xiH_thick_10tev_joint = hk_asymp_lam_xiH_joint / lam_code_thick_10tev
    xiH_thick_10tev_sep = hk_asymp_lam_xiH_sep / lam_code_thick_10tev

    # Distinguish BOTH massless minimally-coupled Brans-Dicke floors explicitly (for joint dilation at 10 TeV):
    #   - Metric slip |gamma - 1| = xi_H^2 / (b + 2 xi_H^2) < 1e-16  =>  b >= xi_H^2 / 1e-16
    #   - Thickness strain |sigma / Phi| = |xi_H| / (b + 2 xi_H^2) < 1e-16  =>  b >= |xi_H| / 1e-16
    metric_slip_floor_10tev = (xiH_thick_10tev_joint ** 2) / 1.0e-16
    alpha_w_floor_10tev = abs(xiH_thick_10tev_joint) / 1.0e-16

    # Unsubtracted UV runaway continuum Weyl slope (-H_slab / sqrt(pi) = -1.80541) vs finite-grid slope (Lam=32->64)
    unsub_weyl_continuum_slope = -P27_GEO3_HSLAB / math.sqrt(math.pi)
    unsub_slope_grid = (base_b["scan"]["Lam_64.0"]["unsub_ph_mustfail"] - base_b["scan"]["Lam_32.0"]["unsub_ph_mustfail"]) / 32.0
    unsub_ph_thick_10tev = unsub_weyl_continuum_slope * lam_code_thick_10tev

    return {
        "bilayer_fermion_sensitivity": {
            "m0_base": bm_base["m0"],
            "m0_fine": bm_fine["m0"],
            "m0_wide": bm_wide["m0"],
            "m_sep_plus": bm_base["m_sep_plus"],
            "m_sep_minus": bm_base["m_sep_minus"],
            "beta_m_sep": bm_base["beta_m_sep"],
            "beta_m_sep_fine": bm_fine["beta_m_sep"],
            "beta_m_sep_wide": bm_wide["beta_m_sep"],
            "beta_m_sep_grid_conv_rel": float(beta_m_sep_grid_conv),
            "beta_m_sep_box_conv_rel": float(beta_m_sep_box_conv),
            "m_joint_plus": bm_base["m_joint_plus"],
            "m_joint_minus": bm_base["m_joint_minus"],
            "beta_m_joint": bm_base["beta_m_joint"],
            "beta_m_joint_fine": bm_fine["beta_m_joint"],
            "beta_m_joint_wide": bm_wide["beta_m_joint"],
            "beta_m_joint_grid_conv_rel": float(beta_m_joint_grid_conv),
            "beta_m_joint_box_conv_rel": float(beta_m_joint_box_conv),
        },
        "heat_kernel_asymptotes": {
            "int_Vsl_base": base_b["int_Vsl"],
            "int_dVf_base": base_b["int_dVf"],
            "c_hk_ph_exact": base_b["c_hk_ph"],
            "c_hk_f1_exact": base_b["c_hk_f1"],
            "c_hk_tot_exact": float(c_hk_tot),
            "d_c_hk_tot_sep_dlnH_fd": float(d_c_hk_tot_sep),
            "hk_asymp_lam_times_xiH_1c_joint": float(hk_asymp_lam_xiH_joint),
            "hk_asymp_lam_times_xiH_1c_sep": float(hk_asymp_lam_xiH_sep),
        },
        "scan": base_b["scan"],
        "ref_key": ref_k,
        "fine_ref_dc_ph": fine_b["scan"][ref_k]["dc_ph_sub"],
        "fine_ref_dc_f1": fine_b["scan"][ref_k]["dc_f1_sub"],
        "wide_ref_dc_ph": wide_b["scan"][ref_k]["dc_ph_sub"],
        "wide_ref_dc_f1": wide_b["scan"][ref_k]["dc_f1_sub"],
        "sum_grid_conv_rel": float(grid_conv_rel),
        "sum_box_conv_rel": float(box_conv_rel),
        "thickness_deriv_scan": deriv_scan,
        "fine_ref_joint_h_plus_ph": float(jp_fine[ref_k][0]),
        "fine_ref_joint_h_minus_ph": float(jm_fine[ref_k][0]),
        "fine_ref_joint_h_plus_f1": float(jp_fine[ref_k][1]),
        "fine_ref_joint_h_minus_f1": float(jm_fine[ref_k][1]),
        "wide_ref_joint_h_plus_ph": float(jp_wide[ref_k][0]),
        "wide_ref_joint_h_minus_ph": float(jm_wide[ref_k][0]),
        "wide_ref_joint_h_plus_f1": float(jp_wide[ref_k][1]),
        "wide_ref_joint_h_minus_f1": float(jm_wide[ref_k][1]),
        "fine_ref_sep_h_plus_ph": float(sp_fine[ref_k][0]),
        "fine_ref_sep_h_minus_ph": float(sm_fine[ref_k][0]),
        "fine_ref_sep_h_plus_f1": float(sp_fine[ref_k][1]),
        "fine_ref_sep_h_minus_f1": float(sm_fine[ref_k][1]),
        "wide_ref_sep_h_plus_ph": float(sp_wide[ref_k][0]),
        "wide_ref_sep_h_minus_ph": float(sm_wide[ref_k][0]),
        "wide_ref_sep_h_plus_f1": float(sp_wide[ref_k][1]),
        "wide_ref_sep_h_minus_f1": float(sm_wide[ref_k][1]),
        "xiH_joint_ref_base": float(xiH_j_base),
        "xiH_joint_ref_fine": float(xiH_j_fine),
        "xiH_joint_ref_wide": float(xiH_j_wide),
        "xiH_joint_grid_conv_rel": float(xiH_j_grid_conv),
        "xiH_joint_box_conv_rel": float(xiH_j_box_conv),
        "xiH_sep_ref_base": float(xiH_s_base),
        "xiH_sep_ref_fine": float(xiH_s_fine),
        "xiH_sep_ref_wide": float(xiH_s_wide),
        "xiH_sep_inf_line_est": float(xiH_s_inf_est),
        "xiH_sep_grid_conv_rel": float(xiH_s_grid_conv),
        "xiH_sep_box_conv_rel": float(xiH_s_box_conv),
        "scale_separation_1c": {
            "c_grain_1c": float(P27_C_GRAIN_1C),
            "lam_grain_over_Mpl_red_sub": float(P27_LAM_GRAIN_OVER_MPL_SUB),
            "lam_H0_thick_10tev": float(lam_H0_thick_10tev),
            "unsub_weyl_continuum_slope": float(unsub_weyl_continuum_slope),
            "unsub_ph_slope_grid_32_64": float(unsub_slope_grid),
            "unsub_ph_mustfail_10tev": float(unsub_ph_thick_10tev),
            "xiH_1c_joint_thick_10tev": float(xiH_thick_10tev_joint),
            "xiH_1c_sep_thick_10tev": float(xiH_thick_10tev_sep),
            "massless_metric_slip_1e16_b_floor_10tev_joint": float(metric_slip_floor_10tev),
            "massless_alpha_w_1e16_b_floor_10tev_joint": float(alpha_w_floor_10tev),
        },
    }


def _check_p27b(b: Dict[str, Any]) -> bool:
    exp_top = {
        "bilayer_fermion_sensitivity", "heat_kernel_asymptotes", "scan", "ref_key",
        "fine_ref_dc_ph", "fine_ref_dc_f1", "wide_ref_dc_ph", "wide_ref_dc_f1",
        "sum_grid_conv_rel", "sum_box_conv_rel", "thickness_deriv_scan",
        "fine_ref_joint_h_plus_ph", "fine_ref_joint_h_minus_ph", "fine_ref_joint_h_plus_f1", "fine_ref_joint_h_minus_f1",
        "wide_ref_joint_h_plus_ph", "wide_ref_joint_h_minus_ph", "wide_ref_joint_h_plus_f1", "wide_ref_joint_h_minus_f1",
        "fine_ref_sep_h_plus_ph", "fine_ref_sep_h_minus_ph", "fine_ref_sep_h_plus_f1", "fine_ref_sep_h_minus_f1",
        "wide_ref_sep_h_plus_ph", "wide_ref_sep_h_minus_ph", "wide_ref_sep_h_plus_f1", "wide_ref_sep_h_minus_f1",
        "xiH_joint_ref_base", "xiH_joint_ref_fine", "xiH_joint_ref_wide",
        "xiH_joint_grid_conv_rel", "xiH_joint_box_conv_rel",
        "xiH_sep_ref_base", "xiH_sep_ref_fine", "xiH_sep_ref_wide", "xiH_sep_inf_line_est",
        "xiH_sep_grid_conv_rel", "xiH_sep_box_conv_rel",
        "scale_separation_1c", "passed",
    }
    if not isinstance(b, dict) or set(b.keys()) != exp_top:
        return False
    bf = b["bilayer_fermion_sensitivity"]
    hk = b["heat_kernel_asymptotes"]
    sc = b["scan"]
    ds = b["thickness_deriv_scan"]
    ss = b["scale_separation_1c"]
    if not all(isinstance(x, dict) for x in (bf, hk, sc, ds, ss)):
        return False

    # 1. Bilayer fermion sensitivities (exact key set + Jackiw-Rebbi analytic anchor closes R2 H3 scaling attack!)
    exp_bf = {
        "m0_base", "m0_fine", "m0_wide",
        "m_sep_plus", "m_sep_minus", "beta_m_sep", "beta_m_sep_fine", "beta_m_sep_wide",
        "beta_m_sep_grid_conv_rel", "beta_m_sep_box_conv_rel",
        "m_joint_plus", "m_joint_minus", "beta_m_joint", "beta_m_joint_fine", "beta_m_joint_wide",
        "beta_m_joint_grid_conv_rel", "beta_m_joint_box_conv_rel",
    }
    if set(bf.keys()) != exp_bf:
        return False
    # First-principles Jackiw-Rebbi overlap estimate from (P27_GEO3_H0, P27_GEO3_DW, P27_GEO3_M_BULK):
    # Actual relative error is 7.7e-5; tight 0.1% band closes coherent 0.5% mass rescaling (R3 H1)!
    w_jr = np.linspace(-6.0, 6.0, 4001, dtype=np.float64)
    psi_L = np.cosh((w_jr + 0.5 * P27_GEO3_H0) / P27_GEO3_DW) ** (-P27_GEO3_M_BULK * P27_GEO3_DW)
    psi_R = np.cosh((w_jr - 0.5 * P27_GEO3_H0) / P27_GEO3_DW) ** (-P27_GEO3_M_BULK * P27_GEO3_DW)
    n_jr = float(np.trapz(psi_L ** 2, w_jr))
    m0_jr_exp = float(abs(np.trapz(psi_R * P27_GEO3_M_BULK * (1.0 + np.tanh((w_jr - 0.5 * P27_GEO3_H0) / P27_GEO3_DW)) * psi_L, w_jr)) / n_jr)
    if not (_in_range(bf["m0_base"], 0.999 * m0_jr_exp, 1.001 * m0_jr_exp)
            and _in_range(bf["m0_fine"], 0.999 * m0_jr_exp, 1.001 * m0_jr_exp)
            and _in_range(bf["m0_wide"], 0.999 * m0_jr_exp, 1.001 * m0_jr_exp)
            and _in_range(bf["m_sep_plus"], 0.005, 0.05)
            and _in_range(bf["m_sep_minus"], 0.005, 0.05)
            and _in_range(bf["beta_m_sep"], -6.0, -4.5)
            and _in_range(bf["beta_m_sep_fine"], -6.0, -4.5)
            and _in_range(bf["beta_m_sep_wide"], -6.0, -4.5)
            and _in_range(bf["beta_m_sep_grid_conv_rel"], 0.0, 1.0e-4)
            and _in_range(bf["beta_m_sep_box_conv_rel"], 0.0, 1.0e-4)
            and _in_range(bf["m_joint_plus"], 0.005, 0.05)
            and _in_range(bf["m_joint_minus"], 0.005, 0.05)
            and _in_range(bf["beta_m_joint"], -1.05, -0.95)
            and _in_range(bf["beta_m_joint_fine"], -1.05, -0.95)
            and _in_range(bf["beta_m_joint_wide"], -1.05, -0.95)
            and _in_range(bf["beta_m_joint_grid_conv_rel"], 0.0, 1.0e-4)
            and _in_range(bf["beta_m_joint_box_conv_rel"], 0.0, 2.0e-3)):
        return False
    m0_v = float(bf["m0_base"])
    if (abs(float(bf["m0_fine"]) - m0_v) / m0_v > 1.0e-4
            or abs(float(bf["m0_wide"]) - m0_v) / m0_v > 1.0e-4
            or abs(0.5 * (float(bf["m_sep_plus"]) + float(bf["m_sep_minus"])) - m0_v) / m0_v > 0.01
            or abs(0.5 * (float(bf["m_joint_plus"]) + float(bf["m_joint_minus"])) - m0_v) / m0_v > 0.01):
        return False
    bms_rec = (math.log(float(bf["m_sep_plus"])) - math.log(float(bf["m_sep_minus"]))) / (2.0 * P27_DH_REL)
    bmj_rec = (math.log(float(bf["m_joint_plus"])) - math.log(float(bf["m_joint_minus"]))) / (2.0 * P27_DH_REL)
    if (abs(float(bf["beta_m_sep"]) - bms_rec) > 1.0e-12
            or abs(float(bf["beta_m_joint"]) - bmj_rec) > 1.0e-12
            or abs(float(bf["beta_m_sep_grid_conv_rel"]) - abs(bms_rec - float(bf["beta_m_sep_fine"])) / abs(bms_rec)) > 1.0e-12
            or abs(float(bf["beta_m_sep_box_conv_rel"]) - abs(bms_rec - float(bf["beta_m_sep_wide"])) / abs(bms_rec)) > 1.0e-12
            or abs(float(bf["beta_m_joint_grid_conv_rel"]) - abs(bmj_rec - float(bf["beta_m_joint_fine"])) / abs(bmj_rec)) > 1.0e-12
            or abs(float(bf["beta_m_joint_box_conv_rel"]) - abs(bmj_rec - float(bf["beta_m_joint_wide"])) / abs(bmj_rec)) > 1.0e-12):
        return False

    # 2. Analytic heat-kernel asymptotes (exact key set + direct profile-integral anchor closes R3 H1 doubling!)
    exp_hk = {
        "int_Vsl_base", "int_dVf_base", "c_hk_ph_exact", "c_hk_f1_exact", "c_hk_tot_exact",
        "d_c_hk_tot_sep_dlnH_fd", "hk_asymp_lam_times_xiH_1c_joint", "hk_asymp_lam_times_xiH_1c_sep",
    }
    if set(hk.keys()) != exp_hk:
        return False
    # Recompute exact profile integrals and finite-difference separation derivative from Geometry-3 constants:
    def _chk_hk_sep(h_scale: float) -> Tuple[float, float, float, float]:
        h_a = 0.0005
        w_a = np.arange(-16.0, 16.0 + 0.5 * h_a, h_a, dtype=np.float64)
        sp_v = 1.0 / np.cosh((w_a + 0.5 * P27_GEO3_HSLAB * h_scale) / P27_GEO3_EDGEW)
        sm_v = 1.0 / np.cosh((w_a - 0.5 * P27_GEO3_HSLAB * h_scale) / P27_GEO3_EDGEW)
        ev_v = _slab_envelope(w_a, h_slab=P27_GEO3_HSLAB * h_scale, edge_w=P27_GEO3_EDGEW)
        ep_v = 0.5 * (sp_v ** 2 - sm_v ** 2) / P27_GEO3_EDGEW
        as_v = 1.0 + 0.5 * np.tanh(w_a / P27_GEO3_ASYMW)
        ap_v = (0.5 / P27_GEO3_ASYMW) / (np.cosh(w_a / P27_GEO3_ASYMW) ** 2)
        zv = P27_GEO3_ZBULK + (as_v - P27_GEO3_ZBULK) * ev_v
        zpv = ap_v * ev_v + (as_v - P27_GEO3_ZBULK) * ep_v
        iv = float(np.sum(((zpv / (2.0 * zv)) ** 2)) * h_a)
        mv = _M_geo3_profile(w_a, h0=P27_GEO3_H0 * h_scale, dw=P27_GEO3_DW, m_bulk=P27_GEO3_M_BULK)
        idf = float(np.sum(mv ** 2 - P27_GEO3_M_BULK ** 2) * h_a)
        return iv, idf, (3.0 / math.sqrt(math.pi)) * iv, (-2.0 / math.sqrt(math.pi)) * idf

    iv_ref, idf_ref, _, _ = _chk_hk_sep(1.0)
    _, _, cph_p_chk, cf1_p_chk = _chk_hk_sep(1.0 + 1.0e-4)
    _, _, cph_m_chk, cf1_m_chk = _chk_hk_sep(1.0 - 1.0e-4)
    d_chk_sep_ref = ((cph_p_chk + cf1_p_chk) - (cph_m_chk + cf1_m_chk)) / 2.0e-4
    if not (_in_range(hk["int_Vsl_base"], 30.0, 50.0)
            and _in_range(hk["int_dVf_base"], -8.0, -3.0)
            and abs(float(hk["int_Vsl_base"]) - iv_ref) / iv_ref < 5.0e-4
            and abs(float(hk["int_dVf_base"]) - idf_ref) / abs(idf_ref) < 5.0e-4
            and _in_range(hk["c_hk_ph_exact"], 50.0, 90.0)
            and _in_range(hk["c_hk_f1_exact"], 4.0, 10.0)
            and _in_range(hk["c_hk_tot_exact"], 55.0, 100.0)
            and _in_range(hk["d_c_hk_tot_sep_dlnH_fd"], -0.05, -0.005)
            and abs(float(hk["d_c_hk_tot_sep_dlnH_fd"]) - d_chk_sep_ref) / abs(d_chk_sep_ref) < 1.0e-7
            and _in_range(hk["hk_asymp_lam_times_xiH_1c_joint"], -8.0, -3.0)
            and _in_range(hk["hk_asymp_lam_times_xiH_1c_sep"], -5.0e-3, -1.0e-4)):
        return False
    hk_ph_exp = 3.0 * float(hk["int_Vsl_base"]) / math.sqrt(math.pi)
    hk_f1_exp = -2.0 * float(hk["int_dVf_base"]) / math.sqrt(math.pi)
    if (abs(float(hk["c_hk_ph_exact"]) - hk_ph_exp) > 1.0e-12
            or abs(float(hk["c_hk_f1_exact"]) - hk_f1_exp) > 1.0e-12
            or abs(float(hk["c_hk_tot_exact"]) - (hk_ph_exp + hk_f1_exp)) > 1.0e-12
            or abs(float(hk["hk_asymp_lam_times_xiH_1c_joint"]) - (-(hk_ph_exp + hk_f1_exp) / P27_C_GRAIN_1C)) > 1.0e-12
            or abs(float(hk["hk_asymp_lam_times_xiH_1c_sep"]) - (float(hk["d_c_hk_tot_sep_dlnH_fd"]) / P27_C_GRAIN_1C)) > 1.0e-12):
        return False

    # 3. Exact scan keys & UV behavior + midpoint anchoring of all H_+- pairs (closes R1 High #5!)
    exp_keys = {f"Lam_{lam_v:.1f}" for lam_v in P27_LAM_LIST}
    ref_k = f"Lam_{P27_LAM_REF:.1f}"
    if set(sc.keys()) != exp_keys or set(ds.keys()) != exp_keys or b.get("ref_key") != ref_k:
        return False
    exp_row_keys = {"Lam", "Lam_H0", "dc_ph_sub", "dc_f1_sub", "dc_qed_sub", "lam_times_dc_ph", "lam_times_dc_f1", "unsub_ph_mustfail"}
    exp_drow_keys = {
        "Lam", "joint_h_plus_ph", "joint_h_minus_ph", "joint_h_plus_f1", "joint_h_minus_f1",
        "sep_h_plus_ph", "sep_h_minus_ph", "sep_h_plus_f1", "sep_h_minus_f1",
        "d_dc_ph_joint_dlnH", "d_dc_f1_joint_dlnH", "d_dc_ph_sep_dlnH", "d_dc_f1_sep_dlnH",
        "xiH_1c_joint", "xiH_1c_sep", "lam_times_xiH_1c_joint",
    }

    prev_unsub: float | None = None
    prev_lph: float | None = None
    prev_f1: float | None = None
    for lam_v in P27_LAM_LIST:
        lk = f"Lam_{lam_v:.1f}"
        row = sc[lk]
        drow = ds[lk]
        if not (isinstance(row, dict) and set(row.keys()) == exp_row_keys and isinstance(drow, dict) and set(drow.keys()) == exp_drow_keys):
            return False
        if not (_in_range(row["Lam"], lam_v - 1.0e-12, lam_v + 1.0e-12)
                and _in_range(row["Lam_H0"], lam_v * P27_GEO3_H0 - 1.0e-12, lam_v * P27_GEO3_H0 + 1.0e-12)
                and _in_range(row["dc_ph_sub"], 0.5, 5.0)
                and _in_range(row["dc_f1_sub"], 0.05, 3.0)
                and _in_range(row["dc_qed_sub"], 0.6, 8.0)
                and _in_range(row["lam_times_dc_ph"], 3.0, 80.0)
                and _in_range(row["lam_times_dc_f1"], 3.0, 10.0)
                and _in_range(row["unsub_ph_mustfail"], -200.0, -5.0)):
            return False
        cph_c = float(row["dc_ph_sub"])
        cf1_c = float(row["dc_f1_sub"])
        if (abs(float(row["dc_qed_sub"]) - (cph_c + cf1_c)) > 1.0e-12
                or abs(float(row["lam_times_dc_ph"]) - lam_v * cph_c) > 1.0e-12
                or abs(float(row["lam_times_dc_f1"]) - lam_v * cf1_c) > 1.0e-12):
            return False
        if prev_unsub is not None and not (float(row["unsub_ph_mustfail"]) < prev_unsub):
            return False
        if prev_lph is not None and not (float(row["lam_times_dc_ph"]) > prev_lph):
            return False
        if prev_f1 is not None and not (cf1_c < prev_f1):
            return False
        prev_unsub = float(row["unsub_ph_mustfail"])
        prev_lph = float(row["lam_times_dc_ph"])
        prev_f1 = cf1_c

        if not (_in_range(drow["Lam"], lam_v - 1.0e-12, lam_v + 1.0e-12)
                and all(_is_finite_real(drow[k]) for k in exp_drow_keys)):
            return False
        # Anchor endpoints to physical positive trace brackets & central midpoints (closes R3 H1 +-1e9 forgery!)
        if not (_in_range(drow["joint_h_plus_ph"], 0.1, 6.0)
                and _in_range(drow["joint_h_minus_ph"], 0.1, 6.0)
                and _in_range(drow["joint_h_plus_f1"], 0.01, 4.0)
                and _in_range(drow["joint_h_minus_f1"], 0.01, 4.0)
                and _in_range(drow["sep_h_plus_ph"], 0.1, 6.0)
                and _in_range(drow["sep_h_minus_ph"], 0.1, 6.0)
                and _in_range(drow["sep_h_plus_f1"], 0.01, 4.0)
                and _in_range(drow["sep_h_minus_f1"], 0.01, 4.0)):
            return False
        if (abs(0.5 * (float(drow["joint_h_plus_ph"]) + float(drow["joint_h_minus_ph"])) - cph_c) / abs(cph_c) > 0.01
                or abs(0.5 * (float(drow["joint_h_plus_f1"]) + float(drow["joint_h_minus_f1"])) - cf1_c) / abs(cf1_c) > 0.01
                or abs(0.5 * (float(drow["sep_h_plus_ph"]) + float(drow["sep_h_minus_ph"])) - cph_c) / abs(cph_c) > 0.01
                or abs(0.5 * (float(drow["sep_h_plus_f1"]) + float(drow["sep_h_minus_f1"])) - cf1_c) / abs(cf1_c) > 0.01):
            return False
        dj_ph = (float(drow["joint_h_plus_ph"]) - float(drow["joint_h_minus_ph"])) / (2.0 * P27_DH_REL)
        dj_f1 = (float(drow["joint_h_plus_f1"]) - float(drow["joint_h_minus_f1"])) / (2.0 * P27_DH_REL)
        ds_ph = (float(drow["sep_h_plus_ph"]) - float(drow["sep_h_minus_ph"])) / (2.0 * P27_DH_REL)
        ds_f1 = (float(drow["sep_h_plus_f1"]) - float(drow["sep_h_minus_f1"])) / (2.0 * P27_DH_REL)
        c0_1c = P27_C_GRAIN_1C + cph_c + cf1_c
        xi_j_exp = (dj_ph + dj_f1) / c0_1c
        xi_s_exp = (ds_ph + ds_f1) / c0_1c
        if (abs(float(drow["d_dc_ph_joint_dlnH"]) - dj_ph) > 1.0e-12
                or abs(float(drow["d_dc_f1_joint_dlnH"]) - dj_f1) > 1.0e-12
                or abs(float(drow["d_dc_ph_sep_dlnH"]) - ds_ph) > 1.0e-12
                or abs(float(drow["d_dc_f1_sep_dlnH"]) - ds_f1) > 1.0e-12
                or abs(float(drow["xiH_1c_joint"]) - xi_j_exp) > 1.0e-12
                or abs(float(drow["xiH_1c_sep"]) - xi_s_exp) > 1.0e-12
                or abs(float(drow["lam_times_xiH_1c_joint"]) - lam_v * xi_j_exp) > 1.0e-12):
            return False

    # Full per-species & per-cutoff sign enforcement (closes R3 H1 & R4 H1 Lam=8 joint ph sign!)
    if not (float(ds["Lam_4.0"]["d_dc_ph_joint_dlnH"]) > 0.0
            and float(ds["Lam_8.0"]["d_dc_ph_joint_dlnH"]) > 0.0
            and float(ds["Lam_4.0"]["d_dc_f1_joint_dlnH"]) < 0.0
            and float(ds["Lam_4.0"]["xiH_1c_joint"]) > 0.0
            and float(ds["Lam_4.0"]["d_dc_ph_sep_dlnH"]) > 0.0
            and float(ds["Lam_4.0"]["d_dc_f1_sep_dlnH"]) > 0.0
            and float(ds["Lam_4.0"]["xiH_1c_sep"]) > 0.0
            and all(float(ds[f"Lam_{lv:.1f}"]["d_dc_ph_joint_dlnH"]) < 0.0 for lv in (16.0, 32.0, 64.0))
            and all(float(ds[f"Lam_{lv:.1f}"]["d_dc_f1_joint_dlnH"]) < 0.0 for lv in (8.0, 16.0, 32.0, 64.0))
            and all(float(ds[f"Lam_{lv:.1f}"]["xiH_1c_joint"]) < 0.0 for lv in (8.0, 16.0, 32.0, 64.0))
            and all(float(ds[f"Lam_{lv:.1f}"]["d_dc_ph_sep_dlnH"]) < 0.0 for lv in (8.0, 16.0, 32.0, 64.0))
            and all(float(ds[f"Lam_{lv:.1f}"]["d_dc_f1_sep_dlnH"]) > 0.0 for lv in (8.0, 16.0, 32.0, 64.0))
            and all(float(ds[f"Lam_{lv:.1f}"]["xiH_1c_sep"]) < 0.0 for lv in (8.0, 16.0, 32.0, 64.0))
            and float(ds["Lam_64.0"]["xiH_1c_joint"]) > float(ds["Lam_32.0"]["xiH_1c_joint"])
            and float(ds["Lam_64.0"]["xiH_1c_sep"]) > float(ds["Lam_32.0"]["xiH_1c_sep"]) > float(ds["Lam_16.0"]["xiH_1c_sep"])
            and float(ds["Lam_64.0"]["lam_times_xiH_1c_joint"]) < 0.5 * float(hk["hk_asymp_lam_times_xiH_1c_joint"])
            and float(ds["Lam_64.0"]["lam_times_xiH_1c_joint"]) > 1.1 * float(hk["hk_asymp_lam_times_xiH_1c_joint"])
            and float(sc["Lam_64.0"]["dc_ph_sub"]) < float(sc["Lam_32.0"]["dc_ph_sub"]) < float(sc["Lam_16.0"]["dc_ph_sub"]) < float(sc["Lam_8.0"]["dc_ph_sub"])
            and abs(float(sc["Lam_64.0"]["lam_times_dc_f1"]) - float(hk["c_hk_f1_exact"])) / float(hk["c_hk_f1_exact"]) < 0.02
            and float(sc["Lam_64.0"]["lam_times_dc_ph"]) > 0.80 * float(hk["c_hk_ph_exact"])
            and float(sc["Lam_64.0"]["lam_times_dc_ph"]) < float(hk["c_hk_ph_exact"])):
        return False

    # 4. Refinement checks for sums, joint xiH, AND sep xiH (with midpoint anchors!)
    ref_r = sc[ref_k]
    for k in (
        "fine_ref_dc_ph", "fine_ref_dc_f1", "wide_ref_dc_ph", "wide_ref_dc_f1",
        "fine_ref_joint_h_plus_ph", "fine_ref_joint_h_minus_ph", "fine_ref_joint_h_plus_f1", "fine_ref_joint_h_minus_f1",
        "wide_ref_joint_h_plus_ph", "wide_ref_joint_h_minus_ph", "wide_ref_joint_h_plus_f1", "wide_ref_joint_h_minus_f1",
        "fine_ref_sep_h_plus_ph", "fine_ref_sep_h_minus_ph", "fine_ref_sep_h_plus_f1", "fine_ref_sep_h_minus_f1",
        "wide_ref_sep_h_plus_ph", "wide_ref_sep_h_minus_ph", "wide_ref_sep_h_plus_f1", "wide_ref_sep_h_minus_f1",
    ):
        if not _is_finite_real(b[k]):
            return False
    f_ph, f_f1 = float(b["fine_ref_dc_ph"]), float(b["fine_ref_dc_f1"])
    w_ph, w_f1 = float(b["wide_ref_dc_ph"]), float(b["wide_ref_dc_f1"])
    if not (f_ph > 0.5 and f_f1 > 0.05 and w_ph > 0.5 and w_f1 > 0.05):
        return False
    # Trace brackets & midpoint checks on ALL fine & wide H_+- sums (closes R4 H1 opposite-offset attack!)
    for prefix, cph_m, cf1_m in (("fine_ref", f_ph, f_f1), ("wide_ref", w_ph, w_f1)):
        for mode_s in ("joint", "sep"):
            if not (_in_range(b[f"{prefix}_{mode_s}_h_plus_ph"], 0.1, 6.0)
                    and _in_range(b[f"{prefix}_{mode_s}_h_minus_ph"], 0.1, 6.0)
                    and _in_range(b[f"{prefix}_{mode_s}_h_plus_f1"], 0.01, 4.0)
                    and _in_range(b[f"{prefix}_{mode_s}_h_minus_f1"], 0.01, 4.0)):
                return False
            if (abs(0.5 * (float(b[f"{prefix}_{mode_s}_h_plus_ph"]) + float(b[f"{prefix}_{mode_s}_h_minus_ph"])) - cph_m) / cph_m > 0.01
                    or abs(0.5 * (float(b[f"{prefix}_{mode_s}_h_plus_f1"]) + float(b[f"{prefix}_{mode_s}_h_minus_f1"])) - cf1_m) / cf1_m > 0.01):
                return False

    sg_rec = max(
        abs(float(ref_r["dc_ph_sub"]) - f_ph) / abs(float(ref_r["dc_ph_sub"])),
        abs(float(ref_r["dc_f1_sub"]) - f_f1) / abs(float(ref_r["dc_f1_sub"])),
    )
    sb_rec = max(
        abs(float(ref_r["dc_ph_sub"]) - w_ph) / abs(float(ref_r["dc_ph_sub"])),
        abs(float(ref_r["dc_f1_sub"]) - w_f1) / abs(float(ref_r["dc_f1_sub"])),
    )
    c_fine_1c = P27_C_GRAIN_1C + f_ph + f_f1
    c_wide_1c = P27_C_GRAIN_1C + w_ph + w_f1
    xij_b = float(ds[ref_k]["xiH_1c_joint"])
    xij_f = ((float(b["fine_ref_joint_h_plus_ph"]) - float(b["fine_ref_joint_h_minus_ph"])) + (float(b["fine_ref_joint_h_plus_f1"]) - float(b["fine_ref_joint_h_minus_f1"]))) / (2.0 * P27_DH_REL * c_fine_1c)
    xij_w = ((float(b["wide_ref_joint_h_plus_ph"]) - float(b["wide_ref_joint_h_minus_ph"])) + (float(b["wide_ref_joint_h_plus_f1"]) - float(b["wide_ref_joint_h_minus_f1"]))) / (2.0 * P27_DH_REL * c_wide_1c)
    xis_b = float(ds[ref_k]["xiH_1c_sep"])
    xis_f = ((float(b["fine_ref_sep_h_plus_ph"]) - float(b["fine_ref_sep_h_minus_ph"])) + (float(b["fine_ref_sep_h_plus_f1"]) - float(b["fine_ref_sep_h_minus_f1"]))) / (2.0 * P27_DH_REL * c_fine_1c)
    xis_w = ((float(b["wide_ref_sep_h_plus_ph"]) - float(b["wide_ref_sep_h_minus_ph"])) + (float(b["wide_ref_sep_h_plus_f1"]) - float(b["wide_ref_sep_h_minus_f1"]))) / (2.0 * P27_DH_REL * c_wide_1c)
    if abs(xij_b) < 1.0e-4 or abs(xis_b) < 1.0e-6:
        return False
    xjg_rec = abs(xij_b - xij_f) / abs(xij_b)
    xjb_rec = abs(xij_b - xij_w) / abs(xij_b)
    xsg_rec = abs(xis_b - xis_f) / abs(xis_b)
    xsb_rec = abs(xis_b - xis_w) / abs(xis_b)
    d_ext_1 = 0.5 * (P27_LDOM_PH_BASE - P27_GEO3_HSLAB)
    d_ext_2 = 0.5 * (P27_LDOM_PH_WIDE - P27_GEO3_HSLAB)
    xis_inf_exp = (xis_w * (d_ext_2 ** 3) - xis_b * (d_ext_1 ** 3)) / ((d_ext_2 ** 3) - (d_ext_1 ** 3))
    if not (_in_range(b["sum_grid_conv_rel"], 0.0, 5.0e-3)
            and _in_range(b["sum_box_conv_rel"], 0.0, 5.0e-3)
            and _in_range(b["xiH_joint_ref_base"], -0.5, -0.01)
            and _in_range(b["xiH_joint_ref_fine"], -0.5, -0.01)
            and _in_range(b["xiH_joint_ref_wide"], -0.5, -0.01)
            and _in_range(b["xiH_joint_grid_conv_rel"], 0.0, 1.0e-2)
            and _in_range(b["xiH_joint_box_conv_rel"], 0.0, 1.0e-2)
            and _in_range(b["xiH_sep_ref_base"], -1.0e-3, -1.0e-5)
            and _in_range(b["xiH_sep_ref_fine"], -1.0e-3, -1.0e-5)
            and _in_range(b["xiH_sep_ref_wide"], -1.0e-3, -1.0e-5)
            and _in_range(b["xiH_sep_inf_line_est"], -1.0e-3, -1.0e-5)
            and _in_range(b["xiH_sep_grid_conv_rel"], 0.0, 5.0e-3)
            and _in_range(b["xiH_sep_box_conv_rel"], 0.0, 2.5e-2)
            and abs(float(b["sum_grid_conv_rel"]) - sg_rec) < 1.0e-12
            and abs(float(b["sum_box_conv_rel"]) - sb_rec) < 1.0e-12
            and abs(float(b["xiH_joint_ref_base"]) - xij_b) < 1.0e-12
            and abs(float(b["xiH_joint_ref_fine"]) - xij_f) < 1.0e-12
            and abs(float(b["xiH_joint_ref_wide"]) - xij_w) < 1.0e-12
            and abs(float(b["xiH_joint_grid_conv_rel"]) - xjg_rec) < 1.0e-12
            and abs(float(b["xiH_joint_box_conv_rel"]) - xjb_rec) < 1.0e-12
            and abs(float(b["xiH_sep_ref_base"]) - xis_b) < 1.0e-12
            and abs(float(b["xiH_sep_ref_fine"]) - xis_f) < 1.0e-12
            and abs(float(b["xiH_sep_ref_wide"]) - xis_w) < 1.0e-12
            and abs(float(b["xiH_sep_inf_line_est"]) - xis_inf_exp) < 1.0e-12
            and abs(float(b["xiH_sep_grid_conv_rel"]) - xsg_rec) < 1.0e-12
            and abs(float(b["xiH_sep_box_conv_rel"]) - xsb_rec) < 1.0e-12
            and sg_rec > 1.0e-9 and sb_rec > 1.0e-9 and xjg_rec > 1.0e-9 and xjb_rec > 1.0e-9 and xsg_rec > 1.0e-9 and xsb_rec > 1.0e-9):
        return False

    # 5. Consistent thick-brane Planck-matched scale separation checks (exact key set!)
    exp_ss = {
        "c_grain_1c", "lam_grain_over_Mpl_red_sub", "lam_H0_thick_10tev",
        "unsub_weyl_continuum_slope", "unsub_ph_slope_grid_32_64", "unsub_ph_mustfail_10tev",
        "xiH_1c_joint_thick_10tev", "xiH_1c_sep_thick_10tev",
        "massless_metric_slip_1e16_b_floor_10tev_joint", "massless_alpha_w_1e16_b_floor_10tev_joint",
    }
    if set(ss.keys()) != exp_ss:
        return False
    lam_h0_exp = P27_LAM_GRAIN_OVER_MPL_SUB * P27_MPL_RED_GEV / P27_THICK_INV_H0_GEV
    lam_code_exp = lam_h0_exp / P27_GEO3_H0
    weyl_exp = -P27_GEO3_HSLAB / math.sqrt(math.pi)
    grid_sl_exp = (float(sc["Lam_64.0"]["unsub_ph_mustfail"]) - float(sc["Lam_32.0"]["unsub_ph_mustfail"])) / 32.0
    unsub_10t_exp = weyl_exp * lam_code_exp
    xi_10t_j_exp = float(hk["hk_asymp_lam_times_xiH_1c_joint"]) / lam_code_exp
    xi_10t_s_exp = float(hk["hk_asymp_lam_times_xiH_1c_sep"]) / lam_code_exp
    ms_fl_exp = (xi_10t_j_exp ** 2) / 1.0e-16
    aw_fl_exp = abs(xi_10t_j_exp) / 1.0e-16
    if not (_in_range(ss["c_grain_1c"], P27_C_GRAIN_1C - 1.0e-12, P27_C_GRAIN_1C + 1.0e-12)
            and _in_range(ss["lam_grain_over_Mpl_red_sub"], P27_LAM_GRAIN_OVER_MPL_SUB - 1.0e-12, P27_LAM_GRAIN_OVER_MPL_SUB + 1.0e-12)
            and _in_range(ss["lam_H0_thick_10tev"], 1.0e14, 1.0e17)
            and abs(float(ss["lam_H0_thick_10tev"]) - lam_h0_exp) / lam_h0_exp < 1.0e-12
            and _in_range(ss["unsub_weyl_continuum_slope"], weyl_exp - 1.0e-12, weyl_exp + 1.0e-12)
            and _in_range(ss["unsub_ph_slope_grid_32_64"], -3.0, -1.5)
            and abs(float(ss["unsub_ph_slope_grid_32_64"]) - grid_sl_exp) < 1.0e-12
            and abs(grid_sl_exp - weyl_exp) / abs(weyl_exp) < 0.05
            and _in_range(ss["unsub_ph_mustfail_10tev"], -1.0e17, -1.0e14)
            and abs(float(ss["unsub_ph_mustfail_10tev"]) - unsub_10t_exp) / abs(unsub_10t_exp) < 1.0e-12
            and _in_range(ss["xiH_1c_joint_thick_10tev"], -1.0e-13, -1.0e-17)
            and abs(float(ss["xiH_1c_joint_thick_10tev"]) - xi_10t_j_exp) / abs(xi_10t_j_exp) < 1.0e-12
            and _in_range(ss["xiH_1c_sep_thick_10tev"], -1.0e-16, -1.0e-20)
            and abs(float(ss["xiH_1c_sep_thick_10tev"]) - xi_10t_s_exp) / abs(xi_10t_s_exp) < 1.0e-12
            and _in_range(ss["massless_metric_slip_1e16_b_floor_10tev_joint"], 1.0e-16, 1.0e-10)
            and abs(float(ss["massless_metric_slip_1e16_b_floor_10tev_joint"]) - ms_fl_exp) / ms_fl_exp < 1.0e-12
            and _in_range(ss["massless_alpha_w_1e16_b_floor_10tev_joint"], 1.0, 1.0e3)
            and abs(float(ss["massless_alpha_w_1e16_b_floor_10tev_joint"]) - aw_fl_exp) / aw_fl_exp < 1.0e-12):
        return False
    return True


def run_p27b() -> Dict[str, Any]:
    res = _compute_p27b_bulk_subtracted_geo3()
    res["passed"] = False
    res["passed"] = _check_p27b(res)
    return res


# =============================================================================
# MODULE P27A: BULK-PRESSURE TRAP, BREATHING GAP & 3D COUPLED TEGR-RADION BVP
# =============================================================================

def _compute_p27a_rigidity_and_bvp(
    beta_m_sep: float,
    xiH_sep_ref: float,
    beta_m_joint: float,
    xiH_joint_ref: float,
) -> Dict[str, Any]:
    # --- 1. Raw SymPy Bulk-Pressure Trap (Non-Redshifted Clamp vs Local-Clock Covariant) ---
    H0_s, dH_s, Phi_s, Psi_s, Pb_s, e0_s, ep_s, epp_s = sp.symbols(
        "H0 dH Phi Psi Pb e0 ep epp", real=True
    )
    eps_H = e0_s + ep_s * dH_s + sp.Rational(1, 2) * epp_s * (dH_s ** 2)
    vol3 = 1 - 3 * Psi_s
    L_clamp = -(1 + Phi_s) * vol3 * eps_H - vol3 * Pb_s * (H0_s + dH_s)
    eq_clamp_0 = sp.simplify(sp.diff(L_clamp, dH_s).subs({Phi_s: 0, Psi_s: 0, dH_s: 0}))
    ep_eq = sp.solve(eq_clamp_0, ep_s)[0]
    eq_clamp_1 = sp.expand(sp.diff(L_clamp, dH_s).subs(ep_s, ep_eq))
    eq_clamp_lin = sp.expand(eq_clamp_1.subs({Psi_s: 0})).coeff(Phi_s, 0) + Phi_s * sp.expand(eq_clamp_1.subs({Psi_s: 0, dH_s: 0})).coeff(Phi_s, 1)
    dH_clamp = sp.simplify(sp.solve(eq_clamp_lin, dH_s)[0])
    alpha_w_clamp_sym = sp.simplify(dH_clamp / (H0_s * Phi_s))
    clamp_formula_exact = bool(sp.simplify(alpha_w_clamp_sym - Pb_s / (H0_s * epp_s)) == 0)

    # Note: clamp response scales inversely with stiffness epp_s at fixed Pb_s; benchmark Pb = H0 * epp gives alpha_w = +1.0
    # (in Probe 22's signed convention delta H / H = -alpha_w_P22 * Psi with Psi = -Phi, alpha_w_P22 = alpha_w_clamp)
    alpha_w_clamp_val = float(alpha_w_clamp_sym.subs({Pb_s: 1, H0_s: 2, epp_s: sp.Rational(1, 2)}))
    wep_crash_clamp = float(beta_m_sep * alpha_w_clamp_val)

    L_cov = -(1 + Phi_s) * vol3 * (eps_H + Pb_s * (H0_s + dH_s))
    eq_cov_1 = sp.expand(sp.diff(L_cov, dH_s).subs(ep_s, ep_eq))
    dH_cov = sp.simplify(sp.solve(eq_cov_1, dH_s)[0])
    cov_alpha_w_zero_exact = bool(dH_cov == 0)

    # --- 2. Illustrative 1D Self-Bound phi^4 Kink Sturm-Liouville Spectrum ---
    def _solve_kink_sl(n_pts: int) -> Tuple[float, float, float]:
        dw_k = 2.0 * P27A_KINK_L / float(n_pts)
        wk = -P27A_KINK_L + (np.arange(n_pts, dtype=np.float64) + 0.5) * dw_k
        Vk = 2.0 - 3.0 / (np.cosh(wk / math.sqrt(2.0)) ** 2)
        diag_k = np.full(n_pts, 2.0 / (dw_k * dw_k), dtype=np.float64) + Vk
        diag_k[0] = 1.0 / (dw_k * dw_k) + Vk[0]
        diag_k[-1] = 1.0 / (dw_k * dw_k) + Vk[-1]
        off_k = np.full(n_pts - 1, -1.0 / (dw_k * dw_k), dtype=np.float64)
        evs = sla.eigh_tridiagonal(diag_k, off_k, eigvals_only=True, select="i", select_range=(0, 2))
        return float(evs[0]), float(evs[1]), float(evs[2])

    evW_b, evH_b, evC_b = _solve_kink_sl(P27A_KINK_N_BASE)
    evW_f, evH_f, evC_f = _solve_kink_sl(P27A_KINK_N_FINE)
    kink_evH_rel_err_fine = abs(evH_f - 1.5) / 1.5
    kink_evW_conv_ratio = abs(evW_b) / abs(evW_f)

    # --- 3. Raw 4x4 SymPy 3-Field Coupled F(sigma) R + Massive Radion + Matter ---
    t_c, x_c, y_c, z_c = sp.symbols("t_c x_c y_c z_c", real=True)
    Pf = sp.Function("P_f")(z_c)
    Sf = sp.Function("S_f")(z_c)
    sgf = sp.Function("sg_f")(z_c)
    ep_s2 = sp.Symbol("ep_s2")
    Mpl2_s, xiH_s, KH_s, mH_s, rho_s, bm_s, bm2_s, k_s = sp.symbols(
        "Mpl2 xiH KH mH rho bm bm2 k_s", positive=True
    )
    g_4 = sp.diag(-(1 + 2 * ep_s2 * Pf), 1 - 2 * ep_s2 * Sf, 1 - 2 * ep_s2 * Sf, 1 - 2 * ep_s2 * Sf)
    ginv_4 = g_4.inv()
    coords_4 = [t_c, x_c, y_c, z_c]
    Gam_4 = [[[sp.S(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for mu in range(4):
        for a in range(4):
            for b in range(4):
                acc = sp.S(0)
                for l_i in range(4):
                    dg = sp.diff(g_4[l_i, a], coords_4[b]) + sp.diff(g_4[l_i, b], coords_4[a]) - sp.diff(g_4[a, b], coords_4[l_i])
                    if dg != 0:
                        acc += sp.Rational(1, 2) * ginv_4[mu, l_i] * dg
                Gam_4[mu][a][b] = sp.series(acc, ep_s2, 0, 3).removeO()
    R_4 = sp.S(0)
    for a in range(4):
        for b in range(4):
            if ginv_4[a, b] == 0:
                continue
            Rab = sp.S(0)
            for c in range(4):
                Rab += sp.diff(Gam_4[c][a][b], coords_4[c]) - sp.diff(Gam_4[c][a][c], coords_4[b])
                for m_i in range(4):
                    Rab += Gam_4[c][c][m_i] * Gam_4[m_i][a][b] - Gam_4[c][b][m_i] * Gam_4[m_i][a][c]
            R_4 += ginv_4[a, b] * Rab
    sqg_4 = sp.sqrt(-g_4.det())
    L_g2 = sp.expand(sp.series(sp.Rational(1, 2) * Mpl2_s * (1 + ep_s2 * xiH_s * sgf) * sqg_4 * R_4, ep_s2, 0, 3).removeO().coeff(ep_s2, 2))
    L_tot = L_g2 - sp.Rational(1, 2) * KH_s * (sp.diff(sgf, z_c) ** 2 + (mH_s ** 2) * (sgf ** 2)) - rho_s * (Pf + bm_s * sgf)

    def _el_1d(expr: sp.Expr, fn: sp.Expr) -> sp.Expr:
        return sp.simplify(
            sp.diff(expr, fn)
            - sp.diff(sp.diff(expr, sp.diff(fn, z_c)), z_c)
            + sp.diff(sp.diff(expr, sp.diff(fn, z_c, 2)), z_c, 2)
        )

    elP = _el_1d(L_tot, Pf)
    elS = _el_1d(L_tot, Sf)
    elG = _el_1d(L_tot, sgf)
    Phi_k, Psi_k, sig_k = sp.symbols("Phi_k Psi_k sig_k", real=True)
    sub_pw = {
        sp.diff(Pf, z_c, 2): -(k_s ** 2) * Phi_k,
        sp.diff(Sf, z_c, 2): -(k_s ** 2) * Psi_k,
        sp.diff(sgf, z_c, 2): -(k_s ** 2) * sig_k,
        Pf: Phi_k,
        Sf: Psi_k,
        sgf: sig_k,
    }
    sol_k = sp.solve([elP.subs(sub_pw), elS.subs(sub_pw), elG.subs(sub_pw)], [Phi_k, Psi_k, sig_k])

    K_eff_s = KH_s + sp.Rational(3, 2) * (xiH_s ** 2) * Mpl2_s
    m_eff2_s = KH_s * (mH_s ** 2) / K_eff_s
    sig_target = -rho_s * (2 * bm_s - xiH_s) / (2 * K_eff_s * (k_s ** 2 + m_eff2_s))
    V2_eff_k = sp.simplify(sol_k[Phi_k] + bm2_s * sol_k[sig_k])
    V2_target = -rho_s / (2 * Mpl2_s * k_s ** 2) - rho_s * (2 * bm_s - xiH_s) * (2 * bm2_s - xiH_s) / (4 * K_eff_s * (k_s ** 2 + m_eff2_s))
    bd_sym_sig_exact = bool(sp.simplify(sol_k[sig_k] - sig_target) == 0)
    bd_sym_V2_exact = bool(sp.simplify(V2_eff_k - V2_target) == 0)
    om_bd = KH_s / (Mpl2_s * xiH_s ** 2)
    gam_bd_raw = sp.simplify((sol_k[Psi_k] / sol_k[Phi_k]).subs({bm_s: 0, mH_s: 0}))
    bd_gamma_exact = bool(sp.simplify(gam_bd_raw - (1 + om_bd) / (2 + om_bd)) == 0)
    long_range_univ_exact = bool(sp.simplify(sp.limit(k_s ** 2 * V2_eff_k, k_s, 0) + rho_s / (2 * Mpl2_s)) == 0)

    # --- 4. Live 3D Coupled Spherical BVP for BOTH Self-Consistent Deformation Pairs! ---
    def _solve_3d_radion_bvp(n_r: int, m_h_val: float, k_h_val: float, xi_h_val: float, bm_src: float) -> Dict[str, float]:
        dr = P27A_BVP_RMAX / float(n_r)
        r = (np.arange(n_r, dtype=np.float64) + 0.5) * dr
        r_p = (np.arange(n_r, dtype=np.float64) + 1.0) * dr
        r_m = np.arange(n_r, dtype=np.float64) * dr
        rho_raw = np.exp(-0.5 * (r / P27A_BVP_RS) ** 2)
        vol_w = 4.0 * math.pi * (r ** 2) * dr
        rho = rho_raw / float(np.sum(vol_w * rho_raw))

        k_eff = k_h_val + 1.5 * (xi_h_val ** 2)
        m_eff = math.sqrt(k_h_val / k_eff) * m_h_val

        def _build_lap_mat(decay_rate: float) -> sps.csc_matrix:
            inv_vol = 1.0 / (r * r * dr * dr)
            main = np.zeros(n_r, dtype=np.float64)
            upper = np.zeros(n_r - 1, dtype=np.float64)
            lower = np.zeros(n_r - 1, dtype=np.float64)
            upper[:] = (r_p[:-1] ** 2) * inv_vol[:-1]
            lower[:] = (r_m[1:] ** 2) * inv_vol[1:]
            main[:-1] -= (r_p[:-1] ** 2) * inv_vol[:-1]
            main[1:] -= (r_m[1:] ** 2) * inv_vol[1:]
            c_rb = decay_rate + 1.0 / P27A_BVP_RMAX
            alpha_rb = (1.0 - 0.5 * dr * c_rb) / (1.0 + 0.5 * dr * c_rb)
            main[-1] += (r_p[-1] ** 2) * inv_vol[-1] * (alpha_rb - 1.0)
            return sps.diags([lower, main, upper], [-1, 0, 1], shape=(n_r, n_r), format="csc")

        L_1r = _build_lap_mat(0.0)
        L_sg = _build_lap_mat(m_eff)
        I_n = sps.eye(n_r, format="csc")
        Z_n = sps.csc_matrix((n_r, n_r), dtype=np.float64)
        A_blk = sps.bmat([
            [Z_n, 2.0 * L_1r, -xi_h_val * L_sg],
            [2.0 * L_1r, -2.0 * L_1r, 2.0 * xi_h_val * L_sg],
            [-xi_h_val * L_1r, 2.0 * xi_h_val * L_1r, k_h_val * L_sg - (k_h_val * (m_h_val ** 2)) * I_n],
        ], format="csc")
        rhs_3 = np.concatenate([rho, np.zeros(n_r), bm_src * rho])
        sol_3 = spsla.spsolve(A_blk, rhs_3)
        Phi_r = sol_3[:n_r]
        Psi_r = sol_3[n_r:2 * n_r]
        sig_r = sol_3[2 * n_r:]
        lin_resid = float(np.linalg.norm(A_blk @ sol_3 - rhs_3) / max(np.linalg.norm(rhs_3), 1.0e-15))

        idx_ext = int(round(P27A_BVP_R_EXT / dr - 0.5))
        r_e = float(r[idx_ext])
        dPhi_dr = float((Phi_r[idx_ext + 1] - Phi_r[idx_ext - 1]) / (2.0 * dr))
        dPsi_dr = float((Psi_r[idx_ext + 1] - Psi_r[idx_ext - 1]) / (2.0 * dr))
        dsig_dr = float((sig_r[idx_ext + 1] - sig_r[idx_ext - 1]) / (2.0 * dr))
        f_gr = 1.0 / (8.0 * math.pi * r_e * r_e)
        gamma_ext = float(Psi_r[idx_ext] / Phi_r[idx_ext])
        a_ferm = dPhi_dr + bm_src * dsig_dr
        a_bos = dPhi_dr
        eta_wep = float(2.0 * (a_ferm - a_bos) / (a_ferm + a_bos))

        # Asymptotic exterior Gaussian Yukawa formulas (erfc tail ~ 1e-15 at r_e = 10 R_s)
        # plus exact closed-form Gaussian-source Yukawa center potential:
        exp_yuk = math.exp(0.5 * (m_eff * P27A_BVP_RS) ** 2 - m_eff * r_e)
        sig_an_ext = -(2.0 * bm_src - xi_h_val) / (8.0 * math.pi * k_eff) * exp_yuk / r_e
        phi_over_gr_an = 1.0 - (xi_h_val * (2.0 * bm_src - xi_h_val) / (2.0 * k_eff)) * exp_yuk
        psi_over_gr_an = 1.0 + (xi_h_val * (2.0 * bm_src - xi_h_val) / (2.0 * k_eff)) * exp_yuk
        gamma_an = psi_over_gr_an / phi_over_gr_an
        yuk_f = (1.0 + m_eff * r_e) * exp_yuk
        dphi_over_fgr_an = 1.0 - (xi_h_val * (2.0 * bm_src - xi_h_val) / (2.0 * k_eff)) * yuk_f
        dpsi_over_fgr_an = 1.0 + (xi_h_val * (2.0 * bm_src - xi_h_val) / (2.0 * k_eff)) * yuk_f
        a_ferm_an = 1.0 + ((2.0 * bm_src - xi_h_val) ** 2 / (2.0 * k_eff)) * yuk_f
        eta_wep_an = float(2.0 * (a_ferm_an - dphi_over_fgr_an) / (a_ferm_an + dphi_over_fgr_an))
        x_cen = m_eff * P27A_BVP_RS / math.sqrt(2.0)
        sig_cen_an = float(
            -(2.0 * bm_src - xi_h_val) / (8.0 * math.pi * k_eff)
            * math.sqrt(2.0 / math.pi) / P27A_BVP_RS
            * (1.0 - math.sqrt(math.pi) * x_cen * float(spsp.erfcx(x_cen)))
        )
        phi_gr_e = -1.0 / (8.0 * math.pi * r_e)
        abs_aw_ext = float(abs(sig_r[idx_ext] / Phi_r[idx_ext]))
        abs_aw_an = float(abs(sig_an_ext / (phi_over_gr_an * phi_gr_e)))
        return {
            "nr": int(n_r),
            "r_ext": r_e,
            "lin_resid": lin_resid,
            "Phi_ext_over_GR": float(Phi_r[idx_ext] / phi_gr_e),
            "Psi_ext_over_GR": float(Psi_r[idx_ext] / phi_gr_e),
            "dPhi_over_FGR": float(dPhi_dr / f_gr),
            "dPsi_over_FGR": float(dPsi_dr / f_gr),
            "gamma_ppn_ext": gamma_ext,
            "gamma_ppn_analytic": float(gamma_an),
            "abs_alpha_w_ext": abs_aw_ext,
            "abs_alpha_w_analytic": abs_aw_an,
            "a_ferm_over_FGR": float(a_ferm / f_gr),
            "a_bos_over_FGR": float(a_bos / f_gr),
            "eta_wep_ext": eta_wep,
            "eta_wep_analytic": eta_wep_an,
            "eta_wep_vs_analytic_rel_err": float(abs(eta_wep - eta_wep_an) / max(abs(eta_wep_an), 1.0e-15)),
            "dPhi_vs_analytic_rel_err": float(abs(dPhi_dr / f_gr - dphi_over_fgr_an) / abs(dphi_over_fgr_an)),
            "dPsi_vs_analytic_rel_err": float(abs(dPsi_dr / f_gr - dpsi_over_fgr_an) / abs(dpsi_over_fgr_an)),
            "sig_center": float(sig_r[0]),
            "sig_center_analytic": sig_cen_an,
            "sig_center_vs_analytic_rel_err": float(abs(float(sig_r[0]) - sig_cen_an) / abs(sig_cen_an)),
            "sig_ext": float(sig_r[idx_ext]),
            "sig_ext_analytic": float(sig_an_ext),
            "sig_ext_vs_analytic_rel_err": float(abs(float(sig_r[idx_ext]) - sig_an_ext) / max(abs(sig_an_ext), 1.0e-15)),
            "rho_center": float(rho[0]),
        }

    # Preparation 1 (Pure Bilayer Separation Breathing): matched (beta_m_sep ~ -5.20, base-box xiH_sep(16) ~ -3.67e-5)
    sep_m0_b = _solve_3d_radion_bvp(P27A_BVP_NR_BASE, 0.0, 1.0, xiH_sep_ref, beta_m_sep)
    sep_m0_f = _solve_3d_radion_bvp(P27A_BVP_NR_FINE, 0.0, 1.0, xiH_sep_ref, beta_m_sep)
    sep_gap_b = _solve_3d_radion_bvp(P27A_BVP_NR_BASE, P27A_BVP_MH, 1.0, xiH_sep_ref, beta_m_sep)
    sep_gap_f = _solve_3d_radion_bvp(P27A_BVP_NR_FINE, P27A_BVP_MH, 1.0, xiH_sep_ref, beta_m_sep)

    # Preparation 2 (Joint Geometric Dilation): matched (beta_m_joint ~ -1.00, xiH_joint(16) ~ -0.0660)
    jnt_m0_b = _solve_3d_radion_bvp(P27A_BVP_NR_BASE, 0.0, 1.0, xiH_joint_ref, beta_m_joint)
    jnt_m0_f = _solve_3d_radion_bvp(P27A_BVP_NR_FINE, 0.0, 1.0, xiH_joint_ref, beta_m_joint)
    jnt_gap_b = _solve_3d_radion_bvp(P27A_BVP_NR_BASE, P27A_BVP_MH, 1.0, xiH_joint_ref, beta_m_joint)
    jnt_gap_f = _solve_3d_radion_bvp(P27A_BVP_NR_FINE, P27A_BVP_MH, 1.0, xiH_joint_ref, beta_m_joint)

    sep_m0_conv = abs(sep_m0_b["sig_center"] - sep_m0_f["sig_center"]) / abs(sep_m0_b["sig_center"])
    sep_gap_conv = abs(sep_gap_b["sig_center"] - sep_gap_f["sig_center"]) / abs(sep_gap_b["sig_center"])
    jnt_m0_conv = abs(jnt_m0_b["sig_center"] - jnt_m0_f["sig_center"]) / abs(jnt_m0_b["sig_center"])
    jnt_gap_conv = abs(jnt_gap_b["sig_center"] - jnt_gap_f["sig_center"]) / abs(jnt_gap_b["sig_center"])

    # --- 5. Strictly Matched Physical Scale Table WITH Explicit Source Geometry! ---
    # Leading pure-fermion vs bare-boson massless separation stiffness floor for MICROSCOPE (eta < 1e-15):
    #   eta_WEP = 2 (a_f - a_b) / (a_f + a_b) ~ |beta_m * (2*beta_m - xi)| / (K_H / M_Pl^2)  (R3 Low 1!)
    massless_sep_kh_floor_microscope = float(abs(beta_m_sep * (2.0 * beta_m_sep - xiH_sep_ref)) / 1.0e-15)

    def _surf_alpha_w(bm_val: float, xi_val: float, m_b_gev: float, radius_m: float) -> float:
        keff_r = 1.0 + 1.5 * ((xi_val * P27_MPL_RED_GEV / m_b_gev) ** 2)
        meff_gev = m_b_gev / math.sqrt(keff_r)
        x_r = meff_gev * radius_m / P27_HBARC_GEV_M
        # Asymptotic uniform-sphere exterior surface Yukawa form factor 3 e^(-x)(x cosh x - sinh x)/x^3 ~ (3/(2 x^2))(1 - 1/x)
        # Exact metric-potential normalization: q = sigma / Phi_GR, |sigma / Phi| = |q / (1 - xi * q / 2)| (R4 High 2!)
        f_surf = (1.5 / (x_r * x_r)) * (1.0 - 1.0 / x_r)
        q_val = (2.0 * bm_val - xi_val) * ((P27_MPL_RED_GEV / m_b_gev) ** 2) / keff_r * f_surf
        return float(abs(q_val / (1.0 - 0.5 * xi_val * q_val)))

    # Thin-brane Lam*H0 = 32 reference slice at M_b = M_Pl (matched joint dilation: beta_m_joint & xiH_joint(16)):
    meff_ratio_thin32 = 1.0 / math.sqrt(1.0 + 1.5 * (xiH_joint_ref ** 2))
    sig_nuc_thin32_joint = abs(beta_m_joint - 0.5 * xiH_joint_ref) * P27_RHO_NUC_GEV4 / (P27_MPL_RED_GEV ** 4)
    aw_surf_rEW_thin32 = _surf_alpha_w(beta_m_joint, xiH_joint_ref, P27_MPL_RED_GEV, P27_EOTWASH_M)
    aw_surf_earth_thin32 = _surf_alpha_w(beta_m_joint, xiH_joint_ref, P27_MPL_RED_GEV, P27_EARTH_RADIUS_M)

    return {
        "bulk_pressure_trap": {
            "clamp_alpha_w_formula_exact": clamp_formula_exact,
            "clamp_mustfail_alpha_w": alpha_w_clamp_val,
            "clamp_mustfail_wep_crash_da_over_g": wep_crash_clamp,
            "covariant_local_clock_alpha_w_zero_exact": cov_alpha_w_zero_exact,
        },
        "domain_wall_breathing_gap": {
            "base_evW_translation": evW_b,
            "base_evH_breathing": evH_b,
            "base_evC_continuum": evC_b,
            "fine_evW_translation": evW_f,
            "fine_evH_breathing": evH_f,
            "fine_evC_continuum": evC_f,
            "evH_over_mbulk2_fine": float(evH_f / 2.0),
            "evH_rel_err_vs_exact_3half": float(kink_evH_rel_err_fine),
            "evW_zero_conv_ratio_base_over_fine": float(kink_evW_conv_ratio),
        },
        "sympy_3field_tegr_radion": {
            "bd_sym_sig_exact": bd_sym_sig_exact,
            "bd_sym_V2_exact": bd_sym_V2_exact,
            "bd_gamma_ppn_exact": bd_gamma_exact,
            "long_range_massive_univ_exact": long_range_univ_exact,
        },
        "bvp_inputs_from_p27b": {
            "beta_m_sep": float(beta_m_sep),
            "xiH_sep_ref": float(xiH_sep_ref),
            "beta_m_joint": float(beta_m_joint),
            "xiH_joint_ref": float(xiH_joint_ref),
        },
        "bvp_sep_massless_mustfail_base": sep_m0_b,
        "bvp_sep_massless_mustfail_fine": sep_m0_f,
        "bvp_sep_massless_conv_rel": float(sep_m0_conv),
        "bvp_sep_gapped_pass_base": sep_gap_b,
        "bvp_sep_gapped_pass_fine": sep_gap_f,
        "bvp_sep_gapped_conv_rel": float(sep_gap_conv),
        "bvp_joint_massless_mustfail_base": jnt_m0_b,
        "bvp_joint_massless_mustfail_fine": jnt_m0_f,
        "bvp_joint_massless_conv_rel": float(jnt_m0_conv),
        "bvp_joint_gapped_pass_base": jnt_gap_b,
        "bvp_joint_gapped_pass_fine": jnt_gap_f,
        "bvp_joint_gapped_conv_rel": float(jnt_gap_conv),
        "physical_scales": {
            "massless_sep_kh_over_mpl2_floor_microscope": massless_sep_kh_floor_microscope,
            "thin_lamH0_32_planck_joint_meff_over_mH": float(meff_ratio_thin32),
            "thin_lamH0_32_planck_joint_m_eff_times_rEW": float(meff_ratio_thin32 * P27_MPL_RED_GEV * P27_EOTWASH_M / P27_HBARC_GEV_M),
            "thin_lamH0_32_planck_joint_nuclear_sig_shift": float(sig_nuc_thin32_joint),
            "thin_lamH0_32_planck_joint_surf_alpha_w_rEW": aw_surf_rEW_thin32,
            "thin_lamH0_32_planck_joint_surf_alpha_w_earth": aw_surf_earth_thin32,
        },
    }


def _attach_thick_scale_diagnostics(
    p27a: Dict[str, Any], xiH_thick_10tev_joint: float, xiH_thick_10tev_sep: float
) -> None:
    """Attaches strictly matched 10 TeV thick-brane joint & separation screening, source-geometry surface |sig/Phi|, and nuclear diagnostics."""
    inp = p27a["bvp_inputs_from_p27b"]
    bm_j = float(inp["beta_m_joint"])
    bm_s = float(inp["beta_m_sep"])
    keff_j = 1.0 + 1.5 * ((xiH_thick_10tev_joint * P27_MPL_RED_GEV / P27_THICK_INV_H0_GEV) ** 2)
    keff_s = 1.0 + 1.5 * ((xiH_thick_10tev_sep * P27_MPL_RED_GEV / P27_THICK_INV_H0_GEV) ** 2)
    meff_j = 1.0 / math.sqrt(keff_j)
    meff_s = 1.0 / math.sqrt(keff_s)
    r_ew_factor = P27_THICK_INV_H0_GEV * P27_EOTWASH_M / P27_HBARC_GEV_M
    r_ea_factor = P27_THICK_INV_H0_GEV * P27_EARTH_RADIUS_M / P27_HBARC_GEV_M
    r_fm_factor = P27_THICK_INV_H0_GEV * P27_VAC_GAP_FM_M / P27_HBARC_GEV_M
    scale_rat2 = (P27_MPL_RED_GEV / P27_THICK_INV_H0_GEV) ** 2

    def _f_surf(x_v: float) -> float:
        return (1.5 / (x_v * x_v)) * (1.0 - 1.0 / x_v)

    def _aw_from_q(q_v: float, xi_v: float) -> float:
        return float(abs(q_v / (1.0 - 0.5 * xi_v * q_v)))

    ps = p27a["physical_scales"]
    ps["thick_10tev_joint_xiH_imported"] = float(xiH_thick_10tev_joint)
    ps["thick_10tev_joint_meff_over_mH"] = float(meff_j)
    ps["thick_10tev_joint_m_eff_times_rEW"] = float(meff_j * r_ew_factor)
    ps["thick_10tev_joint_m_eff_times_1fm_gap"] = float(meff_j * r_fm_factor)
    ps["thick_10tev_joint_nuclear_sig_shift"] = float(abs(bm_j - 0.5 * xiH_thick_10tev_joint) * P27_RHO_NUC_GEV4 / (P27_THICK_INV_H0_GEV ** 4))
    ps["thick_10tev_joint_surf_alpha_w_rEW"] = _aw_from_q((2.0 * bm_j - xiH_thick_10tev_joint) * scale_rat2 / keff_j * _f_surf(meff_j * r_ew_factor), xiH_thick_10tev_joint)
    ps["thick_10tev_joint_surf_alpha_w_earth"] = _aw_from_q((2.0 * bm_j - xiH_thick_10tev_joint) * scale_rat2 / keff_j * _f_surf(meff_j * r_ea_factor), xiH_thick_10tev_joint)
    ps["thick_10tev_sep_xiH_imported"] = float(xiH_thick_10tev_sep)
    ps["thick_10tev_sep_meff_over_mH"] = float(meff_s)
    ps["thick_10tev_sep_m_eff_times_rEW"] = float(meff_s * r_ew_factor)
    ps["thick_10tev_sep_m_eff_times_1fm_gap"] = float(meff_s * r_fm_factor)
    ps["thick_10tev_sep_nuclear_sig_shift"] = float(abs(bm_s - 0.5 * xiH_thick_10tev_sep) * P27_RHO_NUC_GEV4 / (P27_THICK_INV_H0_GEV ** 4))
    ps["thick_10tev_sep_surf_alpha_w_rEW"] = _aw_from_q((2.0 * bm_s - xiH_thick_10tev_sep) * scale_rat2 / keff_s * _f_surf(meff_s * r_ew_factor), xiH_thick_10tev_sep)
    ps["thick_10tev_sep_surf_alpha_w_earth"] = _aw_from_q((2.0 * bm_s - xiH_thick_10tev_sep) * scale_rat2 / keff_s * _f_surf(meff_s * r_ea_factor), xiH_thick_10tev_sep)


def _check_bvp_entry(
    b_d: Dict[str, Any], bm_v: float, xi_v: float, is_gapped: bool, expect_big_gamma_slip: bool, expected_nr: int
) -> bool:
    exp_bvp = {
        "nr", "r_ext", "lin_resid", "Phi_ext_over_GR", "Psi_ext_over_GR",
        "dPhi_over_FGR", "dPsi_over_FGR", "gamma_ppn_ext", "gamma_ppn_analytic",
        "abs_alpha_w_ext", "abs_alpha_w_analytic",
        "a_ferm_over_FGR", "a_bos_over_FGR", "eta_wep_ext", "eta_wep_analytic",
        "eta_wep_vs_analytic_rel_err", "dPhi_vs_analytic_rel_err", "dPsi_vs_analytic_rel_err",
        "sig_center", "sig_center_analytic", "sig_center_vs_analytic_rel_err",
        "sig_ext", "sig_ext_analytic", "sig_ext_vs_analytic_rel_err", "rho_center",
    }
    if not isinstance(b_d, dict) or set(b_d.keys()) != exp_bvp:
        return False
    if not (type(b_d["nr"]) is int and b_d["nr"] == expected_nr):
        return False
    if not all(_is_finite_real(b_d[k]) for k in exp_bvp if k != "nr"):
        return False
    # Exact grid cell center r_ext & exact discrete Gaussian peak rho_center check (closes R3 H1 rho_center=0.08!)
    dr_exp = P27A_BVP_RMAX / float(expected_nr)
    r_grid_chk = (np.arange(expected_nr, dtype=np.float64) + 0.5) * dr_exp
    rho_raw_chk = np.exp(-0.5 * (r_grid_chk / P27A_BVP_RS) ** 2)
    rho_cen_exp = float(rho_raw_chk[0] / np.sum(4.0 * math.pi * (r_grid_chk ** 2) * dr_exp * rho_raw_chk))
    idx_exp = int(round(P27A_BVP_R_EXT / dr_exp - 0.5))
    r_e_exp = (idx_exp + 0.5) * dr_exp
    if not (abs(float(b_d["r_ext"]) - r_e_exp) < 1.0e-12
            and _in_range(b_d["lin_resid"], 0.0, 1.0e-10)
            and abs(float(b_d["rho_center"]) - rho_cen_exp) / rho_cen_exp < 1.0e-12
            and float(b_d["Phi_ext_over_GR"]) > 0.5
            and float(b_d["Psi_ext_over_GR"]) > 0.5
            and float(b_d["sig_center"]) > 0.005):
        return False
    # Non-negativity on ALL relative error fields (closes R2 H3 negative sub-tolerance error bypass!)
    for rk in ("eta_wep_vs_analytic_rel_err", "dPhi_vs_analytic_rel_err", "dPsi_vs_analytic_rel_err",
               "sig_center_vs_analytic_rel_err", "sig_ext_vs_analytic_rel_err", "abs_alpha_w_ext", "abs_alpha_w_analytic"):
        if float(b_d[rk]) < 0.0:
            return False
    a_f = float(b_d["a_ferm_over_FGR"])
    a_b = float(b_d["a_bos_over_FGR"])
    if a_f <= 0.0 or a_b <= 0.0 or (a_f + a_b) <= 0.0:
        return False
    if abs(float(b_d["dPhi_over_FGR"]) - a_b) > 1.0e-12:
        return False
    # Exact 3-field coupled BVP gradient identity on BOTH massless & gapped entries (closes R4 H1 gapped dPsi/dPhi=0.999!):
    #   Psi - Phi = xi * sigma  =>  dPsi - dPhi = (xi / beta_m) * (a_ferm - a_bos)
    if abs((float(b_d["dPsi_over_FGR"]) - float(b_d["dPhi_over_FGR"])) - (xi_v / bm_v) * (a_f - a_b)) > 1.0e-11:
        return False
    # Exact gamma_ppn_ext == Psi_ext_over_GR / Phi_ext_over_GR identity!
    gam_from_pot = float(b_d["Psi_ext_over_GR"]) / float(b_d["Phi_ext_over_GR"])
    if abs(float(b_d["gamma_ppn_ext"]) - gam_from_pot) > 1.0e-12:
        return False
    r_e = float(b_d["r_ext"])
    phi_gr_e = -1.0 / (8.0 * math.pi * r_e)
    aw_rec = abs(float(b_d["sig_ext"]) / (float(b_d["Phi_ext_over_GR"]) * phi_gr_e))
    if abs(float(b_d["abs_alpha_w_ext"]) - aw_rec) > 1.0e-12:
        return False

    k_eff = 1.0 + 1.5 * (xi_v ** 2)
    me = math.sqrt(1.0 / k_eff) * P27A_BVP_MH if is_gapped else 0.0
    exp_yuk = math.exp(0.5 * (me * P27A_BVP_RS) ** 2 - me * r_e)
    sig_an_exp = -(2.0 * bm_v - xi_v) / (8.0 * math.pi * k_eff) * exp_yuk / r_e
    phi_gr_an = 1.0 - (xi_v * (2.0 * bm_v - xi_v) / (2.0 * k_eff)) * exp_yuk
    psi_gr_an = 1.0 + (xi_v * (2.0 * bm_v - xi_v) / (2.0 * k_eff)) * exp_yuk
    gam_an_exp = psi_gr_an / phi_gr_an
    aw_an_exp = abs(sig_an_exp / (phi_gr_an * phi_gr_e))
    yuk_f = (1.0 + me * r_e) * exp_yuk
    dphi_an_exp = 1.0 - (xi_v * (2.0 * bm_v - xi_v) / (2.0 * k_eff)) * yuk_f
    dpsi_an_exp = 1.0 + (xi_v * (2.0 * bm_v - xi_v) / (2.0 * k_eff)) * yuk_f
    af_an_exp = 1.0 + ((2.0 * bm_v - xi_v) ** 2 / (2.0 * k_eff)) * yuk_f
    eta_an_exp = 2.0 * (af_an_exp - dphi_an_exp) / (af_an_exp + dphi_an_exp)
    x_cen = me * P27A_BVP_RS / math.sqrt(2.0)
    sig_cen_an_exp = -(2.0 * bm_v - xi_v) / (8.0 * math.pi * k_eff) * math.sqrt(2.0 / math.pi) / P27A_BVP_RS * (1.0 - math.sqrt(math.pi) * x_cen * float(spsp.erfcx(x_cen)))

    eta_rec = 2.0 * (a_f - a_b) / (a_f + a_b)
    rel_sig_rec = abs(float(b_d["sig_ext"]) - sig_an_exp) / abs(sig_an_exp)
    rel_cen_rec = abs(float(b_d["sig_center"]) - sig_cen_an_exp) / abs(sig_cen_an_exp)
    rel_eta_rec = abs(float(b_d["eta_wep_ext"]) - eta_an_exp) / abs(eta_an_exp)
    rel_dp_rec = abs(float(b_d["dPhi_over_FGR"]) - dphi_an_exp) / abs(dphi_an_exp)
    rel_ds_rec = abs(float(b_d["dPsi_over_FGR"]) - dpsi_an_exp) / abs(dpsi_an_exp)
    max_cen_tol = 2.0e-3 if expected_nr == P27A_BVP_NR_BASE else 6.0e-4
    if (abs(float(b_d["sig_ext_analytic"]) - sig_an_exp) / abs(sig_an_exp) > 1.0e-12
            or abs(float(b_d["sig_center_analytic"]) - sig_cen_an_exp) / abs(sig_cen_an_exp) > 1.0e-12
            or abs(float(b_d["gamma_ppn_analytic"]) - gam_an_exp) / abs(gam_an_exp) > 1.0e-12
            or abs(float(b_d["abs_alpha_w_analytic"]) - aw_an_exp) / abs(aw_an_exp) > 1.0e-12
            or abs(float(b_d["eta_wep_analytic"]) - eta_an_exp) / abs(eta_an_exp) > 1.0e-12
            or abs(float(b_d["eta_wep_ext"]) - eta_rec) > 1.0e-12
            or abs(float(b_d["sig_center_vs_analytic_rel_err"]) - rel_cen_rec) > 1.0e-12
            or abs(float(b_d["sig_ext_vs_analytic_rel_err"]) - rel_sig_rec) > 1.0e-12
            or abs(float(b_d["eta_wep_vs_analytic_rel_err"]) - rel_eta_rec) > 1.0e-12
            or abs(float(b_d["dPhi_vs_analytic_rel_err"]) - rel_dp_rec) > 1.0e-12
            or abs(float(b_d["dPsi_vs_analytic_rel_err"]) - rel_ds_rec) > 1.0e-12
            or rel_cen_rec > max_cen_tol
            or abs(float(b_d["Phi_ext_over_GR"]) - phi_gr_an) / abs(phi_gr_an) > 5.0e-3
            or abs(float(b_d["Psi_ext_over_GR"]) - psi_gr_an) / abs(psi_gr_an) > 5.0e-3
            or rel_dp_rec > 5.0e-3 or rel_ds_rec > 5.0e-3):
        return False
    # Signed slip checks on BOTH (gamma - 1) AND massless force-gradient ratio dPsi/dPhi (closes R3 H1 dPsi/dPhi flip!)
    slip_ext = float(b_d["gamma_ppn_ext"]) - 1.0
    slip_an = gam_an_exp - 1.0
    if not is_gapped:
        dgrad_ratio = float(b_d["dPsi_over_FGR"]) / float(b_d["dPhi_over_FGR"])
        if not (slip_ext * slip_an > 0.0
                and abs(slip_ext - slip_an) / abs(slip_an) < 1.0e-5
                and abs(dgrad_ratio - float(b_d["gamma_ppn_ext"])) < 1.0e-8
                and abs(float(b_d["eta_wep_ext"])) > 0.50
                and float(b_d["abs_alpha_w_ext"]) > 1.0
                and rel_sig_rec < 5.0e-3
                and rel_eta_rec < 2.0e-3):
            return False
        if expect_big_gamma_slip and not (abs(slip_ext) > 0.10):
            return False
        if not expect_big_gamma_slip and not (abs(slip_ext) < 0.01):
            return False
    else:
        if not (abs(slip_ext) < 1.0e-7
                and slip_ext * slip_an > 0.0
                and abs(slip_ext - slip_an) <= max(5.0e-2 * abs(slip_an), 5.0e-12)
                and abs(float(b_d["eta_wep_ext"])) < 5.0e-5
                and float(b_d["abs_alpha_w_ext"]) < 5.0e-7
                and abs(a_f - 1.0) < 2.0e-3
                and abs(a_b - 1.0) < 2.0e-3
                and rel_sig_rec < 1.0e-2
                and rel_eta_rec < 1.0e-2):
            return False
    return True


def _check_p27a(a: Dict[str, Any]) -> bool:
    exp_top = {
        "bulk_pressure_trap", "domain_wall_breathing_gap", "sympy_3field_tegr_radion",
        "bvp_inputs_from_p27b",
        "bvp_sep_massless_mustfail_base", "bvp_sep_massless_mustfail_fine", "bvp_sep_massless_conv_rel",
        "bvp_sep_gapped_pass_base", "bvp_sep_gapped_pass_fine", "bvp_sep_gapped_conv_rel",
        "bvp_joint_massless_mustfail_base", "bvp_joint_massless_mustfail_fine", "bvp_joint_massless_conv_rel",
        "bvp_joint_gapped_pass_base", "bvp_joint_gapped_pass_fine", "bvp_joint_gapped_conv_rel",
        "physical_scales", "passed",
    }
    if not isinstance(a, dict) or set(a.keys()) != exp_top:
        return False
    bp = a["bulk_pressure_trap"]
    dw = a["domain_wall_breathing_gap"]
    sy = a["sympy_3field_tegr_radion"]
    inp = a["bvp_inputs_from_p27b"]
    ps = a["physical_scales"]
    if not all(isinstance(x, dict) for x in (bp, dw, sy, inp, ps)):
        return False

    if set(inp.keys()) != {"beta_m_sep", "xiH_sep_ref", "beta_m_joint", "xiH_joint_ref"}:
        return False
    if not all(_is_finite_real(inp[k]) for k in inp):
        return False
    bms = float(inp["beta_m_sep"])
    xis = float(inp["xiH_sep_ref"])
    bmj = float(inp["beta_m_joint"])
    xij = float(inp["xiH_joint_ref"])
    if not (-6.0 <= bms <= -4.5 and -1.0e-3 <= xis <= -1.0e-5 and -1.05 <= bmj <= -0.95 and -0.5 <= xij <= -0.01):
        return False

    # 1. Bulk pressure trap (exact key set)
    if set(bp.keys()) != {
        "clamp_alpha_w_formula_exact", "clamp_mustfail_alpha_w",
        "clamp_mustfail_wep_crash_da_over_g", "covariant_local_clock_alpha_w_zero_exact",
    }:
        return False
    if not (_is_bool(bp["clamp_alpha_w_formula_exact"], True)
            and _in_range(bp["clamp_mustfail_alpha_w"], 1.0 - 1.0e-12, 1.0 + 1.0e-12)
            and _in_range(bp["clamp_mustfail_wep_crash_da_over_g"], -6.5, -4.0)
            and abs(float(bp["clamp_mustfail_wep_crash_da_over_g"]) - bms * float(bp["clamp_mustfail_alpha_w"])) < 1.0e-12
            and _is_bool(bp["covariant_local_clock_alpha_w_zero_exact"], True)):
        return False

    # 2. Domain-wall breathing gap (exact key set + nonzero denominator guard BEFORE dividing!)
    if set(dw.keys()) != {
        "base_evW_translation", "base_evH_breathing", "base_evC_continuum",
        "fine_evW_translation", "fine_evH_breathing", "fine_evC_continuum",
        "evH_over_mbulk2_fine", "evH_rel_err_vs_exact_3half", "evW_zero_conv_ratio_base_over_fine",
    }:
        return False
    if not (_in_range(dw["base_evW_translation"], -1.0e-3, -1.0e-7)
            and _in_range(dw["fine_evW_translation"], -3.0e-4, -1.0e-8)
            and _in_range(dw["base_evH_breathing"], 1.49, 1.51)
            and _in_range(dw["fine_evH_breathing"], 1.499, 1.501)
            and _in_range(dw["base_evC_continuum"], 1.999, 2.001)
            and _in_range(dw["fine_evC_continuum"], 1.9999, 2.0)
            and _in_range(dw["evH_over_mbulk2_fine"], 0.749, 0.751)
            and abs(float(dw["evH_over_mbulk2_fine"]) - float(dw["fine_evH_breathing"]) / 2.0) < 1.0e-12
            and _in_range(dw["evH_rel_err_vs_exact_3half"], 0.0, 5.0e-4)
            and abs(float(dw["evH_rel_err_vs_exact_3half"]) - abs(float(dw["fine_evH_breathing"]) - 1.5) / 1.5) < 1.0e-12
            and _in_range(dw["evW_zero_conv_ratio_base_over_fine"], 3.5, 4.5)
            and abs(float(dw["evW_zero_conv_ratio_base_over_fine"]) - abs(float(dw["base_evW_translation"])) / abs(float(dw["fine_evW_translation"]))) < 1.0e-10):
        return False

    # 3. SymPy 3-field checks (EXACT key set closes R1 High #5 extra-false-entry attack!)
    exp_sy = {"bd_sym_sig_exact", "bd_sym_V2_exact", "bd_gamma_ppn_exact", "long_range_massive_univ_exact"}
    if set(sy.keys()) != exp_sy or not all(_is_bool(sy[k], True) for k in exp_sy):
        return False

    # 4. Both matched BVP pairs (separation + joint dilation, with exact nr & fine-vs-base error reduction!)
    if not (_check_bvp_entry(a["bvp_sep_massless_mustfail_base"], bms, xis, False, False, P27A_BVP_NR_BASE)
            and _check_bvp_entry(a["bvp_sep_massless_mustfail_fine"], bms, xis, False, False, P27A_BVP_NR_FINE)
            and _check_bvp_entry(a["bvp_sep_gapped_pass_base"], bms, xis, True, False, P27A_BVP_NR_BASE)
            and _check_bvp_entry(a["bvp_sep_gapped_pass_fine"], bms, xis, True, False, P27A_BVP_NR_FINE)
            and _check_bvp_entry(a["bvp_joint_massless_mustfail_base"], bmj, xij, False, True, P27A_BVP_NR_BASE)
            and _check_bvp_entry(a["bvp_joint_massless_mustfail_fine"], bmj, xij, False, True, P27A_BVP_NR_FINE)
            and _check_bvp_entry(a["bvp_joint_gapped_pass_base"], bmj, xij, True, True, P27A_BVP_NR_BASE)
            and _check_bvp_entry(a["bvp_joint_gapped_pass_fine"], bmj, xij, True, True, P27A_BVP_NR_FINE)):
        return False
    for kb, kf, kc, is_gap in (
        ("bvp_sep_massless_mustfail_base", "bvp_sep_massless_mustfail_fine", "bvp_sep_massless_conv_rel", False),
        ("bvp_sep_gapped_pass_base", "bvp_sep_gapped_pass_fine", "bvp_sep_gapped_conv_rel", True),
        ("bvp_joint_massless_mustfail_base", "bvp_joint_massless_mustfail_fine", "bvp_joint_massless_conv_rel", False),
        ("bvp_joint_gapped_pass_base", "bvp_joint_gapped_pass_fine", "bvp_joint_gapped_conv_rel", True),
    ):
        sb_c = float(a[kb]["sig_center"])
        sf_c = float(a[kf]["sig_center"])
        crec = abs(sb_c - sf_c) / abs(sb_c)
        if not (_in_range(a[kc], 0.0, 5.0e-3) and abs(float(a[kc]) - crec) < 1.0e-12 and crec > 1.0e-9):
            return False
        # Fine grid MUST beat base grid error strictly (prevents base/fine swap!)
        if not (float(a[kb]["sig_center_vs_analytic_rel_err"]) > 2.5 * float(a[kf]["sig_center_vs_analytic_rel_err"])):
            return False
        if is_gap and not (float(a[kb]["eta_wep_vs_analytic_rel_err"]) > 3.0 * float(a[kf]["eta_wep_vs_analytic_rel_err"])):
            return False

    # 5. Strictly matched physical scale bounds WITH explicit source-geometry checks (exact key set!)
    exp_ps = {
        "massless_sep_kh_over_mpl2_floor_microscope",
        "thick_10tev_joint_xiH_imported", "thick_10tev_joint_meff_over_mH",
        "thick_10tev_joint_m_eff_times_rEW", "thick_10tev_joint_m_eff_times_1fm_gap",
        "thick_10tev_joint_nuclear_sig_shift", "thick_10tev_joint_surf_alpha_w_rEW",
        "thick_10tev_joint_surf_alpha_w_earth",
        "thick_10tev_sep_xiH_imported", "thick_10tev_sep_meff_over_mH",
        "thick_10tev_sep_m_eff_times_rEW", "thick_10tev_sep_m_eff_times_1fm_gap",
        "thick_10tev_sep_nuclear_sig_shift", "thick_10tev_sep_surf_alpha_w_rEW",
        "thick_10tev_sep_surf_alpha_w_earth",
        "thin_lamH0_32_planck_joint_meff_over_mH", "thin_lamH0_32_planck_joint_m_eff_times_rEW",
        "thin_lamH0_32_planck_joint_nuclear_sig_shift", "thin_lamH0_32_planck_joint_surf_alpha_w_rEW",
        "thin_lamH0_32_planck_joint_surf_alpha_w_earth",
    }
    if set(ps.keys()) != exp_ps or not all(_is_finite_real(ps[k]) for k in exp_ps):
        return False
    xi_10t_j = float(ps["thick_10tev_joint_xiH_imported"])
    xi_10t_s = float(ps["thick_10tev_sep_xiH_imported"])
    if not (-1.0e-13 <= xi_10t_j <= -1.0e-17 and -1.0e-16 <= xi_10t_s <= -1.0e-20):
        return False
    fl_exp = abs(bms * (2.0 * bms - xis)) / 1.0e-15
    keff_10t_j = 1.0 + 1.5 * ((xi_10t_j * P27_MPL_RED_GEV / P27_THICK_INV_H0_GEV) ** 2)
    keff_10t_s = 1.0 + 1.5 * ((xi_10t_s * P27_MPL_RED_GEV / P27_THICK_INV_H0_GEV) ** 2)
    keff_t32 = 1.0 + 1.5 * (xij ** 2)
    mr_10t_j, mr_10t_s, mr_t32 = 1.0 / math.sqrt(keff_10t_j), 1.0 / math.sqrt(keff_10t_s), 1.0 / math.sqrt(keff_t32)
    r_ew_10t = P27_THICK_INV_H0_GEV * P27_EOTWASH_M / P27_HBARC_GEV_M
    r_ea_10t = P27_THICK_INV_H0_GEV * P27_EARTH_RADIUS_M / P27_HBARC_GEV_M
    r_fm_10t = P27_THICK_INV_H0_GEV * P27_VAC_GAP_FM_M / P27_HBARC_GEV_M
    mew_10t_j, mfm_10t_j = mr_10t_j * r_ew_10t, mr_10t_j * r_fm_10t
    mew_10t_s, mfm_10t_s = mr_10t_s * r_ew_10t, mr_10t_s * r_fm_10t
    mew_t32 = mr_t32 * P27_MPL_RED_GEV * P27_EOTWASH_M / P27_HBARC_GEV_M
    mea_t32 = mr_t32 * P27_MPL_RED_GEV * P27_EARTH_RADIUS_M / P27_HBARC_GEV_M
    sn_10t_j = abs(bmj - 0.5 * xi_10t_j) * P27_RHO_NUC_GEV4 / (P27_THICK_INV_H0_GEV ** 4)
    sn_10t_s = abs(bms - 0.5 * xi_10t_s) * P27_RHO_NUC_GEV4 / (P27_THICK_INV_H0_GEV ** 4)
    sn_t32 = abs(bmj - 0.5 * xij) * P27_RHO_NUC_GEV4 / (P27_MPL_RED_GEV ** 4)
    sc2 = (P27_MPL_RED_GEV / P27_THICK_INV_H0_GEV) ** 2

    def _f_s(xv: float) -> float:
        return (1.5 / (xv * xv)) * (1.0 - 1.0 / xv)

    def _aw_q(qv: float, xiv: float) -> float:
        return abs(qv / (1.0 - 0.5 * xiv * qv))

    aw_ew_10t_j = _aw_q((2.0 * bmj - xi_10t_j) * sc2 / keff_10t_j * _f_s(mew_10t_j), xi_10t_j)
    aw_ea_10t_j = _aw_q((2.0 * bmj - xi_10t_j) * sc2 / keff_10t_j * _f_s(mr_10t_j * r_ea_10t), xi_10t_j)
    aw_ew_10t_s = _aw_q((2.0 * bms - xi_10t_s) * sc2 / keff_10t_s * _f_s(mew_10t_s), xi_10t_s)
    aw_ea_10t_s = _aw_q((2.0 * bms - xi_10t_s) * sc2 / keff_10t_s * _f_s(mr_10t_s * r_ea_10t), xi_10t_s)
    aw_ew_t32 = _aw_q((2.0 * bmj - xij) / keff_t32 * _f_s(mew_t32), xij)
    aw_ea_t32 = _aw_q((2.0 * bmj - xij) / keff_t32 * _f_s(mea_t32), xij)

    if not (_in_range(ps["massless_sep_kh_over_mpl2_floor_microscope"], 1.0e16, 1.0e18)
            and abs(float(ps["massless_sep_kh_over_mpl2_floor_microscope"]) - fl_exp) / fl_exp < 1.0e-12
            and _in_range(ps["thick_10tev_joint_meff_over_mH"], 0.1, 1.0)
            and abs(float(ps["thick_10tev_joint_meff_over_mH"]) - mr_10t_j) < 1.0e-12
            and _in_range(ps["thick_10tev_joint_m_eff_times_rEW"], 1.0e14, 1.0e17)
            and abs(float(ps["thick_10tev_joint_m_eff_times_rEW"]) - mew_10t_j) / mew_10t_j < 1.0e-12
            and _in_range(ps["thick_10tev_joint_m_eff_times_1fm_gap"], 1.0e3, 1.0e6)
            and abs(float(ps["thick_10tev_joint_m_eff_times_1fm_gap"]) - mfm_10t_j) / mfm_10t_j < 1.0e-12
            and _in_range(ps["thick_10tev_joint_nuclear_sig_shift"], 1.0e-20, 1.0e-18)
            and abs(float(ps["thick_10tev_joint_nuclear_sig_shift"]) - sn_10t_j) / sn_10t_j < 1.0e-12
            and _in_range(ps["thick_10tev_joint_surf_alpha_w_rEW"], 1.0e-3, 1.0)
            and abs(float(ps["thick_10tev_joint_surf_alpha_w_rEW"]) - aw_ew_10t_j) / aw_ew_10t_j < 1.0e-12
            and _in_range(ps["thick_10tev_joint_surf_alpha_w_earth"], 1.0e-26, 1.0e-22)
            and abs(float(ps["thick_10tev_joint_surf_alpha_w_earth"]) - aw_ea_10t_j) / aw_ea_10t_j < 1.0e-12
            and _in_range(ps["thick_10tev_sep_meff_over_mH"], 0.99, 1.0)
            and abs(float(ps["thick_10tev_sep_meff_over_mH"]) - mr_10t_s) < 1.0e-12
            and _in_range(ps["thick_10tev_sep_m_eff_times_rEW"], 1.0e14, 1.0e17)
            and abs(float(ps["thick_10tev_sep_m_eff_times_rEW"]) - mew_10t_s) / mew_10t_s < 1.0e-12
            and _in_range(ps["thick_10tev_sep_m_eff_times_1fm_gap"], 1.0e3, 1.0e6)
            and abs(float(ps["thick_10tev_sep_m_eff_times_1fm_gap"]) - mfm_10t_s) / mfm_10t_s < 1.0e-12
            and _in_range(ps["thick_10tev_sep_nuclear_sig_shift"], 1.0e-20, 1.0e-17)
            and abs(float(ps["thick_10tev_sep_nuclear_sig_shift"]) - sn_10t_s) / sn_10t_s < 1.0e-12
            and _in_range(ps["thick_10tev_sep_surf_alpha_w_rEW"], 1.0e-2, 1.0)
            and abs(float(ps["thick_10tev_sep_surf_alpha_w_rEW"]) - aw_ew_10t_s) / aw_ew_10t_s < 1.0e-12
            and _in_range(ps["thick_10tev_sep_surf_alpha_w_earth"], 1.0e-26, 1.0e-22)
            and abs(float(ps["thick_10tev_sep_surf_alpha_w_earth"]) - aw_ea_10t_s) / aw_ea_10t_s < 1.0e-12
            and _in_range(ps["thin_lamH0_32_planck_joint_meff_over_mH"], 0.9, 1.0)
            and abs(float(ps["thin_lamH0_32_planck_joint_meff_over_mH"]) - mr_t32) < 1.0e-12
            and _in_range(ps["thin_lamH0_32_planck_joint_m_eff_times_rEW"], 1.0e29, 1.0e32)
            and abs(float(ps["thin_lamH0_32_planck_joint_m_eff_times_rEW"]) - mew_t32) / mew_t32 < 1.0e-12
            and _in_range(ps["thin_lamH0_32_planck_joint_nuclear_sig_shift"], 1.0e-80, 1.0e-75)
            and abs(float(ps["thin_lamH0_32_planck_joint_nuclear_sig_shift"]) - sn_t32) / sn_t32 < 1.0e-12
            and _in_range(ps["thin_lamH0_32_planck_joint_surf_alpha_w_rEW"], 1.0e-62, 1.0e-56)
            and abs(float(ps["thin_lamH0_32_planck_joint_surf_alpha_w_rEW"]) - aw_ew_t32) / aw_ew_t32 < 1.0e-12
            and _in_range(ps["thin_lamH0_32_planck_joint_surf_alpha_w_earth"], 1.0e-85, 1.0e-79)
            and abs(float(ps["thin_lamH0_32_planck_joint_surf_alpha_w_earth"]) - aw_ea_t32) / aw_ea_t32 < 1.0e-12):
        return False
    return True


def run_p27a(p27b_result: Dict[str, Any]) -> Dict[str, Any]:
    bf = p27b_result["bilayer_fermion_sensitivity"]
    ss = p27b_result["scale_separation_1c"]
    res = _compute_p27a_rigidity_and_bvp(
        float(bf["beta_m_sep"]),
        float(p27b_result["xiH_sep_ref_base"]),
        float(bf["beta_m_joint"]),
        float(p27b_result["xiH_joint_ref_base"]),
    )
    _attach_thick_scale_diagnostics(
        res,
        float(ss["xiH_1c_joint_thick_10tev"]),
        float(ss["xiH_1c_sep_thick_10tev"]),
    )
    res["passed"] = False
    res["passed"] = _check_p27a(res)
    return res


# =============================================================================
# MODULE P27C: INVISCID VS ELASTIC 4D BULK + BRANE W, dH & TEGR GW PROPAGATION
# =============================================================================

def _compute_p27c_bulk_brane_dynamics() -> Dict[str, Any]:
    # --- 1. Raw SymPy 4+1D Acoustic Bulk Parity Decoupling & Added Masses ---
    om_s, k_s, rb_s, kap_s, W_s, dH_s = sp.symbols("om k rb kap W dH", positive=True)
    A_p = sp.I * om_s * (W_s + sp.Rational(1, 2) * dH_s) / kap_s
    A_m = -sp.I * om_s * (W_s - sp.Rational(1, 2) * dH_s) / kap_s
    p_p = sp.simplify(sp.I * om_s * rb_s * A_p)
    p_m = sp.simplify(sp.I * om_s * rb_s * A_m)
    F_W = sp.expand(p_m - p_p)
    F_H = sp.expand(-sp.Rational(1, 2) * (p_p + p_m))
    parity_decoupled_exact = bool(sp.diff(F_W, dH_s) == 0 and sp.diff(F_H, W_s) == 0)
    added_mass_W_exact = bool(sp.simplify(F_W / (om_s ** 2 * W_s) - 2 * rb_s / kap_s) == 0)
    added_mass_H_exact = bool(sp.simplify(F_H / (om_s ** 2 * dH_s) - rb_s / (2 * kap_s)) == 0)

    # --- 2. Live 1D-w Discrete FD Bulk Solver vs Continuum Transcendental Roots ---
    def _solve_flexural_fd(k_v: float, l_w: float, n_w: int) -> float:
        h_w = l_w / float(n_w)

        def _res(om2: float) -> float:
            a_coef = k_v * k_v - om2 / (P27C_CB_STIFF ** 2)
            d_v = np.full(n_w, 2.0 / (h_w * h_w) + a_coef, dtype=np.float64)
            d_v[0] = 1.0 / (h_w * h_w) + 0.5 * a_coef
            o_v = np.full(n_w - 1, -1.0 / (h_w * h_w), dtype=np.float64)
            rhs = np.zeros(n_w, dtype=np.float64)
            rhs[0] = 1.0 / h_w
            ab = np.zeros((3, n_w), dtype=np.float64)
            ab[0, 1:] = o_v
            ab[1, :] = d_v
            ab[2, :-1] = o_v
            xi_0 = float(sla.solve_banded((1, 1), ab, rhs)[0])
            return P27C_SIG_B * k_v * k_v - om2 * (P27C_RHO_S + 2.0 * P27C_RHO_B * xi_0)

        om2_root = float(spo.brentq(_res, 1.0e-10, (P27C_CB_STIFF * k_v) ** 2 * 0.99, xtol=1.0e-14, rtol=1.0e-14))
        return math.sqrt(om2_root)

    def _solve_flexural_continuum(k_v: float, l_w: float) -> float:
        def _res(om2: float) -> float:
            kap = math.sqrt(k_v * k_v - om2 / (P27C_CB_STIFF ** 2))
            return P27C_SIG_B * k_v * k_v - om2 * (P27C_RHO_S + 2.0 * P27C_RHO_B * math.tanh(kap * l_w) / kap)

        om2_root = float(spo.brentq(_res, 1.0e-10, (P27C_CB_STIFF * k_v) ** 2 * 0.99, xtol=1.0e-14, rtol=1.0e-14))
        return math.sqrt(om2_root)

    flex_scan: Dict[str, Dict[str, float]] = {}
    max_fd_vs_cont_err = 0.0
    for k_v in P27C_K_LIST:
        om_fd_b = _solve_flexural_fd(k_v, P27C_LW_BASE, P27C_NW_BASE)
        om_fd_f = _solve_flexural_fd(k_v, P27C_LW_BASE, P27C_NW_FINE)
        om_cont = _solve_flexural_continuum(k_v, P27C_LW_BASE)
        om_inf = _solve_flexural_continuum(k_v, 100.0)
        om_k32 = math.sqrt(P27C_SIG_B / (2.0 * P27C_RHO_B)) * (k_v ** 1.5)
        rel_fd_cont = abs(om_fd_f - om_cont) / om_cont
        max_fd_vs_cont_err = max(max_fd_vs_cont_err, rel_fd_cont)
        # Added mass ratio evaluated on BOTH matched exteriors (finite-box L_w=12 AND half-space, closes R2 L1!)
        kap_box = math.sqrt(k_v * k_v - (om_cont / P27C_CB_STIFF) ** 2)
        m_add_box = (2.0 * P27C_RHO_B * math.tanh(kap_box * P27C_LW_BASE) / kap_box) / P27C_RHO_S
        kap_inf = math.sqrt(k_v * k_v - (om_inf / P27C_CB_STIFF) ** 2)
        m_add_inf = (2.0 * P27C_RHO_B / kap_inf) / P27C_RHO_S
        flex_scan[f"k_{k_v:.1f}"] = {
            "k": float(k_v),
            "om_fd_base": om_fd_b,
            "om_fd_fine": om_fd_f,
            "om_continuum": om_cont,
            "om_inf_bulk": om_inf,
            "om_k32_asymp": om_k32,
            "fd_fine_vs_cont_rel_err": float(rel_fd_cont),
            "c_phase_over_c_bulk": float((om_fd_f / k_v) / P27C_CB_STIFF),
            "added_mass_finite_box_ratio": float(m_add_box),
            "added_mass_halfspace_ratio": float(m_add_inf),
        }

    om_k05_wide = _solve_flexural_fd(0.5, P27C_LW_WIDE, int(round(P27C_NW_BASE * (P27C_LW_WIDE / P27C_LW_BASE))))
    flex_k05_box_conv = abs(flex_scan["k_0.5"]["om_fd_base"] - om_k05_wide) / flex_scan["k_0.5"]["om_fd_base"]

    # Homogeneous (k = 0) gapped breathing mode radiative self-damping
    rho_h_test, mh_test, rb_h_test = 1.0, 10.0, 0.5
    gamma_breath = (rb_h_test * P27C_CB_STIFF) / (2.0 * rho_h_test)
    om_breath_re = math.sqrt(mh_test ** 2 - 0.25 * (gamma_breath ** 2))
    om_breath_im = -0.5 * gamma_breath
    om_b_c = complex(om_breath_re, om_breath_im)
    breath_rad_resid = abs(-rho_h_test * (om_b_c ** 2) - 1j * (0.5 * rb_h_test * P27C_CB_STIFF) * om_b_c + rho_h_test * (mh_test ** 2))

    # Soft-bulk (c_b = 0.5 < c_brane = 1.0, k = 1.0): report BOTH the slowed real trapped branch AND the leaky Cherenkov resonance!
    om2_soft_trapped = float(
        spo.brentq(
            lambda o2: P27C_SIG_B - o2 * (P27C_RHO_S + 2.0 * P27C_RHO_B_SOFT / math.sqrt(1.0 - o2 / (P27C_CB_SOFT ** 2))),
            1.0e-10, (P27C_CB_SOFT ** 2) * 0.999999, xtol=1.0e-14, rtol=1.0e-14,
        )
    )
    om_soft_trapped = math.sqrt(om2_soft_trapped)
    soft_trapped_resid = abs(P27C_SIG_B - om2_soft_trapped * (P27C_RHO_S + 2.0 * P27C_RHO_B_SOFT / math.sqrt(1.0 - om2_soft_trapped / (P27C_CB_SOFT ** 2))))

    def _cherenkov_f(z_v: np.ndarray) -> List[float]:
        om_c = complex(float(z_v[0]), float(z_v[1]))
        kw = np.sqrt((om_c / P27C_CB_SOFT) ** 2 - 1.0)
        if kw.real < 0.0:
            kw = -kw
        val = P27C_SIG_B - (om_c ** 2) * (P27C_RHO_S + 2.0j * P27C_RHO_B_SOFT / kw)
        return [float(val.real), float(val.imag)]

    sol_ch = spo.root(_cherenkov_f, np.array([0.95, -0.10], dtype=np.float64), tol=1.0e-14)
    cher_re, cher_im = float(sol_ch.x[0]), float(sol_ch.x[1])
    cher_res = float(np.linalg.norm(_cherenkov_f(sol_ch.x)))

    # --- 3. Raw SymPy Static (omega = 0) 2D Navier-Lame Bulk Stiffness & Fluid Limit ---
    w_l = sp.Symbol("w_l", positive=True)
    mu_b, lam_b = sp.symbols("mu_b lam_b", positive=True)
    A_l, B_l, C_l, D_l = sp.symbols("A_l B_l C_l D_l")
    U_l = (A_l + B_l * k_s * w_l) * sp.exp(-k_s * w_l)
    V_l = (C_l + D_l * k_s * w_l) * sp.exp(-k_s * w_l)
    div_u = sp.simplify((k_s * U_l + sp.diff(V_l, w_l)) * sp.exp(k_s * w_l))
    eq_xl = sp.expand((mu_b * (sp.diff(U_l, w_l, 2) - k_s ** 2 * U_l) * sp.exp(k_s * w_l)) - (lam_b + mu_b) * k_s * div_u)
    eq_wl = sp.expand((mu_b * (sp.diff(V_l, w_l, 2) - k_s ** 2 * V_l) * sp.exp(k_s * w_l)) + (lam_b + mu_b) * sp.diff(div_u * sp.exp(-k_s * w_l), w_l) * sp.exp(k_s * w_l))
    sol_lame = sp.solve([eq_xl.coeff(w_l, 0), eq_xl.coeff(w_l, 1), eq_wl.coeff(w_l, 0), eq_wl.coeff(w_l, 1)], [B_l, D_l])
    U_1 = U_l.subs(sol_lame)
    V_1 = V_l.subs(sol_lame)

    sol_fs = sp.solve([V_1.subs(w_l, 0) - W_s, sp.diff(U_1, w_l).subs(w_l, 0) - k_s * V_1.subs(w_l, 0)], [A_l, C_l])
    sol_ns = sp.solve([V_1.subs(w_l, 0) - W_s, U_1.subs(w_l, 0)], [A_l, C_l])
    sig_ww_fs = sp.simplify(((lam_b + 2 * mu_b) * sp.diff(V_1, w_l) + lam_b * k_s * U_1).subs(sol_fs).subs(w_l, 0))
    sig_ww_ns = sp.simplify(((lam_b + 2 * mu_b) * sp.diff(V_1, w_l) + lam_b * k_s * U_1).subs(sol_ns).subs(w_l, 0))
    k_el_fs_incomp = sp.simplify(-2 * sp.limit(sig_ww_fs, lam_b, sp.oo) / W_s)
    k_el_ns_incomp = sp.simplify(-2 * sp.limit(sig_ww_ns, lam_b, sp.oo) / W_s)
    static_elastic_4muk_exact = bool(
        sp.simplify(k_el_fs_incomp - 4 * mu_b * k_s) == 0
        and sp.simplify(k_el_ns_incomp - 4 * mu_b * k_s) == 0
    )
    inviscid_static_zero_exact = bool(
        sp.limit(sig_ww_fs, mu_b, 0) == 0 and sp.limit(sig_ww_ns, mu_b, 0) == 0
    )
    # Relative suppression factor of elastic shear vs bare tension alone at k = 0.1, sig = 1, mu_b = 1:
    #   W_el / W_tension = (sig k^2) / (4 mu_b k + sig k^2)
    rel_supp_k01 = float((1.0 * (0.1 ** 2)) / (4.0 * 1.0 * 0.1 + 1.0 * (0.1 ** 2)))

    # --- 4. Action-Derived 5D Coupled Bulk + Brane TEGR GW Propagation! ---
    # (a) Raw 3-metric determinant for TT GW vs traceful scalar mode:
    ep_g, hp_s, hx_s, psi_g = sp.symbols("ep_g hp hx psi_g", real=True)
    g3_gw = sp.Matrix([
        [1 + ep_g * hp_s, ep_g * hx_s, 0],
        [ep_g * hx_s, 1 - ep_g * hp_s, 0],
        [0, 0, 1],
    ])
    d_vol3_gw = sp.simplify(sp.series(sp.sqrt(g3_gw.det()) - 1, ep_g, 0, 2).removeO().coeff(ep_g, 1))
    tr_h_gw = sp.simplify((g3_gw - sp.eye(3)).trace())

    g3_tr = (1 - 2 * ep_g * psi_g) * sp.eye(3)
    d_vol3_tr = sp.simplify(sp.series(sp.sqrt(g3_tr.det()) - 1, ep_g, 0, 2).removeO().coeff(ep_g, 1))
    traceful_mustfail_vol_coeff = float(d_vol3_tr / psi_g)

    # (b) Explicit 5D quadratic action variation & w = 0 Israel junction condition in raw SymPy!
    #   S_GW = int d^4x (M_Pl^2/8)[(d_t h)^2 - (d_z h)^2]|_{w=0}
    #        + int d^4x dw [(rho_5/2)(d_t h)^2 - (mu_5/2)((d_z h)^2 + (d_w h)^2)]
    #   - Metric-coupled (continuous-h_ij) shear-elastic bulk (mu_5 > 0, c_T^2 = mu_5 / rho_5):
    #     bulk EOM gives h(w) = h0 exp(-kap_T |w|) with kap_T = sqrt(k^2 - om^2 / c_T^2),
    #     and w = 0 Israel jump mu_5 [d_w h]_{0-}^{0+} = +(M_Pl^2/4)(-om^2 + k^2) h0 (where
    #     [d_w h] = d_w h(0+) - d_w h(0-) = -2 kap_T h0) yields
    #     D(om, k) = -om^2 + k^2 + alpha_s * kap_T = 0 with alpha_s = 8 mu_5 / M_Pl^2.
    #   - Inviscid ideal-fluid limit (no dynamical bulk TT shear field, or vanishing-traction
    #     limit mu_5 -> 0+ with rho_5 = mu_5/c_T^2 -> 0+ at fixed c_T; note that setting mu_5=0
    #     at fixed rho_5 > 0 is singular because rho_5 d_t^2 h = 0): zero TT volume strain
    #     (d_vol3_gw == 0) and zero shear traction leave (-om^2 + k^2) h = 0 -> exact c_GW^2 = 1.
    #   Scope note: this tests a 5D metric-coupled shear-elastic bulk (continuous h_ij); a purely
    #   kinematic flat-space no-slip displacement BC u_i(z,0) does not source h_xy without metric coupling.
    om_gw, kz_gw, mp2_gw, mu5_gw, rho5_gw, als_gw, cT_gw, w_gw = sp.symbols(
        "om_gw kz_gw mp2_gw mu5_gw rho5_gw als_gw cT_gw w_gw", positive=True
    )
    kapT_sym = sp.sqrt(kz_gw ** 2 - (om_gw ** 2) * rho5_gw / mu5_gw)
    h_bulk = sp.exp(-kapT_sym * w_gw)
    bulk_eom_res = sp.simplify((-rho5_gw * (om_gw ** 2) + mu5_gw * (kz_gw ** 2)) * h_bulk - mu5_gw * sp.diff(h_bulk, w_gw, 2))
    # Integrate EOM across w = 0: (M_Pl^2/4)(-om^2 + k^2) h(0) - mu_5 [d_w h(0+) - d_w h(0-)] = 0
    # Using Z_2-even h(w) = exp(-kapT |w|): d_w h(0+) = -kapT, d_w h(0-) = +kapT -> jump = -2 kapT!
    junc_eq = sp.simplify((mp2_gw / 4) * (-(om_gw ** 2) + kz_gw ** 2) - mu5_gw * (2 * sp.diff(h_bulk, w_gw).subs(w_gw, 0)))
    D_action = sp.simplify((4 / mp2_gw) * junc_eq).subs({mu5_gw: als_gw * mp2_gw / 8, rho5_gw: als_gw * mp2_gw / (8 * cT_gw ** 2)})
    D_target = -(om_gw ** 2) + kz_gw ** 2 + als_gw * sp.sqrt(kz_gw ** 2 - (om_gw ** 2) / (cT_gw ** 2))
    action_junc_exact = bool(bulk_eom_res == 0 and sp.simplify(D_action - D_target) == 0)
    # Vanishing-traction / ideal-fluid limit (alpha_s -> 0 at fixed c_T, i.e., mu_5 -> 0 and rho_5 -> 0 together!)
    D_inviscid = sp.simplify(sp.limit(D_action, als_gw, 0))
    c2_gw_inviscid = float(sp.solve(D_inviscid.subs(kz_gw, 1), om_gw ** 2)[0])
    tegr_gw_inviscid_exact = bool(d_vol3_gw == 0 and tr_h_gw == 0 and action_junc_exact and abs(c2_gw_inviscid - 1.0) < 1.0e-14)
    vg_sym = sp.simplify(-sp.diff(D_target, kz_gw) / sp.diff(D_target, om_gw))

    # Conditional benchmark (k = 1, alpha_s = 0.2):
    #   - Super-stiff metric-coupled shear (c_T = 5 > c): dispersive superluminal v_ph > 1 AND v_g > 1!
    om2_el_stiff = float(
        spo.brentq(
            lambda o2: (-o2 + 1.0) + P27C_EL_ALPHA_S * math.sqrt(1.0 - o2 / (P27C_EL_CT_STIFF ** 2)),
            1.0, (P27C_EL_CT_STIFF ** 2) * 0.99, xtol=1.0e-14, rtol=1.0e-14,
        )
    )
    el_stiff_vph = math.sqrt(om2_el_stiff)
    el_stiff_vg = float(vg_sym.subs({kz_gw: 1.0, als_gw: P27C_EL_ALPHA_S, cT_gw: P27C_EL_CT_STIFF, om_gw: el_stiff_vph}))
    el_stiff_resid = abs((-om2_el_stiff + 1.0) + P27C_EL_ALPHA_S * math.sqrt(1.0 - om2_el_stiff / (P27C_EL_CT_STIFF ** 2)))

    #   - Soft metric-coupled shear (c_T = 0.5 < c): outgoing Cherenkov shear radiation Im(om) < 0!
    def _el_soft_f(z_v: np.ndarray) -> List[float]:
        om_c = complex(float(z_v[0]), float(z_v[1]))
        kw = np.sqrt((om_c / P27C_EL_CT_SOFT) ** 2 - 1.0)
        if kw.real < 0.0:
            kw = -kw
        val = -(om_c ** 2) + 1.0 - 1.0j * P27C_EL_ALPHA_S * kw
        return [float(val.real), float(val.imag)]

    sol_el_soft = spo.root(_el_soft_f, np.array([1.0, -0.10], dtype=np.float64), tol=1.0e-14)
    el_soft_re, el_soft_im = float(sol_el_soft.x[0]), float(sol_el_soft.x[1])
    el_soft_resid = float(np.linalg.norm(_el_soft_f(sol_el_soft.x)))

    return {
        "sympy_bulk_acoustic": {
            "parity_decoupled_W_dH_exact": parity_decoupled_exact,
            "added_mass_W_2rhob_over_kap_exact": added_mass_W_exact,
            "added_mass_H_rhob_over_2kap_exact": added_mass_H_exact,
        },
        "stiff_bulk_flexural_scan": flex_scan,
        "stiff_bulk_max_fd_vs_cont_rel_err": float(max_fd_vs_cont_err),
        "stiff_bulk_k05_wide_om": float(om_k05_wide),
        "stiff_bulk_k05_box_conv_rel": float(flex_k05_box_conv),
        "homogeneous_breathing_damping": {
            "om_re": float(om_breath_re),
            "om_im_radiative_damping": float(om_breath_im),
            "root_resid": float(breath_rad_resid),
        },
        "soft_bulk_branches": {
            "c_bulk": float(P27C_CB_SOFT),
            "trapped_branch_om": float(om_soft_trapped),
            "trapped_branch_resid": float(soft_trapped_resid),
            "leaky_cherenkov_om_re": cher_re,
            "leaky_cherenkov_om_im": cher_im,
            "leaky_cherenkov_resid": cher_res,
            "leaky_converged": bool(sol_ch.success),
        },
        "static_dimple_dichotomy": {
            "elastic_incomp_4muk_both_bcs_exact": static_elastic_4muk_exact,
            "inviscid_fluid_static_zero_exact": inviscid_static_zero_exact,
            "elastic_vs_tension_ratio_k01": rel_supp_k01,
        },
        "tegr_gw_bulk_coupling": {
            "action_5d_junction_derived_exact": action_junc_exact,
            "inviscid_bulk_zero_vol_and_c2_eq_1": tegr_gw_inviscid_exact,
            "inviscid_c2_gw": c2_gw_inviscid,
            "traceful_mustfail_vol_strain_coeff": traceful_mustfail_vol_coeff,
            "metric_coupled_shear_stiff_cT5_vph2": float(om2_el_stiff),
            "metric_coupled_shear_stiff_cT5_vph": float(el_stiff_vph),
            "metric_coupled_shear_stiff_cT5_vg": float(el_stiff_vg),
            "metric_coupled_shear_stiff_resid": float(el_stiff_resid),
            "metric_coupled_shear_soft_cT05_om_re": el_soft_re,
            "metric_coupled_shear_soft_cT05_om_im": el_soft_im,
            "metric_coupled_shear_soft_resid": el_soft_resid,
            "metric_coupled_shear_soft_converged": bool(sol_el_soft.success),
        },
    }


def _check_p27c(c: Dict[str, Any]) -> bool:
    exp_top = {
        "sympy_bulk_acoustic", "stiff_bulk_flexural_scan",
        "stiff_bulk_max_fd_vs_cont_rel_err", "stiff_bulk_k05_wide_om", "stiff_bulk_k05_box_conv_rel",
        "homogeneous_breathing_damping", "soft_bulk_branches",
        "static_dimple_dichotomy", "tegr_gw_bulk_coupling", "passed",
    }
    if not isinstance(c, dict) or set(c.keys()) != exp_top:
        return False
    sa = c["sympy_bulk_acoustic"]
    fs = c["stiff_bulk_flexural_scan"]
    hb = c["homogeneous_breathing_damping"]
    sb = c["soft_bulk_branches"]
    sd = c["static_dimple_dichotomy"]
    gw = c["tegr_gw_bulk_coupling"]
    if not all(isinstance(x, dict) for x in (sa, fs, hb, sb, sd, gw)):
        return False

    exp_sa = {"parity_decoupled_W_dH_exact", "added_mass_W_2rhob_over_kap_exact", "added_mass_H_rhob_over_2kap_exact"}
    if set(sa.keys()) != exp_sa or not all(_is_bool(sa[k], True) for k in exp_sa):
        return False

    exp_ks = {f"k_{k_v:.1f}" for k_v in P27C_K_LIST}
    exp_f_row = {
        "k", "om_fd_base", "om_fd_fine", "om_continuum", "om_inf_bulk",
        "om_k32_asymp", "fd_fine_vs_cont_rel_err", "c_phase_over_c_bulk",
        "added_mass_finite_box_ratio", "added_mass_halfspace_ratio",
    }
    if set(fs.keys()) != exp_ks:
        return False
    max_err_rec = 0.0
    prev_om: float | None = None
    prev_madd: float | None = None
    # Direct discrete FD dispersion residual helper (closes R4 H1 FD reflection & wide-box copy!)
    def _fd_disp_resid(k_val: float, om_val: float, l_w: float, n_w: int) -> float:
        h_w = l_w / float(n_w)
        om2_v = om_val * om_val
        a_c = k_val * k_val - om2_v / (P27C_CB_STIFF ** 2)
        dv = np.full(n_w, 2.0 / (h_w * h_w) + a_c, dtype=np.float64)
        dv[0] = 1.0 / (h_w * h_w) + 0.5 * a_c
        ov = np.full(n_w - 1, -1.0 / (h_w * h_w), dtype=np.float64)
        rhs_v = np.zeros(n_w, dtype=np.float64)
        rhs_v[0] = 1.0 / h_w
        ab_m = np.zeros((3, n_w), dtype=np.float64)
        ab_m[0, 1:] = ov
        ab_m[1, :] = dv
        ab_m[2, :-1] = ov
        xi0 = float(sla.solve_banded((1, 1), ab_m, rhs_v)[0])
        return abs(P27C_SIG_B * k_val * k_val - om2_v * (P27C_RHO_S + 2.0 * P27C_RHO_B * xi0))

    for k_v in P27C_K_LIST:
        row = fs[f"k_{k_v:.1f}"]
        if not isinstance(row, dict) or set(row.keys()) != exp_f_row:
            return False
        if not all(_is_finite_real(row[fld]) for fld in exp_f_row):
            return False
        if abs(float(row["k"]) - k_v) > 1.0e-12:
            return False
        # Domain checks BEFORE squaring or dividing (closes R1 M6 OverflowError/ZeroDivisionError!)
        om_b = float(row["om_fd_base"])
        om_f = float(row["om_fd_fine"])
        om_c = float(row["om_continuum"])
        om_inf_v = float(row["om_inf_bulk"])
        om_lim = 0.99 * P27C_CB_STIFF * k_v
        if not (0.0 < om_b < om_lim and 0.0 < om_f < om_lim and 0.0 < om_c < om_lim and 0.0 < om_inf_v < om_lim):
            return False
        # Verify BOTH discrete FD roots directly against the banded FD dispersion equation + 4x O(h^2) ordering!
        rel_base = abs(om_b - om_c) / om_c
        rel_exp = abs(om_f - om_c) / om_c
        if (rel_base > 5.0e-3 or rel_exp <= 0.0 or not (3.5 <= (rel_base / rel_exp) <= 4.5)
                or _fd_disp_resid(k_v, om_b, P27C_LW_BASE, P27C_NW_BASE) > 1.0e-11
                or _fd_disp_resid(k_v, om_f, P27C_LW_BASE, P27C_NW_FINE) > 1.0e-11):
            return False
        kap = math.sqrt(k_v * k_v - (om_c / P27C_CB_STIFF) ** 2)
        cont_res = abs(P27C_SIG_B * k_v * k_v - (om_c ** 2) * (P27C_RHO_S + 2.0 * P27C_RHO_B * math.tanh(kap * P27C_LW_BASE) / kap))
        kap_inf = math.sqrt(k_v * k_v - (om_inf_v / P27C_CB_STIFF) ** 2)
        inf_res = abs(P27C_SIG_B * k_v * k_v - (om_inf_v ** 2) * (P27C_RHO_S + 2.0 * P27C_RHO_B * math.tanh(kap_inf * 100.0) / kap_inf))
        om_k32_exp = math.sqrt(P27C_SIG_B / (2.0 * P27C_RHO_B)) * (k_v ** 1.5)
        cph_exp = (om_f / k_v) / P27C_CB_STIFF
        madd_box_exp = (2.0 * P27C_RHO_B * math.tanh(kap * P27C_LW_BASE) / kap) / P27C_RHO_S
        madd_inf_exp = (2.0 * P27C_RHO_B / kap_inf) / P27C_RHO_S
        if (cont_res > 1.0e-11 or inf_res > 1.0e-11
                or abs(float(row["om_k32_asymp"]) - om_k32_exp) > 1.0e-12
                or float(row["fd_fine_vs_cont_rel_err"]) < 0.0
                or abs(float(row["fd_fine_vs_cont_rel_err"]) - rel_exp) > 1.0e-12
                or rel_exp > 1.0e-3
                or abs(float(row["c_phase_over_c_bulk"]) - cph_exp) > 1.0e-12
                or cph_exp >= 0.1
                or abs(float(row["added_mass_finite_box_ratio"]) - madd_box_exp) / madd_box_exp > 1.0e-12
                or abs(float(row["added_mass_halfspace_ratio"]) - madd_inf_exp) / madd_inf_exp > 1.0e-12):
            return False
        max_err_rec = max(max_err_rec, rel_exp)
        if prev_om is not None and not (om_f > prev_om):
            return False
        if prev_madd is not None and not (float(row["added_mass_halfspace_ratio"]) < prev_madd):
            return False
        prev_om = om_f
        prev_madd = float(row["added_mass_halfspace_ratio"])

    if abs(float(fs["k_0.2"]["om_inf_bulk"]) - float(fs["k_0.2"]["om_k32_asymp"])) / float(fs["k_0.2"]["om_k32_asymp"]) > 0.02:
        return False

    om05_b = float(fs["k_0.5"]["om_fd_base"])
    nw_wide = int(round(P27C_NW_BASE * (P27C_LW_WIDE / P27C_LW_BASE)))
    if not (_in_range(c["stiff_bulk_max_fd_vs_cont_rel_err"], 0.0, 1.0e-3)
            and abs(float(c["stiff_bulk_max_fd_vs_cont_rel_err"]) - max_err_rec) < 1.0e-12
            and _in_range(c["stiff_bulk_k05_wide_om"], 0.05, 0.20)
            and _fd_disp_resid(0.5, float(c["stiff_bulk_k05_wide_om"]), P27C_LW_WIDE, nw_wide) < 1.0e-11
            and _in_range(c["stiff_bulk_k05_box_conv_rel"], 1.0e-9, 1.0e-3)
            and abs(float(c["stiff_bulk_k05_box_conv_rel"]) - abs(om05_b - float(c["stiff_bulk_k05_wide_om"])) / om05_b) < 1.0e-12):
        return False

    # Homogeneous breathing damping (exact key set)
    if set(hb.keys()) != {"om_re", "om_im_radiative_damping", "root_resid"}:
        return False
    if not (_in_range(hb["om_re"], 9.0, 10.0)
            and _in_range(hb["om_im_radiative_damping"], -2.0, -0.5)
            and _in_range(hb["root_resid"], 0.0, 1.0e-12)):
        return False
    om_b_chk = complex(float(hb["om_re"]), float(hb["om_im_radiative_damping"]))
    rb_res_exp = abs(-(om_b_chk ** 2) - 1j * (0.5 * 0.5 * P27C_CB_STIFF) * om_b_chk + 100.0)
    if rb_res_exp > 1.0e-12 or abs(float(hb["root_resid"]) - rb_res_exp) > 1.0e-12:
        return False

    # Soft-bulk branches: BOTH trapped real branch AND leaky Cherenkov pole verified!
    exp_sb = {
        "c_bulk", "trapped_branch_om", "trapped_branch_resid",
        "leaky_cherenkov_om_re", "leaky_cherenkov_om_im", "leaky_cherenkov_resid", "leaky_converged",
    }
    if set(sb.keys()) != exp_sb:
        return False
    if not (_in_range(sb["c_bulk"], P27C_CB_SOFT - 1.0e-12, P27C_CB_SOFT + 1.0e-12)
            and _in_range(sb["trapped_branch_om"], 0.30, P27C_CB_SOFT - 1.0e-4)
            and _in_range(sb["trapped_branch_resid"], 0.0, 1.0e-12)
            and _in_range(sb["leaky_cherenkov_om_re"], 0.8, 1.2)
            and _in_range(sb["leaky_cherenkov_om_im"], -0.3, -0.05)
            and _in_range(sb["leaky_cherenkov_resid"], 0.0, 1.0e-12)
            and _is_bool(sb["leaky_converged"], True)):
        return False
    om_tr = float(sb["trapped_branch_om"])
    tr_res_exp = abs(P27C_SIG_B - (om_tr ** 2) * (P27C_RHO_S + 2.0 * P27C_RHO_B_SOFT / math.sqrt(1.0 - (om_tr / P27C_CB_SOFT) ** 2)))
    om_ch = complex(float(sb["leaky_cherenkov_om_re"]), float(sb["leaky_cherenkov_om_im"]))
    kw_ch = np.sqrt((om_ch / P27C_CB_SOFT) ** 2 - 1.0)
    if kw_ch.real < 0.0:
        kw_ch = -kw_ch
    ch_res_exp = abs(P27C_SIG_B - (om_ch ** 2) * (P27C_RHO_S + 2.0j * P27C_RHO_B_SOFT / kw_ch))
    if (tr_res_exp > 1.0e-12 or abs(float(sb["trapped_branch_resid"]) - tr_res_exp) > 1.0e-12
            or ch_res_exp > 1.0e-12 or abs(float(sb["leaky_cherenkov_resid"]) - ch_res_exp) > 1.0e-12):
        return False

    # Static dimple dichotomy (exact key set)
    if set(sd.keys()) != {"elastic_incomp_4muk_both_bcs_exact", "inviscid_fluid_static_zero_exact", "elastic_vs_tension_ratio_k01"}:
        return False
    supp_exp = (0.1 ** 2) / (4.0 * 0.1 + 0.1 ** 2)
    if not (_is_bool(sd["elastic_incomp_4muk_both_bcs_exact"], True)
            and _is_bool(sd["inviscid_fluid_static_zero_exact"], True)
            and _in_range(sd["elastic_vs_tension_ratio_k01"], supp_exp - 1.0e-12, supp_exp + 1.0e-12)):
        return False

    # Coupled 5D TEGR GW vs action-derived metric-coupled shear-elastic bulk MUST-FAIL
    exp_gw = {
        "action_5d_junction_derived_exact",
        "inviscid_bulk_zero_vol_and_c2_eq_1", "inviscid_c2_gw", "traceful_mustfail_vol_strain_coeff",
        "metric_coupled_shear_stiff_cT5_vph2", "metric_coupled_shear_stiff_cT5_vph",
        "metric_coupled_shear_stiff_cT5_vg", "metric_coupled_shear_stiff_resid",
        "metric_coupled_shear_soft_cT05_om_re", "metric_coupled_shear_soft_cT05_om_im",
        "metric_coupled_shear_soft_resid", "metric_coupled_shear_soft_converged",
    }
    if set(gw.keys()) != exp_gw:
        return False
    if not (_is_bool(gw["action_5d_junction_derived_exact"], True)
            and _is_bool(gw["inviscid_bulk_zero_vol_and_c2_eq_1"], True)
            and _in_range(gw["inviscid_c2_gw"], 1.0 - 1.0e-12, 1.0 + 1.0e-12)
            and _in_range(gw["traceful_mustfail_vol_strain_coeff"], -3.0 - 1.0e-12, -3.0 + 1.0e-12)
            and _in_range(gw["metric_coupled_shear_stiff_cT5_vph2"], 1.05, 2.0)
            and _in_range(gw["metric_coupled_shear_stiff_cT5_vph"], 1.02, 1.5)
            and _in_range(gw["metric_coupled_shear_stiff_cT5_vg"], 1.001, 1.5)
            and _in_range(gw["metric_coupled_shear_stiff_resid"], 0.0, 1.0e-12)
            and _in_range(gw["metric_coupled_shear_soft_cT05_om_re"], 0.8, 1.2)
            and _in_range(gw["metric_coupled_shear_soft_cT05_om_im"], -0.4, -0.05)
            and _in_range(gw["metric_coupled_shear_soft_resid"], 0.0, 1.0e-12)
            and _is_bool(gw["metric_coupled_shear_soft_converged"], True)):
        return False
    o2_es = float(gw["metric_coupled_shear_stiff_cT5_vph2"])
    vph_es = math.sqrt(o2_es)
    kap_es = math.sqrt(1.0 - o2_es / (P27C_EL_CT_STIFF ** 2))
    vg_es_exp = (1.0 / vph_es) * (2.0 * kap_es + P27C_EL_ALPHA_S) / (2.0 * kap_es + P27C_EL_ALPHA_S / (P27C_EL_CT_STIFF ** 2))
    es_res_exp = abs((-o2_es + 1.0) + P27C_EL_ALPHA_S * kap_es)
    om_esf = complex(float(gw["metric_coupled_shear_soft_cT05_om_re"]), float(gw["metric_coupled_shear_soft_cT05_om_im"]))
    kw_esf = np.sqrt((om_esf / P27C_EL_CT_SOFT) ** 2 - 1.0)
    if kw_esf.real < 0.0:
        kw_esf = -kw_esf
    esf_res_exp = abs(-(om_esf ** 2) + 1.0 - 1.0j * P27C_EL_ALPHA_S * kw_esf)
    if (es_res_exp > 1.0e-12
            or abs(float(gw["metric_coupled_shear_stiff_cT5_vph"]) - vph_es) > 1.0e-12
            or abs(float(gw["metric_coupled_shear_stiff_cT5_vg"]) - vg_es_exp) > 1.0e-12
            or abs(float(gw["metric_coupled_shear_stiff_resid"]) - es_res_exp) > 1.0e-12
            or esf_res_exp > 1.0e-12
            or abs(float(gw["metric_coupled_shear_soft_resid"]) - esf_res_exp) > 1.0e-12):
        return False
    return True


def run_p27c() -> Dict[str, Any]:
    res = _compute_p27c_bulk_brane_dynamics()
    res["passed"] = False
    res["passed"] = _check_p27c(res)
    return res


# =============================================================================
# SHARED OFFLINE VALIDATOR & RECORD EVALUATION
# =============================================================================

def validate_results(p27a: Dict[str, Any], p27b: Dict[str, Any], p27c: Dict[str, Any]) -> bool:
    if not (_check_p27a(p27a) and _check_p27b(p27b) and _check_p27c(p27c)):
        return False
    if not (_is_bool(p27a.get("passed"), True) and _is_bool(p27b.get("passed"), True) and _is_bool(p27c.get("passed"), True)):
        return False
    # Exact floating-point cross-module handoff equality (closes R2 H3 1e-11 handoff drift bypass!)
    bf = p27b["bilayer_fermion_sensitivity"]
    ss = p27b["scale_separation_1c"]
    inp = p27a["bvp_inputs_from_p27b"]
    ps = p27a["physical_scales"]
    if not (float(inp["beta_m_sep"]) == float(bf["beta_m_sep"])
            and float(inp["xiH_sep_ref"]) == float(p27b["xiH_sep_ref_base"])
            and float(inp["beta_m_joint"]) == float(bf["beta_m_joint"])
            and float(inp["xiH_joint_ref"]) == float(p27b["xiH_joint_ref_base"])
            and float(ps["thick_10tev_joint_xiH_imported"]) == float(ss["xiH_1c_joint_thick_10tev"])
            and float(ps["thick_10tev_sep_xiH_imported"]) == float(ss["xiH_1c_sep_thick_10tev"])):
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
    if not isinstance(mods, dict) or set(mods.keys()) != {"P27A", "P27B", "P27C"}:
        return False
    return validate_results(mods["P27A"], mods["P27B"], mods["P27C"])


def format_stdout_summary(record: Dict[str, Any]) -> str:
    a = record["modules"]["P27A"]
    b = record["modules"]["P27B"]
    c = record["modules"]["P27C"]

    bf = b["bilayer_fermion_sensitivity"]
    hk = b["heat_kernel_asymptotes"]
    sc = b["scan"]
    ds = b["thickness_deriv_scan"]
    ss = b["scale_separation_1c"]

    bp = a["bulk_pressure_trap"]
    dw = a["domain_wall_breathing_gap"]
    sy = a["sympy_3field_tegr_radion"]
    sm0 = a["bvp_sep_massless_mustfail_base"]
    sg = a["bvp_sep_gapped_pass_base"]
    jm0 = a["bvp_joint_massless_mustfail_base"]
    jg = a["bvp_joint_gapped_pass_base"]
    ps = a["physical_scales"]

    sa = c["sympy_bulk_acoustic"]
    fs = c["stiff_bulk_flexural_scan"]
    hb = c["homogeneous_breathing_damping"]
    sb = c["soft_bulk_branches"]
    sd = c["static_dimple_dichotomy"]
    gw = c["tegr_gw_bulk_coupling"]

    sg_f = a["bvp_sep_gapped_pass_fine"]
    jg_f = a["bvp_joint_gapped_pass_fine"]
    lines: List[str] = [
        "=== PROBE 27 (STAGE 3, MYSTERY #2, v5): SLAB BENDING (W=0) & THICKNESS RIGIDITY IN HYBRID 1C ===",
        f"version={record['probe_version']} | sha256={record['script_sha256'][:16]} | warnings={record['warnings_count']} | "
        f"passed={record['n_passed']}/{record['n_total']} | all_exec_ok={record['all_modules_executed_ok']} | run_valid={record['run_valid']}",
        "Scope: conditional EFT tests importing 1C c_grain=16.0 (Lam_grain=7.695 M_Pl) & Stage-2 Geo-3 profiles Z(w), M(w); P27A varies F(sigma) R (teleparallel requires F(sigma) B); P27C shear GW test verifies the bulk EOM & w=0 jump for a 5D metric-coupled continuous-h_ij elastic action (k=1, alpha_s=0.2; inviscid limit = vanishing traction / ideal fluid). Link origin, absolute G, asymmetric-Z(w) static W, Z(w)/alpha_EM, dynamical Volovik q, & two-mouth free fall remain open.",
        "",
        f"[P27B] PASS={b['passed']} | Geo-3 fermion: m0={bf['m0_base']:.6f} | sep beta_m={bf['beta_m_sep']:+.4f} (grid={bf['beta_m_sep_grid_conv_rel']:.2e}, box={bf['beta_m_sep_box_conv_rel']:.2e}) | "
        f"joint beta_m={bf['beta_m_joint']:+.4f} (grid={bf['beta_m_joint_grid_conv_rel']:.2e}, box={bf['beta_m_joint_box_conv_rel']:.2e})",
        f"  Unsubtracted ph MUST-FAIL (Weyl={ss['unsub_weyl_continuum_slope']:+.4f}, grid={ss['unsub_ph_slope_grid_32_64']:+.4f}): ({sc['Lam_4.0']['unsub_ph_mustfail']:+.2f} .. {sc['Lam_64.0']['unsub_ph_mustfail']:+.2f}) -> 10TeV={ss['unsub_ph_mustfail_10tev']:.2e}",
        f"  Bulk-Subtracted Krein PASS (0 mask, Lam=16 grid={b['sum_grid_conv_rel']:.2e} box={b['sum_box_conv_rel']:.2e}): "
        f"Lam=16 dc=({sc['Lam_16.0']['dc_ph_sub']:+.4f}, {sc['Lam_16.0']['dc_f1_sub']:+.4f}) | "
        f"Lam=64 xL=({sc['Lam_64.0']['lam_times_dc_ph']:+.2f}/{hk['c_hk_ph_exact']:+.2f}, {sc['Lam_64.0']['lam_times_dc_f1']:+.2f}/{hk['c_hk_f1_exact']:+.2f})",
        f"  1C Dilution (c_grain=+16, Lam_g/Mpl={ss['lam_grain_over_Mpl_red_sub']:.3f}): "
        f"xiH_joint(16)={b['xiH_joint_ref_base']:+.4f} [g={b['xiH_joint_grid_conv_rel']:.2e}, b={b['xiH_joint_box_conv_rel']:.2e}], (32,64)=({ds['Lam_32.0']['xiH_1c_joint']:+.4f}, {ds['Lam_64.0']['xiH_1c_joint']:+.4f}) | "
        f"xiH_sep(16): L32={b['xiH_sep_ref_base']:+.2e} [g={b['xiH_sep_grid_conv_rel']:.2e}], L48={b['xiH_sep_ref_wide']:+.2e} [b={b['xiH_sep_box_conv_rel']:.2e}], inf_est={b['xiH_sep_inf_line_est']:+.2e}",
        f"  10TeV HK Extrapolations: joint xiH={ss['xiH_1c_joint_thick_10tev']:.2e} (massless beta_src=0: slip_b={ss['massless_metric_slip_1e16_b_floor_10tev_joint']:.2e}, alpha_w_b={ss['massless_alpha_w_1e16_b_floor_10tev_joint']:.2f}) | sep xiH={ss['xiH_1c_sep_thick_10tev']:.2e}",
        "",
        f"[P27A] PASS={a['passed']} | Bulk-Pressure Trap: clamp MUST-FAIL alpha_w={bp['clamp_mustfail_alpha_w']:+.2f} (da/g={bp['clamp_mustfail_wep_crash_da_over_g']:+.2f}) | local-clock/self-bound alpha_w==0 exact={bp['covariant_local_clock_alpha_w_zero_exact']}",
        f"  Illustrative Single-Kink Gap (phi^4 N=800): evW={dw['fine_evW_translation']:+.2e} (conv={dw['evW_zero_conv_ratio_base_over_fine']:.2f}x) | evH={dw['fine_evH_breathing']:.6f} ({dw['evH_over_mbulk2_fine']:.4f}*m_b^2, err={dw['evH_rel_err_vs_exact_3half']:.2e}) | cont={dw['fine_evC_continuum']:.4f}",
        f"  3D BVP Matched-Sep (SymPy={all(sy.values())}, bm={a['bvp_inputs_from_p27b']['beta_m_sep']:+.2f}, xi={a['bvp_inputs_from_p27b']['xiH_sep_ref']:+.2e}; gapped gates |gam-1|<1e-7, |eta|<5e-5, |sig/Phi|<5e-7): "
        f"mH=0 MUST-FAIL gamma={sm0['gamma_ppn_ext']:.6f} eta_WEP={sm0['eta_wep_ext']:+.4f} |sig/Phi|={sm0['abs_alpha_w_ext']:.2f} (sep floor={ps['massless_sep_kh_over_mpl2_floor_microscope']:.2e}) | "
        f"mH=2.0 r=10 PASS gamma={sg['gamma_ppn_ext']:.8f} eta_WEP={sg['eta_wep_ext']:+.2e} |sig/Phi|={sg['abs_alpha_w_ext']:.2e} (eta_err={sg['eta_wep_vs_analytic_rel_err']:.2e}->{sg_f['eta_wep_vs_analytic_rel_err']:.2e})",
        f"  3D BVP Matched-Joint (bm={a['bvp_inputs_from_p27b']['beta_m_joint']:+.2f}, xi={a['bvp_inputs_from_p27b']['xiH_joint_ref']:+.4f}): "
        f"mH=0 MUST-FAIL gamma={jm0['gamma_ppn_ext']:.4f} eta_WEP={jm0['eta_wep_ext']:+.4f} |sig/Phi|={jm0['abs_alpha_w_ext']:.2f} | "
        f"mH=2.0 r=10 PASS gamma={jg['gamma_ppn_ext']:.8f} eta_WEP={jg['eta_wep_ext']:+.2e} |sig/Phi|={jg['abs_alpha_w_ext']:.2e} (eta_err={jg['eta_wep_vs_analytic_rel_err']:.2e}->{jg_f['eta_wep_vs_analytic_rel_err']:.2e})",
        f"  Matched Physical Scales & Source Geometry: "
        f"10TeV-joint (m_eff/mH={ps['thick_10tev_joint_meff_over_mH']:.3f}, m_eff*1fm={ps['thick_10tev_joint_m_eff_times_1fm_gap']:.2e}, sig_nuc={ps['thick_10tev_joint_nuclear_sig_shift']:.2e}, |sig/Phi|_surf: rEW={ps['thick_10tev_joint_surf_alpha_w_rEW']:.3f}, Earth={ps['thick_10tev_joint_surf_alpha_w_earth']:.2e}) | "
        f"10TeV-sep (m_eff*1fm={ps['thick_10tev_sep_m_eff_times_1fm_gap']:.2e}, sig_nuc={ps['thick_10tev_sep_nuclear_sig_shift']:.2e}, |sig/Phi|_surf: rEW={ps['thick_10tev_sep_surf_alpha_w_rEW']:.3f}, Earth={ps['thick_10tev_sep_surf_alpha_w_earth']:.2e}) | "
        f"Thin-LamH0=32-Mpl-joint (sig_nuc={ps['thin_lamH0_32_planck_joint_nuclear_sig_shift']:.2e}, |sig/Phi|_surf: rEW={ps['thin_lamH0_32_planck_joint_surf_alpha_w_rEW']:.2e}, Earth={ps['thin_lamH0_32_planck_joint_surf_alpha_w_earth']:.2e})",
        "",
        f"[P27C] PASS={c['passed']} | 4+1D Bulk Acoustic: parity={sa['parity_decoupled_W_dH_exact']} Madd=(W:{sa['added_mass_W_2rhob_over_kap_exact']}, H:{sa['added_mass_H_rhob_over_2kap_exact']}) | "
        f"Stiff c_b=10 PASS (FD={c['stiff_bulk_max_fd_vs_cont_rel_err']:.2e} box={c['stiff_bulk_k05_box_conv_rel']:.2e}): "
        f"k=0.2 L12(om={fs['k_0.2']['om_fd_fine']:.5f}, Madd={fs['k_0.2']['added_mass_finite_box_ratio']:.2f}x) | inf(om={fs['k_0.2']['om_inf_bulk']:.5f}, Madd={fs['k_0.2']['added_mass_halfspace_ratio']:.2f}x, k^3/2={fs['k_0.2']['om_k32_asymp']:.5f})",
        f"  Breathing k=0 Damping: om=({hb['om_re']:.4f} {hb['om_im_radiative_damping']:+.4f}i) | "
        f"Soft-Bulk c_b=0.5: trapped={sb['trapped_branch_om']:.4f} + leaky Cherenkov=({sb['leaky_cherenkov_om_re']:.4f} {sb['leaky_cherenkov_om_im']:+.4f}i, res={sb['leaky_cherenkov_resid']:.1e})",
        f"  Static Dimple & 5D Coupled TEGR GWs (junc={gw['action_5d_junction_derived_exact']}): elastic_4muk={sd['elastic_incomp_4muk_both_bcs_exact']} (W_el/W_tens@0.1={sd['elastic_vs_tension_ratio_k01']:.4f}) inviscid_static_0={sd['inviscid_fluid_static_zero_exact']} | "
        f"Inviscid GW PASS c^2={gw['inviscid_c2_gw']:.6f} (traceful dV={gw['traceful_mustfail_vol_strain_coeff']:+.1f}) | "
        f"Metric-Coupled Shear Bulk (k=1,a_s=0.2) MUST-FAIL: cT=5 v_ph^2={gw['metric_coupled_shear_stiff_cT5_vph2']:.4f} v_g={gw['metric_coupled_shear_stiff_cT5_vg']:.4f} (>1!) | cT=0.5 om=({gw['metric_coupled_shear_soft_cT05_om_re']:.4f} {gw['metric_coupled_shear_soft_cT05_om_im']:+.4f}i)",
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    t0 = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught_warnings:
        warnings.simplefilter("always")
        p27b = run_p27b()
        p27a = run_p27a(p27b)
        p27c = run_p27c()
    elapsed = time.perf_counter() - t0
    warnings_count = len(caught_warnings)

    n_passed = sum(1 for m in (p27a, p27b, p27c) if m.get("passed") is True)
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
            "P27A": p27a,
            "P27B": p27b,
            "P27C": p27c,
        },
    }
    record["run_valid"] = bool(validate_results(p27a, p27b, p27c) and warnings_count == 0)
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
