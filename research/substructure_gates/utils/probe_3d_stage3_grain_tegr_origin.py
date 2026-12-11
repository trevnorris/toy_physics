#!/usr/bin/env python3
"""
Probe 26 (Stage 3, Mystery #1, v5): Conditional EFT Tests and Structural
Kill-Walls for Candidate 4D-Grain Origins of TEGR (1/4 : 1/2 : -1),
Spin-Connection Lock (xi = 1), and Induced Newton's G — Head-to-Head Test of
Candidate 1A (Sakharov-Volovik Induced Gravity on Our 5D Geometry-3 Slab),
Candidate 1B (Generic Lorentz Torsion vs. Cartan-Palatini SO(3,1)
Link-Rotations & Bond-Shell Isotropy), and Candidate 1C (Hybrid Diakonov
Classical Coframe Saddle + Effective NJL Gap & Induced TEGR).

Scope note: These modules establish conditional EFT identities and structural
kill-walls (Cartan-Palatini assumes an SO(3,1) link connection and parametric
8 pi G; the 16-component fluctuation check takes the TEGR coefficients as
input; the radial kernel takes the analytic one-loop proper-time factor
p^2 + 4 v_*^2). The microscopic origin of the SO(3,1) link, the absolute
Newton coupling, and two-mouth free fall remain open.

Tests the three candidate mechanisms head-to-head under the standing rules
(10 Dec 2026 novel-focus rule & 11 Dec 2026 zero-hardcoding / paired-control /
blind-Codex-audit rule):

  P26A — Candidate 1A (Sakharov-Volovik Induced Gravity + Cutoff Kill Tests):
    1. Curved S^4 curvature (R = 12/a^2, R_{mu nu} = (R/4) g_{mu nu}) and four
       radial scalar Gegenbauer harmonics derived from the raw 4D S^4 metric;
       spectral heat-kernel extraction of 1-loop induced Newton weights from
       exact Camporesi-Higuchi S^4 spectra: minimal real scalar (+1), conformal
       scalar (0), 4-component Dirac fermion (+2), massive Proca spin-1 (-3),
       massless Maxwell (-4), with the minimal scalar cross-checked directly
       against the independent flat-space 4D Pauli-Villars bubble.
    2. Fixed-Rest-Frame 3D Spatial Cutoff (BOTH live periodic-wrapped 3D
       momentum box via exact symplectic eigenvalues of i*J*H AND smooth
       rotationally isotropic 3D rest-frame Gaussian cutoff weighting mean loop
       momentum p = (k_1+k_2)/2 — MUST-FAIL controls; the Gaussian ratio
       -PS/(2 SS) is reported as a projected scalar kernel ratio under the
       common spatial-scalar ansatz, not a sourced PPN slip) vs. Local-Clock /
       Coframe-Covariant Pauli-Villars Cutoff (PASS, verified analytically by
       Laurent integration AND independently by full 2D (u, T) Gauss-Legendre
       quadrature across all 5 metric channels PP, PS, SS, hx, hxy).
    3. OUR actual Probe 25 5D Geometry-3 slab (dual-Meissner photon SL tower +
       SUSY-factorized odd-grid spectral bilayer Dirac tower) weighted by the
       assumed smooth C^infinity slab envelope W_slab(w; h_slab), verifying
       convergence of BOTH the induced Einstein-coefficient sums AND the joint
       N_f=4 slab-thickness derivative d ln(M_Pl^2)/d ln(H) across grid
       refinement (N_sl=320, N_f=121 vs N_sl=480, N_f=161) and box-size
       refinement (L_dom=6.0 vs 9.0), with base, fine, and wide H_+- sums all
       serialized for offline reconstruction.

  P26B — Candidate 1B (Direct 4D-Grain Hardware & Cartan-Palatini SO(3,1)):
    1. Generic Lorentz-contracted 3-parameter torsion springs (c1=c2=c3=+1
       breaks both boost invariance and static scalar ratio; c3=+1, c2=2 c1
       breaks static scalar ratio gamma=1/3 while keeping k_BB=0 on this boost)
       vs. first-order gauge-linked Cartan-Palatini SO(3,1) action (conditional
       on an assumed SO(3,1) link connection and parametric 8 pi G): proves
       R_Cartan(omega_LC) == R_metric(g) AND full curved vector/spinor
       metric-tetrad compatibility (nabla_mu e_a^nu) gamma^a + e_a^nu
       [Omega_mu, gamma^a] == 0 with Omega_mu = -(1/2) omega_mu^{ab} S_{ab} on
       a non-diagonal curved frame; keeps all 24 metric-compatible contorsion
       components K_c^{ab} free in a local orthonormal frame, solves all 24
       algebraic EL equations directly, proving vacuum K == 0 (xi = 1 lock) and
       matter axial contact term L_EC = -(3/16)(8 pi G) J_5^a J_{5a}.
    2. Kill Wall 1B-3 (SO(3,1) Link-Curvature Inertia MUST-FAIL): builds the
       18x18 kinetic Hessian of -(alpha_R/4) R_{mu nu ab} R^{mu nu ab}, proving
       exact indefinite signature (9+, 9-) -> unbounded ghost for all alpha_R!=0.
    3. Kill Wall 1B-2 (Discrete 3D Bond-Shell Isotropy): computes exact 4th-rank
       bond-shell stiffness C_{ijkl}, Zener ratio A_Z, and live 3D discrete
       Bloch phase speeds along (1,0,0), (1,1,0), (1,1,1) for SC & FCC shells
       (MUST-FAIL: O(1) anisotropy at k -> 0) vs. icosahedral I_h (12 & 20)
       and approximate Fibonacci-sphere 200-bond shell (bond-shell test only,
       not a full noncrystallographic 3D tiling/fluid).

  P26C — Candidate 1C (Hybrid Diakonov Coframe Saddle + Effective NJL Gap):
    1. Raw 4x4 metric-free Diakonov action S_grain = g_4 det(E_hat): derives
       the local SO(3,1) transformation law E_hat' = Lambda E_hat directly from
       a microscopic 4-component spinor bilinear (i/2)(bar(chi) gamma^a D_mu chi
       - (D_mu bar(chi)) gamma^a chi) under spatially varying local Lorentz
       transformations with a non-commuting gauge-transformed spinor connection
       Omega_mu' (plus MUST-FAIL checks when Omega_mu or its conjugation is
       omitted), proves diffeomorphism & local SO(3,1) invariance of
       det(E_hat) d^4x, and verifies the exact classical 16-component
       Hubbard-Stratonovich dual (note: this classical saddle generates e^a_mu,
       while Part 2 studies an effective 4D NJL scalar-condensate gap model for
       the radial mass v with common cutoff).
    2. Live fixed-coupling (g_4 = pi^2/2) NJL gap scan across N_chi in {5, 9, 12}:
       shows N_chi = 5 fails to condense (V''(0) > 0, v_* = 0 — MUST-FAIL at
       fixed g_4!), while N_chi = 9 and N_chi = 12 BOTH condense stably and
       satisfy the exact fixed-g_4 self-consistency identity 2 N_chi W(v_*^2) =
       8 pi^2 / g_4 = 16.0, flipping P26A's negative Geo-3 one-loop QED
       induced-Einstein sum (-5.632) to positive (+10.368; a physical mouth
       force still requires total Einstein term and matter coupling). Evaluates
       the proper-time 1-loop radial inverse kernel Gamma_vv(p^2) via split
       adaptive scipy.integrate.quad (handling the near-threshold log
       singularity cleanly!), extracting the zero-momentum slope Z_{v,true} and
       verifying smooth subthreshold approach to the analytic threshold zero
       M_pole = 2 v_* across two decreasing offsets (eps = 1e-2 -> 1e-4);
       reports honest static Volovik equilibrium (eps - q eps' = 0 at q_0 = 0
       vs canonical +q^2/2) and explicitly marks alpha_w_parametric_est_GeV as
       a parametric (1 GeV / M_pole)^2 estimate.
    3. Full 16-component unpinned TEGR fluctuation matrix (taking the TEGR
       coefficients as input) vs. orientation-pinning MUST-FAIL controls:
       verifies 6 zero Lorentz rows + luminal positive +/x gravitons; Lorentz
       pinning gives 3 negative auxiliary boost curvatures (-0.5) & 3 positive
       rotation curvatures (+0.5); Euclidean pinning (which preserves 3D spatial
       rotations while breaking diffeomorphism and local Lorentz invariance)
       solved with INDEPENDENT transverse Psi_T and longitudinal Psi_L breaks
       longitudinal gauge invariance (Psi_L = 0) and yields scale-dependent
       static dispersion distortion Psi_T / Phi = 2 k^2 / (2 k^2 - lam)
       (verified at both k = 1 -> 8/7 and k = 2 -> 32/31!).
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import time
import warnings
from pathlib import Path
from typing import Any, Callable, Dict, List, Tuple

import numpy as np
import scipy.integrate as spi
import scipy.linalg as sla
import scipy.optimize as spo
import scipy.special as spsp
import sympy as sp

SCRIPT_PATH = Path(__file__).resolve()
REPO_ROOT = SCRIPT_PATH.parents[3]
RESULTS_DIR = REPO_ROOT / "research" / "substructure_gates" / "results"
RESULTS_JSON = RESULTS_DIR / "probe26_3d_stage3_grain_tegr_origin_results.json"
STDOUT_TXT = RESULTS_DIR / "probe26_3d_stage3_grain_tegr_origin_stdout.txt"

PROBE_VERSION = "probe26_v5"

# Shared constants for P26A
P26A_S4_LMAX = 2500
P26A_PV_MASSES_SQ = (0.0, 1.0, 2.0, 3.0)
P26A_PV_COEFFS = (1.0, -3.0, 3.0, -1.0)
P26A_BOX_KMAX_BASE = 5
P26A_BOX_KMAX_FINE = 6
P26A_BOX_MASS = 0.20
P26A_SMOOTH3D_MASS = 0.05
P26A_GEO3_LDOM_BASE = 6.0
P26A_GEO3_LDOM_WIDE = 9.0
P26A_GEO3_HSLAB = 3.2
P26A_GEO3_H0 = 2.0
P26A_GEO3_DW = 0.20
P26A_GEO3_NSL_BASE = 320
P26A_GEO3_NSL_FINE = 480
P26A_GEO3_NF_BASE = 121
P26A_GEO3_NF_FINE = 161
P26A_GEO3_M_BULK = 2.6
P26A_GEO3_LAM_LIST = (1.0, 2.0, 4.0, 6.0)
P26A_GEO3_LAM_REF = 4.0

# Shared constants for P26B
P26B_K_SMALL = 0.05
P26B_K_MOD = 0.40
P26B_FIB_N = 200

# Shared constants for P26C (fixed material coupling g_4 = pi^2 / 2 across all N_chi preparations!)
P26C_G4_FIXED = 0.5 * (math.pi ** 2)
P26C_NCHI_UNCOND = 5
P26C_NCHI_COND_MIN = 9
P26C_NCHI_TEST = 12
P26C_LAM_PIN_KILL = 0.25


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


# =============================================================================
# SHARED GEOMETRY-3 5D SLAB OPERATORS (Exact Stage-2 / Probe 25 Profiles)
# =============================================================================

def _slab_envelope(w: np.ndarray, h_slab: float = P26A_GEO3_HSLAB) -> np.ndarray:
    """Smooth C^infinity Geometry-3 slab envelope (1 inside |w| < h_slab/2, 0 outside)."""
    return 0.5 * (np.tanh((w + 0.5 * h_slab) / 0.12) - np.tanh((w - 0.5 * h_slab) / 0.12))


def _Z_geo3_profile(w: np.ndarray, h_slab: float = P26A_GEO3_HSLAB) -> np.ndarray:
    env = _slab_envelope(w, h_slab=h_slab)
    asym = 1.0 + 0.5 * np.tanh(w / 0.35)
    return 1.0e-3 + (asym - 1.0e-3) * env


def _M_geo3_profile(w: np.ndarray, h0: float = P26A_GEO3_H0, dw: float = P26A_GEO3_DW, m_bulk: float = P26A_GEO3_M_BULK) -> np.ndarray:
    xp = (w + 0.5 * h0) / dw
    xm = (w - 0.5 * h0) / dw
    return m_bulk * (np.tanh(xp) - np.tanh(xm) - 1.0)


def _solve_geo3_photon_sl(l_dom: float, n_sl: int, h_slab: float = P26A_GEO3_HSLAB) -> Tuple[np.ndarray, np.ndarray]:
    """
    Cell-centered finite-volume Neumann Sturm-Liouville solver for
      -(Z(w) phi')' = M^2 Z(w) phi  on [-l_dom/2, +l_dom/2].
    Returns (M2_vals, P_slab_weights) where P_slab_weights[n] is the smooth
    W_slab(w; h_slab)-weighted Z-norm fraction of mode n inside the slab.
    """
    h = l_dom / float(n_sl)
    wc = -0.5 * l_dom + (np.arange(n_sl, dtype=np.float64) + 0.5) * h
    we = -0.5 * l_dom + np.arange(n_sl + 1, dtype=np.float64) * h
    Zc = _Z_geo3_profile(wc, h_slab=h_slab)
    Ze = _Z_geo3_profile(we, h_slab=h_slab)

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
    ev, vecs = sla.eigh(H_sym)
    if float(ev[0]) < -1.0e-10 or float(ev[1]) <= 0.0:
        raise RuntimeError(f"Unexpected Geo-3 photon SL spectrum: ev0={ev[0]}, ev1={ev[1]}")
    M2 = np.maximum(ev, 0.0)
    w_smooth = _slab_envelope(wc, h_slab=h_slab)
    P_slab = np.sum(w_smooth[:, None] * (vecs ** 2), axis=0)
    return M2, P_slab


def _fourier_diff_matrix_odd(n_pts: int, l_dom: float) -> Tuple[np.ndarray, np.ndarray]:
    """Exact spectral first-derivative matrix on a periodic odd grid over [-l_dom/2, +l_dom/2)."""
    w_grid = -0.5 * l_dom + (np.arange(n_pts, dtype=np.float64) + 0.5) * (l_dom / float(n_pts))
    dw = l_dom / float(n_pts)
    k_grid = 2.0 * math.pi * np.fft.fftfreq(n_pts, d=dw)
    F_mat = np.fft.fft(np.eye(n_pts, dtype=np.complex128), axis=0) / math.sqrt(float(n_pts))
    Dw = np.real(F_mat.conj().T @ np.diag(1j * k_grid) @ F_mat)
    return w_grid, Dw


def _solve_geo3_fermion_kk(l_dom: float, n_f: int, h0: float = P26A_GEO3_H0, h_slab: float = P26A_GEO3_HSLAB) -> Tuple[np.ndarray, np.ndarray]:
    """
    Exact SUSY-factorized 5D bilayer Dirac squared operator on an odd spectral
    grid (zero fermion doubling, exact positive semi-definiteness!):
      A = Dw + diag(M(w)),  H_L = A^T A,  H_R = A A^T.
    Returns (m2_vals, P_slab_weights) using the smooth C^infinity slab envelope
    W_slab(w; h_slab) averaged across L and R chiralities.
    """
    n_odd = n_f if (n_f % 2 == 1) else (n_f + 1)
    wf, Dw = _fourier_diff_matrix_odd(n_odd, l_dom)
    Mw = _M_geo3_profile(wf, h0=h0)
    A_op = Dw + np.diag(Mw)
    H_L = A_op.T @ A_op
    H_R = A_op @ A_op.T
    ev_L, vec_L = sla.eigh(H_L)
    ev_R, vec_R = sla.eigh(H_R)
    if float(ev_L[0]) < -1.0e-10 or float(np.max(np.abs(ev_L - ev_R))) > 1.0e-8:
        raise RuntimeError(f"Unexpected SUSY Geo-3 fermion spectrum: ev0={ev_L[0]}, LR_diff={np.max(np.abs(ev_L - ev_R))}")
    m2 = np.maximum(ev_L, 0.0)
    w_smooth = _slab_envelope(wf, h_slab=h_slab)
    P_L = np.sum(w_smooth[:, None] * (vec_L ** 2), axis=0)
    P_R = np.sum(w_smooth[:, None] * (vec_R ** 2), axis=0)
    return m2, 0.5 * (P_L + P_R)


def _schwinger_W(x: np.ndarray) -> np.ndarray:
    """Exact Schwinger proper-time induced-gravity weight W(x) = exp(-x) - x * E_1(x)."""
    arr = np.asarray(x, dtype=np.float64)
    out = np.ones_like(arr)
    mask = arr > 1.0e-14
    xm = arr[mask]
    out[mask] = np.exp(-xm) - xm * spsp.exp1(xm)
    return out


# =============================================================================
# MODULE P26A: CANDIDATE 1A — SAKHAROV-VOLOVIK INDUCED GRAVITY & CUTOFF KILL TEST
# =============================================================================

def _p26a_s4_sympy_and_heat_kernel() -> Dict[str, Any]:
    """
    Part 1 of P26A:
    1. Raw 4x4 SymPy calculation on round S^4 of radius a: Christoffel symbols,
       Ricci tensor R_{mu nu} = (3/a^2) g_{mu nu}, Ricci scalar R = 12/a^2,
       exact radial scalar Laplace eigenfunctions (Gegenbauer l=0..3), and
       curved Hodge-de Rham / Lichnerowicz curvature shifts R/4.
    2. Direct numerical extraction of (a0, a1/R) and induced-gravity weights
       in units of Lambda^2/(192 pi^2) from exact S^4 eigenvalue sums at two
       independent small-tau windows (tau_base vs tau_fine).
    """
    a_sym, th, ch, ph = sp.symbols("a th ch ph", positive=True)
    psi_s = sp.Symbol("psi_s", real=True)
    coords = [th, ch, ph, psi_s]
    s_th = sp.sin(th)
    s_ch = sp.sin(ch)
    s_ph = sp.sin(ph)
    g_s4 = sp.diag(
        a_sym ** 2,
        a_sym ** 2 * s_th ** 2,
        a_sym ** 2 * s_th ** 2 * s_ch ** 2,
        a_sym ** 2 * s_th ** 2 * s_ch ** 2 * s_ph ** 2,
    )
    g_inv = sp.diag(*[sp.simplify(1 / g_s4[i, i]) for i in range(4)])

    # Christoffel symbols
    Gam = [[[sp.S(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for mu in range(4):
        for i in range(4):
            for j in range(4):
                dg = sp.diff(g_s4[mu, i], coords[j]) + sp.diff(g_s4[mu, j], coords[i]) - sp.diff(g_s4[i, j], coords[mu])
                if dg != 0:
                    Gam[mu][i][j] = sp.simplify(sp.Rational(1, 2) * g_inv[mu, mu] * dg)

    # Ricci tensor & scalar
    Ric = sp.zeros(4, 4)
    R_scalar = sp.S(0)
    for i in range(4):
        for j in range(4):
            val = sp.S(0)
            for k in range(4):
                val += sp.diff(Gam[k][i][j], coords[k]) - sp.diff(Gam[k][i][k], coords[j])
                for m_idx in range(4):
                    val += Gam[k][k][m_idx] * Gam[m_idx][i][j] - Gam[k][j][m_idx] * Gam[m_idx][i][k]
            Ric[i, j] = sp.simplify(sp.trigsimp(val))
        R_scalar += sp.simplify(g_inv[i, i] * Ric[i, i])
    R_scalar = sp.simplify(sp.trigsimp(R_scalar))
    einstein_diff = sp.simplify(Ric - (R_scalar / 4) * g_s4)
    s4_ricci_exact = bool(R_scalar == 12 / (a_sym ** 2) and einstein_diff == sp.zeros(4, 4))

    # Verify radial scalar Laplacian -1/(a^2 sin^3 th) d_th(sin^3 th d_th f) on Gegenbauer C_l^{(3/2)}(cos th) for l=0..3
    u_var = sp.cos(th)
    geg_polys = [
        sp.S(1),
        3 * u_var,
        sp.Rational(15, 2) * u_var ** 2 - sp.Rational(3, 2),
        sp.Rational(35, 2) * u_var ** 3 - sp.Rational(15, 2) * u_var,
    ]
    geg_eigs_exact = True
    for ell, f_ell in enumerate(geg_polys):
        lap_f = -sp.diff((s_th ** 3) * sp.diff(f_ell, th), th) / (a_sym ** 2 * s_th ** 3)
        ratio = sp.simplify(sp.trigsimp(lap_f - (ell * (ell + 3) / (a_sym ** 2)) * f_ell))
        if ratio != 0:
            geg_eigs_exact = False

    # Spectral heat-kernel extraction at two independent tau grids
    ls0 = np.arange(0, P26A_S4_LMAX, dtype=np.float64)
    ls1 = np.arange(1, P26A_S4_LMAX, dtype=np.float64)

    d_sc = (ls0 + 1.0) * (ls0 + 2.0) * (2.0 * ls0 + 3.0) / 6.0
    lam_sc0 = ls0 * (ls0 + 3.0)
    lam_sc_conf = lam_sc0 + 2.0  # + (1/6) R a^2 = +2

    d_dir = (4.0 / 3.0) * (ls0 + 1.0) * (ls0 + 2.0) * (ls0 + 3.0)
    lam_dir = (ls0 + 2.0) ** 2

    d_t1 = 0.5 * ls1 * (ls1 + 3.0) * (2.0 * ls1 + 3.0)
    lam_t1 = ls1 * (ls1 + 3.0) + 2.0
    d_gh = (ls1 + 1.0) * (ls1 + 2.0) * (2.0 * ls1 + 3.0) / 6.0
    lam_gh = ls1 * (ls1 + 3.0)

    def _extract_a0_a1(tau_grid: List[float], k_fn: Callable[[float], float]) -> Tuple[float, float]:
        vals = np.array([6.0 * t * t * k_fn(t) for t in tau_grid], dtype=np.float64)
        V = np.vander(tau_grid, N=4, increasing=True)
        coeffs = sla.solve(V, vals)
        return float(coeffs[0]), float(coeffs[1] / 12.0)

    taus_base = [1.0e-4, 1.5e-4, 2.0e-4, 2.5e-4]
    taus_fine = [0.7e-4, 1.0e-4, 1.3e-4, 1.6e-4]

    species_defs = [
        ("scalar_minimal", +6.0, lambda t: float(np.sum(d_sc * np.exp(-t * lam_sc0)))),
        ("scalar_conformal", +6.0, lambda t: float(np.sum(d_sc * np.exp(-t * lam_sc_conf)))),
        ("dirac_4comp", -6.0, lambda t: float(np.sum(d_dir * np.exp(-t * lam_dir)))),
        ("proca_3dof", +6.0, lambda t: float(np.sum(d_t1 * np.exp(-t * lam_t1)))),
        ("maxwell_2dof", +6.0, lambda t: float(np.sum(d_t1 * np.exp(-t * lam_t1)) - np.sum(d_gh * np.exp(-t * lam_gh)))),
    ]

    weights: Dict[str, Dict[str, float]] = {}
    max_tau_conv = 0.0
    for name, sign_factor, fn in species_defs:
        a0_b, a1_b = _extract_a0_a1(taus_base, fn)
        a0_f, a1_f = _extract_a0_a1(taus_fine, fn)
        w_b = sign_factor * a1_b
        w_f = sign_factor * a1_f
        conv_err = max(abs(w_b - w_f), abs(a0_b - a0_f))
        max_tau_conv = max(max_tau_conv, conv_err)
        weights[name] = {
            "a0": a0_b,
            "a1_over_R": a1_b,
            "G_weight": w_b,
            "tau_grid_conv_err": conv_err,
        }

    return {
        "s4_ricci_exact": s4_ricci_exact,
        "s4_gegenbauer_eigs_exact": geg_eigs_exact,
        "species_weights": weights,
        "max_tau_conv_err": float(max_tau_conv),
    }


def _p26a_covariant_pv_vs_fixed_3d_cutoffs(s4_scalar_weight: float) -> Dict[str, Any]:
    """
    Part 2 of P26A (User's explicit Test #2):
    Derives raw Euclidean & Lorentzian Einstein-Hilbert target ratios from 4x4
    metrics, then computes the 1-loop minimal-scalar graviton self-energy under:
      (A) PASS: Local-clock / coframe-covariant Pauli-Villars cutoff (both
          exact symbolic partial-fraction integration AND independent numerical
          2D Gauss-Legendre quadrature).
      (B) MUST-FAIL 1: Live 3D fixed-rest-frame momentum box |k_i| <= K_max via
          exact symplectic eigenvalues of i*J*H at K_max = 5 and K_max = 6,
          cross-checked against exact 2nd-order Bogoliubov pair-creation PT.
      (C) MUST-FAIL 2: Smooth rotationally isotropic 3D rest-frame Gaussian
          cutoff exp(-|k|^2/Lam^2) (zero sharp edges, zero lattice corners!)
          evaluated via the verified canonical pair-creation integral.
    """
    eps = sp.Symbol("eps")
    z_sym = sp.Symbol("z", real=True)
    qz_sym = sp.Symbol("qz", positive=True)
    AP, AS, Ahx, Ahxy = sp.symbols("AP AS Ahx Ahxy", real=True)
    coords = [sp.Symbol("t"), sp.Symbol("x"), sp.Symbol("y"), z_sym]

    def _derive_eh_mode_ratios(lorentzian: bool) -> Dict[str, float]:
        s0 = -1 if lorentzian else +1
        Phi_f = AP * sp.cos(qz_sym * z_sym)
        Psi_f = AS * sp.cos(qz_sym * z_sym)
        hx_f = Ahx * sp.cos(qz_sym * z_sym)
        hxy_f = Ahxy * sp.cos(qz_sym * z_sym)
        g = sp.Matrix([
            [s0 * (1 + 2 * eps * Phi_f), eps * hx_f, 0, 0],
            [eps * hx_f, 1 - 2 * eps * Psi_f, eps * hxy_f, 0],
            [0, eps * hxy_f, 1 - 2 * eps * Psi_f, 0],
            [0, 0, 0, 1 - 2 * eps * Psi_f],
        ])
        ginv = g.inv().applyfunc(lambda e: sp.series(e, eps, 0, 3).removeO())
        det_val = (-g.det()) if lorentzian else g.det()
        sg = sp.series(sp.sqrt(det_val), eps, 0, 3).removeO()

        Gam = [[[sp.S(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
        for mu in range(4):
            for a in range(4):
                for b in range(4):
                    acc = sp.S(0)
                    for lam in range(4):
                        dg = sp.diff(g[lam, a], coords[b]) + sp.diff(g[lam, b], coords[a]) - sp.diff(g[a, b], coords[lam])
                        if dg != 0:
                            acc += sp.Rational(1, 2) * ginv[mu, lam] * dg
                    Gam[mu][a][b] = sp.series(acc, eps, 0, 3).removeO()
        R_sc = sp.S(0)
        for a in range(4):
            for b in range(4):
                if ginv[a, b] == 0:
                    continue
                Rab = sp.S(0)
                for c in range(4):
                    Rab += sp.diff(Gam[c][a][b], coords[c]) - sp.diff(Gam[c][a][c], coords[b])
                    for d in range(4):
                        Rab += Gam[c][c][d] * Gam[d][a][b] - Gam[c][b][d] * Gam[d][a][c]
                R_sc += ginv[a, b] * Rab
        # Average -sqrt(|g|) R over one period of cos(qz z)
        H2 = sp.expand(sp.series(-sg * R_sc, eps, 0, 3).removeO().coeff(eps, 2))
        H_avg = sp.expand(H2).subs({
            sp.cos(qz_sym * z_sym) ** 2: sp.Rational(1, 2),
            sp.sin(qz_sym * z_sym) ** 2: sp.Rational(1, 2),
            sp.cos(qz_sym * z_sym) * sp.sin(qz_sym * z_sym): 0,
        })
        c_hxy = sp.simplify(H_avg.coeff(Ahxy, 2))
        return {
            "PP": float(sp.simplify(H_avg.coeff(AP, 2) / c_hxy)),
            "PS": float(sp.simplify(H_avg.coeff(AP).coeff(AS) / c_hxy)),
            "SS": float(sp.simplify(H_avg.coeff(AS, 2) / c_hxy)),
            "hx": float(sp.simplify(H_avg.coeff(Ahx, 2) / c_hxy)),
            "hxy": 1.0,
        }

    eh_eucl = _derive_eh_mode_ratios(lorentzian=False)
    eh_lor = _derive_eh_mode_ratios(lorentzian=True)

    # Derive raw 1-loop Euclidean scalar vertices V1, V2 directly from 4x4 metric
    Phi, Psi, hx, hxy = sp.symbols("Phi Psi hx hxy", real=True)
    m_s = sp.Symbol("m_s", positive=True)
    k0, kx, ky, kz, q_s = sp.symbols("k0 kx ky kz q_s", real=True)
    gE = sp.Matrix([
        [1 + 2 * eps * Phi, eps * hx, 0, 0],
        [eps * hx, 1 - 2 * eps * Psi, eps * hxy, 0],
        [0, eps * hxy, 1 - 2 * eps * Psi, 0],
        [0, 0, 0, 1 - 2 * eps * Psi],
    ])
    sgE = sp.series(sp.sqrt(gE.det()), eps, 0, 3).removeO()
    gE_inv = gE.inv().applyfunc(lambda e: sp.series(e, eps, 0, 3).removeO())
    # Exact sqrt(g) O(eps^2) target ratios (cosmological-constant signature):
    sgE_2 = sp.expand(sgE.coeff(eps, 2))
    sg_hxy = sgE_2.coeff(hxy, 2)
    sqrtg_ratios = {
        "PP": float(sp.simplify(sgE_2.coeff(Phi, 2) / sg_hxy)),
        "PS": float(sp.simplify(sgE_2.coeff(Phi).coeff(Psi) / sg_hxy)),
        "SS": float(sp.simplify(sgE_2.coeff(Psi, 2) / sg_hxy)),
        "hx": float(sp.simplify(sgE_2.coeff(hx, 2) / sg_hxy)),
        "hxy": 1.0,
    }

    # Symmetric loop shift p1 = (k0, kx, ky, kz - q/2), p2 = (k0, kx, ky, kz + q/2)
    p1 = sp.Matrix([k0, kx, ky, kz - q_s / 2])
    p2 = sp.Matrix([k0, kx, ky, kz + q_s / 2])
    p0 = sp.Matrix([k0, kx, ky, kz])
    v1_all = sp.expand(sp.series(sgE * ((p1.T * gE_inv * p2)[0] + m_s ** 2), eps, 0, 2).removeO().coeff(eps, 1))
    v2_all = sp.expand(sp.series(sgE * ((p0.T * gE_inv * p0)[0] + m_s ** 2), eps, 0, 3).removeO().coeff(eps, 2))

    # --- (A) COVARIANT PAULI-VILLARS (LOCAL-CLOCK CUTOFF): EXACT SYMPY + INDEPENDENT QUADRATURE ---
    u_s, M2_s, L2_s, m0_s = sp.symbols("u M2 L2 m0", positive=True)
    T_s = sp.Symbol("T", real=True)
    r2_s = u_s * (1 - T_s ** 2)
    r4_s = r2_s ** 2

    def _avg_s2_and_sub(expr: sp.Expr) -> sp.Expr:
        """Exact S^2 rotational average over (k0, kx, ky) at fixed |p|^2 = u, kz = sqrt(u)*T."""
        e_exp = sp.expand(expr.subs(m_s ** 2, M2_s))
        poly = sp.Poly(e_exp, k0, kx, ky)
        acc = sp.S(0)
        for (a0, ax, ay), coeff in poly.terms():
            if (a0 % 2) or (ax % 2) or (ay % 2):
                continue
            deg = a0 + ax + ay
            if deg == 0:
                mom = sp.S(1)
            elif deg == 2:
                mom = r2_s / 3
            elif deg == 4:
                mom = (r4_s / 5) if max(a0, ax, ay) == 4 else (r4_s / 15)
            else:
                raise RuntimeError(f"Unexpected transverse degree {deg}")
            acc += coeff * mom
        return sp.expand(acc.subs(kz ** 2, u_s * T_s ** 2))

    V1_P = v1_all.coeff(Phi)
    V1_S = v1_all.coeff(Psi)
    V1_hx = v1_all.coeff(hx)
    V1_hxy = v1_all.coeff(hxy)

    v1_sq_avg = {
        "PP": _avg_s2_and_sub(V1_P ** 2),
        "PS": _avg_s2_and_sub(2 * V1_P * V1_S),
        "SS": _avg_s2_and_sub(V1_S ** 2),
        "hx": _avg_s2_and_sub(V1_hx ** 2),
        "hxy": _avg_s2_and_sub(V1_hxy ** 2),
    }
    v2_avg = {
        "PP": _avg_s2_and_sub(v2_all.coeff(Phi, 2)),
        "PS": _avg_s2_and_sub(v2_all.coeff(Phi).coeff(Psi)),
        "SS": _avg_s2_and_sub(v2_all.coeff(Psi, 2)),
        "hx": _avg_s2_and_sub(v2_all.coeff(hx, 2)),
        "hxy": _avg_s2_and_sub(v2_all.coeff(hxy, 2)),
    }

    def _int_T_s3(poly_T: sp.Expr) -> sp.Expr:
        p = sp.Poly(sp.expand(poly_T), T_s)
        acc = sp.S(0)
        for (deg,), coeff in p.terms():
            if deg % 2 == 0:
                n = deg // 2
                mom = sp.pi * sp.factorial2(2 * n - 1) / (2 ** (n + 1) * sp.factorial(n + 1)) if n > 0 else sp.pi / 2
                acc += coeff * mom
        return sp.simplify(acc)

    D0_s = u_s + M2_s
    invDD_s = 1 / ((u_s + M2_s + q_s ** 2 / 4) ** 2 - q_s ** 2 * u_s * T_s ** 2)
    # Mass-shifted PV masses M_r^2 = m0 + r (r = 0,1,2,3) satisfy sum c_r = sum c_r M_r^2 = sum c_r M_r^4 = 0
    # identically for ALL m0 >= 0 (canceling every L2_s divergence BEFORE taking m0 -> 0)!
    pv_sym = [
        (int(c), m0_s + sp.Integer(int(m2))) for c, m2 in zip(P26A_PV_COEFFS, P26A_PV_MASSES_SQ)
    ]

    def _eval_pv_exact(rad_u: sp.Expr) -> sp.Expr:
        # Exact shift w = u + M2 turns rational function with denominator (u + M2)^k into
        # a finite Laurent polynomial sum_p c_p w^p, integrated from w = M2 to w = L2 + M2!
        w_s = sp.Symbol("w_s", positive=True)
        shifted = sp.cancel(rad_u.subs(u_s, w_s - M2_s))
        num_w, den_w = sp.fraction(shifted)
        den_poly = sp.Poly(sp.expand(den_w), w_s)
        k_den = int(den_poly.degree())
        den_lead = sp.simplify(den_poly.LC())
        if sp.simplify(den_w - den_lead * (w_s ** k_den)) != 0:
            raise RuntimeError(f"Unexpected non-monomial denominator in w_s: {den_w}")
        num_poly = sp.Poly(sp.expand(num_w), w_s)
        asymp_acc = sp.S(0)
        for (deg_n,), coeff_n in num_poly.terms():
            p = int(deg_n) - k_den
            cp = coeff_n / den_lead
            if p == -1:
                asymp_acc += cp * (sp.log(L2_s) - sp.log(M2_s))
            elif p >= 0:
                asymp_acc += (cp / (p + 1)) * (sp.expand((L2_s + M2_s) ** (p + 1)) - M2_s ** (p + 1))
            else:
                asymp_acc += -(cp / (p + 1)) * (M2_s ** (p + 1))
        tot = sp.expand(sum(c * asymp_acc.subs(M2_s, m2) for c, m2 in pv_sym))
        # Verify all UV divergences (L2_s, L2_s^2, log(L2_s)) cancel identically!
        if L2_s in tot.free_symbols:
            tot_chk = sp.simplify(tot)
            if L2_s in tot_chk.free_symbols:
                raise RuntimeError(f"Uncancelled UV divergence in PV integral: {tot_chk}")
            tot = tot_chk
        return sp.simplify(sp.limit(tot, m0_s, 0))

    channels = ("PP", "PS", "SS", "hx", "hxy")
    pv_q0_sym: Dict[str, sp.Expr] = {}
    pv_q2_sym: Dict[str, sp.Expr] = {}
    pv_q0_2d_fns: Dict[str, Callable[[np.ndarray, np.ndarray], np.ndarray]] = {}
    pv_q2_2d_fns: Dict[str, Callable[[np.ndarray, np.ndarray], np.ndarray]] = {}

    for ch in channels:
        expr_ch = sp.Rational(1, 4) * v2_avg[ch] / D0_s - sp.Rational(1, 8) * v1_sq_avg[ch] * invDD_s
        ser_ch = sp.series(expr_ch, q_s, 0, 3).removeO()
        c0_ch = ser_ch.subs(q_s, 0)
        c2_ch = ser_ch.coeff(q_s, 2)
        I0_ch = sp.simplify(_int_T_s3(c0_ch * (u_s + M2_s) ** 2) * u_s / (8 * sp.pi ** 3 * (u_s + M2_s) ** 2))
        I2_ch = sp.simplify(_int_T_s3(c2_ch * (u_s + M2_s) ** 4) * u_s / (8 * sp.pi ** 3 * (u_s + M2_s) ** 4))
        pv_q0_sym[ch] = _eval_pv_exact(I0_ch)
        pv_q2_sym[ch] = _eval_pv_exact(I2_ch)
        # Independent 2D (u, T) PV-combined integrand BEFORE any T integration (no reuse of _int_T_s3!)
        # 4D measure in (u, T): u du * sqrt(1 - T^2) dT / (8 pi^3).
        comb_2d_0 = sp.cancel(
            sum(int(c) * (c0_ch * u_s / (8 * sp.pi ** 3)).subs(M2_s, sp.Integer(int(m2)))
                for c, m2 in zip(P26A_PV_COEFFS, P26A_PV_MASSES_SQ))
        )
        comb_2d_2 = sp.cancel(
            sum(int(c) * (c2_ch * u_s / (8 * sp.pi ** 3)).subs(M2_s, sp.Integer(int(m2)))
                for c, m2 in zip(P26A_PV_COEFFS, P26A_PV_MASSES_SQ))
        )
        pv_q0_2d_fns[ch] = sp.lambdify((u_s, T_s), comb_2d_0, "numpy")
        pv_q2_2d_fns[ch] = sp.lambdify((u_s, T_s), comb_2d_2, "numpy")

    # Independent 2D numerical Gauss-Legendre (u) x Gauss-Chebyshev-2nd-kind (T with weight sqrt(1-T^2)) check!
    xg, wg = np.polynomial.legendre.leggauss(180)
    t_map = 0.5 * (xg + 1.0)
    u_quad = (t_map / (1.0 - t_map)) ** 2
    wu_quad = wg * (t_map / ((1.0 - t_map) ** 3))
    # Exact 16-point Gauss-Chebyshev-2nd-kind rule for int_{-1}^1 sqrt(1-T^2) f(T) dT (exact through deg 31 in T!):
    n_t = 16
    j_t = np.arange(1, n_t + 1, dtype=np.float64)
    th_t = j_t * math.pi / float(n_t + 1)
    T_quad = np.cos(th_t)
    wT_quad = (math.pi / float(n_t + 1)) * (np.sin(th_t) ** 2)
    U_2d = u_quad[:, None]
    T_2d = T_quad[None, :]
    W_2d = wu_quad[:, None] * wT_quad[None, :]
    max_sym_vs_quad_err = 0.0
    for ch in channels:
        val0 = float(np.sum(W_2d * np.asarray(pv_q0_2d_fns[ch](U_2d, T_2d), dtype=np.float64)))
        val2 = float(np.sum(W_2d * np.asarray(pv_q2_2d_fns[ch](U_2d, T_2d), dtype=np.float64)))
        max_sym_vs_quad_err = max(max_sym_vs_quad_err, abs(val0 - float(pv_q0_sym[ch])), abs(val2 - float(pv_q2_sym[ch])))

    pv_q0_ratios = {ch: float(sp.simplify(pv_q0_sym[ch] / pv_q0_sym["hxy"])) for ch in channels}
    pv_q2_ratios = {ch: float(sp.simplify(pv_q2_sym[ch] / pv_q2_sym["hxy"])) for ch in channels}
    pv_q0_exact_sqrtg = all(sp.simplify(pv_q0_sym[ch] / pv_q0_sym["hxy"] - sp.Rational(int(round(sqrtg_ratios[ch])))) == 0 for ch in channels)
    pv_q2_exact_tegr = all(sp.simplify(pv_q2_sym[ch] / pv_q2_sym["hxy"] - sp.Rational(int(round(eh_eucl[ch])))) == 0 for ch in channels)

    # Compare covariant PV induced 1/(16 pi G) against BOTH closed-form ln(4/3)/(256 pi^2) AND measured S^4 scalar weight!
    pv_lam2_eff = sum(c * m2 * math.log(m2) for c, m2 in zip(P26A_PV_COEFFS[1:], P26A_PV_MASSES_SQ[1:]))
    s4_pred_hxy = 0.25 * (s4_scalar_weight / (192.0 * math.pi ** 2)) * pv_lam2_eff
    pv_hxy_matches_analytic_log43 = bool(sp.simplify(pv_q2_sym["hxy"] - sp.log(sp.Rational(4, 3)) / (256 * sp.pi ** 2)) == 0)
    pv_vs_s4_rel_err = abs(float(pv_q2_sym["hxy"]) - s4_pred_hxy) / abs(s4_pred_hxy)
    pv_gamma_ppn = -0.5 * pv_q2_ratios["PS"] / pv_q2_ratios["SS"]

    # --- (B) MUST-FAIL 1: LIVE 3D FIXED-REST-FRAME BOX (EXACT SYMPLECTIC EIGENVALUES) ---
    def _metric_ham_coeffs(Pa: float, Sa: float, hxa: float, hxy_a: float, m_val: float) -> Tuple[np.ndarray, np.ndarray]:
        def _at(ev: float) -> np.ndarray:
            g = np.array([
                [-(1.0 + 2.0 * ev * Pa), ev * hxa, 0.0, 0.0],
                [ev * hxa, 1.0 - 2.0 * ev * Sa, ev * hxy_a, 0.0],
                [0.0, ev * hxy_a, 1.0 - 2.0 * ev * Sa, 0.0],
                [0.0, 0.0, 0.0, 1.0 - 2.0 * ev * Sa],
            ], dtype=np.float64)
            sg = math.sqrt(-float(np.linalg.det(g)))
            gi = np.linalg.inv(g)
            A = -sg * gi[0, 0]
            Bx = -sg * gi[0, 1]
            return np.array([
                1.0 / A,
                Bx / A,
                (Bx * Bx) / A + sg * gi[1, 1],
                sg * gi[2, 2],
                sg * gi[3, 3],
                sg * gi[1, 2],
                sg * m_val * m_val,
            ], dtype=np.float64)

        dh = 1.0e-5
        c0 = _at(0.0)
        cp = _at(dh)
        cm = _at(-dh)
        return (cp - cm) / (2.0 * dh), (cp + cm - 2.0 * c0) / (2.0 * dh * dh)

    def _symplectic_zpe_1d_slice(
        Pa: float, Sa: float, hxa: float, hxy_a: float, q_int: int, kx_v: float, ky_v: float, nz: int, m_val: float, ep: float
    ) -> float:
        z_arr = 2.0 * math.pi * np.arange(nz, dtype=np.float64) / float(nz)
        cz = np.cos(float(q_int) * z_arr)
        Phi_z = ep * Pa * cz
        Psi_z = ep * Sa * cz
        hx_z = ep * hxa * cz
        hxy_z = ep * hxy_a * cz
        A = np.zeros(nz, dtype=np.float64)
        Bx = np.zeros(nz, dtype=np.float64)
        Cxx = np.zeros(nz, dtype=np.float64)
        Cyy = np.zeros(nz, dtype=np.float64)
        Czz = np.zeros(nz, dtype=np.float64)
        Cxy = np.zeros(nz, dtype=np.float64)
        Dm = np.zeros(nz, dtype=np.float64)
        for j in range(nz):
            g = np.array([
                [-(1.0 + 2.0 * Phi_z[j]), hx_z[j], 0.0, 0.0],
                [hx_z[j], 1.0 - 2.0 * Psi_z[j], hxy_z[j], 0.0],
                [0.0, hxy_z[j], 1.0 - 2.0 * Psi_z[j], 0.0],
                [0.0, 0.0, 0.0, 1.0 - 2.0 * Psi_z[j]],
            ], dtype=np.float64)
            sg = math.sqrt(-float(np.linalg.det(g)))
            gi = np.linalg.inv(g)
            A[j] = -sg * gi[0, 0]
            Bx[j] = -sg * gi[0, 1]
            Cxx[j] = sg * gi[1, 1]
            Cyy[j] = sg * gi[2, 2]
            Czz[j] = sg * gi[3, 3]
            Cxy[j] = sg * gi[1, 2]
            Dm[j] = sg * m_val * m_val

        k_grid = np.fft.fftfreq(nz, d=1.0 / float(nz))
        F = np.fft.fft(np.eye(nz, dtype=np.complex128), axis=0) / math.sqrt(float(nz))
        Dz = F.conj().T @ np.diag(1j * k_grid) @ F
        invA = np.diag(1.0 / A)
        Sh = np.diag(1j * kx_v * Bx / A)
        H_qq = (
            np.diag((Bx * Bx * kx_v * kx_v) / A + Cxx * kx_v * kx_v + Cyy * ky_v * ky_v + 2.0 * Cxy * kx_v * ky_v + Dm)
            + Dz.conj().T @ np.diag(Czz) @ Dz
        )
        H_mat = np.block([[invA, -Sh], [-Sh.conj().T, H_qq]])
        I_n = np.eye(nz, dtype=np.complex128)
        J_mat = np.block([[np.zeros((nz, nz), dtype=np.complex128), -I_n], [I_n, np.zeros((nz, nz), dtype=np.complex128)]])
        ev = sla.eigvals(1j * (J_mat @ H_mat))
        return 0.5 * float(np.sum(ev.real[ev.real > 0.0]))

    def _bogoliubov_pt2_1d_slice(
        Pa: float, Sa: float, hxa: float, hxy_a: float, q_int: int, kx_v: float, ky_v: float, nz: int, m_val: float
    ) -> float:
        c1, c2 = _metric_ham_coeffs(Pa, Sa, hxa, hxy_a, m_val)
        k_int = np.round(np.fft.fftfreq(nz, d=1.0 / float(nz))).astype(int)
        cos2_avg = 1.0 if q_int == 0 else 0.5
        e_diag = 0.0
        for kz_i in k_int:
            wk = math.sqrt(kx_v * kx_v + ky_v * ky_v + float(kz_i * kz_i) + m_val * m_val)
            q2_c2 = c2[2] * kx_v * kx_v + c2[3] * ky_v * ky_v + c2[4] * float(kz_i * kz_i) + 2.0 * c2[5] * kx_v * ky_v + c2[6]
            e_diag += 0.5 * cos2_avg * (0.5 * c2[0] * wk + q2_c2 / (2.0 * wk))
        shifts = [(0, 1.0)] if q_int == 0 else [(q_int, 0.5), (-q_int, 0.5)]
        e_pair = 0.0
        half_n = nz // 2
        for k1 in k_int:
            w1 = math.sqrt(kx_v * kx_v + ky_v * ky_v + float(k1 * k1) + m_val * m_val)
            for sh, amp in shifts:
                k2 = ((int(k1) + sh + half_n) % nz) - half_n
                w2 = math.sqrt(kx_v * kx_v + ky_v * ky_v + float(k2 * k2) + m_val * m_val)
                h_pp = amp * c1[0]
                h_qq = amp * (c1[2] * kx_v * kx_v + c1[3] * ky_v * ky_v + c1[4] * float(k1 * k2) + 2.0 * c1[5] * kx_v * ky_v + c1[6])
                b_pair = 0.5 * (
                    h_pp * math.sqrt(w1 * w2)
                    - h_qq / math.sqrt(w1 * w2)
                    + amp * c1[1] * kx_v * (math.sqrt(w1 / w2) - math.sqrt(w2 / w1))
                )
                e_pair -= 0.5 * (b_pair * b_pair) / (w1 + w2)
        return float(e_diag + e_pair)

    # Cross-check Bogoliubov PT2 formula directly against exact symplectic matrix diagonalization
    # on the K = 6 slice (nz = 13, kx = 1, ky = 2) across ALL 5 channels and all 3 momenta (q=0, 1, 2):
    pt2_vs_mat_max_rel = 0.0
    eps_chk = 1.0e-4
    nz_chk = 2 * P26A_BOX_KMAX_FINE + 1
    for vec in ((1.0, 0.0, 0.0, 0.0), (0.0, 1.0, 0.0, 0.0), (0.0, 0.0, 1.0, 0.0),
                (0.0, 0.0, 0.0, 1.0), (1.0, 1.0, 0.0, 0.0)):
        for q_c in (0, 1, 2):
            e0_c = _symplectic_zpe_1d_slice(0.0, 0.0, 0.0, 0.0, 0, 1.0, 2.0, nz_chk, P26A_BOX_MASS, 0.0)
            ep_c = _symplectic_zpe_1d_slice(*vec, q_c, 1.0, 2.0, nz_chk, P26A_BOX_MASS, eps_chk)
            em_c = _symplectic_zpe_1d_slice(*vec, q_c, 1.0, 2.0, nz_chk, P26A_BOX_MASS, -eps_chk)
            v_mat = (ep_c + em_c - 2.0 * e0_c) / (2.0 * eps_chk * eps_chk)
            v_pt2 = _bogoliubov_pt2_1d_slice(*vec, q_c, 1.0, 2.0, nz_chk, P26A_BOX_MASS)
            pt2_vs_mat_max_rel = max(pt2_vs_mat_max_rel, abs(v_mat - v_pt2) / abs(v_pt2))

    def _run_fixed_3d_box(kmax: int) -> Dict[str, Any]:
        nz = 2 * kmax + 1
        ks = np.arange(-kmax, kmax + 1, dtype=np.float64)
        # Measure linear w_vac = +(1/3) * (dE/dPsi) / (dE/dPhi) at q = 0 (exact Lorentz vac has dE/dPsi = -3 dE/dPhi => w = -1)
        ep_lin = 1.0e-4
        dE_dPhi = 0.0
        dE_dPsi = 0.0
        for kx_v in ks:
            for ky_v in ks:
                dE_dPhi += (_symplectic_zpe_1d_slice(1.0, 0.0, 0.0, 0.0, 0, kx_v, ky_v, nz, P26A_BOX_MASS, ep_lin)
                            - _symplectic_zpe_1d_slice(1.0, 0.0, 0.0, 0.0, 0, kx_v, ky_v, nz, P26A_BOX_MASS, -ep_lin)) / (2.0 * ep_lin)
                dE_dPsi += (_symplectic_zpe_1d_slice(0.0, 1.0, 0.0, 0.0, 0, kx_v, ky_v, nz, P26A_BOX_MASS, ep_lin)
                            - _symplectic_zpe_1d_slice(0.0, 1.0, 0.0, 0.0, 0, kx_v, ky_v, nz, P26A_BOX_MASS, -ep_lin)) / (2.0 * ep_lin)
        # Recall sqrt(-g) = 1 + Phi - 3 Psi => for T^i_i = 3 p, dE/dPhi = +rho, dE/dPsi = +3 p => w = (dE/dPsi)/(3 dE/dPhi)!
        w_vac_box = float(dE_dPsi / (3.0 * dE_dPhi))

        # Exact O(eps^2) via verified Bogoliubov PT2 across full 3D box for q=0, 1, 2
        res_q: Dict[int, Dict[str, float]] = {}
        for qv in (0, 1, 2):
            scale = 0.5 if qv == 0 else 1.0
            c_map: Dict[str, float] = {}
            for name, vec in (("PP", (1.0, 0.0, 0.0, 0.0)), ("SS", (0.0, 1.0, 0.0, 0.0)),
                              ("hx", (0.0, 0.0, 1.0, 0.0)), ("hxy", (0.0, 0.0, 0.0, 1.0)),
                              ("P+S", (1.0, 1.0, 0.0, 0.0))):
                tot = 0.0
                for kx_v in ks:
                    for ky_v in ks:
                        tot += _bogoliubov_pt2_1d_slice(*vec, qv, kx_v, ky_v, nz, P26A_BOX_MASS)
                c_map[name] = scale * tot
            c_map["PS"] = c_map["P+S"] - c_map["PP"] - c_map["SS"]
            res_q[qv] = c_map

        q0_hx_over_hxy = res_q[0]["hx"] / res_q[0]["hxy"]
        dq1 = {ch: res_q[1][ch] - res_q[0][ch] for ch in channels}
        dq2 = {ch: res_q[2][ch] - res_q[0][ch] for ch in channels}
        # Finite cyclic-wrapped box ratio SS(q=2)/SS(q=1) (~2.03 vs smooth quadratic 4.0)
        wrapped_box_ss_q2_over_q1 = dq2["SS"] / dq1["SS"]
        hx_over_hxy_q1 = dq1["hx"] / dq1["hxy"]
        return {
            "kmax": int(kmax),
            "w_vac_measured": w_vac_box,
            "q0_hx_over_hxy": float(q0_hx_over_hxy),
            "dq1_ratios_over_hxy": {ch: float(dq1[ch] / dq1["hxy"]) for ch in channels},
            "wrapped_box_ss_q2_over_q1": float(wrapped_box_ss_q2_over_q1),
            "hx_over_hxy_q1": float(hx_over_hxy_q1),
        }

    box_k5 = _run_fixed_3d_box(P26A_BOX_KMAX_BASE)
    box_k6 = _run_fixed_3d_box(P26A_BOX_KMAX_FINE)

    # --- (C) MUST-FAIL 2: SMOOTH ISOTROPIC 3D REST-FRAME GAUSSIAN CUTOFF (ZERO SHARP EDGES!) ---
    def _eval_smooth_3d_gaussian(qv: float) -> Dict[str, float]:
        pg, pw = np.polynomial.legendre.leggauss(90)
        p_arr = 3.5 * (pg + 1.0)
        wp = 3.5 * pw
        tg, tw = np.polynomial.legendre.leggauss(40)
        P_m = p_arr[:, None]
        T_m = tg[None, :]
        W_int = (wp * (p_arr ** 2) * np.exp(-(p_arr ** 2)))[:, None] * (tw * 2.0 * math.pi)[None, :] / ((2.0 * math.pi) ** 3)
        pz = P_m * T_m
        p_perp2 = (P_m ** 2) * (1.0 - T_m ** 2)
        k1z = pz - 0.5 * qv
        k2z = pz + 0.5 * qv
        m2_v = P26A_SMOOTH3D_MASS ** 2
        w0 = np.sqrt(P_m ** 2 + m2_v)
        w1 = np.sqrt(p_perp2 + k1z ** 2 + m2_v)
        w2 = np.sqrt(p_perp2 + k2z ** 2 + m2_v)

        out: Dict[str, float] = {}
        for name, vec in (("PP", (1.0, 0.0, 0.0, 0.0)), ("SS", (0.0, 1.0, 0.0, 0.0)),
                          ("hx", (0.0, 0.0, 1.0, 0.0)), ("hxy", (0.0, 0.0, 0.0, 1.0)),
                          ("P+S", (1.0, 1.0, 0.0, 0.0))):
            c1, c2 = _metric_ham_coeffs(*vec, P26A_SMOOTH3D_MASS)
            q2_c2 = 0.5 * (c2[2] + c2[3]) * p_perp2 + c2[4] * (pz ** 2) + c2[6]
            e_diag = float(np.sum(W_int * 0.25 * (0.5 * c2[0] * w0 + q2_c2 / (2.0 * w0))))
            if name in ("PP", "SS", "P+S"):
                h_qq = c1[2] * p_perp2 + c1[4] * (k1z * k2z) + c1[6]
                b0_sq = (0.5 * (c1[0] * np.sqrt(w1 * w2) - h_qq / np.sqrt(w1 * w2))) ** 2
            elif name == "hx":
                b0_sq = ((0.5 * c1[1] * (np.sqrt(w1 / w2) - np.sqrt(w2 / w1))) ** 2) * (0.5 * p_perp2)
            else:
                b0_sq = ((0.5 * (-2.0 * c1[5]) / np.sqrt(w1 * w2)) ** 2) * (0.125 * (p_perp2 ** 2))
            e_pair = -float(np.sum(W_int * 0.25 * b0_sq / (w1 + w2)))
            out[name] = e_diag + e_pair
        out["PS"] = out["P+S"] - out["PP"] - out["SS"]
        return out

    sm_0 = _eval_smooth_3d_gaussian(0.0)
    q_sm1, q_sm2 = 1.0e-3, 2.0e-3
    sm_1 = _eval_smooth_3d_gaussian(q_sm1)
    sm_2 = _eval_smooth_3d_gaussian(q_sm2)
    sm_dq1 = {ch: (sm_1[ch] - sm_0[ch]) / (q_sm1 ** 2) for ch in channels}
    sm_dq2 = {ch: (sm_2[ch] - sm_0[ch]) / (q_sm2 ** 2) for ch in channels}
    smooth_q2_conv_err = max(abs(sm_dq1[ch] - sm_dq2[ch]) / max(abs(sm_dq1[ch]), 1.0e-12) for ch in ("PS", "SS", "hx", "hxy"))
    smooth_q0_ratios = {ch: float(sm_0[ch] / sm_0["hxy"]) for ch in channels}
    smooth_q2_ratios = {ch: float(sm_dq1[ch] / sm_dq1["hxy"]) for ch in channels}
    # Projected scalar kernel ratio -PS/(2 SS) under the common spatial-scalar ansatz (not a sourced PPN slip!)
    smooth_proj_scalar_ratio = float(-0.5 * smooth_q2_ratios["PS"] / smooth_q2_ratios["SS"])

    return {
        "target_eh_euclidean": eh_eucl,
        "target_eh_lorentzian": eh_lor,
        "target_sqrtg_ratios": sqrtg_ratios,
        "covariant_pv_pass": {
            "q0_ratios": pv_q0_ratios,
            "q2_ratios": pv_q2_ratios,
            "q0_exact_sqrtg": pv_q0_exact_sqrtg,
            "q2_exact_tegr": pv_q2_exact_tegr,
            "gamma_ppn": float(pv_gamma_ppn),
            "hxy_q2_val": float(pv_q2_sym["hxy"]),
            "s4_pred_hxy": float(s4_pred_hxy),
            "pv_hxy_matches_analytic_log43": pv_hxy_matches_analytic_log43,
            "pv_vs_s4_rel_err": float(pv_vs_s4_rel_err),
            "sym_vs_quad2d_max_err": float(max_sym_vs_quad_err),
        },
        "pt2_vs_symplectic_mat_max_rel_err": float(pt2_vs_mat_max_rel),
        "fixed_3d_box_mustfail_k5": box_k5,
        "fixed_3d_box_mustfail_k6": box_k6,
        "smooth_3d_restframe_mustfail": {
            "q0_ratios": smooth_q0_ratios,
            "q2_ratios": smooth_q2_ratios,
            "q2_scaling_conv_err": float(smooth_q2_conv_err),
            "projected_scalar_ratio_broken": smooth_proj_scalar_ratio,
            "ps_over_hxy_wrong_sign": float(smooth_q2_ratios["PS"]),
            "hx_over_hxy_broken": float(smooth_q2_ratios["hx"]),
        },
    }


def _p26a_geo3_5d_kk_induced_gravity(s4_weights: Dict[str, Dict[str, float]]) -> Dict[str, Any]:
    """
    Part 3 of P26A:
    Evaluates induced gravity directly on OUR actual Probe 25 5D Geometry-3 slab
    (dual-Meissner photon SL tower + bilayer Dirac fermion tower), weighting
    every KK mode by its assumed smooth-envelope mode overlap P_{slab,n} and
    verifying BOTH grid convergence (N_sl = 320 vs 480) AND box-size
    independence (L_dom = 6.0 vs 9.0). Also computes the joint slab-thickness
    derivative d ln(M_Pl^2)/d ln(H_0) by varying (H_slab, H_0) jointly by +-1%,
    serializing base, fine, and wide H_+- sums for offline reconstruction.
    """
    w_maxwell = s4_weights["maxwell_2dof"]["G_weight"]
    w_proca = s4_weights["proca_3dof"]["G_weight"]
    w_dirac = s4_weights["dirac_4comp"]["G_weight"]

    def _eval_slab_sums(l_dom: float, n_sl: int, n_f: int, h_scale: float = 1.0) -> Dict[str, Any]:
        h_sl = P26A_GEO3_HSLAB * h_scale
        h0_s = P26A_GEO3_H0 * h_scale
        M2_ph, P_ph = _solve_geo3_photon_sl(l_dom, n_sl, h_slab=h_sl)
        m2_f, P_f = _solve_geo3_fermion_kk(l_dom, n_f, h0=h0_s, h_slab=h_sl)

        scan: Dict[str, Dict[str, float]] = {}
        for lam in P26A_GEO3_LAM_LIST:
            W_ph = _schwinger_W(M2_ph / (lam * lam))
            W_f = _schwinger_W(m2_f / (lam * lam))
            # Zero mode (n=0) is massless 4D Maxwell (weight -4); n>=1 are massive Proca (weight -3)
            c_ph = float(w_maxwell * P_ph[0] * W_ph[0] + w_proca * np.sum(P_ph[1:] * W_ph[1:]))
            c_f1 = float(w_dirac * np.sum(P_f * W_f))
            qed_1_1 = c_f1 + c_ph
            nf_crit = -c_ph / c_f1
            scan[f"Lam_{lam:.1f}"] = {
                "Lam": float(lam),
                "Lam_H0": float(lam * h0_s),
                "c_ph_slab": c_ph,
                "c_f1_slab": c_f1,
                "qed_1plus1_total": qed_1_1,
                "Nf_crit_attractive": float(nf_crit),
            }
        # First slab-localized excited photon & fermion masses (P_slab > 0.5)
        slab_ph_idx = [i for i in range(1, len(M2_ph)) if P_ph[i] > 0.5]
        slab_f_idx = [i for i in range(1, len(m2_f)) if P_f[i] > 0.5]
        M1_ph_slab = math.sqrt(float(M2_ph[slab_ph_idx[0]])) if slab_ph_idx else float("nan")
        m0_f_slab = math.sqrt(float(m2_f[0]))
        m1_f_slab = math.sqrt(float(m2_f[slab_f_idx[0]])) if slab_f_idx else float("nan")
        return {
            "M1_ph_slab": float(M1_ph_slab),
            "m0_f_slab": float(m0_f_slab),
            "m1_f_slab": float(m1_f_slab),
            "P_slab_ph0": float(P_ph[0]),
            "P_slab_f0": float(P_f[0]),
            "scan": scan,
        }

    base = _eval_slab_sums(P26A_GEO3_LDOM_BASE, P26A_GEO3_NSL_BASE, P26A_GEO3_NF_BASE, h_scale=1.0)
    fine_grid = _eval_slab_sums(P26A_GEO3_LDOM_BASE, P26A_GEO3_NSL_FINE, P26A_GEO3_NF_FINE, h_scale=1.0)
    n_sl_wide = int(P26A_GEO3_NSL_BASE * 1.5)
    n_f_wide = int(P26A_GEO3_NF_BASE * 1.5) | 1
    wide_box = _eval_slab_sums(P26A_GEO3_LDOM_WIDE, n_sl_wide, n_f_wide, h_scale=1.0)

    ref_key = f"Lam_{P26A_GEO3_LAM_REF:.1f}"
    grid_conv_rel = max(
        abs(base["scan"][ref_key]["c_ph_slab"] - fine_grid["scan"][ref_key]["c_ph_slab"]) / abs(base["scan"][ref_key]["c_ph_slab"]),
        abs(base["scan"][ref_key]["c_f1_slab"] - fine_grid["scan"][ref_key]["c_f1_slab"]) / abs(base["scan"][ref_key]["c_f1_slab"]),
    )
    box_conv_rel = max(
        abs(base["scan"][ref_key]["c_ph_slab"] - wide_box["scan"][ref_key]["c_ph_slab"]) / abs(base["scan"][ref_key]["c_ph_slab"]),
        abs(base["scan"][ref_key]["c_f1_slab"] - wide_box["scan"][ref_key]["c_f1_slab"]) / abs(base["scan"][ref_key]["c_f1_slab"]),
    )

    # Joint slab-thickness derivative d ln(M_Pl^2)/d ln(H) at Lam_ref = 4.0 for Nf = 4
    # (positive one-loop Einstein coefficient), verified across BOTH grid refinement
    # (base vs fine) AND box-size refinement (L=6 vs L=9)!
    dh_rel = 0.01
    nf_test = 4

    def _thickness_derivs(l_d: float, n_s: int, n_f: int, c0_entry: Dict[str, float]) -> Tuple[float, float, Dict[str, float], Dict[str, float]]:
        p_h = _eval_slab_sums(l_d, n_s, n_f, h_scale=1.0 + dh_rel)["scan"][ref_key]
        m_h = _eval_slab_sums(l_d, n_s, n_f, h_scale=1.0 - dh_rel)["scan"][ref_key]
        c0_4 = c0_entry["c_ph_slab"] + nf_test * c0_entry["c_f1_slab"]
        cp_4 = p_h["c_ph_slab"] + nf_test * p_h["c_f1_slab"]
        cm_4 = m_h["c_ph_slab"] + nf_test * m_h["c_f1_slab"]
        if not (c0_4 > 0.0 and cp_4 > 0.0 and cm_4 > 0.0 and c0_entry["c_ph_slab"] != 0.0):
            raise ValueError("Non-positive Nf=4 induced-Einstein denominator or zero photon sum in thickness derivative.")
        d_mpl2 = float((cp_4 - cm_4) / (2.0 * dh_rel * c0_4))
        d_cph = float((p_h["c_ph_slab"] - m_h["c_ph_slab"]) / (2.0 * dh_rel * c0_entry["c_ph_slab"]))
        return d_mpl2, d_cph, p_h, m_h

    dln_mpl2_dln_h, dln_cph_dln_h, base_p_h, base_m_h = _thickness_derivs(
        P26A_GEO3_LDOM_BASE, P26A_GEO3_NSL_BASE, P26A_GEO3_NF_BASE, base["scan"][ref_key]
    )
    dln_mpl2_fine, _, fine_p_h, fine_m_h = _thickness_derivs(
        P26A_GEO3_LDOM_BASE, P26A_GEO3_NSL_FINE, P26A_GEO3_NF_FINE, fine_grid["scan"][ref_key]
    )
    dln_mpl2_wide, _, wide_p_h, wide_m_h = _thickness_derivs(
        P26A_GEO3_LDOM_WIDE, n_sl_wide, n_f_wide, wide_box["scan"][ref_key]
    )
    deriv_grid_conv_rel = abs(dln_mpl2_dln_h - dln_mpl2_fine) / abs(dln_mpl2_dln_h)
    deriv_box_conv_rel = abs(dln_mpl2_dln_h - dln_mpl2_wide) / abs(dln_mpl2_dln_h)
    min_kh_over_mpl2 = float((dln_mpl2_dln_h ** 2) / 1.0e-16)

    return {
        "M1_ph_slab": base["M1_ph_slab"],
        "m0_f_slab": base["m0_f_slab"],
        "m1_f_slab": base["m1_f_slab"],
        "P_slab_ph0": base["P_slab_ph0"],
        "P_slab_f0": base["P_slab_f0"],
        "scan": base["scan"],
        "ref_key": ref_key,
        "ref_c_ph_slab": base["scan"][ref_key]["c_ph_slab"],
        "ref_c_f1_slab": base["scan"][ref_key]["c_f1_slab"],
        "ref_qed_1plus1": base["scan"][ref_key]["qed_1plus1_total"],
        "ref_Nf_crit": base["scan"][ref_key]["Nf_crit_attractive"],
        "fine_grid_c_ph_slab": fine_grid["scan"][ref_key]["c_ph_slab"],
        "fine_grid_c_f1_slab": fine_grid["scan"][ref_key]["c_f1_slab"],
        "wide_box_c_ph_slab": wide_box["scan"][ref_key]["c_ph_slab"],
        "wide_box_c_f1_slab": wide_box["scan"][ref_key]["c_f1_slab"],
        "base_h_plus_c_ph": float(base_p_h["c_ph_slab"]),
        "base_h_minus_c_ph": float(base_m_h["c_ph_slab"]),
        "base_h_plus_c_f1": float(base_p_h["c_f1_slab"]),
        "base_h_minus_c_f1": float(base_m_h["c_f1_slab"]),
        "fine_h_plus_c_ph": float(fine_p_h["c_ph_slab"]),
        "fine_h_minus_c_ph": float(fine_m_h["c_ph_slab"]),
        "fine_h_plus_c_f1": float(fine_p_h["c_f1_slab"]),
        "fine_h_minus_c_f1": float(fine_m_h["c_f1_slab"]),
        "wide_h_plus_c_ph": float(wide_p_h["c_ph_slab"]),
        "wide_h_minus_c_ph": float(wide_m_h["c_ph_slab"]),
        "wide_h_plus_c_f1": float(wide_p_h["c_f1_slab"]),
        "wide_h_minus_c_f1": float(wide_m_h["c_f1_slab"]),
        "grid_conv_rel": float(grid_conv_rel),
        "box_conv_rel": float(box_conv_rel),
        "slab_backreaction_nf4_dln_mpl2_dln_h": dln_mpl2_dln_h,
        "slab_backreaction_nf4_fine": dln_mpl2_fine,
        "slab_backreaction_nf4_wide": dln_mpl2_wide,
        "slab_backreaction_grid_conv_rel": float(deriv_grid_conv_rel),
        "slab_backreaction_box_conv_rel": float(deriv_box_conv_rel),
        "slab_backreaction_dln_cph_dln_h": dln_cph_dln_h,
        "min_kh_over_mpl2_for_alpha_w_1e16": min_kh_over_mpl2,
    }


def _check_p26a(a: Dict[str, Any]) -> bool:
    if not isinstance(a, dict):
        return False
    s4 = a.get("s4_heat_kernel")
    co = a.get("cutoff_comparison")
    g3 = a.get("geo3_5d_kk_induced")
    if not (isinstance(s4, dict) and isinstance(co, dict) and isinstance(g3, dict)):
        return False

    spw = s4.get("species_weights", {})
    if not isinstance(spw, dict) or set(spw.keys()) != {
        "scalar_minimal", "scalar_conformal", "dirac_4comp", "proca_3dof", "maxwell_2dof"
    }:
        return False
    max_tau_chk = 0.0
    for nm, tgt_a0, sign_f, tgt_w in (
        ("scalar_minimal", 1.0, +6.0, 1.0),
        ("scalar_conformal", 1.0, +6.0, 0.0),
        ("dirac_4comp", 4.0, -6.0, 2.0),
        ("proca_3dof", 3.0, +6.0, -3.0),
        ("maxwell_2dof", 2.0, +6.0, -4.0),
    ):
        ent = spw.get(nm)
        if not isinstance(ent, dict):
            return False
        if not (_in_range(ent.get("a0"), tgt_a0 - 1.0e-5, tgt_a0 + 1.0e-5)
                and _in_range(ent.get("a1_over_R"), (tgt_w / sign_f) - 1.0e-4, (tgt_w / sign_f) + 1.0e-4)
                and _in_range(ent.get("G_weight"), tgt_w - 1.0e-4, tgt_w + 1.0e-4)
                and abs(float(ent["G_weight"]) - sign_f * float(ent["a1_over_R"])) < 1.0e-12
                and _in_range(ent.get("tau_grid_conv_err"), 0.0, 1.0e-5)):
            return False
        max_tau_chk = max(max_tau_chk, float(ent["tau_grid_conv_err"]))
    if not (_is_bool(s4.get("s4_ricci_exact"), True)
            and _is_bool(s4.get("s4_gegenbauer_eigs_exact"), True)
            and _in_range(s4.get("max_tau_conv_err"), 0.0, 1.0e-5)
            and abs(float(s4["max_tau_conv_err"]) - max_tau_chk) < 1.0e-12):
        return False

    pv = co.get("covariant_pv_pass")
    b5 = co.get("fixed_3d_box_mustfail_k5")
    b6 = co.get("fixed_3d_box_mustfail_k6")
    sm = co.get("smooth_3d_restframe_mustfail")
    if not (isinstance(pv, dict) and isinstance(b5, dict) and isinstance(b6, dict) and isinstance(sm, dict)):
        return False

    te = co.get("target_eh_euclidean", {})
    tl = co.get("target_eh_lorentzian", {})
    ts = co.get("target_sqrtg_ratios", {})
    if not (isinstance(te, dict) and isinstance(tl, dict) and isinstance(ts, dict)):
        return False
    for ch, val in (("PP", 0.0), ("PS", 8.0), ("SS", -4.0), ("hx", 1.0), ("hxy", 1.0)):
        if not _in_range(te.get(ch), val - 1.0e-12, val + 1.0e-12):
            return False
    for ch, val in (("PP", 0.0), ("PS", 8.0), ("SS", -4.0), ("hx", -1.0), ("hxy", 1.0)):
        if not _in_range(tl.get(ch), val - 1.0e-12, val + 1.0e-12):
            return False
    for ch, val in (("PP", 1.0), ("PS", 6.0), ("SS", -3.0), ("hx", 1.0), ("hxy", 1.0)):
        if not _in_range(ts.get(ch), val - 1.0e-12, val + 1.0e-12):
            return False

    pv_q0 = pv.get("q0_ratios", {})
    pv_q2 = pv.get("q2_ratios", {})
    if not (isinstance(pv_q0, dict) and isinstance(pv_q2, dict)):
        return False
    for ch, val in (("PP", 1.0), ("PS", 6.0), ("SS", -3.0), ("hx", 1.0), ("hxy", 1.0)):
        if not _in_range(pv_q0.get(ch), val - 1.0e-12, val + 1.0e-12):
            return False
    for ch, val in (("PP", 0.0), ("PS", 8.0), ("SS", -4.0), ("hx", 1.0), ("hxy", 1.0)):
        if not _in_range(pv_q2.get(ch), val - 1.0e-12, val + 1.0e-12):
            return False
    hxy_analytic_exp = math.log(4.0 / 3.0) / (256.0 * math.pi ** 2)
    pv_lam2_exp = sum(c * m2 * math.log(m2) for c, m2 in zip(P26A_PV_COEFFS[1:], P26A_PV_MASSES_SQ[1:]))
    s4_pred_exp = 0.25 * (float(spw["scalar_minimal"]["G_weight"]) / (192.0 * math.pi ** 2)) * pv_lam2_exp
    hxy_tol = 1.0e-12 * abs(hxy_analytic_exp)
    s4_tol = 1.0e-12 * abs(s4_pred_exp)
    if not (_is_bool(pv.get("q0_exact_sqrtg"), True)
            and _is_bool(pv.get("q2_exact_tegr"), True)
            and _is_bool(pv.get("pv_hxy_matches_analytic_log43"), True)
            and _in_range(pv.get("gamma_ppn"), 1.0 - 1.0e-12, 1.0 + 1.0e-12)
            and _in_range(pv.get("hxy_q2_val"), hxy_analytic_exp - hxy_tol, hxy_analytic_exp + hxy_tol)
            and _in_range(pv.get("s4_pred_hxy"), s4_pred_exp - s4_tol, s4_pred_exp + s4_tol)
            and _in_range(pv.get("pv_vs_s4_rel_err"), 0.0, 1.0e-5)
            and abs(float(pv["pv_vs_s4_rel_err"]) - abs(float(pv["hxy_q2_val"]) - float(pv["s4_pred_hxy"])) / abs(float(pv["s4_pred_hxy"]))) < 1.0e-12
            and _in_range(pv.get("sym_vs_quad2d_max_err"), 0.0, 1.0e-9)):
        return False

    if not _in_range(co.get("pt2_vs_symplectic_mat_max_rel_err"), 0.0, 1.0e-5):
        return False
    for b_box, exp_k in ((b5, P26A_BOX_KMAX_BASE), (b6, P26A_BOX_KMAX_FINE)):
        dq1_r = b_box.get("dq1_ratios_over_hxy")
        if not (type(b_box.get("kmax")) is int and b_box["kmax"] == exp_k and isinstance(dq1_r, dict)):
            return False
        if not (_in_range(b_box.get("w_vac_measured"), 0.30, 1.0 / 3.0)
                and float(b_box["w_vac_measured"]) < 1.0 / 3.0
                and _in_range(b_box.get("q0_hx_over_hxy"), 1.50, 2.00)
                and _in_range(b_box.get("wrapped_box_ss_q2_over_q1"), 1.80, 2.30)
                and _in_range(b_box.get("hx_over_hxy_q1"), -1.50, -1.15)
                and _in_range(dq1_r.get("PP"), -500.0, -20.0)
                and _in_range(dq1_r.get("PS"), -1500.0, -100.0)
                and _in_range(dq1_r.get("SS"), 100.0, 2000.0)
                and _in_range(dq1_r.get("hx"), -1.50, -1.15)
                and _in_range(dq1_r.get("hxy"), 1.0 - 1.0e-12, 1.0 + 1.0e-12)
                and abs(float(dq1_r["hx"]) - float(b_box["hx_over_hxy_q1"])) < 1.0e-12):
            return False

    sm_q0 = sm.get("q0_ratios", {})
    sm_q2 = sm.get("q2_ratios", {})
    if not (isinstance(sm_q0, dict) and isinstance(sm_q2, dict)):
        return False
    if not (_in_range(sm.get("q2_scaling_conv_err"), 0.0, 1.0e-4)
            and _in_range(sm_q0.get("PP"), -1.85, -1.50)
            and _in_range(sm_q0.get("PS"), 3.10, 3.60)
            and _in_range(sm_q0.get("SS"), 4.70, 5.30)
            and _in_range(sm_q0.get("hx"), 1.50, 1.85)
            and _in_range(sm_q0.get("hxy"), 1.0 - 1.0e-12, 1.0 + 1.0e-12)
            and _in_range(sm_q2.get("PP"), -0.05, 0.05)
            and _in_range(sm_q2.get("PS"), -60.0, -15.0)
            and _in_range(sm_q2.get("SS"), 15.0, 60.0)
            and _in_range(sm_q2.get("hx"), -0.95, -0.75)
            and _in_range(sm_q2.get("hxy"), 1.0 - 1.0e-12, 1.0 + 1.0e-12)
            and _in_range(sm.get("ps_over_hxy_wrong_sign"), -60.0, -15.0)
            and _in_range(sm.get("projected_scalar_ratio_broken"), 0.40, 0.65)
            and _in_range(sm.get("hx_over_hxy_broken"), -0.95, -0.75)
            and abs(float(sm["ps_over_hxy_wrong_sign"]) - float(sm_q2["PS"])) < 1.0e-12
            and abs(float(sm["hx_over_hxy_broken"]) - float(sm_q2["hx"])) < 1.0e-12
            and abs(float(sm["projected_scalar_ratio_broken"]) - (-0.5 * float(sm_q2["PS"]) / float(sm_q2["SS"]))) < 1.0e-12):
        return False

    scan = g3.get("scan")
    ref_k = f"Lam_{P26A_GEO3_LAM_REF:.1f}"
    expected_scan_keys = {f"Lam_{lam_v:.1f}" for lam_v in P26A_GEO3_LAM_LIST}
    if not (isinstance(scan, dict) and set(scan.keys()) == expected_scan_keys and g3.get("ref_key") == ref_k):
        return False
    if not (_in_range(g3.get("M1_ph_slab"), 0.80, 1.30)
            and _in_range(g3.get("m0_f_slab"), 0.005, 0.15)
            and _in_range(g3.get("m1_f_slab"), 2.20, 3.60)
            and _in_range(g3.get("P_slab_ph0"), 0.90, 1.0 + 1.0e-12)
            and _in_range(g3.get("P_slab_f0"), 0.90, 1.0 + 1.0e-12)):
        return False
    w_maxwell_s4 = float(spw["maxwell_2dof"]["G_weight"])
    w_dirac_s4 = float(spw["dirac_4comp"]["G_weight"])
    p_ph0_val = float(g3["P_slab_ph0"])
    p_f0_val = float(g3["P_slab_f0"])
    m0_f_val = float(g3["m0_f_slab"])
    prev_cph_scan: float | None = None
    prev_cf1_scan: float | None = None
    for lam_v in P26A_GEO3_LAM_LIST:
        lk = f"Lam_{lam_v:.1f}"
        sc_e = scan.get(lk)
        if not isinstance(sc_e, dict):
            return False
        if not (_in_range(sc_e.get("Lam"), lam_v - 1.0e-12, lam_v + 1.0e-12)
                and _in_range(sc_e.get("Lam_H0"), lam_v * P26A_GEO3_H0 - 1.0e-12, lam_v * P26A_GEO3_H0 + 1.0e-12)
                and _in_range(sc_e.get("c_ph_slab"), -60.0, -3.5)
                and _in_range(sc_e.get("c_f1_slab"), 1.5, 30.0)
                and _in_range(sc_e.get("qed_1plus1_total"), -50.0, -0.5)
                and _in_range(sc_e.get("Nf_crit_attractive"), 1.5, 10.0)
                and abs(float(sc_e["qed_1plus1_total"]) - (float(sc_e["c_ph_slab"]) + float(sc_e["c_f1_slab"]))) < 1.0e-12
                and abs(float(sc_e["Nf_crit_attractive"]) - (-float(sc_e["c_ph_slab"]) / float(sc_e["c_f1_slab"]))) < 1.0e-12):
            return False
        # Zero-mode lower bounds (all excited modes have same sign and positive overlap!)
        cur_cph = float(sc_e["c_ph_slab"])
        cur_cf1 = float(sc_e["c_f1_slab"])
        c_ph_z0_bound = w_maxwell_s4 * p_ph0_val
        c_f1_z0_bound = w_dirac_s4 * p_f0_val * float(_schwinger_W(np.array([(m0_f_val / lam_v) ** 2]))[0])
        if not (cur_cph <= c_ph_z0_bound + 1.0e-12 and cur_cf1 >= c_f1_z0_bound - 1.0e-12):
            return False
        # Positive mode overlaps and W'(x) = -E_1(x) < 0 require |c_ph| and c_f1 to strictly increase with Lam!
        if prev_cph_scan is not None and prev_cf1_scan is not None:
            if not (cur_cph < prev_cph_scan and cur_cf1 > prev_cf1_scan):
                return False
        prev_cph_scan = cur_cph
        prev_cf1_scan = cur_cf1
    ref_e = scan[ref_k]
    if not (_is_finite_real(g3.get("ref_c_ph_slab"))
            and _is_finite_real(g3.get("ref_c_f1_slab"))
            and _is_finite_real(g3.get("ref_qed_1plus1"))
            and _is_finite_real(g3.get("ref_Nf_crit"))
            and abs(float(g3["ref_c_ph_slab"]) - float(ref_e["c_ph_slab"])) < 1.0e-12
            and abs(float(g3["ref_c_f1_slab"]) - float(ref_e["c_f1_slab"])) < 1.0e-12
            and abs(float(g3["ref_qed_1plus1"]) - float(ref_e["qed_1plus1_total"])) < 1.0e-12
            and abs(float(g3["ref_Nf_crit"]) - float(ref_e["Nf_crit_attractive"])) < 1.0e-12
            and _in_range(g3.get("fine_grid_c_ph_slab"), -40.0, -5.0)
            and _in_range(g3.get("fine_grid_c_f1_slab"), 1.5, 20.0)
            and _in_range(g3.get("wide_box_c_ph_slab"), -40.0, -5.0)
            and _in_range(g3.get("wide_box_c_f1_slab"), 1.5, 20.0)
            and _in_range(g3.get("base_h_plus_c_ph"), -40.0, -5.0)
            and _in_range(g3.get("base_h_minus_c_ph"), -40.0, -5.0)
            and _in_range(g3.get("base_h_plus_c_f1"), 1.5, 20.0)
            and _in_range(g3.get("base_h_minus_c_f1"), 1.5, 20.0)
            and _in_range(g3.get("fine_h_plus_c_ph"), -40.0, -5.0)
            and _in_range(g3.get("fine_h_minus_c_ph"), -40.0, -5.0)
            and _in_range(g3.get("fine_h_plus_c_f1"), 1.5, 20.0)
            and _in_range(g3.get("fine_h_minus_c_f1"), 1.5, 20.0)
            and _in_range(g3.get("wide_h_plus_c_ph"), -40.0, -5.0)
            and _in_range(g3.get("wide_h_minus_c_ph"), -40.0, -5.0)
            and _in_range(g3.get("wide_h_plus_c_f1"), 1.5, 20.0)
            and _in_range(g3.get("wide_h_minus_c_f1"), 1.5, 20.0)
            and _in_range(g3.get("grid_conv_rel"), 0.0, 5.0e-3)
            and float(g3["grid_conv_rel"]) > 1.0e-8
            and _in_range(g3.get("box_conv_rel"), 0.0, 5.0e-3)
            and float(g3["box_conv_rel"]) > 1.0e-8
            and abs(float(g3["grid_conv_rel"]) - max(
                abs(float(g3["ref_c_ph_slab"]) - float(g3["fine_grid_c_ph_slab"])) / abs(float(g3["ref_c_ph_slab"])),
                abs(float(g3["ref_c_f1_slab"]) - float(g3["fine_grid_c_f1_slab"])) / abs(float(g3["ref_c_f1_slab"])),
            )) < 1.0e-12
            and abs(float(g3["box_conv_rel"]) - max(
                abs(float(g3["ref_c_ph_slab"]) - float(g3["wide_box_c_ph_slab"])) / abs(float(g3["ref_c_ph_slab"])),
                abs(float(g3["ref_c_f1_slab"]) - float(g3["wide_box_c_f1_slab"])) / abs(float(g3["ref_c_f1_slab"])),
            )) < 1.0e-12
            and _in_range(g3.get("slab_backreaction_nf4_dln_mpl2_dln_h"), 0.10, 5.0)
            and _in_range(g3.get("slab_backreaction_nf4_fine"), 0.10, 5.0)
            and _in_range(g3.get("slab_backreaction_nf4_wide"), 0.10, 5.0)
            and _in_range(g3.get("slab_backreaction_grid_conv_rel"), 0.0, 2.0e-2)
            and float(g3["slab_backreaction_grid_conv_rel"]) > 1.0e-8
            and _in_range(g3.get("slab_backreaction_box_conv_rel"), 0.0, 2.0e-2)
            and float(g3["slab_backreaction_box_conv_rel"]) > 1.0e-8
            and _in_range(g3.get("slab_backreaction_dln_cph_dln_h"), 0.10, 5.0)):
        return False
    # Enforce strictly positive Nf=4 induced-Einstein denominators across base, fine, wide, and H_+- endpoints!
    c0_nf4_base = float(g3["ref_c_ph_slab"]) + 4.0 * float(g3["ref_c_f1_slab"])
    c0_nf4_fine = float(g3["fine_grid_c_ph_slab"]) + 4.0 * float(g3["fine_grid_c_f1_slab"])
    c0_nf4_wide = float(g3["wide_box_c_ph_slab"]) + 4.0 * float(g3["wide_box_c_f1_slab"])
    bp_nf4 = float(g3["base_h_plus_c_ph"]) + 4.0 * float(g3["base_h_plus_c_f1"])
    bm_nf4 = float(g3["base_h_minus_c_ph"]) + 4.0 * float(g3["base_h_minus_c_f1"])
    fp_nf4 = float(g3["fine_h_plus_c_ph"]) + 4.0 * float(g3["fine_h_plus_c_f1"])
    fm_nf4 = float(g3["fine_h_minus_c_ph"]) + 4.0 * float(g3["fine_h_minus_c_f1"])
    wp_nf4 = float(g3["wide_h_plus_c_ph"]) + 4.0 * float(g3["wide_h_plus_c_f1"])
    wm_nf4 = float(g3["wide_h_minus_c_ph"]) + 4.0 * float(g3["wide_h_minus_c_f1"])
    if not all(v > 0.0 for v in (c0_nf4_base, c0_nf4_fine, c0_nf4_wide, bp_nf4, bm_nf4, fp_nf4, fm_nf4, wp_nf4, wm_nf4)):
        return False
    if not (abs(float(g3["slab_backreaction_nf4_dln_mpl2_dln_h"]) - (bp_nf4 - bm_nf4) / (0.02 * c0_nf4_base)) < 1.0e-12
            and abs(float(g3["slab_backreaction_nf4_fine"]) - (fp_nf4 - fm_nf4) / (0.02 * c0_nf4_fine)) < 1.0e-12
            and abs(float(g3["slab_backreaction_nf4_wide"]) - (wp_nf4 - wm_nf4) / (0.02 * c0_nf4_wide)) < 1.0e-12
            and abs(float(g3["slab_backreaction_dln_cph_dln_h"]) - (float(g3["base_h_plus_c_ph"]) - float(g3["base_h_minus_c_ph"])) / (0.02 * float(g3["ref_c_ph_slab"]))) < 1.0e-12
            and abs(float(g3["slab_backreaction_grid_conv_rel"]) - abs(float(g3["slab_backreaction_nf4_dln_mpl2_dln_h"]) - float(g3["slab_backreaction_nf4_fine"])) / abs(float(g3["slab_backreaction_nf4_dln_mpl2_dln_h"]))) < 1.0e-12
            and abs(float(g3["slab_backreaction_box_conv_rel"]) - abs(float(g3["slab_backreaction_nf4_dln_mpl2_dln_h"]) - float(g3["slab_backreaction_nf4_wide"])) / abs(float(g3["slab_backreaction_nf4_dln_mpl2_dln_h"]))) < 1.0e-12
            and _in_range(g3.get("min_kh_over_mpl2_for_alpha_w_1e16"), 1.0e14, 1.0e20)
            and abs(float(g3["min_kh_over_mpl2_for_alpha_w_1e16"]) - (float(g3["slab_backreaction_nf4_dln_mpl2_dln_h"]) ** 2) / 1.0e-16) / abs(float(g3["min_kh_over_mpl2_for_alpha_w_1e16"])) < 1.0e-12):
        return False
    return True


def run_p26a() -> Dict[str, Any]:
    s4 = _p26a_s4_sympy_and_heat_kernel()
    co = _p26a_covariant_pv_vs_fixed_3d_cutoffs(s4["species_weights"]["scalar_minimal"]["G_weight"])
    g3 = _p26a_geo3_5d_kk_induced_gravity(s4["species_weights"])
    res: Dict[str, Any] = {
        "s4_heat_kernel": s4,
        "cutoff_comparison": co,
        "geo3_5d_kk_induced": g3,
        "passed": False,
    }
    res["passed"] = _check_p26a(res)
    return res


# =============================================================================
# MODULE P26B: CANDIDATE 1B — DIRECT 4D-GRAIN HARDWARE, CARTAN-PALATINI & LATTICE
# =============================================================================

def _p26b_cosserat_vs_cartan_palatini() -> Dict[str, Any]:
    """
    Part 1 & 2 of P26B:
    1. Generic Lorentz-contracted 3-parameter torsion quadratic form L(c1,c2,c3):
       proves local Lorentz boost invariance (k_BB = 0) and k_PP = 0 uniquely
       lock the nonzero TEGR ray (c2 = 2 c1, c3 = -4 c1); non-TEGR controls:
       (a) c1 = c2 = c3 = +1 (Lorentz-contracted) breaks BOTH boost invariance
           (k_BB = -2) and static scalar ratio (gamma = 1/5);
       (b) c1 = 1/4, c2 = 1/2, c3 = +1 keeps k_BB = 0 on this boost while
           breaking the static scalar ratio (gamma = 1/3 != 1).
    2. First-order Cartan-Palatini SO(3,1) action S_CP[e, omega, psi]
       (conditional on an assumed SO(3,1) link connection):
       - Verified on a concrete curved non-diagonal metric/coframe: exact
         identity e_a^mu e_b^nu R_{mu nu}^{ab}(omega_LC(e)) == R_metric(g) and
         full curved vector/spinor compatibility nabla_mu(e_b^nu gamma^b) == 0.
       - Keeps ALL 24 metric-compatible contorsion components K_c^{ab} free in
         a local orthonormal frame, solving all 24 algebraic EL equations directly:
           * Vacuum (J_5 = 0) -> K_c^{ab} == 0 (24/24 exact, locking xi = 1).
           * Dirac matter (J_5 != 0) -> exact Einstein-Cartan 4-fermion contact
             term L_EC = -(3/16)(8 pi G) eta_{ab} J_5^a J_5^b.
    3. Kill Wall 1B-3: Builds the 18x18 kinetic Hessian of naive SO(3,1)
       Yang-Mills / Wilson-plaquette link inertia -(alpha_R/4) R_{mu nu ab} R^{mu nu ab},
       proving exact indefinite signature (9+, 9-) -> ghost for every alpha_R != 0!
    """
    eta = sp.diag(-1, 1, 1, 1)

    # --- 1. Generic 3-parameter torsion L(c1,c2,c3) on static (Phi, Psi) + local Lorentz boost beta(z) ---
    c1, c2, c3 = sp.symbols("c1 c2 c3", real=True)
    z_s = sp.Symbol("z", real=True)
    Phi_f = sp.Function("Phi")(z_s)
    Psi_f = sp.Function("Psi")(z_s)
    bet_f = sp.Function("bet")(z_s)
    ep = sp.Symbol("ep")
    # Linearized coframe e^a_mu = delta^a_mu + ep * a^a_mu:
    # Phi -> a^0_0 = Phi; Psi -> a^i_j = -Psi delta^i_j; local Lorentz boost (0,1) -> a^0_1 = bet, a^1_0 = bet!
    e_lin = sp.Matrix([
        [1 + ep * Phi_f, ep * bet_f, 0, 0],
        [ep * bet_f, 1 - ep * Psi_f, 0, 0],
        [0, 0, 1 - ep * Psi_f, 0],
        [0, 0, 0, 1 - ep * Psi_f],
    ])
    coords_z = [sp.Symbol("t"), sp.Symbol("x"), sp.Symbol("y"), z_s]
    # Torsion T^a_{mu nu} = d_mu e^a_nu - d_nu e^a_mu (linearized -> indices lowered with eta)
    T_abc = {}
    for a in range(4):
        for mu in range(4):
            for nu in range(4):
                T_abc[(a, mu, nu)] = sp.diff(e_lin[a, nu], coords_z[mu]) - sp.diff(e_lin[a, mu], coords_z[nu])
    # Contract I1 = T_{abc} T^{abc}, I2 = T_{abc} T^{bac}, I3 = T^a{}_{ac} T_b{}^{bc}
    I1 = sp.S(0)
    I2 = sp.S(0)
    for a in range(4):
        for b in range(4):
            for c in range(4):
                t_abc = eta[a, a] * T_abc[(a, b, c)]
                t_up_abc = eta[b, b] * eta[c, c] * T_abc[(a, b, c)]
                t_up_bac = eta[a, a] * eta[c, c] * T_abc[(b, a, c)]
                I1 += t_abc * t_up_abc
                I2 += t_abc * t_up_bac
    v_tr = [sp.S(0)] * 4
    for c in range(4):
        acc = sp.S(0)
        for a in range(4):
            acc += T_abc[(a, a, c)]
        v_tr[c] = acc
    I3 = sum(eta[c, c] * v_tr[c] * v_tr[c] for c in range(4))
    L_tele = sp.expand(sp.series(c1 * I1 + c2 * I2 + c3 * I3, ep, 0, 3).removeO().coeff(ep, 2))
    # Extract coefficients of (Phi')^2, Phi'*Psi', (Psi')^2, (bet')^2!
    dP = sp.diff(Phi_f, z_s)
    dS = sp.diff(Psi_f, z_s)
    dB = sp.diff(bet_f, z_s)
    k_PP = sp.simplify(L_tele.coeff(dP, 2))
    k_PS = sp.simplify(L_tele.coeff(dP).coeff(dS))
    k_SS = sp.simplify(L_tele.coeff(dS, 2))
    k_BB = sp.simplify(L_tele.coeff(dB, 2))
    # Solve for (c1, c2, c3) requiring local Lorentz invariance (k_BB = 0), k_PP = 0, and k_PS/k_SS = -2 (in this +T convention, k_PS = +4, k_SS = -2 at c1 = 1/4)!
    # Wait: normalize by overall scale (fixing c1 = 1/4) -> solve k_BB = 0, k_PP = 0, k_SS/k_PS = -1/2!
    sol_tegr = sp.solve([k_BB, k_PP, 2 * k_SS + k_PS], [c2, c3])
    tegr_unique_lock = bool(
        sp.simplify(sol_tegr[c2] - 2 * c1) == 0 and sp.simplify(sol_tegr[c3] + 4 * c1) == 0
    )
    # Evaluate Lorentz-contracted non-TEGR MUST-FAIL controls:
    # (a) Generic equal-coefficient Lorentz torsion (c1=1, c2=1, c3=1): breaks BOTH k_BB != 0 and k_PP != 0!
    c111_kBB = float(k_BB.subs({c1: 1, c2: 1, c3: 1}))
    c111_kPP = float(k_PP.subs({c1: 1, c2: 1, c3: 1}))
    c111_gamma_ppn = float((-k_PS / (2 * k_SS)).subs({c1: 1, c2: 1, c3: 1}))
    # (b) Type-2 c3 = +1 (c1=1/4, c2=1/2, c3=+1): keeps k_BB=0 on this boost while failing static scalar ratio (gamma=1/3)!
    c3pos_gamma_ppn = float((-k_PS / (2 * k_SS)).subs({c1: sp.Rational(1, 4), c2: sp.Rational(1, 2), c3: 1}))
    tegr_gamma_ppn = float((-k_PS / (2 * k_SS)).subs({c1: sp.Rational(1, 4), c2: sp.Rational(1, 2), c3: -1}))
    tegr_kBB = float(k_BB.subs({c1: sp.Rational(1, 4), c2: sp.Rational(1, 2), c3: -1}))

    # --- 2. Curved non-diagonal coframe identity R_Cartan(omega_LC(e)) == R_metric(g) ---
    r_c = sp.Symbol("r_c", positive=True)
    # Non-diagonal curved metric via triangular coframe e^0 = A(r) dt, e^1 = B(r) dr + s(r) dt, e^2 = r dy, e^3 = r dz
    A_r = 1 + sp.Rational(1, 5) * r_c ** 2
    B_r = 1 + sp.Rational(1, 7) * r_c ** 2
    s_r = sp.Rational(1, 11) * r_c
    e_curv = sp.Matrix([
        [A_r, 0, 0, 0],
        [s_r, B_r, 0, 0],
        [0, 0, 1 + sp.Rational(1, 9) * r_c ** 2, 0],
        [0, 0, 0, 1 + sp.Rational(1, 13) * r_c ** 2],
    ])
    e_inv = e_curv.inv()
    g_curv = sp.simplify(e_curv.T * eta * e_curv)
    g_curv_inv = sp.simplify(g_curv.inv())
    coords_r = [sp.Symbol("t_c"), r_c, sp.Symbol("y_c"), sp.Symbol("z_c")]
    # Christoffel from g_curv
    Gam_c = [[[sp.S(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for mu in range(4):
        for i in range(4):
            for j in range(4):
                acc = sp.S(0)
                for lam in range(4):
                    dg = sp.diff(g_curv[lam, i], coords_r[j]) + sp.diff(g_curv[lam, j], coords_r[i]) - sp.diff(g_curv[i, j], coords_r[lam])
                    if dg != 0:
                        acc += sp.Rational(1, 2) * g_curv_inv[mu, lam] * dg
                Gam_c[mu][i][j] = sp.simplify(acc)
    R_metric = sp.S(0)
    for i in range(4):
        for j in range(4):
            if g_curv_inv[i, j] == 0:
                continue
            Rab = sp.S(0)
            for k in range(4):
                Rab += sp.diff(Gam_c[k][i][j], coords_r[k]) - sp.diff(Gam_c[k][i][k], coords_r[j])
                for m_idx in range(4):
                    Rab += Gam_c[k][k][m_idx] * Gam_c[m_idx][i][j] - Gam_c[k][j][m_idx] * Gam_c[m_idx][i][k]
            R_metric += g_curv_inv[i, j] * Rab
    R_metric = sp.simplify(R_metric)

    # Spin connection omega_mu^a_b = e^a_nu (d_mu e_b^nu + Gam^nu_{mu lam} e_b^lam)
    om_up_dn = [[[sp.S(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]  # [mu][a][b] = omega_mu^a_b
    for mu in range(4):
        for a in range(4):
            for b in range(4):
                acc = sp.S(0)
                for nu in range(4):
                    term = sp.diff(e_inv[nu, b], coords_r[mu])
                    for lam in range(4):
                        term += Gam_c[nu][mu][lam] * e_inv[lam, b]
                    acc += e_curv[a, nu] * term
                om_up_dn[mu][a][b] = sp.simplify(acc)
    # Cartan curvature R_{mu nu}^{ab} = (d_mu om_nu^a_d - d_nu om_mu^a_d + om_mu^a_c om_nu^c_d - om_nu^a_c om_mu^c_d) eta^{db}
    R_cartan = sp.S(0)
    for mu in range(4):
        for nu in range(4):
            for a in range(4):
                for b in range(4):
                    if e_inv[mu, a] == 0 or e_inv[nu, b] == 0:
                        continue
                    R_mn_ab = (
                        sp.diff(om_up_dn[nu][a][b], coords_r[mu])
                        - sp.diff(om_up_dn[mu][a][b], coords_r[nu])
                    )
                    for c in range(4):
                        R_mn_ab += om_up_dn[mu][a][c] * om_up_dn[nu][c][b] - om_up_dn[nu][a][c] * om_up_dn[mu][c][b]
                    R_cartan += e_inv[mu, a] * e_inv[nu, b] * R_mn_ab * eta[b, b]
    R_cartan = sp.simplify(R_cartan)
    curved_cartan_eq_metric = bool(sp.simplify(R_cartan - R_metric) == 0 and R_metric != 0)

    # --- 3. 24-Component Free-Contorsion Cartan-Palatini + Dirac Algebra ---
    I2, Z2 = sp.eye(2), sp.zeros(2)
    sx = sp.Matrix([[0, 1], [1, 0]])
    sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    sz = sp.Matrix([[1, 0], [0, -1]])
    gam = [
        sp.Matrix([[I2, Z2], [Z2, -I2]]),
        sp.Matrix([[Z2, sx], [-sx, Z2]]),
        sp.Matrix([[Z2, sy], [-sy, Z2]]),
        sp.Matrix([[Z2, sz], [-sz, Z2]]),
    ]
    clifford_ok = all(
        gam[a] * gam[b] + gam[b] * gam[a] == -2 * eta[a, b] * sp.eye(4)
        for a in range(4) for b in range(4)
    )
    g5 = sp.I * gam[0] * gam[1] * gam[2] * gam[3]
    gam_dn = [eta[a, a] * gam[a] for a in range(4)]

    # Lorentz spinor generator S_{ab} = +(1/4)[gamma_a, gamma_b] satisfies BOTH exact
    # SO(3,1) vector transformation [S_{ab}, gamma^c] = delta_a^c gamma_b - delta_b^c gamma_a
    # AND Dirac Hermiticity gamma^0 S_{ab}^\dagger gamma^0 = -S_{ab} (verified for all a,b,c!)
    def _S_gen(a: int, b: int) -> sp.Matrix:
        return sp.Rational(1, 4) * (gam_dn[a] * gam_dn[b] - gam_dn[b] * gam_dn[a])

    lorentz_spinor_cov_exact = True
    for a in range(4):
        for b in range(4):
            Sab = _S_gen(a, b)
            if sp.simplify(gam[0] * Sab.H * gam[0] + Sab) != sp.zeros(4):
                lorentz_spinor_cov_exact = False
            for c in range(4):
                lhs = Sab * gam[c] - gam[c] * Sab
                rhs = (1 if a == c else 0) * gam_dn[b] - (1 if b == c else 0) * gam_dn[a]
                if sp.simplify(lhs - rhs) != sp.zeros(4):
                    lorentz_spinor_cov_exact = False

    # Direct curved vector-spinor compatibility check on the ACTUAL curved frame e_curv & om_up_dn!
    # Since d_mu e_b^nu + Gam^nu_{mu lam} e_b^lam = e_a^nu omega_mu^a_b, covariant constancy of
    # curved gamma^nu = e_b^nu gamma^b requires [Omega_mu, gamma^b] = -omega_mu^b_a gamma^a,
    # satisfied by Omega_mu = -(1/2) omega_mu^{ab} S_{ab} (verified across all mu, nu = 0..3)!
    curved_dirac_compat_exact = True
    for mu in range(4):
        Om_mu = sp.zeros(4)
        for a in range(4):
            for b in range(4):
                if a == b:
                    continue
                om_up_ab = om_up_dn[mu][a][b] * eta[b, b]
                if om_up_ab != 0:
                    Om_mu += -sp.Rational(1, 2) * om_up_ab * _S_gen(a, b)
        for nu in range(4):
            # nabla_mu (e_b^nu gamma^b) = (d_mu e_b^nu + Gam^nu_{mu lam} e_b^lam) gamma^b + e_b^nu [Om_mu, gamma^b]
            res_mat = sp.zeros(4)
            for b in range(4):
                cov_e = sp.diff(e_inv[nu, b], coords_r[mu])
                for lam in range(4):
                    cov_e += Gam_c[nu][mu][lam] * e_inv[lam, b]
                if cov_e != 0:
                    res_mat += cov_e * gam[b]
                if e_inv[nu, b] != 0:
                    res_mat += e_inv[nu, b] * (Om_mu * gam[b] - gam[b] * Om_mu)
            if sp.simplify(res_mat) != sp.zeros(4):
                curved_dirac_compat_exact = False

    # Build all 24 independent contorsion symbols K_{c, a, b} = -K_{c, b, a}
    K_map: Dict[Tuple[int, int, int], sp.Expr] = {}
    K_list: List[sp.Symbol] = []
    for c in range(4):
        for a in range(4):
            for b in range(a + 1, 4):
                s = sp.Symbol(f"K_{c}_{a}{b}", real=True)
                K_map[(c, a, b)] = s
                K_map[(c, b, a)] = -s
                K_list.append(s)

    def _K_dn(c: int, a: int, b: int) -> sp.Expr:
        return sp.S(0) if a == b else K_map[(c, a, b)]

    # Quadratic Cartan curvature R_K2 = e_a^mu e_b^nu (K_mu^a_c K_nu^{cb} - K_nu^a_c K_mu^{cb}) in local orthonormal frame
    R_K2 = sp.S(0)
    for a in range(4):
        for b in range(4):
            for c in range(4):
                K1 = eta[a, a] * _K_dn(a, a, c)
                K2 = eta[c, c] * eta[b, b] * _K_dn(b, c, b)
                K3 = eta[a, a] * _K_dn(b, a, c)
                K4 = eta[c, c] * eta[b, b] * _K_dn(a, c, b)
                R_K2 += K1 * K2 - K3 * K4
    R_K2 = sp.expand(R_K2)

    # Compatible symmetrized Dirac contorsion interaction using exact Omega_c = -(1/2) K_c^{ab} S_{ab}:
    # L_D_K = (i/2) bar(psi) {gamma^c, Omega_c} psi = -(i/4) K_c^{ab} bar(psi) {gamma^c, S_{ab}} psi!
    M_K = sp.zeros(4)
    for c in range(4):
        for a in range(4):
            for b in range(4):
                if a == b:
                    continue
                K_up = eta[a, a] * eta[b, b] * _K_dn(c, a, b)
                M_K += -sp.I * sp.Rational(1, 4) * K_up * (gam[c] * _S_gen(a, b) + _S_gen(a, b) * gam[c])

    J5 = sp.symbols("J5_0 J5_1 J5_2 J5_3", real=True)
    L_D_K = sp.S(0)
    M_recon = sp.zeros(4)
    for d in range(4):
        basis = gam[d] * g5
        norm = sp.trace(basis * basis)
        coeff = sp.simplify(sp.trace(M_K * basis) / norm)
        L_D_K += coeff * J5[d]
        M_recon += coeff * basis
    dirac_axial_exact = bool(sp.simplify(M_K - M_recon) == sp.zeros(4))

    # Solve ALL 24 algebraic EL equations d/dK [ R_K2 / (2 kG) + L_D_K ] = 0!
    kG = sp.Symbol("kG", positive=True)  # kG = 8 pi G => 1/(16 pi G) = 1/(2 kG)
    L_cp_K = R_K2 / (2 * kG) + L_D_K
    eqs_24 = [sp.diff(L_cp_K, s) for s in K_list]
    sol_24 = sp.solve(eqs_24, K_list)
    all_24_solved = bool(isinstance(sol_24, dict) and len(sol_24) == 24)
    # Direct residual substitution check
    max_el_resid_zero = all(sp.simplify(eq.subs(sol_24)) == 0 for eq in eqs_24)
    # Vacuum limit (J5 = 0) -> K_mu^{ab} == 0 for all 24 components (dynamical xi = 1 lock!)
    vac_subs = {J5[d]: 0 for d in range(4)}
    vac_all_24_zero = all(sp.simplify(sol_24[s].subs(vac_subs)) == 0 for s in K_list)
    # On-shell Einstein-Cartan 4-fermion contact term: L_EC = -(3/16) kG (eta_{ab} J5^a J5^b) = -(3 pi G / 2) J5_a J5^a
    L_ec = sp.expand(L_cp_K.subs(sol_24))
    J5_sq = sum(eta[d, d] * (J5[d] ** 2) for d in range(4))
    ec_coeff_exact = bool(sp.simplify(L_ec - (-sp.Rational(3, 16) * kG * J5_sq)) == 0)
    ec_coeff_ratio = float(sp.simplify(L_ec.coeff(J5[0], 2) / kG))

    # --- 4. Kill Wall 1B-3: 18x18 Kinetic Hessian of -(alpha_R/4) R_{mu nu ab} R^{mu nu ab} ---
    # Linearized temporal kinetic terms R_{0 i ab} = d_0 K_{i, ab} -> -(alpha_R/4) * 2 * R_{0 i ab} R^{0 i ab}
    # = -(alpha_R/2) * eta^{00} eta^{ii} eta^{aa} eta^{bb} (d_0 K_{i,ab})^2 = +(alpha_R/2) * (eta^{aa} eta^{bb}) (d_0 K_{i,ab})^2!
    # Build the 18x18 kinetic matrix T_kin directly from raw Lorentz contractions for all 18 (i, a<b) pairs:
    pairs_ab = [(a, b) for a in range(4) for b in range(a + 1, 4)]
    vdot_syms = [sp.Symbol(f"vd_{i}_{a}{b}", real=True) for i in (1, 2, 3) for (a, b) in pairs_ab]
    L_ym_kin = sp.S(0)
    idx_v = 0
    for i_sp in (1, 2, 3):
        for (a, b) in pairs_ab:
            vd = vdot_syms[idx_v]
            idx_v += 1
            # Sum both (mu=0, nu=i) and (mu=i, nu=0), and both (a,b) and (b,a):
            # R_{0 i a b} = vd, R_{i 0 a b} = -vd, R_{0 i b a} = -vd, R_{i 0 b a} = +vd -> 4 identical terms!
            term = -sp.Rational(1, 4) * 4 * eta[0, 0] * eta[i_sp, i_sp] * eta[a, a] * eta[b, b] * (vd ** 2)
            L_ym_kin += term
    # Compute 18x18 Hessian H_{pq} = d^2 L_ym_kin / (d vd_p d vd_q) (for unit alpha_R = +1)
    H_ym = np.zeros((18, 18), dtype=np.float64)
    for p_i in range(18):
        for q_i in range(18):
            H_ym[p_i, q_i] = float(sp.diff(L_ym_kin, vdot_syms[p_i], vdot_syms[q_i]))
    ev_ym = sla.eigvalsh(H_ym)
    n_pos_ym = int(np.sum(ev_ym > 0.5))
    n_neg_ym = int(np.sum(ev_ym < -0.5))

    return {
        "tegr_unique_lock_from_cosserat": tegr_unique_lock,
        "tegr_gamma_ppn": tegr_gamma_ppn,
        "tegr_boost_stiffness_kBB": tegr_kBB,
        "lorentz_c111_mustfail_kBB": c111_kBB,
        "lorentz_c111_mustfail_kPP": c111_kPP,
        "lorentz_c111_mustfail_gamma_ppn": c111_gamma_ppn,
        "c3_pos_mustfail_gamma_ppn": c3pos_gamma_ppn,
        "curved_cartan_eq_metric_exact": curved_cartan_eq_metric,
        "curved_dirac_compat_exact": curved_dirac_compat_exact,
        "clifford_algebra_exact": clifford_ok,
        "lorentz_spinor_cov_exact": lorentz_spinor_cov_exact,
        "dirac_axial_decomp_exact": dirac_axial_exact,
        "cartan_palatini_24eq_solved": all_24_solved,
        "cartan_palatini_el_resid_zero": max_el_resid_zero,
        "vacuum_xi1_all_24_K_zero": vac_all_24_zero,
        "einstein_cartan_4f_exact": ec_coeff_exact,
        "einstein_cartan_4f_coeff_over_8piG": ec_coeff_ratio,
        "ym_link_inertia_mustfail_n_pos": n_pos_ym,
        "ym_link_inertia_mustfail_n_neg": n_neg_ym,
        "ym_link_inertia_min_eig": float(np.min(ev_ym)),
        "ym_link_inertia_max_eig": float(np.max(ev_ym)),
    }


def _p26b_discrete_grain_lattice_isotropy() -> Dict[str, Any]:
    """
    Part 3 of P26B (Kill Wall 1B-2):
    Tests 4th-rank bond-shell stiffness isotropy C_{ijkl} = (1/N) sum_a b_i b_j b_k b_l,
    Zener ratio A_Z = 2 C_1212 / (C_1111 - C_1122), and live 3D discrete Bloch
    phase speeds along (1,0,0), (1,1,0), (1,1,1) for five bond shells (note:
    bond-shell moment test only, not a full noncrystallographic 3D tiling/fluid):
      - Simple Cubic (SC, 6 bonds) — MUST-FAIL
      - Face-Centered Cubic (FCC, 12 bonds) — MUST-FAIL
      - Icosahedral I_h (12 vertex bonds) — PASS (exact l=4 isotropy)
      - Dodecahedral I_h (20 vertex bonds) — PASS (exact l=4 isotropy)
      - Deterministic Fibonacci-sphere 200-bond shell (0 RNG) — approximate PASS
    """
    phi_g = 0.5 * (1.0 + math.sqrt(5.0))

    # 1. SC (6 bonds)
    b_sc = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], dtype=np.float64)

    # 2. FCC (12 bonds)
    fcc_list: List[List[float]] = []
    for s1 in (-1.0, 1.0):
        for s2 in (-1.0, 1.0):
            fcc_list.append([s1, s2, 0.0])
            fcc_list.append([s1, 0.0, s2])
            fcc_list.append([0.0, s1, s2])
    b_fcc = np.array(fcc_list, dtype=np.float64) / math.sqrt(2.0)

    # 3. Icosahedral 12 vertices (exact I_h symmetry)
    ico_list: List[List[float]] = []
    for s1 in (-1.0, 1.0):
        for s2 in (-1.0, 1.0):
            ico_list.append([0.0, s1, s2 * phi_g])
            ico_list.append([s1, s2 * phi_g, 0.0])
            ico_list.append([s2 * phi_g, 0.0, s1])
    b_ico = np.array(ico_list, dtype=np.float64) / math.sqrt(1.0 + phi_g * phi_g)

    # 4. Dodecahedral 20 vertices (exact I_h symmetry)
    dod_list: List[List[float]] = []
    for sx in (-1.0, 1.0):
        for sy in (-1.0, 1.0):
            for sz in (-1.0, 1.0):
                dod_list.append([sx, sy, sz])
    inv_phi = 1.0 / phi_g
    for s1 in (-1.0, 1.0):
        for s2 in (-1.0, 1.0):
            dod_list.append([0.0, s1 * inv_phi, s2 * phi_g])
            dod_list.append([s1 * inv_phi, s2 * phi_g, 0.0])
            dod_list.append([s2 * phi_g, 0.0, s1 * inv_phi])
    b_dod = np.array(dod_list, dtype=np.float64) / math.sqrt(3.0)

    # 5. Deterministic Fibonacci-sphere isotropic bond shell (zero RNG, antipodal pairs!)
    n_half = P26B_FIB_N // 2
    idx_f = np.arange(n_half, dtype=np.float64) + 0.5
    z_f = 1.0 - 2.0 * idx_f / float(n_half)
    r_f = np.sqrt(np.maximum(1.0 - z_f * z_f, 0.0))
    ang_f = 2.0 * math.pi * idx_f / (phi_g * phi_g)
    pts_pos = np.column_stack([r_f * np.cos(ang_f), r_f * np.sin(ang_f), z_f])
    b_fib = np.vstack([pts_pos, -pts_pos])

    # Exact isotropic 4th-rank tensor C_iso_{ijkl} = (1/15)(d_ij d_kl + d_ik d_jl + d_il d_jk)
    C_iso = np.zeros((3, 3, 3, 3), dtype=np.float64)
    for i in range(3):
        for j in range(3):
            for k in range(3):
                for l_i in range(3):
                    val = (1.0 if (i == j and k == l_i) else 0.0) + (1.0 if (i == k and j == l_i) else 0.0) + (1.0 if (i == l_i and j == k) else 0.0)
                    C_iso[i, j, k, l_i] = val / 15.0
    iso_norm = float(np.linalg.norm(C_iso))

    dirs = [
        ("100", np.array([1.0, 0.0, 0.0])),
        ("110", np.array([1.0, 1.0, 0.0]) / math.sqrt(2.0)),
        ("111", np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0)),
    ]

    def _analyze_shell(bonds: np.ndarray) -> Dict[str, Any]:
        nb = float(len(bonds))
        C4 = np.einsum("ai,aj,ak,al->ijkl", bonds, bonds, bonds, bonds) / nb
        aniso_l4_rel = float(np.linalg.norm(C4 - C_iso) / iso_norm)
        c11 = float(C4[0, 0, 0, 0])
        c12 = float(C4[0, 0, 1, 1])
        c44 = float(C4[0, 1, 0, 1])
        zener_A = float((2.0 * c44) / (c11 - c12))

        def _dir_speeds(k_mag: float) -> Tuple[float, float, float]:
            # Discrete Bloch dynamical matrix D_{ij}(k) = (2 / (N k^2)) sum_a (1 - cos(k . b_a)) b_ai b_aj
            c_trans_list: List[float] = []
            c_long_list: List[float] = []
            for _, d_hat in dirs:
                k_vec = k_mag * d_hat
                dots = bonds @ k_vec
                w_b = 2.0 * (1.0 - np.cos(dots)) / (k_mag * k_mag)
                D_mat = np.einsum("a,ai,aj->ij", w_b, bonds, bonds) / nb
                ev = np.sort(np.maximum(sla.eigvalsh(D_mat), 0.0))
                speeds = np.sqrt(ev)
                c_trans_list.extend([float(speeds[0]), float(speeds[1])])
                c_long_list.append(float(speeds[2]))
            # Directional transverse & longitudinal speed spreads
            t_min, t_max = min(c_trans_list), max(c_trans_list)
            l_min, l_max = min(c_long_list), max(c_long_list)
            t_split = (t_max - t_min) / max(t_max, 1.0e-12)
            l_split = (l_max - l_min) / max(l_max, 1.0e-12)
            return float(t_min), float(t_split), float(l_split)

        t_min_sm, t_sp_sm, l_sp_sm = _dir_speeds(P26B_K_SMALL)
        _, t_sp_mod, l_sp_mod = _dir_speeds(P26B_K_MOD)
        return {
            "n_bonds": int(len(bonds)),
            "zener_A": zener_A,
            "aniso_l4_rel": aniso_l4_rel,
            "k_small_min_trans_speed": t_min_sm,
            "k_small_trans_split_rel": t_sp_sm,
            "k_small_long_split_rel": l_sp_sm,
            "k_mod_trans_split_rel": t_sp_mod,
            "k_mod_long_split_rel": l_sp_mod,
        }

    return {
        "sc_cubic_mustfail": _analyze_shell(b_sc),
        "fcc_cubic_mustfail": _analyze_shell(b_fcc),
        "icosahedral_12_pass": _analyze_shell(b_ico),
        "dodecahedral_20_pass": _analyze_shell(b_dod),
        "fibonacci_shell_approx_pass": _analyze_shell(b_fib),
    }


def _check_p26b(b: Dict[str, Any]) -> bool:
    if not isinstance(b, dict):
        return False
    cp = b.get("cartan_palatini_vs_cosserat")
    lat = b.get("discrete_grain_isotropy")
    if not (isinstance(cp, dict) and isinstance(lat, dict)):
        return False

    bool_keys = (
        "tegr_unique_lock_from_cosserat",
        "curved_cartan_eq_metric_exact",
        "curved_dirac_compat_exact",
        "clifford_algebra_exact",
        "lorentz_spinor_cov_exact",
        "dirac_axial_decomp_exact",
        "cartan_palatini_24eq_solved",
        "cartan_palatini_el_resid_zero",
        "vacuum_xi1_all_24_K_zero",
        "einstein_cartan_4f_exact",
    )
    if not all(_is_bool(cp.get(k), True) for k in bool_keys):
        return False

    if not (_in_range(cp.get("tegr_gamma_ppn"), 1.0 - 1.0e-12, 1.0 + 1.0e-12)
            and _in_range(cp.get("tegr_boost_stiffness_kBB"), -1.0e-12, 1.0e-12)
            and _in_range(cp.get("lorentz_c111_mustfail_kBB"), -2.0 - 1.0e-12, -2.0 + 1.0e-12)
            and _in_range(cp.get("lorentz_c111_mustfail_kPP"), 4.0 - 1.0e-12, 4.0 + 1.0e-12)
            and _in_range(cp.get("lorentz_c111_mustfail_gamma_ppn"), 0.2 - 1.0e-12, 0.2 + 1.0e-12)
            and _in_range(cp.get("c3_pos_mustfail_gamma_ppn"), 1.0 / 3.0 - 1.0e-12, 1.0 / 3.0 + 1.0e-12)
            and _in_range(cp.get("einstein_cartan_4f_coeff_over_8piG"), 0.1875 - 1.0e-12, 0.1875 + 1.0e-12)
            and type(cp.get("ym_link_inertia_mustfail_n_pos")) is int
            and type(cp.get("ym_link_inertia_mustfail_n_neg")) is int
            and cp["ym_link_inertia_mustfail_n_pos"] == 9
            and cp["ym_link_inertia_mustfail_n_neg"] == 9
            and _in_range(cp.get("ym_link_inertia_min_eig"), -2.0 - 1.0e-12, -2.0 + 1.0e-12)
            and _in_range(cp.get("ym_link_inertia_max_eig"), 2.0 - 1.0e-12, 2.0 + 1.0e-12)):
        return False

    sc = lat.get("sc_cubic_mustfail")
    fcc = lat.get("fcc_cubic_mustfail")
    ico = lat.get("icosahedral_12_pass")
    dod = lat.get("dodecahedral_20_pass")
    fib = lat.get("fibonacci_shell_approx_pass")
    if not all(isinstance(x, dict) for x in (sc, fcc, ico, dod, fib)):
        return False

    # SC & FCC MUST-FAIL at O(1) right at k -> 0
    if not (type(sc.get("n_bonds")) is int and sc["n_bonds"] == 6
            and _in_range(sc.get("zener_A"), -1.0e-12, 1.0e-12)
            and _in_range(sc.get("aniso_l4_rel"), 0.50, 1.50)
            and _in_range(sc.get("k_small_min_trans_speed"), 0.0, 1.0e-10)
            and _in_range(sc.get("k_small_trans_split_rel"), 0.99, 1.0 + 1.0e-12)
            and _in_range(sc.get("k_small_long_split_rel"), 0.25, 0.60)
            and _in_range(sc.get("k_mod_trans_split_rel"), 0.99, 1.0 + 1.0e-12)
            and _in_range(sc.get("k_mod_long_split_rel"), 0.25, 0.60)):
        return False
    if not (type(fcc.get("n_bonds")) is int and fcc["n_bonds"] == 12
            and _in_range(fcc.get("zener_A"), 2.0 - 1.0e-12, 2.0 + 1.0e-12)
            and _in_range(fcc.get("aniso_l4_rel"), 0.15, 0.35)
            and _in_range(fcc.get("k_small_min_trans_speed"), 0.15, 0.60)
            and _in_range(fcc.get("k_small_trans_split_rel"), 0.25, 0.35)
            and _in_range(fcc.get("k_small_long_split_rel"), 0.05, 0.25)
            and _in_range(fcc.get("k_mod_trans_split_rel"), 0.25, 0.35)
            and _in_range(fcc.get("k_mod_long_split_rel"), 0.05, 0.25)):
        return False

    # Icosahedral & Dodecahedral PASS (exact l=4 isotropy -> A_Z = 1, aniso = 0; l=6 Bloch splitting vanishes as O(k^2)!)
    for ih, nb_exp in ((ico, 12), (dod, 20)):
        if not (type(ih.get("n_bonds")) is int and ih["n_bonds"] == nb_exp
                and _in_range(ih.get("zener_A"), 1.0 - 1.0e-12, 1.0 + 1.0e-12)
                and _in_range(ih.get("aniso_l4_rel"), 0.0, 1.0e-12)
                and _in_range(ih.get("k_small_min_trans_speed"), 0.20, 0.40)
                and _in_range(ih.get("k_small_trans_split_rel"), 0.0, 1.0e-4)
                and _in_range(ih.get("k_small_long_split_rel"), 0.0, 1.0e-4)
                and _in_range(ih.get("k_mod_trans_split_rel"), 0.0, 5.0e-3)
                and _in_range(ih.get("k_mod_long_split_rel"), 0.0, 2.0e-3)
                and float(ih["k_small_trans_split_rel"]) < 0.03 * float(ih["k_mod_trans_split_rel"])):
            return False

    # Fibonacci approximate bond-shell isotropy PASS
    if not (type(fib.get("n_bonds")) is int and fib["n_bonds"] == P26B_FIB_N
            and _in_range(fib.get("zener_A"), 0.99, 1.01)
            and _in_range(fib.get("aniso_l4_rel"), 0.0, 0.01)
            and _in_range(fib.get("k_small_min_trans_speed"), 0.20, 0.40)
            and _in_range(fib.get("k_small_trans_split_rel"), 0.0, 0.01)
            and _in_range(fib.get("k_small_long_split_rel"), 0.0, 0.01)
            and _in_range(fib.get("k_mod_trans_split_rel"), 0.0, 0.01)
            and _in_range(fib.get("k_mod_long_split_rel"), 0.0, 0.01)):
        return False
    return True


def run_p26b() -> Dict[str, Any]:
    cp = _p26b_cosserat_vs_cartan_palatini()
    lat = _p26b_discrete_grain_lattice_isotropy()
    res: Dict[str, Any] = {
        "cartan_palatini_vs_cosserat": cp,
        "discrete_grain_isotropy": lat,
        "passed": False,
    }
    res["passed"] = _check_p26b(res)
    return res


# =============================================================================
# MODULE P26C: CANDIDATE 1C — HYBRID DIAKONOV BILINEAR GRAIN-SPINOR CONDENSATE
# =============================================================================

def _p26c_diakonov_hs_identity() -> Dict[str, Any]:
    """
    Part 1 of P26C:
    Proves directly in raw 4x4 SymPy & dense numerical 4x4 algebra:
      1. Derives the local SO(3,1) vector transformation law E_hat'^a_mu = Lambda^a_b E_hat^b_mu
         directly from a microscopic 4-component spinor bilinear
           E_hat^a_mu = (i/2)(bar(chi) gamma^a (d_mu + Omega_mu) chi - (d_mu bar(chi) - bar(chi) Omega_mu) gamma^a chi)
         under spatially varying local boost eta_b(x) + rotation th_r(x) with
         gauge-transformed spinor connection Omega'_mu = S Omega_mu S^{-1} - (d_mu S) S^{-1}
         (and confirms the MUST-FAIL derivative anomaly when Omega_mu is omitted!).
      2. Proves exact diffeomorphism and local SO(3,1) invariance of det(E_hat) d^4x.
      3. Proves the exact classical 16-component Hubbard-Stratonovich dual:
           L_HS[e, E_hat] = alpha * det(e) * tr(e^{-1} E_hat) - beta * det(e)
         Solving dL_HS/de^a_mu = 0 yields e^a_mu = (3 alpha / beta) E_hat^a_mu
         and L_HS|_{on-shell} == (27 alpha^4 / beta^3) det(E_hat) identically!
    """
    # 0. Derive E_hat'^a_x = Lambda^a_b(x) E_hat^b_x from raw 4-component spinor bilinear + gauge link!
    x_s = sp.Symbol("x_s", real=True)
    eta_f = sp.Function("eta_b")(x_s)
    th_f = sp.Function("th_r")(x_s)
    eta_m = sp.diag(-1, 1, 1, 1)
    I2, Z2 = sp.eye(2), sp.zeros(2)
    sx = sp.Matrix([[0, 1], [1, 0]])
    sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    sz = sp.Matrix([[1, 0], [0, -1]])
    gam_d = [
        sp.Matrix([[I2, Z2], [Z2, -I2]]),
        sp.Matrix([[Z2, sx], [-sx, Z2]]),
        sp.Matrix([[Z2, sy], [-sy, Z2]]),
        sp.Matrix([[Z2, sz], [-sz, Z2]]),
    ]
    gam_dn = [eta_m[a, a] * gam_d[a] for a in range(4)]
    S01 = sp.Rational(1, 4) * (gam_dn[0] * gam_dn[1] - gam_dn[1] * gam_dn[0])
    S02 = sp.Rational(1, 4) * (gam_dn[0] * gam_dn[2] - gam_dn[2] * gam_dn[0])
    S23 = sp.Rational(1, 4) * (gam_dn[2] * gam_dn[3] - gam_dn[3] * gam_dn[2])
    # Local SO(3,1) spinor matrix S(x) = S_boost(eta_f(x)) * S_rot(th_f(x))
    S_b = sp.cosh(eta_f / 2) * sp.eye(4) - 2 * sp.sinh(eta_f / 2) * S01
    S_r = sp.cos(th_f / 2) * sp.eye(4) + 2 * sp.sin(th_f / 2) * S23
    S_bi = sp.cosh(eta_f / 2) * sp.eye(4) + 2 * sp.sinh(eta_f / 2) * S01
    S_ri = sp.cos(th_f / 2) * sp.eye(4) - 2 * sp.sin(th_f / 2) * S23
    S_loc = S_b * S_r
    S_loc_inv = S_ri * S_bi
    Lam_x = sp.Matrix([
        [sp.cosh(eta_f), sp.sinh(eta_f), 0, 0],
        [sp.sinh(eta_f), sp.cosh(eta_f), 0, 0],
        [0, 0, sp.cos(th_f), -sp.sin(th_f)],
        [0, 0, sp.sin(th_f), sp.cos(th_f)],
    ])
    cb_s, sb_s, cr_s, sr_s = sp.symbols("cb_s sb_s cr_s sr_s", real=True)
    half_subs = {
        sp.cosh(eta_f): 2 * cb_s ** 2 - 1,
        sp.sinh(eta_f): 2 * cb_s * sb_s,
        sp.cos(th_f): 2 * cr_s ** 2 - 1,
        sp.sin(th_f): 2 * cr_s * sr_s,
        sp.cosh(eta_f / 2): cb_s,
        sp.sinh(eta_f / 2): sb_s,
        sp.cos(th_f / 2): cr_s,
        sp.sin(th_f / 2): sr_s,
    }

    def _red_trig(expr: sp.Expr) -> sp.Expr:
        e_sub = sp.expand(expr.subs(half_subs))
        e_sub = sp.rem(e_sub, sb_s ** 2 - cb_s ** 2 + 1, sb_s)
        e_sub = sp.rem(e_sub, sr_s ** 2 + cr_s ** 2 - 1, sr_s)
        return sp.expand(e_sub)

    s_inv_exact = bool((S_loc_inv * S_loc).applyfunc(_red_trig) == sp.eye(4))
    # Symbolic 4-component spinor chi(x), independent conjugate row bar_chi(x), and
    # NON-COMMUTING spinor connection Omega_x (S02 does not commute with S_loc!)
    chi_v = sp.Matrix([sp.Function(f"c{k}")(x_s) for k in range(4)])
    bchi_r = sp.Matrix([[sp.Function(f"b{k}")(x_s) for k in range(4)]])
    w01_s, w02_s, w23_s = sp.symbols("w01_s w02_s w23_s", real=True)
    Om_x = w01_s * S01 + w02_s * S02 + w23_s * S23
    om_noncomm_with_S = bool((S_loc * Om_x - Om_x * S_loc).applyfunc(_red_trig) != sp.zeros(4))
    # Gauge-transformed spinor, bar-spinor, and connection
    chi_p = S_loc * chi_v
    bchi_p = bchi_r * S_loc_inv
    Om_xp = (S_loc * Om_x * S_loc_inv - sp.diff(S_loc, x_s) * S_loc_inv).applyfunc(_red_trig)

    def _ehat_vec(br: sp.Matrix, ch: sp.Matrix, om_m: sp.Matrix) -> List[sp.Expr]:
        D_ch = (sp.diff(ch, x_s) + om_m * ch).applyfunc(_red_trig)
        D_br = (sp.diff(br, x_s) - br * om_m).applyfunc(_red_trig)
        br_r = br.applyfunc(_red_trig)
        ch_r = ch.applyfunc(_red_trig)
        return [sp.I * sp.Rational(1, 2) * ((br_r * gam_d[a] * D_ch)[0] - (D_br * gam_d[a] * ch_r)[0]) for a in range(4)]

    E_orig = _ehat_vec(bchi_r, chi_v, Om_x)
    E_trans = _ehat_vec(bchi_p, chi_p, Om_xp)
    E_expected = [sum(Lam_x[a, b] * E_orig[b] for b in range(4)) for a in range(4)]
    spinor_bilinear_local_lor_exact = bool(
        s_inv_exact and om_noncomm_with_S and all(_red_trig(E_trans[a] - E_expected[a]) == 0 for a in range(4))
    )
    # MUST-FAIL controls: (a) omitting the gauge connection (Om_x = Om_xp = 0) and
    # (b) omitting non-Abelian conjugation S Omega S^{-1} BOTH break local Lorentz covariance!
    E_orig_noconn = _ehat_vec(bchi_r, chi_v, sp.zeros(4))
    E_trans_noconn = _ehat_vec(bchi_p, chi_p, sp.zeros(4))
    E_exp_noconn = [sum(Lam_x[a, b] * E_orig_noconn[b] for b in range(4)) for a in range(4)]
    Om_xp_noconj = (Om_x - sp.diff(S_loc, x_s) * S_loc_inv).applyfunc(_red_trig)
    E_trans_noconj = _ehat_vec(bchi_p, chi_p, Om_xp_noconj)
    spinor_bilinear_noconn_fails = bool(
        any(_red_trig(E_trans_noconn[a] - E_exp_noconn[a]) != 0 for a in range(4))
        and any(_red_trig(E_trans_noconj[a] - E_expected[a]) != 0 for a in range(4))
    )

    alpha, beta = sp.symbols("alpha beta", positive=True)
    # 1. Exact symbolic determinant covariance using the derived transformation law E' = Lam_lor * E * J_diff^{-1}
    a0, a1, a2, a3, b01, b10, b23, b32 = sp.symbols("a0 a1 a2 a3 b01 b10 b23 b32", real=True)
    E_mat = sp.Matrix([
        [a0, b01, 0, 0],
        [b10, a1, 0, 0],
        [0, 0, a2, b23],
        [0, 0, b32, a3],
    ])
    eta_b, th_r = sp.symbols("eta_b th_r", real=True)
    Lam_lor = sp.Matrix([
        [sp.cosh(eta_b), sp.sinh(eta_b), 0, 0],
        [sp.sinh(eta_b), sp.cosh(eta_b), 0, 0],
        [0, 0, sp.cos(th_r), -sp.sin(th_r)],
        [0, 0, sp.sin(th_r), sp.cos(th_r)],
    ])
    J_diff = sp.Matrix([
        [sp.Symbol("j00"), sp.Symbol("j01"), 0, 0],
        [sp.Symbol("j10"), sp.Symbol("j11"), 0, 0],
        [0, 0, sp.Symbol("j22"), sp.Symbol("j23")],
        [0, 0, sp.Symbol("j32"), sp.Symbol("j33")],
    ])
    det_E = sp.simplify(E_mat.det())
    det_Ep = sp.simplify((Lam_lor * E_mat * J_diff.inv()).det() * J_diff.det())
    local_lor_and_diff_inv = bool(sp.simplify(det_Ep - det_E) == 0 and det_E != 0)

    # Exact symbolic HS saddle-point identity across ALL 16 single-entry variations de_{ij}
    # around the 8-parameter non-diagonal 4x4 block matrix E_mat!
    ep = sp.Symbol("ep")
    e_star = (3 * alpha / beta) * E_mat
    L_hs_0 = alpha * (e_star.adjugate() * E_mat).trace() - beta * e_star.det()
    hs_o0 = sp.simplify(L_hs_0 - (27 * alpha ** 4 / beta ** 3) * det_E)
    hs_all_16_sym_zero = True
    for i_e in range(4):
        for j_e in range(4):
            E_ij = sp.zeros(4, 4)
            E_ij[i_e, j_e] = sp.S(1)
            e_p = e_star + ep * E_ij
            L_p = alpha * (e_p.adjugate() * E_mat).trace() - beta * e_p.det()
            d1_ij = sp.simplify(sp.diff(L_p, ep).subs(ep, 0))
            if d1_ij != 0:
                hs_all_16_sym_zero = False
    hs_sym_exact = bool(hs_o0 == 0 and hs_all_16_sym_zero)

    # Full dense 16-component numerical verification on an arbitrary deterministic non-diagonal 4x4 matrix E_num!
    E_num = np.array([
        [1.30, 0.25, -0.15, 0.10],
        [-0.20, 1.15, 0.30, -0.05],
        [0.12, -0.18, 0.95, 0.22],
        [-0.08, 0.14, -0.11, 1.25],
    ], dtype=np.float64)
    a_v, b_v = 1.7, 2.3
    e_num_star = (3.0 * a_v / b_v) * E_num

    def _L_hs_num(e_m: np.ndarray) -> float:
        det_e = float(np.linalg.det(e_m))
        return a_v * det_e * float(np.trace(np.linalg.solve(e_m, E_num))) - b_v * det_e

    L_onshell_num = _L_hs_num(e_num_star)
    L_target_num = (27.0 * (a_v ** 4) / (b_v ** 3)) * float(np.linalg.det(E_num))
    hs_dense_val_rel_err = abs(L_onshell_num - L_target_num) / abs(L_target_num)

    # Check ALL 16 numerical partial derivatives dL_HS / de^a_mu == 0 at e = e_num_star via 4th-order centered FD!
    dh = 1.0e-4
    grad_16 = np.zeros((4, 4), dtype=np.float64)
    for i in range(4):
        for j in range(4):
            e_p1 = e_num_star.copy()
            e_m1 = e_num_star.copy()
            e_p2 = e_num_star.copy()
            e_m2 = e_num_star.copy()
            e_p1[i, j] += dh
            e_m1[i, j] -= dh
            e_p2[i, j] += 2.0 * dh
            e_m2[i, j] -= 2.0 * dh
            grad_16[i, j] = (_L_hs_num(e_m2) - 8.0 * _L_hs_num(e_m1) + 8.0 * _L_hs_num(e_p1) - _L_hs_num(e_p2)) / (12.0 * dh)
    hs_dense_grad16_max = float(np.max(np.abs(grad_16)))

    return {
        "spinor_bilinear_local_lor_exact": spinor_bilinear_local_lor_exact,
        "spinor_bilinear_noconn_mustfail_breaks": spinor_bilinear_noconn_fails,
        "local_lorentz_and_diff_inv_exact": local_lor_and_diff_inv,
        "hs_sym_saddle_and_onshell_exact": hs_sym_exact,
        "hs_dense_16comp_val_rel_err": float(hs_dense_val_rel_err),
        "hs_dense_16comp_grad_max": hs_dense_grad16_max,
    }


def _njl_gamma_vv_eval(n_chi_val: int, v_star: float, p2: float, g_4: float = P26C_G4_FIXED) -> float:
    """
    Proper-time 1-loop radial inverse kernel Gamma_vv(p^2) via split adaptive
    scipy.integrate.quad over Feynman parameter x in [0, 1] (splitting at x=0.5
    where v_*^2 + x(1-x)p^2 reaches its minimum near p^2 -> -4 v_*^2).
    """
    gap_const = 1.0 / g_4 - (float(n_chi_val) / (4.0 * math.pi ** 2)) * float(_schwinger_W(np.array([v_star * v_star]))[0])
    val_int, _ = spi.quad(
        lambda x_u: float(spsp.exp1(v_star * v_star + x_u * (1.0 - x_u) * p2)),
        0.0, 1.0, points=[0.5], epsabs=1.0e-13, epsrel=1.0e-12, limit=200,
    )
    return float(gap_const + (float(n_chi_val) / (8.0 * math.pi ** 2)) * (p2 + 4.0 * v_star * v_star) * val_int)


def _p26c_gap_equation_hybrid_and_fluctuations(p26a_geo3: Dict[str, Any], s4_dirac_weight: float) -> Dict[str, Any]:
    """
    Part 2 & 3 of P26C:
    1. Effective 4D NJL scalar-condensate gap model at ONE FIXED material coupling
       g_4 = pi^2 / 2 across N_chi in {5, 9, 12} (note: separate effective gap
       model added on top of Part 1's classical Diakonov coframe saddle):
         V_eff(v) = v^2 / (2 g_4) + N_chi * V_ferm_schw(v; Lam_grain = 1)
       - N_chi = 5 (< 8): MUST-FAIL uncondensed control (V''(0) > 0, v_* = 0).
       - N_chi = 9 and N_chi = 12 (> 8): both spontaneously condense (V''(0) < 0,
         v_* > 0, V''(v_*) > 0) and satisfy the exact fixed-g_4 self-consistency
         identity 2 N_chi W(v_*^2) = 8 pi^2 / g_4 = 16.0.
       - Computes the proper-time 1-loop radial inverse kernel Gamma_vv(p^2)
         directly via split adaptive scipy.integrate.quad over Feynman parameter
         x in [0,1], extracting both the zero-momentum kinetic slope Z_{v,true}
         and the subthreshold approach to the analytic threshold p^2 -> -(2 v_*)^2.
       - Honest static Volovik zero-pressure algebra (eps - q eps' = 0 at both
         q0 = 0 and q0 = 2 vs canonical +q^2/2; static equilibrium only, not
         dynamical selection).
    2. Hand-off from P26A's smooth-envelope Geometry-3 5D slab: combines
       P26A's negative one-loop QED induced-Einstein sum with the fixed-g_4
       condensed 4D-grain spinor contribution (common cutoff, 4D grain spinors
       with no extra KK tower), flipping the total induced-Einstein coefficient
       positive for every condensed N_chi >= 9 (a physical mouth force still
       requires the total Einstein term and matter coupling); reports the
       parametric dim-6 estimate alpha_w_parametric_est_GeV = (1 GeV / M_pole)^2.
    3. Full 16x16 unpinned TEGR fluctuation matrix (taking the TEGR
       coefficients as input) vs. orientation-pinning MUST-FAIL controls:
       verifies 6 zero Lorentz rows + luminal positive +/x gravitons; Lorentz
       pinning gives 3 negative auxiliary boost curvatures (-0.5) & 3 positive
       rotation curvatures (+0.5); Euclidean pinning (which preserves 3D spatial
       rotations while breaking diffeomorphism and local Lorentz invariance)
       solved with INDEPENDENT transverse Psi_T and longitudinal Psi_L gives
       Psi_L = 0 and scale-dependent Psi_T/Phi = 2 k^2 / (2 k^2 - lam)
       (8/7 at k = 1 and 32/31 at k = 2).
    """
    g_4 = P26C_G4_FIXED
    n_chi_cond_threshold = int(math.floor(4.0 * (math.pi ** 2) / g_4)) + 1

    def _V_ferm_1(v: float) -> float:
        x = v * v
        if x < 1.0e-14:
            return (1.0 - 2.0 * x) / (16.0 * (math.pi ** 2))
        return (math.exp(-x) * (1.0 - x) + x * x * float(spsp.exp1(x))) / (16.0 * (math.pi ** 2))

    def _solve_fixed_g4_prep(n_chi_val: int) -> Dict[str, Any]:
        def _V_eff(v: float) -> float:
            return 0.5 * (v * v) / g_4 + float(n_chi_val) * _V_ferm_1(v)

        def _dV_dv(v: float) -> float:
            W_v = float(_schwinger_W(np.array([v * v]))[0])
            return v * (1.0 / g_4 - (float(n_chi_val) / (4.0 * math.pi ** 2)) * W_v)

        def _d2V_dv2(v: float) -> float:
            x = v * v
            W_v = float(_schwinger_W(np.array([x]))[0])
            dW_dx = -float(spsp.exp1(x)) if x > 1.0e-14 else 0.0
            return 1.0 / g_4 - (float(n_chi_val) / (4.0 * math.pi ** 2)) * (W_v + 2.0 * x * dW_dx)

        Vpp_0 = _d2V_dv2(0.0)
        V_0 = _V_eff(0.0)
        if Vpp_0 >= 0.0:
            return {
                "N_chi": int(n_chi_val),
                "g_4": float(g_4),
                "condensed": False,
                "v_star": 0.0,
                "Vpp_at_0": float(Vpp_0),
                "V_eff_0": float(V_0),
            }

        v_star = float(spo.brentq(_dV_dv, 1.0e-6, 5.0, xtol=1.0e-14, rtol=1.0e-14))
        gap_resid = abs(_dV_dv(v_star))
        V_star = _V_eff(v_star)
        cond_energy = V_star - V_0
        Vpp_star = _d2V_dv2(v_star)
        hv = 1.0e-3
        Vpp_fd = (
            -_V_eff(v_star + 2.0 * hv) + 16.0 * _V_eff(v_star + hv) - 30.0 * _V_eff(v_star)
            + 16.0 * _V_eff(v_star - hv) - _V_eff(v_star - 2.0 * hv)
        ) / (12.0 * hv * hv)
        Vpp_fd_rel_err = abs(Vpp_star - Vpp_fd) / abs(Vpp_star)

        # Proper-time 1-loop radial inverse kernel Gamma_vv(p^2) via split adaptive quadrature
        def _gamma_vv(p2: float) -> float:
            return _njl_gamma_vv_eval(n_chi_val, v_star, p2, g_4=g_4)

        gamma_vv_0 = _gamma_vv(0.0)
        gamma0_vs_Vpp_rel = abs(gamma_vv_0 - Vpp_star) / abs(Vpp_star)
        # True zero-momentum slope Z_{v,true} = d Gamma_vv / d(p^2) at p^2 = 0 via 4th-order centered FD
        dp2 = 1.0e-3 * (v_star * v_star)
        Z_v_true_fd = (
            _gamma_vv(-2.0 * dp2) - 8.0 * _gamma_vv(-dp2) + 8.0 * _gamma_vv(dp2) - _gamma_vv(2.0 * dp2)
        ) / (12.0 * dp2)
        Z_v_true_analytic = (float(n_chi_val) / (8.0 * math.pi ** 2)) * (
            float(spsp.exp1(v_star * v_star)) - (2.0 / 3.0) * math.exp(-v_star * v_star)
        )
        Z_v_fd_vs_analytic_rel = abs(Z_v_true_fd - Z_v_true_analytic) / abs(Z_v_true_analytic)
        M_curv_sq = gamma_vv_0 / Z_v_true_fd
        M_curv_over_2v = math.sqrt(M_curv_sq) / (2.0 * v_star)
        # Analytic threshold zero M_pole = 2 v_* verified numerically across two shrinking subthreshold offsets (1e-2 -> 1e-4)
        gamma_offset_1e2_ratio = _gamma_vv(-4.0 * v_star * v_star * (1.0 - 1.0e-2)) / gamma_vv_0
        gamma_offset_1e4_ratio = _gamma_vv(-4.0 * v_star * v_star * (1.0 - 1.0e-4)) / gamma_vv_0
        M_pole = 2.0 * v_star

        W_at_gap = float(_schwinger_W(np.array([v_star * v_star]))[0])
        w_grain_1 = float(s4_dirac_weight * W_at_gap)
        grain_total_weight = float(n_chi_val) * w_grain_1

        return {
            "N_chi": int(n_chi_val),
            "g_4": float(g_4),
            "condensed": True,
            "v_star": v_star,
            "gap_eq_resid": float(gap_resid),
            "V_eff_0": float(V_0),
            "V_eff_star": float(V_star),
            "condensation_energy": float(cond_energy),
            "Vpp_at_0": float(Vpp_0),
            "Vpp_at_star_stable": float(Vpp_star),
            "Vpp_analytic_vs_fd_rel_err": float(Vpp_fd_rel_err),
            "gamma_vv_0": float(gamma_vv_0),
            "gamma0_vs_Vpp_rel_err": float(gamma0_vs_Vpp_rel),
            "Z_v_true_slope": float(Z_v_true_fd),
            "Z_v_fd_vs_analytic_rel_err": float(Z_v_fd_vs_analytic_rel),
            "M_curv_sq": float(M_curv_sq),
            "M_curv_over_2v": float(M_curv_over_2v),
            "M_pole_threshold": float(M_pole),
            "gamma_subthreshold_1e2_ratio": float(gamma_offset_1e2_ratio),
            "gamma_subthreshold_1e4_ratio": float(gamma_offset_1e4_ratio),
            "W_at_gap": W_at_gap,
            "w_grain_per_species": w_grain_1,
            "grain_total_Ginv_weight": float(grain_total_weight),
        }

    prep_n5 = _solve_fixed_g4_prep(P26C_NCHI_UNCOND)
    prep_n9 = _solve_fixed_g4_prep(P26C_NCHI_COND_MIN)
    prep_n12 = _solve_fixed_g4_prep(P26C_NCHI_TEST)

    # Static Volovik thermodynamic zero-pressure algebra (eps - q eps' = 0; static check only, not dynamical selection!):
    V_star_12 = float(prep_n12["V_eff_star"])
    canonical_pos_4form_can_cancel = bool(V_star_12 < 0.0)
    q_star_q0_zero = math.sqrt(2.0 * V_star_12)
    volovik_q0_zero_resid = abs((0.5 * q_star_q0_zero ** 2 + V_star_12) - (q_star_q0_zero ** 2))
    q0_shift = 2.0
    q_star_volovik = math.sqrt(q0_shift * q0_shift + 2.0 * V_star_12)
    mu_star_volovik = q_star_volovik - q0_shift
    lambda_eff_volovik = (0.5 * ((q_star_volovik - q0_shift) ** 2) + V_star_12) - mu_star_volovik * q_star_volovik

    # --- 2. Hand-Off from P26A: Hybrid 1C at FIXED g_4 on OUR 5D Geometry-3 Slab ---
    c_ph_slab = float(p26a_geo3["ref_c_ph_slab"])
    c_f1_slab = float(p26a_geo3["ref_c_f1_slab"])
    qed_1a_only = float(p26a_geo3["ref_qed_1plus1"])
    fixed_g4_grain_identity_diff = abs(float(prep_n12["grain_total_Ginv_weight"]) - float(prep_n9["grain_total_Ginv_weight"]))
    c_total_1c_n9 = qed_1a_only + float(prep_n9["grain_total_Ginv_weight"])
    c_total_1c_n12 = qed_1a_only + float(prep_n12["grain_total_Ginv_weight"])
    g4_max_attractive = float(s4_dirac_weight * 4.0 * (math.pi ** 2) / abs(qed_1a_only))
    lam_over_mpl_red = math.sqrt(96.0 * (math.pi ** 2) / c_total_1c_n12) if c_total_1c_n12 > 0.0 else float("nan")
    m_pole_over_mpl_red = float(prep_n12["M_pole_threshold"]) * lam_over_mpl_red
    m_curv_over_mpl_red = math.sqrt(float(prep_n12["M_curv_sq"])) * lam_over_mpl_red
    m_pl_red_GeV = 2.435e18
    # Explicitly marked as a parametric dim-6 scale estimate (1 GeV / M_pole)^2, NOT a derived slab coupling!
    alpha_w_parametric_est_GeV = (1.0 / (m_pole_over_mpl_red * m_pl_red_GeV)) ** 2

    # --- 3. Full 16x16 Unpinned TEGR Fluctuation Matrix & Orientation-Pinning MUST-FAIL Controls ---
    eta = sp.diag(-1, 1, 1, 1)
    h_syms = list(sp.symbols("h00 h11 h22 h33 h01 h02 h03 h12 h13 h23", real=True))
    w_syms = list(sp.symbols("w01 w02 w03 w12 w13 w23", real=True))
    all16 = h_syms + w_syms
    h_mat = sp.Matrix([
        [h_syms[0], h_syms[4], h_syms[5], h_syms[6]],
        [h_syms[4], h_syms[1], h_syms[7], h_syms[8]],
        [h_syms[5], h_syms[7], h_syms[2], h_syms[9]],
        [h_syms[6], h_syms[8], h_syms[9], h_syms[3]],
    ])
    w_mat = sp.Matrix([
        [0, w_syms[0], w_syms[1], w_syms[2]],
        [-w_syms[0], 0, w_syms[3], w_syms[4]],
        [-w_syms[1], -w_syms[3], 0, w_syms[5]],
        [-w_syms[2], -w_syms[4], -w_syms[5], 0],
    ])
    de = eta * (sp.Rational(1, 2) * h_mat + w_mat)
    om_s, kz_s = sp.symbols("om kz", real=True)
    d_vec = [om_s, sp.S(0), sp.S(0), -kz_s]
    T_pw = {}
    for a in range(4):
        for mu in range(4):
            for nu in range(4):
                T_pw[(a, mu, nu)] = d_vec[mu] * de[a, nu] - d_vec[nu] * de[a, mu]
    I1 = sp.S(0)
    I2 = sp.S(0)
    for a in range(4):
        for b in range(4):
            for c in range(4):
                t_dn = eta[a, a] * T_pw[(a, b, c)]
                t_up = eta[b, b] * eta[c, c] * T_pw[(a, b, c)]
                t_sw = eta[a, a] * eta[c, c] * T_pw[(b, a, c)]
                I1 += t_dn * t_up
                I2 += t_dn * t_sw
    v_tr = [sum(T_pw[(a, a, c)] for a in range(4)) for c in range(4)]
    I3 = sum(eta[c, c] * v_tr[c] * v_tr[c] for c in range(4))
    L_tegr_16 = sp.expand(-(sp.Rational(1, 4) * I1 + sp.Rational(1, 2) * I2 - I3))

    H16_tegr = sp.Matrix(16, 16, lambda p, q: sp.diff(L_tegr_16, all16[p], all16[q]))
    lorentz_block_zero = bool(H16_tegr[10:, :] == sp.zeros(6, 16) and H16_tegr[:, 10:] == sp.zeros(16, 6))
    disp_x = sp.simplify(H16_tegr[7, 7])
    u_plus = sp.Matrix([0, 1, -1, 0] + [0] * 12)
    disp_plus = sp.simplify((u_plus.T * H16_tegr * u_plus)[0] / 2)
    c2_gw_plus = float(sp.solve(disp_plus.subs(kz_s, 1), om_s ** 2)[0])
    c2_gw_cross = float(sp.solve(disp_x.subs(kz_s, 1), om_s ** 2)[0])
    gw_kinetic_positive = bool(sp.simplify(disp_x.coeff(om_s, 2)) > 0 and sp.simplify(disp_plus.coeff(om_s, 2)) > 0)

    # MUST-FAIL Control A: Lorentz-contracted pinning -> auxiliary-field curvature signs on the 6 orientation modes
    L_pin_lor = sp.S(0)
    for a in range(4):
        for mu in range(4):
            L_pin_lor += -sp.Rational(1, 2) * P26C_LAM_PIN_KILL * eta[a, a] * eta[mu, mu] * (de[a, mu] ** 2)
    M2_lor_6 = np.array(
        [[float(-sp.diff(L_pin_lor, w_syms[p], w_syms[q])) for q in range(6)] for p in range(6)],
        dtype=np.float64,
    )
    ev_pin_lor_6 = sla.eigvalsh(M2_lor_6)
    n_neg_curv_boost_pin = int(np.sum(ev_pin_lor_6 < -0.1))
    n_pos_curv_rot_pin = int(np.sum(ev_pin_lor_6 > 0.1))

    # MUST-FAIL Control B: Euclidean crystal pinning (preserves 3D spatial rotations while breaking
    # diffeomorphism and local Lorentz invariance!) solved with INDEPENDENT Psi_T and Psi_L at BOTH k = 1 and k = 2:
    L_pin_eucl = -sp.Rational(1, 2) * P26C_LAM_PIN_KILL * sum(de[a, mu] ** 2 for a in range(4) for mu in range(4))
    M2_eucl_6 = np.array(
        [[float(-sp.diff(L_pin_eucl, w_syms[p], w_syms[q])) for q in range(6)] for p in range(6)],
        dtype=np.float64,
    )
    ev_pin_eucl_6 = sla.eigvalsh(M2_eucl_6)
    Phi_p, Psi_T, Psi_L = sp.symbols("Phi_p Psi_T Psi_L", real=True)

    def _solve_static_tl(k_val: int) -> Tuple[bool, float, float, float]:
        sub_tl = {
            om_s: 0, kz_s: k_val,
            h_syms[0]: -2 * Phi_p, h_syms[1]: -2 * Psi_T, h_syms[2]: -2 * Psi_T, h_syms[3]: -2 * Psi_L,
            **{h_syms[i]: 0 for i in range(4, 10)},
            **{w_syms[i]: 0 for i in range(6)},
        }
        L_unp = sp.expand(L_tegr_16.subs(sub_tl))
        L_pin = sp.expand((L_tegr_16 + L_pin_eucl).subs(sub_tl))
        psiL_gauge = bool(sp.diff(L_unp, Psi_L) == 0)
        gam_unp = float(sp.solve(sp.diff(L_unp, Psi_T), Psi_T)[0] / Phi_p)
        sol_tl = sp.solve([sp.diff(L_pin, Psi_T), sp.diff(L_pin, Psi_L)], [Psi_T, Psi_L])
        return psiL_gauge, gam_unp, float(sp.simplify(sol_tl[Psi_T] / Phi_p)), float(sp.simplify(sol_tl[Psi_L] / Phi_p))

    unpinned_psiL_gauge_exact, gamma_unpinned, eucl_pin_psiT_k1, eucl_pin_psiL_k1 = _solve_static_tl(1)
    _, _, eucl_pin_psiT_k2, eucl_pin_psiL_k2 = _solve_static_tl(2)

    return {
        "fixed_g4_gap_scan": {
            "g_4_fixed": float(g_4),
            "N_chi_cond_threshold": int(n_chi_cond_threshold),
            "prep_N5_uncondensed_mustfail": prep_n5,
            "prep_N9_condensed_min": prep_n9,
            "prep_N12_condensed_ref": prep_n12,
            "canonical_pos_4form_can_cancel": canonical_pos_4form_can_cancel,
            "volovik_q0_zero_q_star": float(q_star_q0_zero),
            "volovik_q0_zero_resid": float(volovik_q0_zero_resid),
            "volovik_q_star": float(q_star_volovik),
            "volovik_mu_star": float(mu_star_volovik),
            "volovik_lambda_eff_resid": float(abs(lambda_eff_volovik)),
        },
        "hybrid_1c_geo3_handoff": {
            "p26a_c_ph_slab": c_ph_slab,
            "p26a_c_f1_slab": c_f1_slab,
            "pure_1a_qed_neg_coeff": qed_1a_only,
            "fixed_g4_grain_identity_diff_N9_vs_N12": float(fixed_g4_grain_identity_diff),
            "hybrid_1c_total_Ginv_N9": float(c_total_1c_n9),
            "hybrid_1c_total_Ginv_N12": float(c_total_1c_n12),
            "g4_max_for_attractive_G": g4_max_attractive,
            "lam_grain_over_Mpl_red": float(lam_over_mpl_red),
            "M_pole_over_Mpl_red": float(m_pole_over_mpl_red),
            "M_curv_over_Mpl_red": float(m_curv_over_mpl_red),
            "alpha_w_parametric_est_GeV": float(alpha_w_parametric_est_GeV),
        },
        "fluctuations_16comp": {
            "lorentz_6modes_identically_zero": lorentz_block_zero,
            "gw_kinetic_positive": gw_kinetic_positive,
            "c2_gw_plus": c2_gw_plus,
            "c2_gw_cross": c2_gw_cross,
            "unpinned_psiL_gauge_exact": unpinned_psiL_gauge_exact,
            "gamma_ppn_unpinned": gamma_unpinned,
            "mustfail_lor_pin_n_neg_curv_boost": n_neg_curv_boost_pin,
            "mustfail_lor_pin_n_pos_curv_rot": n_pos_curv_rot_pin,
            "mustfail_lor_pin_min_curv": float(np.min(ev_pin_lor_6)),
            "mustfail_lor_pin_max_curv": float(np.max(ev_pin_lor_6)),
            "mustfail_eucl_pin_min_curv": float(np.min(ev_pin_eucl_6)),
            "mustfail_eucl_pin_psiT_k1": eucl_pin_psiT_k1,
            "mustfail_eucl_pin_psiL_k1": eucl_pin_psiL_k1,
            "mustfail_eucl_pin_psiT_k2": eucl_pin_psiT_k2,
            "mustfail_eucl_pin_psiL_k2": eucl_pin_psiL_k2,
        },
    }


def _check_p26c(c: Dict[str, Any]) -> bool:
    if not isinstance(c, dict):
        return False
    hs = c.get("diakonov_hs_identity")
    fl = c.get("hybrid_condensate_and_fluctuations")
    if not (isinstance(hs, dict) and isinstance(fl, dict)):
        return False

    if not (_is_bool(hs.get("spinor_bilinear_local_lor_exact"), True)
            and _is_bool(hs.get("spinor_bilinear_noconn_mustfail_breaks"), True)
            and _is_bool(hs.get("local_lorentz_and_diff_inv_exact"), True)
            and _is_bool(hs.get("hs_sym_saddle_and_onshell_exact"), True)
            and _in_range(hs.get("hs_dense_16comp_val_rel_err"), 0.0, 1.0e-12)
            and _in_range(hs.get("hs_dense_16comp_grad_max"), 0.0, 1.0e-8)):
        return False

    gsc = fl.get("fixed_g4_gap_scan")
    hyb = fl.get("hybrid_1c_geo3_handoff")
    f16 = fl.get("fluctuations_16comp")
    if not (isinstance(gsc, dict) and isinstance(hyb, dict) and isinstance(f16, dict)):
        return False

    if not (_in_range(gsc.get("g_4_fixed"), P26C_G4_FIXED - 1.0e-12, P26C_G4_FIXED + 1.0e-12)
            and type(gsc.get("N_chi_cond_threshold")) is int and gsc["N_chi_cond_threshold"] == 9):
        return False
    p5 = gsc.get("prep_N5_uncondensed_mustfail")
    p9 = gsc.get("prep_N9_condensed_min")
    p12 = gsc.get("prep_N12_condensed_ref")
    if not (isinstance(p5, dict) and isinstance(p9, dict) and isinstance(p12, dict)):
        return False
    v0_n5_exp = float(P26C_NCHI_UNCOND) / (16.0 * math.pi ** 2)
    vpp0_n5_exp = 1.0 / P26C_G4_FIXED - float(P26C_NCHI_UNCOND) / (4.0 * math.pi ** 2)
    if not (type(p5.get("N_chi")) is int and p5["N_chi"] == P26C_NCHI_UNCOND
            and _in_range(p5.get("g_4"), P26C_G4_FIXED - 1.0e-12, P26C_G4_FIXED + 1.0e-12)
            and _is_bool(p5.get("condensed"), False)
            and _in_range(p5.get("v_star"), -1.0e-15, 1.0e-15)
            and _in_range(p5.get("Vpp_at_0"), vpp0_n5_exp - 1.0e-12, vpp0_n5_exp + 1.0e-12)
            and _in_range(p5.get("V_eff_0"), v0_n5_exp - 1.0e-12, v0_n5_exp + 1.0e-12)):
        return False

    for pr, n_exp in ((p9, P26C_NCHI_COND_MIN), (p12, P26C_NCHI_TEST)):
        if not (type(pr.get("N_chi")) is int and pr["N_chi"] == n_exp
                and _in_range(pr.get("g_4"), P26C_G4_FIXED - 1.0e-12, P26C_G4_FIXED + 1.0e-12)
                and _is_bool(pr.get("condensed"), True)
                and _in_range(pr.get("v_star"), 0.05, 2.00)
                and _in_range(pr.get("gap_eq_resid"), 0.0, 1.0e-12)
                and _in_range(pr.get("V_eff_0"), 1.0e-3, 1.0)
                and _in_range(pr.get("V_eff_star"), 1.0e-3, 1.0)
                and _in_range(pr.get("condensation_energy"), -1.0, -1.0e-6)
                and abs(float(pr["condensation_energy"]) - (float(pr["V_eff_star"]) - float(pr["V_eff_0"]))) < 1.0e-12
                and _in_range(pr.get("Vpp_at_0"), -5.0, -1.0e-3)
                and _in_range(pr.get("Vpp_at_star_stable"), 1.0e-3, 5.0)
                and _in_range(pr.get("Vpp_analytic_vs_fd_rel_err"), 0.0, 1.0e-8)
                and _in_range(pr.get("gamma_vv_0"), 1.0e-3, 5.0)
                and _in_range(pr.get("gamma0_vs_Vpp_rel_err"), 0.0, 1.0e-10)
                and _in_range(pr.get("Z_v_true_slope"), 0.02, 2.0)
                and _in_range(pr.get("Z_v_fd_vs_analytic_rel_err"), 0.0, 1.0e-9)
                and _in_range(pr.get("M_curv_sq"), 0.05, 10.0)
                and _in_range(pr.get("M_curv_over_2v"), 1.05, 2.00)
                and _in_range(pr.get("M_pole_threshold"), 0.10, 4.00)
                and _in_range(pr.get("gamma_subthreshold_1e2_ratio"), 5.0e-3, 0.10)
                and _in_range(pr.get("gamma_subthreshold_1e4_ratio"), 1.0e-5, 2.0e-3)
                and float(pr["gamma_subthreshold_1e4_ratio"]) < 0.05 * float(pr["gamma_subthreshold_1e2_ratio"])
                and _in_range(pr.get("W_at_gap"), 0.10, 1.0)
                and _in_range(pr.get("w_grain_per_species"), 0.20, 2.0)
                and _in_range(pr.get("grain_total_Ginv_weight"), 15.99, 16.01)):
            return False
        # Recompute ALL upstream potential, gap, curvature, gamma_vv(0), Z_v_true, and pole identities directly from v_star!
        vs = float(pr["v_star"])
        x_s = vs * vs
        W_exp = float(_schwinger_W(np.array([x_s]))[0])
        gap_res_exp = abs(vs * (1.0 / P26C_G4_FIXED - (float(n_exp) / (4.0 * math.pi ** 2)) * W_exp))
        # Check gap equation FIRST before forming any radial-kernel normalization ratio!
        if (gap_res_exp > 1.0e-12
                or abs(float(pr["gap_eq_resid"]) - gap_res_exp) > 1.0e-12
                or abs(float(pr["W_at_gap"]) - W_exp) > 1.0e-12
                or abs(W_exp - 4.0 * math.pi ** 2 / (P26C_G4_FIXED * float(n_exp))) > 1.0e-10):
            return False

        def _v_eff_chk(v_val: float) -> float:
            xv = v_val * v_val
            vf = (math.exp(-xv) * (1.0 - xv) + xv * xv * float(spsp.exp1(xv))) / (16.0 * math.pi ** 2)
            return 0.5 * xv / P26C_G4_FIXED + float(n_exp) * vf

        V0_exp = float(n_exp) / (16.0 * math.pi ** 2)
        Vstar_exp = _v_eff_chk(vs)
        Vpp0_exp = 1.0 / P26C_G4_FIXED - float(n_exp) / (4.0 * math.pi ** 2)
        Vpp_exp = (float(n_exp) / (2.0 * math.pi ** 2)) * x_s * float(spsp.exp1(x_s))
        hv_c = 1.0e-3
        Vpp_fd_exp = (
            -_v_eff_chk(vs + 2.0 * hv_c) + 16.0 * _v_eff_chk(vs + hv_c) - 30.0 * Vstar_exp
            + 16.0 * _v_eff_chk(vs - hv_c) - _v_eff_chk(vs - 2.0 * hv_c)
        ) / (12.0 * hv_c * hv_c)
        Vpp_fd_rel_exp = abs(Vpp_exp - Vpp_fd_exp) / abs(Vpp_exp)
        Z_exp = (float(n_exp) / (8.0 * math.pi ** 2)) * (float(spsp.exp1(x_s)) - (2.0 / 3.0) * math.exp(-x_s))
        g0_rel_exp = abs(float(pr["gamma_vv_0"]) - float(pr["Vpp_at_star_stable"])) / abs(float(pr["Vpp_at_star_stable"]))
        z_rel_exp = abs(float(pr["Z_v_true_slope"]) - Z_exp) / abs(Z_exp)
        g0_eval = _njl_gamma_vv_eval(n_exp, vs, 0.0, g_4=P26C_G4_FIXED)
        if not (math.isfinite(g0_eval) and g0_eval > 1.0e-6):
            return False
        sub_1e2_exp = _njl_gamma_vv_eval(n_exp, vs, -4.0 * x_s * (1.0 - 1.0e-2), g_4=P26C_G4_FIXED) / g0_eval
        sub_1e4_exp = _njl_gamma_vv_eval(n_exp, vs, -4.0 * x_s * (1.0 - 1.0e-4), g_4=P26C_G4_FIXED) / g0_eval
        if (abs(float(pr["V_eff_0"]) - V0_exp) > 1.0e-12
                or abs(float(pr["V_eff_star"]) - Vstar_exp) > 1.0e-12
                or abs(float(pr["Vpp_at_0"]) - Vpp0_exp) > 1.0e-12
                or abs(float(pr["Vpp_at_star_stable"]) - Vpp_exp) > 1.0e-10
                or abs(float(pr["Vpp_analytic_vs_fd_rel_err"]) - Vpp_fd_rel_exp) > 1.0e-12
                or abs(float(pr["gamma_vv_0"]) - Vpp_exp) > 1.0e-10
                or abs(float(pr["gamma0_vs_Vpp_rel_err"]) - g0_rel_exp) > 1.0e-12
                or z_rel_exp > 1.0e-9
                or abs(float(pr["Z_v_fd_vs_analytic_rel_err"]) - z_rel_exp) > 1.0e-12
                or abs(float(pr["gamma_subthreshold_1e2_ratio"]) - sub_1e2_exp) > 1.0e-10
                or abs(float(pr["gamma_subthreshold_1e4_ratio"]) - sub_1e4_exp) > 1.0e-10
                or abs(float(pr["M_curv_sq"]) - float(pr["gamma_vv_0"]) / float(pr["Z_v_true_slope"])) > 1.0e-10
                or abs(float(pr["M_curv_over_2v"]) - math.sqrt(float(pr["M_curv_sq"])) / (2.0 * vs)) > 1.0e-10
                or abs(float(pr["M_pole_threshold"]) - 2.0 * vs) > 1.0e-12
                or abs(float(pr["grain_total_Ginv_weight"]) - float(n_exp) * float(pr["w_grain_per_species"])) > 1.0e-10):
            return False

    V12 = float(p12["V_eff_star"])
    q_z_exp = math.sqrt(2.0 * V12)
    q_s_exp = math.sqrt(4.0 + 2.0 * V12)
    if not (_is_bool(gsc.get("canonical_pos_4form_can_cancel"), False)
            and _in_range(gsc.get("volovik_q0_zero_q_star"), 0.05, 5.0)
            and abs(float(gsc["volovik_q0_zero_q_star"]) - q_z_exp) < 1.0e-12
            and _in_range(gsc.get("volovik_q0_zero_resid"), 0.0, 1.0e-12)
            and _in_range(gsc.get("volovik_q_star"), 1.0, 10.0)
            and abs(float(gsc["volovik_q_star"]) - q_s_exp) < 1.0e-12
            and _in_range(gsc.get("volovik_mu_star"), 1.0e-5, 1.0)
            and abs(float(gsc["volovik_mu_star"]) - (q_s_exp - 2.0)) < 1.0e-12
            and _in_range(gsc.get("volovik_lambda_eff_resid"), 0.0, 1.0e-12)):
        return False

    diff_9_12_exp = abs(float(p12["grain_total_Ginv_weight"]) - float(p9["grain_total_Ginv_weight"]))
    if not (_in_range(hyb.get("p26a_c_ph_slab"), -40.0, -5.0)
            and _in_range(hyb.get("p26a_c_f1_slab"), 1.5, 20.0)
            and _in_range(hyb.get("pure_1a_qed_neg_coeff"), -35.0, -1.0)
            and _in_range(hyb.get("fixed_g4_grain_identity_diff_N9_vs_N12"), 0.0, 1.0e-10)
            and abs(float(hyb["fixed_g4_grain_identity_diff_N9_vs_N12"]) - diff_9_12_exp) < 1.0e-12
            and _in_range(hyb.get("hybrid_1c_total_Ginv_N9"), 0.5, 50.0)
            and _in_range(hyb.get("hybrid_1c_total_Ginv_N12"), 0.5, 50.0)
            and abs(float(hyb["hybrid_1c_total_Ginv_N9"]) - (float(hyb["pure_1a_qed_neg_coeff"]) + float(p9["grain_total_Ginv_weight"]))) < 1.0e-10
            and abs(float(hyb["hybrid_1c_total_Ginv_N12"]) - (float(hyb["pure_1a_qed_neg_coeff"]) + float(p12["grain_total_Ginv_weight"]))) < 1.0e-10
            and _in_range(hyb.get("g4_max_for_attractive_G"), 6.0, 50.0)
            and _in_range(hyb.get("lam_grain_over_Mpl_red"), 1.0, 50.0)
            and abs(float(hyb["lam_grain_over_Mpl_red"]) - math.sqrt(96.0 * math.pi ** 2 / float(hyb["hybrid_1c_total_Ginv_N12"]))) < 1.0e-10
            and _in_range(hyb.get("M_pole_over_Mpl_red"), 1.0, 50.0)
            and abs(float(hyb["M_pole_over_Mpl_red"]) - float(p12["M_pole_threshold"]) * float(hyb["lam_grain_over_Mpl_red"])) < 1.0e-10
            and _in_range(hyb.get("M_curv_over_Mpl_red"), 1.0, 60.0)
            and abs(float(hyb["M_curv_over_Mpl_red"]) - math.sqrt(float(p12["M_curv_sq"])) * float(hyb["lam_grain_over_Mpl_red"])) < 1.0e-10
            and _in_range(hyb.get("alpha_w_parametric_est_GeV"), 1.0e-42, 1.0e-30)
            and abs(float(hyb["alpha_w_parametric_est_GeV"]) - (1.0 / (float(hyb["M_pole_over_Mpl_red"]) * 2.435e18)) ** 2) / float(hyb["alpha_w_parametric_est_GeV"]) < 1.0e-10):
        return False

    pin_curv = 2.0 * P26C_LAM_PIN_KILL
    if not (_is_bool(f16.get("lorentz_6modes_identically_zero"), True)
            and _is_bool(f16.get("gw_kinetic_positive"), True)
            and _in_range(f16.get("c2_gw_plus"), 1.0 - 1.0e-12, 1.0 + 1.0e-12)
            and _in_range(f16.get("c2_gw_cross"), 1.0 - 1.0e-12, 1.0 + 1.0e-12)
            and _is_bool(f16.get("unpinned_psiL_gauge_exact"), True)
            and _in_range(f16.get("gamma_ppn_unpinned"), 1.0 - 1.0e-12, 1.0 + 1.0e-12)
            and type(f16.get("mustfail_lor_pin_n_neg_curv_boost")) is int
            and type(f16.get("mustfail_lor_pin_n_pos_curv_rot")) is int
            and f16["mustfail_lor_pin_n_neg_curv_boost"] == 3
            and f16["mustfail_lor_pin_n_pos_curv_rot"] == 3
            and _in_range(f16.get("mustfail_lor_pin_min_curv"), -pin_curv - 1.0e-12, -pin_curv + 1.0e-12)
            and _in_range(f16.get("mustfail_lor_pin_max_curv"), pin_curv - 1.0e-12, pin_curv + 1.0e-12)
            and _in_range(f16.get("mustfail_eucl_pin_min_curv"), pin_curv - 1.0e-12, pin_curv + 1.0e-12)
            and _in_range(f16.get("mustfail_eucl_pin_psiT_k1"), 8.0 / 7.0 - 1.0e-12, 8.0 / 7.0 + 1.0e-12)
            and _in_range(f16.get("mustfail_eucl_pin_psiL_k1"), -1.0e-12, 1.0e-12)
            and _in_range(f16.get("mustfail_eucl_pin_psiT_k2"), 32.0 / 31.0 - 1.0e-12, 32.0 / 31.0 + 1.0e-12)
            and _in_range(f16.get("mustfail_eucl_pin_psiL_k2"), -1.0e-12, 1.0e-12)):
        return False
    return True


def run_p26c(p26a_result: Dict[str, Any]) -> Dict[str, Any]:
    hs = _p26c_diakonov_hs_identity()
    fl = _p26c_gap_equation_hybrid_and_fluctuations(
        p26a_result["geo3_5d_kk_induced"],
        p26a_result["s4_heat_kernel"]["species_weights"]["dirac_4comp"]["G_weight"],
    )
    res: Dict[str, Any] = {
        "diakonov_hs_identity": hs,
        "hybrid_condensate_and_fluctuations": fl,
        "passed": False,
    }
    res["passed"] = _check_p26c(res)
    return res


# =============================================================================
# SHARED OFFLINE VALIDATOR & RECORD EVALUATION
# =============================================================================

def validate_results(p26a: Dict[str, Any], p26b: Dict[str, Any], p26c: Dict[str, Any]) -> bool:
    if not (_check_p26a(p26a) and _check_p26b(p26b) and _check_p26c(p26c)):
        return False
    if not (_is_bool(p26a.get("passed"), True) and _is_bool(p26b.get("passed"), True) and _is_bool(p26c.get("passed"), True)):
        return False
    # Cross-module handoff integrity: verify P26C received P26A's exact Geo-3 slab & S^4 Dirac weights!
    g3_a = p26a["geo3_5d_kk_induced"]
    g_dirac_a = float(p26a["s4_heat_kernel"]["species_weights"]["dirac_4comp"]["G_weight"])
    gsc_c = p26c["hybrid_condensate_and_fluctuations"]["fixed_g4_gap_scan"]
    hyb_c = p26c["hybrid_condensate_and_fluctuations"]["hybrid_1c_geo3_handoff"]
    if (abs(float(g3_a["ref_c_ph_slab"]) - float(hyb_c["p26a_c_ph_slab"])) > 1.0e-12
            or abs(float(g3_a["ref_c_f1_slab"]) - float(hyb_c["p26a_c_f1_slab"])) > 1.0e-12
            or abs(float(g3_a["ref_qed_1plus1"]) - float(hyb_c["pure_1a_qed_neg_coeff"])) > 1.0e-12):
        return False
    # Verify upstream w_grain_per_species == G_Dirac * W(v_*^2) for BOTH condensed preparations (N=9 and N=12)!
    for pk in ("prep_N9_condensed_min", "prep_N12_condensed_ref"):
        pr = gsc_c[pk]
        if abs(float(pr["w_grain_per_species"]) - g_dirac_a * float(pr["W_at_gap"])) > 1.0e-10:
            return False
    if abs(float(hyb_c["g4_max_for_attractive_G"]) - g_dirac_a * 4.0 * math.pi ** 2 / abs(float(hyb_c["pure_1a_qed_neg_coeff"]))) > 1.0e-10:
        return False
    return True


def evaluate_record_valid(record: Dict[str, Any]) -> bool:
    if not isinstance(record, dict):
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
    if not isinstance(mods, dict) or set(mods.keys()) != {"P26A", "P26B", "P26C"}:
        return False
    return validate_results(mods["P26A"], mods["P26B"], mods["P26C"])


def format_stdout_summary(record: Dict[str, Any]) -> str:
    a = record["modules"]["P26A"]
    b = record["modules"]["P26B"]
    c = record["modules"]["P26C"]

    s4w = a["s4_heat_kernel"]["species_weights"]
    co = a["cutoff_comparison"]
    pv = co["covariant_pv_pass"]
    b6 = co["fixed_3d_box_mustfail_k6"]
    sm = co["smooth_3d_restframe_mustfail"]
    g3 = a["geo3_5d_kk_induced"]

    cp = b["cartan_palatini_vs_cosserat"]
    lat = b["discrete_grain_isotropy"]

    hs = c["diakonov_hs_identity"]
    gsc = c["hybrid_condensate_and_fluctuations"]["fixed_g4_gap_scan"]
    p5 = gsc["prep_N5_uncondensed_mustfail"]
    p9 = gsc["prep_N9_condensed_min"]
    p12 = gsc["prep_N12_condensed_ref"]
    hyb = c["hybrid_condensate_and_fluctuations"]["hybrid_1c_geo3_handoff"]
    f16 = c["hybrid_condensate_and_fluctuations"]["fluctuations_16comp"]

    lines: List[str] = [
        "=== PROBE 26 (STAGE 3, MYSTERY #1, v5): CONDITIONAL EFT TESTS FOR 4D-GRAIN ORIGIN OF TEGR, xi=1, & G (1A vs 1B vs 1C) ===",
        f"version={record['probe_version']} | sha256={record['script_sha256'][:16]} | warnings={record['warnings_count']} | "
        f"passed={record['n_passed']}/{record['n_total']} | all_exec_ok={record['all_modules_executed_ok']} | run_valid={record['run_valid']}",
        "Scope: conditional EFT identities & kill-walls (P26B assumes SO(3,1) link & parametric 8piG; P26C takes TEGR coeffs & analytic p^2+4v*^2 factor; link origin, absolute G & two-mouth free fall remain open).",
        "",
        f"[P26A] PASS={a['passed']} | S^4 heat-kernel G weights (s=0,conf,Dirac,Proca,Maxw) = "
        f"({s4w['scalar_minimal']['G_weight']:+.6f}, {s4w['scalar_conformal']['G_weight']:+.6f}, "
        f"{s4w['dirac_4comp']['G_weight']:+.6f}, {s4w['proca_3dof']['G_weight']:+.6f}, {s4w['maxwell_2dof']['G_weight']:+.6f}) "
        f"[tau_conv={a['s4_heat_kernel']['max_tau_conv_err']:.2e}]",
        f"  Local-clock PV PASS: q0=sqrt(g)={pv['q0_exact_sqrtg']} q2=TEGR={pv['q2_exact_tegr']} "
        f"ratios=({pv['q2_ratios']['PP']:.1f},{pv['q2_ratios']['PS']:+.1f},{pv['q2_ratios']['SS']:+.1f},{pv['q2_ratios']['hx']:+.1f},{pv['q2_ratios']['hxy']:+.1f}) "
        f"gamma={pv['gamma_ppn']:.6f} log43={pv['pv_hxy_matches_analytic_log43']} vsS4_rel={pv['pv_vs_s4_rel_err']:.2e} (quad2D={pv['sym_vs_quad2d_max_err']:.2e})",
        f"  Fixed-grid MUST-FAIL (K=6 wrapped box, K6_PT2_vs_mat={co['pt2_vs_symplectic_mat_max_rel_err']:.2e}): "
        f"w_vac={b6['w_vac_measured']:+.4f} q0(hx/hxy)={b6['q0_hx_over_hxy']:.4f} "
        f"wrapped_SS(q2/q1)={b6['wrapped_box_ss_q2_over_q1']:.4f} dq1(hx/hxy)={b6['hx_over_hxy_q1']:+.4f}",
        f"  Smooth 3D rest-frame MUST-FAIL (mean-p Gaussian, q2_conv={sm['q2_scaling_conv_err']:.2e}): "
        f"q0(hx/hxy)={sm['q0_ratios']['hx']:.4f} PS/hxy={sm['ps_over_hxy_wrong_sign']:+.3f} (WRONG SIGN!) "
        f"proj_PS_2SS={sm['projected_scalar_ratio_broken']:.4f} hx/hxy={sm['hx_over_hxy_broken']:+.4f}",
        f"  5D Geo-3 smooth-envelope KK (Lam=4, sum grid={g3['grid_conv_rel']:.2e} box={g3['box_conv_rel']:.2e}): "
        f"M1_ph={g3['M1_ph_slab']:.4f} m1_f={g3['m1_f_slab']:.4f} | c_ph={g3['ref_c_ph_slab']:+.4f} c_f1={g3['ref_c_f1_slab']:+.4f} "
        f"-> QED(1+1)={g3['ref_qed_1plus1']:+.4f} (NEG!) Nf_crit={g3['ref_Nf_crit']:.4f} | "
        f"dlnMpl2/dlnH(Nf=4)={g3['slab_backreaction_nf4_dln_mpl2_dln_h']:+.4f} (grid={g3['slab_backreaction_grid_conv_rel']:.2e}, box={g3['slab_backreaction_box_conv_rel']:.2e})",
        "",
        f"[P26B] PASS={b['passed']} | Torsion->TEGR unique={cp['tegr_unique_lock_from_cosserat']} "
        f"(TEGR gamma={cp['tegr_gamma_ppn']:.4f}, kBB={cp['tegr_boost_stiffness_kBB']:.1f} | "
        f"Lor_c111 MUST-FAIL kBB={cp['lorentz_c111_mustfail_kBB']:+.1f} gamma={cp['lorentz_c111_mustfail_gamma_ppn']:+.4f} | "
        f"c3=+1 gamma={cp['c3_pos_mustfail_gamma_ppn']:.4f})",
        f"  Cartan-Palatini SO(3,1): curved_R_eq={cp['curved_cartan_eq_metric_exact']} curved_Dirac_compat={cp['curved_dirac_compat_exact']} "
        f"24eq={cp['cartan_palatini_24eq_solved']} vac_xi1_K0={cp['vacuum_xi1_all_24_K_zero']} EC_4f={cp['einstein_cartan_4f_exact']} (J5_0^2={cp['einstein_cartan_4f_coeff_over_8piG']:+.4f}*8piG)",
        f"  SO(3,1) YM Link-Inertia MUST-FAIL: 18x18 kinetic signature=({cp['ym_link_inertia_mustfail_n_pos']}+, {cp['ym_link_inertia_mustfail_n_neg']}-) "
        f"[eigs {cp['ym_link_inertia_min_eig']:+.1f} .. {cp['ym_link_inertia_max_eig']:+.1f} -> UNBOUNDED GHOST!]",
        f"  3D Bond-Shell Isotropy: SC MUST-FAIL A_Z={lat['sc_cubic_mustfail']['zener_A']:.4f} split={lat['sc_cubic_mustfail']['k_small_trans_split_rel']:.4f} | "
        f"FCC MUST-FAIL A_Z={lat['fcc_cubic_mustfail']['zener_A']:.4f} split={lat['fcc_cubic_mustfail']['k_small_trans_split_rel']:.4f} | "
        f"Ico12 PASS A_Z={lat['icosahedral_12_pass']['zener_A']:.8f} aniso={lat['icosahedral_12_pass']['aniso_l4_rel']:.2e} | "
        f"Fib200_shell A_Z={lat['fibonacci_shell_approx_pass']['zener_A']:.6f}",
        "",
        f"[P26C] PASS={c['passed']} | Diakonov HS: spinor_cov={hs['spinor_bilinear_local_lor_exact']} (noconn_fail={hs['spinor_bilinear_noconn_mustfail_breaks']}) "
        f"Lor+Diff={hs['local_lorentz_and_diff_inv_exact']} sym_HS={hs['hs_sym_saddle_and_onshell_exact']} dense16={hs['hs_dense_16comp_val_rel_err']:.2e} grad16={hs['hs_dense_16comp_grad_max']:.2e}",
        f"  Fixed-g4 NJL Scan (g4=pi^2/2, N_cond={gsc['N_chi_cond_threshold']}): N5 MUST-FAIL cond={p5['condensed']} (V''0={p5['Vpp_at_0']:+.4f}) | "
        f"N9 v*={p9['v_star']:.5f} (tot={p9['grain_total_Ginv_weight']:+.4f}) | N12 v*={p12['v_star']:.5f} (tot={p12['grain_total_Ginv_weight']:+.4f}, "
        f"Z_true={p12['Z_v_true_slope']:.5f}, M_curv/2v*={p12['M_curv_over_2v']:.4f}, sub2v={p12['gamma_subthreshold_1e2_ratio']:.3e}->{p12['gamma_subthreshold_1e4_ratio']:.3e}) | "
        f"Volovik q0=0:{gsc['volovik_q0_zero_q_star']:.4f} (res={gsc['volovik_q0_zero_resid']:.1e})",
        f"  1C Hybrid on P26A Geo-3: pure_1A={hyb['pure_1a_qed_neg_coeff']:+.4f} + fixed_g4({p12['grain_total_Ginv_weight']:+.4f}) "
        f"= {hyb['hybrid_1c_total_Ginv_N12']:+.4f} (POS! N9vN12_diff={hyb['fixed_g4_grain_identity_diff_N9_vs_N12']:.1e}, g4_max={hyb['g4_max_for_attractive_G']:.2f}) | "
        f"Lam/Mpl={hyb['lam_grain_over_Mpl_red']:.3f} M_pole/Mpl={hyb['M_pole_over_Mpl_red']:.3f} param_est_aw={hyb['alpha_w_parametric_est_GeV']:.2e}",
        f"  16-comp Spectrum: 6Lor_zero={f16['lorentz_6modes_identically_zero']} c_GW^2=({f16['c2_gw_plus']:.6f},{f16['c2_gw_cross']:.6f}) "
        f"PsiL_gauge={f16['unpinned_psiL_gauge_exact']} gamma={f16['gamma_ppn_unpinned']:.6f} | "
        f"MUST-FAIL LorPin=({f16['mustfail_lor_pin_n_neg_curv_boost']} neg aux curv, {f16['mustfail_lor_pin_min_curv']:+.3f}) "
        f"EuclPin=(PsiL=0, PsiT/Phi k1={f16['mustfail_eucl_pin_psiT_k1']:.6f} k2={f16['mustfail_eucl_pin_psiT_k2']:.6f})",
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    t0 = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught_warnings:
        warnings.simplefilter("always")
        p26a = run_p26a()
        p26b = run_p26b()
        p26c = run_p26c(p26a)
    elapsed = time.perf_counter() - t0
    warnings_count = len(caught_warnings)

    n_passed = sum(1 for m in (p26a, p26b, p26c) if m.get("passed") is True)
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
            "P26A": p26a,
            "P26B": p26b,
            "P26C": p26c,
        },
    }
    record["run_valid"] = bool(validate_results(p26a, p26b, p26c) and warnings_count == 0)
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
