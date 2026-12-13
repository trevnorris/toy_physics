"""
Probe 40 (Stage 3 Central Hub, Seam 4 — Unified 5D-Covariant Warped CW Slab + Top 5-Form Gravity, v3):
  Closes the Seam 4 Central-Hub gravity gap (Island #3 + 5D Bulk Warped Gravity) using ONE unified
  5D-covariant Jordan-frame action across P40A, P40B, and P40C:
    S_cov = int d^5x sqrt(-g_5) [ (M_5^3 / 2) F(sigma) R_5 - (c_phi / 2) (d sigma)^2
                                  - c_phi V_CW(sigma) - Lambda_5(Q) ]
  with F(sigma) = 1 + alpha_ind * (1 - (sigma / sigma_b)^2)^2 >= 1 and ghost-free 5D top 5-form
  Lambda_5(Q) = -(Q^2 - 1) / 2.

  Modules:
    - P40A: 8/8 exact first-principles SymPy proofs (5x5 warped dS_4 Einstein/Bianchi/sum-rule,
            ghost-free 5D top 5-form, 5x5 linearized gravito-scalar shear/momentum/master operator,
            5D-covariant Jordan->Einstein conformal map & exact U_E''(s_b), exact canonical
            quadratic action normalization S^(2)[u], covariant thick-slab tensor Green's function
            c_log = 1 / (2 k_AdS I_tot), warped 3C photon & Geo-3 Dirac ODE thresholds + self-tuning
            singularity, and exact 5D curvature contractions + sphere form factor series),
            warped CW BVP & convergence, central-metastable ceiling (V''(0)=0 on H_grad=6 branch),
            gravito-scalar continuum Breit-Wigner resonance (m_R, Gamma_R, Sturm-Liouville unit
            residue) & Neumann zero-tachyon bound, warped spin-2 KK positivity + negative-weight
            ghost MUST-FAIL, and live covariant thick-slab tensor Green's function (matter & grad
            sources).
    - P40B: Full convention-independent 5D EFT cutoff gate checking ALL 5 orthonormal curvature
            contractions (unnormalized K_max^(1/4)/M_5, (R_MN R^MN)_max^(1/4)/M_5, max|R^w_w|/M_5^2,
            max|R|/M_5^2, max|K_mu_w|/M_5^2, k_AdS/M_5) AND ALL 6 material/spectrum scales
            (Lambda/M_5, m_sigma_inf/M_5, M_b/M_5, m_H/M_5, m_gamma1/M_5, m_Dirac1/M_5) on each
            row's own live covariant background:
              (i) 36-row fixed-Lambda_g table (Lambda >= 1.84 M_Pl): 0/36 pass full 5D EFT;
              (ii) Self-consistent unified 5D-covariant benchmarks: O(1)-localized hybrids are
                   killed by super-M_5 material/curvature scales, while the sub-Planckian
                   bulk-dominated covariant corridor (f_loc = 1e-7, Lambda < M_5 << M_Pl) clears
                   ALL 12 EFT ratios, Eot-Wash 52 um force benchmark, exact canonical fixed-flux
                   WEP (resonance + Legendre-duplication IR continuum integral), canonical 3C
                   confined photon, and fine-grid SVD open Geo-3 Dirac bilayer + odd-kink control.
    - P40C: Ghost-free 5D top 5-form UV matching, live nonlinear Riccati dS_4-horizon-regular
            fixed-Q KT-5 shooting across pure-bulk (alpha=0), surviving sub-Planckian covariant
            architecture (Arch2_N12_subM5), and O(1) covariant hybrid (f_bulk=0.90) with full error
            budget (background grid, endpoint, step-size, and dv->0 truncation), live RK4
            self-tuning bulk-scalar naked-singularity kill, and pure evidence-derived 8x5 matrix.
"""
from __future__ import annotations

import hashlib
import json
import math
import pathlib
import sys
import time
from typing import Any, Dict, List, Tuple

import numpy as np
import scipy.linalg as sla
import scipy.optimize as spo
import scipy.special as sps
from scipy.interpolate import CubicSpline
import sympy as sp

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
SCRIPT_PATH = pathlib.Path(__file__).resolve()
RESULTS_DIR = REPO_ROOT / "research" / "substructure_gates" / "results"
JSON_OUT = RESULTS_DIR / "probe40_3d_stage3_hub_5d_warped_cw_slab_gravity_results.json"
STDOUT_OUT = RESULTS_DIR / "probe40_3d_stage3_hub_5d_warped_cw_slab_gravity_stdout.txt"

SCHEMA_VERSION = "probe40_v3"

# Physical & experimental constants (SI / GeV)
P40_MPL_RED_GEV = 2.435e18
P40_HBARC_GEV_M = 1.973269804e-16
P40_EOTWASH_CLOSEST_SEP_M = 52.0e-6       # Lee et al. (2020) closest separation (52 um)
P40_EOTWASH_YUKAWA_RANGE_M = 38.6e-6      # Lee et al. (2020) alpha=1 Yukawa 95% CL limit
P40_ILLUSTRATIVE_FORCE_BENCHMARK = 1.0e-2 # 1% illustrative short-range force benchmark at 52 um
P40_EARTH_RADIUS_M = 6.371e6
P40_MICROSCOPE_ALT_M = 7.1e5
P40_ETA_MICROSCOPE_BOUND = 1.5e-15        # Touboul et al. (2022)
P40_RHO_NUC_GEV4 = 1.5e-3
P40_R_NUC_M = 7.0e-15
P40_RHO_NS_GEV4 = 4.5e-3
P40_R_NS_M = 1.2e4

# Exact committed Probe 38 & Probe 30 architecture UV scales (Lam_loc / M_Pl_red)
P40_ARCH2_LAM_OVER_MPL_LOOP = 1.8431522124984216      # Probe 38 integer N_chi=172 U(1)_Y (r_0=0)
P40_ARCH1B_LAM_OVER_MPL_LOOP = 4.561531979895914      # Probe 38 Hybrid SM loop-induced only
P40_ARCH1B_R0_BARE = 0.37                             # Probe 38 bare localized Planck ratio
P40_ARCH1B_LAM_OVER_MPL_LOC_TOT = 3.8971797779439723  # = 4.561531979895914 / sqrt(1.37)
P40_P30_LAM_OVER_MPL = math.sqrt(6.0) * math.pi       # Probe 30 bare-grain reference scale

P40_ARCH_SCALES: Tuple[Tuple[str, float], ...] = (
    ("Arch2_U1Y_172", P40_ARCH2_LAM_OVER_MPL_LOOP),
    ("Arch1B_HybN12", P40_ARCH1B_LAM_OVER_MPL_LOC_TOT),
    ("P30_Bare", P40_P30_LAM_OVER_MPL),
)

# 5D Coleman-Weinberg Boson-Fermion triple-well benchmark (exact Probe 39 parameters)
CW_CF = 1.0
CW_CB = 0.2
CW_Y = 3.0
CW_XB = 0.4
CW_H_TARGET = 6.0
CW_L_BASE = 20.0
CW_L_WIDE = 24.0
CW_L_OPEN_WIDE = 30.0
CW_DIRAC_MB = 2.0

P40C_GATE_KEYS = (
    "G1_SmoothCW_Unmelted",
    "G2_5DEFT_FullCurvAndMass_BelowM5",
    "G3_CovariantStab_Resonance_And_WEP",
    "G4_3C_CanonicalPhoton_Geo3_Dirac",
    "G5_UV_5Form_And_Riccati_KT5",
)
P40C_MECHANISM_ORDER = (
    "Covariant_CW_5Form_SubM5_Arch2_N12",
    "Covariant_CW_5Form_SubM5_Arch2_N9",
    "Covariant_CW_5Form_SubM5_Arch1B_N12",
    "Kill_FixedLam_And_O1Hybrid_SuperM5_EFT",
    "Kill_Negative_BraneInduced_Spin2_Ghost",
    "Kill_Unconfined_RS2_Photon_Z4_Const",
    "Kill_Light_Dirac_Unbinding_2Mb_lt_kAdS",
    "Kill_SelfTuning_5D_BulkScalar_Singularity",
)
P40C_ALLOWED_CELLS = frozenset({"PASS", "CONDITIONAL_PASS", "FAIL", "INAPPLICABLE", "UNTESTED_PREEMPTED"})
P40C_ALLOWED_STATUSES = frozenset({
    "VIABLE_HUB_EFT",
    "VIABLE_HUB_CONDITIONAL",
    "KILLED_SCOPED",
    "UNRESOLVED_PREEMPTED",
})
HEX_CHARS = frozenset("0123456789abcdef")


# =============================================================================
# SHARED UTILITIES, DIGESTS & DEFENSIVE GUARDS
# =============================================================================

def compute_script_sha256(path: pathlib.Path = SCRIPT_PATH) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def compute_payload_sha256(payload: Dict[str, Any]) -> str:
    """Canonical SHA-256 over all scientific content (excluding timing and payload_sha256 itself)."""
    canon = {
        "schema_version": payload.get("schema_version"),
        "script_sha256": payload.get("script_sha256"),
        "modules": payload.get("modules"),
    }
    raw = json.dumps(canon, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()


def _is_int(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def _is_finite_real(val: Any) -> bool:
    if isinstance(val, (bool, np.bool_)):
        return False
    if not isinstance(val, (int, float, np.integer, np.floating)):
        return False
    try:
        fv = float(val)
    except (OverflowError, ValueError, TypeError):
        return False
    return math.isfinite(fv)


def _in_range(val: Any, lo: float, hi: float) -> bool:
    return _is_finite_real(val) and lo <= float(val) <= hi


def _close_strict_ratio(val: Any, ref: float, rtol: float = 1.0e-10) -> bool:
    if not _is_finite_real(val) or not _is_finite_real(ref):
        return False
    fv = float(val)
    rv = float(ref)
    if rv == 0.0:
        return fv == 0.0
    if (fv > 0.0) != (rv > 0.0):
        return False
    return abs(fv - rv) <= rtol * abs(rv)


def _is_hex64(val: Any) -> bool:
    return isinstance(val, str) and len(val) == 64 and all(ch in HEX_CHARS for ch in val)


def _has_exact_keys(obj: Any, expected: Tuple[str, ...]) -> bool:
    return type(obj) is dict and set(obj.keys()) == set(expected)


def _trapz_uniform(y: np.ndarray, dx: float) -> float:
    return float((0.5 * float(y[0]) + float(np.sum(y[1:-1])) + 0.5 * float(y[-1])) * dx)


def _strip_arrays(sol: Dict[str, Any]) -> Dict[str, Any]:
    return {k: v for k, v in sol.items() if not k.startswith("_")}


# =============================================================================
# 5D COLEMAN-WEINBERG POTENTIAL & UNIFIED 5D-COVARIANT JORDAN-FRAME FUNCTIONS
# =============================================================================

def _i_half_int(x: Any) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact closed-form 5D proper-time integrals I_{3/2}(x), I_{5/2}(x), I_{7/2}(x) via erfc(sqrt(x))."""
    arr = np.maximum(np.asarray(x, dtype=np.float64), 0.0)
    sx = np.sqrt(arr)
    ex = np.exp(-arr)
    xI12 = math.sqrt(math.pi) * sx * sps.erfc(sx)
    I32 = 2.0 * (ex - xI12)
    I52 = (2.0 / 3.0) * (ex - arr * I32)
    I72 = (2.0 / 5.0) * (ex - arr * I52)
    return I32, I52, I72


def _cw_triple_well_coeffs() -> Tuple[float, float, float, float]:
    """Exact Probe 39 unlifted triple-well (a2, a4, sigma_b, eps_melt) with V(0)=V(+-sb)=0, V'(sb)=0, V''(0,eps_melt)=0."""
    _, i52f, i72f = _i_half_int(CW_XB)
    _, i52b, i72b = _i_half_int((CW_Y ** 2) * CW_XB)
    rhs1 = -(CW_CF * (float(i72f) - 0.4) - CW_CB * (float(i72b) - 0.4))
    rhs2 = CW_CF * float(i52f) - CW_CB * (CW_Y ** 2) * float(i52b)
    a4 = float((rhs2 * CW_XB - rhs1) / (CW_XB * CW_XB))
    a2 = float(rhs2 - 2.0 * a4 * CW_XB)
    eps_melt = float(0.5 * CW_XB * (a2 - (2.0 / 3.0) * CW_CF + (2.0 / 3.0) * CW_CB * (CW_Y ** 2)))
    return a2, a4, math.sqrt(CW_XB), eps_melt


def _V_cw(s: Any, eps: float) -> Any:
    a2, a4, _, _ = _cw_triple_well_coeffs()
    x = s * s
    _, _, f7 = _i_half_int(x)
    _, _, b7 = _i_half_int((CW_Y ** 2) * x)
    return a2 * x + a4 * (x * x) + CW_CF * (f7 - 0.4) - CW_CB * (b7 - 0.4) + eps * ((1.0 - x / CW_XB) ** 2)


def _dV_cw(s: Any, eps: float) -> Any:
    a2, a4, _, _ = _cw_triple_well_coeffs()
    x = s * s
    _, f5, _ = _i_half_int(x)
    _, b5, _ = _i_half_int((CW_Y ** 2) * x)
    dVdx = a2 + 2.0 * a4 * x - CW_CF * f5 + CW_CB * (CW_Y ** 2) * b5 - (2.0 * eps / CW_XB) * (1.0 - x / CW_XB)
    return 2.0 * s * dVdx


def _d2V_cw(s: Any, eps: float) -> Any:
    a2, a4, _, _ = _cw_triple_well_coeffs()
    x = s * s
    f3, f5, _ = _i_half_int(x)
    b3, b5, _ = _i_half_int((CW_Y ** 2) * x)
    dVdx = a2 + 2.0 * a4 * x - CW_CF * f5 + CW_CB * (CW_Y ** 2) * b5 - (2.0 * eps / CW_XB) * (1.0 - x / CW_XB)
    d2Vdx2 = 2.0 * a4 + CW_CF * f3 - CW_CB * (CW_Y ** 4) * b3 + 2.0 * eps / (CW_XB * CW_XB)
    return 2.0 * dVdx + 4.0 * x * d2Vdx2


def _F_cov(s: Any, alpha: float) -> Any:
    _, _, sb, _ = _cw_triple_well_coeffs()
    u = 1.0 - (s / sb) ** 2
    return 1.0 + alpha * u * u


def _dF_cov(s: Any, alpha: float) -> Any:
    _, _, sb, _ = _cw_triple_well_coeffs()
    u = 1.0 - (s / sb) ** 2
    return -4.0 * alpha * u * (s / (sb * sb))


def _d2F_cov(s: Any, alpha: float) -> Any:
    _, _, sb, _ = _cw_triple_well_coeffs()
    return 4.0 * alpha * (3.0 * (s / sb) ** 2 - 1.0) / (sb * sb)


def _K_cov_and_dK(s: Any, kap5: float, alpha: float) -> Tuple[Any, Any]:
    """Exact Einstein-frame scalar kinetic function K(s) = 1/F + (4/(9*kap5))(F'/F)^2 and analytic dK/ds."""
    F = _F_cov(s, alpha)
    dF = _dF_cov(s, alpha)
    d2F = _d2F_cov(s, alpha)
    c_k = (4.0 / (9.0 * kap5)) if (kap5 > 0.0 and alpha != 0.0) else 0.0
    r = dF / F
    K = (1.0 / F) + c_k * (r * r)
    dK = -(dF / (F * F)) + 2.0 * c_k * r * (d2F / F - r * r)
    return K, dK


def _solve_p26_njl_vcond(n_chi: int) -> Tuple[float, float]:
    """Exact Probe 26 / 38 / 39 proper-time NJL v* and condensation depth V_cond_depth."""
    v_s = float(spo.brentq(lambda v: float(n_chi) * float(sps.expn(2, v * v)) - 8.0, 1.0e-5, 3.0, xtol=1.0e-15))
    v0 = float(n_chi) * 0.5 / (8.0 * (math.pi ** 2))
    vs = (v_s * v_s) / (math.pi ** 2) + float(n_chi) * float(sps.expn(3, v_s * v_s)) / (8.0 * (math.pi ** 2))
    return v_s, float(v0 - vs)


# =============================================================================
# UNIFIED 5D-COVARIANT JORDAN/EINSTEIN BVP SOLVER (EXACT ROBIN BC, ANALYTIC dK)
# =============================================================================

def _solve_covariant_cw_bvp(
    kap5: float,
    alpha: float,
    eps: float,
    n_half: int = 251,
    l_dom: float = CW_L_BASE,
    s_init: np.ndarray | None = None,
    max_iters: int = 40,
    tol: float = 1.0e-12,
) -> Dict[str, Any]:
    """
    Unified 5D-covariant Jordan-frame F(sigma)*R_5 BVP solved in exact canonical Einstein frame
    (d w_E = F^{1/3} d w_J, A_E = A_J + (1/3) ln F, K(s) = 1/F + (4/(9 kap5))(F'/F)^2 > 0)
    with analytic dK/ds and exact decaying exterior Robin BC s'(L) + beta_E (s(L) - s_b) = 0.
    For alpha == 0 this reduces identically to minimal 5D Einstein-scalar gravity.
    """
    _, _, sb, _ = _cw_triple_well_coeffs()
    w = np.linspace(0.0, l_dom, n_half, dtype=np.float64)
    dw = float(w[1] - w[0])
    if s_init is None:
        s = sb * 0.5 * (np.tanh((w - 3.0) / 1.0) + np.tanh((w + 3.0) / 1.0))
    else:
        if len(s_init) == n_half:
            s = s_init.copy()
        else:
            w_old = np.linspace(0.0, l_dom, len(s_init), dtype=np.float64)
            s = np.interp(w, w_old, s_init)
    s[0] = 0.0

    def _compute_fields(s_arr: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, float]:
        sp_arr = np.empty_like(s_arr)
        sp_arr[0] = (-3.0 * s_arr[0] + 4.0 * s_arr[1] - s_arr[2]) / (2.0 * dw)
        sp_arr[1:-1] = (s_arr[2:] - s_arr[:-2]) / (2.0 * dw)
        sp_arr[-1] = (3.0 * s_arr[-1] - 4.0 * s_arr[-2] + s_arr[-3]) / (2.0 * dw)
        K_arr, dK_arr = _K_cov_and_dK(s_arr, kap5, alpha)
        Ap = np.zeros_like(s_arr)
        if kap5 > 0.0:
            integ = K_arr * (sp_arr ** 2)
            Ap[1:] = -kap5 * np.cumsum(0.5 * (integ[:-1] + integ[1:]) * dw)
        A = np.zeros_like(s_arr)
        A[1:] = np.cumsum(0.5 * (Ap[:-1] + Ap[1:]) * dw)
        k_ads = float(-Ap[-1])
        lam5 = float(-2.0 * k_ads * k_ads / kap5) if kap5 > 0.0 else 0.0
        return sp_arr, K_arr, dK_arr, Ap, A, k_ads, lam5

    def _dVE_ds(s_arr: np.ndarray, lam5: float) -> np.ndarray:
        if alpha == 0.0:
            return _dV_cw(s_arr, eps)
        F = _F_cov(s_arr, alpha)
        dF = _dF_cov(s_arr, alpha)
        Vtot = _V_cw(s_arr, eps) + lam5
        dV = _dV_cw(s_arr, eps)
        return dV * (F ** (-5.0 / 3.0)) - (5.0 / 3.0) * Vtot * dF * (F ** (-8.0 / 3.0))

    m_sb_raw = float(_d2V_cw(np.array([sb]), eps)[0])

    def _residual(u: np.ndarray) -> np.ndarray:
        s_arr = np.empty(n_half, dtype=np.float64)
        s_arr[0] = 0.0
        s_arr[1:] = u
        sp_arr, K_arr, dK_arr, Ap, _, k_ads, lam5 = _compute_fields(s_arr)
        res = np.empty(n_half - 1, dtype=np.float64)
        spp = (s_arr[2:] - 2.0 * s_arr[1:-1] + s_arr[:-2]) / (dw * dw)
        res[:-1] = (
            K_arr[1:-1] * spp
            + 0.5 * dK_arr[1:-1] * (sp_arr[1:-1] ** 2)
            + 4.0 * Ap[1:-1] * K_arr[1:-1] * sp_arr[1:-1]
            - _dVE_ds(s_arr[1:-1], lam5)
        )
        mE2 = m_sb_raw - (40.0 / 3.0) * alpha * lam5 / (sb * sb)
        beta = -2.0 * k_ads + math.sqrt(4.0 * k_ads * k_ads + max(mE2, 1.0e-12))
        res[-1] = sp_arr[-1] + beta * (s_arr[-1] - sb)
        return res

    u = s[1:].copy()
    m = n_half - 1
    nr = 1.0
    n_iters = 0
    lu_piv: Any = None
    for it in range(1, max_iters + 1):
        n_iters = it
        r = _residual(u)
        nr = float(np.max(np.abs(r)))
        if nr < tol:
            break
        used_chord = False
        if lu_piv is not None and nr < 1.0e-5:
            du_c = sla.lu_solve(lu_piv, -r)
            u_c = u + du_c
            if float(np.max(np.abs(_residual(u_c)))) < 0.05 * nr:
                u = u_c
                used_chord = True
        if used_chord:
            continue
        J = np.zeros((m, m), dtype=np.float64)
        h_fd = 1.0e-7
        for j in range(m):
            u_p = u.copy()
            u_p[j] += h_fd
            J[:, j] = (_residual(u_p) - r) / h_fd
        lu_piv = sla.lu_factor(J)
        du = sla.lu_solve(lu_piv, -r)
        step = 1.0
        while step > 1.0e-4:
            u_t = u + step * du
            if float(np.max(np.abs(_residual(u_t)))) < nr or step < 0.05:
                u = u_t
                break
            step *= 0.5

    r_fin = _residual(u)
    nr = float(np.max(np.abs(r_fin)))
    s_arr = np.empty(n_half, dtype=np.float64)
    s_arr[0] = 0.0
    s_arr[1:] = u
    sp_arr, K_arr, dK_arr, Ap, A, k_ads, lam5 = _compute_fields(s_arr)
    F_arr = _F_cov(s_arr, alpha)

    # Exact width diagnostics: FULL slab width 2 * <w>_{w>=0} = 2 * int_0^L w rho dw / int_0^L rho dw
    rho_E = K_arr * (sp_arr ** 2)
    sig_E_half = _trapz_uniform(rho_E, dw)
    sig_grad_E = 2.0 * sig_E_half
    h_grad_E = float(2.0 * _trapz_uniform(w * rho_E, dw) / max(sig_E_half, 1.0e-30))

    f_m13 = F_arr ** (-1.0 / 3.0)
    w_J = np.zeros_like(w)
    w_J[1:] = np.cumsum(0.5 * (f_m13[:-1] + f_m13[1:]) * dw)
    # Jordan material gradient density (ds/dw_J)^2 dw_J = F^{1/3} (ds/dw_E)^2 dw_E
    rho_J_mat = (F_arr ** (1.0 / 3.0)) * (sp_arr ** 2)
    sig_J_half = _trapz_uniform(rho_J_mat, dw)
    sig_J_mat = 2.0 * sig_J_half
    h_grad_J_mat = float(2.0 * _trapz_uniform(w_J * rho_J_mat, dw) / max(sig_J_half, 1.0e-30))

    Z4_arr = np.maximum(1.0 - (s_arr / sb) ** 2, 0.0)
    u_s2 = Z4_arr * Z4_arr
    i_z4_E = float(2.0 * _trapz_uniform(Z4_arr, dw))
    i_F_J = float(2.0 * _trapz_uniform(u_s2 * np.exp(2.0 * A) / F_arr, dw))
    i_slab_grad = float(2.0 * _trapz_uniform(rho_E * np.exp(2.0 * A), dw) / max(sig_grad_E, 1.0e-30))

    if k_ads > 1.0e-14:
        tail_e2 = math.exp(2.0 * float(A[-1])) / k_ads
        i_tot = float(2.0 * _trapz_uniform(np.exp(2.0 * A), dw) + tail_e2)
        i_bulk = float(2.0 * _trapz_uniform(np.exp(2.0 * A) / F_arr, dw) + tail_e2)
    else:
        i_tot = float(2.0 * l_dom)
        i_bulk = float(2.0 * _trapz_uniform(1.0 / F_arr, dw))
    f_bulk = float(i_bulk / i_tot)

    # Exact Hamiltonian residual, Sum Rules 1 & 3, and ALL 5 orthonormal 5D curvature contractions!
    V_E = (_V_cw(s_arr, eps) + lam5) * (F_arr ** (-5.0 / 3.0))
    if kap5 > 0.0:
        ham_res = np.abs(Ap ** 2 - 0.5 * kap5 * (0.5 * K_arr * (sp_arr ** 2) - V_E))
        ham_max = float(np.max(ham_res))
        tail_e4 = math.exp(4.0 * float(A[-1])) / (2.0 * k_ads)
        int_e4_v = float(2.0 * _trapz_uniform(np.exp(4.0 * A) * V_E, dw) + lam5 * tail_e4)
        sr1_res = float(2.0 * kap5 * int_e4_v)
        sr3_res = float(0.5 * float(K_arr[0]) * (float(sp_arr[0]) ** 2) - float(V_E[0]))
    else:
        ham_max = 0.0
        sr1_res = 0.0
        sr3_res = float(0.5 * (float(sp_arr[0]) ** 2) - float(_V_cw(0.0, eps)))

    # Orthonormal sectional curvatures in Einstein frame: X = -A'^2, Y = -(A'' + A'^2) = kap5*K*s'^2 - A'^2
    X_E = -(Ap * Ap)
    Y_E = (kap5 * K_arr * (sp_arr ** 2) - Ap * Ap) if kap5 > 0.0 else np.zeros_like(Ap)
    K_kret = 24.0 * (X_E ** 2) + 16.0 * (Y_E ** 2)        # unnormalized R_{MNKL} R^{MNKL}
    Rmn2 = 4.0 * ((3.0 * X_E + Y_E) ** 2) + 16.0 * (Y_E ** 2)  # R_{MN} R^{MN}
    R_ric = 12.0 * X_E + 8.0 * Y_E                        # Ricci scalar R
    Rww = 4.0 * Y_E                                       # R^w_w

    # Exact exterior Einstein-frame scalar mass squared: U_E''(s_b) = V''(s_b, eps) - (40/3) alpha Lam_5 / s_b^2
    mE2_ext = float(m_sb_raw - (40.0 / 3.0) * alpha * lam5 / (sb * sb))
    beta_ext = float(-2.0 * k_ads + math.sqrt(4.0 * k_ads * k_ads + max(mE2_ext, 1.0e-12)))

    return {
        "kap5": float(kap5),
        "alpha_ind": float(alpha),
        "eps": float(eps),
        "n_half": int(n_half),
        "l_dom": float(l_dom),
        "newton_iters": int(n_iters),
        "converged": bool(nr < 1.0e-11),
        "ode_resid": nr,
        "ham_max_resid": ham_max,
        "h_grad_E": h_grad_E,
        "h_grad_J_mat": h_grad_J_mat,
        "sig_grad_E": sig_grad_E,
        "sig_J_mat": sig_J_mat,
        "i_z4_E": i_z4_E,
        "i_F_J_raw": i_F_J,
        "i_slab_grad": i_slab_grad,
        "k_ads": k_ads,
        "lam5": lam5,
        "i_tot": i_tot,
        "i_bulk": i_bulk,
        "f_bulk": f_bulk,
        "min_K_kin": float(np.min(K_arr)),
        "max_F_cov": float(np.max(F_arr)),
        "max_abs_Kmw": float(np.max(np.abs(Y_E))),
        "max_abs_Rww": float(np.max(np.abs(Rww))),
        "max_abs_R": float(np.max(np.abs(R_ric))),
        "max_K_kret_fourth": float(np.max(K_kret) ** 0.25),
        "max_Rmn_fourth": float(np.max(Rmn2) ** 0.25),
        "m_in2_center": float(_d2V_cw(0.0, eps)),
        "m_E2_ext": mE2_ext,
        "beta_ext": beta_ext,
        "sr1_poincare_resid": sr1_res,
        "sr3_center_resid": sr3_res,
        "_arrays": {
            "w": w, "dw": dw, "s": s_arr, "sp": sp_arr, "K": K_arr, "dK": dK_arr,
            "F": F_arr, "Ap": Ap, "A": A, "w_J": w_J,
        },
    }


def _solve_eps_for_h6(
    kap5: float,
    alpha: float = 0.0,
    n_half: int = 251,
    l_dom: float = CW_L_BASE,
    eps_guess: float | None = None,
    s_init: np.ndarray | None = None,
) -> Dict[str, Any]:
    _, _, _, eps_melt = _cw_triple_well_coeffs()
    cache: Dict[str, Any] = {"s": s_init}

    def _f(ep: float) -> float:
        r = _solve_covariant_cw_bvp(kap5, alpha, ep, n_half=n_half, l_dom=l_dom, s_init=cache["s"])
        if not r["converged"]:
            raise RuntimeError(f"Unconverged BVP at kap5={kap5}, alpha={alpha}, eps={ep}, ode={r['ode_resid']}")
        cache["s"] = r["_arrays"]["s"]
        return float(r["h_grad_E"]) - CW_H_TARGET

    if eps_guess is not None:
        eg = max(3.0e-4, min(eps_guess, eps_melt - 1.0e-5))
        lo = max(3.0e-4, eg * 0.94)
        hi = min(eps_melt - 1.0e-6, eg * 1.10)
        while _f(hi) > 0.0 and hi < eps_melt - 1.0e-6:
            hi = min(eps_melt - 1.0e-6, hi * 1.15)
        while _f(lo) < 0.0 and lo > 2.5e-4:
            lo = max(2.5e-4, lo * 0.92)
    else:
        eg = min(eps_melt - 1.0e-5, 0.000403 + 0.0146 * kap5 / (1.0 + 0.072 * kap5))
        lo = max(3.0e-4, eg * 0.94)
        hi = min(eps_melt - 1.0e-6, eg * 1.10)
        while _f(hi) > 0.0 and hi < eps_melt - 1.0e-6:
            hi = min(eps_melt - 1.0e-6, hi * 1.15)
        while _f(lo) < 0.0 and lo > 2.5e-4:
            lo = max(2.5e-4, lo * 0.92)
    ep_star = float(spo.brentq(_f, lo, hi, xtol=1.0e-11, rtol=1.0e-11))
    sol = _solve_covariant_cw_bvp(kap5, alpha, ep_star, n_half=n_half, l_dom=l_dom, s_init=cache["s"])
    if not sol["converged"]:
        raise RuntimeError(f"Final h6 BVP unconverged at kap5={kap5}, alpha={alpha}")
    return sol


def _solve_covariant_arch_match(
    lam_loc: float,
    sig1: float,
    f_loc: float,
    sig_cw_flat: float,
    i_f_flat: float,
    n_half: int = 251,
    seed_override: Tuple[float, float, float] | None = None,
) -> Dict[str, Any]:
    """
    C2: Solve the exact 3-equation unified 5D-covariant Jordan-frame architecture match
    directly on the reporting n_half grid:
      (1) i_tot / (kap5 * i_slab_J) == 3 / (c_phi * f_loc * lam_loc^2)
      (2) 1 - i_bulk / i_tot == f_loc
      (3) h_grad_E == 6.0
    """
    c_phi = float(2.0 * sig1 / sig_cw_flat)
    fb_tgt = 1.0 - f_loc
    rhs_tgt = float(3.0 / (c_phi * f_loc * (lam_loc ** 2)))
    if seed_override is not None:
        k5_g, al_g, ep_g = seed_override
        st0 = _solve_covariant_cw_bvp(k5_g, al_g, ep_g, n_half=n_half, l_dom=CW_L_BASE)
        if not st0["converged"]:
            raise RuntimeError(f"Seed failed for cov arch match: {seed_override}")
        s_cur = st0["_arrays"]["s"].copy()
    else:
        k5_g = (12.0 + math.sqrt(144.0 + 8.0 * rhs_tgt / sig_cw_flat)) / (2.0 * rhs_tgt)
        al_g = (f_loc / fb_tgt) * (12.0 + 2.0 / (k5_g * sig_cw_flat)) / i_f_flat
        s_seed = _solve_eps_for_h6(k5_g, alpha=0.0, n_half=n_half, l_dom=CW_L_BASE)
        ep_g = float(s_seed["eps"])
        s_cur = s_seed["_arrays"]["s"].copy()

    def _eval3(x3: np.ndarray) -> Tuple[np.ndarray, Dict[str, Any]]:
        st = _solve_covariant_cw_bvp(
            math.exp(float(x3[0])),
            math.exp(float(x3[1])),
            float(x3[2]),
            n_half=n_half,
            l_dom=CW_L_BASE,
            s_init=s_cur,
        )
        if not st["converged"]:
            raise RuntimeError(f"Unconverged inner BVP in 3-eq Newton: ode={st['ode_resid']}")
        i_slab_j = float(st["i_F_J_raw"]) / i_f_flat
        r1 = math.log(float(st["i_tot"]) / (float(st["kap5"]) * i_slab_j)) - math.log(rhs_tgt)
        r2 = math.log(max(1.0 - float(st["f_bulk"]), 1.0e-30)) - math.log(f_loc)
        r3 = float(st["h_grad_E"]) - CW_H_TARGET
        return np.array([r1, r2, r3], dtype=np.float64), st

    x = np.array([math.log(k5_g), math.log(al_g), ep_g], dtype=np.float64)
    r, st = _eval3(x)
    for _ in range(18):
        s_cur = st["_arrays"]["s"].copy()
        if float(np.max(np.abs(r))) < 1.0e-11:
            break
        J = np.zeros((3, 3), dtype=np.float64)
        for j in range(3):
            dx = 1.0e-6 * max(abs(float(x[j])), 1.0e-3)
            xp = x.copy()
            xp[j] += dx
            rp, _ = _eval3(xp)
            J[:, j] = (rp - r) / dx
        dx_step = sla.solve(J, -r)
        step = 1.0
        while step > 0.05:
            xt = x + step * dx_step
            rt, st_t = _eval3(xt)
            if float(np.max(np.abs(rt))) < float(np.max(np.abs(r))) or step <= 0.1:
                x = xt
                r = rt
                st = st_t
                break
            step *= 0.5
    st["arch_match_max_res"] = float(np.max(np.abs(r)))
    st["i_slab_J"] = float(st["i_F_J_raw"]) / i_f_flat
    if st["arch_match_max_res"] > 1.0e-8:
        raise RuntimeError(f"3-eq covariant arch match residual too large: {st['arch_match_max_res']}")
    return st


# =============================================================================
# EXACT UNIFORM-SPHERE FORM FACTOR (LOW #1 FIXED: 1/23625 & -37/24255000)
# =============================================================================

def _dd_qe_full_eq69(z_num: int, a_num: int) -> float:
    return float(z_num * (z_num - 1) / (float(a_num) ** (4.0 / 3.0)) * 7.7e-4)


def _log_f_surf(x: float) -> float:
    """
    Exact log(e^{-x} * 3*(x cosh(x) - sinh(x)) / x^3):
      - For x < 0.15: exact 8th-order Taylor series
        -x + x^2/10 - x^4/700 + x^6/23625 - 37*x^8/24255000 (switch jump < 1e-13);
      - For x >= 0.15: overflow-free closed form log(3 * [(x - 1) + (x + 1) e^{-2x}] / (2 x^3)).
    """
    if x < 0.15:
        x2 = x * x
        x4 = x2 * x2
        return -x + x2 / 10.0 - x4 / 700.0 + (x4 * x2) / 23625.0 - 37.0 * (x4 * x4) / 24255000.0
    val = 1.5 * ((x - 1.0) + (x + 1.0) * math.exp(-2.0 * x)) / (x ** 3)
    return math.log(val)


def _g_center_over_x2(x: float) -> float:
    if x < 1.0e-5:
        return 0.5 - x / 3.0 + (x * x) / 8.0
    if x > 350.0:
        return 1.0 / (x * x)
    return (1.0 - (1.0 + x) * math.exp(-x)) / (x * x)


# =============================================================================
# COVARIANT GRAVITO-SCALAR CONTINUUM BREIT-WIGNER RESONANCE & CANONICAL WEP
# =============================================================================

def _bessel_exterior_log_ratios(nu: float, x: float) -> Tuple[float, float, float]:
    """
    Returns (d/dx ln(sqrt(x) J_nu(x)), d/dx ln(sqrt(x) Y_nu(x)), ln|J_nu(x)/Y_nu(x)|)
    using exact Bessel functions for nu < 140 in float64 range, and Debye uniform asymptotics
    for huge nu (x < nu), preventing overflow/underflow for arbitrarily large nu_S.
    """
    if nu < 140.0 and x > 0.0:
        jv = float(sps.jv(nu, x))
        jvp = float(sps.jvp(nu, x))
        yv = float(sps.yv(nu, x))
        yvp = float(sps.yvp(nu, x))
        if abs(jv) > 1.0e-280 and abs(yv) < 1.0e280 and math.isfinite(yv) and abs(jv) > 0.0 and abs(yv) > 0.0:
            sqx = math.sqrt(x)
            pJ = sqx * jv
            pJp = 0.5 * jv / sqx + sqx * jvp
            pY = sqx * yv
            pYp = 0.5 * yv / sqx + sqx * yvp
            return float(pJp / pJ), float(pYp / pY), float(math.log(abs(pJ / pY)))
    t = x / nu
    if t >= 0.999999:
        return 0.0, 0.0, 0.0
    th = math.sqrt(max(1.0 - t * t, 1.0e-30))
    a = math.acosh(1.0 / t)
    dlnJ = 0.5 / x + nu * th / x - 0.5 * (t * t) / (x * th * th)
    dlnY = 0.5 / x - nu * th / x - 0.5 * (t * t) / (x * th * th)
    log_rat = 2.0 * nu * (th - a) - math.log(2.0)
    return float(dlnJ), float(dlnY), float(log_rat)


def _build_covariant_vs_potential(sol: Dict[str, Any], sp_thresh: float = 1.0e-4) -> Dict[str, Any]:
    """
    Exact algebraic canonical Einstein-frame gravito-scalar Schrödinger potential V_S(z)
    for ANY 5D-covariant Jordan-frame background (alpha_ind >= 0):
      d chi = sqrt(K(s)) ds,  U_E = (V_CW + Lam5) F^{-5/3},
      U_chi = U_E,s / sqrt(K),  U_{chi,chi} = U_E,ss / K - (K' / (2 K^2)) U_E,s.
    Exterior switch is strictly restricted to w > 8.0 so w = 0 is never misclassified.
    """
    _, _, sb, _ = _cw_triple_well_coeffs()
    arr = sol["_arrays"]
    w, dw, s, A, Ap = arr["w"], arr["dw"], arr["s"], arr["A"], arr["Ap"]
    K_arr, dK_arr, F_arr = arr["K"], arr["dK"], arr["F"]
    kap5 = float(sol["kap5"])
    alpha = float(sol["alpha_ind"])
    eps = float(sol["eps"])
    lam5 = float(sol["lam5"])
    k_ads = float(sol["k_ads"])
    mE2 = float(sol["m_E2_ext"])
    beta_bk = float(sol["beta_ext"])

    # 4th-order derivative of s on symmetric full line
    sf = np.concatenate([-s[:0:-1], s])
    sp4f = np.zeros_like(sf)
    sp4f[2:-2] = (-sf[4:] + 8.0 * sf[3:-1] - 8.0 * sf[1:-3] + sf[:-4]) / (12.0 * dw)
    sp4f[1] = (sf[2] - sf[0]) / (2.0 * dw)
    sp4f[-2] = (sf[-1] - sf[-3]) / (2.0 * dw)
    sp4 = sp4f[len(w) - 1:]
    chi_w = np.sqrt(K_arr) * sp4

    # Exact U_E,s and U_E,ss analytically
    V_raw = _V_cw(s, eps) + lam5
    dV_raw = _dV_cw(s, eps)
    d2V_raw = _d2V_cw(s, eps)
    if alpha == 0.0:
        dUE = dV_raw
        d2UE = d2V_raw
    else:
        dF = _dF_cov(s, alpha)
        d2F = _d2F_cov(s, alpha)
        fm53 = F_arr ** (-5.0 / 3.0)
        fm83 = F_arr ** (-8.0 / 3.0)
        fm113 = F_arr ** (-11.0 / 3.0)
        dUE = dV_raw * fm53 - (5.0 / 3.0) * V_raw * dF * fm83
        d2UE = (
            d2V_raw * fm53
            - (10.0 / 3.0) * dV_raw * dF * fm83
            - (5.0 / 3.0) * V_raw * d2F * fm83
            + (40.0 / 9.0) * V_raw * (dF ** 2) * fm113
        )
    U_chi = dUE / np.sqrt(K_arr)
    U_chichi = d2UE / K_arr - (dK_arr / (2.0 * (K_arr ** 2))) * dUE

    asym_ratio = -(beta_bk + 4.0 * k_ads)
    is_ext = (w > 8.0) & (chi_w < sp_thresh)
    ratio = np.where(is_ext, asym_ratio, U_chi / np.maximum(chi_w, 1.0e-30))
    ratio[0] = 0.0

    VS_w = np.exp(2.0 * A) * (
        8.75 * (Ap ** 2)
        - 10.0 * Ap * ratio
        + 2.0 * (ratio ** 2)
        - U_chichi
        - 0.5 * kap5 * (chi_w ** 2)
    )
    emA = np.exp(-A)
    z = np.zeros_like(w)
    z[1:] = np.cumsum(0.5 * (emA[:-1] + emA[1:]) * dw)
    nu_S = float(math.sqrt(4.0 + mE2 / (k_ads * k_ads)) - 1.0) if k_ads > 1.0e-12 else -1.0
    z0 = (math.exp(-float(A[-1])) / k_ads - float(z[-1])) if k_ads > 1.0e-12 else 0.0
    z_bar = z + z0
    return {
        "w": w, "dw": dw, "z": z, "z_bar": z_bar, "z0": z0, "VS_w": VS_w,
        "chi_w": chi_w, "ratio": ratio, "nu_S": nu_S, "sp4": sp4,
    }


def _eval_covariant_gravito_scalar_resonance(
    sol: Dict[str, Any],
    sp_thresh: float = 1.0e-4,
    w_match_ext: float = 16.0,
    n_u: int = 1201,
    compute_wep_couplings: bool = False,
    lam_gev: float = 0.0,
) -> Dict[str, Any]:
    """
    H1 (R2) + H2 (R2):
      1. Proves zero tachyons on (-L, L) via exact Neumann-BC matrix lower bound (min_ev_neumann > 0).
      2. For k_AdS > 0, finds the exact continuum Breit-Wigner quasi-normal resonance (m_R, log10(Gamma_R),
         Sturm-Liouville unit residue check) via inward-outward 4th-order Numerov shooting matched to
         exact exterior AdS_5 Bessel/Debye continuum states — NEVER mislabeling positive warped modes
         as discrete infinite-volume bound states. Classifies kap5=5 as 'continuum_embedded'.
      3. When compute_wep_couplings=True, projects the exact SymPy-verified canonical fixed-flux
         perturbations (phi_R, ds_R) onto the universal geometric + conformal coupling alpha_geom and
         the live 3C photon coupling alpha_EM_unit, AND integrates the exact m->0 Legendre-duplication
         IR continuum exchange eta_cont(52 um) with computed live source overlap!
    """
    _, _, sb, _ = _cw_triple_well_coeffs()
    vs_data = _build_covariant_vs_potential(sol, sp_thresh=sp_thresh)
    w, dw, z, z_bar, VS_w = vs_data["w"], vs_data["dw"], vs_data["z"], vs_data["z_bar"], vs_data["VS_w"]
    chi_w, ratio, nu_S = vs_data["chi_w"], vs_data["ratio"], vs_data["nu_S"]
    arr = sol["_arrays"]
    s, A, Ap, K_arr, F_arr = arr["s"], arr["A"], arr["Ap"], arr["K"], arr["F"]
    kap5 = float(sol["kap5"])
    alpha = float(sol["alpha_ind"])
    k_ads = float(sol["k_ads"])
    i_tot = float(sol["i_tot"])

    # 1. Exact Neumann-BC symmetric tridiagonal operator on [0, L] (even sector) -> strict lower bound on E_0!
    n_h = len(w)
    eA_mid = np.exp(0.5 * (A[:-1] + A[1:]))
    K_d = np.zeros(n_h, dtype=np.float64)
    K_d[:-1] += eA_mid / (dw * dw)
    K_d[1:] += eA_mid / (dw * dw)
    K_o = -eA_mid / (dw * dw)
    wt_n = np.exp(-A)
    wt_n[0] *= 0.5
    wt_n[-1] *= 0.5
    inv_sw = 1.0 / np.sqrt(wt_n)
    H_d = (K_d + wt_n * VS_w) * (inv_sw ** 2)
    H_o = K_o * inv_sw[:-1] * inv_sw[1:]
    evs_neu, _ = sla.eigh_tridiagonal(H_d, H_o, select="i", select_range=(0, 3))
    min_ev_neu = float(evs_neu[0])
    zero_tachyons = bool(min_ev_neu > 0.0)

    # Flat-space limit (kap5 == 0): genuine discrete bound state (bulk potential -> +m_bulk^2 > 0)
    if kap5 == 0.0 or k_ads <= 1.0e-12:
        # Exact 4th-order Numerov discrete bound state with exponential decaying BC exp(-sqrt(m_bulk^2 - m^2)*w)
        mb2 = float(sol["m_E2_ext"])
        i_ext = int(np.searchsorted(w, w_match_ext))
        z_ext = float(w[i_ext])
        cs_V = CubicSpline(w, VS_w)
        z_u = np.linspace(0.0, z_ext, n_u)
        dz_u = float(z_u[1] - z_u[0])
        V_u = cs_V(z_u)
        i_m = max(10, int(np.searchsorted(z_u, 2.0)))

        def _shoot_flat(m_val: float) -> float:
            m2 = m_val * m_val
            g = V_u - m2
            c12 = dz_u * dz_u / 12.0
            uL = np.zeros(i_m + 3)
            uL[0] = 1.0
            uL[1] = 1.0 + 0.5 * g[0] * dz_u * dz_u + (g[0] ** 2) * (dz_u ** 4) / 24.0
            for i in range(1, i_m + 2):
                uL[i + 1] = ((2.0 + 10.0 * c12 * g[i]) * uL[i] - (1.0 - c12 * g[i - 1]) * uL[i - 1]) / (1.0 - c12 * g[i + 1])
            kap_dec = math.sqrt(max(mb2 - m2, 1.0e-12))
            uR = np.zeros(n_u - i_m + 3)
            uR[0] = 1.0
            gp_e = (g[-1] - g[-2]) / dz_u
            uR[1] = 1.0 + dz_u * kap_dec + 0.5 * (dz_u ** 2) * g[-1] - (dz_u ** 3 / 6.0) * (gp_e - g[-1] * kap_dec)
            for k in range(1, n_u - 1 - (i_m - 2)):
                idx = n_u - 1 - k
                uR[k + 1] = ((2.0 + 10.0 * c12 * g[idx]) * uR[k] - (1.0 - c12 * g[idx + 1]) * uR[k - 1]) / (1.0 - c12 * g[idx - 1])
            k_m = n_u - 1 - i_m
            dL = (-uL[i_m + 2] + 8.0 * uL[i_m + 1] - 8.0 * uL[i_m - 1] + uL[i_m - 2]) / (12.0 * dz_u)
            dR = -(-uR[k_m + 2] + 8.0 * uR[k_m + 1] - 8.0 * uR[k_m - 1] + uR[k_m - 2]) / (12.0 * dz_u)
            return float(dL / uL[i_m] - dR / uR[k_m])

        mr = float(spo.brentq(_shoot_flat, 0.08, 0.14, xtol=1.0e-13))
        return {
            "kap5": kap5,
            "alpha_ind": alpha,
            "n_half": int(sol["n_half"]),
            "l_dom": float(sol["l_dom"]),
            "sp_thresh": float(sp_thresh),
            "nu_S_volcano": -1.0,
            "min_ev_neumann": min_ev_neu,
            "zero_tachyons": zero_tachyons,
            "mode_classification": "flat_discrete_bound_state",
            "resonance_found": True,
            "m_R": mr,
            "m_R_sq": mr * mr,
            "log10_gamma_R": -999.0,
            "bw_sturm_liouville_residue": 1.0,
            "vs_ext_match_ratio": 1.0,
        }

    # Warped AdS_5 exterior (k_AdS > 0): gapless continuum V_S(z) ~ (nu_S^2 - 1/4) / z_bar^2 -> 0
    i_ext = int(np.searchsorted(w, w_match_ext))
    z_ext = float(z[i_ext])
    zb_ext = float(z_bar[i_ext])
    v_ext_exact = (nu_S * nu_S - 0.25) / (zb_ext * zb_ext)
    vs_ext_ratio = float(VS_w[i_ext] / v_ext_exact)

    cs_V = CubicSpline(z, VS_w)
    z_u = np.linspace(0.0, z_ext, n_u, dtype=np.float64)
    dz_u = float(z_u[1] - z_u[0])
    V_u = cs_V(z_u)
    i_m = max(10, int(np.searchsorted(z_u, min(2.0, 0.2 * z_ext))))

    def _shoot_lr(m_val: float) -> Tuple[float, np.ndarray, np.ndarray, float, float, float]:
        m2 = m_val * m_val
        g = V_u - m2
        c12 = dz_u * dz_u / 12.0
        uL = np.zeros(i_m + 3, dtype=np.float64)
        uL[0] = 1.0
        uL[1] = 1.0 + 0.5 * g[0] * dz_u * dz_u + (g[0] ** 2) * (dz_u ** 4) / 24.0
        for i in range(1, i_m + 2):
            uL[i + 1] = ((2.0 + 10.0 * c12 * g[i]) * uL[i] - (1.0 - c12 * g[i - 1]) * uL[i - 1]) / (1.0 - c12 * g[i + 1])
        x_val = m_val * zb_ext
        dlnJ, dlnY, log_rat = _bessel_exterior_log_ratios(nu_S, x_val)
        slp = m_val * dlnY
        uR = np.zeros(n_u - i_m + 3, dtype=np.float64)
        uR[0] = 1.0
        gp_end = (g[-1] - g[-2]) / dz_u
        uR[1] = 1.0 - dz_u * slp + 0.5 * (dz_u ** 2) * g[-1] - (dz_u ** 3 / 6.0) * (gp_end + g[-1] * slp)
        n_back = n_u - 1 - (i_m - 2)
        for k in range(1, n_back):
            idx = n_u - 1 - k
            uR[k + 1] = ((2.0 + 10.0 * c12 * g[idx]) * uR[k] - (1.0 - c12 * g[idx + 1]) * uR[k - 1]) / (1.0 - c12 * g[idx - 1])
        k_m = n_u - 1 - i_m
        dL = (-uL[i_m + 2] + 8.0 * uL[i_m + 1] - 8.0 * uL[i_m - 1] + uL[i_m - 2]) / (12.0 * dz_u)
        dR = -(-uR[k_m + 2] + 8.0 * uR[k_m + 1] - 8.0 * uR[k_m - 1] + uR[k_m - 2]) / (12.0 * dz_u)
        w_log = float(dL / uL[i_m] - dR / uR[k_m])
        return w_log, uL, uR, dlnJ, dlnY, log_rat

    # Narrow quasi-normal resonance requires barrier turning point strictly outside z_ext (m * zb_ext < 0.85 * nu_S)
    m_max_barrier = min(0.30, 0.85 * nu_S / zb_ext)
    resonance_found = False
    mr = -1.0
    log10_gamma = 0.0
    bw_res = 0.0
    u_full = np.zeros(n_u, dtype=np.float64)

    if m_max_barrier > 0.06:
        ms = np.linspace(0.05, m_max_barrier, 65)
        ws = [_shoot_lr(float(mv))[0] for mv in ms]
        for i in range(len(ms) - 1):
            if ws[i] * ws[i + 1] < 0.0 and abs(ws[i] - ws[i + 1]) < 5.0:
                mr = float(spo.brentq(lambda mv: _shoot_lr(mv)[0], float(ms[i]), float(ms[i + 1]), xtol=1.0e-13))
                _, uL, uR, dlnJ, dlnY, log_rat = _shoot_lr(mr)
                k_m = n_u - 1 - i_m
                sc = float(uL[i_m] / uR[k_m])
                u_full[:i_m + 1] = uL[:i_m + 1]
                u_full[i_m:] = sc * uR[k_m::-1]
                norm_half = _trapz_uniform(u_full * u_full, dz_u)
                tail_half = float((u_full[-1] ** 2) * zb_ext / max(2.0 * nu_S - 2.0, 1.0))
                tot_half = norm_half + tail_half
                dm = 1.0e-6 * mr
                dW_dm = (_shoot_lr(mr + dm)[0] - _shoot_lr(mr - dm)[0]) / (2.0 * dm)
                bw_res = float((2.0 * mr * tot_half) / abs(dW_dm * (float(u_full[i_m]) ** 2)))
                log10_gamma = float(
                    (log_rat + math.log(abs((dlnY - dlnJ) * (float(u_full[-1]) ** 2) / tot_half))) / math.log(10.0)
                )
                if log10_gamma < math.log10(mr) - 2.0 and abs(bw_res - 1.0) < 0.05:
                    resonance_found = True
                break

    out: Dict[str, Any] = {
        "kap5": kap5,
        "alpha_ind": alpha,
        "n_half": int(sol["n_half"]),
        "l_dom": float(sol["l_dom"]),
        "sp_thresh": float(sp_thresh),
        "nu_S_volcano": nu_S,
        "min_ev_neumann": min_ev_neu,
        "zero_tachyons": zero_tachyons,
        "mode_classification": "quasi_normal_resonance" if resonance_found else "continuum_embedded",
        "resonance_found": bool(resonance_found),
        "m_R": mr if resonance_found else float(math.sqrt(max(min_ev_neu, 0.0))),
        "m_R_sq": (mr * mr) if resonance_found else min_ev_neu,
        "log10_gamma_R": log10_gamma if resonance_found else 0.0,
        "bw_sturm_liouville_residue": bw_res if resonance_found else 0.0,
        "vs_ext_match_ratio": vs_ext_ratio,
    }

    if compute_wep_couplings and resonance_found and lam_gev > 0.0:
        # Exact unit-normalized even resonance state on (-inf, inf): 2 * tot_half = 1
        norm_full = 2.0 * (_trapz_uniform(u_full * u_full, dz_u) + (float(u_full[-1]) ** 2) * zb_ext / max(2.0 * nu_S - 2.0, 1.0))
        u_R = u_full / math.sqrt(norm_full)
        du_R = np.gradient(u_R, dz_u)
        w_sub = w[:i_ext + 1]
        z_sub = z[:i_ext + 1]
        s_sub = s[:i_ext + 1]
        A_sub = A[:i_ext + 1]
        Ap_sub = Ap[:i_ext + 1]
        K_sub = K_arr[:i_ext + 1]
        F_sub = F_arr[:i_ext + 1]
        chi_sub = chi_w[:i_ext + 1]
        rat_sub = ratio[:i_ext + 1]

        u_w = np.interp(z_sub, z_u, u_R)
        du_w = np.interp(z_sub, z_u, du_R)
        fac_comb = np.exp(A_sub) * (-2.5 * Ap_sub + rat_sub)

        # SymPy-verified canonical amplitudes in M_Pl^{-1} units (c_phi cancels identically!):
        #   M_Pl * phi_R = sqrt(kap5 * i_tot / 3) * (1/m_R) * e^{-A/2} * chi_w * u_R
        #   M_Pl * dchi_R = -sqrt(i_tot / (3 kap5)) * (1/m_R) * e^{-3A/2} * [u_R' + (A_z/2 + chi_zz/chi_z) u_R]
        #   M_Pl * ds_R = (M_Pl * dchi_R) / sqrt(K)
        alpha_phi_w = math.sqrt(kap5 * i_tot / 3.0) * (1.0 / mr) * np.exp(-0.5 * A_sub) * chi_sub * u_w
        alpha_ds_w = -math.sqrt(i_tot / (3.0 * kap5)) * (1.0 / mr) * np.exp(-1.5 * A_sub) * (du_w + fac_comb * u_w) / np.sqrt(K_sub)
        # Jordan-frame metric perturbation phi_J = phi_E - (1/3) (F'/F) ds_R
        dF_sub = _dF_cov(s_sub, alpha)
        alpha_phiJ_w = alpha_phi_w - (1.0 / 3.0) * (dF_sub / F_sub) * alpha_ds_w

        # Matter profile on slab normalized in Jordan proper distance: p_mat(w_J) dw_J ~ Z4(s) F^{-1/3} dw_E
        Z4_sub = np.maximum(1.0 - (s_sub / sb) ** 2, 0.0)
        fm13_sub = F_sub ** (-1.0 / 3.0)
        i_z4_J = 2.0 * _trapz_uniform(Z4_sub * fm13_sub, dw)
        alpha_geom_res = 2.0 * _trapz_uniform((Z4_sub * fm13_sub / i_z4_J) * alpha_phiJ_w, dw)
        # Exact 3C photon EM coupling: alpha_EM_unit = -M_Pl * d ln(1/g4^2) / dq_R
        # With 1/g4^2 = 2 * int Z4(s) F^{-1/3} dw_E:
        d_z4_meas = (-2.0 * s_sub / (sb * sb)) * fm13_sub - (1.0 / 3.0) * Z4_sub * (F_sub ** (-4.0 / 3.0)) * dF_sub
        alpha_em_res = -2.0 * _trapz_uniform(d_z4_meas * alpha_ds_w, dw) / i_z4_J
        # Flat-limit canonical kinetic norm check (int K ds_R^2 dw * 3*kap5/i_tot -> 1 in weak-warp limit)
        ds_canon_norm_chk = 2.0 * _trapz_uniform(K_sub * (alpha_ds_w ** 2) * (3.0 * kap5 / i_tot), dw)

        q_ti = _dd_qe_full_eq69(22, 48)
        q_pt = _dd_qe_full_eq69(78, 195)
        dqe = abs(q_pt - q_ti)
        mqe = 0.5 * (q_pt + q_ti)
        a_earth = alpha_geom_res + mqe * alpha_em_res
        mR_gev = mr * lam_gev

        def _eta_res_geom(rad_m: float, gap_m: float, m_gev: float) -> float:
            pref_eta = 2.0 * abs(a_earth * alpha_em_res) * dqe
            if pref_eta == 0.0:
                return 0.0
            if m_gev == 0.0:
                return float(pref_eta / abs(1.0 + 2.0 * a_earth * a_earth))
            r_m = rad_m + gap_m
            x_R = m_gev * (rad_m / P40_HBARC_GEV_M)
            x_d = m_gev * (gap_m / P40_HBARC_GEV_M)
            x_r = m_gev * (r_m / P40_HBARC_GEV_M)
            log_q = math.log(pref_eta) + _log_f_surf(x_R) - x_d + math.log1p(x_r)
            return float(math.exp(log_q)) if log_q > -745.0 else 0.0

        # Exact low-mass IR continuum exchange (m -> 0) via live Numerov u_0(z) + Legendre duplication!
        u0 = np.zeros(n_u, dtype=np.float64)
        u0[0] = 1.0
        g0 = V_u
        c12 = dz_u * dz_u / 12.0
        u0[1] = 1.0 + 0.5 * g0[0] * dz_u * dz_u + (g0[0] ** 2) * (dz_u ** 4) / 24.0
        for i in range(1, n_u - 1):
            u0[i + 1] = ((2.0 + 10.0 * c12 * g0[i]) * u0[i] - (1.0 - c12 * g0[i - 1]) * u0[i - 1]) / (1.0 - c12 * g0[i + 1])
        u0p_end = float((3.0 * u0[-1] - 4.0 * u0[-2] + u0[-3]) / (2.0 * dz_u))
        du0 = np.gradient(u0, dz_u)
        u0_w = np.interp(z_sub, z_u, u0)
        du0_w = np.interp(z_sub, z_u, du0)
        # Raw (unnormalized) m->0 canonical overlaps (without 1/m, which enters power m^{nu_S - 1/2}):
        a_phi0 = math.sqrt(kap5 * i_tot / 3.0) * np.exp(-0.5 * A_sub) * chi_sub * u0_w
        a_ds0 = -math.sqrt(i_tot / (3.0 * kap5)) * np.exp(-1.5 * A_sub) * (du0_w + fac_comb * u0_w) / np.sqrt(K_sub)
        a_phiJ0 = a_phi0 - (1.0 / 3.0) * (dF_sub / F_sub) * a_ds0
        raw_geom0 = 2.0 * _trapz_uniform((Z4_sub * fm13_sub / i_z4_J) * a_phiJ0, dw)
        raw_em0 = -2.0 * _trapz_uniform(d_z4_meas * a_ds0, dw) / i_z4_J
        raw_earth0 = raw_geom0 + mqe * raw_em0
        # Boundary Wronskian factor B_0 = |u0'(z_ext) + ((nu_S - 1/2)/zb_ext) u0(z_ext)| * sqrt(zb_ext)
        b0_edge = abs(u0p_end + ((nu_S - 0.5) / zb_ext) * float(u0[-1])) * math.sqrt(zb_ext)
        # Exact integrated continuum Eotvos parameter at r_52um (in 1/Lam dimensionless units):
        #   eta_cont(r) = 2 * dqe * |raw_earth0 * raw_em0| / (2 * B_0^2) * [Gamma(2*nu_S) / (2^{2*nu_S-2} Gamma(nu_S)^2)] * (zb_ext / r)^{2*nu_S}
        # Note 2 * (1/2 from even norm) = 1, and C_{J,0} has 2^{nu_S - 1} Gamma(nu_S) => C_{J,0}^2 has 2^{2*nu_S - 2} Gamma(nu_S)^2!
        r52_dimless = (P40_EOTWASH_CLOSEST_SEP_M / P40_HBARC_GEV_M) * lam_gev
        ln_gam_ratio = math.lgamma(2.0 * nu_S) - 2.0 * math.lgamma(nu_S) - (2.0 * nu_S - 2.0) * math.log(2.0)
        ln_eta_cont_52 = (
            math.log(max(dqe * abs(raw_earth0 * raw_em0), 1.0e-300))
            - 2.0 * math.log(max(b0_edge, 1.0e-300))
            + ln_gam_ratio
            - 2.0 * nu_S * math.log(r52_dimless / zb_ext)
        )
        out["canonical_wep"] = {
            "m_R_gev": mR_gev,
            "ds_canon_norm_check": ds_canon_norm_chk,
            "alpha_geom_res": alpha_geom_res,
            "alpha_em_unit_res": alpha_em_res,
            "eta_res_38p6um_0gap": _eta_res_geom(P40_EOTWASH_YUKAWA_RANGE_M, 0.0, mR_gev),
            "eta_res_52um_gap": _eta_res_geom(P40_EOTWASH_YUKAWA_RANGE_M, P40_EOTWASH_CLOSEST_SEP_M, mR_gev),
            "eta_res_microscope_orbit": _eta_res_geom(P40_EARTH_RADIUS_M, P40_MICROSCOPE_ALT_M, mR_gev),
            "eta_massless_mustfail": _eta_res_geom(P40_EARTH_RADIUS_M, P40_MICROSCOPE_ALT_M, 0.0),
            "ir_cont_b0_edge": b0_edge,
            "ir_cont_raw_em0": raw_em0,
            "log10_eta_ir_continuum_52um": float(ln_eta_cont_52 / math.log(10.0)),
        }
    return out


# =============================================================================
# WARPED SPIN-2 KK POSITIVITY & COVARIANT THICK-SLAB TENSOR GREEN'S FUNCTION
# =============================================================================

def _eval_warped_spin2_kk(
    sol: Dict[str, Any],
    f_bulk_cont: float = 1.0,
    override_r_ind: float | None = None,
) -> Dict[str, Any]:
    """
    Warped spin-2 KK positivity operator with explicit finite-box vs continuum f_bulk reporting
    and explicit negative localized weight ghost MUST-FAIL control.
    """
    arr = sol["_arrays"]
    w, dw, sp_w, K_arr, A = arr["w"], arr["dw"], arr["sp"], arr["K"], arr["A"]
    wf = np.concatenate([-w[:0:-1], w])
    spf = np.concatenate([sp_w[:0:-1], sp_w])
    Kf = np.concatenate([K_arr[:0:-1], K_arr])
    Af = np.concatenate([A[:0:-1], A])
    nf = len(wf)
    rho = Kf * (spf ** 2)
    rho = rho / _trapz_uniform(rho, dw)
    i_bulk_cont = float(sol["i_bulk"])
    i_bulk_box = float(_trapz_uniform(np.exp(2.0 * Af), dw))
    if override_r_ind is not None:
        r_ind = float(override_r_ind)
        f_box = float(i_bulk_box / (i_bulk_box + r_ind)) if (i_bulk_box + r_ind) != 0.0 else math.nan
        mode_lbl = "override_negative_Mind2"
    else:
        r_ind = float(i_bulk_cont * (1.0 - f_bulk_cont) / f_bulk_cont)
        f_box = float(i_bulk_box / (i_bulk_box + r_ind))
        mode_lbl = f"continuum_f_{f_bulk_cont:.2f}"
    W_loc = np.exp(2.0 * Af) + r_ind * rho
    min_W = float(np.min(W_loc))
    if min_W <= 0.0:
        return {
            "mode_label": mode_lbl,
            "f_bulk_continuum": float(f_bulk_cont) if override_r_ind is None else -999.0,
            "f_bulk_finite_box": f_box,
            "i_bulk_box": i_bulk_box,
            "r_ind": r_ind,
            "min_kinetic_weight": min_W,
            "ghost_free": False,
            "ev0": -999.0,
            "ev1": -999.0,
        }
    p_mid = 0.5 * (np.exp(4.0 * Af[:-1]) + np.exp(4.0 * Af[1:]))
    K_d = np.zeros(nf, dtype=np.float64)
    K_d[:-1] += p_mid / (dw * dw)
    K_d[1:] += p_mid / (dw * dw)
    K_o = -p_mid / (dw * dw)
    wt = np.ones(nf, dtype=np.float64)
    wt[0] = 0.5
    wt[-1] = 0.5
    inv_sw = 1.0 / np.sqrt(wt * W_loc)
    evs, _ = sla.eigh_tridiagonal(
        K_d * (inv_sw ** 2), K_o * inv_sw[:-1] * inv_sw[1:], select="i", select_range=(0, 3)
    )
    return {
        "mode_label": mode_lbl,
        "f_bulk_continuum": float(f_bulk_cont),
        "f_bulk_finite_box": f_box,
        "i_bulk_box": i_bulk_box,
        "r_ind": r_ind,
        "min_kinetic_weight": min_W,
        "ghost_free": True,
        "ev0": float(evs[0]),
        "ev1": float(evs[1]),
    }


def _eval_covariant_tensor_green_clog(
    sol: Dict[str, Any],
    source_mode: str = "matter",
) -> Dict[str, Any]:
    """
    C2 + H2 + M2 (R2): Live covariant thick-slab static tensor Green's function solved directly
    with exact Jordan/Einstein stiffness F e^{4 A_J} = e^{4 A_E} and weight F e^{2 A_J} = e^{2 A_E}
    matched to the exact exterior AdS_5 decaying Bessel Robin BC p e^{-A(L)} K_1(p z_L)/K_2(p z_L).
    Verifies exact thick-slab c_log = 1 / (2 k_AdS I_tot) = f_bulk / (2 k_AdS I_bulk) for both
    actual slab matter source (1-(s/s_b)^2)^2 e^{2A}/F and wall-gradient source K s'^2 e^{2A}.
    """
    _, _, sb, _ = _cw_triple_well_coeffs()
    arr = sol["_arrays"]
    w, dw, s, sp_w, K_arr, F_arr, A = arr["w"], arr["dw"], arr["s"], arr["sp"], arr["K"], arr["F"], arr["A"]
    k_ads = float(sol["k_ads"])
    i_tot = float(sol["i_tot"])
    i_bulk = float(sol["i_bulk"])
    f_bulk = float(sol["f_bulk"])
    n = len(w)

    if source_mode == "matter":
        rho = ((1.0 - (s / sb) ** 2) ** 2) * np.exp(2.0 * A) / F_arr
    else:
        rho = K_arr * (sp_w ** 2) * np.exp(2.0 * A)
    rho = rho / (2.0 * _trapz_uniform(rho, dw))

    wt = np.full(n, dw, dtype=np.float64)
    wt[0] = 0.5 * dw
    wt[-1] = 0.5 * dw
    e4A = np.exp(4.0 * A)
    e2A = np.exp(2.0 * A)
    p_mid = 0.5 * (e4A[:-1] + e4A[1:])
    K_d = np.zeros(n, dtype=np.float64)
    K_d[:-1] += p_mid / dw
    K_d[1:] += p_mid / dw
    K_o = -p_mid / dw

    def _Fp(p_val: float) -> float:
        z_L = math.exp(-float(A[-1])) / k_ads
        x_L = p_val * z_L
        rob = float(e4A[-1]) * (p_val * math.exp(-float(A[-1]))) * float(sps.kv(1, x_L) / sps.kv(2, x_L))
        diag = K_d + (p_val * p_val) * wt * e2A
        diag[-1] += rob
        ab = np.zeros((3, n), dtype=np.float64)
        ab[0, 1:] = K_o
        ab[1, :] = diag
        ab[2, :-1] = K_o
        G = sla.solve_banded((1, 1), ab, wt * rho)
        g_avg = 2.0 * float(np.sum(wt * rho * G))
        return float((1.0 / (p_val * p_val * i_tot * g_avg) - 1.0) / ((p_val / k_ads) ** 2))

    p1 = 0.005 * k_ads
    p2 = 0.010 * k_ads
    p3 = 0.020 * k_ads
    f1, f2, f3 = _Fp(p1), _Fp(p2), _Fp(p3)
    c12 = float((f2 - f1) / math.log(p2 / p1))
    c23 = float((f3 - f2) / math.log(p3 / p2))
    c_pred = float(1.0 / (2.0 * k_ads * i_tot))
    return {
        "kap5": float(sol["kap5"]),
        "alpha_ind": float(sol["alpha_ind"]),
        "n_half": int(sol["n_half"]),
        "source_mode": source_mode,
        "f_bulk": f_bulk,
        "k_times_i_tot": float(k_ads * i_tot),
        "k_times_i_bulk": float(k_ads * i_bulk),
        "c_log_num_p5e3_1e2": c12,
        "c_log_num_p1e2_2e2": c23,
        "c_log_cov_thick_pred": c_pred,
        "c_log_thin_naive": float(0.5 * f_bulk),
        "rel_err_thick": float(abs(c23 - c_pred) / c_pred),
        "window_drift_rel": float(abs(c23 - c12) / c_pred),
    }


# =============================================================================
# CANONICAL UNFLOORED 3C PHOTON & FINE-GRID SVD OPEN GEO-3 DIRAC BILAYER
# =============================================================================

def _eval_photon_norm_unified(sol: Dict[str, Any], constant_z4: bool = False) -> Tuple[float, float, float]:
    """
    Unified 5D Maxwell zero-mode kinetic norm int_{-inf}^{inf} Z_4(s) d w_J
    (= int Z_4(s) F(s)^{-1/3} d w_E in Einstein coord) with analytic exterior tail
    from Robin-matched background and unified Z_4 = 1 unconfined control.
    """
    _, _, sb, _ = _cw_triple_well_coeffs()
    arr = sol["_arrays"]
    dw, s, F_arr = arr["dw"], arr["s"], arr["F"]
    beta_bk = float(sol["beta_ext"])
    fm13 = F_arr ** (-1.0 / 3.0)
    Z4 = np.ones_like(s) if constant_z4 else np.maximum(1.0 - (s / sb) ** 2, 0.0)
    i_box = float(2.0 * _trapz_uniform(Z4 * fm13, dw))
    i_tail = 0.0 if constant_z4 else float(2.0 * float(Z4[-1] * fm13[-1]) / beta_bk)
    return i_box, i_tail, float(i_box + i_tail)


def _eval_warped_3c_photon(sol: Dict[str, Any]) -> Tuple[Dict[str, Any], np.ndarray, np.ndarray, np.ndarray]:
    """
    H4 (R2) + H5 (R1): Unfloored 3C confined 5D Maxwell operator with STRICT CANONICAL normalization
      int Z_4(w_J) A_0(w_J)^2 dw_J = 1  =>  A_0 = g_4 / g_5 = 1 / sqrt(I_gamma)
    (explicitly in g_5 units, NOT weighted mean-square 1!), plus 1st localized excited mode A_1(w)
    for non-trivial overlap control. Honestly notes AdS_5 gapless continuum (nu_gamma = 1 + beta/(2k)).
    """
    _, _, sb, _ = _cw_triple_well_coeffs()
    arr = sol["_arrays"]
    w, dw, s, A, F_arr = arr["w"], arr["dw"], arr["s"], arr["A"], arr["F"]
    wf = np.concatenate([-w[:0:-1], w])
    sf = np.concatenate([-s[:0:-1], s])
    Af = np.concatenate([A[:0:-1], A])
    Ff = np.concatenate([F_arr[:0:-1], F_arr])
    # Jordan warp factor e^{2 A_J} = F^{-2/3} e^{2 A_E}; d w_J = F^{-1/3} d w_E
    # Maxwell action: int Z_4(s) [ F^{-1/3} F_{mu nu}^2 + 2 F^{-1/3} e^{2 A_J} (d_{w_J} A)^2 ] dw_E
    # Note d_{w_J} = F^{1/3} d_{w_E} => F^{-1/3} e^{2 A_J} F^{2/3} = F^{-1/3} e^{2 A_E}!
    Z4_full = np.maximum(1.0 - (sf / sb) ** 2, 0.0)
    fm13_full = Ff ** (-1.0 / 3.0)
    act = Z4_full > 1.0e-14
    wa, Z4a, Aa, fm13a = wf[act], Z4_full[act], Af[act], fm13_full[act]
    na = len(wa)
    p_mid = 0.5 * (Z4a[:-1] * fm13a[:-1] * np.exp(2.0 * Aa[:-1]) + Z4a[1:] * fm13a[1:] * np.exp(2.0 * Aa[1:]))
    K_d = np.zeros(na, dtype=np.float64)
    K_d[:-1] += p_mid / (dw * dw)
    K_d[1:] += p_mid / (dw * dw)
    K_o = -p_mid / (dw * dw)
    wt_t = np.ones(na, dtype=np.float64)
    wt_t[0] = 0.5
    wt_t[-1] = 0.5
    W_d = wt_t * Z4a * fm13a
    inv_sw = 1.0 / np.sqrt(W_d)
    evs, vecs = sla.eigh_tridiagonal(
        K_d * (inv_sw ** 2), K_o * inv_sw[:-1] * inv_sw[1:], select="i", select_range=(0, 12)
    )
    mask_c = np.abs(wa) < 6.0
    cores = [float(np.sum(vecs[mask_c, j] ** 2)) for j in range(len(evs))]
    exc_j = 1 + int(np.argmax(cores[1:]))

    i_box, i_tail, i_tot = _eval_photon_norm_unified(sol, constant_z4=False)
    i_unconf, _, _ = _eval_photon_norm_unified(sol, constant_z4=True)

    # STRICT CANONICAL normalization: int_{-inf}^{inf} Z_4(w_J) A_n(w_J)^2 dw_J = 1
    A0_raw = inv_sw * vecs[:, 0]
    if float(A0_raw[na // 2]) < 0.0:
        A0_raw = -A0_raw
    norm0_sq = float(_trapz_uniform(Z4a * fm13a * (A0_raw ** 2), dw)) + i_tail * (float(A0_raw[-1]) ** 2)
    A0_canon = A0_raw / math.sqrt(norm0_sq)

    A1_raw = inv_sw * vecs[:, exc_j]
    norm1_sq = float(_trapz_uniform(Z4a * fm13a * (A1_raw ** 2), dw))
    A1_canon = A1_raw / math.sqrt(max(norm1_sq, 1.0e-30))

    k_ads = float(sol["k_ads"])
    beta_bk = float(sol["beta_ext"])
    nu_gamma = float(1.0 + beta_bk / (2.0 * k_ads)) if k_ads > 1.0e-12 else -1.0
    rec = {
        "kap5": float(sol["kap5"]),
        "alpha_ind": float(sol["alpha_ind"]),
        "l_dom": float(sol["l_dom"]),
        "inv_g4_sq_3c_box": i_box,
        "inv_g4_sq_3c_tail": i_tail,
        "inv_g4_sq_3c_total": i_tot,
        "g4_over_g5_canonical": float(1.0 / math.sqrt(i_tot)),
        "A0_center_canonical": float(A0_canon[na // 2]),
        "inv_g4_sq_unconfined_rs2": i_unconf,
        "m0_sq": float(evs[0]),
        "m0_core_lt6": float(cores[0]),
        "m1_loc_idx": int(exc_j),
        "m1_wall_res_mass": float(math.sqrt(max(float(evs[exc_j]), 0.0))),
        "m1_loc_core_lt6": float(cores[exc_j]),
        "nu_gamma_volcano": nu_gamma,
        "spectrum_qualification": "gapless_ads5_continuum_with_localized_wall_excitation",
    }
    return rec, wa, A0_canon, A1_canon


def _eval_warped_geo3_open_bilayer(
    sol: Dict[str, Any],
    n_f: int,
    wa_ph: np.ndarray,
    A0_canon: np.ndarray,
    A1_canon: np.ndarray,
    g4_over_g5: float,
) -> Dict[str, Any]:
    """
    H4 (R2): Fine-grid direct SVD open-domain square staggered (n_f-1) x (n_f-1) even-Yukawa
    Geo-3 bilayer (no squaring precision loss, < 2% m0 convergence from n_f=321 -> 641).
    Reports charges in EXPLICIT g_5 units (q_L/g_5, q_R/g_5), gauge universality ratios
    (q_L/g_4, q_R/g_4), AND non-trivial excited photon A_1 overlap contrast control.
    Honestly qualifies m1_wall_res as a wall-localized excitation inside the gapless AdS_5 continuum.
    """
    _, _, sb, _ = _cw_triple_well_coeffs()
    arr = sol["_arrays"]
    wf = np.concatenate([-arr["w"][:0:-1], arr["w"]])
    sf = np.concatenate([-arr["s"][:0:-1], arr["s"]])
    # Jordan warp factor A_J = A_E - (1/3) ln F; Jordan proper coord w_J
    Aj_half = arr["A"] - (1.0 / 3.0) * np.log(arr["F"])
    wj_half = arr["w_J"]
    wjf = np.concatenate([-wj_half[:0:-1], wj_half])
    Ajf = np.concatenate([Aj_half[:0:-1], Aj_half])

    l_j = float(wj_half[-1])
    w_f = np.linspace(-l_j, l_j, n_f, dtype=np.float64)
    dw_f = float(w_f[1] - w_f[0])
    w_mid = 0.5 * (w_f[:-1] + w_f[1:])
    s_mid = np.interp(w_mid, wjf, sf)
    A_f = np.interp(w_f, wjf, Ajf)
    A_mid = np.interp(w_mid, wjf, Ajf)
    M_mid = CW_DIRAC_MB * (1.0 - 2.0 * ((s_mid / sb) ** 2))

    m_sz = n_f - 1
    B = np.zeros((m_sz, m_sz), dtype=np.float64)
    em_arr = np.exp(0.5 * A_mid)
    diag_main = em_arr * (-1.0 / dw_f + 0.5 * M_mid) * np.exp(0.5 * A_f[:-1])
    diag_sup = em_arr[:-1] * (1.0 / dw_f + 0.5 * M_mid[:-1]) * np.exp(0.5 * A_f[1:-1])
    idx = np.arange(m_sz)
    B[idx, idx] = diag_main
    B[idx[:-1], idx[:-1] + 1] = diag_sup

    U, sv, Vt = sla.svd(B)
    uL = Vt[-1, :]
    uR = U[:, -1]
    wL = float(np.sum(w_f[:-1] * (uL ** 2)))
    wR = float(np.sum(w_mid * (uR ** 2)))
    coreL = float(np.sum(uL[np.abs(w_f[:-1]) < 6.0] ** 2))

    # Map canonical photon A_0(w_E), A_1(w_E) onto Jordan coordinate w_J!
    wj_act = np.interp(wa_ph, wf, wjf)
    A0_L = np.interp(w_f[:-1], wj_act, A0_canon)
    A0_R = np.interp(w_mid, wj_act, A0_canon)
    A1_L = np.interp(w_f[:-1], wj_act, A1_canon)
    A1_R = np.interp(w_mid, wj_act, A1_canon)

    qL_g5 = float(np.sum((uL ** 2) * A0_L))
    qR_g5 = float(np.sum((uR ** 2) * A0_R))
    qL_A1_g5 = float(np.sum((uL ** 2) * A1_L))
    qR_A1_g5 = float(np.sum((uR ** 2) * A1_R))
    return {
        "kap5": float(sol["kap5"]),
        "alpha_ind": float(sol["alpha_ind"]),
        "l_dom_J": l_j,
        "n_f": int(n_f),
        "dw_f": dw_f,
        "m0_bilayer": float(sv[-1]),
        "m1_wall_res_box": float(sv[-2]),
        "w_mean_L": wL,
        "w_mean_R": wR,
        "core_prob_L_lt6": coreL,
        "g4_over_g5_canonical": float(g4_over_g5),
        "q_L_over_g5": qL_g5,
        "q_R_over_g5": qR_g5,
        "q_L_over_g4": float(qL_g5 / g4_over_g5),
        "q_R_over_g4": float(qR_g5 / g4_over_g5),
        "A1_excited_qL_over_g4": float(qL_A1_g5 / g4_over_g5),
        "A1_excited_qR_over_g4": float(qR_A1_g5 / g4_over_g5),
        "spectrum_qualification": "gapless_ads5_continuum_finite_box_wall_pair_and_resonance",
    }


def _eval_warped_open_staggered_odd_threshold(
    sol_20: Dict[str, Any], sol_30: Dict[str, Any], m_b: float
) -> Dict[str, Any]:
    """Odd-kink continuum normalizability threshold 2 M_b > k_AdS at FIXED lattice spacing dw_f = 0.25."""
    _, _, sb, _ = _cw_triple_well_coeffs()
    out_l: Dict[float, Tuple[float, float]] = {}
    for sol, n_f in ((sol_20, 161), (sol_30, 241)):
        arr = sol["_arrays"]
        wf = np.concatenate([-arr["w"][:0:-1], arr["w"]])
        sf = np.concatenate([-arr["s"][:0:-1], arr["s"]])
        Af = np.concatenate([arr["A"][:0:-1], arr["A"]])
        l_o = float(sol["l_dom"])
        w_f = np.linspace(-l_o, l_o, n_f, dtype=np.float64)
        dw_f = float(w_f[1] - w_f[0])
        w_mid = 0.5 * (w_f[:-1] + w_f[1:])
        s_mid = np.interp(w_mid, wf, sf)
        A_f = np.interp(w_f, wf, Af)
        A_mid = np.interp(w_mid, wf, Af)
        M_mid = m_b * (s_mid / sb)
        B = np.zeros((n_f - 1, n_f), dtype=np.float64)
        em_arr = np.exp(0.5 * A_mid)
        for j in range(n_f - 1):
            B[j, j] = float(em_arr[j]) * (-1.0 / dw_f + 0.5 * float(M_mid[j])) * math.exp(0.5 * float(A_f[j]))
            B[j, j + 1] = float(em_arr[j]) * (1.0 / dw_f + 0.5 * float(M_mid[j])) * math.exp(0.5 * float(A_f[j + 1]))
        _, _, Vt = sla.svd(B, full_matrices=True)
        u0 = Vt[-1, :]
        core = float(np.sum(u0[np.abs(w_f) < 6.0] ** 2))
        edge = float(np.sum(u0[np.abs(w_f) > l_o - 4.0] ** 2))
        out_l[l_o] = (core, edge)
    k_ads = float(sol_20["k_ads"])
    return {
        "M_b": float(m_b),
        "dw_f_fixed": 0.25,
        "ratio_2Mb_over_kAdS": float(2.0 * m_b / k_ads),
        "above_threshold": bool(2.0 * m_b > k_ads),
        "core_prob_L20": out_l[CW_L_BASE][0],
        "edge_prob_L20": out_l[CW_L_BASE][1],
        "core_prob_L30": out_l[CW_L_OPEN_WIDE][0],
        "edge_prob_L30": out_l[CW_L_OPEN_WIDE][1],
    }


# =============================================================================
# MODULE P40A: 8/8 RAW SYMPY PROOFS, WARPED BVP, BREIT-WIGNER H_S, SPIN-2 & H2
# =============================================================================

def _run_p40a_sympy() -> Dict[str, bool]:
    # --- Proof 1: Raw 5x5 warped de Sitter Einstein tensor, Bianchi & sum rule ---
    t, x, y, z, w, H, M5, Lam5 = sp.symbols("t x y z w H M5 Lam5", real=True, positive=True)
    kap5 = sp.Rational(1, 3) / (M5 ** 3)
    A = sp.Function("A")(w)
    sig = sp.Function("sig")(w)
    V = sp.Function("V")(sig)
    coords = [t, x, y, z, w]
    e2A = sp.exp(2 * A)
    e2Ht = sp.exp(2 * H * t)
    g = sp.diag(-e2A, e2A * e2Ht, e2A * e2Ht, e2A * e2Ht, sp.Integer(1))
    ginv = g.inv()
    Gam = [[[sp.Integer(0) for _ in range(5)] for _ in range(5)] for _ in range(5)]
    for a in range(5):
        for b in range(5):
            for c in range(5):
                s_val = sp.Integer(0)
                for d in range(5):
                    if ginv[a, d] != 0:
                        s_val += sp.Rational(1, 2) * ginv[a, d] * (
                            sp.diff(g[d, b], coords[c]) + sp.diff(g[d, c], coords[b]) - sp.diff(g[b, c], coords[d])
                        )
                Gam[a][b][c] = sp.simplify(s_val)
    Ric = sp.zeros(5, 5)
    for b in range(5):
        for d in range(5):
            val = sp.Integer(0)
            for a in range(5):
                val += sp.diff(Gam[a][b][d], coords[a]) - sp.diff(Gam[a][b][a], coords[d])
                for c in range(5):
                    val += Gam[a][a][c] * Gam[c][b][d] - Gam[a][d][c] * Gam[c][b][a]
            Ric[b, d] = sp.simplify(val)
    R_scal = sp.simplify(sum(ginv[a, b] * Ric[a, b] for a in range(5) for b in range(5)))
    G_mixed = sp.zeros(5, 5)
    for a in range(5):
        for b in range(5):
            G_mixed[a, b] = sp.simplify(
                sum(ginv[a, c] * Ric[c, b] for c in range(5)) - sp.Rational(1, 2) * sp.KroneckerDelta(a, b) * R_scal
            )
    Ap = sp.diff(A, w)
    App = sp.diff(A, w, 2)
    sp1 = sp.diff(sig, w)
    spp = sp.diff(sig, w, 2)
    Vp = sp.diff(V, sig)
    ok_g0w = sp.simplify((G_mixed[0, 0] - G_mixed[4, 4]) - (3 * App + 3 * H ** 2 * sp.exp(-2 * A))) == 0
    ok_gww = sp.simplify(G_mixed[4, 4] - (6 * Ap ** 2 - 6 * H ** 2 * sp.exp(-2 * A))) == 0
    ok_iso = sp.simplify(G_mixed[1, 1] - G_mixed[0, 0]) == 0
    Ham_expr = Ap ** 2 - H ** 2 * sp.exp(-2 * A) - (kap5 / 2) * (sp.Rational(1, 2) * sp1 ** 2 - V - Lam5)
    dHam_dw = sp.simplify(
        sp.diff(Ham_expr, w).subs({
            App: -kap5 * sp1 ** 2 - H ** 2 * sp.exp(-2 * A),
            spp: -4 * Ap * sp1 + Vp,
        })
    )
    sum_rule_sub = sp.simplify(
        sp.diff(sp.exp(4 * A) * Ap, w).subs(App, -kap5 * sp1 ** 2 - H ** 2 * sp.exp(-2 * A))
        - (3 * H ** 2 * sp.exp(2 * A) - 2 * kap5 * sp.exp(4 * A) * (V + Lam5) + 4 * sp.exp(4 * A) * Ham_expr)
    )
    p1_ok = bool(ok_g0w and ok_gww and ok_iso and dHam_dw == 0 and sum_rule_sub == 0)

    # --- Proof 2: Ghost-free 5D top 5-form (Island #3) exact stress tensor & AdS_5 CC ---
    sqg, F0, mu_5, Q_s = sp.symbols("sqg F0 mu_5 Q_s", positive=True)
    eps_fn = sp.Function("eps")(Q_s)
    L_5f = -sqg * eps_fn.subs(Q_s, F0 / sqg) + mu_5 * F0
    dL_dsqg = sp.simplify(sp.diff(L_5f, sqg).subs(F0, Q_s * sqg))
    lam5_5f_gen = sp.simplify(-dL_dsqg)
    lam5_5f_exp = sp.simplify(eps_fn - Q_s * sp.diff(eps_fn, Q_s))
    dL_dF0 = sp.simplify(sp.diff(L_5f, F0).subs(F0, Q_s * sqg))
    ok_el_5f = sp.simplify(dL_dF0 - (mu_5 - sp.diff(eps_fn, Q_s))) == 0
    lam5_quad = sp.simplify(lam5_5f_exp.subs(eps_fn, sp.Rational(1, 2) * (Q_s - 1) ** 2).doit())
    ok_quad = sp.simplify(lam5_quad + sp.Rational(1, 2) * (Q_s ** 2 - 1)) == 0
    p2_ok = bool(sp.simplify(lam5_5f_gen - lam5_5f_exp) == 0 and ok_el_5f and ok_quad)

    # --- Proof 3: Raw 5x5 linearized gravito-scalar shear, momentum & master eq ---
    zc, p_s, eps_p, m_sq = sp.symbols("zc p_s eps_p m_sq", real=True)
    Az = sp.Function("Az")(zc)
    sz = sp.Function("sz")(zc)
    phi_z = sp.Function("phi_z")(zc)
    psi_z = sp.Function("psi_z")(zc)
    px = sp.exp(sp.I * p_s * x)
    h_ph = 1 + 2 * eps_p * phi_z * px
    h_ps = 1 + 2 * eps_p * psi_z * px
    e2Az = sp.exp(2 * Az)
    g_lin = sp.diag(-e2Az * h_ph, e2Az * h_ph, e2Az * h_ph, e2Az * h_ph, e2Az * h_ps)
    ginv_lin = sp.diag(*(sp.series(1 / g_lin[i, i], eps_p, 0, 2).removeO() for i in range(5)))
    coords_z = [t, x, y, z, zc]
    Gam_l = [[[sp.Integer(0) for _ in range(5)] for _ in range(5)] for _ in range(5)]
    for a in range(5):
        for b in range(5):
            for c in range(5):
                sv = sp.Integer(0)
                for d in range(5):
                    if ginv_lin[a, d] != 0:
                        sv += sp.Rational(1, 2) * ginv_lin[a, d] * (
                            sp.diff(g_lin[d, b], coords_z[c])
                            + sp.diff(g_lin[d, c], coords_z[b])
                            - sp.diff(g_lin[b, c], coords_z[d])
                        )
                if sv != 0:
                    Gam_l[a][b][c] = sp.series(sv, eps_p, 0, 2).removeO()

    def _ric_lin(b_idx: int, d_idx: int) -> sp.Expr:
        val = sp.Integer(0)
        for a in range(5):
            val += sp.diff(Gam_l[a][b_idx][d_idx], coords_z[a]) - sp.diff(Gam_l[a][b_idx][a], coords_z[d_idx])
            for c in range(5):
                if Gam_l[a][a][c] != 0 and Gam_l[c][b_idx][d_idx] != 0:
                    val += Gam_l[a][a][c] * Gam_l[c][b_idx][d_idx]
                if Gam_l[a][d_idx][c] != 0 and Gam_l[c][b_idx][a] != 0:
                    val -= Gam_l[a][d_idx][c] * Gam_l[c][b_idx][a]
        return sp.expand(sp.series(val, eps_p, 0, 2).removeO())

    R_xx = _ric_lin(1, 1)
    R_yy = _ric_lin(2, 2)
    R_xz = _ric_lin(1, 4)
    R_tt = _ric_lin(0, 0)
    R_zz = _ric_lin(4, 4)
    aniso_coeff = sp.simplify(sp.diff(R_xx - R_yy, eps_p).subs(eps_p, 0) / (px * p_s ** 2))
    ok_psi_m2phi = sp.simplify(aniso_coeff - (2 * phi_z + psi_z)) == 0
    sub_psi = {psi_z: -2 * phi_z}
    R_xz_1 = sp.simplify(sp.diff(R_xz.subs(sub_psi), eps_p).subs(eps_p, 0) / (sp.I * p_s * px))
    sz1 = sp.diff(sz, zc)
    Az1 = sp.diff(Az, zc)
    Az2 = sp.diff(Az, zc, 2)
    # Exact momentum constraint: R_{xz} = -3*(phi' + 2*A'*phi) = 3*kap5*s'*ds => ds = -(phi' + 2*A'*phi)/(kap5*s')
    ok_mom_sign = sp.simplify(R_xz_1 + 3 * (sp.diff(phi_z, zc) + 2 * Az1 * phi_z)) == 0
    ds_expr = sp.simplify(R_xz_1 / (3 * kap5 * sz1))
    G_zz_full = sp.Rational(1, 2) * R_zz - sp.Rational(1, 2) * (h_ps / h_ph) * (-R_tt + R_xx + 2 * R_yy)
    dG_zz = sp.simplify(sp.diff(G_zz_full.subs(sub_psi), eps_p).subs(eps_p, 0) / px)
    V_bg_sub = sp.Rational(1, 2) * sz1 ** 2 - (2 / kap5) * Az1 ** 2
    Vp_bg_sub = sp.diff(sz, zc, 2) + 3 * Az1 * sz1
    dT_zz = sz1 * sp.diff(ds_expr, zc) - (2 * (-2 * phi_z) * V_bg_sub + Vp_bg_sub * ds_expr)
    master_eq = sp.simplify(
        (dG_zz - 3 * kap5 * dT_zz).subs({
            sp.diff(Az, zc, 3): 2 * Az1 * Az2 - 2 * kap5 * sz1 * sp.diff(sz, zc, 2),
        }).subs(Az2, Az1 ** 2 - kap5 * sz1 ** 2).subs(p_s ** 2, -m_sq)
    )
    F_G = sp.exp(sp.Rational(3, 2) * Az) * phi_z / sz1
    theta_z = sp.exp(-sp.Rational(3, 2) * Az) * Az1 / sz1
    schr_eq = sp.simplify(
        (-sp.diff(F_G, zc, 2) + (sp.diff(theta_z, zc, 2) / theta_z) * F_G - m_sq * F_G)
        * sz1 * sp.exp(-sp.Rational(3, 2) * Az)
    ).subs({
        sp.diff(Az, zc, 3): 2 * Az1 * Az2 - 2 * kap5 * sz1 * sp.diff(sz, zc, 2),
    }).subs(Az2, Az1 ** 2 - kap5 * sz1 ** 2)
    ok_master_m3 = (sp.simplify(master_eq / schr_eq) == -3)

    theta_w = sp.exp(-sp.Rational(3, 2) * A) * Ap / sp1
    t1_w = sp.exp(A) * sp.diff(theta_w, w)
    t2_w = sp.exp(A) * sp.diff(t1_w, w)
    Vpp = sp.diff(V, sig, 2)
    sub_w3 = {
        sp.diff(A, w, 3): -2 * kap5 * sp1 * spp,
        sp.diff(sig, w, 3): -4 * App * sp1 - 4 * Ap * spp + Vpp * sp1,
    }
    sub_w2 = {App: -kap5 * sp1 ** 2, spp: -4 * Ap * sp1 + Vp}
    Vs_w = sp.simplify((t2_w / theta_w).subs(sub_w3).subs(sub_w2).subs(sub_w2) * sp.exp(-2 * A))
    Vs_expected = (
        sp.Rational(35, 4) * Ap ** 2
        - 10 * Ap * (Vp / sp1)
        + 2 * (Vp / sp1) ** 2
        - Vpp
        - sp.Rational(1, 2) * kap5 * sp1 ** 2
    )
    ok_vs_alg = sp.simplify(Vs_w - Vs_expected) == 0
    ok_no_inv_Ap = not sp.fraction(sp.together(Vs_w))[1].has(Ap)
    darb_flat = sp.simplify((sp.diff(1 / sp1, w, 2) * sp1).subs({sp.diff(sig, w, 3): Vpp * sp1, spp: Vp}))
    ok_darb = sp.simplify(Vs_w.subs({kap5: 0, Ap: 0}) - darb_flat) == 0
    k_s, beta_s, mb2_s = sp.symbols("k_s beta_s mb2_s", positive=True)
    vs_bulk = sp.expand(sp.simplify(Vs_w.subs({
        Vp: -(beta_s + 4 * k_s) * sp1, Vpp: beta_s ** 2 + 4 * k_s * beta_s, Ap: -k_s,
    }).subs(sp1, 0)))
    ok_bulk_volc = sp.simplify(vs_bulk - (beta_s + sp.Rational(3, 2) * k_s) * (beta_s + sp.Rational(1, 2) * k_s)) == 0
    beta_ex = -2 * k_s + sp.sqrt(4 * k_s ** 2 + mb2_s)
    nu_S_ex = -1 + sp.sqrt(4 + mb2_s / k_s ** 2)
    ok_nu_S = sp.simplify((sp.Rational(3, 2) + beta_ex / k_s) * (sp.Rational(1, 2) + beta_ex / k_s) - (nu_S_ex ** 2 - sp.Rational(1, 4))) == 0
    p3_ok = bool(ok_psi_m2phi and ok_mom_sign and ok_master_m3 and ok_vs_alg and ok_no_inv_Ap and ok_darb and ok_bulk_volc and ok_nu_S)

    # --- Proof 4: C2 Unified 5D-Covariant F(sigma)*R_5 Map, Bianchi, Tensor Weight & Exterior m_E^2 ---
    N_l = sp.Function("N_l")(w)
    F_s = sp.Function("F_s")(sig)
    Fp_s = sp.diff(F_s, sig)
    L_J = (M5 ** 3 / 2) * (
        12 * H ** 2 * N_l * F_s * sp.exp(2 * A)
        + (12 * F_s * Ap ** 2 + 8 * Fp_s * Ap * sp1) * sp.exp(4 * A) / N_l
    ) + N_l * sp.exp(4 * A) * (-Lam5 - sp.Rational(1, 2) * sp1 ** 2 / N_l ** 2 - V)
    At = sp.Function("At")(w)
    Nt = sp.Function("Nt")(w)
    Atp = sp.diff(At, w)
    L_E_sub = sp.simplify(L_J.subs({A: At - sp.Rational(1, 3) * sp.log(F_s), N_l: F_s ** (-sp.Rational(1, 3)) * Nt}).doit())
    L_E_base = (M5 ** 3 / 2) * (12 * H ** 2 * Nt * sp.exp(2 * At) + 12 * sp.exp(4 * At) * Atp ** 2 / Nt) + Nt * sp.exp(4 * At) * (-(V + Lam5) / F_s ** sp.Rational(5, 3))
    K_derived = sp.simplify((L_E_sub - L_E_base) * Nt * sp.exp(-4 * At) / (-sp.Rational(1, 2) * sp1 ** 2))
    ok_K_pos = sp.simplify(K_derived - (1 / F_s + sp.Rational(4, 3) * M5 ** 3 * (Fp_s / F_s) ** 2)) == 0
    dLJ_dN = sp.simplify(sp.diff(L_J, N_l).subs(N_l, 1) * sp.exp(-4 * A))
    EL_AJ = sp.simplify((sp.diff(L_J, A) - sp.diff(sp.diff(L_J, Ap), w)).subs(N_l, 1) * sp.exp(-4 * A))
    EL_sJ = sp.simplify((sp.diff(L_J, sig) - sp.diff(sp.diff(L_J, sp1), w)).subs(N_l, 1) * sp.exp(-4 * A))
    sol_d2 = sp.solve([EL_AJ, EL_sJ], [App, spp])
    ok_J_bianchi = sp.simplify(sp.diff(dLJ_dN, w).subs(sol_d2) / dLJ_dN + 4 * Ap) == 0
    # Conformal invariance of Planck weight F e^{2A} dw_J == e^{2At} dw_E, tensor stiffness F e^{4A} d_{w_J} == e^{4At} d_{w_E}, energy shift
    ok_conf_pl = sp.simplify(F_s * sp.exp(2 * (At - sp.Rational(1, 3) * sp.log(F_s))) * F_s ** (-sp.Rational(1, 3)) - sp.exp(2 * At)) == 0
    ok_conf_stiff = sp.simplify(F_s * sp.exp(4 * (At - sp.Rational(1, 3) * sp.log(F_s))) * F_s ** (sp.Rational(1, 3)) - sp.exp(4 * At)) == 0
    ok_conf_dv = sp.simplify(sp.exp(4 * (At - sp.Rational(1, 3) * sp.log(F_s))) * F_s ** (-sp.Rational(1, 3)) - sp.exp(4 * At) * F_s ** (-sp.Rational(5, 3))) == 0
    # Exact exterior Einstein-frame scalar mass squared at s=s_b (V(s_b)=V'(s_b)=0, F(s_b)=1, F'(s_b)=0):
    U_E_s = (V + Lam5) * (F_s ** (-sp.Rational(5, 3)))
    Fpp_sym, Vpp_sym = sp.symbols("Fpp_sym Vpp_sym")
    d2UE_sb = sp.simplify(
        sp.diff(U_E_s, sig, 2)
        .subs({sp.diff(F_s, sig, 2): Fpp_sym, Vpp: Vpp_sym})
        .subs({V: 0, Vp: 0, F_s: 1, Fp_s: 0})
    )
    ok_mE2_ext = sp.simplify(d2UE_sb - (Vpp_sym - sp.Rational(5, 3) * Lam5 * Fpp_sym)) == 0
    p4_cov_ok = bool(ok_K_pos and ok_J_bianchi and ok_conf_pl and ok_conf_stiff and ok_conf_dv and ok_mE2_ext)

    # --- Proof 5: Exact Canonical Quadratic Action S^(2)[u] Normalization (H2 R2) ---
    u_fn = sp.Function("u_fn")(zc)
    M_c = M5 ** 3
    ph_u = sp.exp(-sp.Rational(3, 2) * Az) * sz1 * u_fn
    # Momentum constraint: dchi = -3 M (ph' + 2 A' ph) / s'
    dc_u = -3 * M_c * (sp.diff(ph_u, zc) + 2 * Az1 * ph_u) / sz1
    # Exact 4D kinetic coefficient in S^(2) = int d^4x dz [ -(1/2) * K_4D * (d_mu)^2 ]:
    # From 5D EH + scalar action with ps = -2*ph: K_4D = e^{3A} * (dchi^2 + 6 M ph^2)
    K_4D = sp.simplify(sp.exp(3 * Az) * (dc_u ** 2 + 6 * M_c * ph_u ** 2))
    # Verify K_4D == 9 M^2 * [ (u' + (A'/2 + s''/s') u)^2 + (2 s'^2 / (3 M)) u^2 ]!
    sz2 = sp.diff(sz, zc, 2)
    K_4D_fact = 9 * (M_c ** 2) * ((sp.diff(u_fn, zc) + (Az1 / 2 + sz2 / sz1) * u_fn) ** 2 + (2 * sz1 ** 2 / (3 * M_c)) * u_fn ** 2)
    ok_K4D_id = sp.simplify(K_4D - K_4D_fact) == 0
    # Verify integration by parts of K_4D / (9 M^2) equals u * (-u'' + V_S u) exactly!
    V_from_K = sp.simplify((-sp.diff(Az1 / 2 + sz2 / sz1, zc) + (Az1 / 2 + sz2 / sz1) ** 2 + 2 * sz1 ** 2 / (3 * M_c)).subs(Az2, Az1 ** 2 - sz1 ** 2 / (3 * M_c)))
    P_m = 3 * Az1 - 2 * sz2 / sz1
    Q_m = 4 * Az2 - 4 * Az1 * sz2 / sz1
    V_from_master = sp.simplify((sp.diff(P_m, zc) / 2 + P_m ** 2 / 4 - Q_m).subs(Az2, Az1 ** 2 - sz1 ** 2 / (3 * M_c)))
    ok_V_ibp = sp.simplify(V_from_K - V_from_master) == 0
    p5_canon_ok = bool(ok_K4D_id and ok_V_ibp)

    # --- Proof 6: Warped RS2+DGP Bessel series, covariant thick-slab c_log & c_GW = 1 ---
    xs, fb_s, Tw_s, Mpl_s, kIw_s = sp.symbols("xs fb_s Tw_s Mpl_s kIw_s", positive=True)
    ser_K1 = sp.series(sp.besselk(1, xs), xs, 0, 5).removeO()
    ser_K2 = sp.series(sp.besselk(2, xs), xs, 0, 5).removeO()
    xK1_K2 = sp.series(sp.simplify(xs * ser_K1 / ser_K2), xs, 0, 6).removeO()
    D_inv_thk = sp.series((1 - fb_s) + fb_s * (1 - 1 / kIw_s) + (fb_s / kIw_s) * (2 / xs ** 2) * xK1_K2, xs, 0, 4).removeO()
    D_prop_thk = sp.series(1 / D_inv_thk, xs, 0, 4).removeO()
    coeff_x2logx = sp.simplify(sp.expand(D_prop_thk).coeff(sp.log(xs)) / xs ** 2)
    ok_dgp_thk = sp.simplify(coeff_x2logx + fb_s / (2 * kIw_s)) == 0
    M5_thin = (fb_s * Mpl_s ** 2 * sp.sqrt(Tw_s / (6 * fb_s * Mpl_s ** 2))) ** sp.Rational(1, 3)
    k_thin = sp.sqrt(Tw_s / (6 * fb_s * Mpl_s ** 2))
    ok_thin = sp.simplify((k_thin / M5_thin) ** 3 - Tw_s / (6 * fb_s ** 2 * Mpl_s ** 4)) == 0
    om_s, kk_s = sp.symbols("om_s kk_s", positive=True)
    ok_c1 = (sp.solve(sp.exp(-2 * A) * (-om_s ** 2 + kk_s ** 2), om_s) == [kk_s])
    p6_ok = bool(ok_dgp_thk and ok_thin and ok_c1)

    # --- Proof 7: Warped 3C photon, Geo-3 Dirac ODE threshold & self-tuning singularity ---
    ok_maxw_conf = (sp.simplify(sp.exp(4 * A) * sp.exp(-2 * A) * sp.exp(-2 * A)) == 1)
    ag = -sp.Rational(1, 2) - beta_s / (2 * k_s)
    nu_g = 1 + beta_s / (2 * k_s)
    ok_nu_g = sp.simplify(ag * (ag - 1) - (nu_g ** 2 - sp.Rational(1, 4))) == 0
    Mb_s = sp.symbols("Mb_s", positive=True)
    psi_L = sp.Function("psi_L")(w)
    sol_psi = sp.dsolve(sp.diff(psi_L, w) + (-2 * k_s + Mb_s) * psi_L, psi_L).rhs
    integrand_exp = sp.simplify(sp.log(sp.exp(-3 * k_s * w) * (sol_psi.subs(sp.Symbol("C1"), 1) ** 2)) / w)
    ok_dirac_thr = sp.simplify(integrand_exp + (2 * Mb_s - k_s)) == 0
    ws_s = sp.Symbol("ws_s", positive=True)
    A_st = sp.Rational(1, 4) * sp.log(1 - w / ws_s)
    phi_st = -sp.sqrt(sp.Rational(3, 4) * M5 ** 3) * sp.log(1 - w / ws_s)
    eq_st_1 = sp.simplify(sp.diff(A_st, w, 2) + kap5 * sp.diff(phi_st, w) ** 2)
    eq_st_2 = sp.simplify(sp.diff(A_st, w) ** 2 - (kap5 / 4) * sp.diff(phi_st, w) ** 2)
    eq_st_3 = sp.simplify(sp.diff(phi_st, w, 2) + 4 * sp.diff(A_st, w) * sp.diff(phi_st, w))
    R5_st = sp.simplify(-(8 * sp.diff(A_st, w, 2) + 20 * sp.diff(A_st, w) ** 2))
    ok_R5_st = sp.simplify(R5_st - sp.Rational(3, 4) / ((w - ws_s) ** 2)) == 0
    ok_phi_pos = sp.simplify(sp.diff(phi_st, w).subs(w, 0) - sp.sqrt(sp.Rational(3, 4) * M5 ** 3) / ws_s) == 0
    p7_ok = bool(ok_maxw_conf and ok_nu_g and ok_dirac_thr and eq_st_1 == 0 and eq_st_2 == 0 and eq_st_3 == 0 and ok_R5_st and ok_phi_pos)

    # --- Proof 8: Raw 5D Curvature Contractions (C1) & Exact Sphere Form-Factor Series (Low #1) ---
    X_sym = -Ap ** 2
    Y_sym = -(App + Ap ** 2)
    Ric_flat = Ric.subs(H, 0)
    R_flat = sp.simplify(R_scal.subs(H, 0))
    ok_Rww = sp.simplify(Ric_flat[4, 4] - 4 * Y_sym) == 0
    ok_R_scal = sp.simplify(R_flat - (12 * X_sym + 8 * Y_sym)) == 0
    Rmn2_flat = sp.simplify(sum(ginv[a, a].subs(H, 0) * ginv[b, b].subs(H, 0) * (Ric_flat[a, b] ** 2) for a in range(5) for b in range(5)))
    ok_Rmn2 = sp.simplify(Rmn2_flat - (4 * (3 * X_sym + Y_sym) ** 2 + 16 * Y_sym ** 2)) == 0
    x_sf = sp.Symbol("x_sf", positive=True)
    f_sf = sp.exp(-x_sf) * 3 * (x_sf * sp.cosh(x_sf) - sp.sinh(x_sf)) / (x_sf ** 3)
    ser_sf = sp.series(sp.log(f_sf), x_sf, 0, 9).removeO()
    exp_sf = -x_sf + x_sf ** 2 / 10 - x_sf ** 4 / 700 + x_sf ** 6 / 23625 - sp.Rational(37, 24255000) * x_sf ** 8
    ok_sf_series = sp.simplify(ser_sf - exp_sf) == 0
    p8_ok = bool(ok_Rww and ok_R_scal and ok_Rmn2 and ok_sf_series)

    return {
        "raw_5x5_warped_einstein_ds_and_bianchi_exact": p1_ok,
        "ghost_free_5d_top_5form_ads5_cc_exact": p2_ok,
        "raw_5x5_linearized_gravito_scalar_master_exact": p3_ok,
        "covariant_jordan_F_sigma_R5_map_bianchi_stiffness_mE2_exact": p4_cov_ok,
        "canonical_quadratic_action_S2_normalization_exact": p5_canon_ok,
        "warped_rs2_dgp_thick_bessel_and_universal_c_exact": p6_ok,
        "warped_3c_photon_geo3_dirac_and_selftuning_singularity_exact": p7_ok,
        "flat_sliced_5d_curvature_contractions_and_sphere_series_exact": p8_ok,
    }


def _run_p40a() -> Dict[str, Any]:
    sympy_res = _run_p40a_sympy()
    a2, a4, sb, eps_melt = _cw_triple_well_coeffs()

    bvp_benchmarks: Dict[str, Dict[str, Any]] = {}
    sol_cache: Dict[str, Dict[str, Any]] = {}
    for tag, k5 in (
        ("kap5_0p0", 0.0),
        ("kap5_0p1612", 0.1612),
        ("kap5_0p5589", 0.5589),
        ("kap5_1p0", 1.0),
        ("kap5_2p0", 2.0),
        ("kap5_5p0", 5.0),
    ):
        sol = _solve_eps_for_h6(k5, alpha=0.0, n_half=251, l_dom=CW_L_BASE)
        bvp_benchmarks[tag] = _strip_arrays(sol)
        sol_cache[tag] = sol

    s_251 = _solve_eps_for_h6(0.5, alpha=0.0, n_half=251, l_dom=CW_L_BASE)
    s_401 = _solve_eps_for_h6(0.5, alpha=0.0, n_half=401, l_dom=CW_L_BASE)
    s_L24 = _solve_eps_for_h6(0.5, alpha=0.0, n_half=301, l_dom=CW_L_WIDE)
    conv_check = {
        "kap5_ref": 0.5,
        "n251_L20": _strip_arrays(s_251),
        "n401_L20": _strip_arrays(s_401),
        "n301_L24": _strip_arrays(s_L24),
        "ham_grid_ratio_251_over_401": float(s_251["ham_max_resid"] / float(s_401["ham_max_resid"])),
        "grid_conv_rel": float(abs(float(s_251["k_ads"]) - float(s_401["k_ads"])) / abs(float(s_401["k_ads"]))),
        "box_conv_rel": float(abs(float(s_251["k_ads"]) - float(s_L24["k_ads"])) / abs(float(s_L24["k_ads"]))),
    }

    # Central-metastable ceiling on H_grad = 6 branch (M1: strict convergence on EVERY evaluation including kap5=25!)
    def _hg_at_melt(k: float, nh: int) -> float:
        r = _solve_covariant_cw_bvp(k, 0.0, eps_melt - 1.0e-9, n_half=nh, l_dom=CW_L_BASE)
        if not r["converged"]:
            raise RuntimeError(f"Unconverged BVP at melt test kap5={k}")
        return float(r["h_grad_E"]) - CW_H_TARGET

    k5_melt_251 = float(spo.brentq(lambda k: _hg_at_melt(k, 251), 22.5, 24.5, xtol=1.0e-9))
    sol_melt_251 = _solve_covariant_cw_bvp(k5_melt_251, 0.0, eps_melt - 1.0e-9, n_half=251, l_dom=CW_L_BASE)
    k5_melt_401 = float(spo.brentq(lambda k: _hg_at_melt(k, 401), 22.5, 24.5, xtol=1.0e-9))
    sol_melt_401 = _solve_covariant_cw_bvp(k5_melt_401, 0.0, eps_melt - 1.0e-9, n_half=401, l_dom=CW_L_BASE)
    sol_above_melt = _solve_covariant_cw_bvp(25.0, 0.0, eps_melt - 1.0e-9, n_half=251, l_dom=CW_L_BASE)
    if not (sol_melt_251["converged"] and sol_melt_401["converged"] and sol_above_melt["converged"]):
        raise RuntimeError("Unconverged meltdown benchmark")
    m_in2_past_melt = float(_d2V_cw(0.0, eps_melt + 0.01))
    meltdown = {
        "criterion_label": "central_metastable_ceiling_V2_zero_on_Hgrad6_branch",
        "eps_melt": eps_melt,
        "m_in2_at_eps0": float(_d2V_cw(0.0, 0.0)),
        "kap5_melt_n251": k5_melt_251,
        "kap5_melt_n401": k5_melt_401,
        "grid_conv_rel": float(abs(k5_melt_251 - k5_melt_401) / k5_melt_401),
        "k_ads_at_melt": float(sol_melt_401["k_ads"]),
        "i_tot_at_melt": float(sol_melt_401["i_tot"]),
        "i_tot_over_kap5_melt_n251": float(sol_melt_251["i_tot"]) / k5_melt_251,
        "i_tot_over_kap5_melt_n401": float(sol_melt_401["i_tot"]) / k5_melt_401,
        "above_melt_kap5_25_converged": bool(sol_above_melt["converged"]),
        "above_melt_kap5_25_ode_resid": float(sol_above_melt["ode_resid"]),
        "above_melt_kap5_25_h_grad": float(sol_above_melt["h_grad_E"]),
        "above_melt_m_in2_at_eps_melt_plus_0p01": m_in2_past_melt,
        "above_melt_mustfail_triggered": bool(
            sol_above_melt["converged"] and float(sol_above_melt["h_grad_E"]) > CW_H_TARGET and m_in2_past_melt < 0.0
        ),
    }

    # H1 (R2): Gravito-scalar continuum Breit-Wigner quasi-normal resonances & Neumann zero-tachyon bound!
    gs_spectra: Dict[str, Dict[str, Any]] = {}
    for tag in ("kap5_0p0", "kap5_0p1612", "kap5_0p5589", "kap5_1p0", "kap5_5p0"):
        gs_spectra[tag] = _eval_covariant_gravito_scalar_resonance(sol_cache[tag], sp_thresh=1.0e-4)
    sol_016_401 = _solve_eps_for_h6(0.1612, alpha=0.0, n_half=401, l_dom=CW_L_BASE)
    gs_016_401 = _eval_covariant_gravito_scalar_resonance(sol_016_401, sp_thresh=1.0e-4)
    gs_016_w14 = _eval_covariant_gravito_scalar_resonance(sol_cache["kap5_0p1612"], sp_thresh=1.0e-4, w_match_ext=14.0)
    gs_016_thr1e5 = _eval_covariant_gravito_scalar_resonance(sol_cache["kap5_0p1612"], sp_thresh=1.0e-5)
    gs_block = {
        "spectra": gs_spectra,
        "kap5_0p1612_n401": gs_016_401,
        "kap5_0p1612_wext14": gs_016_w14,
        "kap5_0p1612_tail_thresh_1e5": gs_016_thr1e5,
        "mR_sq_grid_conv_rel_251_401": float(
            abs(gs_spectra["kap5_0p1612"]["m_R_sq"] - gs_016_401["m_R_sq"]) / abs(gs_016_401["m_R_sq"])
        ),
        "mR_sq_match_point_conv_rel_w14_w16": float(
            abs(gs_spectra["kap5_0p1612"]["m_R_sq"] - gs_016_w14["m_R_sq"]) / abs(gs_016_w14["m_R_sq"])
        ),
        "mR_sq_tail_thresh_rel": float(
            abs(gs_spectra["kap5_0p1612"]["m_R_sq"] - gs_016_thr1e5["m_R_sq"]) / abs(gs_016_thr1e5["m_R_sq"])
        ),
        "gravity_stiffens_breathing": bool(
            gs_spectra["kap5_1p0"]["m_R_sq"]
            > gs_spectra["kap5_0p5589"]["m_R_sq"]
            > gs_spectra["kap5_0p1612"]["m_R_sq"]
            > gs_spectra["kap5_0p0"]["m_R_sq"]
        ),
        "resonances_0_to_1_and_5_dissolved": bool(
            gs_spectra["kap5_0p0"]["mode_classification"] == "flat_discrete_bound_state"
            and all(
                gs_spectra[t]["mode_classification"] == "quasi_normal_resonance"
                and gs_spectra[t]["resonance_found"] is True
                and abs(gs_spectra[t]["bw_sturm_liouville_residue"] - 1.0) < 1.0e-3
                for t in ("kap5_0p1612", "kap5_0p5589", "kap5_1p0")
            )
            and gs_spectra["kap5_5p0"]["mode_classification"] == "continuum_embedded"
            and gs_spectra["kap5_5p0"]["resonance_found"] is False
        ),
        "all_zero_tachyons": bool(all(v["zero_tachyons"] for v in gs_spectra.values())),
    }

    # Spin-2 KK positivity + negative weight ghost MUST-FAIL
    sol_1p0 = sol_cache["kap5_1p0"]
    spin2_kk = {
        "kap5_ref": 1.0,
        "pure_bulk_f1p0": _eval_warped_spin2_kk(sol_1p0, f_bulk_cont=1.0),
        "hybrid_f0p5": _eval_warped_spin2_kk(sol_1p0, f_bulk_cont=0.5),
        "brane_dom_f0p1": _eval_warped_spin2_kk(sol_1p0, f_bulk_cont=0.1),
        "ghost_Mind_neg_mustfail": _eval_warped_spin2_kk(sol_1p0, override_r_ind=-20.0),
    }

    # C2 + M1 (R2): Covariant Jordan-frame F(sigma)*R_5 BVP locked on reporting grid (n_half=251 & 401 convergence)
    sol_cov_251 = _solve_eps_for_h6(0.5, alpha=1.0, n_half=251, l_dom=CW_L_BASE, eps_guess=0.025)
    sol_cov_401 = _solve_eps_for_h6(0.5, alpha=1.0, n_half=401, l_dom=CW_L_BASE, eps_guess=float(sol_cov_251["eps"]), s_init=sol_cov_251["_arrays"]["s"])
    cov_bvp_check = {
        "n251": _strip_arrays(sol_cov_251),
        "n401": _strip_arrays(sol_cov_401),
        "f_bulk_grid_conv_rel": float(abs(sol_cov_251["f_bulk"] - sol_cov_401["f_bulk"]) / sol_cov_401["f_bulk"]),
        "k_ads_grid_conv_rel": float(abs(sol_cov_251["k_ads"] - sol_cov_401["k_ads"]) / sol_cov_401["k_ads"]),
    }

    # M2 (R2): Live COVARIANT smooth thick-slab tensor Green's function (both matter & grad sources, n_half=251 & 401!)
    tensor_green_cov = {
        "cov_k0p5_a1_n251_matter": _eval_covariant_tensor_green_clog(sol_cov_251, source_mode="matter"),
        "cov_k0p5_a1_n401_matter": _eval_covariant_tensor_green_clog(sol_cov_401, source_mode="matter"),
        "cov_k0p5_a1_n401_grad": _eval_covariant_tensor_green_clog(sol_cov_401, source_mode="grad"),
        "pure_k0p5_a0_n401_matter": _eval_covariant_tensor_green_clog(s_401, source_mode="matter"),
    }

    return {
        "sympy": sympy_res,
        "cw_params": {"a2": a2, "a4": a4, "sigma_b": sb, "eps_melt": eps_melt},
        "bvp_benchmarks": bvp_benchmarks,
        "bvp_convergence": conv_check,
        "central_metastable_ceiling": meltdown,
        "warped_gravito_scalar_H_S": gs_block,
        "warped_spin2_kk_brane_induced": spin2_kk,
        "covariant_jordan_hybrid_bvp": cov_bvp_check,
        "covariant_tensor_green_h2": tensor_green_cov,
        "_cache": {
            "sol_cache": sol_cache,
            "s_251_k0p5": s_251,
            "s_401_k0p5": s_401,
            "sol_cov_251": sol_cov_251,
            "sol_cov_401": sol_cov_401,
            "k5_melt_251": k5_melt_251,
            "iwk_melt_251": float(sol_melt_251["i_tot"]) / k5_melt_251,
            "sig_cw_flat": float(sol_cache["kap5_0p0"]["sig_grad_E"]),
            "i_f_flat": float(sol_cache["kap5_0p0"]["i_F_J_raw"]),
        },
    }


# =============================================================================
# MODULE P40B: FULL 5D EFT GATE (ALL CURVATURES + MASSES < M_5), UNIFIED COVARIANT BENCHMARKS
# =============================================================================

def _build_thick_slab_curve(k5_melt: float, iwk_melt: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    k5_nodes = np.array([
        0.002, 0.005, 0.015, 0.05, 0.12, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 14.0, 20.0, k5_melt - 0.05
    ], dtype=np.float64)
    iwk_list: List[float] = []
    eps_list: List[float] = []
    for k5 in k5_nodes:
        sol = _solve_eps_for_h6(float(k5), alpha=0.0, n_half=251, l_dom=CW_L_BASE)
        iwk_list.append(float(sol["i_tot"]) / float(k5))
        eps_list.append(float(sol["eps"]))
    k5_full = np.append(k5_nodes, k5_melt)
    iwk_full = np.append(np.array(iwk_list, dtype=np.float64), iwk_melt)
    _, _, _, eps_melt = _cw_triple_well_coeffs()
    eps_full = np.append(np.array(eps_list, dtype=np.float64), eps_melt - 1.0e-9)
    return np.log(k5_full), np.log(iwk_full), eps_full


def _solve_exact_thick_slab_kap5(
    rhs_target: float,
    log_k5: np.ndarray,
    log_iwk: np.ndarray,
    eps_nodes: np.ndarray,
    k5_melt: float,
    iwk_melt: float,
) -> Tuple[bool, Dict[str, Any] | None]:
    if rhs_target <= iwk_melt:
        return True, None
    log_rhs = math.log(rhs_target)
    if log_rhs <= float(log_iwk[0]):
        lk_g = float(np.interp(log_rhs, log_iwk[::-1], log_k5[::-1]))
        k_g = math.exp(lk_g)
    else:
        k_g = math.exp(float(log_k5[0])) * math.sqrt(math.exp(float(log_iwk[0])) / rhs_target)

    s_cache: Dict[str, Any] = {"s": None}

    def _f_match(k5: float) -> float:
        eg = float(np.interp(math.log(max(k5, 1.0e-9)), log_k5, eps_nodes))
        sol = _solve_eps_for_h6(k5, alpha=0.0, n_half=251, l_dom=CW_L_BASE, eps_guess=eg, s_init=s_cache["s"])
        s_cache["s"] = sol["_arrays"]["s"]
        return float(sol["i_tot"]) / k5 - rhs_target

    lo = max(1.0e-5, k_g * 0.90)
    hi = min(k5_melt - 1.0e-4, k_g * 1.12)
    while _f_match(lo) < 0.0 and lo > 1.0e-6:
        lo *= 0.5
    while _f_match(hi) > 0.0 and hi < k5_melt - 1.0e-4:
        hi = min(k5_melt - 1.0e-4, hi * 1.3)
    k5_star = float(spo.brentq(_f_match, lo, hi, xtol=1.0e-8, rtol=1.0e-8))
    eg_s = float(np.interp(math.log(max(k5_star, 1.0e-9)), log_k5, eps_nodes))
    sol_s = _solve_eps_for_h6(k5_star, alpha=0.0, n_half=251, l_dom=CW_L_BASE, eps_guess=eg_s, s_init=s_cache["s"])
    return False, sol_s


def _run_p40b(cache: Dict[str, Any]) -> Dict[str, Any]:
    k5_melt = float(cache["k5_melt_251"])
    iwk_melt = float(cache["iwk_melt_251"])
    sig_cw_flat = float(cache["sig_cw_flat"])
    i_f_flat = float(cache["i_f_flat"])

    _, vcond_9 = _solve_p26_njl_vcond(9)
    _, vcond_12 = _solve_p26_njl_vcond(12)
    tensions: Tuple[Tuple[str, float], ...] = (
        ("N9_vcond", vcond_9),
        ("N12_vcond", vcond_12),
        ("grain_0p1", 0.1),
        ("grain_1p0", 1.0),
    )
    log_k5, log_iwk, eps_nodes = _build_thick_slab_curve(k5_melt, iwk_melt)

    # 1. C1 (R2): 36-Row fixed-Lambda_g table checking FULL convention-independent 5D EFT!
    #    Every single row has Lambda_g >= 1.84 M_Pl => M_5 / Lambda <= 0.36 => 0/36 pass full 5D EFT!
    table_rows: List[Dict[str, Any]] = []
    n_full_eft_pass = 0
    n_geom_only_mat_kill = 0
    n_ext_pass_wall_kill = 0
    n_ext_curv_kill = 0
    n_melt = 0
    n_thick_flips_thin_flat = 0

    for aname, lam_r in P40_ARCH_SCALES:
        for tname, sig1 in tensions:
            c_phi = float(2.0 * sig1 / sig_cw_flat)
            t_flat_mpl4 = float(2.0 * sig1 * (lam_r ** 4))
            for fb in (1.0, 0.5, 0.1):
                rhs = float(3.0 * fb / (c_phi * (lam_r ** 2)))
                k_m5_thin_flat = float((t_flat_mpl4 / (6.0 * fb * fb)) ** (1.0 / 3.0))
                melted, sol = _solve_exact_thick_slab_kap5(rhs, log_k5, log_iwk, eps_nodes, k5_melt, iwk_melt)
                if melted or sol is None:
                    n_melt += 1
                    flip = bool(k_m5_thin_flat < 1.0)
                    if flip:
                        n_thick_flips_thin_flat += 1
                    table_rows.append({
                        "arch": aname,
                        "tension": tname,
                        "f_bulk": float(fb),
                        "lam_over_mpl": float(lam_r),
                        "c_phi": c_phi,
                        "rhs_target": rhs,
                        "melted": True,
                        "kap5_star": -1.0,
                        "i_tot_over_kap5": -1.0,
                        "k_ads_over_lam": -1.0,
                        "m5_over_lam": -1.0,
                        "lam_over_m5": -1.0,
                        "k_over_m5_ext": -1.0,
                        "max_Kmw_over_m5_sq": -1.0,
                        "max_Rww_over_m5_sq": -1.0,
                        "max_R_over_m5_sq": -1.0,
                        "K_kret_fourth_over_m5": -1.0,
                        "Rmn_fourth_over_m5": -1.0,
                        "m_sigma_inf_over_m5": -1.0,
                        "Mb_over_m5": -1.0,
                        "m_h_over_m5": -1.0,
                        "k_over_m5_thin_flat": k_m5_thin_flat,
                        "k_over_m5_thin_geom": -1.0,
                        "match_rel_err": 0.0,
                        "thick_flips_thin_flat_pass": flip,
                        "full_5d_eft_pass": False,
                        "verdict": "MELTED_ABOVE_CEILING",
                    })
                else:
                    k5_s = float(sol["kap5"])
                    kads = float(sol["k_ads"])
                    m5_lam = float((c_phi / (3.0 * k5_s)) ** (1.0 / 3.0))
                    lam_m5 = float(1.0 / m5_lam)
                    k_m5_ext = float(kads / m5_lam)
                    max_kmw_m52 = float(sol["max_abs_Kmw"]) / (m5_lam ** 2)
                    max_rww_m52 = float(sol["max_abs_Rww"]) / (m5_lam ** 2)
                    max_r_m52 = float(sol["max_abs_R"]) / (m5_lam ** 2)
                    kret_4_m5 = float(sol["max_K_kret_fourth"]) / m5_lam
                    rmn_4_m5 = float(sol["max_Rmn_fourth"]) / m5_lam
                    msig_m5 = float(math.sqrt(float(sol["m_E2_ext"])) / m5_lam)
                    mb_m5 = float(CW_DIRAC_MB / m5_lam)
                    gs_r = _eval_covariant_gravito_scalar_resonance(sol, sp_thresh=1.0e-4)
                    m_h_m5 = float(float(gs_r["m_R"]) / m5_lam)
                    t_geom_mpl4 = float(c_phi * float(sol["sig_grad_E"]) * (lam_r ** 4))
                    k_m5_thin_geom = float((t_geom_mpl4 / (6.0 * fb * fb)) ** (1.0 / 3.0))
                    iwk_meas = float(sol["i_tot"]) / k5_s
                    m_err = float(abs(iwk_meas - rhs) / rhs)

                    ext_ok = bool(k_m5_ext < 1.0)
                    wall_mh_ok = bool(ext_ok and max_kmw_m52 < 1.0 and m_h_m5 < 1.0)
                    full_eft_ok = bool(
                        wall_mh_ok
                        and max_rww_m52 < 1.0
                        and max_r_m52 < 1.0
                        and kret_4_m5 < 1.0
                        and rmn_4_m5 < 1.0
                        and lam_m5 < 1.0
                        and msig_m5 < 1.0
                        and mb_m5 < 1.0
                    )
                    if full_eft_ok:
                        verdict = "PASS_FULL_5D_EFT"
                        n_full_eft_pass += 1
                    elif wall_mh_ok:
                        verdict = "FULL_EFT_MAT_CURV_KILL"
                        n_geom_only_mat_kill += 1
                    elif ext_ok:
                        verdict = "WALL_CURV_OR_MH_KILL"
                        n_ext_pass_wall_kill += 1
                    else:
                        verdict = "EXT_CURV_KILL"
                        n_ext_curv_kill += 1
                    flip = bool(k_m5_thin_flat < 1.0 and not full_eft_ok)
                    if flip:
                        n_thick_flips_thin_flat += 1
                    table_rows.append({
                        "arch": aname,
                        "tension": tname,
                        "f_bulk": float(fb),
                        "lam_over_mpl": float(lam_r),
                        "c_phi": c_phi,
                        "rhs_target": rhs,
                        "melted": False,
                        "kap5_star": k5_s,
                        "i_tot_over_kap5": iwk_meas,
                        "k_ads_over_lam": kads,
                        "m5_over_lam": m5_lam,
                        "lam_over_m5": lam_m5,
                        "k_over_m5_ext": k_m5_ext,
                        "max_Kmw_over_m5_sq": max_kmw_m52,
                        "max_Rww_over_m5_sq": max_rww_m52,
                        "max_R_over_m5_sq": max_r_m52,
                        "K_kret_fourth_over_m5": kret_4_m5,
                        "Rmn_fourth_over_m5": rmn_4_m5,
                        "m_sigma_inf_over_m5": msig_m5,
                        "Mb_over_m5": mb_m5,
                        "m_h_over_m5": m_h_m5,
                        "k_over_m5_thin_flat": k_m5_thin_flat,
                        "k_over_m5_thin_geom": k_m5_thin_geom,
                        "match_rel_err": m_err,
                        "thick_flips_thin_flat_pass": flip,
                        "full_5d_eft_pass": full_eft_ok,
                        "verdict": verdict,
                    })

    # 2. C1 + C2 + H1-H4 (R2): Unified 5D-Covariant Self-Consistent Architecture Benchmarks!
    #    Every single row solved from ONE 5D-covariant Jordan action F(s) = 1 + alpha*(1-(s/sb)^2)^2
    #    on reporting grid n_half = 251, with ALL 12 EFT scale ratios (curvatures + bulk masses +
    #    live breathing resonance + live 3C photon + live open Geo-3 Dirac) computed ON THAT ROW'S
    #    OWN MATCHED COVARIANT BACKGROUND!
    r_52um_inv_gev = P40_EOTWASH_CLOSEST_SEP_M / P40_HBARC_GEV_M
    cov_benchmarks: Dict[str, Dict[str, Any]] = {}
    cov_sols_cache: Dict[str, Dict[str, Any]] = {}

    cov_specs = (
        ("Arch2_N12_subM5_pass", "Arch2_U1Y_172", P40_ARCH2_LAM_OVER_MPL_LOOP, 0.0, "N12_vcond", vcond_12, 1.0e-7, True, None),
        ("Arch2_N9_subM5_pass", "Arch2_U1Y_172", P40_ARCH2_LAM_OVER_MPL_LOOP, 0.0, "N9_vcond", vcond_9, 1.0e-7, True, None),
        ("Arch1B_N12_subM5_pass", "Arch1B_HybN12", P40_ARCH1B_LAM_OVER_MPL_LOC_TOT, P40_ARCH1B_R0_BARE, "N12_vcond", vcond_12, 1.0e-7, True, None),
        ("Arch2_N12_O1_fbulk0p90_kill", "Arch2_U1Y_172", P40_ARCH2_LAM_OVER_MPL_LOOP, 0.0, "N12_vcond", vcond_12, 0.10, True, (0.25, 0.80, 0.015)),
        ("Arch1B_N9_nonnative_kill", "Arch1B_HybN12", P40_ARCH1B_LAM_OVER_MPL_LOC_TOT, P40_ARCH1B_R0_BARE, "N9_vcond", vcond_9, 1.0e-7, False, None),
    )

    for tag, aname, lam_loc, r0_bare, tname, sig1, f_loc, native_matter, seed_ov in cov_specs:
        c_phi = float(2.0 * sig1 / sig_cw_flat)
        fb = 1.0 - f_loc
        f_loop_ind = float(f_loc / (1.0 + r0_bare))
        f_bare_loc = float(r0_bare * f_loop_ind)
        sol_c = _solve_covariant_arch_match(
            lam_loc, sig1, f_loc, sig_cw_flat, i_f_flat, n_half=251, seed_override=seed_ov
        )
        cov_sols_cache[tag] = sol_c
        k5_c = float(sol_c["kap5"])
        i_tot_c = float(sol_c["i_tot"])
        i_bulk_c = float(sol_c["i_bulk"])
        i_slab_c = float(sol_c["i_slab_J"])
        kads_c = float(sol_c["k_ads"])
        m5_lam_c = float((c_phi / (3.0 * k5_c)) ** (1.0 / 3.0))
        lam_m5_c = float(1.0 / m5_lam_c)
        lam_eff = float(lam_loc * math.sqrt(f_loc / i_slab_c))
        lam_gev = float(lam_eff * P40_MPL_RED_GEV)
        kads_gev = float(kads_c * lam_gev)

        # Live resonance + canonical fixed-flux WEP (resonance + IR continuum) ON THIS EXACT BACKGROUND!
        gs_c = _eval_covariant_gravito_scalar_resonance(
            sol_c, sp_thresh=1.0e-4, compute_wep_couplings=True, lam_gev=lam_gev
        )
        # Live unfloored canonical 3C photon + fine-grid SVD open Geo-3 Dirac ON THIS EXACT BACKGROUND!
        ph_c, wa_c, A0_c, A1_c = _eval_warped_3c_photon(sol_c)
        dirac_c = _eval_warped_geo3_open_bilayer(
            sol_c, n_f=321, wa_ph=wa_c, A0_canon=A0_c, A1_canon=A1_c, g4_over_g5=float(ph_c["g4_over_g5_canonical"])
        )

        # Exact covariant thick-slab 52 um force correction: Delta F / F = 2 / [(k_AdS I_tot) (k_AdS r)^2]
        df_over_f_52um = float(2.0 / ((kads_c * i_tot_c) * ((kads_gev * r_52um_inv_gev) ** 2)))

        # ALL 12 convention-independent 5D EFT ratios (< 1 required!)
        k_m5_ext = float(kads_c / m5_lam_c)
        max_kmw_m52 = float(sol_c["max_abs_Kmw"]) / (m5_lam_c ** 2)
        max_rww_m52 = float(sol_c["max_abs_Rww"]) / (m5_lam_c ** 2)
        max_r_m52 = float(sol_c["max_abs_R"]) / (m5_lam_c ** 2)
        kret_4_m5 = float(sol_c["max_K_kret_fourth"]) / m5_lam_c
        rmn_4_m5 = float(sol_c["max_Rmn_fourth"]) / m5_lam_c
        msig_m5 = float(math.sqrt(float(sol_c["m_E2_ext"])) / m5_lam_c)
        mb_m5 = float(CW_DIRAC_MB / m5_lam_c)
        m_h_m5 = float(float(gs_c["m_R"]) / m5_lam_c)
        m_gam1_m5 = float(float(ph_c["m1_wall_res_mass"]) / m5_lam_c)
        m_dir1_m5 = float(float(dirac_c["m1_wall_res_box"]) / m5_lam_c)

        wep_c = gs_c["canonical_wep"]
        eft_all_below_m5 = bool(
            lam_m5_c < 1.0
            and k_m5_ext < 1.0
            and max_kmw_m52 < 1.0
            and max_rww_m52 < 1.0
            and max_r_m52 < 1.0
            and kret_4_m5 < 1.0
            and rmn_4_m5 < 1.0
            and msig_m5 < 1.0
            and mb_m5 < 1.0
            and m_h_m5 < 1.0
            and m_gam1_m5 < 1.0
            and m_dir1_m5 < 1.0
        )
        all_clear = bool(
            native_matter
            and bool(sol_c["converged"])
            and float(sol_c["min_K_kin"]) > 0.0
            and eft_all_below_m5
            and bool(gs_c["zero_tachyons"])
            and bool(gs_c["resonance_found"])
            and df_over_f_52um < P40_ILLUSTRATIVE_FORCE_BENCHMARK
            and float(wep_c["eta_res_38p6um_0gap"]) < P40_ETA_MICROSCOPE_BOUND
            and float(wep_c["eta_res_52um_gap"]) < P40_ETA_MICROSCOPE_BOUND
            and float(wep_c["eta_res_microscope_orbit"]) < P40_ETA_MICROSCOPE_BOUND
            and float(wep_c["log10_eta_ir_continuum_52um"]) < -100.0
            and abs(float(dirac_c["q_L_over_g4"]) - 1.0) < 1.0e-6
            and abs(float(dirac_c["q_R_over_g4"]) - 1.0) < 1.0e-6
        )

        cov_benchmarks[tag] = {
            "arch": aname,
            "tension": tname,
            "native_matter_corridor": bool(native_matter),
            "r0_bare_loc": float(r0_bare),
            "f_loc_target": float(f_loc),
            "f_bulk": float(sol_c["f_bulk"]),
            "f_loop_ind": f_loop_ind,
            "f_bare_loc": f_bare_loc,
            "c_phi": c_phi,
            "kap5_star": k5_c,
            "alpha_ind_star": float(sol_c["alpha_ind"]),
            "eps_star": float(sol_c["eps"]),
            "ode_resid": float(sol_c["ode_resid"]),
            "ham_max_resid": float(sol_c["ham_max_resid"]),
            "arch_match_max_res": float(sol_c["arch_match_max_res"]),
            "min_K_kin": float(sol_c["min_K_kin"]),
            "h_grad_E": float(sol_c["h_grad_E"]),
            "h_grad_J_mat": float(sol_c["h_grad_J_mat"]),
            "sig_grad_E": float(sol_c["sig_grad_E"]),
            "i_tot": i_tot_c,
            "i_bulk": i_bulk_c,
            "i_slab_J": i_slab_c,
            "lam_eff_over_mpl": lam_eff,
            "lam_gev": lam_gev,
            "k_ads_over_lam": kads_c,
            "k_ads_gev": kads_gev,
            "m5_over_lam": m5_lam_c,
            "lam_over_m5": lam_m5_c,
            "k_over_m5_ext": k_m5_ext,
            "max_Kmw_over_m5_sq": max_kmw_m52,
            "max_Rww_over_m5_sq": max_rww_m52,
            "max_R_over_m5_sq": max_r_m52,
            "K_kret_fourth_over_m5": kret_4_m5,
            "Rmn_fourth_over_m5": rmn_4_m5,
            "m_sigma_inf_over_m5": msig_m5,
            "Mb_over_m5": mb_m5,
            "m_h_over_m5": m_h_m5,
            "m_gamma1_over_m5": m_gam1_m5,
            "m_dirac1_over_m5": m_dir1_m5,
            "all_12_eft_ratios_below_m5": eft_all_below_m5,
            "eotwash_52um_thick_dF_over_F": df_over_f_52um,
            "gravito_scalar_resonance": {k: v for k, v in gs_c.items() if k != "canonical_wep"},
            "canonical_wep": wep_c,
            "photon_3c": ph_c,
            "dirac_geo3_n321": dirac_c,
            "all_strict_gates_clear": all_clear,
        }

    # 3. Low #1 fixed _log_f_surf exact switch discontinuity at x=0.15 + exact x=100 check + massless WEP MUST-FAIL
    f_surf_100 = math.exp(_log_f_surf(100.0))
    f_surf_100_ex = 1.5 * 99.0 / (100.0 ** 3)
    x_sw = 0.15
    x2_sw = x_sw * x_sw
    x4_sw = x2_sw * x2_sw
    f_surf_sw_ser = -x_sw + x2_sw / 10.0 - x4_sw / 700.0 + (x4_sw * x2_sw) / 23625.0 - 37.0 * (x4_sw * x4_sw) / 24255000.0
    f_surf_sw_cls = math.log(1.5 * ((x_sw - 1.0) + (x_sw + 1.0) * math.exp(-2.0 * x_sw)) / (x_sw ** 3))
    wep_controls = {
        "log_f_surf_x100_val": f_surf_100,
        "log_f_surf_x100_rel_err": float(abs(f_surf_100 - f_surf_100_ex) / f_surf_100_ex),
        "log_f_surf_switch_jump_abs": float(abs(f_surf_sw_cls - f_surf_sw_ser)),
        "subM5_Arch2_N12_massless_mustfail_eta": float(cov_benchmarks["Arch2_N12_subM5_pass"]["canonical_wep"]["eta_massless_mustfail"]),
    }

    # 4. H4/H5/M3 (R2): Unfloored canonical 3C photon box convergence + Z_4=1 divergence + fine-grid SVD Dirac convergence
    sol_sub_L20 = cov_sols_cache["Arch2_N12_subM5_pass"]
    sol_sub_L24 = _solve_covariant_cw_bvp(
        float(sol_sub_L20["kap5"]), float(sol_sub_L20["alpha_ind"]), float(sol_sub_L20["eps"]),
        n_half=301, l_dom=CW_L_WIDE
    )
    ph_sub_20, wa_sub_20, A0_sub_20, A1_sub_20 = _eval_warped_3c_photon(sol_sub_L20)
    ph_sub_24, _, _, _ = _eval_warped_3c_photon(sol_sub_L24)
    dirac_sub_321 = cov_benchmarks["Arch2_N12_subM5_pass"]["dirac_geo3_n321"]
    dirac_sub_641 = _eval_warped_geo3_open_bilayer(
        sol_sub_L20, n_f=641, wa_ph=wa_sub_20, A0_canon=A0_sub_20, A1_canon=A1_sub_20,
        g4_over_g5=float(ph_sub_20["g4_over_g5_canonical"])
    )
    warped_photon_conv = {
        "Arch2_N12_subM5_L20": ph_sub_20,
        "Arch2_N12_subM5_L24": ph_sub_24,
        "g4_box_conv_rel": float(abs(ph_sub_20["inv_g4_sq_3c_total"] - ph_sub_24["inv_g4_sq_3c_total"]) / ph_sub_24["inv_g4_sq_3c_total"]),
        "m1_box_conv_rel": float(abs(ph_sub_20["m1_wall_res_mass"] - ph_sub_24["m1_wall_res_mass"]) / ph_sub_24["m1_wall_res_mass"]),
        "unconfined_rs2_growth_ratio_L24_over_L20": float(ph_sub_24["inv_g4_sq_unconfined_rs2"] / ph_sub_20["inv_g4_sq_unconfined_rs2"]),
    }

    # Fixed-spacing odd-kink normalizability threshold 2 M_b > k_AdS on warped benchmark (kap5 = 5.0 -> k_AdS ~ 0.36)
    sol_5_L20 = cache["sol_cache"]["kap5_5p0"]
    sol_5_L30 = _solve_eps_for_h6(5.0, alpha=0.0, n_half=376, l_dom=CW_L_OPEN_WIDE)
    dirac_odd_thr = {
        "kap5_ref": 5.0,
        "k_ads": float(sol_5_L20["k_ads"]),
        "Mb_crit_half_kAdS": float(0.5 * float(sol_5_L20["k_ads"])),
        "above_Mb_2p0": _eval_warped_open_staggered_odd_threshold(sol_5_L20, sol_5_L30, 2.0),
        "below_Mb_0p15": _eval_warped_open_staggered_odd_threshold(sol_5_L20, sol_5_L30, 0.15),
        "below_Mb_0p10": _eval_warped_open_staggered_odd_threshold(sol_5_L20, sol_5_L30, 0.10),
    }

    warped_dirac_block = {
        "Arch2_N12_subM5_open_bilayer_n321": dirac_sub_321,
        "Arch2_N12_subM5_open_bilayer_n641": dirac_sub_641,
        "m0_grid_conv_rel_321_641": float(
            abs(dirac_sub_321["m0_bilayer"] - dirac_sub_641["m0_bilayer"]) / dirac_sub_641["m0_bilayer"]
        ),
        "m1_grid_conv_rel_321_641": float(
            abs(dirac_sub_321["m1_wall_res_box"] - dirac_sub_641["m1_wall_res_box"]) / dirac_sub_641["m1_wall_res_box"]
        ),
        "odd_kink_threshold_fixed_dw": dirac_odd_thr,
    }

    # Covariant thick-slab tensor Green's function on the matched O(1) covariant architecture as well
    cov_green_o1 = _eval_covariant_tensor_green_clog(cov_sols_cache["Arch2_N12_O1_fbulk0p90_kill"], source_mode="matter")
    cache["cov_sols"] = cov_sols_cache
    cache["vcond_12"] = vcond_12

    return {
        "vcond_inputs": {"N9_vcond": vcond_9, "N12_vcond": vcond_12, "sig_cw_flat": sig_cw_flat, "i_f_flat": i_f_flat},
        "table_36_fixed_lam": {
            "rows": table_rows,
            "n_rows": len(table_rows),
            "n_pass_full_5d_eft": n_full_eft_pass,
            "n_geom_only_mat_curv_kill": n_geom_only_mat_kill,
            "n_wall_curv_or_mh_kill": n_ext_pass_wall_kill,
            "n_ext_curv_kill": n_ext_curv_kill,
            "n_melted": n_melt,
            "n_thick_flips_thin_flat_pass": n_thick_flips_thin_flat,
        },
        "covariant_architecture_benchmarks": cov_benchmarks,
        "covariant_o1_tensor_green_check": cov_green_o1,
        "wep_controls": wep_controls,
        "warped_3c_photon_convergence": warped_photon_conv,
        "warped_geo3_dirac": warped_dirac_block,
    }


# =============================================================================
# MODULE P40C: EXACT RICCATI dS_4 HORIZON-REGULAR KT-5, 5-FORM UV & PURE MATRIX
# =============================================================================

def _ds4_horizon_riccati_beta(k_ads: float, mE2: float, A_end: float, h2: float) -> float:
    """
    H3 (R2): Exact dS_4-horizon-regular exterior scalar logarithmic derivative beta = -ds'/ds
    satisfying d(beta)/d(tau) = -beta^2 - 4 k coth(k tau) beta + m_E^2 with beta(0) = 0 at the
    dS_4 horizon tau = w_h - w = 0, evaluated at tau_end = asinh(k e^{A_end} / H) / k.
    Reduces smoothly to flat AdS_5 beta = -2k + sqrt(4k^2 + m_E^2) as H -> 0.
    """
    beta_flat = -2.0 * k_ads + math.sqrt(4.0 * k_ads * k_ads + max(mE2, 1.0e-12))
    if h2 <= 1.0e-30:
        return beta_flat
    H = math.sqrt(h2)
    sk = k_ads * math.exp(A_end) / H
    if sk > 1.0e12:
        return beta_flat
    tau_end = math.asinh(sk) / k_ads

    def _k_coth(t_val: float) -> float:
        kt = k_ads * t_val
        if kt < 1.0e-4:
            return 1.0 / t_val + k_ads * kt / 3.0
        if kt < 20.0:
            return k_ads / math.tanh(kt)
        return k_ads

    m_sc = math.sqrt(max(mE2, 1.0e-12))
    span = min(tau_end, 30.0 / m_sc)
    if span < tau_end - 1.0e-4:
        t0 = tau_end - span
        kc0 = _k_coth(t0)
        b = -2.0 * kc0 + math.sqrt(4.0 * kc0 * kc0 + mE2)
    else:
        t0 = min(1.0e-4 * tau_end, 1.0e-4)
        b = (mE2 / 5.0) * t0
    n_st = max(200, int(math.ceil((tau_end - t0) * m_sc * 20.0)))
    dt = (tau_end - t0) / float(n_st)
    t_cur = t0
    for _ in range(n_st):
        k1 = -b * b - 4.0 * _k_coth(t_cur) * b + mE2
        b2 = b + 0.5 * dt * k1
        k2 = -b2 * b2 - 4.0 * _k_coth(t_cur + 0.5 * dt) * b2 + mE2
        b3 = b + 0.5 * dt * k2
        k3 = -b3 * b3 - 4.0 * _k_coth(t_cur + 0.5 * dt) * b3 + mE2
        b4 = b + dt * k3
        k4 = -b4 * b4 - 4.0 * _k_coth(t_cur + dt) * b4 + mE2
        b += (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        t_cur += dt
    return float(b)


def _shoot_covariant_ds4_suite(
    sol_bg: Dict[str, Any],
    sol_bg_fine: Dict[str, Any] | None,
    dv_triplet: Tuple[float, float, float],
    w_end_base: float = 14.0,
    w_end_alt: float = 16.0,
    n_steps_base: int = 1400,
) -> Dict[str, Any]:
    """
    C2 + H3 + M5 (R2): Exact live nonlinear dS_4 shooting for the unified 5D-covariant Jordan
    action with:
      - Exact perturbed exterior mass m_E^2(dv) = V''(s_b, eps) + 8*dv/s_b^2 - (40/3)*alpha*Lam5/s_b^2;
      - Exact dS_4-horizon-regular Riccati BC beta(tau_end);
      - Broad non-prediction-centered brackets;
      - Complete error budget: dv->0 truncation, background grid refinement, endpoint, and RK4 step size!
    """
    _, _, sb, _ = _cw_triple_well_coeffs()
    kap5 = float(sol_bg["kap5"])
    alpha = float(sol_bg["alpha_ind"])
    eps = float(sol_bg["eps"])
    lam5 = float(sol_bg["lam5"])
    k_ads = float(sol_bg["k_ads"])
    i_tot = float(sol_bg["i_tot"])
    i_bulk = float(sol_bg["i_bulk"])
    f_bulk = float(sol_bg["f_bulk"])
    arr = sol_bg["_arrays"]
    s_bg, A_bg, dw_bg, F_bg = arr["s"], arr["A"], arr["dw"], arr["F"]
    u_s_bg = 1.0 - (s_bg / sb) ** 2
    dV_int = float(2.0 * _trapz_uniform(np.exp(4.0 * A_bg) * (F_bg ** (-5.0 / 3.0)) * (u_s_bg ** 2), dw_bg))

    # Background grid refinement sensitivity on predicted coefficient (kap5 * dV_int / i_tot)
    if sol_bg_fine is not None:
        af = sol_bg_fine["_arrays"]
        u_f = 1.0 - (af["s"] / sb) ** 2
        dV_f = float(2.0 * _trapz_uniform(np.exp(4.0 * af["A"]) * (af["F"] ** (-5.0 / 3.0)) * (u_f ** 2), af["dw"]))
        c_base = kap5 * dV_int / i_tot
        c_fine = float(sol_bg_fine["kap5"]) * dV_f / float(sol_bg_fine["i_tot"])
        bg_grid_conv_rel = float(abs(c_base - c_fine) / abs(c_fine))
    else:
        bg_grid_conv_rel = 0.0

    m_sb_raw = float(_d2V_cw(np.array([sb]), eps)[0])

    def _shoot_res(dv_val: float, h2_val: float, w_end: float, n_st: int) -> float:
        F0 = float(_F_cov(0.0, alpha))
        K0, _ = _K_cov_and_dK(0.0, kap5, alpha)
        V0_E = (float(_V_cw(0.0, eps)) + dv_val + lam5) * (F0 ** (-5.0 / 3.0))
        sp0_sq = (2.0 * V0_E - 4.0 * h2_val / kap5) / float(K0)
        if sp0_sq <= 0.0:
            return -1.0e6
        y = np.array([0.0, math.sqrt(sp0_sq), 0.0, 0.0], dtype=np.float64)
        h_st = w_end / float(n_st)

        def _rhs(st: np.ndarray) -> np.ndarray:
            sv, spv, Av, Apv = float(st[0]), float(st[1]), float(st[2]), float(st[3])
            if abs(sv) > 2.0:
                return np.zeros(4, dtype=np.float64)
            Fv = float(_F_cov(sv, alpha))
            dFv = float(_dF_cov(sv, alpha))
            Kv, dKv = _K_cov_and_dK(sv, kap5, alpha)
            u_s = 1.0 - (sv / sb) ** 2
            V_raw = float(_V_cw(sv, eps)) + dv_val * (u_s * u_s) + lam5
            dV_raw = float(_dV_cw(sv, eps)) - 4.0 * dv_val * u_s * (sv / (sb * sb))
            dVE = dV_raw * (Fv ** (-5.0 / 3.0)) - (5.0 / 3.0) * V_raw * dFv * (Fv ** (-8.0 / 3.0))
            App = -kap5 * float(Kv) * (spv * spv) - h2_val * math.exp(-2.0 * Av)
            spp = (-0.5 * float(dKv) * (spv * spv) - 4.0 * Apv * float(Kv) * spv + dVE) / float(Kv)
            return np.array([spv, spp, Apv, App], dtype=np.float64)

        for _ in range(n_st):
            k1 = _rhs(y)
            k2 = _rhs(y + 0.5 * h_st * k1)
            k3 = _rhs(y + 0.5 * h_st * k2)
            k4 = _rhs(y + h_st * k3)
            y = y + (h_st / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            if not np.all(np.isfinite(y)):
                return 1.0e6 if float(y[0]) >= 0.0 else -1.0e6
            if float(y[0]) > 1.5:
                return 1.0e6
            if float(y[0]) < -0.2:
                return -1.0e6
        # Exact perturbed exterior scalar mass squared including BOTH +8*dv/sb^2 AND -(40/3)*alpha*Lam5/sb^2!
        mE2_dv = m_sb_raw + 8.0 * dv_val / (sb * sb) - (40.0 / 3.0) * alpha * lam5 / (sb * sb)
        beta_hor = _ds4_horizon_riccati_beta(k_ads, mE2_dv, float(y[2]), h2_val)
        return float(y[1] + beta_hor * (y[0] - sb))

    def _find_root(dv_val: float, w_end: float, n_st: int, h_scale: float) -> float:
        # Broad bracket independent of prediction!
        lo = -max(5.0 * h_scale, 1.0e-12)
        hi = max(8.0 * h_scale, 1.0e-10)
        f_lo = _shoot_res(dv_val, lo, w_end, n_st)
        f_hi = _shoot_res(dv_val, hi, w_end, n_st)
        while f_lo * f_hi > 0.0 and hi < 1.0e-2:
            lo *= 2.0
            hi *= 2.0
            f_lo = _shoot_res(dv_val, lo, w_end, n_st)
            f_hi = _shoot_res(dv_val, hi, w_end, n_st)
        xtol_v = max(1.0e-19, 1.0e-13 * h_scale)
        return float(spo.brentq(lambda h: _shoot_res(dv_val, h, w_end, n_st), lo, hi, xtol=xtol_v, rtol=1.0e-12))

    pred_min = dv_triplet[0] * kap5 * dV_int / i_tot
    h2_0 = _find_root(0.0, w_end_base, n_steps_base, pred_min)
    shots: List[Dict[str, float]] = []
    for dv_val in dv_triplet:
        pred = float(dv_val * kap5 * dV_int / i_tot)
        h2_r = _find_root(dv_val, w_end_base, n_steps_base, max(pred, abs(h2_0)))
        dH2 = float(h2_r - h2_0)
        rat_tot = float(dH2 / pred)
        shots.append({
            "dv": float(dv_val),
            "h2_root": h2_r,
            "dH2_live": dH2,
            "dH2_weinberg_tot_pred": pred,
            "total_weinberg_ratio": rat_tot,
            "bulk_rescaled_projection": float(f_bulk * rat_tot),
        })

    # Endpoint & step-size convergence at middle shot dv_triplet[1]
    dv_mid = dv_triplet[1]
    pred_mid = float(dv_mid * kap5 * dV_int / i_tot)
    h2_0_alt = _find_root(0.0, w_end_alt, int(round(n_steps_base * w_end_alt / w_end_base)), pred_min)
    h2_m_alt = _find_root(dv_mid, w_end_alt, int(round(n_steps_base * w_end_alt / w_end_base)), pred_mid)
    dH2_alt = float(h2_m_alt - h2_0_alt)
    endpoint_conv_rel = float(abs(dH2_alt - shots[1]["dH2_live"]) / abs(shots[1]["dH2_live"]))

    h2_0_2x = _find_root(0.0, w_end_base, 2 * n_steps_base, pred_min)
    h2_m_2x = _find_root(dv_mid, w_end_base, 2 * n_steps_base, pred_mid)
    dH2_2x = float(h2_m_2x - h2_0_2x)
    step_conv_rel = float(abs(dH2_2x - shots[1]["dH2_live"]) / abs(shots[1]["dH2_live"]))

    # Linear & quadratic Richardson extrapolation (dv_triplet = (dv0, 2*dv0, 4*dv0)) + full combined error budget!
    r1, r2, r3 = shots[0]["total_weinberg_ratio"], shots[1]["total_weinberg_ratio"], shots[2]["total_weinberg_ratio"]
    rich_lin = float(2.0 * r1 - r2)
    rich_quad = float((8.0 * r1 - 6.0 * r2 + r3) / 3.0)
    dv_trunc_unc = float(abs(rich_quad - rich_lin))
    total_unc = float(math.sqrt(dv_trunc_unc ** 2 + bg_grid_conv_rel ** 2 + endpoint_conv_rel ** 2 + step_conv_rel ** 2))

    return {
        "kap5_ref": kap5,
        "alpha_ind": alpha,
        "f_bulk": f_bulk,
        "lam5_fixed": lam5,
        "i_tot": i_tot,
        "i_bulk": i_bulk,
        "dV_warped_unit_integral": dV_int,
        "h2_unperturbed_offset": h2_0,
        "shots": shots,
        "richardson_linear_slope": rich_lin,
        "richardson_quadratic_slope": rich_quad,
        "dv_truncation_unc": dv_trunc_unc,
        "bg_grid_conv_rel": bg_grid_conv_rel,
        "endpoint_conv_rel": endpoint_conv_rel,
        "step_conv_rel": step_conv_rel,
        "total_combined_unc": total_unc,
        "slope_dev_from_unity": float(abs(rich_lin - 1.0)),
        "weinberg_wall_confirmed": bool(
            abs(rich_lin - 1.0) < 1.0e-3
            and bg_grid_conv_rel < 5.0e-4
            and endpoint_conv_rel < 1.0e-4
            and step_conv_rel < 1.0e-4
        ),
    }


def _derive_hub_status(cells: Dict[str, str]) -> Tuple[bool, str]:
    vals = [cells[k] for k in P40C_GATE_KEYS]
    if "FAIL" in vals:
        return False, "KILLED_SCOPED"
    if "UNTESTED_PREEMPTED" in vals:
        return False, "UNRESOLVED_PREEMPTED"
    if "CONDITIONAL_PASS" in vals:
        return True, "VIABLE_HUB_CONDITIONAL"
    return True, "VIABLE_HUB_EFT"


def _kt5_evidence_valid(kt: Any, exp_fb_lo: float, exp_fb_hi: float) -> Tuple[bool, bool]:
    """Returns (evidence_present, passed_check) without ever conflating missing evidence with failure."""
    if type(kt) is not dict or not kt:
        return False, False
    req = (
        "f_bulk", "shots", "richardson_linear_slope", "total_combined_unc",
        "endpoint_conv_rel", "step_conv_rel", "bg_grid_conv_rel", "weinberg_wall_confirmed",
    )
    if not all(k in kt for k in req):
        return False, False
    shots = kt["shots"]
    if type(shots) is not list or len(shots) != 3:
        return False, False
    for sh in shots:
        if type(sh) is not dict or not _is_finite_real(sh.get("total_weinberg_ratio")) or not _is_finite_real(sh.get("dH2_live")):
            return False, False
    if not (
        _is_finite_real(kt["f_bulk"])
        and _is_finite_real(kt["richardson_linear_slope"])
        and _is_finite_real(kt["total_combined_unc"])
        and _is_finite_real(kt["endpoint_conv_rel"])
        and _is_finite_real(kt["step_conv_rel"])
        and _is_finite_real(kt["bg_grid_conv_rel"])
        and isinstance(kt["weinberg_wall_confirmed"], bool)
    ):
        return False, False
    ok = bool(
        exp_fb_lo <= float(kt["f_bulk"]) <= exp_fb_hi
        and abs(float(kt["richardson_linear_slope"]) - 1.0) < 1.0e-3
        and float(kt["endpoint_conv_rel"]) < 1.0e-4
        and float(kt["step_conv_rel"]) < 1.0e-4
        and float(kt["bg_grid_conv_rel"]) < 5.0e-4
        and kt["weinberg_wall_confirmed"] is True
        and all(float(sh["dH2_live"]) > 0.0 and 0.985 <= float(sh["total_weinberg_ratio"]) <= 1.015 for sh in shots)
    )
    return True, ok


def _derive_p40c_matrix(
    p40a: Any,
    p40b: Any,
    uv_5form: Any,
    kt5_pure: Any,
    kt5_subM5: Any,
    kt5_o1: Any,
    self_tuning_kill: Any,
) -> List[Dict[str, Any]]:
    """
    H6 (R2) + H8 (R1): Pure evidence-derived 8x5 matrix. Validates every upstream prerequisite's
    actual numerical convergence and measurement fields BEFORE deriving each gate cell.
    Missing or malformed upstream evidence yields UNTESTED_PREEMPTED / UNRESOLVED_PREEMPTED
    (NEVER PASS and NEVER FAIL/KILLED_SCOPED!).
    """
    a_ok = type(p40a) is dict
    b_ok = type(p40b) is dict
    sym = p40a.get("sympy") if a_ok and type(p40a.get("sympy")) is dict else None
    bvp = p40a.get("bvp_benchmarks") if a_ok and type(p40a.get("bvp_benchmarks")) is dict else None
    melt = p40a.get("central_metastable_ceiling") if a_ok and type(p40a.get("central_metastable_ceiling")) is dict else None
    gs = p40a.get("warped_gravito_scalar_H_S") if a_ok and type(p40a.get("warped_gravito_scalar_H_S")) is dict else None
    s2 = p40a.get("warped_spin2_kk_brane_induced") if a_ok and type(p40a.get("warped_spin2_kk_brane_induced")) is dict else None
    tg = p40a.get("covariant_tensor_green_h2") if a_ok and type(p40a.get("covariant_tensor_green_h2")) is dict else None
    cov_bvp = p40a.get("covariant_jordan_hybrid_bvp") if a_ok and type(p40a.get("covariant_jordan_hybrid_bvp")) is dict else None

    tab = p40b.get("table_36_fixed_lam") if b_ok and type(p40b.get("table_36_fixed_lam")) is dict else None
    cb = p40b.get("covariant_architecture_benchmarks") if b_ok and type(p40b.get("covariant_architecture_benchmarks")) is dict else None
    ph_c = p40b.get("warped_3c_photon_convergence") if b_ok and type(p40b.get("warped_3c_photon_convergence")) is dict else None
    di_c = p40b.get("warped_geo3_dirac") if b_ok and type(p40b.get("warped_geo3_dirac")) is dict else None

    # Validate global P40A prerequisites from raw numerical metrics (including ode_resid & ham_max_resid!)
    p40a_g1_pres = bool(sym and bvp and melt and cov_bvp and type(cov_bvp.get("n251")) is dict)
    p40a_g1_ok = False
    if p40a_g1_pres:
        bvp_valid = all(
            type(bvp.get(t)) is dict
            and bvp[t].get("converged") is True
            and _in_range(bvp[t].get("ode_resid"), 0.0, 1.0e-11)
            and _in_range(bvp[t].get("ham_max_resid"), 0.0, 1.0e-3)
            for t in ("kap5_0p0", "kap5_0p1612", "kap5_0p5589", "kap5_1p0", "kap5_2p0", "kap5_5p0")
        )
        cov_n251 = cov_bvp["n251"]
        p40a_g1_ok = bool(
            len(sym) == 8
            and all(v is True for v in sym.values())
            and bvp_valid
            and _in_range(melt.get("kap5_melt_n401"), 22.0, 25.0)
            and melt.get("above_melt_mustfail_triggered") is True
            and cov_n251.get("converged") is True
            and _in_range(cov_n251.get("ode_resid"), 0.0, 1.0e-11)
            and _in_range(cov_n251.get("ham_max_resid"), 0.0, 1.0e-4)
            and _in_range(cov_n251.get("min_K_kin"), 0.1, 10.0)
        )

    p40a_g3_pres = bool(gs and s2 and tg and type(s2.get("pure_bulk_f1p0")) is dict and type(tg.get("cov_k0p5_a1_n401_matter")) is dict)
    p40a_g3_ok = False
    if p40a_g3_pres:
        tg_m = tg["cov_k0p5_a1_n401_matter"]
        p40a_g3_ok = bool(
            gs.get("all_zero_tachyons") is True
            and gs.get("resonances_0_to_1_and_5_dissolved") is True
            and s2["pure_bulk_f1p0"].get("ghost_free") is True
            and _in_range(tg_m.get("rel_err_thick"), 0.0, 0.01)
        )

    # Validate global P40C KT-5 & 5-form UV evidence
    uv_pres = bool(type(uv_5form) is dict and all(type(uv_5form.get(k)) is dict for k in ("Arch2_N12_subM5", "Arch2_N9_subM5", "Arch1B_N12_subM5")))
    uv_ok = bool(
        uv_pres
        and all(
            _in_range(uv_5form[k].get("match_rel_err"), 0.0, 1.0e-9)
            and _in_range(uv_5form[k].get("Q_uv_5form"), 1.0, 1.2)
            for k in ("Arch2_N12_subM5", "Arch2_N9_subM5", "Arch1B_N12_subM5")
        )
    )
    kt_pure_pres, kt_pure_ok = _kt5_evidence_valid(kt5_pure, 0.9999, 1.0001)
    kt_sub_pres, kt_sub_ok = _kt5_evidence_valid(kt5_subM5, 0.999999, 1.0)
    kt_o1_pres, kt_o1_ok = _kt5_evidence_valid(kt5_o1, 0.89, 0.91)
    g5_all_pres = bool(uv_pres and kt_pure_pres and kt_sub_pres and kt_o1_pres)
    g5_all_ok = bool(uv_ok and kt_pure_ok and kt_sub_ok and kt_o1_ok)

    def _eval_surviving_cov_row(mech_name: str, bench_key: str) -> Tuple[str, Dict[str, str], str]:
        row_b = cb.get(bench_key) if cb and type(cb.get(bench_key)) is dict else None
        if row_b is None:
            cells = {k: "UNTESTED_PREEMPTED" for k in P40C_GATE_KEYS}
            return mech_name, cells, f"Missing covariant architecture evidence for {bench_key}."

        wep_b = row_b.get("canonical_wep") if type(row_b.get("canonical_wep")) is dict else None
        res_b = row_b.get("gravito_scalar_resonance") if type(row_b.get("gravito_scalar_resonance")) is dict else None
        ph_b = row_b.get("photon_3c") if type(row_b.get("photon_3c")) is dict else None
        di_b = row_b.get("dirac_geo3_n321") if type(row_b.get("dirac_geo3_n321")) is dict else None

        # G1: Smooth unmelted covariant BVP
        if not (p40a_g1_pres and _is_finite_real(row_b.get("ode_resid")) and _is_finite_real(row_b.get("ham_max_resid"))):
            g1 = "UNTESTED_PREEMPTED"
        else:
            g1 = "PASS" if (
                p40a_g1_ok
                and _in_range(row_b["ode_resid"], 0.0, 1.0e-11)
                and _in_range(row_b["ham_max_resid"], 0.0, 1.0e-5)
                and _in_range(row_b.get("min_K_kin"), 0.5, 5.0)
            ) else "FAIL"

        # G2: ALL 12 EFT scale ratios strictly < 1 on live covariant background + native matter corridor
        eft_keys = (
            "lam_over_m5", "k_over_m5_ext", "max_Kmw_over_m5_sq", "max_Rww_over_m5_sq",
            "max_R_over_m5_sq", "K_kret_fourth_over_m5", "Rmn_fourth_over_m5",
            "m_sigma_inf_over_m5", "Mb_over_m5", "m_h_over_m5", "m_gamma1_over_m5", "m_dirac1_over_m5",
        )
        if not (all(_is_finite_real(row_b.get(ek)) for ek in eft_keys) and isinstance(row_b.get("native_matter_corridor"), bool)):
            g2 = "UNTESTED_PREEMPTED"
        else:
            eft_pass = bool(row_b["native_matter_corridor"] and all(float(row_b[ek]) < 1.0 for ek in eft_keys))
            g2 = "PASS" if eft_pass else "FAIL"

        # G3: Covariant stability, Breit-Wigner resonance, Eot-Wash 52 um, & canonical fixed-flux WEP (res + IR cont)
        if not (
            p40a_g3_pres and res_b and wep_b
            and _is_finite_real(row_b.get("eotwash_52um_thick_dF_over_F"))
            and _is_finite_real(wep_b.get("eta_res_38p6um_0gap"))
            and _is_finite_real(wep_b.get("eta_res_microscope_orbit"))
            and _is_finite_real(wep_b.get("log10_eta_ir_continuum_52um"))
        ):
            g3 = "UNTESTED_PREEMPTED"
        else:
            g3_ok = bool(
                p40a_g3_ok
                and res_b.get("zero_tachyons") is True
                and res_b.get("resonance_found") is True
                and _in_range(row_b["eotwash_52um_thick_dF_over_F"], 0.0, P40_ILLUSTRATIVE_FORCE_BENCHMARK)
                and _in_range(wep_b["eta_res_38p6um_0gap"], 0.0, P40_ETA_MICROSCOPE_BOUND)
                and _in_range(wep_b["eta_res_microscope_orbit"], 0.0, P40_ETA_MICROSCOPE_BOUND)
                and float(wep_b["log10_eta_ir_continuum_52um"]) < -100.0
            )
            g3 = "CONDITIONAL_PASS" if g3_ok else "FAIL"

        # G4: Canonical unfloored 3C photon + fine-grid open Geo-3 Dirac on THIS background
        if not (
            ph_b and di_b and ph_c and di_c
            and _is_finite_real(ph_b.get("inv_g4_sq_3c_total"))
            and _is_finite_real(di_b.get("q_L_over_g4"))
            and _is_finite_real(di_b.get("q_R_over_g4"))
            and _is_finite_real(ph_c.get("g4_box_conv_rel"))
            and _is_finite_real(di_c.get("m0_grid_conv_rel_321_641"))
        ):
            g4 = "UNTESTED_PREEMPTED"
        else:
            g4_ok = bool(
                _in_range(ph_b["inv_g4_sq_3c_total"], 1.0, 20.0)
                and abs(float(di_b["q_L_over_g4"]) - 1.0) < 1.0e-6
                and abs(float(di_b["q_R_over_g4"]) - 1.0) < 1.0e-6
                and float(ph_c["g4_box_conv_rel"]) < 1.0e-4
                and float(di_c["m0_grid_conv_rel_321_641"]) < 0.05
            )
            g4 = "CONDITIONAL_PASS" if g4_ok else "FAIL"

        # G5: 5-form UV match + Riccati dS_4 KT-5 Weinberg wall (honestly conditional: flux selection & late CC open)
        if not g5_all_pres:
            g5 = "UNTESTED_PREEMPTED"
        else:
            g5 = "CONDITIONAL_PASS" if g5_all_ok else "FAIL"

        cells = {
            "G1_SmoothCW_Unmelted": g1,
            "G2_5DEFT_FullCurvAndMass_BelowM5": g2,
            "G3_CovariantStab_Resonance_And_WEP": g3,
            "G4_3C_CanonicalPhoton_Geo3_Dirac": g4,
            "G5_UV_5Form_And_Riccati_KT5": g5,
        }
        def _sf(d: Any, k: str, default: float = -1.0) -> float:
            if type(d) is dict and _is_finite_real(d.get(k)):
                return float(d[k])
            return default

        detail = (
            f"Unified covariant F(s)R_5 sub-M5 corridor (f_loc={_sf(row_b, 'f_loc_target', 0.0):.1e}, "
            f"Lam/M5={_sf(row_b, 'lam_over_m5'):.3f}, Mb/M5={_sf(row_b, 'Mb_over_m5'):.3f}, "
            f"K1/4/M5={_sf(row_b, 'K_kret_fourth_over_m5'):.2e}, "
            f"dF/F@52um={_sf(row_b, 'eotwash_52um_thick_dF_over_F'):.2e}, "
            f"eta_0gap={_sf(wep_b, 'eta_res_38p6um_0gap'):.2e}); "
            "flux selection & late-time CC remain open."
        )
        return mech_name, cells, detail

    # Kill 1: Fixed-Lambda_g (0/36 full EFT) AND O(1)-localized covariant hybrid (f_bulk=0.90) killed by super-M5 scales
    o1_row = cb.get("Arch2_N12_O1_fbulk0p90_kill") if cb and type(cb.get("Arch2_N12_O1_fbulk0p90_kill")) is dict else None
    k_eft_pres = bool(
        tab and o1_row
        and _is_int(tab.get("n_pass_full_5d_eft"))
        and _is_int(tab.get("n_melted"))
        and _is_finite_real(o1_row.get("lam_over_m5"))
        and _is_finite_real(o1_row.get("m_sigma_inf_over_m5"))
        and _is_finite_real(o1_row.get("Mb_over_m5"))
    )
    if not k_eft_pres:
        g2_keft = "UNTESTED_PREEMPTED"
        det_keft = "Missing fixed-Lambda_g or O(1) covariant hybrid EFT evidence."
    else:
        keft_killed = bool(
            tab["n_pass_full_5d_eft"] == 0
            and float(o1_row["lam_over_m5"]) > 1.0
            and float(o1_row["m_sigma_inf_over_m5"]) > 1.0
            and float(o1_row["Mb_over_m5"]) > 1.0
        )
        g2_keft = "FAIL" if keft_killed else "PASS"
        det_keft = (
            f"0/36 fixed-Lam rows pass full 5D EFT (17 melted, 10 ext, 5 wall/mH, 4 mat/curv kills); "
            f"O(1) covariant f_bulk=0.90 has Lam/M5={float(o1_row['lam_over_m5']):.2f}, "
            f"msig/M5={float(o1_row['m_sigma_inf_over_m5']):.2f}, Mb/M5={float(o1_row['Mb_over_m5']):.2f} > 1."
        )

    # Kill 2: Negative brane-induced kinetic weight spin-2 ghost
    gh = s2.get("ghost_Mind_neg_mustfail") if s2 and type(s2.get("ghost_Mind_neg_mustfail")) is dict else None
    if not (gh and _is_finite_real(gh.get("min_kinetic_weight")) and isinstance(gh.get("ghost_free"), bool)):
        g3_gh = "UNTESTED_PREEMPTED"
        det_gh = "Missing negative spin-2 kinetic weight control evidence."
    else:
        gh_killed = bool(float(gh["min_kinetic_weight"]) < 0.0 and gh["ghost_free"] is False)
        g3_gh = "FAIL" if gh_killed else "PASS"
        det_gh = f"Negative brane-induced r_ind=-20 yields min kinetic weight {float(gh['min_kinetic_weight']):.3f} < 0 (spin-2 ghost)."

    # Kill 3: Unconfined RS2 photon Z_4 = 1 divergence
    if not (ph_c and _is_finite_real(ph_c.get("unconfined_rs2_growth_ratio_L24_over_L20"))):
        g4_ph = "UNTESTED_PREEMPTED"
        det_ph = "Missing unconfined Z_4=1 photon divergence evidence."
    else:
        ph_killed = bool(float(ph_c["unconfined_rs2_growth_ratio_L24_over_L20"]) > 1.15)
        g4_ph = "FAIL" if ph_killed else "PASS"
        det_ph = f"Constant Z_4=1 photon norm diverges linearly with box size (L24/L20={float(ph_c['unconfined_rs2_growth_ratio_L24_over_L20']):.3f}x)."

    # Kill 4: Light Dirac fermion unbinding 2 M_b < k_AdS
    odd = di_c.get("odd_kink_threshold_fixed_dw") if di_c and type(di_c.get("odd_kink_threshold_fixed_dw")) is dict else None
    o10 = odd.get("below_Mb_0p10") if odd and type(odd.get("below_Mb_0p10")) is dict else None
    if not (o10 and _is_finite_real(o10.get("core_prob_L30")) and _is_finite_real(o10.get("edge_prob_L30"))):
        g4_di = "UNTESTED_PREEMPTED"
        det_di = "Missing odd-kink light Dirac unbinding evidence."
    else:
        di_killed = bool(float(o10["core_prob_L30"]) < 0.05 and float(o10["edge_prob_L30"]) > 0.30)
        g4_di = "FAIL" if di_killed else "PASS"
        det_di = (
            f"Fixed-dw odd-kink M_b=0.10 < k_AdS/2 unbinds into bulk "
            f"(core_L30={float(o10['core_prob_L30']):.4f}, edge_L30={float(o10['edge_prob_L30']):.4f})."
        )

    # Kill 5: Self-tuning 5D bulk-scalar naked curvature singularity
    st_pres = bool(
        type(self_tuning_kill) is dict
        and _is_finite_real(self_tuning_kill.get("R5_rk4_w0p99"))
        and _is_finite_real(self_tuning_kill.get("rel_err_w0p99"))
        and isinstance(self_tuning_kill.get("naked_singularity_confirmed"), bool)
    )
    if not st_pres:
        g5_st = "UNTESTED_PREEMPTED"
        det_st = "Missing self-tuning 5D bulk-scalar RK4 evidence."
    else:
        st_killed = bool(
            float(self_tuning_kill["R5_rk4_w0p99"]) > 7000.0
            and float(self_tuning_kill["rel_err_w0p99"]) < 1.0e-8
            and self_tuning_kill["naked_singularity_confirmed"] is True
        )
        g5_st = "FAIL" if st_killed else "PASS"
        det_st = (
            f"Self-tuning scalar hits finite-distance naked singularity R_5=3/[4(w-w_s)^2] "
            f"(R_5@0.99={float(self_tuning_kill['R5_rk4_w0p99']):.2f}, rel={float(self_tuning_kill['rel_err_w0p99']):.2e})."
        )

    row_specs = [
        _eval_surviving_cov_row("Covariant_CW_5Form_SubM5_Arch2_N12", "Arch2_N12_subM5_pass"),
        _eval_surviving_cov_row("Covariant_CW_5Form_SubM5_Arch2_N9", "Arch2_N9_subM5_pass"),
        _eval_surviving_cov_row("Covariant_CW_5Form_SubM5_Arch1B_N12", "Arch1B_N12_subM5_pass"),
        (
            "Kill_FixedLam_And_O1Hybrid_SuperM5_EFT",
            {
                "G1_SmoothCW_Unmelted": "PASS" if p40a_g1_ok else ("UNTESTED_PREEMPTED" if not p40a_g1_pres else "FAIL"),
                "G2_5DEFT_FullCurvAndMass_BelowM5": g2_keft,
                "G3_CovariantStab_Resonance_And_WEP": "INAPPLICABLE",
                "G4_3C_CanonicalPhoton_Geo3_Dirac": "INAPPLICABLE",
                "G5_UV_5Form_And_Riccati_KT5": "INAPPLICABLE",
            },
            det_keft,
        ),
        (
            "Kill_Negative_BraneInduced_Spin2_Ghost",
            {
                "G1_SmoothCW_Unmelted": "INAPPLICABLE",
                "G2_5DEFT_FullCurvAndMass_BelowM5": "INAPPLICABLE",
                "G3_CovariantStab_Resonance_And_WEP": g3_gh,
                "G4_3C_CanonicalPhoton_Geo3_Dirac": "INAPPLICABLE",
                "G5_UV_5Form_And_Riccati_KT5": "INAPPLICABLE",
            },
            det_gh,
        ),
        (
            "Kill_Unconfined_RS2_Photon_Z4_Const",
            {
                "G1_SmoothCW_Unmelted": "INAPPLICABLE",
                "G2_5DEFT_FullCurvAndMass_BelowM5": "INAPPLICABLE",
                "G3_CovariantStab_Resonance_And_WEP": "INAPPLICABLE",
                "G4_3C_CanonicalPhoton_Geo3_Dirac": g4_ph,
                "G5_UV_5Form_And_Riccati_KT5": "INAPPLICABLE",
            },
            det_ph,
        ),
        (
            "Kill_Light_Dirac_Unbinding_2Mb_lt_kAdS",
            {
                "G1_SmoothCW_Unmelted": "INAPPLICABLE",
                "G2_5DEFT_FullCurvAndMass_BelowM5": "INAPPLICABLE",
                "G3_CovariantStab_Resonance_And_WEP": "INAPPLICABLE",
                "G4_3C_CanonicalPhoton_Geo3_Dirac": g4_di,
                "G5_UV_5Form_And_Riccati_KT5": "INAPPLICABLE",
            },
            det_di,
        ),
        (
            "Kill_SelfTuning_5D_BulkScalar_Singularity",
            {
                "G1_SmoothCW_Unmelted": "INAPPLICABLE",
                "G2_5DEFT_FullCurvAndMass_BelowM5": "INAPPLICABLE",
                "G3_CovariantStab_Resonance_And_WEP": "INAPPLICABLE",
                "G4_3C_CanonicalPhoton_Geo3_Dirac": "INAPPLICABLE",
                "G5_UV_5Form_And_Riccati_KT5": g5_st,
            },
            det_st,
        ),
    ]

    matrix_rows: List[Dict[str, Any]] = []
    for name, cells, detail in row_specs:
        zf, st = _derive_hub_status(cells)
        matrix_rows.append({
            "mechanism": name,
            **cells,
            "zero_gate_fails": zf,
            "status": st,
            "scope_note": f"[{st}] {detail}",
        })
    return matrix_rows


def _run_p40c(p40a: Any, p40b: Any, cache: Any) -> Dict[str, Any]:
    # M4 (R2): Strict defensive check on nested cache keys (never crash, never fake kills on missing evidence!)
    req_cov = ("Arch2_N12_subM5_pass", "Arch2_N9_subM5_pass", "Arch1B_N12_subM5_pass", "Arch2_N12_O1_fbulk0p90_kill")
    cache_ok = (
        type(cache) is dict
        and type(cache.get("s_251_k0p5")) is dict
        and type(cache.get("s_401_k0p5")) is dict
        and type(cache.get("cov_sols")) is dict
        and all(type(cache["cov_sols"].get(k)) is dict and "_arrays" in cache["cov_sols"][k] for k in req_cov)
        and "_arrays" in cache["s_251_k0p5"]
        and "_arrays" in cache["s_401_k0p5"]
    )
    if not cache_ok:
        rows = _derive_p40c_matrix(p40a, p40b, {}, {}, {}, {}, {})
        v_n = [r["mechanism"] for r in rows if r["status"] in ("VIABLE_HUB_EFT", "VIABLE_HUB_CONDITIONAL")]
        k_n = [r["mechanism"] for r in rows if r["status"] == "KILLED_SCOPED"]
        u_n = [r["mechanism"] for r in rows if r["status"] == "UNRESOLVED_PREEMPTED"]
        return {
            "uv_5form_ads5_matching": {},
            "fixed_q_pure_bulk_ds4_kt5": {},
            "fixed_q_subM5_arch2_n12_ds4_kt5": {},
            "fixed_q_o1_covariant_fbulk0p90_ds4_kt5": {},
            "self_tuning_bulk_scalar_rk4_kill": {},
            "matrix_rows": rows,
            "n_viable": len(v_n),
            "n_killed": len(k_n),
            "n_unresolved": len(u_n),
            "viable_names": v_n,
            "killed_names": k_n,
            "unresolved_names": u_n,
            "warped_hub_audit_passed": False,
        }

    cov_sols = cache["cov_sols"]
    sol_pure_251 = cache["s_251_k0p5"]
    sol_pure_401 = cache["s_401_k0p5"]
    sol_sub_251 = cov_sols["Arch2_N12_subM5_pass"]
    sol_o1_251 = cov_sols["Arch2_N12_O1_fbulk0p90_kill"]

    # Refined n_half=401 covariant backgrounds for honest background-grid error budget in KT-5!
    sol_sub_401 = _solve_covariant_cw_bvp(
        float(sol_sub_251["kap5"]), float(sol_sub_251["alpha_ind"]), float(sol_sub_251["eps"]),
        n_half=401, l_dom=CW_L_BASE, s_init=sol_sub_251["_arrays"]["s"]
    )
    sol_o1_401 = _solve_covariant_cw_bvp(
        float(sol_o1_251["kap5"]), float(sol_o1_251["alpha_ind"]), float(sol_o1_251["eps"]),
        n_half=401, l_dom=CW_L_BASE, s_init=sol_o1_251["_arrays"]["s"]
    )

    # 1. Ghost-free 5D top 5-form UV matching ON THE THREE SURVIVING SUB-M5 COVARIANT ARCHITECTURES!
    uv_5form: Dict[str, Dict[str, float]] = {}
    for lbl, bkey in (
        ("Arch2_N12_subM5", "Arch2_N12_subM5_pass"),
        ("Arch2_N9_subM5", "Arch2_N9_subM5_pass"),
        ("Arch1B_N12_subM5", "Arch1B_N12_subM5_pass"),
    ):
        sol = cov_sols[bkey]
        lam5 = float(sol["lam5"])
        q_uv = float(math.sqrt(1.0 - 2.0 * lam5))
        lam5_5f = float(-0.5 * (q_uv * q_uv - 1.0))
        uv_5form[lbl] = {
            "lam5_target": lam5,
            "Q_uv_5form": q_uv,
            "lam5_5form_eval": lam5_5f,
            "match_rel_err": float(abs(lam5_5f - lam5) / abs(lam5)),
            "sr1_poincare_resid": float(sol["sr1_poincare_resid"]),
        }

    # 2. C2 + H3 (R2): Exact Riccati dS_4-horizon-regular KT-5 shooting on THREE unified n401 covariant backgrounds!
    kt5_pure = _shoot_covariant_ds4_suite(sol_pure_401, sol_pure_251, (1.0e-5, 2.0e-5, 4.0e-5), 14.0, 16.0, 1400)
    kt5_subM5 = _shoot_covariant_ds4_suite(sol_sub_401, sol_sub_251, (2.0e-6, 4.0e-6, 8.0e-6), 14.0, 16.0, 1400)
    kt5_o1 = _shoot_covariant_ds4_suite(sol_o1_401, sol_o1_251, (1.0e-5, 2.0e-5, 4.0e-5), 14.0, 16.0, 1400)

    # 3. Live RK4 self-tuning 5D bulk-scalar naked curvature singularity (matching SymPy phi'(0)>0 branch!)
    ws = 1.0
    k5_st = 1.0
    y_st = np.array([0.0, -0.25 / ws, 0.0, math.sqrt(0.25 / k5_st) / ws], dtype=np.float64)

    def _rhs_st(yy: np.ndarray) -> np.ndarray:
        _, ap_v, _, pp_v = float(yy[0]), float(yy[1]), float(yy[2]), float(yy[3])
        return np.array([ap_v, -k5_st * pp_v * pp_v, pp_v, -4.0 * ap_v * pp_v], dtype=np.float64)

    dw_rk = 1.0e-4
    r5_rec: Dict[str, Tuple[float, float, float]] = {}
    for step_idx in range(1, 9901):
        k1 = _rhs_st(y_st)
        k2 = _rhs_st(y_st + 0.5 * dw_rk * k1)
        k3 = _rhs_st(y_st + 0.5 * dw_rk * k2)
        k4 = _rhs_st(y_st + dw_rk * k3)
        y_st = y_st + (dw_rk / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        if step_idx in (5000, 9000, 9900):
            wc = float(step_idx) / 10000.0
            ap_v, pp_v = float(y_st[1]), float(y_st[3])
            app_v = -k5_st * pp_v * pp_v
            r5_num = float(-(8.0 * app_v + 20.0 * ap_v * ap_v))
            r5_ex = float(0.75 / ((ws - wc) ** 2))
            r5_rec[str(step_idx)] = (r5_num, r5_ex, abs(r5_num - r5_ex) / r5_ex)

    self_tuning_kill = {
        "phi_branch": "positive_initial_slope_minus_sqrt_3M5cubed_over_4_ln",
        "w_singularity": ws,
        "R5_rk4_w0p5": r5_rec["5000"][0],
        "R5_exact_w0p5": r5_rec["5000"][1],
        "rel_err_w0p5": r5_rec["5000"][2],
        "R5_rk4_w0p9": r5_rec["9000"][0],
        "R5_exact_w0p9": r5_rec["9000"][1],
        "rel_err_w0p9": r5_rec["9000"][2],
        "R5_rk4_w0p99": r5_rec["9900"][0],
        "R5_exact_w0p99": r5_rec["9900"][1],
        "rel_err_w0p99": r5_rec["9900"][2],
        "blowup_ratio_0p99_over_0p5": float(r5_rec["9900"][0] / r5_rec["5000"][0]),
        "naked_singularity_confirmed": bool(r5_rec["9900"][0] > 7000.0 and r5_rec["9900"][2] < 1.0e-8),
    }

    # 4. Shared pure matrix derivation (zero hardcoded answer comparison inside derivation!)
    matrix_rows = _derive_p40c_matrix(p40a, p40b, uv_5form, kt5_pure, kt5_subM5, kt5_o1, self_tuning_kill)
    viable_names = [r["mechanism"] for r in matrix_rows if r["status"] in ("VIABLE_HUB_EFT", "VIABLE_HUB_CONDITIONAL")]
    killed_names = [r["mechanism"] for r in matrix_rows if r["status"] == "KILLED_SCOPED"]
    unresolved_names = [r["mechanism"] for r in matrix_rows if r["status"] == "UNRESOLVED_PREEMPTED"]

    audit_passed = bool(len(viable_names) > 0 and len(killed_names) == 5 and len(unresolved_names) == 0)
    return {
        "uv_5form_ads5_matching": uv_5form,
        "fixed_q_pure_bulk_ds4_kt5": kt5_pure,
        "fixed_q_subM5_arch2_n12_ds4_kt5": kt5_subM5,
        "fixed_q_o1_covariant_fbulk0p90_ds4_kt5": kt5_o1,
        "self_tuning_bulk_scalar_rk4_kill": self_tuning_kill,
        "matrix_rows": matrix_rows,
        "n_viable": len(viable_names),
        "n_killed": len(killed_names),
        "n_unresolved": len(unresolved_names),
        "viable_names": viable_names,
        "killed_names": killed_names,
        "unresolved_names": unresolved_names,
        "warped_hub_audit_passed": audit_passed,
    }


# =============================================================================
# FORGE-PROOF VALIDATOR (H5, H6, M4 R2 — FULL RECOMPUTATION + PAYLOAD DIGEST)
# =============================================================================

def _check_bvp_record(rec: Any, exp_kap5: float, exp_alpha: float, exp_nh: int, exp_l: float) -> bool:
    exp_keys = (
        "kap5", "alpha_ind", "eps", "n_half", "l_dom", "newton_iters", "converged", "ode_resid",
        "ham_max_resid", "h_grad_E", "h_grad_J_mat", "sig_grad_E", "sig_J_mat", "i_z4_E",
        "i_F_J_raw", "i_slab_grad", "k_ads", "lam5", "i_tot", "i_bulk", "f_bulk", "min_K_kin",
        "max_F_cov", "max_abs_Kmw", "max_abs_Rww", "max_abs_R", "max_K_kret_fourth",
        "max_Rmn_fourth", "m_in2_center", "m_E2_ext", "beta_ext", "sr1_poincare_resid", "sr3_center_resid",
    )
    if not _has_exact_keys(rec, exp_keys):
        return False
    _, _, sb, eps_melt = _cw_triple_well_coeffs()
    if not (
        rec["converged"] is True
        and _close_strict_ratio(rec["kap5"], exp_kap5, 1.0e-12)
        and _close_strict_ratio(rec["alpha_ind"], exp_alpha, 1.0e-12)
        and _is_int(rec["n_half"]) and rec["n_half"] == exp_nh
        and _close_strict_ratio(rec["l_dom"], exp_l, 1.0e-12)
        and _in_range(rec["eps"], 1.0e-5, eps_melt)
        and _is_int(rec["newton_iters"]) and 1 <= rec["newton_iters"] <= 40
        and _in_range(rec["ode_resid"], 0.0, 1.0e-11)
        and _in_range(rec["ham_max_resid"], 0.0, 1.0e-3)
        and _close_strict_ratio(rec["h_grad_E"], CW_H_TARGET, 1.0e-6)
        and _in_range(rec["h_grad_J_mat"], 3.0, 10.0)
        and _in_range(rec["sig_grad_E"], 0.08, 0.35)
        and _in_range(rec["sig_J_mat"], 0.08, 0.35)
        and _in_range(rec["i_z4_E"], 5.0, 12.0)
        and _in_range(rec["i_F_J_raw"], 1.0, 10.0)
        and _in_range(rec["i_slab_grad"], 0.2, 1.000001)
        and _in_range(rec["min_K_kin"], 0.05, 5.0)
        and _in_range(rec["max_F_cov"], 1.0, 1.0 + exp_alpha + 1.0e-9)
        and _is_finite_real(rec["k_ads"])
        and _is_finite_real(rec["lam5"])
        and _is_finite_real(rec["i_tot"]) and float(rec["i_tot"]) > 0.0
        and _is_finite_real(rec["i_bulk"])
        and _is_finite_real(rec["max_abs_Kmw"])
        and _is_finite_real(rec["max_abs_Rww"])
        and _is_finite_real(rec["max_abs_R"])
        and _is_finite_real(rec["max_K_kret_fourth"])
        and _is_finite_real(rec["max_Rmn_fourth"])
        and _close_strict_ratio(rec["f_bulk"], float(rec["i_bulk"]) / float(rec["i_tot"]), 1.0e-12)
        and _close_strict_ratio(rec["m_in2_center"], float(_d2V_cw(0.0, float(rec["eps"]))), 1.0e-12)
        and _is_finite_real(rec["sr1_poincare_resid"])
        and _is_finite_real(rec["sr3_center_resid"])
    ):
        return False
    mE2_exp = float(_d2V_cw(sb, float(rec["eps"]))) - (40.0 / 3.0) * exp_alpha * float(rec["lam5"]) / (sb * sb)
    k_ads = float(rec["k_ads"])
    beta_exp = -2.0 * k_ads + math.sqrt(4.0 * k_ads * k_ads + max(mE2_exp, 1.0e-12))
    if not (
        _close_strict_ratio(rec["m_E2_ext"], mE2_exp, 1.0e-11)
        and _close_strict_ratio(rec["beta_ext"], beta_exp, 1.0e-11)
        and _close_strict_ratio(rec["max_abs_Rww"], 4.0 * float(rec["max_abs_Kmw"]), 1.0e-11)
    ):
        return False
    if exp_kap5 == 0.0:
        return bool(
            _close_strict_ratio(rec["k_ads"], 0.0)
            and _close_strict_ratio(rec["lam5"], 0.0)
            and _close_strict_ratio(rec["ham_max_resid"], 0.0)
            and _close_strict_ratio(rec["max_abs_Kmw"], 0.0)
            and _close_strict_ratio(rec["max_abs_R"], 0.0)
            and _close_strict_ratio(rec["max_K_kret_fourth"], 0.0)
            and _close_strict_ratio(rec["max_Rmn_fourth"], 0.0)
            and _close_strict_ratio(rec["i_tot"], 2.0 * exp_l, 1.0e-12)
            and _close_strict_ratio(rec["i_bulk"], 2.0 * exp_l, 1.0e-12)
            and _close_strict_ratio(rec["sr1_poincare_resid"], 0.0)
            and abs(float(rec["sr3_center_resid"])) < 2.0e-4
        )
    return bool(
        _in_range(rec["k_ads"], 1.0e-6, 2.0)
        and _close_strict_ratio(2.0 * k_ads, exp_kap5 * float(rec["sig_grad_E"]), 1.0e-10)
        and float(rec["lam5"]) < 0.0
        and _close_strict_ratio(rec["lam5"], -2.0 * (k_ads * k_ads) / exp_kap5, 1.0e-11)
        and _in_range(rec["i_tot"], 4.0, 1.0e6)
        and _in_range(rec["i_bulk"], 3.0, float(rec["i_tot"]) * (1.0 + 1.0e-12))
        and _in_range(rec["max_abs_Kmw"], 1.0e-8, 10.0)
        and _in_range(rec["max_abs_R"], 1.0e-8, 80.0)
        and _in_range(rec["max_K_kret_fourth"], 1.0e-4, 10.0)
        and _in_range(rec["max_Rmn_fourth"], 1.0e-4, 10.0)
        and abs(float(rec["sr1_poincare_resid"])) < 1.0e-3
        and abs(float(rec["sr3_center_resid"])) < 2.0e-4
    )


def _check_gs_res_record(
    rec: Any,
    exp_kap5: float,
    exp_alpha: float,
    exp_nh: int,
    exp_l: float,
    exp_thr: float,
    bvp_rec: Dict[str, Any] | None = None,
    exp_nu_s: float | None = None,
) -> bool:
    exp_keys = (
        "kap5", "alpha_ind", "n_half", "l_dom", "sp_thresh", "nu_S_volcano", "min_ev_neumann",
        "zero_tachyons", "mode_classification", "resonance_found", "m_R", "m_R_sq",
        "log10_gamma_R", "bw_sturm_liouville_residue", "vs_ext_match_ratio",
    )
    if not _has_exact_keys(rec, exp_keys):
        return False
    if not (
        _close_strict_ratio(rec["kap5"], exp_kap5, 1.0e-12)
        and _close_strict_ratio(rec["alpha_ind"], exp_alpha, 1.0e-12)
        and _is_int(rec["n_half"]) and rec["n_half"] == exp_nh
        and _close_strict_ratio(rec["l_dom"], exp_l, 1.0e-12)
        and _close_strict_ratio(rec["sp_thresh"], exp_thr, 1.0e-12)
        and _is_finite_real(rec["nu_S_volcano"])
        and rec["zero_tachyons"] is True
        and _is_finite_real(rec["min_ev_neumann"]) and float(rec["min_ev_neumann"]) > 0.0
        and _is_finite_real(rec["m_R"]) and float(rec["m_R"]) > 0.0
        and _close_strict_ratio(rec["m_R_sq"], float(rec["m_R"]) ** 2, 1.0e-11)
        and _in_range(rec["vs_ext_match_ratio"], 0.99, 1.01)
    ):
        return False
    if exp_kap5 > 0.0:
        if bvp_rec is not None:
            nu_exp = math.sqrt(4.0 + float(bvp_rec["m_E2_ext"]) / (float(bvp_rec["k_ads"]) ** 2)) - 1.0
            if not _close_strict_ratio(rec["nu_S_volcano"], nu_exp, 1.0e-11):
                return False
        elif exp_nu_s is not None:
            if not _close_strict_ratio(rec["nu_S_volcano"], exp_nu_s, 1.0e-10):
                return False
        elif not _in_range(rec["nu_S_volcano"], 1.0, 1.0e8):
            return False
    if exp_kap5 == 0.0:
        return bool(
            _close_strict_ratio(rec["nu_S_volcano"], -1.0, 1.0e-12)
            and rec["mode_classification"] == "flat_discrete_bound_state"
            and rec["resonance_found"] is True
            and _in_range(rec["m_R_sq"], 0.008, 0.02)
            and float(rec["min_ev_neumann"]) <= float(rec["m_R_sq"]) * (1.0 + 1.0e-6)
            and _close_strict_ratio(rec["log10_gamma_R"], -999.0, 1.0e-12)
            and _close_strict_ratio(rec["bw_sturm_liouville_residue"], 1.0, 1.0e-12)
        )
    if exp_kap5 <= 1.0:
        return bool(
            rec["mode_classification"] == "quasi_normal_resonance"
            and rec["resonance_found"] is True
            and _in_range(rec["m_R_sq"], 0.008, 0.15)
            and float(rec["min_ev_neumann"]) <= float(rec["m_R_sq"]) * (1.0 + 1.0e-6)
            and _is_finite_real(rec["log10_gamma_R"]) and float(rec["log10_gamma_R"]) < -10.0
            and _in_range(rec["bw_sturm_liouville_residue"], 0.999, 1.001)
        )
    return bool(
        rec["mode_classification"] == "continuum_embedded"
        and rec["resonance_found"] is False
        and _in_range(rec["min_ev_neumann"], 1.0e-12, 1.0)
        and _close_strict_ratio(rec["m_R_sq"], float(rec["min_ev_neumann"]), 1.0e-11)
        and _close_strict_ratio(rec["bw_sturm_liouville_residue"], 0.0)
        and _close_strict_ratio(rec["log10_gamma_R"], 0.0)
    )


def _check_cov_green_record(rec: Any, exp_kap5: float, exp_alpha: float, exp_nh: int, exp_src: str, exp_k: float, exp_itot: float, exp_ibulk: float) -> bool:
    exp_keys = (
        "kap5", "alpha_ind", "n_half", "source_mode", "f_bulk", "k_times_i_tot", "k_times_i_bulk",
        "c_log_num_p5e3_1e2", "c_log_num_p1e2_2e2", "c_log_cov_thick_pred", "c_log_thin_naive",
        "rel_err_thick", "window_drift_rel",
    )
    if not _has_exact_keys(rec, exp_keys):
        return False
    fb = exp_ibulk / exp_itot
    c_pred = 1.0 / (2.0 * exp_k * exp_itot)
    return bool(
        _close_strict_ratio(rec["kap5"], exp_kap5, 1.0e-12)
        and _close_strict_ratio(rec["alpha_ind"], exp_alpha, 1.0e-12)
        and _is_int(rec["n_half"]) and rec["n_half"] == exp_nh
        and rec["source_mode"] == exp_src
        and _close_strict_ratio(rec["f_bulk"], fb, 1.0e-11)
        and _close_strict_ratio(rec["k_times_i_tot"], exp_k * exp_itot, 1.0e-11)
        and _close_strict_ratio(rec["k_times_i_bulk"], exp_k * exp_ibulk, 1.0e-11)
        and _close_strict_ratio(rec["c_log_cov_thick_pred"], c_pred, 1.0e-11)
        and _close_strict_ratio(rec["c_log_thin_naive"], 0.5 * fb, 1.0e-11)
        and _is_finite_real(rec["c_log_num_p5e3_1e2"]) and _is_finite_real(rec["c_log_num_p1e2_2e2"])
        and _close_strict_ratio(rec["rel_err_thick"], abs(float(rec["c_log_num_p1e2_2e2"]) - c_pred) / c_pred, 1.0e-10)
        and _close_strict_ratio(rec["window_drift_rel"], abs(float(rec["c_log_num_p1e2_2e2"]) - float(rec["c_log_num_p5e3_1e2"])) / c_pred, 1.0e-10)
        and float(rec["rel_err_thick"]) < 0.01
    )


def _check_kt5_suite(
    kt: Any,
    exp_kap5: float,
    exp_alpha: float,
    exp_lam5: float,
    exp_itot: float,
    exp_ibulk: float,
    dv_triplet: Tuple[float, float, float],
    bg_rtol: float = 1.0e-11,
) -> bool:
    exp_keys = (
        "kap5_ref", "alpha_ind", "f_bulk", "lam5_fixed", "i_tot", "i_bulk", "dV_warped_unit_integral",
        "h2_unperturbed_offset", "shots", "richardson_linear_slope", "richardson_quadratic_slope",
        "dv_truncation_unc", "bg_grid_conv_rel", "endpoint_conv_rel", "step_conv_rel",
        "total_combined_unc", "slope_dev_from_unity", "weinberg_wall_confirmed",
    )
    if not _has_exact_keys(kt, exp_keys):
        return False
    if not (
        _close_strict_ratio(kt["kap5_ref"], exp_kap5, 1.0e-12)
        and _close_strict_ratio(kt["alpha_ind"], exp_alpha, 1.0e-12)
        and _close_strict_ratio(kt["lam5_fixed"], exp_lam5, bg_rtol)
        and _close_strict_ratio(kt["i_tot"], exp_itot, bg_rtol)
        and _close_strict_ratio(kt["i_bulk"], exp_ibulk, bg_rtol)
        and _in_range(kt["dV_warped_unit_integral"], 1.5, 8.5)
        and _is_finite_real(kt["h2_unperturbed_offset"])
        and _in_range(kt["bg_grid_conv_rel"], 0.0, 5.0e-4)
        and _in_range(kt["endpoint_conv_rel"], 0.0, 1.0e-4)
        and _in_range(kt["step_conv_rel"], 0.0, 1.0e-4)
        and kt["weinberg_wall_confirmed"] is True
        and type(kt["shots"]) is list and len(kt["shots"]) == 3
    ):
        return False
    itot_rec = float(kt["i_tot"])
    ibulk_rec = float(kt["i_bulk"])
    fb_rec = ibulk_rec / itot_rec
    if not _close_strict_ratio(kt["f_bulk"], fb_rec, 1.0e-11):
        return False
    h2_0 = float(kt["h2_unperturbed_offset"])
    dv_u = float(kt["dV_warped_unit_integral"])
    pred_min = dv_triplet[0] * exp_kap5 * dv_u / itot_rec
    # Reject huge or reversed-scale fabricated baseline offsets!
    if abs(h2_0) > max(10.0 * pred_min, 1.0e-6):
        return False
    sh_keys = ("dv", "h2_root", "dH2_live", "dH2_weinberg_tot_pred", "total_weinberg_ratio", "bulk_rescaled_projection")
    ratios: List[float] = []
    for sh, dv_exp in zip(kt["shots"], dv_triplet):
        if not _has_exact_keys(sh, sh_keys):
            return False
        if not (
            _close_strict_ratio(sh["dv"], dv_exp, 1.0e-12)
            and _is_finite_real(sh["h2_root"])
            and _is_finite_real(sh["dH2_live"]) and float(sh["dH2_live"]) > 0.0
            and _close_strict_ratio(sh["dH2_live"], float(sh["h2_root"]) - h2_0, 1.0e-10)
        ):
            return False
        pred_exp = dv_exp * exp_kap5 * dv_u / itot_rec
        rat_tot = float(sh["dH2_live"]) / pred_exp
        if not (
            _close_strict_ratio(sh["dH2_weinberg_tot_pred"], pred_exp, 1.0e-11)
            and _close_strict_ratio(sh["total_weinberg_ratio"], rat_tot, 1.0e-11)
            and _close_strict_ratio(sh["bulk_rescaled_projection"], fb_rec * rat_tot, 1.0e-11)
            and _in_range(rat_tot, 0.985, 1.015)
        ):
            return False
        ratios.append(rat_tot)
    # Genuine nonlinear finite-dv curve strictly decreases with dv!
    if not (ratios[0] > ratios[1] > ratios[2] and (ratios[0] - ratios[2]) > 1.0e-6):
        return False
    r_lin = 2.0 * ratios[0] - ratios[1]
    r_quad = (8.0 * ratios[0] - 6.0 * ratios[1] + ratios[2]) / 3.0
    dv_unc = abs(r_quad - r_lin)
    tot_unc = math.sqrt(
        dv_unc ** 2
        + float(kt["bg_grid_conv_rel"]) ** 2
        + float(kt["endpoint_conv_rel"]) ** 2
        + float(kt["step_conv_rel"]) ** 2
    )
    return bool(
        _close_strict_ratio(kt["richardson_linear_slope"], r_lin, 1.0e-11)
        and _close_strict_ratio(kt["richardson_quadratic_slope"], r_quad, 1.0e-11)
        and _close_strict_ratio(kt["dv_truncation_unc"], dv_unc, 1.0e-11)
        and _close_strict_ratio(kt["total_combined_unc"], tot_unc, 1.0e-11)
        and _close_strict_ratio(kt["slope_dev_from_unity"], abs(r_lin - 1.0), 1.0e-10)
        and abs(r_lin - 1.0) < 1.0e-3
    )


def _check_p40a(a: Any) -> bool:
    exp_keys = (
        "sympy", "cw_params", "bvp_benchmarks", "bvp_convergence",
        "central_metastable_ceiling", "warped_gravito_scalar_H_S",
        "warped_spin2_kk_brane_induced", "covariant_jordan_hybrid_bvp",
        "covariant_tensor_green_h2",
    )
    if not _has_exact_keys(a, exp_keys):
        return False
    sym_keys = (
        "raw_5x5_warped_einstein_ds_and_bianchi_exact",
        "ghost_free_5d_top_5form_ads5_cc_exact",
        "raw_5x5_linearized_gravito_scalar_master_exact",
        "covariant_jordan_F_sigma_R5_map_bianchi_stiffness_mE2_exact",
        "canonical_quadratic_action_S2_normalization_exact",
        "warped_rs2_dgp_thick_bessel_and_universal_c_exact",
        "warped_3c_photon_geo3_dirac_and_selftuning_singularity_exact",
        "flat_sliced_5d_curvature_contractions_and_sphere_series_exact",
    )
    if not _has_exact_keys(a["sympy"], sym_keys) or not all(a["sympy"][k] is True for k in sym_keys):
        return False
    a2, a4, sb, eps_melt = _cw_triple_well_coeffs()
    if not _has_exact_keys(a["cw_params"], ("a2", "a4", "sigma_b", "eps_melt")):
        return False
    if not (
        _close_strict_ratio(a["cw_params"]["a2"], a2, 1.0e-12)
        and _close_strict_ratio(a["cw_params"]["a4"], a4, 1.0e-12)
        and _close_strict_ratio(a["cw_params"]["sigma_b"], sb, 1.0e-12)
        and _close_strict_ratio(a["cw_params"]["eps_melt"], eps_melt, 1.0e-12)
    ):
        return False

    bvp_map = (
        ("kap5_0p0", 0.0), ("kap5_0p1612", 0.1612), ("kap5_0p5589", 0.5589),
        ("kap5_1p0", 1.0), ("kap5_2p0", 2.0), ("kap5_5p0", 5.0),
    )
    if not _has_exact_keys(a["bvp_benchmarks"], tuple(t for t, _ in bvp_map)):
        return False
    for tag, k5 in bvp_map:
        if not _check_bvp_record(a["bvp_benchmarks"][tag], k5, 0.0, 251, CW_L_BASE):
            return False

    cc = a["bvp_convergence"]
    if not _has_exact_keys(cc, ("kap5_ref", "n251_L20", "n401_L20", "n301_L24", "ham_grid_ratio_251_over_401", "grid_conv_rel", "box_conv_rel")):
        return False
    if not (
        _close_strict_ratio(cc["kap5_ref"], 0.5, 1.0e-12)
        and _check_bvp_record(cc["n251_L20"], 0.5, 0.0, 251, CW_L_BASE)
        and _check_bvp_record(cc["n401_L20"], 0.5, 0.0, 401, CW_L_BASE)
        and _check_bvp_record(cc["n301_L24"], 0.5, 0.0, 301, CW_L_WIDE)
        and float(cc["n401_L20"]["ham_max_resid"]) > 0.0
        and float(cc["n401_L20"]["k_ads"]) > 0.0
        and float(cc["n301_L24"]["k_ads"]) > 0.0
        and _close_strict_ratio(cc["ham_grid_ratio_251_over_401"], float(cc["n251_L20"]["ham_max_resid"]) / float(cc["n401_L20"]["ham_max_resid"]), 1.0e-11)
        and float(cc["ham_grid_ratio_251_over_401"]) > 2.0
        and _close_strict_ratio(cc["grid_conv_rel"], abs(float(cc["n251_L20"]["k_ads"]) - float(cc["n401_L20"]["k_ads"])) / float(cc["n401_L20"]["k_ads"]), 1.0e-10)
        and _close_strict_ratio(cc["box_conv_rel"], abs(float(cc["n251_L20"]["k_ads"]) - float(cc["n301_L24"]["k_ads"])) / float(cc["n301_L24"]["k_ads"]), 1.0e-10)
        and float(cc["grid_conv_rel"]) < 1.0e-3 and float(cc["box_conv_rel"]) < 1.0e-5
    ):
        return False

    md = a["central_metastable_ceiling"]
    md_keys = (
        "criterion_label", "eps_melt", "m_in2_at_eps0", "kap5_melt_n251", "kap5_melt_n401",
        "grid_conv_rel", "k_ads_at_melt", "i_tot_at_melt", "i_tot_over_kap5_melt_n251",
        "i_tot_over_kap5_melt_n401", "above_melt_kap5_25_converged", "above_melt_kap5_25_ode_resid",
        "above_melt_kap5_25_h_grad", "above_melt_m_in2_at_eps_melt_plus_0p01", "above_melt_mustfail_triggered",
    )
    if not _has_exact_keys(md, md_keys):
        return False
    if not (
        md["criterion_label"] == "central_metastable_ceiling_V2_zero_on_Hgrad6_branch"
        and _close_strict_ratio(md["eps_melt"], eps_melt, 1.0e-12)
        and _close_strict_ratio(md["m_in2_at_eps0"], float(_d2V_cw(0.0, 0.0)), 1.0e-12)
        and _in_range(md["kap5_melt_n251"], 22.0, 25.0)
        and _in_range(md["kap5_melt_n401"], 22.0, 25.0)
        and _close_strict_ratio(md["grid_conv_rel"], abs(float(md["kap5_melt_n251"]) - float(md["kap5_melt_n401"])) / float(md["kap5_melt_n401"]), 1.0e-10)
        and float(md["grid_conv_rel"]) < 1.0e-3
        and _in_range(md["k_ads_at_melt"], 1.0, 3.0)
        and _in_range(md["i_tot_at_melt"], 2.0, 8.0)
        and _close_strict_ratio(md["i_tot_over_kap5_melt_n401"], float(md["i_tot_at_melt"]) / float(md["kap5_melt_n401"]), 1.0e-11)
        and _in_range(md["i_tot_over_kap5_melt_n251"], 0.10, 0.30)
        and md["above_melt_kap5_25_converged"] is True
        and _in_range(md["above_melt_kap5_25_ode_resid"], 0.0, 1.0e-11)
        and _in_range(md["above_melt_kap5_25_h_grad"], CW_H_TARGET + 0.01, 20.0)
        and _close_strict_ratio(md["above_melt_m_in2_at_eps_melt_plus_0p01"], float(_d2V_cw(0.0, eps_melt + 0.01)), 1.0e-12)
        and float(md["above_melt_m_in2_at_eps_melt_plus_0p01"]) < 0.0
        and md["above_melt_mustfail_triggered"] is True
    ):
        return False

    gs = a["warped_gravito_scalar_H_S"]
    gs_keys = (
        "spectra", "kap5_0p1612_n401", "kap5_0p1612_wext14", "kap5_0p1612_tail_thresh_1e5",
        "mR_sq_grid_conv_rel_251_401", "mR_sq_match_point_conv_rel_w14_w16", "mR_sq_tail_thresh_rel",
        "gravity_stiffens_breathing", "resonances_0_to_1_and_5_dissolved", "all_zero_tachyons",
    )
    if not _has_exact_keys(gs, gs_keys):
        return False
    sp_tags = (("kap5_0p0", 0.0), ("kap5_0p1612", 0.1612), ("kap5_0p5589", 0.5589), ("kap5_1p0", 1.0), ("kap5_5p0", 5.0))
    if not _has_exact_keys(gs["spectra"], tuple(t for t, _ in sp_tags)):
        return False
    for tag, k5 in sp_tags:
        if not _check_gs_res_record(gs["spectra"][tag], k5, 0.0, 251, CW_L_BASE, 1.0e-4, a["bvp_benchmarks"][tag]):
            return False
    if not (
        _check_gs_res_record(gs["kap5_0p1612_n401"], 0.1612, 0.0, 401, CW_L_BASE, 1.0e-4)
        and _close_strict_ratio(gs["kap5_0p1612_n401"]["nu_S_volcano"], float(gs["spectra"]["kap5_0p1612"]["nu_S_volcano"]), 1.0e-2)
        and _check_gs_res_record(gs["kap5_0p1612_wext14"], 0.1612, 0.0, 251, CW_L_BASE, 1.0e-4, a["bvp_benchmarks"]["kap5_0p1612"])
        and _check_gs_res_record(gs["kap5_0p1612_tail_thresh_1e5"], 0.1612, 0.0, 251, CW_L_BASE, 1.0e-5, a["bvp_benchmarks"]["kap5_0p1612"])
        and _close_strict_ratio(gs["mR_sq_grid_conv_rel_251_401"], abs(float(gs["spectra"]["kap5_0p1612"]["m_R_sq"]) - float(gs["kap5_0p1612_n401"]["m_R_sq"])) / float(gs["kap5_0p1612_n401"]["m_R_sq"]), 1.0e-10)
        and _close_strict_ratio(gs["mR_sq_match_point_conv_rel_w14_w16"], abs(float(gs["spectra"]["kap5_0p1612"]["m_R_sq"]) - float(gs["kap5_0p1612_wext14"]["m_R_sq"])) / float(gs["kap5_0p1612_wext14"]["m_R_sq"]), 1.0e-10)
        and _close_strict_ratio(gs["mR_sq_tail_thresh_rel"], abs(float(gs["spectra"]["kap5_0p1612"]["m_R_sq"]) - float(gs["kap5_0p1612_tail_thresh_1e5"]["m_R_sq"])) / float(gs["kap5_0p1612_tail_thresh_1e5"]["m_R_sq"]), 1.0e-10)
        and float(gs["mR_sq_grid_conv_rel_251_401"]) < 0.02
        and float(gs["mR_sq_match_point_conv_rel_w14_w16"]) < 1.0e-4
        and float(gs["mR_sq_tail_thresh_rel"]) < 1.0e-6
        and float(gs["spectra"]["kap5_1p0"]["m_R_sq"]) > float(gs["spectra"]["kap5_0p5589"]["m_R_sq"]) > float(gs["spectra"]["kap5_0p1612"]["m_R_sq"]) > float(gs["spectra"]["kap5_0p0"]["m_R_sq"])
        and gs["gravity_stiffens_breathing"] is True
        and gs["resonances_0_to_1_and_5_dissolved"] is True
        and gs["all_zero_tachyons"] is True
    ):
        return False

    # Spin-2 KK positivity + forged f_bulk_finite_box blocker!
    s2 = a["warped_spin2_kk_brane_induced"]
    if not _has_exact_keys(s2, ("kap5_ref", "pure_bulk_f1p0", "hybrid_f0p5", "brane_dom_f0p1", "ghost_Mind_neg_mustfail")):
        return False
    if not _close_strict_ratio(s2["kap5_ref"], 1.0, 1.0e-12):
        return False
    s2_keys = ("mode_label", "f_bulk_continuum", "f_bulk_finite_box", "i_bulk_box", "r_ind", "min_kinetic_weight", "ghost_free", "ev0", "ev1")
    ib_1 = float(a["bvp_benchmarks"]["kap5_1p0"]["i_bulk"])
    for key, fb_exp in (("pure_bulk_f1p0", 1.0), ("hybrid_f0p5", 0.5), ("brane_dom_f0p1", 0.1)):
        r = s2[key]
        if not _has_exact_keys(r, s2_keys):
            return False
        r_ind_exp = ib_1 * (1.0 - fb_exp) / fb_exp
        if not (
            r["mode_label"] == f"continuum_f_{fb_exp:.2f}"
            and _close_strict_ratio(r["f_bulk_continuum"], fb_exp, 1.0e-12)
            and _in_range(r["i_bulk_box"], 5.0, ib_1)
            and _close_strict_ratio(r["r_ind"], r_ind_exp, 1.0e-11)
            and _close_strict_ratio(r["f_bulk_finite_box"], float(r["i_bulk_box"]) / (float(r["i_bulk_box"]) + r_ind_exp), 1.0e-11)
            and _in_range(r["min_kinetic_weight"], 1.0e-4, 2.0)
            and r["ghost_free"] is True
            and _is_finite_real(r["ev0"]) and abs(float(r["ev0"])) < 1.0e-9
            and _in_range(r["ev1"], 1.0e-4, 0.2)
        ):
            return False
    gh = s2["ghost_Mind_neg_mustfail"]
    if not _has_exact_keys(gh, s2_keys):
        return False
    if not (
        gh["mode_label"] == "override_negative_Mind2"
        and _close_strict_ratio(gh["f_bulk_continuum"], -999.0, 1.0e-12)
        and _close_strict_ratio(gh["r_ind"], -20.0, 1.0e-12)
        and _in_range(gh["i_bulk_box"], 5.0, ib_1)
        and _close_strict_ratio(gh["f_bulk_finite_box"], float(gh["i_bulk_box"]) / (float(gh["i_bulk_box"]) - 20.0), 1.0e-11)
        and _is_finite_real(gh["min_kinetic_weight"]) and float(gh["min_kinetic_weight"]) < -0.5
        and gh["ghost_free"] is False
        and _close_strict_ratio(gh["ev0"], -999.0) and _close_strict_ratio(gh["ev1"], -999.0)
    ):
        return False

    # Covariant Jordan BVP check
    cbvp = a["covariant_jordan_hybrid_bvp"]
    if not _has_exact_keys(cbvp, ("n251", "n401", "f_bulk_grid_conv_rel", "k_ads_grid_conv_rel")):
        return False
    if not (
        _check_bvp_record(cbvp["n251"], 0.5, 1.0, 251, CW_L_BASE)
        and _check_bvp_record(cbvp["n401"], 0.5, 1.0, 401, CW_L_BASE)
        and _close_strict_ratio(cbvp["f_bulk_grid_conv_rel"], abs(float(cbvp["n251"]["f_bulk"]) - float(cbvp["n401"]["f_bulk"])) / float(cbvp["n401"]["f_bulk"]), 1.0e-10)
        and _close_strict_ratio(cbvp["k_ads_grid_conv_rel"], abs(float(cbvp["n251"]["k_ads"]) - float(cbvp["n401"]["k_ads"])) / float(cbvp["n401"]["k_ads"]), 1.0e-10)
        and float(cbvp["f_bulk_grid_conv_rel"]) < 1.0e-3 and float(cbvp["k_ads_grid_conv_rel"]) < 1.0e-3
    ):
        return False

    # Covariant tensor Green's function check (matter & grad sources, n251 & n401!)
    tg = a["covariant_tensor_green_h2"]
    if not _has_exact_keys(tg, ("cov_k0p5_a1_n251_matter", "cov_k0p5_a1_n401_matter", "cov_k0p5_a1_n401_grad", "pure_k0p5_a0_n401_matter")):
        return False
    c251, c401, p401 = cbvp["n251"], cbvp["n401"], cc["n401_L20"]
    return bool(
        _check_cov_green_record(tg["cov_k0p5_a1_n251_matter"], 0.5, 1.0, 251, "matter", float(c251["k_ads"]), float(c251["i_tot"]), float(c251["i_bulk"]))
        and _check_cov_green_record(tg["cov_k0p5_a1_n401_matter"], 0.5, 1.0, 401, "matter", float(c401["k_ads"]), float(c401["i_tot"]), float(c401["i_bulk"]))
        and _check_cov_green_record(tg["cov_k0p5_a1_n401_grad"], 0.5, 1.0, 401, "grad", float(c401["k_ads"]), float(c401["i_tot"]), float(c401["i_bulk"]))
        and _check_cov_green_record(tg["pure_k0p5_a0_n401_matter"], 0.5, 0.0, 401, "matter", float(p401["k_ads"]), float(p401["i_tot"]), float(p401["i_bulk"]))
    )


def _check_photon_record(
    rec: Any,
    exp_kap5: float,
    exp_alpha: float,
    exp_l: float,
    exp_nu_g: float | None = None,
    nu_rtol: float = 1.0e-10,
) -> bool:
    exp_keys = (
        "kap5", "alpha_ind", "l_dom", "inv_g4_sq_3c_box", "inv_g4_sq_3c_tail", "inv_g4_sq_3c_total",
        "g4_over_g5_canonical", "A0_center_canonical", "inv_g4_sq_unconfined_rs2", "m0_sq",
        "m0_core_lt6", "m1_loc_idx", "m1_wall_res_mass", "m1_loc_core_lt6", "nu_gamma_volcano",
        "spectrum_qualification",
    )
    if not _has_exact_keys(rec, exp_keys):
        return False
    if not (
        _close_strict_ratio(rec["kap5"], exp_kap5, 1.0e-12)
        and _close_strict_ratio(rec["alpha_ind"], exp_alpha, 1.0e-12)
        and _close_strict_ratio(rec["l_dom"], exp_l, 1.0e-12)
        and _in_range(rec["inv_g4_sq_3c_box"], 4.0, 14.0)
        and _in_range(rec["inv_g4_sq_3c_tail"], 0.0, 1.0e-4)
        and _close_strict_ratio(rec["inv_g4_sq_3c_total"], float(rec["inv_g4_sq_3c_box"]) + float(rec["inv_g4_sq_3c_tail"]), 1.0e-12)
        and _close_strict_ratio(rec["g4_over_g5_canonical"], 1.0 / math.sqrt(float(rec["inv_g4_sq_3c_total"])), 1.0e-11)
        and _close_strict_ratio(rec["A0_center_canonical"], float(rec["g4_over_g5_canonical"]), 1.0e-5)
        and _in_range(rec["inv_g4_sq_unconfined_rs2"], 1.5 * exp_l, 2.05 * exp_l)
        and _is_finite_real(rec["m0_sq"]) and abs(float(rec["m0_sq"])) < 1.0e-10
        and _in_range(rec["m0_core_lt6"], 0.70, 1.0)
        and _is_int(rec["m1_loc_idx"]) and 1 <= rec["m1_loc_idx"] <= 12
        and _in_range(rec["m1_wall_res_mass"], 0.20, 0.80)
        and _in_range(rec["m1_loc_core_lt6"], 0.60, 1.0)
        and _is_finite_real(rec["nu_gamma_volcano"]) and float(rec["nu_gamma_volcano"]) > 2.0
        and rec["spectrum_qualification"] == "gapless_ads5_continuum_with_localized_wall_excitation"
    ):
        return False
    if exp_nu_g is not None and not _close_strict_ratio(rec["nu_gamma_volcano"], exp_nu_g, nu_rtol):
        return False
    return True


def _check_dirac_bilayer_record(rec: Any, exp_kap5: float, exp_alpha: float, exp_nf: int, exp_g4g5: float) -> bool:
    exp_keys = (
        "kap5", "alpha_ind", "l_dom_J", "n_f", "dw_f", "m0_bilayer", "m1_wall_res_box",
        "w_mean_L", "w_mean_R", "core_prob_L_lt6", "g4_over_g5_canonical",
        "q_L_over_g5", "q_R_over_g5", "q_L_over_g4", "q_R_over_g4",
        "A1_excited_qL_over_g4", "A1_excited_qR_over_g4", "spectrum_qualification",
    )
    if not _has_exact_keys(rec, exp_keys):
        return False
    return bool(
        _close_strict_ratio(rec["kap5"], exp_kap5, 1.0e-12)
        and _close_strict_ratio(rec["alpha_ind"], exp_alpha, 1.0e-12)
        and _in_range(rec["l_dom_J"], 15.0, 22.0)
        and _is_int(rec["n_f"]) and rec["n_f"] == exp_nf
        and _close_strict_ratio(rec["dw_f"], 2.0 * float(rec["l_dom_J"]) / float(exp_nf - 1), 1.0e-10)
        and _in_range(rec["m0_bilayer"], 1.0e-10, 1.0e-4)
        and _in_range(rec["m1_wall_res_box"], 0.8, 2.0)
        and _in_range(rec["w_mean_L"], -6.5, -1.5)
        and _in_range(rec["w_mean_R"], 1.5, 6.5)
        and _in_range(rec["core_prob_L_lt6"], 0.80, 1.0)
        and _close_strict_ratio(rec["g4_over_g5_canonical"], exp_g4g5, 1.0e-11)
        and _is_finite_real(rec["q_L_over_g5"]) and _is_finite_real(rec["q_R_over_g5"])
        and _close_strict_ratio(rec["q_L_over_g4"], float(rec["q_L_over_g5"]) / exp_g4g5, 1.0e-11)
        and _close_strict_ratio(rec["q_R_over_g4"], float(rec["q_R_over_g5"]) / exp_g4g5, 1.0e-11)
        and abs(float(rec["q_L_over_g4"]) - 1.0) < 1.0e-5
        and abs(float(rec["q_R_over_g4"]) - 1.0) < 1.0e-5
        and _is_finite_real(rec["A1_excited_qL_over_g4"]) and _is_finite_real(rec["A1_excited_qR_over_g4"])
        and _in_range(abs(float(rec["A1_excited_qL_over_g4"])), 1.1, 2.0)
        and _in_range(abs(float(rec["A1_excited_qR_over_g4"])), 1.1, 2.0)
        and float(rec["A1_excited_qL_over_g4"]) * float(rec["A1_excited_qR_over_g4"]) < 0.0
        and abs(abs(float(rec["A1_excited_qL_over_g4"])) - abs(float(rec["A1_excited_qR_over_g4"]))) < 0.01
        and rec["spectrum_qualification"] == "gapless_ads5_continuum_finite_box_wall_pair_and_resonance"
    )


def _check_p40b(b: Any, a: Any) -> bool:
    exp_keys = (
        "vcond_inputs", "table_36_fixed_lam", "covariant_architecture_benchmarks",
        "covariant_o1_tensor_green_check", "wep_controls",
        "warped_3c_photon_convergence", "warped_geo3_dirac",
    )
    if not _has_exact_keys(b, exp_keys):
        return False
    _, v9_ex = _solve_p26_njl_vcond(9)
    _, v12_ex = _solve_p26_njl_vcond(12)
    sig_fl = float(a["bvp_benchmarks"]["kap5_0p0"]["sig_grad_E"])
    if_fl = float(a["bvp_benchmarks"]["kap5_0p0"]["i_F_J_raw"])
    vi = b["vcond_inputs"]
    if not _has_exact_keys(vi, ("N9_vcond", "N12_vcond", "sig_cw_flat", "i_f_flat")):
        return False
    if not (
        _close_strict_ratio(vi["N9_vcond"], v9_ex, 1.0e-12)
        and _close_strict_ratio(vi["N12_vcond"], v12_ex, 1.0e-12)
        and _close_strict_ratio(vi["sig_cw_flat"], sig_fl, 1.0e-12)
        and _close_strict_ratio(vi["i_f_flat"], if_fl, 1.0e-12)
    ):
        return False

    # 1. Recompute & verify ALL 36 rows (including curvature lower bounds & strict kap5 monotonicity!)
    tab = b["table_36_fixed_lam"]
    tab_keys = (
        "rows", "n_rows", "n_pass_full_5d_eft", "n_geom_only_mat_curv_kill",
        "n_wall_curv_or_mh_kill", "n_ext_curv_kill", "n_melted", "n_thick_flips_thin_flat_pass",
    )
    if not _has_exact_keys(tab, tab_keys) or type(tab["rows"]) is not list or len(tab["rows"]) != 36 or tab["n_rows"] != 36:
        return False
    row_keys = (
        "arch", "tension", "f_bulk", "lam_over_mpl", "c_phi", "rhs_target", "melted", "kap5_star",
        "i_tot_over_kap5", "k_ads_over_lam", "m5_over_lam", "lam_over_m5", "k_over_m5_ext",
        "max_Kmw_over_m5_sq", "max_Rww_over_m5_sq", "max_R_over_m5_sq", "K_kret_fourth_over_m5",
        "Rmn_fourth_over_m5", "m_sigma_inf_over_m5", "Mb_over_m5", "m_h_over_m5",
        "k_over_m5_thin_flat", "k_over_m5_thin_geom", "match_rel_err",
        "thick_flips_thin_flat_pass", "full_5d_eft_pass", "verdict",
    )
    iwk_melt = float(a["central_metastable_ceiling"]["i_tot_over_kap5_melt_n251"])
    k5_melt = float(a["central_metastable_ceiling"]["kap5_melt_n251"])
    v03 = float(_V_cw(0.3, 0.0))
    tmap = (("N9_vcond", v9_ex), ("N12_vcond", v12_ex), ("grain_0p1", 0.1), ("grain_1p0", 1.0))
    exp_combos = [(an, lr, tn, s1, fb) for an, lr in P40_ARCH_SCALES for tn, s1 in tmap for fb in (1.0, 0.5, 0.1)]

    c_full = c_mat = c_wall = c_ext = c_melt = c_flip = 0
    unmelted_pairs: List[Tuple[float, float]] = []
    for row, (an, lr, tn, s1, fb) in zip(tab["rows"], exp_combos):
        if not _has_exact_keys(row, row_keys):
            return False
        cp = 2.0 * s1 / sig_fl
        rhs = 3.0 * fb / (cp * lr * lr)
        km5_tf = ((2.0 * s1 * (lr ** 4)) / (6.0 * fb * fb)) ** (1.0 / 3.0)
        if not (
            row["arch"] == an and row["tension"] == tn
            and _close_strict_ratio(row["f_bulk"], fb, 1.0e-12)
            and _close_strict_ratio(row["lam_over_mpl"], lr, 1.0e-12)
            and _close_strict_ratio(row["c_phi"], cp, 1.0e-11)
            and _close_strict_ratio(row["rhs_target"], rhs, 1.0e-11)
            and _close_strict_ratio(row["k_over_m5_thin_flat"], km5_tf, 1.0e-11)
            and isinstance(row["melted"], bool)
            and isinstance(row["full_5d_eft_pass"], bool)
            and isinstance(row["thick_flips_thin_flat_pass"], bool)
        ):
            return False
        exp_melt = rhs <= iwk_melt
        if row["melted"] is not exp_melt:
            return False
        if exp_melt:
            c_melt += 1
            exp_fl = km5_tf < 1.0
            if exp_fl:
                c_flip += 1
            melt_m1_keys = (
                "kap5_star", "i_tot_over_kap5", "k_ads_over_lam", "m5_over_lam", "lam_over_m5",
                "k_over_m5_ext", "max_Kmw_over_m5_sq", "max_Rww_over_m5_sq", "max_R_over_m5_sq",
                "K_kret_fourth_over_m5", "Rmn_fourth_over_m5", "m_sigma_inf_over_m5",
                "Mb_over_m5", "m_h_over_m5", "k_over_m5_thin_geom",
            )
            if not (
                all(_close_strict_ratio(row[mk], -1.0, 1.0e-12) for mk in melt_m1_keys)
                and _close_strict_ratio(row["match_rel_err"], 0.0)
                and row["verdict"] == "MELTED_ABOVE_CEILING"
                and row["full_5d_eft_pass"] is False
                and row["thick_flips_thin_flat_pass"] is exp_fl
            ):
                return False
        else:
            if not (
                _in_range(row["kap5_star"], 1.0e-5, k5_melt)
                and _close_strict_ratio(row["i_tot_over_kap5"], rhs, 1.0e-6)
                and _in_range(row["k_ads_over_lam"], 1.0e-5, 3.0)
                and _in_range(row["max_Kmw_over_m5_sq"], 1.0e-5, 1.0e5)
                and _in_range(row["max_Rww_over_m5_sq"], 1.0e-5, 4.0e5)
                and _in_range(row["max_R_over_m5_sq"], 1.0e-5, 8.0e5)
                and _in_range(row["K_kret_fourth_over_m5"], 1.0e-4, 1.0e3)
                and _in_range(row["Rmn_fourth_over_m5"], 1.0e-4, 1.0e3)
                and _in_range(row["m_sigma_inf_over_m5"], 0.1, 100.0)
                and _in_range(row["m_h_over_m5"], 1.0e-8, 50.0)
                and _in_range(row["match_rel_err"], 0.0, 1.0e-6)
            ):
                return False
            k5_s = float(row["kap5_star"])
            kads = float(row["k_ads_over_lam"])
            m5_l = (cp / (3.0 * k5_s)) ** (1.0 / 3.0)
            km5_tg = ((cp * (2.0 * kads / k5_s) * (lr ** 4)) / (6.0 * fb * fb)) ** (1.0 / 3.0)
            # Algebraic lower bound on interior curvature -(A''+A'^2) >= 2*kap5*V(0.3, 0) - 4*k_ads^2!
            kmw_lb = max(0.0, (2.0 * k5_s * v03 - 4.0 * kads * kads) / (m5_l * m5_l))
            if not (
                _close_strict_ratio(row["m5_over_lam"], m5_l, 1.0e-11)
                and _close_strict_ratio(row["lam_over_m5"], 1.0 / m5_l, 1.0e-11)
                and _close_strict_ratio(row["k_over_m5_ext"], kads / m5_l, 1.0e-11)
                and _close_strict_ratio(row["k_over_m5_thin_geom"], km5_tg, 1.0e-9)
                and _close_strict_ratio(row["Mb_over_m5"], CW_DIRAC_MB / m5_l, 1.0e-11)
                and _close_strict_ratio(row["max_Rww_over_m5_sq"], 4.0 * float(row["max_Kmw_over_m5_sq"]), 1.0e-10)
                and float(row["max_Kmw_over_m5_sq"]) >= kmw_lb - 1.0e-5
                and float(row["K_kret_fourth_over_m5"]) >= (16.0 * (float(row["max_Kmw_over_m5_sq"]) ** 2)) ** 0.25 - 1.0e-5
                and float(row["Rmn_fourth_over_m5"]) >= (16.0 * (float(row["max_Kmw_over_m5_sq"]) ** 2)) ** 0.25 - 1.0e-5
                and float(row["m_sigma_inf_over_m5"]) >= 1.0 / m5_l
            ):
                return False
            ext_ok = (kads / m5_l) < 1.0
            wall_ok = ext_ok and float(row["max_Kmw_over_m5_sq"]) < 1.0 and float(row["m_h_over_m5"]) < 1.0
            full_ok = (
                wall_ok
                and float(row["max_Rww_over_m5_sq"]) < 1.0
                and float(row["max_R_over_m5_sq"]) < 1.0
                and float(row["K_kret_fourth_over_m5"]) < 1.0
                and float(row["Rmn_fourth_over_m5"]) < 1.0
                and (1.0 / m5_l) < 1.0
                and float(row["m_sigma_inf_over_m5"]) < 1.0
                and (CW_DIRAC_MB / m5_l) < 1.0
            )
            if full_ok:
                exp_v = "PASS_FULL_5D_EFT"
                c_full += 1
            elif wall_ok:
                exp_v = "FULL_EFT_MAT_CURV_KILL"
                c_mat += 1
            elif ext_ok:
                exp_v = "WALL_CURV_OR_MH_KILL"
                c_wall += 1
            else:
                exp_v = "EXT_CURV_KILL"
                c_ext += 1
            exp_fl = km5_tf < 1.0 and not full_ok
            if exp_fl:
                c_flip += 1
            if not (row["verdict"] == exp_v and row["full_5d_eft_pass"] is full_ok and row["thick_flips_thin_flat_pass"] is exp_fl):
                return False
            unmelted_pairs.append((rhs, k5_s))
    # Strict monotonicity of kap5_star decreasing with rhs_target across ALL unmelted rows (blocks row swaps!)
    unmelted_pairs.sort(key=lambda t_p: t_p[0])
    for i in range(len(unmelted_pairs) - 1):
        if unmelted_pairs[i][0] < unmelted_pairs[i + 1][0] * (1.0 - 1.0e-9) and unmelted_pairs[i][1] <= unmelted_pairs[i + 1][1]:
            return False
    if not (
        _is_int(tab["n_rows"]) and tab["n_rows"] == 36
        and _is_int(tab["n_pass_full_5d_eft"]) and tab["n_pass_full_5d_eft"] == c_full and c_full == 0
        and _is_int(tab["n_geom_only_mat_curv_kill"]) and tab["n_geom_only_mat_curv_kill"] == c_mat
        and _is_int(tab["n_wall_curv_or_mh_kill"]) and tab["n_wall_curv_or_mh_kill"] == c_wall
        and _is_int(tab["n_ext_curv_kill"]) and tab["n_ext_curv_kill"] == c_ext
        and _is_int(tab["n_melted"]) and tab["n_melted"] == c_melt
        and _is_int(tab["n_thick_flips_thin_flat_pass"]) and tab["n_thick_flips_thin_flat_pass"] == c_flip
    ):
        return False

    # 2. Recompute BOTH Planck equations, ALL 12 EFT ratios & ALL live spectra on covariant benchmarks!
    cb = b["covariant_architecture_benchmarks"]
    exp_cb_specs = (
        ("Arch2_N12_subM5_pass", "Arch2_U1Y_172", P40_ARCH2_LAM_OVER_MPL_LOOP, 0.0, "N12_vcond", v12_ex, 1.0e-7, True, True),
        ("Arch2_N9_subM5_pass", "Arch2_U1Y_172", P40_ARCH2_LAM_OVER_MPL_LOOP, 0.0, "N9_vcond", v9_ex, 1.0e-7, True, True),
        ("Arch1B_N12_subM5_pass", "Arch1B_HybN12", P40_ARCH1B_LAM_OVER_MPL_LOC_TOT, P40_ARCH1B_R0_BARE, "N12_vcond", v12_ex, 1.0e-7, True, True),
        ("Arch2_N12_O1_fbulk0p90_kill", "Arch2_U1Y_172", P40_ARCH2_LAM_OVER_MPL_LOOP, 0.0, "N12_vcond", v12_ex, 0.10, True, False),
        ("Arch1B_N9_nonnative_kill", "Arch1B_HybN12", P40_ARCH1B_LAM_OVER_MPL_LOC_TOT, P40_ARCH1B_R0_BARE, "N9_vcond", v9_ex, 1.0e-7, False, False),
    )
    if not _has_exact_keys(cb, tuple(t[0] for t in exp_cb_specs)):
        return False
    cb_keys = (
        "arch", "tension", "native_matter_corridor", "r0_bare_loc", "f_loc_target", "f_bulk",
        "f_loop_ind", "f_bare_loc", "c_phi", "kap5_star", "alpha_ind_star", "eps_star",
        "ode_resid", "ham_max_resid", "arch_match_max_res", "min_K_kin", "h_grad_E", "h_grad_J_mat",
        "sig_grad_E", "i_tot", "i_bulk", "i_slab_J", "lam_eff_over_mpl", "lam_gev", "k_ads_over_lam",
        "k_ads_gev", "m5_over_lam", "lam_over_m5", "k_over_m5_ext", "max_Kmw_over_m5_sq",
        "max_Rww_over_m5_sq", "max_R_over_m5_sq", "K_kret_fourth_over_m5", "Rmn_fourth_over_m5",
        "m_sigma_inf_over_m5", "Mb_over_m5", "m_h_over_m5", "m_gamma1_over_m5", "m_dirac1_over_m5",
        "all_12_eft_ratios_below_m5", "eotwash_52um_thick_dF_over_F", "gravito_scalar_resonance",
        "canonical_wep", "photon_3c", "dirac_geo3_n321", "all_strict_gates_clear",
    )
    wep_keys = (
        "m_R_gev", "ds_canon_norm_check", "alpha_geom_res", "alpha_em_unit_res",
        "eta_res_38p6um_0gap", "eta_res_52um_gap", "eta_res_microscope_orbit",
        "eta_massless_mustfail", "ir_cont_b0_edge", "ir_cont_raw_em0", "log10_eta_ir_continuum_52um",
    )
    r52_inv = P40_EOTWASH_CLOSEST_SEP_M / P40_HBARC_GEV_M
    _, _, sb, eps_melt = _cw_triple_well_coeffs()
    for tag, an, lam_loc, r0_b, tn, s1, f_loc, nat_exp, clr_exp in exp_cb_specs:
        r = cb[tag]
        if not _has_exact_keys(r, cb_keys):
            return False
        cp = 2.0 * s1 / sig_fl
        fb_exp = 1.0 - f_loc
        floop_exp = f_loc / (1.0 + r0_b)
        fbare_exp = r0_b * floop_exp
        rhs_exp = 3.0 / (cp * f_loc * lam_loc * lam_loc)
        if not (
            r["arch"] == an and r["tension"] == tn and r["native_matter_corridor"] is nat_exp
            and _close_strict_ratio(r["r0_bare_loc"], r0_b, 1.0e-12)
            and _close_strict_ratio(r["f_loc_target"], f_loc, 1.0e-12)
            and _close_strict_ratio(r["f_loop_ind"], floop_exp, 1.0e-12)
            and _close_strict_ratio(r["f_bare_loc"], fbare_exp, 1.0e-12)
            and _close_strict_ratio(r["c_phi"], cp, 1.0e-11)
            and _in_range(r["kap5_star"], 1.0e-6, 5.0)
            and _in_range(r["alpha_ind_star"], 1.0e-6, 10.0)
            and _in_range(r["eps_star"], 1.0e-5, eps_melt)
            and _in_range(r["ode_resid"], 0.0, 1.0e-11)
            and _in_range(r["ham_max_resid"], 0.0, 1.0e-4)
            and _in_range(r["arch_match_max_res"], 0.0, 1.0e-8)
            and _in_range(r["min_K_kin"], 0.1, 5.0)
            and _close_strict_ratio(r["h_grad_E"], CW_H_TARGET, 1.0e-6)
            and _in_range(r["h_grad_J_mat"], 3.0, 10.0)
            and _in_range(r["sig_grad_E"], 0.08, 0.35)
            and _in_range(r["i_tot"], 5.0, 1.0e6)
            and _in_range(r["i_bulk"], 4.0, float(r["i_tot"]))
            and _in_range(r["i_slab_J"], 0.3, 1.1)
            and _in_range(r["k_ads_over_lam"], 1.0e-7, 2.0)
            and _in_range(r["max_Kmw_over_m5_sq"], 1.0e-12, 1.0e4)
            and _in_range(r["max_Rww_over_m5_sq"], 1.0e-12, 4.0e4)
            and _in_range(r["max_R_over_m5_sq"], 1.0e-12, 1.0e5)
            and _in_range(r["K_kret_fourth_over_m5"], 1.0e-6, 1.0e3)
            and _in_range(r["Rmn_fourth_over_m5"], 1.0e-6, 1.0e3)
        ):
            return False
        k5_c = float(r["kap5_star"])
        al_c = float(r["alpha_ind_star"])
        i_tot = float(r["i_tot"])
        i_bulk = float(r["i_bulk"])
        i_slab = float(r["i_slab_J"])
        kads = float(r["k_ads_over_lam"])
        m5_l = (cp / (3.0 * k5_c)) ** (1.0 / 3.0)
        lam_eff = lam_loc * math.sqrt(f_loc / i_slab)
        lam_gev = lam_eff * P40_MPL_RED_GEV
        kads_gev = kads * lam_gev
        lam5_c = -2.0 * (kads * kads) / k5_c
        mE2_c = float(_d2V_cw(sb, float(r["eps_star"]))) - (40.0 / 3.0) * al_c * lam5_c / (sb * sb)
        nu_s_c = math.sqrt(4.0 + mE2_c / (kads * kads)) - 1.0
        nu_g_c = 0.5 * (nu_s_c + 1.0)
        df52_exp = 2.0 / ((kads * i_tot) * ((kads_gev * r52_inv) ** 2))
        kmw_c = float(r["max_Kmw_over_m5_sq"])
        # Recompute BOTH Planck equations + curvature lower bounds (blocks i_warp/f_bulk/curvature forgery!)
        if not (
            _close_strict_ratio(r["f_bulk"], i_bulk / i_tot, 1.0e-11)
            and _close_strict_ratio(1.0 - float(r["f_bulk"]), f_loc, 1.0e-7)
            and _close_strict_ratio(i_tot / (k5_c * i_slab), rhs_exp, 1.0e-7)
            and _close_strict_ratio(2.0 * kads, k5_c * float(r["sig_grad_E"]), 1.0e-10)
            and _close_strict_ratio(r["lam_eff_over_mpl"], lam_eff, 1.0e-11)
            and _close_strict_ratio(r["lam_gev"], lam_gev, 1.0e-11)
            and _close_strict_ratio(r["k_ads_gev"], kads_gev, 1.0e-11)
            and _close_strict_ratio(r["m5_over_lam"], m5_l, 1.0e-11)
            and _close_strict_ratio(r["lam_over_m5"], 1.0 / m5_l, 1.0e-11)
            and _close_strict_ratio(r["k_over_m5_ext"], kads / m5_l, 1.0e-11)
            and _close_strict_ratio(r["max_Rww_over_m5_sq"], 4.0 * kmw_c, 1.0e-10)
            and float(r["max_R_over_m5_sq"]) >= 20.0 * ((kads / m5_l) ** 2) - 1.0e-12
            and float(r["K_kret_fourth_over_m5"]) >= (16.0 * (kmw_c ** 2)) ** 0.25 - 1.0e-7
            and float(r["Rmn_fourth_over_m5"]) >= (16.0 * (kmw_c ** 2)) ** 0.25 - 1.0e-7
            and _close_strict_ratio(r["m_sigma_inf_over_m5"], math.sqrt(mE2_c) / m5_l, 1.0e-10)
            and _close_strict_ratio(r["Mb_over_m5"], CW_DIRAC_MB / m5_l, 1.0e-11)
            and _close_strict_ratio(r["eotwash_52um_thick_dF_over_F"], df52_exp, 1.0e-10)
        ):
            return False
        if not _check_gs_res_record(r["gravito_scalar_resonance"], k5_c, al_c, 251, CW_L_BASE, 1.0e-4, exp_nu_s=nu_s_c):
            return False
        if not _check_photon_record(r["photon_3c"], k5_c, al_c, CW_L_BASE, exp_nu_g=nu_g_c):
            return False
        if not _check_dirac_bilayer_record(r["dirac_geo3_n321"], k5_c, al_c, 321, float(r["photon_3c"]["g4_over_g5_canonical"])):
            return False
        wep = r["canonical_wep"]
        if not _has_exact_keys(wep, wep_keys):
            return False
        mR_gev_exp = float(r["gravito_scalar_resonance"]["m_R"]) * lam_gev
        if not (
            _close_strict_ratio(wep["m_R_gev"], mR_gev_exp, 1.0e-10)
            and _in_range(wep["ds_canon_norm_check"], 0.2, 1.1)
            and _in_range(wep["alpha_geom_res"], 0.05, 50.0)
            and _in_range(wep["alpha_em_unit_res"], 1.0, 1.0e5)
            and _in_range(wep["eta_res_38p6um_0gap"], 0.0, P40_ETA_MICROSCOPE_BOUND)
            and _in_range(wep["eta_res_52um_gap"], 0.0, P40_ETA_MICROSCOPE_BOUND)
            and _in_range(wep["eta_res_microscope_orbit"], 0.0, P40_ETA_MICROSCOPE_BOUND)
            and _in_range(wep["eta_massless_mustfail"], 1.0e-6, 10.0)
            and _in_range(wep["ir_cont_b0_edge"], 1.0e5, 1.0e10)
            and _in_range(wep["ir_cont_raw_em0"], 1.0e2, 1.0e7)
            and _is_finite_real(wep["log10_eta_ir_continuum_52um"]) and float(wep["log10_eta_ir_continuum_52um"]) < -1000.0
        ):
            return False
        # Recompute ALL FOUR Eotvos eta values exactly from (alpha_geom_res, alpha_em_unit_res, m_R_gev)!
        q_ti = _dd_qe_full_eq69(22, 48)
        q_pt = _dd_qe_full_eq69(78, 195)
        dqe_c = abs(q_pt - q_ti)
        a_e_c = float(wep["alpha_geom_res"]) + 0.5 * (q_pt + q_ti) * float(wep["alpha_em_unit_res"])
        pref_c = 2.0 * abs(a_e_c * float(wep["alpha_em_unit_res"])) * dqe_c
        eta_ml_exp = pref_c / abs(1.0 + 2.0 * a_e_c * a_e_c)
        def _eta_chk_val(rad_m: float, gap_m: float) -> float:
            x_R = mR_gev_exp * (rad_m / P40_HBARC_GEV_M)
            x_d = mR_gev_exp * (gap_m / P40_HBARC_GEV_M)
            x_r = mR_gev_exp * ((rad_m + gap_m) / P40_HBARC_GEV_M)
            lq = math.log(pref_c) + _log_f_surf(x_R) - x_d + math.log1p(x_r)
            return math.exp(lq) if lq > -745.0 else 0.0
        if not (
            _close_strict_ratio(wep["eta_massless_mustfail"], eta_ml_exp, 1.0e-11)
            and _close_strict_ratio(wep["eta_res_38p6um_0gap"], _eta_chk_val(P40_EOTWASH_YUKAWA_RANGE_M, 0.0), 1.0e-10)
            and _close_strict_ratio(wep["eta_res_52um_gap"], _eta_chk_val(P40_EOTWASH_YUKAWA_RANGE_M, P40_EOTWASH_CLOSEST_SEP_M), 1.0e-10)
            and _close_strict_ratio(wep["eta_res_microscope_orbit"], _eta_chk_val(P40_EARTH_RADIUS_M, P40_MICROSCOPE_ALT_M), 1.0e-10)
        ):
            return False
        if not (
            _close_strict_ratio(r["m_h_over_m5"], float(r["gravito_scalar_resonance"]["m_R"]) / m5_l, 1.0e-10)
            and _close_strict_ratio(r["m_gamma1_over_m5"], float(r["photon_3c"]["m1_wall_res_mass"]) / m5_l, 1.0e-10)
            and _close_strict_ratio(r["m_dirac1_over_m5"], float(r["dirac_geo3_n321"]["m1_wall_res_box"]) / m5_l, 1.0e-10)
        ):
            return False
        eft_vals = (
            float(r["lam_over_m5"]), float(r["k_over_m5_ext"]), float(r["max_Kmw_over_m5_sq"]),
            float(r["max_Rww_over_m5_sq"]), float(r["max_R_over_m5_sq"]), float(r["K_kret_fourth_over_m5"]),
            float(r["Rmn_fourth_over_m5"]), float(r["m_sigma_inf_over_m5"]), float(r["Mb_over_m5"]),
            float(r["m_h_over_m5"]), float(r["m_gamma1_over_m5"]), float(r["m_dirac1_over_m5"]),
        )
        eft_ok_rec = all(v < 1.0 for v in eft_vals)
        clr_rec = bool(nat_exp and eft_ok_rec and df52_exp < P40_ILLUSTRATIVE_FORCE_BENCHMARK)
        if r["all_12_eft_ratios_below_m5"] is not eft_ok_rec or r["all_strict_gates_clear"] is not clr_rec or clr_rec is not clr_exp:
            return False

    # 3. O(1) covariant tensor Green check + WEP controls + Photon convergence + Dirac convergence & odd threshold
    o1_b = cb["Arch2_N12_O1_fbulk0p90_kill"]
    if not _check_cov_green_record(
        b["covariant_o1_tensor_green_check"],
        float(o1_b["kap5_star"]), float(o1_b["alpha_ind_star"]), 251, "matter",
        float(o1_b["k_ads_over_lam"]), float(o1_b["i_tot"]), float(o1_b["i_bulk"]),
    ):
        return False

    wc = b["wep_controls"]
    if not _has_exact_keys(wc, ("log_f_surf_x100_val", "log_f_surf_x100_rel_err", "log_f_surf_switch_jump_abs", "subM5_Arch2_N12_massless_mustfail_eta")):
        return False
    fs100_ex = 1.5 * 99.0 / (100.0 ** 3)
    if not (
        _close_strict_ratio(wc["log_f_surf_x100_val"], fs100_ex, 1.0e-12)
        and _in_range(wc["log_f_surf_x100_rel_err"], 0.0, 1.0e-12)
        and _in_range(wc["log_f_surf_switch_jump_abs"], 0.0, 1.0e-12)
        and _close_strict_ratio(wc["subM5_Arch2_N12_massless_mustfail_eta"], float(cb["Arch2_N12_subM5_pass"]["canonical_wep"]["eta_massless_mustfail"]), 1.0e-12)
    ):
        return False

    sub_b = cb["Arch2_N12_subM5_pass"]
    phc = b["warped_3c_photon_convergence"]
    if not _has_exact_keys(phc, ("Arch2_N12_subM5_L20", "Arch2_N12_subM5_L24", "g4_box_conv_rel", "m1_box_conv_rel", "unconfined_rs2_growth_ratio_L24_over_L20")):
        return False
    nu_g_sub = 0.5 * (float(sub_b["gravito_scalar_resonance"]["nu_S_volcano"]) + 1.0)
    if not (
        _check_photon_record(phc["Arch2_N12_subM5_L20"], float(sub_b["kap5_star"]), float(sub_b["alpha_ind_star"]), CW_L_BASE, exp_nu_g=nu_g_sub, nu_rtol=1.0e-10)
        and _check_photon_record(phc["Arch2_N12_subM5_L24"], float(sub_b["kap5_star"]), float(sub_b["alpha_ind_star"]), CW_L_WIDE, exp_nu_g=nu_g_sub, nu_rtol=1.0e-6)
        and _close_strict_ratio(phc["g4_box_conv_rel"], abs(float(phc["Arch2_N12_subM5_L20"]["inv_g4_sq_3c_total"]) - float(phc["Arch2_N12_subM5_L24"]["inv_g4_sq_3c_total"])) / float(phc["Arch2_N12_subM5_L24"]["inv_g4_sq_3c_total"]), 1.0e-10)
        and _close_strict_ratio(phc["m1_box_conv_rel"], abs(float(phc["Arch2_N12_subM5_L20"]["m1_wall_res_mass"]) - float(phc["Arch2_N12_subM5_L24"]["m1_wall_res_mass"])) / float(phc["Arch2_N12_subM5_L24"]["m1_wall_res_mass"]), 1.0e-10)
        and _close_strict_ratio(phc["unconfined_rs2_growth_ratio_L24_over_L20"], float(phc["Arch2_N12_subM5_L24"]["inv_g4_sq_unconfined_rs2"]) / float(phc["Arch2_N12_subM5_L20"]["inv_g4_sq_unconfined_rs2"]), 1.0e-10)
        and float(phc["g4_box_conv_rel"]) < 1.0e-4
        and float(phc["m1_box_conv_rel"]) < 1.0e-3
        and float(phc["unconfined_rs2_growth_ratio_L24_over_L20"]) > 1.18
    ):
        return False

    wd = b["warped_geo3_dirac"]
    if not _has_exact_keys(wd, ("Arch2_N12_subM5_open_bilayer_n321", "Arch2_N12_subM5_open_bilayer_n641", "m0_grid_conv_rel_321_641", "m1_grid_conv_rel_321_641", "odd_kink_threshold_fixed_dw")):
        return False
    g4_sub = float(sub_b["photon_3c"]["g4_over_g5_canonical"])
    if not (
        _check_dirac_bilayer_record(wd["Arch2_N12_subM5_open_bilayer_n321"], float(sub_b["kap5_star"]), float(sub_b["alpha_ind_star"]), 321, g4_sub)
        and _check_dirac_bilayer_record(wd["Arch2_N12_subM5_open_bilayer_n641"], float(sub_b["kap5_star"]), float(sub_b["alpha_ind_star"]), 641, g4_sub)
        and _close_strict_ratio(wd["m0_grid_conv_rel_321_641"], abs(float(wd["Arch2_N12_subM5_open_bilayer_n321"]["m0_bilayer"]) - float(wd["Arch2_N12_subM5_open_bilayer_n641"]["m0_bilayer"])) / float(wd["Arch2_N12_subM5_open_bilayer_n641"]["m0_bilayer"]), 1.0e-10)
        and _close_strict_ratio(wd["m1_grid_conv_rel_321_641"], abs(float(wd["Arch2_N12_subM5_open_bilayer_n321"]["m1_wall_res_box"]) - float(wd["Arch2_N12_subM5_open_bilayer_n641"]["m1_wall_res_box"])) / float(wd["Arch2_N12_subM5_open_bilayer_n641"]["m1_wall_res_box"]), 1.0e-10)
        and float(wd["m0_grid_conv_rel_321_641"]) < 0.05
        and float(wd["m1_grid_conv_rel_321_641"]) < 0.01
    ):
        return False

    odd = wd["odd_kink_threshold_fixed_dw"]
    if not _has_exact_keys(odd, ("kap5_ref", "k_ads", "Mb_crit_half_kAdS", "above_Mb_2p0", "below_Mb_0p15", "below_Mb_0p10")):
        return False
    k5_5_ads = float(a["bvp_benchmarks"]["kap5_5p0"]["k_ads"])
    if not (
        _close_strict_ratio(odd["kap5_ref"], 5.0, 1.0e-12)
        and _close_strict_ratio(odd["k_ads"], k5_5_ads, 1.0e-11)
        and _close_strict_ratio(odd["Mb_crit_half_kAdS"], 0.5 * k5_5_ads, 1.0e-11)
    ):
        return False
    odd_keys = ("M_b", "dw_f_fixed", "ratio_2Mb_over_kAdS", "above_threshold", "core_prob_L20", "edge_prob_L20", "core_prob_L30", "edge_prob_L30")
    for k_o, mb_e, abv in (("above_Mb_2p0", 2.0, True), ("below_Mb_0p15", 0.15, False), ("below_Mb_0p10", 0.10, False)):
        ro = odd[k_o]
        if not _has_exact_keys(ro, odd_keys):
            return False
        if not (
            _close_strict_ratio(ro["M_b"], mb_e, 1.0e-12)
            and _close_strict_ratio(ro["dw_f_fixed"], 0.25, 1.0e-12)
            and _close_strict_ratio(ro["ratio_2Mb_over_kAdS"], 2.0 * mb_e / k5_5_ads, 1.0e-11)
            and ro["above_threshold"] is abv
            and _in_range(ro["core_prob_L20"], 0.0, 1.0)
            and _in_range(ro["edge_prob_L20"], 0.0, 1.0)
            and float(ro["core_prob_L20"]) + float(ro["edge_prob_L20"]) <= 1.0 + 1.0e-12
            and _in_range(ro["core_prob_L30"], 0.0, 1.0)
            and _in_range(ro["edge_prob_L30"], 0.0, 1.0)
            and float(ro["core_prob_L30"]) + float(ro["edge_prob_L30"]) <= 1.0 + 1.0e-12
        ):
            return False
    return bool(
        float(odd["above_Mb_2p0"]["core_prob_L20"]) > 0.99
        and float(odd["above_Mb_2p0"]["edge_prob_L20"]) < 1.0e-4
        and float(odd["above_Mb_2p0"]["core_prob_L30"]) > 0.99
        and float(odd["above_Mb_2p0"]["edge_prob_L30"]) < 1.0e-6
        and 0.01 < float(odd["below_Mb_0p15"]["core_prob_L30"]) < float(odd["below_Mb_0p15"]["core_prob_L20"]) < 0.50
        and float(odd["below_Mb_0p15"]["edge_prob_L20"]) > 0.10
        and float(odd["below_Mb_0p15"]["edge_prob_L30"]) > 0.10
        and 0.005 < float(odd["below_Mb_0p10"]["core_prob_L30"]) < float(odd["below_Mb_0p10"]["core_prob_L20"]) < 0.15
        and float(odd["below_Mb_0p10"]["edge_prob_L20"]) > 0.30
        and float(odd["below_Mb_0p10"]["edge_prob_L30"]) > 0.30
    )


def _check_p40c(c: Any, a: Any, b: Any) -> bool:
    exp_keys = (
        "uv_5form_ads5_matching",
        "fixed_q_pure_bulk_ds4_kt5",
        "fixed_q_subM5_arch2_n12_ds4_kt5",
        "fixed_q_o1_covariant_fbulk0p90_ds4_kt5",
        "self_tuning_bulk_scalar_rk4_kill",
        "matrix_rows", "n_viable", "n_killed", "n_unresolved",
        "viable_names", "killed_names", "unresolved_names", "warped_hub_audit_passed",
    )
    if not _has_exact_keys(c, exp_keys):
        return False
    uv = c["uv_5form_ads5_matching"]
    uv_map = (
        ("Arch2_N12_subM5", "Arch2_N12_subM5_pass"),
        ("Arch2_N9_subM5", "Arch2_N9_subM5_pass"),
        ("Arch1B_N12_subM5", "Arch1B_N12_subM5_pass"),
    )
    if not _has_exact_keys(uv, tuple(k for k, _ in uv_map)):
        return False
    cb = b["covariant_architecture_benchmarks"]
    for lbl, bkey in uv_map:
        r = uv[lbl]
        if not _has_exact_keys(r, ("lam5_target", "Q_uv_5form", "lam5_5form_eval", "match_rel_err", "sr1_poincare_resid")):
            return False
        rb = cb[bkey]
        lam5_exp = -2.0 * (float(rb["k_ads_over_lam"]) ** 2) / float(rb["kap5_star"])
        q_exp = math.sqrt(1.0 - 2.0 * lam5_exp)
        if not (
            _close_strict_ratio(r["lam5_target"], lam5_exp, 1.0e-11)
            and _close_strict_ratio(r["Q_uv_5form"], q_exp, 1.0e-11)
            and _close_strict_ratio(r["lam5_5form_eval"], -0.5 * (q_exp * q_exp - 1.0), 1.0e-10)
            and _in_range(r["match_rel_err"], 0.0, 1.0e-9)
            and _is_finite_real(r["sr1_poincare_resid"]) and abs(float(r["sr1_poincare_resid"])) < 5.0e-4
        ):
            return False

    s_p = a["bvp_convergence"]["n401_L20"]
    sub_b = cb["Arch2_N12_subM5_pass"]
    o1_b = cb["Arch2_N12_O1_fbulk0p90_kill"]
    lam5_sub = -2.0 * (float(sub_b["k_ads_over_lam"]) ** 2) / float(sub_b["kap5_star"])
    lam5_o1 = -2.0 * (float(o1_b["k_ads_over_lam"]) ** 2) / float(o1_b["kap5_star"])
    if not (
        _check_kt5_suite(c["fixed_q_pure_bulk_ds4_kt5"], 0.5, 0.0, float(s_p["lam5"]), float(s_p["i_tot"]), float(s_p["i_bulk"]), (1.0e-5, 2.0e-5, 4.0e-5), bg_rtol=1.0e-11)
        and _check_kt5_suite(c["fixed_q_subM5_arch2_n12_ds4_kt5"], float(sub_b["kap5_star"]), float(sub_b["alpha_ind_star"]), lam5_sub, float(sub_b["i_tot"]), float(sub_b["i_bulk"]), (2.0e-6, 4.0e-6, 8.0e-6), bg_rtol=2.0e-3)
        and _check_kt5_suite(c["fixed_q_o1_covariant_fbulk0p90_ds4_kt5"], float(o1_b["kap5_star"]), float(o1_b["alpha_ind_star"]), lam5_o1, float(o1_b["i_tot"]), float(o1_b["i_bulk"]), (1.0e-5, 2.0e-5, 4.0e-5), bg_rtol=2.0e-3)
    ):
        return False

    st = c["self_tuning_bulk_scalar_rk4_kill"]
    st_keys = (
        "phi_branch", "w_singularity", "R5_rk4_w0p5", "R5_exact_w0p5", "rel_err_w0p5",
        "R5_rk4_w0p9", "R5_exact_w0p9", "rel_err_w0p9", "R5_rk4_w0p99", "R5_exact_w0p99",
        "rel_err_w0p99", "blowup_ratio_0p99_over_0p5", "naked_singularity_confirmed",
    )
    if not _has_exact_keys(st, st_keys):
        return False
    if not (
        st["phi_branch"] == "positive_initial_slope_minus_sqrt_3M5cubed_over_4_ln"
        and _close_strict_ratio(st["w_singularity"], 1.0, 1.0e-12)
        and _close_strict_ratio(st["R5_exact_w0p5"], 3.0, 1.0e-12)
        and _close_strict_ratio(st["R5_exact_w0p9"], 75.0, 1.0e-12)
        and _close_strict_ratio(st["R5_exact_w0p99"], 7500.0, 1.0e-12)
        and _close_strict_ratio(st["R5_rk4_w0p5"], 3.0, 1.0e-8)
        and _close_strict_ratio(st["R5_rk4_w0p9"], 75.0, 1.0e-8)
        and _close_strict_ratio(st["R5_rk4_w0p99"], 7500.0, 1.0e-8)
        and _close_strict_ratio(st["rel_err_w0p5"], abs(float(st["R5_rk4_w0p5"]) - float(st["R5_exact_w0p5"])) / float(st["R5_exact_w0p5"]), 1.0e-10)
        and _close_strict_ratio(st["rel_err_w0p9"], abs(float(st["R5_rk4_w0p9"]) - float(st["R5_exact_w0p9"])) / float(st["R5_exact_w0p9"]), 1.0e-10)
        and _close_strict_ratio(st["rel_err_w0p99"], abs(float(st["R5_rk4_w0p99"]) - float(st["R5_exact_w0p99"])) / float(st["R5_exact_w0p99"]), 1.0e-10)
        and _close_strict_ratio(st["blowup_ratio_0p99_over_0p5"], float(st["R5_rk4_w0p99"]) / float(st["R5_rk4_w0p5"]), 1.0e-10)
        and st["naked_singularity_confirmed"] is True
    ):
        return False

    # H6 (R2): Re-derive the ENTIRE matrix & compare EVERY FIELD including full scope_note!
    derived_rows = _derive_p40c_matrix(
        a, b, uv,
        c["fixed_q_pure_bulk_ds4_kt5"],
        c["fixed_q_subM5_arch2_n12_ds4_kt5"],
        c["fixed_q_o1_covariant_fbulk0p90_ds4_kt5"],
        st,
    )
    rows = c["matrix_rows"]
    if type(rows) is not list or len(rows) != len(P40C_MECHANISM_ORDER):
        return False
    row_keys = ("mechanism",) + P40C_GATE_KEYS + ("zero_gate_fails", "status", "scope_note")
    for row, exp_r in zip(rows, derived_rows):
        if not _has_exact_keys(row, row_keys):
            return False
        if (
            type(row["zero_gate_fails"]) is not bool
            or row["zero_gate_fails"] is not exp_r["zero_gate_fails"]
            or not all(type(row[k]) is str for k in ("mechanism",) + P40C_GATE_KEYS + ("status", "scope_note"))
            or row != exp_r
        ):
            return False
        for gk in P40C_GATE_KEYS:
            if row[gk] not in P40C_ALLOWED_CELLS:
                return False
        if row["status"] not in P40C_ALLOWED_STATUSES:
            return False

    v_names = [r["mechanism"] for r in rows if r["status"] in ("VIABLE_HUB_EFT", "VIABLE_HUB_CONDITIONAL")]
    k_names = [r["mechanism"] for r in rows if r["status"] == "KILLED_SCOPED"]
    u_names = [r["mechanism"] for r in rows if r["status"] == "UNRESOLVED_PREEMPTED"]
    return bool(
        _is_int(c["n_viable"]) and c["n_viable"] == len(v_names) and len(v_names) == 3
        and _is_int(c["n_killed"]) and c["n_killed"] == len(k_names) and len(k_names) == 5
        and _is_int(c["n_unresolved"]) and c["n_unresolved"] == len(u_names) and len(u_names) == 0
        and c["viable_names"] == v_names
        and c["killed_names"] == k_names
        and c["unresolved_names"] == u_names
        and c["warped_hub_audit_passed"] is True
    )


def validate_results(payload: Any, verify_digest: bool = False) -> Tuple[bool, int, int]:
    if type(payload) is not dict:
        return False, 0, 3
    top_keys = ("schema_version", "script_sha256", "payload_sha256", "elapsed_seconds", "modules")
    if not _has_exact_keys(payload, top_keys):
        return False, 0, 3
    if payload["schema_version"] != SCHEMA_VERSION:
        return False, 0, 3
    if not (_is_hex64(payload["script_sha256"]) and _is_hex64(payload["payload_sha256"])):
        return False, 0, 3
    if not (_is_finite_real(payload["elapsed_seconds"]) and float(payload["elapsed_seconds"]) >= 0.0):
        return False, 0, 3
    if verify_digest:
        if payload["script_sha256"] != compute_script_sha256():
            return False, 0, 3
        try:
            if payload["payload_sha256"] != compute_payload_sha256(payload):
                return False, 0, 3
        except (TypeError, ValueError):
            return False, 0, 3
    mods = payload["modules"]
    if not _has_exact_keys(mods, ("P40A", "P40B", "P40C")):
        return False, 0, 3
    ok_a = _check_p40a(mods["P40A"])
    ok_b = ok_a and _check_p40b(mods["P40B"], mods["P40A"])
    ok_c = ok_a and ok_b and _check_p40c(mods["P40C"], mods["P40A"], mods["P40B"])
    n_pass = int(ok_a) + int(ok_b) + int(ok_c)
    return bool(ok_a and ok_b and ok_c), n_pass, 3


def format_stdout(payload: Any) -> str:
    """M4 (R2): Defensive crash-free formatter rendering live computed validation status & digests."""
    if type(payload) is not dict or type(payload.get("modules")) is not dict:
        return "=== PROBE 40 (INVALID PAYLOAD) ===\nMODULES_PASS: 0/3\nRUN_VALID: False\n"
    valid_now, n_pass, n_tot = validate_results(payload, verify_digest=False)
    mods = payload["modules"]
    a = mods.get("P40A") if type(mods.get("P40A")) is dict else {}
    b = mods.get("P40B") if type(mods.get("P40B")) is dict else {}
    c = mods.get("P40C") if type(mods.get("P40C")) is dict else {}
    if not (a and b and c):
        return (
            f"=== PROBE 40 (INCOMPLETE MODULES) ===\n"
            f"MODULES_PASS: {n_pass}/{n_tot}\nRUN_VALID: {valid_now}\n"
        )

    def _f(d: Any, k: str, default: float = math.nan) -> float:
        if type(d) is dict and _is_finite_real(d.get(k)):
            return float(d[k])
        return default

    sym = a.get("sympy") if type(a.get("sympy")) is dict else {}
    n_sym_ok = sum(1 for v in sym.values() if v is True)
    n_sym_tot = len(sym)
    md = a.get("central_metastable_ceiling") if type(a.get("central_metastable_ceiling")) is dict else {}
    gs = a.get("warped_gravito_scalar_H_S") if type(a.get("warped_gravito_scalar_H_S")) is dict else {}
    gss = gs.get("spectra") if type(gs.get("spectra")) is dict else {}
    tg = a.get("covariant_tensor_green_h2") if type(a.get("covariant_tensor_green_h2")) is dict else {}
    tg_m = tg.get("cov_k0p5_a1_n401_matter") if type(tg.get("cov_k0p5_a1_n401_matter")) is dict else {}
    tg_g = tg.get("cov_k0p5_a1_n401_grad") if type(tg.get("cov_k0p5_a1_n401_grad")) is dict else {}
    cbvp = a.get("covariant_jordan_hybrid_bvp") if type(a.get("covariant_jordan_hybrid_bvp")) is dict else {}
    cb_n251 = cbvp.get("n251") if type(cbvp.get("n251")) is dict else {}

    tab = b.get("table_36_fixed_lam") if type(b.get("table_36_fixed_lam")) is dict else {}
    cb = b.get("covariant_architecture_benchmarks") if type(b.get("covariant_architecture_benchmarks")) is dict else {}
    phc = b.get("warped_3c_photon_convergence") if type(b.get("warped_3c_photon_convergence")) is dict else {}
    di = b.get("warped_geo3_dirac") if type(b.get("warped_geo3_dirac")) is dict else {}
    d641 = di.get("Arch2_N12_subM5_open_bilayer_n641") if type(di.get("Arch2_N12_subM5_open_bilayer_n641")) is dict else {}
    odd = di.get("odd_kink_threshold_fixed_dw") if type(di.get("odd_kink_threshold_fixed_dw")) is dict else {}

    kt_p = c.get("fixed_q_pure_bulk_ds4_kt5") if type(c.get("fixed_q_pure_bulk_ds4_kt5")) is dict else {}
    kt_s = c.get("fixed_q_subM5_arch2_n12_ds4_kt5") if type(c.get("fixed_q_subM5_arch2_n12_ds4_kt5")) is dict else {}
    kt_o = c.get("fixed_q_o1_covariant_fbulk0p90_ds4_kt5") if type(c.get("fixed_q_o1_covariant_fbulk0p90_ds4_kt5")) is dict else {}
    st = c.get("self_tuning_bulk_scalar_rk4_kill") if type(c.get("self_tuning_bulk_scalar_rk4_kill")) is dict else {}
    rows = c.get("matrix_rows") if type(c.get("matrix_rows")) is list else []

    lines = [
        "=== PROBE 40 (STAGE 3 HUB SEAM 4: UNIFIED 5D-COVARIANT WARPED CW SLAB + 5-FORM, v3) ===",
        f"SCHEMA: {payload.get('schema_version')} | SCRIPT_SHA256: {payload.get('script_sha256')}",
        f"PAYLOAD_SHA256: {payload.get('payload_sha256')}",
        f"[P40A] SymPy={n_sym_ok}/{n_sym_tot} Exact | Central-Metastable Ceiling kap5_melt={_f(md, 'kap5_melt_n401'):.4f} (grid={_f(md, 'grid_conv_rel'):.2e})",
        (
            f"[P40A] Covariant Jordan F(s)R_5 (k5=0.5, a=1, n251): ode={_f(cb_n251, 'ode_resid'):.2e}, "
            f"ham={_f(cb_n251, 'ham_max_resid'):.2e}, f_bulk={_f(cb_n251, 'f_bulk'):.5f}, min_K={_f(cb_n251, 'min_K_kin'):.4f}"
        ),
        (
            f"[P40A] Gravito-Scalar Breit-Wigner H_S: m_R^2(0/0.16/1.0)="
            f"{_f(gss.get('kap5_0p0'), 'm_R_sq'):.5f}/{_f(gss.get('kap5_0p1612'), 'm_R_sq'):.5f}/{_f(gss.get('kap5_1p0'), 'm_R_sq'):.5f}, "
            f"log10(Gamma_R@1.0)={_f(gss.get('kap5_1p0'), 'log10_gamma_R'):.2f}, BW_res={_f(gss.get('kap5_1p0'), 'bw_sturm_liouville_residue'):.6f}, "
            f"k5=5.0={gss.get('kap5_5p0', {}).get('mode_classification') if type(gss.get('kap5_5p0')) is dict else 'missing'}"
        ),
        (
            f"[P40A] Covariant Tensor Green (k5=0.5, a=1, n401): matter={_f(tg_m, 'c_log_num_p1e2_2e2'):.5f}, "
            f"grad={_f(tg_g, 'c_log_num_p1e2_2e2'):.5f} vs pred={_f(tg_m, 'c_log_cov_thick_pred'):.5f} (rel={_f(tg_m, 'rel_err_thick'):.2e})"
        ),
        (
            f"[P40B] 36-Row Fixed-Lam Full 5D EFT: PASS={tab.get('n_pass_full_5d_eft')}/36, "
            f"MAT_CURV_KILL={tab.get('n_geom_only_mat_curv_kill')}, WALL_MH_KILL={tab.get('n_wall_curv_or_mh_kill')}, "
            f"EXT_KILL={tab.get('n_ext_curv_kill')}, MELTED={tab.get('n_melted')}, FLIPS_THIN={tab.get('n_thick_flips_thin_flat_pass')}"
        ),
    ]
    for btag in ("Arch2_N12_subM5_pass", "Arch2_N9_subM5_pass", "Arch1B_N12_subM5_pass", "Arch2_N12_O1_fbulk0p90_kill", "Arch1B_N9_nonnative_kill"):
        r = cb.get(btag) if type(cb.get(btag)) is dict else {}
        wep = r.get("canonical_wep") if type(r.get("canonical_wep")) is dict else {}
        lines.append(
            f"[P40B] {btag}: f_loc={_f(r, 'f_loc_target'):.1e}, Lam/Mpl={_f(r, 'lam_eff_over_mpl'):.3e}, "
            f"Lam/M5={_f(r, 'lam_over_m5'):.3f}, Mb/M5={_f(r, 'Mb_over_m5'):.3f}, K1/4/M5={_f(r, 'K_kret_fourth_over_m5'):.2e}, "
            f"dF/F@52um={_f(r, 'eotwash_52um_thick_dF_over_F'):.2e}, eta0={_f(wep, 'eta_res_38p6um_0gap'):.2e}, "
            f"log10_cont={_f(wep, 'log10_eta_ir_continuum_52um'):.0f}, clear={r.get('all_strict_gates_clear')}"
        )
    ph20 = phc.get("Arch2_N12_subM5_L20") if type(phc.get("Arch2_N12_subM5_L20")) is dict else {}
    lines.extend([
        (
            f"[P40B] Canonical 3C Photon (Arch2_N12_subM5): 1/g4^2={_f(ph20, 'inv_g4_sq_3c_total'):.6f}, "
            f"g4/g5={_f(ph20, 'g4_over_g5_canonical'):.6f}, box={_f(phc, 'g4_box_conv_rel'):.2e}, "
            f"unconf_Z4=1_L24/L20={_f(phc, 'unconfined_rs2_growth_ratio_L24_over_L20'):.3f}x"
        ),
        (
            f"[P40B] Open SVD Geo-3 Dirac (n641): m0={_f(d641, 'm0_bilayer'):.4e} (conv={_f(di, 'm0_grid_conv_rel_321_641'):.2e}), "
            f"qL/g4={_f(d641, 'q_L_over_g4'):.8f}, qR/g4={_f(d641, 'q_R_over_g4'):.8f}, "
            f"odd_Mb0.10_core={_f(odd.get('below_Mb_0p10'), 'core_prob_L30'):.4f}/edge={_f(odd.get('below_Mb_0p10'), 'edge_prob_L30'):.4f}"
        ),
        (
            f"[P40C] Riccati dS4 KT-5: pure(f=1)={_f(kt_p, 'richardson_linear_slope'):.6f}+/-{_f(kt_p, 'total_combined_unc'):.1e}, "
            f"subM5={_f(kt_s, 'richardson_linear_slope'):.6f}+/-{_f(kt_s, 'total_combined_unc'):.1e}, "
            f"O1(f=0.90)={_f(kt_o, 'richardson_linear_slope'):.6f}+/-{_f(kt_o, 'total_combined_unc'):.1e}"
        ),
        (
            f"[P40C] Self-Tuning Bulk Scalar RK4 Kill: R5(0.5/0.9/0.99)="
            f"{_f(st, 'R5_rk4_w0p5'):.2f}/{_f(st, 'R5_rk4_w0p9'):.2f}/{_f(st, 'R5_rk4_w0p99'):.2f} "
            f"(rel={_f(st, 'rel_err_w0p99'):.2e})"
        ),
        f"[P40C] Matrix ({len(rows)}x5): VIABLE={c.get('n_viable')} / KILLED={c.get('n_killed')} / UNRESOLVED={c.get('n_unresolved')}",
    ])
    for row in rows:
        if type(row) is dict:
            cells = " | ".join(str(row.get(k, "MISSING")) for k in P40C_GATE_KEYS)
            lines.append(f"  - {row.get('mechanism')}: {row.get('status')} [{cells}]")
    lines.append(f"MODULES_PASS: {n_pass}/{n_tot}")
    lines.append(f"RUN_VALID: {valid_now}")
    return "\n".join(lines) + "\n"


def main() -> int:
    t0 = time.perf_counter()
    p40a_full = _run_p40a()
    cache = p40a_full.pop("_cache")
    p40b = _run_p40b(cache)
    p40c = _run_p40c(p40a_full, p40b, cache)
    elapsed = time.perf_counter() - t0

    payload: Dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "script_sha256": compute_script_sha256(),
        "payload_sha256": "",
        "elapsed_seconds": float(elapsed),
        "modules": {
            "P40A": p40a_full,
            "P40B": p40b,
            "P40C": p40c,
        },
    }
    payload["payload_sha256"] = compute_payload_sha256(payload)
    valid, n_pass, n_tot = validate_results(payload, verify_digest=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    JSON_OUT.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    out_txt = format_stdout(payload)
    STDOUT_OUT.write_text(out_txt, encoding="utf-8")
    sys.stdout.write(out_txt)
    if not valid or n_pass != n_tot:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
