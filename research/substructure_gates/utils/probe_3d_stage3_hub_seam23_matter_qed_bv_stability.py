#!/usr/bin/env python3
"""
Probe 38 (Stage 3, Central-Hub Seams 2 & 3 — probe38_v3):
Multi-Flavor / Standard-Model Matter Spectrum, Pure-Induced QED / U(1)_Y vs. 5D Compact U(1),
and Sampled Cut-Unit-Disk (|z| <= 1) BV Proper-Time Graviton Stability on the Geo-3 Slab.

Investigates how four surviving puzzle assemblies interlock at the central hub:
  - Island #1 (Hybrid 1C NJL relativistic grain condensate, Probe 26),
  - Island #2 (Ghost-free xi=1 TEGR / 3B Cartan-Palatini+Holst gravity, Probe 37),
  - Island #5 (Confined 5D dual-Meissner 3C U(1) EM, Probes 28-31), and
  - Island #6 (Geo-3 chiral bilayer spin-1/2 matter, Probes 22, 25, 32).

Three self-verifying modules (zero AST asserts, zero direct RNG, zero hardcoded
target physics constants, paired PASS & MUST-FAIL controls through identical solvers):

  P38A — Seam 3 (Sampled Cut-Unit-Disk Keyhole BV Diagnostics & Realistic SM Sensitivity):
    1. Raw SymPy proofs (5/5): minimal/conformal real-scalar BV TT kernels match exact S^4
       Einstein weights (+1, 0), exact signed Weyl C^2 ratio (+1/6 of signed Dirac effective-
       action coefficient), and exact identical-scalar Han-Willenbrock spectral density
       s^2 beta^5 / (3840 pi^2); model-independent 3B double-regulator corridor criterion
       Pi_AL(1) > -24 * Gamma_BV_pure(1); exact dim-4 composite photon cutoff rescaling
       kap^4 Gamma_ph(z/kap^2; x_ph/kap^2); 4D-SM zero-mode induced-gravity sum (-48+45+4=+1).
    2. Exact mirror of Probe 26 (probe26_v5) 320-cell Geo-3 photon + 121-point Geo-3 fermion
       towers (< 1e-10) plus sampled Cauchy argument-principle winding diagnostics on the
       desingularized function H(z) = Gamma_TT(z) / z (graviton zero factored out) around the
       closed cut-unit-disk keyhole |z| <= 1.0 (core r_in = 4e-5 < 4*m_{f0}^2 = 8.51e-5,
       slit half-width eps_y = 1e-5 including outer corner x_R, cubic branch-point-split
       near-cut quadrature, and mult=1 vs mult=2 contour refinement; formal uniform analytic
       Rouche certification of omitted core/slit/between-sample neighborhoods remains open
       and is explicitly tracked as CONDITIONAL_PASS on G2_BV_SampledKeyhole).
    3. Tests:
       - Probe 37 baseline (1ph + 1f + N9/N12, r0=0) MUST-FAIL vs. Probe 37 Joint 3B (r0=0.40)
         and Bare Stelle C^2 MUST-FAIL (H counts 1 ghost at z=-0.91815; Gamma counts 2).
       - QED-only multi-flavor threshold (r0=0) & 22.5 SM Dirac fermions.
       - Composite photon UV softening ratio kappa_gamma = Lam_gamma / Lam_g (N_f=1, r0=0).
       - FULL 5D SM KILL-WALL & EXPLICIT SENSITIVITY BRANCHES (12x 5D gauge + 22.5x 5D f + 4 H
         at fixed g4 = pi^2/2): baseline (1 Dirac KK tower, 4D H, grain-only axial) is killed
         (C_eff < 0 and empty grain-only 3B corridors); explicit sensitivity checks quantify
         (i) 5D Higgs proxy tower, (ii) Probe 29 chiral-doubled excited Dirac KK tower,
         (iii) excited (n>=1) fermion-coupled axial torsion (including the exact 1-tower bare
         Planck-mass endpoint interval M_0^2/Lam_g^2 at |gamma_I|=3!), and (iv) m_0 -> 0 shift.
       - HYBRID SM (1x 5D ph + 11x 4D gauge + 22.5x 5D f + 4 min H at fixed g4 = pi^2/2):
         uses exact pair-threshold transverse axial limit Pi_AT(-4 v*^2) together with Pi_AL(1)
         (retaining -3.99 v*^2 as diagnostic); N9 is killed, while N12 retains a narrow joint
         corridor verified at benchmark r0 = 0.37, |gamma_I| = 3.0 with total Lam_g / M_Pl_total.

  P38B — Seam 2 (Induced-QED / U(1)_Y Gap, Exact-Threshold Nonlocal Bjorken, Gap Floor & Large-N_chi):
    1. Raw SymPy proofs (5/5): Schwinger-Duhamel vector polarization; Bjorken local pole formula;
       vectorlike SU(5) Dynkin identity; Dvali species scaling; exact 1-loop Wilsonian active-grain
       matching identity (explicitly checked along the MSbar-matched proper-time trajectory
       mu in [m_chi, exp(-gamma_E/2) * Lam_g] where 1/alpha_MSbar stays strictly positive!).
    2. Exact Probe 29 2-loop pure-QED & Machacek-Vaughn SM EW RG replay:
       - Small-N_chi + ALL 3 SM generations' 5D Geo-3 KK modes -> Probe 31 compact U(1) lattice
         is irreducible at small N_chi.
       - Exact-threshold nonlocal Bjorken g_V=1 MUST-FAIL: D_V^-1(-4 v9^2) = 0.9523 > 0 (proving
         zero subthreshold pole anywhere on [-4 v9^2, 0]; local estimate exceeds 2 m_chi; Ryutov
         bound requires 1/g_V <= 6.58e-94).
       - Near-critical light-grain MUST-FAIL: fixed-g4 integer gap floor v_* >= v_*(9), PLUS
         consistent N_chi = 9 tuned-g4 exact QED match requiring ~26-digit coupling fine-tuning.
       - Self-consistent Large-N_chi Pure-Induced Fixed Points (r0=0, Z_bare=0, integer spectra
         evaluated at their own cutoffs with all residuals, plus 4D local-Maxwell sensitivity proxy):
         * Pure-QED Q=1 grains matching 1/alpha_QED.
         * U(1)_Y-singlet (1,1,Y=1) grains matching 1/alpha_Y = (5/3)/alpha_1 (with SM hypercharge
           KK sum_Dirac Y^2 = 5; SU(2)_L x SU(3)_c kept separate!).
         * Tested All-3-Gauge Pure-Induced representations (VL-SU(5) integer N_gen=61 and exact
           split-rep (1,1,1)+(1,2,0)+(3,1,0) with per-group KK sums): both hit Lam_g < M_Pl!

  P38C — Identity-Verified Joint Seam 2 + Seam 3 Central-Hub Matrix (8 Architectures x 5 Gates)
         with two-sided predicates and failure-specific dynamically generated row notes & handoff.

Scope & Open Boundaries (explicitly tracked):
  - Diagonal KK mode-sum approximation inherited from Probes 26 & 37; formal uniform analytic
    Rouche certification of omitted keyhole neighborhoods; 2-loop / non-perturbative active-grain
    corrections near mu_MS = exp(-gamma_E/2) Lam_g; matched nonlocal metric-dependent kinetic
    operator for pure-induced photons (4D companions here are local-Maxwell sensitivity proxies);
    chiral zero-mode mass protection; Seam 1 (5D CW slab) & Seam 4 (curved-5D Volovik 4-form) in
    Probe 39; UV completion above Lam_g, microscopic SO(3,1) LC selection, KT-4, and Pillar Q.
"""

from __future__ import annotations

import cmath
import functools
import hashlib
import json
import math
import pathlib
import time
import warnings
from typing import Any, Callable, Dict, Iterable, List, Tuple

import numpy as np
import scipy.integrate as spi
import scipy.linalg as sla
import scipy.optimize as spo
import scipy.special as spsp
import sympy as sp

SCRIPT_PATH = pathlib.Path(__file__).resolve()
RESULTS_DIR = SCRIPT_PATH.parent.parent / "results"
JSON_OUT = RESULTS_DIR / "probe38_3d_stage3_hub_seam23_matter_qed_bv_stability_results.json"
STDOUT_OUT = RESULTS_DIR / "probe38_3d_stage3_hub_seam23_matter_qed_bv_stability_stdout.txt"
PROBE_VERSION = "probe38_v3"

# Pinned Probe 26 (probe26_v5) / Probe 37 Geo-3 slab & NJL constants
P26_HSLAB = 3.2
P26_LDOM = 6.0
P26_NSL = 320
P26_NF = 121
P26_H0 = 2.0
P26_DW = 0.20
P26_MBULK = 2.6
P26_LAM_REF = 4.0
P26_C_PH_REF = -9.12847075521573
P26_C_F1_REF = 3.4961737794652064
P26_GAP_RHS = 8.0  # N_chi * W(v_*^2) = 8 for g_4 = pi^2/2
P37_GA_MAG = 1.5
P37_LQG_GI = 0.2375

# Pinned Probe 29 physical & RG constants
P29_MPL_RED_GEV = 2.435e18
P29_LAM_GRAIN_REF_GEV = math.sqrt(6.0) * math.pi * P29_MPL_RED_GEV
P29_ALPHA_EM_INV_0 = 137.035999084
P29_ALPHA_EM_INV_MZ = 127.951
P29_SIN2_TW_MZ = 0.23122
P29_ALPHA_S_MZ = 0.1180
P29_MZ_GEV = 91.1876
P29_MT_GEV = 172.76
P29_YT_AT_MT = 0.935
P29_RYUTOV_MGAMMA_GEV = 1.0e-27  # 1e-18 eV solar-wind bound in GeV
P29_SM_FERMIONS: Tuple[Tuple[str, float, int, float], ...] = (
    ("e", 0.00051099895, 1, 1.0),
    ("u", 0.300, 3, 2.0 / 3.0),
    ("d", 0.300, 3, 1.0 / 3.0),
    ("mu", 0.1056583755, 1, 1.0),
    ("s", 0.500, 3, 1.0 / 3.0),
    ("c", 1.27, 3, 2.0 / 3.0),
    ("tau", 1.77686, 1, 1.0),
    ("b", 4.18, 3, 1.0 / 3.0),
    ("t", P29_MT_GEV, 3, 2.0 / 3.0),
)
# Standard Model species counts (3 generations)
SM_N_DIRAC_EQUIV = 22.5   # 45 Weyl fermions = 22.5 Dirac equivalents
SM_N_GAUGE = 12           # 1 photon + 3 W/Z + 8 gluons
SM_N_HIGGS_REAL = 4       # 1 complex doublet = 4 real scalars
SM_SUM_Q2_3GEN = 8.0      # 3 * (1 + 3*(4/9) + 3*(1/9)) = 8.0

# Complex-plane BV pole-certificate contour parameters (FULL cut unit disk |z| <= 1.0)
BV_DISK_R = 1.0
BV_DISK_RIN = 4.0e-5      # strictly below lightest Dirac threshold 4*m_{f0}^2 = 8.51e-5
BV_DISK_EPSY = 1.0e-5     # ultra-thin slit half-width (< r_in)
BV_MODE_X_CUT = 50.0      # exp(-50) = 1.93e-22 < float64 eps
BV_STELLE_DISK_R = 0.95
HYB_N12_TEST_R0 = 0.37    # squarely inside true joint longitudinal+transverse corridor [0.3253, 0.4165] at |gI|=3
HYB_N12_TEST_GI = 3.0

# Expected exact architecture identities in P38C
P38C_EXPECTED_VIABLE = frozenset({
    "Arch1A_SmallNchi_QED_CompactU1_22p5f",
    "Arch1B_SmallNchi_HybridSM_N12_3B_CompactU1",
    "Arch2_LargeNchi_PureInduced_Full5DSM",
})
P38C_EXPECTED_TENSION = frozenset({
    "Arch2_SU5_VL_Universal_Full5DSM",
})
P38C_EXPECTED_KILLED = frozenset({
    "Kill_SmallNchi_Full5DSM_12g_FixedG4",
    "Kill_SmallNchi_PureInducedQED_3GenKK",
    "Kill_Bjorken_Finite_gV_Proca",
    "Kill_NearCritical_LightGrain_v0",
})
P38C_ALLOWED_CELLS = frozenset({"PASS", "CONDITIONAL_PASS", "FAIL", "INAPPLICABLE", "UNTESTED_PREEMPTED"})
P38C_ALLOWED_STATUSES = frozenset({
    "VIABLE_HUB_EFT",
    "VIABLE_HUB_CONDITIONAL",
    "TENSION_SCOPED",
    "KILLED_SCOPED",
    "UNRESOLVED_PREEMPTED",
})
HEX_CHARS = frozenset("0123456789abcdef")


# =============================================================================
# SHARED LOW-LEVEL UTILITIES & TYPE/FINITENESS GUARDS
# =============================================================================

def compute_script_sha256(path: pathlib.Path = SCRIPT_PATH) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _is_bool(val: Any) -> bool:
    return isinstance(val, bool)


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


def _close_rel(val: Any, ref: float, rtol: float = 1.0e-9, atol: float = 1.0e-12) -> bool:
    return _is_finite_real(val) and abs(float(val) - ref) <= atol + rtol * abs(ref)


def _has_exact_keys(obj: Any, keys: Iterable[str]) -> bool:
    return type(obj) is dict and set(obj.keys()) == set(keys)


def _check_all_leaves_typed_finite(obj: Any, max_depth: int = 24) -> bool:
    stack: List[Tuple[Any, int]] = [(obj, 0)]
    while stack:
        cur, depth = stack.pop()
        if depth > max_depth:
            return False
        if cur is None:
            return False
        if isinstance(cur, (bool, np.bool_)):
            continue
        if isinstance(cur, (int, float, np.integer, np.floating)):
            if not _is_finite_real(cur):
                return False
            continue
        if isinstance(cur, str):
            if "\x00" in cur:
                return False
            continue
        if type(cur) is list:
            for item in cur:
                stack.append((item, depth + 1))
            continue
        if type(cur) is dict:
            for k, v in cur.items():
                if type(k) is not str:
                    return False
                stack.append((v, depth + 1))
            continue
        return False
    return True


def _schwinger_W(x: float) -> float:
    if x < 0.0:
        raise ValueError(f"_schwinger_W requires x >= 0, got {x!r}")
    if x < 1.0e-14:
        return 1.0
    return float(spsp.expn(2, x))


@functools.lru_cache(maxsize=None)
def _solve_njl_vstar(n_chi: int, gap_rhs: float = P26_GAP_RHS) -> float:
    if n_chi <= gap_rhs:
        raise ValueError(f"N_chi={n_chi} does not condense for gap_rhs={gap_rhs}")
    return float(spo.brentq(lambda v: float(n_chi) * _schwinger_W(v * v) - gap_rhs, 1.0e-6, 4.0, xtol=1.0e-15))


# =============================================================================
# PINNED PROBE 26 GEO-3 OPERATORS & COMPLEX-CAPABLE BV PROPER-TIME KERNELS
# =============================================================================

def _slab_envelope(w: np.ndarray, h_slab: float = P26_HSLAB) -> np.ndarray:
    return 0.5 * (np.tanh((w + 0.5 * h_slab) / 0.12) - np.tanh((w - 0.5 * h_slab) / 0.12))


def _Z_geo3_profile(w: np.ndarray, h_slab: float = P26_HSLAB) -> np.ndarray:
    env = _slab_envelope(w, h_slab=h_slab)
    asym = 1.0 + 0.5 * np.tanh(w / 0.35)
    return 1.0e-3 + (asym - 1.0e-3) * env


def _M_geo3_profile(w: np.ndarray, h0: float = P26_H0, dw: float = P26_DW, m_bulk: float = P26_MBULK) -> np.ndarray:
    return m_bulk * (np.tanh((w + 0.5 * h0) / dw) - np.tanh((w - 0.5 * h0) / dw) - 1.0)


@functools.lru_cache(maxsize=None)
def _solve_geo3_photon_sl() -> Tuple[np.ndarray, np.ndarray]:
    h = P26_LDOM / float(P26_NSL)
    wc = -0.5 * P26_LDOM + (np.arange(P26_NSL, dtype=np.float64) + 0.5) * h
    we = -0.5 * P26_LDOM + np.arange(P26_NSL + 1, dtype=np.float64) * h
    Zc = _Z_geo3_profile(wc)
    Ze = _Z_geo3_profile(we)
    diag = np.zeros(P26_NSL, dtype=np.float64)
    off = np.zeros(P26_NSL - 1, dtype=np.float64)
    inv_h2 = 1.0 / (h * h)
    diag[1:] += Ze[1:-1] * inv_h2
    diag[:-1] += Ze[1:-1] * inv_h2
    off[:] = -Ze[1:-1] * inv_h2
    inv_sq = 1.0 / np.sqrt(Zc)
    H_sym = np.diag(diag * inv_sq * inv_sq) + np.diag(off * inv_sq[:-1] * inv_sq[1:], 1) + np.diag(off * inv_sq[:-1] * inv_sq[1:], -1)
    ev, vecs = sla.eigh(H_sym)
    M2 = np.maximum(ev, 0.0)
    P_slab = np.sum(_slab_envelope(wc)[:, None] * (vecs ** 2), axis=0)
    return M2 / (P26_LAM_REF ** 2), P_slab


@functools.lru_cache(maxsize=None)
def _solve_geo3_fermion_kk() -> Tuple[np.ndarray, np.ndarray]:
    wf = -0.5 * P26_LDOM + (np.arange(P26_NF, dtype=np.float64) + 0.5) * (P26_LDOM / float(P26_NF))
    dw = P26_LDOM / float(P26_NF)
    k_grid = 2.0 * math.pi * np.fft.fftfreq(P26_NF, d=dw)
    F_mat = np.fft.fft(np.eye(P26_NF, dtype=np.complex128), axis=0) / math.sqrt(float(P26_NF))
    Dw = np.real(F_mat.conj().T @ np.diag(1j * k_grid) @ F_mat)
    A_op = Dw + np.diag(_M_geo3_profile(wf))
    ev_L, vec_L = sla.eigh(A_op.T @ A_op)
    ev_R, vec_R = sla.eigh(A_op @ A_op.T)
    if float(np.max(np.abs(ev_L - ev_R))) > 1.0e-8:
        raise RuntimeError("SUSY L/R eigenvalue mismatch in Geo-3 fermion solver")
    m2 = np.maximum(ev_L, 0.0)
    env = _slab_envelope(wf)
    P_slab = 0.5 * (np.sum(env[:, None] * (vec_L ** 2), axis=0) + np.sum(env[:, None] * (vec_R ** 2), axis=0))
    return m2 / (P26_LAM_REF ** 2), P_slab


def _c_expn(n: int, z: Any) -> Any:
    """Complex-capable exponential integral E_n(z) for n in {1, 2, 3} with standard principal branch cut (-inf, 0]."""
    e1 = spsp.exp1(z)
    if n == 1:
        return e1
    ez = np.exp(-z)
    e2 = ez - z * e1
    if n == 2:
        return e2
    if n == 3:
        return 0.5 * (ez - z * e2)
    raise ValueError(f"Unsupported E_n order n={n}")


def _gl_u_nodes(n_pts: int) -> Tuple[np.ndarray, np.ndarray]:
    gx, gw = np.polynomial.legendre.leggauss(n_pts)
    gx = 0.5 * (gx + 1.0)
    gw = 0.5 * gw
    return gx * (1.0 - gx), gw


def _m0_cubic_nodes(n_pts: int) -> Tuple[np.ndarray, np.ndarray]:
    """Cubic substitution u = 0.5 * s^3 (s in [0,1]) with symmetry factor 2x kills log(u) endpoint singularity."""
    gx, gw = np.polynomial.legendre.leggauss(n_pts)
    gs = 0.5 * (gx + 1.0)
    gws = 0.5 * gw
    u_m = 0.5 * (gs ** 3)
    jac = 3.0 * (gs ** 2) * gws
    return u_m * (1.0 - u_m), jac


def _bv_dirac_real(z: float, x0_arr: np.ndarray, n_gl: int = 32) -> np.ndarray:
    u, w = _gl_u_nodes(n_gl)
    a = x0_arr[:, None] + z * u[None, :]
    integ = 2.0 * (spsp.expn(3, a) - spsp.expn(3, x0_arr)[:, None]) + 0.5 * z * spsp.expn(2, a)
    return (integ @ w) / (32.0 * (math.pi ** 2))


def _bv_proca_real(z: float, x0_arr: np.ndarray, n_gl: int = 32) -> np.ndarray:
    u, w = _gl_u_nodes(n_gl)
    a = x0_arr[:, None] + z * u[None, :]
    integ = (
        1.5 * (spsp.expn(3, a) - spsp.expn(3, x0_arr)[:, None])
        + z * spsp.expn(2, a)
        + 0.25 * (z * z) * spsp.expn(1, a)
        - 0.5 * z * spsp.expn(2, x0_arr)[:, None]
    )
    return -(integ @ w) / (32.0 * (math.pi ** 2))


def _bv_maxwell_real(z: float, n_pts: int = 48) -> float:
    if z < 0.0:
        raise ValueError(f"_bv_maxwell_real requires z >= 0, got {z!r}")
    if z == 0.0:
        return 0.0
    uu, jac = _m0_cubic_nodes(n_pts)
    a = z * uu
    integ = (spsp.expn(3, a) - 0.5) + z * spsp.expn(2, a) + 0.25 * (z * z) * spsp.expn(1, a) - 0.5 * z
    return float(-np.dot(integ, jac) / (32.0 * (math.pi ** 2)))


def _bv_real_scalar_real(z: float, x0_arr: np.ndarray, conformal: bool = False, n_gl: int = 32) -> np.ndarray:
    u, w = _gl_u_nodes(n_gl)
    a = x0_arr[:, None] + z * u[None, :]
    base = -0.5 * ((spsp.expn(3, a) - spsp.expn(3, x0_arr)[:, None]) @ w) / (32.0 * (math.pi ** 2))
    if conformal:
        return base - (spsp.expn(2, x0_arr) * z) / (384.0 * (math.pi ** 2))
    return base


def _bv_real_scalar_m0_complex(z_arr: np.ndarray, conformal: bool = False, n_pts: int = 48) -> np.ndarray:
    uu, jac = _m0_cubic_nodes(n_pts)
    a = z_arr[:, None] * uu[None, :]
    base = -0.5 * ((_c_expn(3, a) - 0.5) @ jac) / (32.0 * (math.pi ** 2))
    if conformal:
        return base - z_arr / (384.0 * (math.pi ** 2))
    return base


@functools.lru_cache(maxsize=16)
def _gl01_nodes(n_gl: int) -> Tuple[np.ndarray, np.ndarray]:
    t, w = np.polynomial.legendre.leggauss(n_gl)
    return 0.5 * (t + 1.0), 0.5 * w


def _bv_dirac_complex_sum(z_arr: np.ndarray, x0_arr: np.ndarray, weights: np.ndarray, n_gl: int = 32) -> np.ndarray:
    """Complex Dirac BV sum with cubic branch-point splitting whenever -Re(z) > 4*x0 near the cut."""
    t01, w01 = _gl01_nodes(n_gl)
    u_def = 0.5 * t01
    uu_def = u_def * (1.0 - u_def)
    wt_def = w01  # 2 * 0.5 * w01 for symmetry [0, 0.5] -> [0, 1]
    e3_0 = spsp.expn(3, x0_arr)
    out = np.zeros(len(z_arr), dtype=np.complex128)
    s_cub = t01 ** 3
    j_cub = 3.0 * (t01 ** 2) * w01
    for k, zk in enumerate(z_arr):
        s_re = -float(zk.real)
        near_cut = abs(float(zk.imag)) < 0.05
        if near_cut:
            cross_idx = np.nonzero(4.0 * x0_arr < s_re - 1.0e-12)[0]
            plain_idx = np.nonzero(4.0 * x0_arr >= s_re - 1.0e-12)[0]
        else:
            cross_idx = np.empty(0, dtype=np.int64)
            plain_idx = np.arange(len(x0_arr), dtype=np.int64)
        acc = 0.0 + 0.0j
        if len(plain_idx) > 0:
            xp = x0_arr[plain_idx]
            a = xp[:, None] + zk * uu_def[None, :]
            integ = 2.0 * (_c_expn(3, a) - e3_0[plain_idx, None]) + 0.5 * zk * _c_expn(2, a)
            acc += np.dot(weights[plain_idx], integ @ wt_def)
        for j in cross_idx:
            x0 = float(x0_arr[j])
            ustar = 0.5 * (1.0 - math.sqrt(max(0.0, 1.0 - 4.0 * x0 / s_re)))
            u1 = ustar * (1.0 - s_cub)
            u2 = ustar + (0.5 - ustar) * s_cub
            u_all = np.concatenate([u1, u2])
            wt_all = 2.0 * np.concatenate([ustar * j_cub, (0.5 - ustar) * j_cub])
            a = x0 + zk * (u_all * (1.0 - u_all))
            integ = 2.0 * (_c_expn(3, a) - float(e3_0[j])) + 0.5 * zk * _c_expn(2, a)
            acc += float(weights[j]) * np.dot(integ, wt_all)
        out[k] = acc / (32.0 * (math.pi ** 2))
    return out


def _bv_proca_complex_sum(z_arr: np.ndarray, x0_arr: np.ndarray, weights: np.ndarray, n_gl: int = 32) -> np.ndarray:
    """Complex Proca BV sum with cubic branch-point splitting whenever -Re(z) > 4*x0 near the cut."""
    t01, w01 = _gl01_nodes(n_gl)
    u_def = 0.5 * t01
    uu_def = u_def * (1.0 - u_def)
    wt_def = w01
    e3_0 = spsp.expn(3, x0_arr)
    e2_0 = spsp.expn(2, x0_arr)
    out = np.zeros(len(z_arr), dtype=np.complex128)
    s_cub = t01 ** 3
    j_cub = 3.0 * (t01 ** 2) * w01
    for k, zk in enumerate(z_arr):
        s_re = -float(zk.real)
        near_cut = abs(float(zk.imag)) < 0.05
        if near_cut:
            cross_idx = np.nonzero(4.0 * x0_arr < s_re - 1.0e-12)[0]
            plain_idx = np.nonzero(4.0 * x0_arr >= s_re - 1.0e-12)[0]
        else:
            cross_idx = np.empty(0, dtype=np.int64)
            plain_idx = np.arange(len(x0_arr), dtype=np.int64)
        acc = 0.0 + 0.0j
        if len(plain_idx) > 0:
            xp = x0_arr[plain_idx]
            a = xp[:, None] + zk * uu_def[None, :]
            integ = (
                1.5 * (_c_expn(3, a) - e3_0[plain_idx, None])
                + zk * _c_expn(2, a)
                + 0.25 * (zk * zk) * _c_expn(1, a)
                - 0.5 * zk * e2_0[plain_idx, None]
            )
            acc += np.dot(weights[plain_idx], integ @ wt_def)
        for j in cross_idx:
            x0 = float(x0_arr[j])
            ustar = 0.5 * (1.0 - math.sqrt(max(0.0, 1.0 - 4.0 * x0 / s_re)))
            u1 = ustar * (1.0 - s_cub)
            u2 = ustar + (0.5 - ustar) * s_cub
            u_all = np.concatenate([u1, u2])
            wt_all = 2.0 * np.concatenate([ustar * j_cub, (0.5 - ustar) * j_cub])
            a = x0 + zk * (u_all * (1.0 - u_all))
            integ = (
                1.5 * (_c_expn(3, a) - float(e3_0[j]))
                + zk * _c_expn(2, a)
                + 0.25 * (zk * zk) * _c_expn(1, a)
                - 0.5 * zk * float(e2_0[j])
            )
            acc += float(weights[j]) * np.dot(integ, wt_all)
        out[k] = -acc / (32.0 * (math.pi ** 2))
    return out


def _bv_maxwell_complex_arr(z_arr: np.ndarray, n_pts: int = 48) -> np.ndarray:
    uu, jac = _m0_cubic_nodes(n_pts)
    a = z_arr[:, None] * uu[None, :]
    z = z_arr[:, None]
    integ = (_c_expn(3, a) - 0.5) + z * _c_expn(2, a) + 0.25 * (z * z) * _c_expn(1, a) - 0.5 * z
    return -(integ @ jac) / (32.0 * (math.pi ** 2))


def _build_cut_disk_contour(
    r_out: float = BV_DISK_R,
    r_in: float = BV_DISK_RIN,
    eps_y: float = BV_DISK_EPSY,
    mult: int = 1,
) -> Tuple[np.ndarray, slice, slice]:
    """Closed CCW keyhole contour around FULL cut unit disk |z|<=r_out excluding |z|<=r_in and thin slit."""
    th_R = math.asin(eps_y / r_out)
    th_r = math.asin(eps_y / r_in)
    x_R = -math.sqrt(r_out * r_out - eps_y * eps_y)
    x_r = -math.sqrt(r_in * r_in - eps_y * eps_y)
    n_out = 480 * mult
    n_slit = 200 * mult
    n_in = 80 * mult
    outer = r_out * np.exp(1j * np.linspace(-(math.pi - th_R), (math.pi - th_R), n_out, endpoint=False))
    # Include outer corner x_R exactly (endpoint=True, dropping only the single shared end node per lip)
    t_slit = np.geomspace(abs(x_r), abs(x_R), n_slit + 1, endpoint=True)
    upper = -t_slit[:0:-1] + 1j * eps_y
    inner = r_in * np.exp(1j * np.linspace((math.pi - th_r), -(math.pi - th_r), n_in, endpoint=False))
    lower = -t_slit[:-1] - 1j * eps_y
    pts = np.concatenate([outer, upper, inner, lower])
    sl_up = slice(n_out, n_out + n_slit)
    sl_core = slice(n_out + n_slit, n_out + n_slit + n_in)
    return np.append(pts, pts[0]), sl_up, sl_core


def _winding_diagnostic(
    h_vals: np.ndarray,
    sl_up: slice | None = None,
    sl_core: slice | None = None,
    h0_slope: float | None = None,
) -> Dict[str, float]:
    """Cauchy argument-principle winding certificate on desingularized H(z) = Gamma(z)/z."""
    dphi = np.angle(h_vals[1:] / h_vals[:-1])
    abs_h = np.abs(h_vals)
    seg_rouche = float(np.max(np.abs(h_vals[1:] - h_vals[:-1]) / np.minimum(abs_h[1:], abs_h[:-1])))
    out: Dict[str, float] = {
        "winding_number": float(np.sum(dphi) / (2.0 * math.pi)),
        "min_abs_H_on_contour": float(np.min(abs_h)),
        "max_step_dphi_rad": float(np.max(np.abs(dphi))),
        "max_seg_rouche_ratio": seg_rouche,
    }
    if sl_up is not None and sl_core is not None and h0_slope is not None:
        out["core_max_rel_dev"] = float(np.max(np.abs(h_vals[sl_core] - h0_slope)) / abs(h0_slope))
        out["upper_slit_max_imag"] = float(np.max(np.imag(h_vals[sl_up])))
    return out


def _pi_AL_grain(z: float, n_chi: int, v_star: float) -> Tuple[float, float]:
    w = v_star * v_star
    pref = float(n_chi) * (P37_GA_MAG ** 2) / (2.0 * (math.pi ** 2))
    val, err = spi.quad(lambda x: float(spsp.exp1(w + x * (1.0 - x) * z)), 0.0, 1.0, epsabs=1.0e-13, epsrel=1.0e-12)
    return float(pref * w * val), float(pref * w * err)


def _pi_AT_grain(z: float, n_chi: int, v_star: float) -> Tuple[float, float]:
    """Probe 37 exact transverse axial-torsion polarization Pi_AT(z) for massive Dirac grains."""
    w = v_star * v_star
    pref = float(n_chi) * (P37_GA_MAG ** 2) / (2.0 * (math.pi ** 2))
    val, err = spi.quad(
        lambda x: float((x * (1.0 - x) * z + w) * spsp.exp1(w + x * (1.0 - x) * z)),
        0.0, 1.0, epsabs=1.0e-13, epsrel=1.0e-12,
    )
    return float(pref * val), float(pref * err)


def _pi_AT_grain_threshold(n_chi: int, v_star: float) -> Tuple[float, float]:
    """Exact pair-threshold limit Pi_AT(-4*v_*^2) via t = |2u - 1|: (N*gA^2*w/(2 pi^2)) int_0^1 t^2 E_1(w t^2) dt."""
    w = v_star * v_star
    pref = float(n_chi) * (P37_GA_MAG ** 2) * w / (2.0 * (math.pi ** 2))
    val, err = spi.quad(lambda t: float((t * t) * spsp.exp1(w * t * t)), 0.0, 1.0, epsabs=1.0e-14, epsrel=1.0e-13)
    return float(pref * val), float(pref * err)


def _dv_inv_bjorken_threshold(n_chi: int, v_star: float) -> Tuple[float, float]:
    """Exact threshold-limit nonlocal Bjorken D_V^-1(-4*v_*^2) = 1 - 4*w*Pi_VT(-4*w) via t = |2u - 1|."""
    w = v_star * v_star
    val, _ = spi.quad(lambda t: float((1.0 - t * t) * spsp.exp1(w * t * t)), 0.0, 1.0, epsabs=1.0e-14, epsrel=1.0e-13)
    pi_thr = float(n_chi) * val / (8.0 * (math.pi ** 2))
    return float(1.0 - 4.0 * w * pi_thr), float(pi_thr)


# =============================================================================
# PINNED PROBE 29 2-LOOP QED & MACHACEK-VAUGHN SM EW RG SOLVERS
# =============================================================================

@functools.lru_cache(maxsize=256)
def _run_qed_2loop_rg(mu_end: float, rtol: float = 1.0e-13) -> float:
    thresholds = sorted(set([m for _, m, _, _ in P29_SM_FERMIONS if m < mu_end] + [mu_end]))
    inv_a = P29_ALPHA_EM_INV_0
    for i in range(len(thresholds) - 1):
        m_lo, m_hi = thresholds[i], thresholds[i + 1]
        if m_hi <= m_lo:
            continue
        s2 = sum(nc * (q ** 2) for _, m, nc, q in P29_SM_FERMIONS if m <= m_lo + 1.0e-12)
        s4 = sum(nc * (q ** 4) for _, m, nc, q in P29_SM_FERMIONS if m <= m_lo + 1.0e-12)
        c1 = 2.0 * s2 / (3.0 * math.pi)
        c2 = s4 / (2.0 * (math.pi ** 2))
        sol = spi.solve_ivp(
            lambda _t, y: [-c1 - c2 / y[0]],
            [math.log(m_lo), math.log(m_hi)],
            [inv_a],
            method="DOP853",
            rtol=rtol,
            atol=1.0e-15,
        )
        if not sol.success:
            raise RuntimeError(f"QED 2-loop RG failed on [{m_lo}, {m_hi}]")
        inv_a = float(sol.y[0, -1])
    return float(inv_a)


def _sm_ew_rhs(_t: float, y: np.ndarray) -> List[float]:
    g1, g2, g3, yt = float(y[0]), float(y[1]), float(y[2]), float(y[3])
    gs = (g1, g2, g3)
    b1 = (4.1, -19.0 / 6.0, -7.0)
    b2 = (
        (199.0 / 50.0, 27.0 / 10.0, 44.0 / 5.0),
        (9.0 / 10.0, 35.0 / 6.0, 12.0),
        (11.0 / 10.0, 9.0 / 2.0, -26.0),
    )
    c_top = (17.0 / 10.0, 1.5, 2.0)
    k16 = 1.0 / (16.0 * (math.pi ** 2))
    dg: List[float] = []
    for i in range(3):
        s_ij = b2[i][0] * (g1 ** 2) + b2[i][1] * (g2 ** 2) + b2[i][2] * (g3 ** 2)
        dg.append(b1[i] * (gs[i] ** 3) * k16 + (gs[i] ** 3) * (k16 ** 2) * (s_ij - c_top[i] * (yt ** 2)))
    dyt = yt * k16 * (4.5 * (yt ** 2) - 8.0 * (g3 ** 2) - 2.25 * (g2 ** 2) - 0.85 * (g1 ** 2))
    return [dg[0], dg[1], dg[2], dyt]


@functools.lru_cache(maxsize=None)
def _match_sm_yt_at_mz() -> float:
    inv_a2_0 = P29_ALPHA_EM_INV_MZ * P29_SIN2_TW_MZ
    inv_a1_0 = 0.6 * P29_ALPHA_EM_INV_MZ * (1.0 - P29_SIN2_TW_MZ)
    g1_0 = math.sqrt(4.0 * math.pi / inv_a1_0)
    g2_0 = math.sqrt(4.0 * math.pi / inv_a2_0)
    g3_0 = math.sqrt(4.0 * math.pi * P29_ALPHA_S_MZ)

    def _err(yt_mz: float) -> float:
        sol = spi.solve_ivp(
            _sm_ew_rhs, [math.log(P29_MZ_GEV), math.log(P29_MT_GEV)],
            [g1_0, g2_0, g3_0, yt_mz], method="DOP853", rtol=1.0e-13, atol=1.0e-15,
        )
        return float(sol.y[3, -1]) - P29_YT_AT_MT

    return float(spo.brentq(_err, 0.90, 1.05, xtol=1.0e-14))


@functools.lru_cache(maxsize=256)
def _run_sm_2loop_rg(mu_end: float, yt_mz: float, rtol: float = 1.0e-13) -> Tuple[float, float, float, float]:
    inv_a2_0 = P29_ALPHA_EM_INV_MZ * P29_SIN2_TW_MZ
    inv_a1_0 = 0.6 * P29_ALPHA_EM_INV_MZ * (1.0 - P29_SIN2_TW_MZ)
    y0 = [
        math.sqrt(4.0 * math.pi / inv_a1_0),
        math.sqrt(4.0 * math.pi / inv_a2_0),
        math.sqrt(4.0 * math.pi * P29_ALPHA_S_MZ),
        yt_mz,
    ]
    sol = spi.solve_ivp(_sm_ew_rhs, [math.log(P29_MZ_GEV), math.log(mu_end)], y0, method="DOP853", rtol=rtol, atol=1.0e-15)
    if not sol.success:
        raise RuntimeError(f"SM 2-loop RG failed to {mu_end}")
    g1, g2, g3 = float(sol.y[0, -1]), float(sol.y[1, -1]), float(sol.y[2, -1])
    ia1 = 4.0 * math.pi / (g1 * g1)
    ia2 = 4.0 * math.pi / (g2 * g2)
    ia3 = 4.0 * math.pi / (g3 * g3)
    return ia1, ia2, ia3, (5.0 / 3.0) * ia1 + ia2


# =============================================================================
# MODULE P38A: SEAM 3 — COMPLEX-PLANE BV POLE CERTIFICATES & SM SPECTRUM
# =============================================================================

def _p38a_sympy_proofs() -> Dict[str, bool]:
    u, beta, s_s, x0, z, kap = sp.symbols("u beta s_s x0 z kap", positive=True)
    x_u = sp.Symbol("x_u", real=True)
    # 1. Minimal & conformal real-scalar BV proper-time kernel vs S^4 Einstein (+1, 0), Weyl (-1/6 Dirac), & Han-Willenbrock
    # Gamma_min(z) = -(1/(64 pi^2)) int_0^1 (E_3(x0 + u(1-u)z) - E_3(x0)) du
    # Expand in z: E_3' = -E_2, E_3'' = +E_1
    E1_0, E2_0 = sp.symbols("E1_0 E2_0", positive=True)
    c2_min = -sp.Rational(1, 64) / (sp.pi ** 2) * sp.integrate(-E2_0 * x_u * (1 - x_u), (x_u, 0, 1))
    c4_min = -sp.Rational(1, 64) / (sp.pi ** 2) * sp.Rational(1, 2) * sp.integrate(E1_0 * (x_u * (1 - x_u)) ** 2, (x_u, 0, 1))
    c2_dirac = sp.Rational(2, 384) * E2_0 / (sp.pi ** 2)
    c4_dirac = -E1_0 / (640 * sp.pi ** 2)
    sc_einstein_exact = bool(sp.simplify(c2_min - E2_0 / (384 * sp.pi ** 2)) == 0)
    sc_weyl_ratio_exact = bool(sp.simplify(c4_min / c4_dirac - sp.Rational(1, 6)) == 0)
    c2_conf = sp.simplify(c2_min - E2_0 / (384 * sp.pi ** 2))
    sc_conf_zero_exact = bool(c2_conf == 0)

    # Identical-scalar Han-Willenbrock spectral density: Im[E_3(x0 - u(1-u)q^2 - i0)] = +pi/2 * (u(1-u)q^2 - x0)^2
    spec_int = sp.integrate((x_u * (1 - x_u) - (1 - beta ** 2) / 4) ** 2, (x_u, (1 - beta) / 2, (1 + beta) / 2))
    rho2_sc_bv = sp.simplify(spec_int / (128 * sp.pi ** 2))
    rho2_sc_hw = beta ** 5 / (3840 * sp.pi ** 2)
    sc_hw_exact = bool(sp.simplify(rho2_sc_bv - rho2_sc_hw) == 0)

    # 2. Model-independent 3B double-regulator corridor criterion:
    # BV floor: M0^2 / 4 > -G_bv => M0^2 > -4 G_bv; Axial cap: 6 M0^2 (1 + gI^-2) < Pi_L => M0^2 < Pi_L / (6*(1+gI^-2))
    # Existence of any finite gI requires Pi_L / 6 > -4 G_bv <=> Pi_L > -24 G_bv
    M02, G_bv, Pi_L, gI = sp.symbols("M02 G_bv Pi_L gI", positive=True)
    m0_min = 4 * G_bv  # here G_bv represents -Gamma_BV_pure(1) > 0
    m0_max_inf = Pi_L / 6
    corridor_diff = sp.simplify(6 * (m0_max_inf - m0_min))
    corridor_24_exact = bool(sp.simplify(corridor_diff - (Pi_L - 24 * G_bv)) == 0)

    # 3. Exact proper-time rescaling identity for composite photon cutoff s >= 1/kap^2:
    # Under t = kap^2 s (s = t/kap^2, ds = dt/kap^2), each dim-4 TT integral scales as kap^4:
    #   Gamma_ph(z; kap) = kap^4 * Gamma_ph(z/kap^2; x_ph/kap^2) -> O(z) Einstein slope scales as kap^2!
    t_s = sp.Symbol("t_s", positive=True)
    res_3 = sp.simplify((sp.exp(-s_s * (x0 + u * z)) / (s_s ** 3)).subs(s_s, t_s / (kap ** 2)) * (1 / (kap ** 2))
                        - (kap ** 4) * (sp.exp(-t_s * (x0 / (kap ** 2) + u * (z / (kap ** 2)))) / (t_s ** 3)))
    res_2 = sp.simplify((z * sp.exp(-s_s * (x0 + u * z)) / (s_s ** 2)).subs(s_s, t_s / (kap ** 2)) * (1 / (kap ** 2))
                        - (kap ** 4) * (z / (kap ** 2)) * (sp.exp(-t_s * (x0 / (kap ** 2) + u * (z / (kap ** 2)))) / (t_s ** 2)))
    res_1 = sp.simplify(((z ** 2) * sp.exp(-s_s * (x0 + u * z)) / s_s).subs(s_s, t_s / (kap ** 2)) * (1 / (kap ** 2))
                        - (kap ** 4) * ((z / (kap ** 2)) ** 2) * (sp.exp(-t_s * (x0 / (kap ** 2) + u * (z / (kap ** 2)))) / t_s))
    comp_rescale_exact = bool(res_3 == 0 and res_2 == 0 and res_1 == 0)

    # 4. 4D-only SM zero-mode induced-gravity balance: 12*(-4) + 22.5*(+2) + 4*(+1 or 0)
    sm_4d_min = sp.Rational(12) * (-4) + sp.Rational(45, 2) * 2 + 4 * 1
    sm_4d_conf = sp.Rational(12) * (-4) + sp.Rational(45, 2) * 2 + 4 * 0
    sm_4d_exact = bool(sm_4d_min == 1 and sm_4d_conf == -3)

    return {
        "real_scalar_bv_einstein_and_weyl_exact": bool(sc_einstein_exact and sc_weyl_ratio_exact and sc_conf_zero_exact),
        "real_scalar_bv_matches_han_willenbrock_exact": sc_hw_exact,
        "corridor_24_criterion_exact": corridor_24_exact,
        "composite_cutoff_rescaling_exact": comp_rescale_exact,
        "sm_4d_zero_mode_induced_gravity_exact": sm_4d_exact,
    }


def _run_p38a() -> Dict[str, Any]:
    sym = _p38a_sympy_proofs()
    x_ph, P_ph = _solve_geo3_photon_sl()
    x_f, P_f = _solve_geo3_fermion_kk()

    c_ph = float(-4.0 * P_ph[0] - 3.0 * np.sum(P_ph[1:] * spsp.expn(2, x_ph[1:])))
    c_f1 = float(2.0 * np.sum(P_f * spsp.expn(2, x_f)))
    mirror_err = float(max(abs(c_ph - P26_C_PH_REF) / abs(P26_C_PH_REF), abs(c_f1 - P26_C_F1_REF) / abs(P26_C_F1_REF)))

    v9 = _solve_njl_vstar(9)
    v12 = _solve_njl_vstar(12)
    pi_AL_9, pi_AL_9_err = _pi_AL_grain(1.0, 9, v9)
    pi_AL_12, pi_AL_12_err = _pi_AL_grain(1.0, 12, v12)
    pi_AT_9_399, pi_AT_9_399_err = _pi_AT_grain(-3.99 * v9 * v9, 9, v9)
    pi_AT_12_399, pi_AT_12_399_err = _pi_AT_grain(-3.99 * v12 * v12, 12, v12)
    pi_AT_9_thr, pi_AT_9_thr_err = _pi_AT_grain_threshold(9, v9)
    pi_AT_12_thr, pi_AT_12_thr_err = _pi_AT_grain_threshold(12, v12)

    # Exact real-axis z=1 components + explicit quadrature-order convergence checks (32 vs 64 GL; 48 vs 96 cubic m0)
    g_m0_1 = _bv_maxwell_real(1.0, 48)
    g_m0_1_fine = _bv_maxwell_real(1.0, 96)
    g_ph_kk_1 = float(np.sum(P_ph[1:] * _bv_proca_real(1.0, x_ph[1:], 32)))
    g_ph_kk_1_fine = float(np.sum(P_ph[1:] * _bv_proca_real(1.0, x_ph[1:], 64)))
    g_f1_1 = float(np.sum(P_f * _bv_dirac_real(1.0, x_f, 64)))
    g_f1_1_fine = float(np.sum(P_f * _bv_dirac_real(1.0, x_f, 128)))
    g_gr9_per = float(_bv_dirac_real(1.0, np.array([v9 * v9]), 32)[0])
    g_gr9_per_fine = float(_bv_dirac_real(1.0, np.array([v9 * v9]), 64)[0])
    g_gr12_per = float(_bv_dirac_real(1.0, np.array([v12 * v12]), 32)[0])
    g_gr12_per_fine = float(_bv_dirac_real(1.0, np.array([v12 * v12]), 64)[0])
    g_sc_min_1 = float(_bv_real_scalar_real(1.0, np.array([1.0e-12]), conformal=False, n_gl=48)[0])
    g_sc_conf_1 = float(_bv_real_scalar_real(1.0, np.array([1.0e-12]), conformal=True, n_gl=48)[0])

    g_ph_5d_1 = float(P_ph[0] * g_m0_1 + g_ph_kk_1)
    g_gr9_1 = 9.0 * g_gr9_per
    g_gr12_1 = 12.0 * g_gr12_per

    # Complex-plane FULL cut unit disk |z| <= 1.0 (keyhole r_in = 4e-5 < 4*m_{f0}^2 = 8.51e-5, slit eps_y = 1e-5)
    idx_pk = np.arange(1, len(x_ph))[x_ph[1:] < BV_MODE_X_CUT]
    idx_f = np.arange(len(x_f))[x_f < BV_MODE_X_CUT]
    tail_min_x = float(min(np.min(x_ph[1:][x_ph[1:] >= BV_MODE_X_CUT]), np.min(x_f[x_f >= BV_MODE_X_CUT])))
    tail_exp_bound = float(math.exp(-tail_min_x))

    # Near-cut quadrature convergence directly on the slit (z = -0.001, -0.5, -0.99 + i*eps_y)
    z_near_cut = np.array([-0.001 + 1j * BV_DISK_EPSY, -0.5 + 1j * BV_DISK_EPSY, -0.99 + 1j * BV_DISK_EPSY])
    nc_pk_32 = _bv_proca_complex_sum(z_near_cut, x_ph[idx_pk], P_ph[idx_pk], 32) / z_near_cut
    nc_pk_64 = _bv_proca_complex_sum(z_near_cut, x_ph[idx_pk], P_ph[idx_pk], 64) / z_near_cut
    nc_f_32 = _bv_dirac_complex_sum(z_near_cut, x_f[idx_f], P_f[idx_f], 32) / z_near_cut
    nc_f_64 = _bv_dirac_complex_sum(z_near_cut, x_f[idx_f], P_f[idx_f], 64) / z_near_cut
    nc_m0_48 = _bv_maxwell_complex_arr(z_near_cut, 48) / z_near_cut
    nc_m0_96 = _bv_maxwell_complex_arr(z_near_cut, 96) / z_near_cut
    near_cut_max_diff = float(max(
        float(np.max(np.abs(nc_pk_32 - nc_pk_64))),
        float(np.max(np.abs(nc_f_32 - nc_f_64))),
        float(np.max(np.abs(nc_m0_48 - nc_m0_96))),
    ))

    bv_quad_conv = {
        "m0_48_vs_96_abs_diff": float(abs(g_m0_1 - g_m0_1_fine)),
        "proca_kk_32_vs_64_abs_diff": float(abs(g_ph_kk_1 - g_ph_kk_1_fine)),
        "dirac_kk_64_vs_128_abs_diff": float(abs(g_f1_1 - g_f1_1_fine)),
        "grain_n9_32_vs_64_abs_diff": float(abs(9.0 * (g_gr9_per - g_gr9_per_fine))),
        "grain_n12_32_vs_64_abs_diff": float(abs(12.0 * (g_gr12_per - g_gr12_per_fine))),
        "near_cut_slit_32_vs_64_max_abs_diff": near_cut_max_diff,
        "max_quad_conv_abs_diff": float(max(
            abs(g_m0_1 - g_m0_1_fine),
            abs(g_ph_kk_1 - g_ph_kk_1_fine),
            abs(g_f1_1 - g_f1_1_fine),
            abs(9.0 * (g_gr9_per - g_gr9_per_fine)),
            abs(12.0 * (g_gr12_per - g_gr12_per_fine)),
            near_cut_max_diff,
        )),
    }

    pts, sl_up, sl_core = _build_cut_disk_contour(BV_DISK_R, BV_DISK_RIN, BV_DISK_EPSY, mult=1)
    # Desingularized H(z) = Gamma(z) / z (graviton zero at z=0 factored out exactly!)
    H_m0 = _bv_maxwell_complex_arr(pts, 48) / pts
    H_ph5 = (P_ph[0] * _bv_maxwell_complex_arr(pts, 48) + _bv_proca_complex_sum(pts, x_ph[idx_pk], P_ph[idx_pk], 32)) / pts
    H_f5 = _bv_dirac_complex_sum(pts, x_f[idx_f], P_f[idx_f], 32) / pts
    H_gr9_1 = _bv_dirac_complex_sum(pts, np.array([v9 * v9]), np.array([1.0]), 32) / pts
    H_gr12_1 = _bv_dirac_complex_sum(pts, np.array([v12 * v12]), np.array([1.0]), 32) / pts
    H_sc_min = _bv_real_scalar_m0_complex(pts, conformal=False, n_pts=48) / pts

    # 1. Certify Probe 37 Baseline (MUST-FAIL) vs Probe 37 Joint 3B (r0=0.40) + Bare Stelle C^2 (MUST-FAIL)
    C_base = 16.0 + c_ph + c_f1
    slope_base = C_base / (384.0 * (math.pi ** 2))
    p37_base_n9_wind = _winding_diagnostic(H_ph5 + H_f5 + 9.0 * H_gr9_1, sl_up, sl_core, slope_base)
    p37_base_n12_wind = _winding_diagnostic(H_ph5 + H_f5 + 12.0 * H_gr12_1, sl_up, sl_core, slope_base)
    p37_j3b_n9_wind = _winding_diagnostic(H_ph5 + H_f5 + 9.0 * H_gr9_1 + 0.40 * slope_base, sl_up, sl_core, 1.40 * slope_base)
    p37_j3b_n12_wind = _winding_diagnostic(H_ph5 + H_f5 + 12.0 * H_gr12_1 + 0.40 * slope_base, sl_up, sl_core, 1.40 * slope_base)

    # Bare Stelle C^2 control on uncut circle |z| = 0.95: H(z) = slope + alpha_W * z counts 1 ghost at z=-0.91815;
    # full Gamma(z) = z * H(z) counts 2 zeros (graviton at 0 + ghost at -0.91815)
    alpha_W_n12 = 12.0 * float(spsp.exp1(v12 * v12)) / (640.0 * (math.pi ** 2))
    c_pts = BV_STELLE_DISK_R * np.exp(1j * np.linspace(0.0, 2.0 * math.pi, 721))
    stelle_H_wind = _winding_diagnostic(slope_base + alpha_W_n12 * c_pts)
    stelle_G_wind = _winding_diagnostic(slope_base * c_pts + alpha_W_n12 * (c_pts ** 2))

    # 2. QED-only multi-flavor threshold (1x 5D ph + Nf x 5D f + grain, r0=0)
    nf_min_n9 = float(-(g_ph_5d_1 + g_gr9_1) / g_f1_1)
    nf_min_n12 = float(-(g_ph_5d_1 + g_gr12_1) / g_f1_1)
    C_qed_smf = 16.0 + c_ph + SM_N_DIRAC_EQUIV * c_f1
    slope_qed_smf = C_qed_smf / (384.0 * (math.pi ** 2))
    lam_over_mpl_qed_smf = float(math.sqrt(96.0 * (math.pi ** 2) / C_qed_smf))
    bv1_qed_smf_n9 = float(g_ph_5d_1 + SM_N_DIRAC_EQUIV * g_f1_1 + g_gr9_1)
    bv1_qed_smf_n12 = float(g_ph_5d_1 + SM_N_DIRAC_EQUIV * g_f1_1 + g_gr12_1)
    qed_smf_n9_wind = _winding_diagnostic(H_ph5 + SM_N_DIRAC_EQUIV * H_f5 + 9.0 * H_gr9_1, sl_up, sl_core, slope_qed_smf)
    qed_smf_n12_wind = _winding_diagnostic(H_ph5 + SM_N_DIRAC_EQUIV * H_f5 + 12.0 * H_gr12_1, sl_up, sl_core, slope_qed_smf)

    # 3. Composite photon UV softening ratio kappa_gamma = Lam_gamma / Lam_g (N_f=1, r0=0)
    # Exact dim-4 rescaling proven in SymPy: Gamma_ph(z; kap) = kap^4 * Gamma_ph(z/kap^2; x_ph/kap^2)
    def _g_ph_comp_z1(kap: float) -> float:
        zs = 1.0 / (kap * kap)
        g0 = P_ph[0] * _bv_maxwell_real(zs, 48)
        gk = float(np.sum(P_ph[1:] * _bv_proca_real(zs, x_ph[1:] / (kap * kap), 32)))
        return float((kap ** 4) * (g0 + gk))

    kap_max_n9 = float(spo.brentq(lambda k: _g_ph_comp_z1(k) + g_f1_1 + g_gr9_1, 0.1, 1.0, xtol=1.0e-12))
    kap_max_n12 = float(spo.brentq(lambda k: _g_ph_comp_z1(k) + g_f1_1 + g_gr12_1, 0.1, 1.0, xtol=1.0e-12))
    kap_test = 0.70
    zs_pts = pts / (kap_test * kap_test)
    idx_pk_comp = np.arange(1, len(x_ph))[(x_ph[1:] / (kap_test * kap_test)) < BV_MODE_X_CUT]
    H_ph_comp = (kap_test ** 4) * (
        P_ph[0] * _bv_maxwell_complex_arr(zs_pts, 48)
        + _bv_proca_complex_sum(zs_pts, x_ph[idx_pk_comp] / (kap_test * kap_test), P_ph[idx_pk_comp], 32)
    ) / pts
    c_ph_comp_kap = float((kap_test ** 2) * (-4.0 * P_ph[0] - 3.0 * np.sum(P_ph[1:] * spsp.expn(2, x_ph[1:] / (kap_test * kap_test)))))
    C_comp_kap = float(16.0 + c_ph_comp_kap + c_f1)
    slope_comp_kap = C_comp_kap / (384.0 * (math.pi ** 2))
    comp_n9_wind = _winding_diagnostic(H_ph_comp + H_f5 + 9.0 * H_gr9_1, sl_up, sl_core, slope_comp_kap)

    # 4. FULL 5D SM KILL-WALL + EXPLICIT SENSITIVITY BRANCHES (fixed g4 = pi^2/2)
    C_full5d_sm_confH = float(16.0 + SM_N_GAUGE * c_ph + SM_N_DIRAC_EQUIV * c_f1)
    C_full5d_sm_minH = float(C_full5d_sm_confH + SM_N_HIGGS_REAL * 1.0)
    bv1_full5d_sm_n9_confH = float(SM_N_GAUGE * g_ph_5d_1 + SM_N_DIRAC_EQUIV * g_f1_1 + SM_N_HIGGS_REAL * g_sc_conf_1 + g_gr9_1)
    bv1_full5d_sm_n9_minH = float(SM_N_GAUGE * g_ph_5d_1 + SM_N_DIRAC_EQUIV * g_f1_1 + SM_N_HIGGS_REAL * g_sc_min_1 + g_gr9_1)
    bv1_full5d_sm_n12_minH = float(SM_N_GAUGE * g_ph_5d_1 + SM_N_DIRAC_EQUIV * g_f1_1 + SM_N_HIGGS_REAL * g_sc_min_1 + g_gr12_1)
    req_piL_full5d_n9_minH = float(-24.0 * bv1_full5d_sm_n9_minH)
    req_piL_full5d_n12_minH = float(-24.0 * bv1_full5d_sm_n12_minH)

    # Pure 4D SM zero-mode baseline (verifying gauge-dominance is NOT a 5D KK artifact!)
    g_4d_f_m0 = float(_bv_dirac_real(1.0, np.array([1.0e-12]), 48)[0])
    bv1_4d_sm_only_minH = float(SM_N_GAUGE * g_m0_1 + SM_N_DIRAC_EQUIV * g_4d_f_m0 + SM_N_HIGGS_REAL * g_sc_min_1)
    bv1_4d_sm_plus_gr9_minH = float(bv1_4d_sm_only_minH + g_gr9_1)

    # Sensitivity branches requested by Codex R1 High #4 & High #5:
    # (a) 5D Higgs proxy tower using photon slab weights/masses (threshold > 3.7194/comp to flip C_eff > 0)
    higgs_5d_proxy_per_comp = float(P_ph[0] + np.sum(P_ph[1:] * spsp.expn(2, x_ph[1:])))
    C_full5d_higgs_proxy = float(C_full5d_sm_confH + SM_N_HIGGS_REAL * higgs_5d_proxy_per_comp)
    higgs_5d_flip_threshold_per_comp = float(-C_full5d_sm_confH / SM_N_HIGGS_REAL)
    # (b) Probe 29 chiral-doubled excited Dirac KK tower (P0 + 2 * sum_{n>=1} P_n)
    c_f1_chiral_dbl = float(2.0 * (P_f[0] * spsp.expn(2, x_f[0]) + 2.0 * np.sum(P_f[1:] * spsp.expn(2, x_f[1:]))))
    g_f1_chiral_dbl = float(P_f[0] * _bv_dirac_real(1.0, np.array([x_f[0]]), 64)[0]
                            + 2.0 * np.sum(P_f[1:] * _bv_dirac_real(1.0, x_f[1:], 64)))
    C_full5d_chiral_dbl = float(16.0 + SM_N_GAUGE * c_ph + SM_N_DIRAC_EQUIV * c_f1_chiral_dbl + SM_N_HIGGS_REAL * 1.0)
    M2_chiral_dbl = C_full5d_chiral_dbl / (96.0 * (math.pi ** 2))
    bv1_full5d_chiral_dbl_n9 = float(SM_N_GAUGE * g_ph_5d_1 + SM_N_DIRAC_EQUIV * g_f1_chiral_dbl + SM_N_HIGGS_REAL * g_sc_min_1 + g_gr9_1)
    bv1_full5d_chiral_dbl_n12 = float(SM_N_GAUGE * g_ph_5d_1 + SM_N_DIRAC_EQUIV * g_f1_chiral_dbl + SM_N_HIGGS_REAL * g_sc_min_1 + g_gr12_1)
    r0_min_chiral_dbl_n12 = float(-bv1_full5d_chiral_dbl_n12 / (0.25 * M2_chiral_dbl))
    r0_max_chiral_dbl_n12_grain_only = float(min(pi_AL_12, pi_AT_12_thr) / (6.0 * M2_chiral_dbl))
    # (c) Excited (n >= 1) Dirac KK axial-torsion coupling (g_A = 1.5, diagonal Probe 37 prescription)
    # Including the exact 1-tower bare Planck-mass endpoint interval M_0^2 / Lam_g^2 at |gamma_I| = 3!
    u_ax, w_ax = _gl_u_nodes(32)
    idx_fk = np.arange(1, len(x_f))[x_f[1:] < BV_MODE_X_CUT]
    pref_ax_f = SM_N_DIRAC_EQUIV * (P37_GA_MAG ** 2) / (2.0 * (math.pi ** 2))
    arg_ax_L = x_f[idx_fk, None] + 1.0 * u_ax[None, :]
    arg_ax_T12 = x_f[idx_fk, None] + (-4.0 * v12 * v12) * u_ax[None, :]
    ferm_kk_pi_AL_1 = float(pref_ax_f * np.sum(P_f[idx_fk] * x_f[idx_fk] * (spsp.exp1(arg_ax_L) @ w_ax)))
    ferm_kk_pi_AT_n12_thr = float(pref_ax_f * np.sum(P_f[idx_fk] * ((arg_ax_T12 * spsp.exp1(arg_ax_T12)) @ w_ax)))
    m0_sq_over_lam2_min_1tower_n12 = float(-4.0 * bv1_full5d_sm_n12_minH)
    m0_sq_over_lam2_max_1tower_n12_gI3 = float(
        min(pi_AL_12 + ferm_kk_pi_AL_1, pi_AT_12_thr + ferm_kk_pi_AT_n12_thr)
        / (6.0 * (1.0 + 1.0 / (HYB_N12_TEST_GI ** 2)))
    )
    # (d) Light-fermion zero-mode mass sensitivity (m_0 = 0.004612 Lam_g vs physical massless m_0 -> 0)
    x_f_m0 = x_f.copy()
    x_f_m0[0] = 1.0e-12
    c_f1_m0_limit = float(2.0 * np.sum(P_f * spsp.expn(2, x_f_m0)))
    g_f1_m0_limit = float(np.sum(P_f * _bv_dirac_real(1.0, x_f_m0, 64)))
    zero_mode_c_f1_rel_shift = float((c_f1_m0_limit - c_f1) / c_f1)
    zero_mode_g_f1_rel_shift = float((g_f1_m0_limit - g_f1_1) / g_f1_1)

    # 5. HYBRID SM (1x 5D ph + 11x 4D gauge + 22.5x 5D f + 4 minimal Higgs at fixed g4 = pi^2/2)
    # Uses exact pair-threshold transverse axial limit Pi_AT(-4 v*^2) + longitudinal Pi_AL(1)!
    C_hyb_sm_confH = float(16.0 + c_ph + 11.0 * (-4.0) + SM_N_DIRAC_EQUIV * c_f1)
    C_hyb_sm_minH = float(C_hyb_sm_confH + SM_N_HIGGS_REAL * 1.0)
    lam_over_mpl_ind_hyb_minH = float(math.sqrt(96.0 * (math.pi ** 2) / C_hyb_sm_minH))
    M2_hyb_minH = C_hyb_sm_minH / (96.0 * (math.pi ** 2))
    slope_hyb_minH = 0.25 * M2_hyb_minH
    bv1_hyb_n9_minH = float(g_ph_5d_1 + 11.0 * g_m0_1 + SM_N_DIRAC_EQUIV * g_f1_1 + SM_N_HIGGS_REAL * g_sc_min_1 + g_gr9_1)
    bv1_hyb_n12_minH = float(g_ph_5d_1 + 11.0 * g_m0_1 + SM_N_DIRAC_EQUIV * g_f1_1 + SM_N_HIGGS_REAL * g_sc_min_1 + g_gr12_1)
    r0_min_hyb_n9 = float(-bv1_hyb_n9_minH / slope_hyb_minH)
    r0_max_long_hyb_n9 = float(pi_AL_9 / (6.0 * M2_hyb_minH))
    r0_max_trans_thr_hyb_n9 = float(pi_AT_9_thr / (6.0 * M2_hyb_minH))
    r0_max_joint_hyb_n9 = float(min(r0_max_long_hyb_n9, r0_max_trans_thr_hyb_n9))
    r0_min_hyb_n12 = float(-bv1_hyb_n12_minH / slope_hyb_minH)
    r0_max_long_hyb_n12 = float(pi_AL_12 / (6.0 * M2_hyb_minH))
    r0_max_trans_thr_hyb_n12 = float(pi_AT_12_thr / (6.0 * M2_hyb_minH))
    r0_max_joint_hyb_n12 = float(min(r0_max_long_hyb_n12, r0_max_trans_thr_hyb_n12))
    gI_min_long_only_hyb_n12 = float(1.0 / math.sqrt(r0_max_long_hyb_n12 / r0_min_hyb_n12 - 1.0))
    gI_min_joint_hyb_n12 = float(1.0 / math.sqrt(r0_max_joint_hyb_n12 / r0_min_hyb_n12 - 1.0))
    gI_min_at_r0p45_trans_thr = float(1.0 / math.sqrt(r0_max_trans_thr_hyb_n12 / 0.45 - 1.0))
    r0_max_at_gI3_joint = float(r0_max_joint_hyb_n12 / (1.0 + 1.0 / (HYB_N12_TEST_GI ** 2)))

    H_hyb_n12_base = H_ph5 + 11.0 * H_m0 + SM_N_DIRAC_EQUIV * H_f5 + SM_N_HIGGS_REAL * H_sc_min + 12.0 * H_gr12_1
    hyb_n12_r0_wind = _winding_diagnostic(H_hyb_n12_base, sl_up, sl_core, slope_hyb_minH)
    hyb_n12_test_wind = _winding_diagnostic(
        H_hyb_n12_base + HYB_N12_TEST_R0 * slope_hyb_minH,
        sl_up, sl_core, (1.0 + HYB_N12_TEST_R0) * slope_hyb_minH,
    )
    B_hyb_test = 6.0 * HYB_N12_TEST_R0 * M2_hyb_minH * (1.0 + 1.0 / (HYB_N12_TEST_GI ** 2))
    hyb_n12_test_KL1 = float(pi_AL_12 - B_hyb_test)
    hyb_n12_test_KT_thr = float(pi_AT_12_thr - B_hyb_test)
    hyb_n12_test_KT_neg399_diag = float(pi_AT_12_399 - B_hyb_test)
    hyb_n12_test_bv1 = float(bv1_hyb_n12_minH + HYB_N12_TEST_R0 * slope_hyb_minH)
    lam_over_mpl_total_hyb_test = float(lam_over_mpl_ind_hyb_minH / math.sqrt(1.0 + HYB_N12_TEST_R0))

    # Contour refinement check (mult=1 vs mult=2) on P37 J3B N9 & Hybrid N12 r0=0.37
    pts2, sl_up2, sl_core2 = _build_cut_disk_contour(BV_DISK_R, BV_DISK_RIN, BV_DISK_EPSY, mult=2)
    H_m0_2 = _bv_maxwell_complex_arr(pts2, 48) / pts2
    H_ph5_2 = (P_ph[0] * _bv_maxwell_complex_arr(pts2, 48) + _bv_proca_complex_sum(pts2, x_ph[idx_pk], P_ph[idx_pk], 32)) / pts2
    H_f5_2 = _bv_dirac_complex_sum(pts2, x_f[idx_f], P_f[idx_f], 32) / pts2
    H_gr9_2 = _bv_dirac_complex_sum(pts2, np.array([v9 * v9]), np.array([1.0]), 32) / pts2
    H_gr12_2 = _bv_dirac_complex_sum(pts2, np.array([v12 * v12]), np.array([1.0]), 32) / pts2
    H_scm_2 = _bv_real_scalar_m0_complex(pts2, conformal=False, n_pts=48) / pts2
    w_p37_ref = _winding_diagnostic(H_ph5_2 + H_f5_2 + 9.0 * H_gr9_2 + 0.40 * slope_base, sl_up2, sl_core2, 1.40 * slope_base)
    w_hyb_ref = _winding_diagnostic(
        H_ph5_2 + 11.0 * H_m0_2 + SM_N_DIRAC_EQUIV * H_f5_2 + SM_N_HIGGS_REAL * H_scm_2
        + 12.0 * H_gr12_2 + HYB_N12_TEST_R0 * slope_hyb_minH,
        sl_up2, sl_core2, (1.0 + HYB_N12_TEST_R0) * slope_hyb_minH,
    )
    contour_refine_check = {
        "n_pts_mult1": int(len(pts) - 1),
        "n_pts_mult2": int(len(pts2) - 1),
        "p37_j3b_n9_winding_diff_m1_m2": float(abs(p37_j3b_n9_wind["winding_number"] - w_p37_ref["winding_number"])),
        "hyb_n12_r0p37_winding_diff_m1_m2": float(abs(hyb_n12_test_wind["winding_number"] - w_hyb_ref["winding_number"])),
        "hyb_n12_r0p37_mult2_max_dphi": float(w_hyb_ref["max_step_dphi_rad"]),
        "hyb_n12_r0p37_mult2_seg_rouche": float(w_hyb_ref["max_seg_rouche_ratio"]),
    }

    # Minimum N_chi (at v_* = v9) to rescue Full 5D SM (12g + 22.5f + 4 min H) at r0 = 0
    W9 = _schwinger_W(v9 * v9)
    nchi_min_full5d_ceff = float((-(SM_N_GAUGE * c_ph + SM_N_DIRAC_EQUIV * c_f1 + SM_N_HIGGS_REAL * 1.0)) / (2.0 * W9))
    nchi_min_full5d_bv1 = float((-(SM_N_GAUGE * g_ph_5d_1 + SM_N_DIRAC_EQUIV * g_f1_1 + SM_N_HIGGS_REAL * g_sc_min_1)) / g_gr9_per)

    return {
        "sympy": sym,
        "geo3_mirror_and_quad_conv": {
            "c_ph_slab": c_ph,
            "c_f1_slab": c_f1,
            "p26_mirror_max_rel_err": mirror_err,
            "v_star_n9": v9,
            "v_star_n12": v12,
            "pi_AL_1_n9": pi_AL_9,
            "pi_AL_1_n12": pi_AL_12,
            "pi_AT_thr_n9": pi_AT_9_thr,
            "pi_AT_thr_n12": pi_AT_12_thr,
            "pi_AT_neg399v2_n9_diag": pi_AT_9_399,
            "pi_AT_neg399v2_n12_diag": pi_AT_12_399,
            "pi_axial_quad_err_max": float(max(pi_AL_9_err, pi_AL_12_err, pi_AT_9_thr_err, pi_AT_12_thr_err, pi_AT_9_399_err, pi_AT_12_399_err)),
            "bv_active_ph_kk_modes": int(len(idx_pk)),
            "bv_active_f_modes": int(len(idx_f)),
            "bv_tail_exp_bound": tail_exp_bound,
            "bv_quad_conv": bv_quad_conv,
            "contour_refine_check": contour_refine_check,
        },
        "p37_sampled_keyhole_diagnostics": {
            "disk_radius": BV_DISK_R,
            "keyhole_core_r_in": BV_DISK_RIN,
            "slit_half_width_eps_y": BV_DISK_EPSY,
            "lightest_dirac_4m0_sq": float(4.0 * x_f[0]),
            "baseline_n9_r0_mustfail": p37_base_n9_wind,
            "baseline_n12_r0_mustfail": p37_base_n12_wind,
            "joint_3b_n9_r0p40_pass": p37_j3b_n9_wind,
            "joint_3b_n12_r0p40_pass": p37_j3b_n12_wind,
            "bare_stelle_H_uncut_mustfail": stelle_H_wind,
            "bare_stelle_Gamma_uncut_mustfail": stelle_G_wind,
        },
        "qed_only_multiflavor_r0": {
            "nf_min_bv1_n9": nf_min_n9,
            "nf_min_bv1_n12": nf_min_n12,
            "sm_22p5f_C_eff": C_qed_smf,
            "sm_22p5f_Lam_over_Mpl_red": lam_over_mpl_qed_smf,
            "sm_22p5f_bv1_n9": bv1_qed_smf_n9,
            "sm_22p5f_bv1_n12": bv1_qed_smf_n12,
            "sm_22p5f_n9_wind": qed_smf_n9_wind,
            "sm_22p5f_n12_wind": qed_smf_n12_wind,
        },
        "composite_photon_uv_softening": {
            "kappa_max_n9_nf1": kap_max_n9,
            "kappa_max_n12_nf1": kap_max_n12,
            "test_kappa": kap_test,
            "test_kappa_C_eff_shifted": C_comp_kap,
            "test_kappa_n9_bv1": float(_g_ph_comp_z1(kap_test) + g_f1_1 + g_gr9_1),
            "test_kappa_n9_wind": comp_n9_wind,
        },
        "full_5d_sm_fixed_g4_killwall": {
            "C_eff_confH": C_full5d_sm_confH,
            "C_eff_minH": C_full5d_sm_minH,
            "bv1_n9_confH": bv1_full5d_sm_n9_confH,
            "bv1_n9_minH": bv1_full5d_sm_n9_minH,
            "bv1_n12_minH": bv1_full5d_sm_n12_minH,
            "req_pi_AL_for_3b_n9_minH": req_piL_full5d_n9_minH,
            "req_pi_AL_for_3b_n12_minH": req_piL_full5d_n12_minH,
            "both_n9_n12_3b_corridors_empty": bool(req_piL_full5d_n9_minH > pi_AL_9 and req_piL_full5d_n12_minH > pi_AL_12),
            "pure_4d_sm_only_bv1_minH": bv1_4d_sm_only_minH,
            "pure_4d_sm_plus_gr9_bv1_minH": bv1_4d_sm_plus_gr9_minH,
            "nchi_min_for_C_eff_pos_v9": nchi_min_full5d_ceff,
            "nchi_min_for_bv1_pos_v9": nchi_min_full5d_bv1,
            "sensitivity_branches": {
                "higgs_5d_proxy_per_comp": higgs_5d_proxy_per_comp,
                "higgs_5d_proxy_C_eff": C_full5d_higgs_proxy,
                "higgs_5d_flip_threshold_per_comp": higgs_5d_flip_threshold_per_comp,
                "chiral_doubled_kk_C_eff_minH": C_full5d_chiral_dbl,
                "chiral_doubled_kk_bv1_n9": bv1_full5d_chiral_dbl_n9,
                "chiral_doubled_kk_bv1_n12": bv1_full5d_chiral_dbl_n12,
                "chiral_doubled_kk_n12_r0_min_bv": r0_min_chiral_dbl_n12,
                "chiral_doubled_kk_n12_r0_max_grain_only": r0_max_chiral_dbl_n12_grain_only,
                "excited_22p5f_kk_pi_AL_1": ferm_kk_pi_AL_1,
                "excited_22p5f_kk_pi_AT_thr_n12": ferm_kk_pi_AT_n12_thr,
                "one_tower_ferm_axial_M0sq_over_Lam2_min_n12": m0_sq_over_lam2_min_1tower_n12,
                "one_tower_ferm_axial_M0sq_over_Lam2_max_n12_gI3": m0_sq_over_lam2_max_1tower_n12_gI3,
                "light_zero_mode_c_f1_rel_shift": zero_mode_c_f1_rel_shift,
                "light_zero_mode_g_f1_rel_shift": zero_mode_g_f1_rel_shift,
            },
        },
        "hybrid_sm_fixed_g4": {
            "C_eff_confH": C_hyb_sm_confH,
            "C_eff_minH": C_hyb_sm_minH,
            "Lam_over_Mpl_ind_minH": lam_over_mpl_ind_hyb_minH,
            "bv1_n9_minH": bv1_hyb_n9_minH,
            "bv1_n12_minH": bv1_hyb_n12_minH,
            "n9_r0_min_bv": r0_min_hyb_n9,
            "n9_r0_max_long": r0_max_long_hyb_n9,
            "n9_r0_max_trans_thr": r0_max_trans_thr_hyb_n9,
            "n9_r0_max_joint": r0_max_joint_hyb_n9,
            "n9_corridor_empty": bool(r0_min_hyb_n9 >= r0_max_joint_hyb_n9),
            "n12_r0_min_bv": r0_min_hyb_n12,
            "n12_r0_max_long": r0_max_long_hyb_n12,
            "n12_r0_max_trans_thr": r0_max_trans_thr_hyb_n12,
            "n12_r0_max_joint": r0_max_joint_hyb_n12,
            "n12_gamma_I_min_long_only": gI_min_long_only_hyb_n12,
            "n12_gamma_I_min_joint": gI_min_joint_hyb_n12,
            "n12_gamma_I_min_at_r0p45_trans_thr": gI_min_at_r0p45_trans_thr,
            "n12_r0_max_at_gI3_joint": r0_max_at_gI3_joint,
            "n12_r0_mustfail_wind": hyb_n12_r0_wind,
            "n12_test_r0": HYB_N12_TEST_R0,
            "n12_test_gamma_I": HYB_N12_TEST_GI,
            "n12_test_Lam_over_Mpl_total": lam_over_mpl_total_hyb_test,
            "n12_test_bv1": hyb_n12_test_bv1,
            "n12_test_KL1": hyb_n12_test_KL1,
            "n12_test_KT_thr": hyb_n12_test_KT_thr,
            "n12_test_KT_neg399v2_diag": hyb_n12_test_KT_neg399_diag,
            "n12_test_wind": hyb_n12_test_wind,
        },
        # Cached internal numeric hooks for P38B (not serialized directly)
        "_cache": {
            "x_ph": x_ph, "P_ph": P_ph, "x_f": x_f, "P_f": P_f,
            "c_ph": c_ph, "c_f1": c_f1, "v9": v9, "v12": v12,
            "g_m0_1": g_m0_1, "g_ph_5d_1": g_ph_5d_1, "g_f1_1": g_f1_1, "g_sc_min_1": g_sc_min_1, "g_gr9_per": g_gr9_per,
            "H_m0": H_m0, "H_ph5": H_ph5, "H_f5": H_f5, "H_sc_min": H_sc_min, "H_gr9_1": H_gr9_1,
            "sl_up": sl_up, "sl_core": sl_core,
        },
    }


# =============================================================================
# MODULE P38B: SEAM 2 — INDUCED QED GAP, BJORKEN VECTOR, & LARGE-N_CHI HUB
# =============================================================================

def _p38b_sympy_proofs() -> Dict[str, bool]:
    x_u, Q_s, E1_0, g_V, Mpl, C_eff = sp.symbols("x_u Q_s E1_0 g_V Mpl C_eff", positive=True)
    q2 = sp.Symbol("q2", real=True)
    # 1. Schwinger-Duhamel 1-loop vector polarization: Pi_VT(0) = (Q^2 / (2 pi^2)) * int_0^1 x(1-x) dx * E_1(x0) = Q^2 E_1/(12 pi^2)
    pi_vt_0 = (Q_s ** 2 / (2 * (sp.pi ** 2))) * sp.integrate(x_u * (1 - x_u), (x_u, 0, 1)) * E1_0
    inv_alpha_ind = sp.simplify(4 * sp.pi * pi_vt_0)
    qed_pref_exact = bool(sp.simplify(pi_vt_0 - Q_s ** 2 * E1_0 / (12 * (sp.pi ** 2))) == 0
                          and sp.simplify(inv_alpha_ind - Q_s ** 2 * E1_0 / (3 * sp.pi)) == 0)

    # 2. Bjorken-NJL vector channel inverse propagator: D_V^-1(q2) = 1/g_V + q2 * Pi_VT(0)
    # Pole at timelike q2 = -m_gamma^2 => m_gamma^2 = 1 / (g_V * Pi_VT(0)); massless iff 1/g_V == 0
    DV_inv = 1 / g_V + q2 * pi_vt_0
    pole_q2 = sp.solve(sp.Eq(DV_inv, 0), q2)[0]
    bjorken_mass_exact = bool(sp.simplify(-pole_q2 - 1 / (g_V * pi_vt_0)) == 0)

    # 3. Complete vectorlike SU(5) generation Dynkin indices (15 Dirac fermions: Q(3,2,1/6), u(3,1,2/3), d(3,1,-1/3), L(1,2,-1/2), e(1,1,-1))
    # Derived directly from explicit color/weak/hypercharge/electric-charge multiplicities (T_fund = 1/2 per Dirac fundamental):
    T3_vl = (2 + 1 + 1) * sp.Rational(1, 2)  # Q (2 triplets) + u (1 triplet) + d (1 triplet) = 4 Dirac triplets
    T2_vl = (3 + 1) * sp.Rational(1, 2)      # Q (3 doublets) + L (1 doublet) = 4 Dirac doublets
    T1_vl = sp.Rational(3, 5) * (6 * sp.Rational(1, 36) + 3 * sp.Rational(4, 9) + 3 * sp.Rational(1, 9) + 2 * sp.Rational(1, 4) + 1)
    sum_Q2_direct = (
        3 * sp.Rational(4, 9) + 3 * sp.Rational(1, 9)  # Q = (u_Q, d_Q)
        + 3 * sp.Rational(4, 9) + 3 * sp.Rational(1, 9)  # u, d
        + 1 + 1  # L_e, e
    )
    sum_Q2_vl = sp.Rational(5, 3) * T1_vl + T2_vl
    su5_dynkin_exact = bool(T1_vl == 2 and T2_vl == 2 and T3_vl == 2 and sum_Q2_vl == sp.Rational(16, 3) and sum_Q2_direct == sum_Q2_vl)

    # 4. Dvali species-scale relation: Mpl^2 = (C_eff / (96 pi^2)) * Lam^2 => Lam / Mpl = sqrt(96 pi^2 / C_eff)
    Lam = sp.Symbol("Lam", positive=True)
    sol_lam = sp.solve(sp.Eq(Mpl ** 2, C_eff * Lam ** 2 / (96 * (sp.pi ** 2))), Lam)[0]
    species_exact = bool(sp.simplify(sol_lam / Mpl - sp.sqrt(96 * (sp.pi ** 2) / C_eff)) == 0)

    # 5. Exact 1-loop Wilsonian active-grain threshold-matching identity (zero double-counting of grain log!):
    # 1/a_SM(m_chi) - Delta_SM(m_chi->Lam) - (2/(3 pi))*sumQ2*ln(Lam/m_chi) - (sumQ2/(3 pi))*(E1 - 2 ln(Lam/m_chi)) - KK
    # == 1/a_SM(Lam) - (sumQ2/(3 pi))*E1 - KK (identically equal!)
    a_mchi, d_sm, sumQ2, ln_rat, kk_s = sp.symbols("a_mchi d_sm sumQ2 ln_rat kk_s", real=True)
    a_lam = a_mchi - d_sm
    lhs_wilson = a_mchi - d_sm - (2 * sumQ2 / (3 * sp.pi)) * ln_rat - (sumQ2 / (3 * sp.pi)) * (E1_0 - 2 * ln_rat) - kk_s
    rhs_direct = a_lam - (sumQ2 / (3 * sp.pi)) * E1_0 - kk_s
    wilsonian_id_exact = bool(sp.simplify(lhs_wilson - rhs_direct) == 0)

    return {
        "schwinger_qed_inv_alpha_exact": qed_pref_exact,
        "bjorken_proca_mass_exact": bjorken_mass_exact,
        "su5_vectorlike_dynkin_exact": su5_dynkin_exact,
        "dvali_species_scaling_exact": species_exact,
        "wilsonian_active_grain_matching_exact": wilsonian_id_exact,
    }


def _pi_VT_grain_vec(z_arr: np.ndarray, v_star: float, n_gl: int = 32) -> np.ndarray:
    """1-loop Euclidean vector vacuum polarization Pi_VT(z) per unit-charge Dirac grain (dimensionless)."""
    u, w = _gl_u_nodes(n_gl)
    a = (v_star * v_star) + z_arr[:, None] * u[None, :]
    return ((u[None, :] * spsp.exp1(a)) @ w) / (2.0 * (math.pi ** 2))


def _run_p38b(cache: Dict[str, Any]) -> Dict[str, Any]:
    sym = _p38b_sympy_proofs()
    x_f = cache["x_f"]
    P_f = cache["P_f"]
    c_ph = cache["c_ph"]
    c_f1 = cache["c_f1"]
    v9 = cache["v9"]
    v12 = cache["v12"]
    sl_up = cache["sl_up"]
    sl_core = cache["sl_core"]

    # 1. Exact Probe 29 RG replay at Lam_g = 1.8738e19 GeV
    yt_mz = _match_sm_yt_at_mz()
    qed_ref = _run_qed_2loop_rg(P29_LAM_GRAIN_REF_GEV)
    sm_ref = _run_sm_2loop_rg(P29_LAM_GRAIN_REF_GEV, yt_mz)

    # 2. Small-N_chi + ALL 3 SM generations' 5D Geo-3 KK modes (n >= 1)
    # 3 SM generations (Dirac equiv): T1_GUT = 3, T2 = 3, T3 = 3 => sum_Y2 = (5/3)*T1 = 5, sum_Q2 = (5/3)*T1 + T2 = 8
    kk_per_Q2 = float(np.sum(P_f[1:] * spsp.exp1(x_f[1:])) / (3.0 * math.pi))
    kk_3gen_sm = float(SM_SUM_Q2_3GEN * kk_per_Q2)
    kk_3gen_Y = float(5.0 * kk_per_Q2)
    kk_3gen_T123 = float(3.0 * kk_per_Q2)
    grain_n9_Q1 = float(9.0 * float(spsp.exp1(v9 * v9)) / (3.0 * math.pi))
    grain_n12_Q1 = float(12.0 * float(spsp.exp1(v12 * v12)) / (3.0 * math.pi))
    tot_small_n9 = float(grain_n9_Q1 + kk_3gen_sm)
    shortfall_qed = float(qed_ref / tot_small_n9)
    shortfall_ew = float(sm_ref[3] / tot_small_n9)
    q_rms_req_qed_n9 = float(math.sqrt((qed_ref - kk_3gen_sm) / grain_n9_Q1))
    q_rms_req_ew_n9 = float(math.sqrt((sm_ref[3] - kk_3gen_sm) / grain_n9_Q1))

    # 3. Paired MUST-FAIL #1: Exact-threshold nonlocal Bjorken-NJL finite vector coupling g_V = 1
    pi_vt_0_n9 = float(9.0 * float(spsp.exp1(v9 * v9)) / (12.0 * (math.pi ** 2)))
    m_local_gv1_over_lam = float(1.0 / math.sqrt(1.0 * pi_vt_0_n9))
    m_local_gv1_gev = float(m_local_gv1_over_lam * P29_LAM_GRAIN_REF_GEV)
    pair_thr_over_lam = float(2.0 * v9)
    pair_thr_gev = float(pair_thr_over_lam * P29_LAM_GRAIN_REF_GEV)
    # Exact threshold-limit minimum D_V^-1(-4*v9^2) = 0.95231619 (since D_V^-1 increases with z on [-4v9^2, 0])
    dv_inv_thr_bj, pi_vt_thr_bj = _dv_inv_bjorken_threshold(9, v9)
    z_ryu = -((P29_RYUTOV_MGAMMA_GEV / P29_LAM_GRAIN_REF_GEV) ** 2)
    pi_ryu_nl = float(9.0 * _pi_VT_grain_vec(np.array([z_ryu]), v9, 64)[0])
    inv_gv_ryu_nl = float(-z_ryu * pi_ryu_nl)

    # 4. Paired MUST-FAIL #2: Near-critical light grain (v* -> 0+)
    # (a) Fixed g4 = pi^2/2: integer N_chi has hard discrete floor v_* >= v_*(9) = 0.16611347
    #     (continuous inversion gives N_chi - 8 = 8.81e-29, forbidden for integer N_chi).
    # (b) Consistent integer N_chi = 9 tuned-g4 exact QED match: requires delta_g4/g4_crit = 2.44e-26 (26-digit tuning).
    target_e1_over_w = (qed_ref - kk_3gen_sm) * 3.0 * math.pi / P26_GAP_RHS
    log_x_light = float(spo.brentq(
        lambda lx: (float(spsp.exp1(math.exp(lx))) / _schwinger_W(math.exp(lx))) - target_e1_over_w,
        -120.0, -5.0, xtol=1.0e-13,
    ))
    x_light = float(math.exp(log_x_light))
    v_star_light_cont = float(math.exp(0.5 * log_x_light))
    one_minus_W_cont = float(-math.expm1(-x_light) + x_light * float(spsp.exp1(x_light)))
    nchi_minus_8_exact = float(8.0 * one_minus_W_cont / (1.0 - one_minus_W_cont))

    e1_targ_n9 = (qed_ref - kk_3gen_sm) * 3.0 * math.pi / 9.0
    log_x_n9 = float(spo.brentq(lambda lx: float(spsp.exp1(math.exp(lx))) - e1_targ_n9, -100.0, -5.0, xtol=1.0e-13))
    x_n9 = float(math.exp(log_x_n9))
    v_star_n9_tuned = float(math.sqrt(x_n9))
    m_chi_n9_tuned_gev = float(v_star_n9_tuned * P29_LAM_GRAIN_REF_GEV)
    dg4_frac_n9_tuned = float(-math.expm1(-x_n9) + x_n9 * float(spsp.exp1(x_n9)))

    # 5. Self-consistent Large-N_chi Pure-Induced Fixed Points (freeing g4 at v* = v9, r0=0, Z_bare=0)
    # Explicit MSbar-matched proper-time trajectory: mu_MS = exp(-gamma_E/2) * Lam_g = 0.74931 * Lam_g!
    EULER_GAMMA = 0.5772156649015329
    mu_ms_over_lam = float(math.exp(-0.5 * EULER_GAMMA))
    W9 = _schwinger_W(v9 * v9)
    E1_9 = float(spsp.exp1(v9 * v9))
    ln_inv_v9 = float(math.log(1.0 / v9))
    active_log_per_Q2 = float(2.0 * ln_inv_v9 / (3.0 * math.pi))
    finite_thr_per_Q2 = float((E1_9 - 2.0 * ln_inv_v9) / (3.0 * math.pi))
    msbar_active_to_mums_per_Q2 = float((2.0 * ln_inv_v9 - EULER_GAMMA) / (3.0 * math.pi))
    pt_pos_power_rem_per_Q2 = float((E1_9 - (2.0 * ln_inv_v9 - EULER_GAMMA)) / (3.0 * math.pi))

    # 5a. QED-only (Q=1 grains + 1x photon [5D 3C & 4D local-Maxwell sensitivity proxy] + 22.5x 5D f)
    def _res_qed_5d(nc: float) -> float:
        ceff = 2.0 * nc * W9 + c_ph + SM_N_DIRAC_EQUIV * c_f1
        lam_gev = P29_MPL_RED_GEV * math.sqrt(96.0 * (math.pi ** 2) / ceff)
        return (nc * E1_9 / (3.0 * math.pi) + kk_3gen_sm) - _run_qed_2loop_rg(lam_gev)

    def _res_qed_4d(nc: float) -> float:
        ceff = 2.0 * nc * W9 + (-4.0) + SM_N_DIRAC_EQUIV * c_f1
        lam_gev = P29_MPL_RED_GEV * math.sqrt(96.0 * (math.pi ** 2) / ceff)
        return (nc * E1_9 / (3.0 * math.pi) + kk_3gen_sm) - _run_qed_2loop_rg(lam_gev)

    nc_qed = float(spo.brentq(_res_qed_5d, 50.0, 500.0, xtol=1.0e-12))
    nc_qed_int = int(round(nc_qed))
    C_qed_5d = float(2.0 * nc_qed * W9 + c_ph + SM_N_DIRAC_EQUIV * c_f1)
    lam_mpl_qed_5d = float(math.sqrt(96.0 * (math.pi ** 2) / C_qed_5d))
    lam_gev_qed_5d = float(lam_mpl_qed_5d * P29_MPL_RED_GEV)
    inv_a_qed_lam = _run_qed_2loop_rg(lam_gev_qed_5d)
    inv_a_qed_mchi = _run_qed_2loop_rg(v9 * lam_gev_qed_5d)
    inv_a_qed_mums_sm = _run_qed_2loop_rg(mu_ms_over_lam * lam_gev_qed_5d)
    inv_a_qed_active_at_mums = float(inv_a_qed_mums_sm - nc_qed * msbar_active_to_mums_per_Q2 - kk_3gen_sm)
    # 1-loop MSbar active-grain Landau pole scale (where raw MSbar crosses 0, strictly above mu_MS = 0.7493 Lam_g!)
    mu_lp_qed_over_lam = float(v9 * math.exp((inv_a_qed_mchi - kk_3gen_sm) * 3.0 * math.pi / (2.0 * nc_qed)))
    inv_a_qed_ind = float(nc_qed * E1_9 / (3.0 * math.pi) + kk_3gen_sm)
    wilson_resid_qed = float(
        inv_a_qed_mchi - (inv_a_qed_mchi - inv_a_qed_lam)
        - nc_qed * active_log_per_Q2 - nc_qed * finite_thr_per_Q2 - kk_3gen_sm
    )
    # Exact integer spectrum N_chi = 194 evaluated at its own cutoff Lam(194)
    C_qed_int = float(2.0 * nc_qed_int * W9 + c_ph + SM_N_DIRAC_EQUIV * c_f1)
    lam_mpl_qed_int = float(math.sqrt(96.0 * (math.pi ** 2) / C_qed_int))
    inv_a_qed_int_resid = float((nc_qed_int * E1_9 / (3.0 * math.pi) + kk_3gen_sm) - _run_qed_2loop_rg(lam_mpl_qed_int * P29_MPL_RED_GEV))
    bv1_qed_5d = float(nc_qed * cache["g_gr9_per"] + cache["g_ph_5d_1"] + SM_N_DIRAC_EQUIV * cache["g_f1_1"])
    wind_qed_5d = _winding_diagnostic(
        nc_qed * cache["H_gr9_1"] + cache["H_ph5"] + SM_N_DIRAC_EQUIV * cache["H_f5"],
        sl_up, sl_core, C_qed_5d / (384.0 * (math.pi ** 2)),
    )
    # 4D local-Maxwell sensitivity proxy
    nc_qed_4d = float(spo.brentq(_res_qed_4d, 50.0, 500.0, xtol=1.0e-12))
    C_qed_4d = float(2.0 * nc_qed_4d * W9 - 4.0 + SM_N_DIRAC_EQUIV * c_f1)
    lam_mpl_qed_4d = float(math.sqrt(96.0 * (math.pi ** 2) / C_qed_4d))
    bv1_qed_4d = float(nc_qed_4d * cache["g_gr9_per"] + cache["g_m0_1"] + SM_N_DIRAC_EQUIV * cache["g_f1_1"])
    wind_qed_4d = _winding_diagnostic(
        nc_qed_4d * cache["H_gr9_1"] + cache["H_m0"] + SM_N_DIRAC_EQUIV * cache["H_f5"],
        sl_up, sl_core, C_qed_4d / (384.0 * (math.pi ** 2)),
    )

    # 5b. U(1)_Y-Singlet (1,1,Y=1) grains matching 1/alpha_Y = (5/3)/alpha_1 (with SM hypercharge KK sum_Y2 = 5.0!)
    # SU(2)_L x SU(3)_c are NOT induced by (1,1,Y=1) singlets and remain separate bare/non-Abelian gauge sectors!
    def _res_u1y_5d(nc: float) -> float:
        ceff = 2.0 * nc * W9 + SM_N_GAUGE * c_ph + SM_N_DIRAC_EQUIV * c_f1 + SM_N_HIGGS_REAL * 1.0
        lam_gev = P29_MPL_RED_GEV * math.sqrt(96.0 * (math.pi ** 2) / ceff)
        a1 = _run_sm_2loop_rg(lam_gev, yt_mz)[0]
        return (nc * E1_9 / (3.0 * math.pi) + kk_3gen_Y) - (5.0 / 3.0) * a1

    def _res_u1y_4d(nc: float) -> float:
        ceff = 2.0 * nc * W9 + SM_N_GAUGE * (-4.0) + SM_N_DIRAC_EQUIV * c_f1 + SM_N_HIGGS_REAL * 1.0
        lam_gev = P29_MPL_RED_GEV * math.sqrt(96.0 * (math.pi ** 2) / ceff)
        a1 = _run_sm_2loop_rg(lam_gev, yt_mz)[0]
        return (nc * E1_9 / (3.0 * math.pi) + kk_3gen_Y) - (5.0 / 3.0) * a1

    nc_u1y = float(spo.brentq(_res_u1y_5d, 50.0, 500.0, xtol=1.0e-12))
    nc_u1y_int = int(round(nc_u1y))
    C_u1y_5d = float(2.0 * nc_u1y * W9 + SM_N_GAUGE * c_ph + SM_N_DIRAC_EQUIV * c_f1 + SM_N_HIGGS_REAL * 1.0)
    lam_mpl_u1y_5d = float(math.sqrt(96.0 * (math.pi ** 2) / C_u1y_5d))
    lam_gev_u1y_5d = float(lam_mpl_u1y_5d * P29_MPL_RED_GEV)
    sm_u1y_lam = _run_sm_2loop_rg(lam_gev_u1y_5d, yt_mz)
    sm_u1y_mchi = _run_sm_2loop_rg(v9 * lam_gev_u1y_5d, yt_mz)
    sm_u1y_mums = _run_sm_2loop_rg(mu_ms_over_lam * lam_gev_u1y_5d, yt_mz)
    inv_aY_target_lam = float((5.0 / 3.0) * sm_u1y_lam[0])
    inv_aY_at_mchi = float((5.0 / 3.0) * sm_u1y_mchi[0])
    inv_aY_at_mums_sm = float((5.0 / 3.0) * sm_u1y_mums[0])
    inv_aY_active_at_mums = float(inv_aY_at_mums_sm - nc_u1y * msbar_active_to_mums_per_Q2 - kk_3gen_Y)
    mu_lp_u1y_over_lam = float(v9 * math.exp((inv_aY_at_mchi - kk_3gen_Y) * 3.0 * math.pi / (2.0 * nc_u1y)))
    inv_aY_induced_cont = float(nc_u1y * E1_9 / (3.0 * math.pi) + kk_3gen_Y)
    wilson_resid_u1y = float(
        inv_aY_at_mchi - (inv_aY_at_mchi - inv_aY_target_lam)
        - nc_u1y * active_log_per_Q2 - nc_u1y * finite_thr_per_Q2 - kk_3gen_Y
    )
    # Exact integer spectrum N_chi = 172 evaluated at its own cutoff Lam(172)
    C_u1y_int = float(2.0 * nc_u1y_int * W9 + SM_N_GAUGE * c_ph + SM_N_DIRAC_EQUIV * c_f1 + SM_N_HIGGS_REAL * 1.0)
    lam_mpl_u1y_int = float(math.sqrt(96.0 * (math.pi ** 2) / C_u1y_int))
    sm_u1y_int = _run_sm_2loop_rg(lam_mpl_u1y_int * P29_MPL_RED_GEV, yt_mz)
    inv_aY_int_resid = float((nc_u1y_int * E1_9 / (3.0 * math.pi) + kk_3gen_Y) - (5.0 / 3.0) * sm_u1y_int[0])
    bv1_u1y_5d = float(
        nc_u1y * cache["g_gr9_per"] + SM_N_GAUGE * cache["g_ph_5d_1"]
        + SM_N_DIRAC_EQUIV * cache["g_f1_1"] + SM_N_HIGGS_REAL * cache["g_sc_min_1"]
    )
    wind_u1y_5d = _winding_diagnostic(
        nc_u1y * cache["H_gr9_1"] + SM_N_GAUGE * cache["H_ph5"]
        + SM_N_DIRAC_EQUIV * cache["H_f5"] + SM_N_HIGGS_REAL * cache["H_sc_min"],
        sl_up, sl_core, C_u1y_5d / (384.0 * (math.pi ** 2)),
    )
    # 4D local-Maxwell sensitivity proxy for U(1)_Y
    nc_u1y_4d = float(spo.brentq(_res_u1y_4d, 50.0, 500.0, xtol=1.0e-12))
    C_u1y_4d = float(2.0 * nc_u1y_4d * W9 + SM_N_GAUGE * (-4.0) + SM_N_DIRAC_EQUIV * c_f1 + SM_N_HIGGS_REAL * 1.0)
    lam_mpl_u1y_4d = float(math.sqrt(96.0 * (math.pi ** 2) / C_u1y_4d))
    bv1_u1y_4d = float(
        nc_u1y_4d * cache["g_gr9_per"] + SM_N_GAUGE * cache["g_m0_1"]
        + SM_N_DIRAC_EQUIV * cache["g_f1_1"] + SM_N_HIGGS_REAL * cache["g_sc_min_1"]
    )
    wind_u1y_4d = _winding_diagnostic(
        nc_u1y_4d * cache["H_gr9_1"] + SM_N_GAUGE * cache["H_m0"]
        + SM_N_DIRAC_EQUIV * cache["H_f5"] + SM_N_HIGGS_REAL * cache["H_sc_min"],
        sl_up, sl_core, C_u1y_4d / (384.0 * (math.pi ** 2)),
    )

    # 5c. Universal Vectorlike SU(5) Grain Generations (15 Dirac/gen, T1=T2=T3=2, sum Q^2 = 16/3)
    # Evaluated at BOTH continuous root AND nearest integer N_gen_int = 61 (N_chi = 915) at its own cutoff!
    def _res_su5(ng: float) -> float:
        nc = 15.0 * ng
        ceff = 2.0 * nc * W9 + SM_N_GAUGE * c_ph + SM_N_DIRAC_EQUIV * c_f1 + SM_N_HIGGS_REAL * 1.0
        lam_gev = P29_MPL_RED_GEV * math.sqrt(96.0 * (math.pi ** 2) / ceff)
        return ((16.0 / 3.0) * ng * E1_9 / (3.0 * math.pi) + kk_3gen_sm) - _run_sm_2loop_rg(lam_gev, yt_mz)[3]

    ng_su5 = float(spo.brentq(_res_su5, 20.0, 150.0, xtol=1.0e-12))
    ng_su5_int = int(round(ng_su5))
    nc_su5_int = int(15 * ng_su5_int)
    C_su5_int = float(2.0 * nc_su5_int * W9 + SM_N_GAUGE * c_ph + SM_N_DIRAC_EQUIV * c_f1 + SM_N_HIGGS_REAL * 1.0)
    lam_mpl_su5_int = float(math.sqrt(96.0 * (math.pi ** 2) / C_su5_int))
    lam_gev_su5_int = float(lam_mpl_su5_int * P29_MPL_RED_GEV)
    sm_su5_int = _run_sm_2loop_rg(lam_gev_su5_int, yt_mz)
    inv_a_gut_su5_int = float(2.0 * ng_su5_int * E1_9 / (3.0 * math.pi) + kk_3gen_T123)
    su5_rel_err_123 = [
        float((inv_a_gut_su5_int - sm_su5_int[0]) / sm_su5_int[0]),
        float((inv_a_gut_su5_int - sm_su5_int[1]) / sm_su5_int[1]),
        float((inv_a_gut_su5_int - sm_su5_int[2]) / sm_su5_int[2]),
    ]
    bv1_su5_int = float(
        nc_su5_int * cache["g_gr9_per"] + SM_N_GAUGE * cache["g_ph_5d_1"]
        + SM_N_DIRAC_EQUIV * cache["g_f1_1"] + SM_N_HIGGS_REAL * cache["g_sc_min_1"]
    )
    wind_su5_int = _winding_diagnostic(
        nc_su5_int * cache["H_gr9_1"] + SM_N_GAUGE * cache["H_ph5"]
        + SM_N_DIRAC_EQUIV * cache["H_f5"] + SM_N_HIGGS_REAL * cache["H_sc_min"],
        sl_up, sl_core, C_su5_int / (384.0 * (math.pi ** 2)),
    )

    # 5d. Exact Integer Split-Rep All-3-Gauge Matching: (1,1,1) + (1,2,0) + (3,1,0) INCLUDING per-group KK sums!
    per_T = E1_9 / (3.0 * math.pi)
    lam_sp = P29_MPL_RED_GEV * 0.6
    for _ in range(30):
        a1_s, a2_s, a3_s, _ = _run_sm_2loop_rg(lam_sp, yt_mz)
        nY_f = (a1_s - kk_3gen_T123) / (0.6 * per_T)
        n2_f = (a2_s - kk_3gen_T123) / (0.5 * per_T)
        n3_f = (a3_s - kk_3gen_T123) / (0.5 * per_T)
        nc_sp = nY_f + 2.0 * n2_f + 3.0 * n3_f
        C_sp_5d = 2.0 * nc_sp * W9 + SM_N_GAUGE * c_ph + SM_N_DIRAC_EQUIV * c_f1 + SM_N_HIGGS_REAL * 1.0
        lam_sp = P29_MPL_RED_GEV * math.sqrt(96.0 * (math.pi ** 2) / C_sp_5d)
    nY_int, n2_int, n3_int = int(round(nY_f)), int(round(n2_f)), int(round(n3_f))
    nc_sp_int = int(nY_int + 2 * n2_int + 3 * n3_int)
    C_sp_int_5d = float(2.0 * nc_sp_int * W9 + SM_N_GAUGE * c_ph + SM_N_DIRAC_EQUIV * c_f1 + SM_N_HIGGS_REAL * 1.0)
    C_sp_int_4d = float(2.0 * nc_sp_int * W9 + SM_N_GAUGE * (-4.0) + SM_N_DIRAC_EQUIV * c_f1 + SM_N_HIGGS_REAL * 1.0)
    lam_mpl_sp_5d = float(math.sqrt(96.0 * (math.pi ** 2) / C_sp_int_5d))
    lam_mpl_sp_4d = float(math.sqrt(96.0 * (math.pi ** 2) / C_sp_int_4d))
    a1_sp_i, a2_sp_i, a3_sp_i, _ = _run_sm_2loop_rg(lam_mpl_sp_5d * P29_MPL_RED_GEV, yt_mz)
    sp_int_resids_123 = [
        float((0.6 * nY_int * per_T + kk_3gen_T123) - a1_sp_i),
        float((0.5 * n2_int * per_T + kk_3gen_T123) - a2_sp_i),
        float((0.5 * n3_int * per_T + kk_3gen_T123) - a3_sp_i),
    ]

    # 6. Induced-photon Euclidean & sub-threshold timelike ghost check + Pi_VT(1)/Pi_VT(0) form-factor ratio
    z_grid_sp = np.linspace(0.0, 4.0, 41, dtype=np.float64)
    pi_sp = _pi_VT_grain_vec(z_grid_sp, v9, 32)
    z_grid_tl = np.linspace(-3.95 * v9 * v9, 0.0, 21, dtype=np.float64)
    pi_tl = _pi_VT_grain_vec(z_grid_tl, v9, 32)
    pi_vt_1_over_0 = float(_pi_VT_grain_vec(np.array([1.0]), v9, 32)[0] / _pi_VT_grain_vec(np.array([0.0]), v9, 32)[0])

    return {
        "sympy": sym,
        "p29_rg_replay": {
            "yt_at_mz": yt_mz,
            "qed_2loop_at_lam_ref": qed_ref,
            "sm_1_over_a1_gut_at_lam_ref": sm_ref[0],
            "sm_1_over_a2_at_lam_ref": sm_ref[1],
            "sm_1_over_a3_at_lam_ref": sm_ref[2],
            "sm_1_over_aEM_at_lam_ref": sm_ref[3],
        },
        "small_nchi_3gen_kk_shortfall": {
            "kk_per_Q2_n_ge_1": kk_per_Q2,
            "kk_3gen_sm_sumQ2_8": kk_3gen_sm,
            "kk_3gen_sm_sumY2_5": kk_3gen_Y,
            "kk_3gen_sm_T123_3": kk_3gen_T123,
            "grain_n9_Q1": grain_n9_Q1,
            "grain_n12_Q1": grain_n12_Q1,
            "total_n9_plus_3gen_kk": tot_small_n9,
            "shortfall_factor_qed": shortfall_qed,
            "shortfall_factor_sm_ew": shortfall_ew,
            "q_rms_required_qed_n9": q_rms_req_qed_n9,
            "q_rms_required_ew_n9": q_rms_req_ew_n9,
        },
        "bjorken_finite_gv_mustfail": {
            "pi_VT_0_n9": pi_vt_0_n9,
            "local_deriv_m_over_lam_gv1": m_local_gv1_over_lam,
            "local_deriv_m_gev_gv1": m_local_gv1_gev,
            "pair_threshold_2vstar_over_lam": pair_thr_over_lam,
            "pair_threshold_gev": pair_thr_gev,
            "local_exceeds_pair_threshold": bool(m_local_gv1_over_lam > pair_thr_over_lam),
            "nonlocal_DV_inv_at_threshold": dv_inv_thr_bj,
            "nonlocal_Pi_VT_at_threshold": pi_vt_thr_bj,
            "zero_subthreshold_pole_at_gv1": bool(dv_inv_thr_bj > 0.9),
            "nonlocal_inv_gv_ryutov_ceiling": inv_gv_ryu_nl,
        },
        "near_critical_light_grain_mustfail": {
            "target_E1_over_W_qed": target_e1_over_w,
            "fixed_g4_min_integer_vstar_n9": v9,
            "fixed_g4_cont_v_star": v_star_light_cont,
            "fixed_g4_cont_nchi_minus_8": nchi_minus_8_exact,
            "fixed_g4_integer_nchi_impossible": bool(nchi_minus_8_exact < 1.0e-10 and v_star_light_cont < 0.01 * v9),
            "n9_tuned_g4_v_star": v_star_n9_tuned,
            "n9_tuned_g4_m_chi_gev": m_chi_n9_tuned_gev,
            "n9_tuned_g4_fine_tuning_frac": dg4_frac_n9_tuned,
        },
        "large_nchi_self_consistent_fixed_points": {
            "msbar_equiv_mu_over_lam": mu_ms_over_lam,
            "qed_only_Q1": {
                "n_chi_cont_5d_ph": nc_qed,
                "n_chi_int": nc_qed_int,
                "n_chi_cont_4d_local_proxy": nc_qed_4d,
                "g4_implied": float(8.0 * (math.pi ** 2) / (2.0 * nc_qed * W9)),
                "C_eff_5d_ph": C_qed_5d,
                "C_eff_4d_local_proxy": C_qed_4d,
                "Lam_over_Mpl_red_5d_ph": lam_mpl_qed_5d,
                "Lam_over_Mpl_red_4d_local_proxy": lam_mpl_qed_4d,
                "Lam_over_Mpl_red_int": lam_mpl_qed_int,
                "Lam_gev_5d_ph": lam_gev_qed_5d,
                "inv_alpha_qed_target_lam": inv_a_qed_lam,
                "inv_alpha_qed_at_mchi": inv_a_qed_mchi,
                "inv_alpha_active_at_mu_ms": inv_a_qed_active_at_mums,
                "mu_msbar_landau_pole_over_lam": mu_lp_qed_over_lam,
                "pt_pos_power_remainder": float(nc_qed * pt_pos_power_rem_per_Q2),
                "inv_alpha_qed_induced_cont": inv_a_qed_ind,
                "wilsonian_closure_resid": wilson_resid_qed,
                "inv_alpha_resid_at_int_cutoff": inv_a_qed_int_resid,
                "bv1_r0_5d_ph": bv1_qed_5d,
                "bv1_r0_4d_local_proxy": bv1_qed_4d,
                "bv_wind_r0_5d_ph": wind_qed_5d,
                "bv_wind_r0_4d_local_proxy": wind_qed_4d,
            },
            "u1y_singlet_Y1_full_5d_sm": {
                "n_chi_cont_5d_gauge": nc_u1y,
                "n_chi_int": nc_u1y_int,
                "n_chi_cont_4d_local_proxy": nc_u1y_4d,
                "g4_implied": float(8.0 * (math.pi ** 2) / (2.0 * nc_u1y * W9)),
                "C_eff_5d_gauge": C_u1y_5d,
                "C_eff_4d_local_proxy": C_u1y_4d,
                "Lam_over_Mpl_red_5d_gauge": lam_mpl_u1y_5d,
                "Lam_over_Mpl_red_4d_local_proxy": lam_mpl_u1y_4d,
                "Lam_over_Mpl_red_int": lam_mpl_u1y_int,
                "Lam_gev_5d_gauge": lam_gev_u1y_5d,
                "sm_1_over_a1_gut": sm_u1y_lam[0],
                "sm_1_over_a2_separate": sm_u1y_lam[1],
                "sm_1_over_a3_separate": sm_u1y_lam[2],
                "inv_alpha_Y_target_lam": inv_aY_target_lam,
                "inv_alpha_Y_at_mchi": inv_aY_at_mchi,
                "inv_alpha_Y_active_at_mu_ms": inv_aY_active_at_mums,
                "mu_msbar_landau_pole_over_lam": mu_lp_u1y_over_lam,
                "pt_pos_power_remainder": float(nc_u1y * pt_pos_power_rem_per_Q2),
                "inv_alpha_Y_induced_cont": inv_aY_induced_cont,
                "wilsonian_closure_resid": wilson_resid_u1y,
                "inv_alpha_Y_resid_at_int_cutoff": inv_aY_int_resid,
                "bv1_r0_5d_gauge": bv1_u1y_5d,
                "bv1_r0_4d_local_proxy": bv1_u1y_4d,
                "bv_wind_r0_5d_gauge": wind_u1y_5d,
                "bv_wind_r0_4d_local_proxy": wind_u1y_4d,
            },
            "su5_vl_universal_int_full_5d_sm": {
                "n_gen_cont": ng_su5,
                "n_gen_int": ng_su5_int,
                "n_chi_int": nc_su5_int,
                "C_eff_int": C_su5_int,
                "Lam_over_Mpl_red_int": lam_mpl_su5_int,
                "Lam_gev_int": lam_gev_su5_int,
                "inv_alpha_gut_induced_int": inv_a_gut_su5_int,
                "sm_1_over_a1_gut_int": sm_su5_int[0],
                "sm_1_over_a2_int": sm_su5_int[1],
                "sm_1_over_a3_int": sm_su5_int[2],
                "rel_err_a1_a2_a3_int": su5_rel_err_123,
                "max_abs_gut_rel_err_int": float(max(abs(e) for e in su5_rel_err_123)),
                "bv1_r0_int": bv1_su5_int,
                "bv_wind_r0_int": wind_su5_int,
            },
            "split_rep_all3_sm_exact_integer": {
                "n_Y_singlets": nY_int,
                "n_2_doublets": n2_int,
                "n_3_triplets": n3_int,
                "n_chi_total_int": nc_sp_int,
                "Lam_over_Mpl_red_5d_gauge": lam_mpl_sp_5d,
                "Lam_over_Mpl_red_4d_local_proxy": lam_mpl_sp_4d,
                "int_resids_a1_a2_a3": sp_int_resids_123,
                "sub_planckian_crunch": bool(lam_mpl_sp_5d < 1.0 and lam_mpl_sp_4d < 1.0),
            },
        },
        "induced_photon_ghost_check": {
            "min_Pi_VT_spacelike_0_to_4": float(np.min(pi_sp)),
            "min_Pi_VT_subthreshold_timelike": float(np.min(pi_tl)),
            "Pi_VT_1_over_Pi_VT_0": pi_vt_1_over_0,
            "photon_ghost_free_below_threshold": bool(float(np.min(pi_sp)) > 0.0 and float(np.min(pi_tl)) > 0.0),
        },
    }


# =============================================================================
# MODULE P38C: IDENTITY-VERIFIED JOINT SEAM 2 + SEAM 3 HUB VERDICT MATRIX
# =============================================================================

def _derive_hub_row_status(cells: Dict[str, str], is_tension_only: bool = False) -> Tuple[bool, str]:
    vals = list(cells.values())
    has_fail = any(v == "FAIL" for v in vals)
    has_preempt = any(v == "UNTESTED_PREEMPTED" for v in vals)
    has_cond = any(v == "CONDITIONAL_PASS" for v in vals)
    if has_fail:
        if is_tension_only:
            return False, "TENSION_SCOPED"
        return False, "KILLED_SCOPED"
    if has_preempt:
        return False, "UNRESOLVED_PREEMPTED"
    if has_cond:
        return True, "VIABLE_HUB_CONDITIONAL"
    return True, "VIABLE_HUB_EFT"


def _run_p38c(p38a: Dict[str, Any], p38b: Dict[str, Any]) -> Dict[str, Any]:
    qed_mf = p38a["qed_only_multiflavor_r0"]
    hyb = p38a["hybrid_sm_fixed_g4"]
    f5d = p38a["full_5d_sm_fixed_g4_killwall"]
    fps = p38b["large_nchi_self_consistent_fixed_points"]
    sf = p38b["small_nchi_3gen_kk_shortfall"]
    bj = p38b["bjorken_finite_gv_mustfail"]
    lg = p38b["near_critical_light_grain_mustfail"]
    ph_gh = p38b["induced_photon_ghost_check"]
    u1y = fps["u1y_singlet_Y1_full_5d_sm"]
    su5 = fps["su5_vl_universal_int_full_5d_sm"]
    sp_int = fps["split_rep_all3_sm_exact_integer"]

    def _bv_ok(bv1: float, wind: Dict[str, float]) -> bool:
        return bool(
            bv1 > 0.0
            and abs(wind["winding_number"]) < 1.0e-3
            and wind["min_abs_H_on_contour"] > 1.0e-5
            and wind["max_step_dphi_rad"] < 0.35
            and wind["max_seg_rouche_ratio"] < 0.50
            and wind["core_max_rel_dev"] < 1.0e-2
            and wind["upper_slit_max_imag"] < 0.0
        )

    def _fail_list(cells: Dict[str, str]) -> str:
        return ", ".join(k for k, v in cells.items() if v == "FAIL")

    # Strictly two-sided & trajectory-checked predicates
    u1y_match_ok = bool(
        ph_gh["photon_ghost_free_below_threshold"]
        and u1y["inv_alpha_Y_active_at_mu_ms"] > 0.0
        and abs(u1y["wilsonian_closure_resid"]) < 1.0e-6
        and abs(u1y["inv_alpha_Y_induced_cont"] - u1y["inv_alpha_Y_target_lam"]) < 1.0e-6
        and 45.0 <= u1y["inv_alpha_Y_target_lam"] <= 70.0
    )
    hyb_ax_ok = bool(
        hyb["n12_r0_min_bv"] < hyb["n12_r0_max_joint"]
        and hyb["n12_test_KL1"] > 0.0
        and hyb["n12_test_KT_thr"] > 0.0
    )
    arch1a_bv = bool(_bv_ok(qed_mf["sm_22p5f_bv1_n9"], qed_mf["sm_22p5f_n9_wind"])
                     and _bv_ok(qed_mf["sm_22p5f_bv1_n12"], qed_mf["sm_22p5f_n12_wind"]))
    arch1b_bv = _bv_ok(hyb["n12_test_bv1"], hyb["n12_test_wind"])
    arch2_bv = bool(_bv_ok(u1y["bv1_r0_5d_gauge"], u1y["bv_wind_r0_5d_gauge"])
                    and _bv_ok(u1y["bv1_r0_4d_local_proxy"], u1y["bv_wind_r0_4d_local_proxy"]))
    su5_bv = _bv_ok(su5["bv1_r0_int"], su5["bv_wind_r0_int"])

    specs: List[Tuple[str, Dict[str, str], bool, Callable[[str, Dict[str, str]], str]]] = [
        (
            "Arch1A_SmallNchi_QED_CompactU1_22p5f",
            {
                "G1_PosMpl2": "PASS" if qed_mf["sm_22p5f_C_eff"] > 0.0 else "FAIL",
                "G2_BV_SampledKeyhole": "CONDITIONAL_PASS" if arch1a_bv else "FAIL",
                "G3_Axial_EFT": "INAPPLICABLE",
                "G4_AlphaEM_Match": "CONDITIONAL_PASS",
                "G5_Hierarchy_Lam_gt_Mpl": "PASS" if qed_mf["sm_22p5f_Lam_over_Mpl_red"] > 1.0 else "FAIL",
            },
            False,
            lambda st, cs: (
                f"[{st}] Failed gates: {_fail_list(cs)} (C_eff={qed_mf['sm_22p5f_C_eff']:.2f}, min|H|_N9={qed_mf['sm_22p5f_n9_wind']['min_abs_H_on_contour']:.2e}, Lam/Mpl={qed_mf['sm_22p5f_Lam_over_Mpl_red']:.3f})."
                if _fail_list(cs) else
                f"[{st}] Pure-induced r0=0 clears sampled |z|<=1 keyhole BV (N9/N12 Nz={qed_mf['sm_22p5f_n9_wind']['winding_number']:.1e}/{qed_mf['sm_22p5f_n12_wind']['winding_number']:.1e}, "
                f"C_eff={qed_mf['sm_22p5f_C_eff']:.2f}, Lam/Mpl={qed_mf['sm_22p5f_Lam_over_Mpl_red']:.3f}); formal uniform Rouche & Probe 31 compact U(1) lattice open; QED-only row."
            ),
        ),
        (
            "Arch1B_SmallNchi_HybridSM_N12_3B_CompactU1",
            {
                "G1_PosMpl2": "PASS" if hyb["C_eff_minH"] > 0.0 else "FAIL",
                "G2_BV_SampledKeyhole": "CONDITIONAL_PASS" if arch1b_bv else "FAIL",
                "G3_Axial_EFT": "CONDITIONAL_PASS" if hyb_ax_ok else "FAIL",
                "G4_AlphaEM_Match": "CONDITIONAL_PASS",
                "G5_Hierarchy_Lam_gt_Mpl": "PASS" if hyb["n12_test_Lam_over_Mpl_total"] > 1.0 else "FAIL",
            },
            False,
            lambda st, cs: (
                f"[{st}] Failed gates: {_fail_list(cs)} (KL1={hyb['n12_test_KL1']:+.4f}, KT_thr={hyb['n12_test_KT_thr']:+.4f}, BV1={hyb['n12_test_bv1']:+.2e}, Lam/Mpl_tot={hyb['n12_test_Lam_over_Mpl_total']:.3f})."
                if _fail_list(cs) else
                f"[{st}] 1x5D ph + 11x4D gauge + 22.5x5D f + 4 min H: N9 empty ({hyb['n9_r0_min_bv']:.4f}>{hyb['n9_r0_max_joint']:.4f}); "
                f"N12 exact-threshold joint corridor {hyb['n12_r0_min_bv']:.4f}<r0<{hyb['n12_r0_max_joint']:.4f}/(1+gI^-2) (|gI|>{hyb['n12_gamma_I_min_joint']:.4f}); "
                f"test r0={hyb['n12_test_r0']:.2f},|gI|={hyb['n12_test_gamma_I']:.1f}: KL1={hyb['n12_test_KL1']:+.4f}, KT_thr={hyb['n12_test_KT_thr']:+.4f}, "
                f"Nz={hyb['n12_test_wind']['winding_number']:.1e}, Lam/Mpl_tot={hyb['n12_test_Lam_over_Mpl_total']:.3f}; compact U(1) lattice & formal Rouche open."
            ),
        ),
        (
            "Arch2_LargeNchi_PureInduced_Full5DSM",
            {
                "G1_PosMpl2": "PASS" if (u1y["C_eff_5d_gauge"] > 0.0 and u1y["C_eff_4d_local_proxy"] > 0.0) else "FAIL",
                "G2_BV_SampledKeyhole": "CONDITIONAL_PASS" if arch2_bv else "FAIL",
                "G3_Axial_EFT": "INAPPLICABLE",
                "G4_AlphaEM_Match": "CONDITIONAL_PASS" if u1y_match_ok else "FAIL",
                "G5_Hierarchy_Lam_gt_Mpl": "CONDITIONAL_PASS" if (u1y["Lam_over_Mpl_red_5d_gauge"] > 1.0 and u1y["Lam_over_Mpl_red_4d_local_proxy"] > 1.0) else "FAIL",
            },
            False,
            lambda st, cs: (
                f"[{st}] Failed gates: {_fail_list(cs)} (1/aY_ind={u1y['inv_alpha_Y_induced_cont']:.2f}, 1/aY_targ={u1y['inv_alpha_Y_target_lam']:.2f}, act@muMS={u1y['inv_alpha_Y_active_at_mu_ms']:+.2f}, Lam/Mpl={u1y['Lam_over_Mpl_red_5d_gauge']:.3f})."
                if _fail_list(cs) else
                f"[{st}] (1,1,Y=1) grains (N_chi={u1y['n_chi_cont_5d_gauge']:.2f}, int={u1y['n_chi_int']}, resid={u1y['inv_alpha_Y_resid_at_int_cutoff']:+.3f}) match 1/aY={u1y['inv_alpha_Y_target_lam']:.2f} "
                f"(active@muMS={u1y['inv_alpha_Y_active_at_mu_ms']:+.2f}>0, 5D/4D-local Nz={u1y['bv_wind_r0_5d_gauge']['winding_number']:.1e}/{u1y['bv_wind_r0_4d_local_proxy']['winding_number']:.1e}, "
                f"Lam/Mpl={u1y['Lam_over_Mpl_red_5d_gauge']:.3f}/{u1y['Lam_over_Mpl_red_4d_local_proxy']:.3f}); bare SU(2)xSU(3), 2-loop strong coupling near muMS, nonlocal photon operator & formal Rouche open."
            ),
        ),
        (
            "Arch2_SU5_VL_Universal_Full5DSM",
            {
                "G1_PosMpl2": "PASS" if su5["C_eff_int"] > 0.0 else "FAIL",
                "G2_BV_SampledKeyhole": "CONDITIONAL_PASS" if su5_bv else "FAIL",
                "G3_Axial_EFT": "INAPPLICABLE",
                "G4_AlphaEM_Match": "FAIL" if su5["max_abs_gut_rel_err_int"] > 0.05 else "PASS",
                "G5_Hierarchy_Lam_gt_Mpl": "PASS" if su5["Lam_over_Mpl_red_int"] > 1.0 else "FAIL",
            },
            True,
            lambda st, cs: (
                f"[{st}] Integer {su5['n_gen_int']} VL-SU(5) gens (N_chi={su5['n_chi_int']}) give Lam/Mpl={su5['Lam_over_Mpl_red_int']:.3f}<1 & "
                f"{100.0 * su5['max_abs_gut_rel_err_int']:.1f}% non-SUSY 3-coupling split; tested integer split-rep ({sp_int['n_Y_singlets']},{sp_int['n_2_doublets']},{sp_int['n_3_triplets']}, N_chi={sp_int['n_chi_total_int']}) "
                f"also hits Lam/Mpl={sp_int['Lam_over_Mpl_red_5d_gauge']:.3f}<1 (failed: {_fail_list(cs) or 'NONE'})."
            ),
        ),
        (
            "Kill_SmallNchi_Full5DSM_12g_FixedG4",
            {
                "G1_PosMpl2": "PASS" if f5d["C_eff_minH"] > 0.0 else "FAIL",
                "G2_BV_SampledKeyhole": "FAIL" if f5d["bv1_n9_minH"] <= 0.0 else "CONDITIONAL_PASS",
                "G3_Axial_EFT": "FAIL" if f5d["both_n9_n12_3b_corridors_empty"] else "CONDITIONAL_PASS",
                "G4_AlphaEM_Match": "UNTESTED_PREEMPTED",
                "G5_Hierarchy_Lam_gt_Mpl": "UNTESTED_PREEMPTED",
            },
            False,
            lambda st, cs: (
                f"[{st}] Baseline (1 Dirac KK tower, 4D H, grain-only axial) at g4=pi^2/2 gives C_eff={f5d['C_eff_minH']:.2f}(minH)/{f5d['C_eff_confH']:.2f}(confH) "
                f"& empty grain-only 3B corridors (-24*BV(1)={f5d['req_pi_AL_for_3b_n9_minH']:.4f}/{f5d['req_pi_AL_for_3b_n12_minH']:.4f}); "
                f"if excited f couple to axial torsion, 1-tower endpoint window {f5d['sensitivity_branches']['one_tower_ferm_axial_M0sq_over_Lam2_min_n12']:.4f}<M0^2/Lam^2<{f5d['sensitivity_branches']['one_tower_ferm_axial_M0sq_over_Lam2_max_n12_gI3']:.4f} opens (failed: {_fail_list(cs) or 'NONE'})."
            ),
        ),
        (
            "Kill_SmallNchi_PureInducedQED_3GenKK",
            {
                "G1_PosMpl2": "PASS" if qed_mf["sm_22p5f_C_eff"] > 0.0 else "FAIL",
                "G2_BV_SampledKeyhole": "CONDITIONAL_PASS" if _bv_ok(qed_mf["sm_22p5f_bv1_n9"], qed_mf["sm_22p5f_n9_wind"]) else "FAIL",
                "G3_Axial_EFT": "INAPPLICABLE",
                "G4_AlphaEM_Match": "PASS" if 0.95 <= sf["shortfall_factor_qed"] <= 1.05 else "FAIL",
                "G5_Hierarchy_Lam_gt_Mpl": "PASS" if qed_mf["sm_22p5f_Lam_over_Mpl_red"] > 1.0 else "FAIL",
            },
            False,
            lambda st, cs: (
                f"[{st}] Fixed-g4 Q=1 grains ({sf['grain_n9_Q1']:.4f}) + all 3 SM gen 5D KK ({sf['kk_3gen_sm_sumQ2_8']:.4f}) = {sf['total_n9_plus_3gen_kk']:.4f} "
                f"(ratio={sf['shortfall_factor_qed']:.2f}x QED, {sf['shortfall_factor_sm_ew']:.2f}x EW; failed: {_fail_list(cs) or 'NONE'})."
            ),
        ),
        (
            "Kill_Bjorken_Finite_gV_Proca",
            {
                "G1_PosMpl2": "INAPPLICABLE",
                "G2_BV_SampledKeyhole": "INAPPLICABLE",
                "G3_Axial_EFT": "INAPPLICABLE",
                "G4_AlphaEM_Match": "FAIL" if (bj["nonlocal_DV_inv_at_threshold"] > 0.0 or bj["nonlocal_inv_gv_ryutov_ceiling"] < 1.0e-50) else "PASS",
                "G5_Hierarchy_Lam_gt_Mpl": "INAPPLICABLE",
            },
            False,
            lambda st, cs: (
                f"[{st}] Exact-threshold nonlocal D_V^-1(-4v*^2) = {bj['nonlocal_DV_inv_at_threshold']:.4f} at g_V=1 "
                f"(no subthreshold pole below 2m_chi={bj['pair_threshold_gev']:.2e} GeV; Ryutov bound requires 1/g_V <= {bj['nonlocal_inv_gv_ryutov_ceiling']:.2e}; failed: {_fail_list(cs) or 'NONE'})."
            ),
        ),
        (
            "Kill_NearCritical_LightGrain_v0",
            {
                "G1_PosMpl2": "INAPPLICABLE",
                "G2_BV_SampledKeyhole": "INAPPLICABLE",
                "G3_Axial_EFT": "INAPPLICABLE",
                "G4_AlphaEM_Match": "FAIL" if (lg["fixed_g4_integer_nchi_impossible"] or lg["n9_tuned_g4_fine_tuning_frac"] < 1.0e-20) else "PASS",
                "G5_Hierarchy_Lam_gt_Mpl": "INAPPLICABLE",
            },
            False,
            lambda st, cs: (
                f"[{st}] At fixed g4=pi^2/2, integer N_chi has floor v*>={lg['fixed_g4_min_integer_vstar_n9']:.6f} "
                f"(cont N_chi-8={lg['fixed_g4_cont_nchi_minus_8']:.2e}, impossible); consistent N9 tuned-g4 QED match requires "
                f"delta_g4/g4={lg['n9_tuned_g4_fine_tuning_frac']:.2e} (m_chi={lg['n9_tuned_g4_m_chi_gev']:.1f} GeV; failed: {_fail_list(cs) or 'NONE'})."
            ),
        ),
    ]

    rows: List[Dict[str, Any]] = []
    viable_names: List[str] = []
    tension_names: List[str] = []
    killed_names: List[str] = []
    unresolved_names: List[str] = []
    for name, cells, is_tens, note_fn in specs:
        zero_fails, status = _derive_hub_row_status(cells, is_tension_only=is_tens)
        if status in ("VIABLE_HUB_EFT", "VIABLE_HUB_CONDITIONAL"):
            viable_names.append(name)
        elif status == "TENSION_SCOPED":
            tension_names.append(name)
        elif status == "KILLED_SCOPED":
            killed_names.append(name)
        else:
            unresolved_names.append(name)
        rows.append({
            "architecture": name,
            "G1_PosMpl2": cells["G1_PosMpl2"],
            "G2_BV_SampledKeyhole": cells["G2_BV_SampledKeyhole"],
            "G3_Axial_EFT": cells["G3_Axial_EFT"],
            "G4_AlphaEM_Match": cells["G4_AlphaEM_Match"],
            "G5_Hierarchy_Lam_gt_Mpl": cells["G5_Hierarchy_Lam_gt_Mpl"],
            "zero_gate_fails": bool(zero_fails),
            "status": status,
            "scope_note": note_fn(status, cells),
        })

    audit_passed = bool(
        set(viable_names) == P38C_EXPECTED_VIABLE
        and set(tension_names) == P38C_EXPECTED_TENSION
        and set(killed_names) == P38C_EXPECTED_KILLED
        and len(unresolved_names) == 0
    )

    handoff = (
        f"Dynamically derived Seam 2+3 central-hub verdict: "
        f"VIABLE ({len(viable_names)}): {', '.join(viable_names) if viable_names else 'NONE'}; "
        f"TENSION ({len(tension_names)}): {', '.join(tension_names) if tension_names else 'NONE'}; "
        f"KILLED ({len(killed_names)}): {', '.join(killed_names) if killed_names else 'NONE'}; "
        f"UNRESOLVED ({len(unresolved_names)}): {', '.join(unresolved_names) if unresolved_names else 'NONE'}. "
        f"Identity match={audit_passed}. Diagonal KK mode-sum & sampled keyhole BV used; Seam 1 & Seam 4 in Probe 39."
    )

    return {
        "matrix_rows": rows,
        "n_architectures_tested": int(len(rows)),
        "n_viable": int(len(viable_names)),
        "n_tension": int(len(tension_names)),
        "n_killed": int(len(killed_names)),
        "n_unresolved": int(len(unresolved_names)),
        "viable_names": viable_names,
        "tension_names": tension_names,
        "killed_names": killed_names,
        "unresolved_names": unresolved_names,
        "hub_seam23_audit_passed": audit_passed,
        "dynamic_handoff_summary": handoff,
    }


# =============================================================================
# STRICT SHARED VALIDATOR (USED BY BOTH PRODUCTION & OFFLINE JSON AUDITS)
# =============================================================================

@functools.lru_cache(maxsize=1)
def _cached_p38_reference() -> Dict[str, Any]:
    """Independent full recomputation cached across repeated validator calls."""
    p38a = _run_p38a()
    cache = p38a.pop("_cache")
    p38b = _run_p38b(cache)
    p38c = _run_p38c(p38a, p38b)
    return {"P38A": p38a, "P38B": p38b, "P38C": p38c}


def _is_roundoff_zero_key(key: str, ref: float) -> bool:
    if key == "winding_number" and abs(ref) < 1.0e-10:
        return True
    return bool(
        key == "wilsonian_closure_resid"
        or key.endswith("_abs_diff")
        or key.endswith("_diff_m1_m2")
        or key.endswith("_err_max")
    )


def _match_ref_tree(got: Any, ref: Any, rtol: float = 1.0e-10, key_name: str = "") -> bool:
    """Sign-preserving, scale-relative recursive comparison (no blanket atol erasing tiny physical scales!)."""
    if type(ref) is bool:
        return type(got) is bool and got is ref
    if type(ref) is int:
        return _is_int(got) and got == ref
    if type(ref) is float:
        if type(got) is not float or not math.isfinite(got):
            return False
        if _is_roundoff_zero_key(key_name, ref):
            return abs(got - ref) <= 1.0e-14 + 1.0e-5 * abs(ref)
        if ref == 0.0:
            return got == 0.0
        # Strictly sign-preserving pure relative match for ALL physical nonzero quantities!
        if (got > 0.0) != (ref > 0.0):
            return False
        return abs(got - ref) <= rtol * abs(ref)
    if type(ref) is str:
        return type(got) is str and got == ref
    if type(ref) is list:
        return type(got) is list and len(got) == len(ref) and all(_match_ref_tree(g, r, rtol, key_name) for g, r in zip(got, ref))
    if type(ref) is dict:
        return (
            type(got) is dict
            and set(got.keys()) == set(ref.keys())
            and all(_match_ref_tree(got[k], ref[k], rtol, k) for k in ref)
        )
    return False


def _check_wind_dict(w: Any, exp_int_zeros: int, with_slit: bool = True) -> bool:
    keys = (
        ("winding_number", "min_abs_H_on_contour", "max_step_dphi_rad", "max_seg_rouche_ratio", "core_max_rel_dev", "upper_slit_max_imag")
        if with_slit else
        ("winding_number", "min_abs_H_on_contour", "max_step_dphi_rad", "max_seg_rouche_ratio")
    )
    if not _has_exact_keys(w, keys):
        return False
    base = bool(
        _in_range(w["winding_number"], float(exp_int_zeros) - 1.0e-3, float(exp_int_zeros) + 1.0e-3)
        and _in_range(w["min_abs_H_on_contour"], 1.0e-5, 1.0)
        and _in_range(w["max_step_dphi_rad"], 1.0e-4, 0.35)
        and _in_range(w["max_seg_rouche_ratio"], 1.0e-4, 0.50)
    )
    if not with_slit:
        return base
    return bool(
        base
        and _in_range(w["core_max_rel_dev"], 0.0, 1.0e-2)
        and _is_finite_real(w["upper_slit_max_imag"]) and float(w["upper_slit_max_imag"]) < 0.0
    )


def _check_p38a(a: Any) -> bool:
    exp_top = (
        "sympy", "geo3_mirror_and_quad_conv", "p37_sampled_keyhole_diagnostics",
        "qed_only_multiflavor_r0", "composite_photon_uv_softening",
        "full_5d_sm_fixed_g4_killwall", "hybrid_sm_fixed_g4",
    )
    if not _has_exact_keys(a, exp_top) or not _check_all_leaves_typed_finite(a):
        return False
    ref_a = _cached_p38_reference()["P38A"]
    if not _match_ref_tree(a, ref_a):
        return False

    sym = a["sympy"]
    if not all(sym[k] is True for k in sym):
        return False
    gm = a["geo3_mirror_and_quad_conv"]
    if not (
        _in_range(gm["p26_mirror_max_rel_err"], 0.0, 1.0e-9)
        and _in_range(gm["pi_axial_quad_err_max"], 0.0, 1.0e-11)
        and _in_range(gm["bv_tail_exp_bound"], 0.0, 1.0e-20)
        and _in_range(gm["bv_quad_conv"]["max_quad_conv_abs_diff"], 0.0, 1.0e-8)
        and _in_range(gm["contour_refine_check"]["p37_j3b_n9_winding_diff_m1_m2"], 0.0, 1.0e-10)
        and _in_range(gm["contour_refine_check"]["hyb_n12_r0p37_winding_diff_m1_m2"], 0.0, 1.0e-10)
    ):
        return False

    cp = a["p37_sampled_keyhole_diagnostics"]
    if not (
        float(cp["keyhole_core_r_in"]) < float(cp["lightest_dirac_4m0_sq"])
        and _check_wind_dict(cp["baseline_n9_r0_mustfail"], 1, True)
        and _check_wind_dict(cp["baseline_n12_r0_mustfail"], 1, True)
        and _check_wind_dict(cp["joint_3b_n9_r0p40_pass"], 0, True)
        and _check_wind_dict(cp["joint_3b_n12_r0p40_pass"], 0, True)
        and _check_wind_dict(cp["bare_stelle_H_uncut_mustfail"], 1, False)
        and _check_wind_dict(cp["bare_stelle_Gamma_uncut_mustfail"], 2, False)
    ):
        return False

    qm = a["qed_only_multiflavor_r0"]
    cph = a["composite_photon_uv_softening"]
    f5 = a["full_5d_sm_fixed_g4_killwall"]
    hy = a["hybrid_sm_fixed_g4"]
    return bool(
        _check_wind_dict(qm["sm_22p5f_n9_wind"], 0, True)
        and _check_wind_dict(qm["sm_22p5f_n12_wind"], 0, True)
        and float(cph["test_kappa_n9_bv1"]) > 0.0
        and _check_wind_dict(cph["test_kappa_n9_wind"], 0, True)
        and float(f5["C_eff_minH"]) < -8.0
        and f5["both_n9_n12_3b_corridors_empty"] is True
        and hy["n9_corridor_empty"] is True
        and _check_wind_dict(hy["n12_r0_mustfail_wind"], 1, True)
        and float(hy["n12_test_bv1"]) > 0.0
        and float(hy["n12_test_KL1"]) > 0.0
        and float(hy["n12_test_KT_thr"]) > 0.0
        and _check_wind_dict(hy["n12_test_wind"], 0, True)
    )


def _check_p38b(b: Any, a: Any) -> bool:
    exp_top = (
        "sympy", "p29_rg_replay", "small_nchi_3gen_kk_shortfall",
        "bjorken_finite_gv_mustfail", "near_critical_light_grain_mustfail",
        "large_nchi_self_consistent_fixed_points", "induced_photon_ghost_check",
    )
    if not _has_exact_keys(b, exp_top) or not _check_all_leaves_typed_finite(b):
        return False
    ref_b = _cached_p38_reference()["P38B"]
    if not _match_ref_tree(b, ref_b):
        return False

    if not all(b["sympy"][k] is True for k in b["sympy"]):
        return False
    bj = b["bjorken_finite_gv_mustfail"]
    lg = b["near_critical_light_grain_mustfail"]
    fps = b["large_nchi_self_consistent_fixed_points"]
    fp1 = fps["qed_only_Q1"]
    fp2 = fps["u1y_singlet_Y1_full_5d_sm"]
    fp3 = fps["su5_vl_universal_int_full_5d_sm"]
    fp4 = fps["split_rep_all3_sm_exact_integer"]
    ph_gh = b["induced_photon_ghost_check"]
    return bool(
        bj["local_exceeds_pair_threshold"] is True
        and bj["zero_subthreshold_pole_at_gv1"] is True
        and float(bj["nonlocal_DV_inv_at_threshold"]) > 0.95
        and 0.0 < float(bj["nonlocal_inv_gv_ryutov_ceiling"]) < 1.0e-90
        and lg["fixed_g4_integer_nchi_impossible"] is True
        and 0.0 < float(lg["n9_tuned_g4_fine_tuning_frac"]) < 1.0e-24
        and float(fp1["inv_alpha_active_at_mu_ms"]) > 0.0
        and abs(float(fp1["wilsonian_closure_resid"])) < 1.0e-10
        and _check_wind_dict(fp1["bv_wind_r0_5d_ph"], 0, True)
        and _check_wind_dict(fp1["bv_wind_r0_4d_local_proxy"], 0, True)
        and float(fp2["inv_alpha_Y_active_at_mu_ms"]) > 0.0
        and abs(float(fp2["wilsonian_closure_resid"])) < 1.0e-10
        and _check_wind_dict(fp2["bv_wind_r0_5d_gauge"], 0, True)
        and _check_wind_dict(fp2["bv_wind_r0_4d_local_proxy"], 0, True)
        and float(fp3["Lam_over_Mpl_red_int"]) < 1.0
        and float(fp3["max_abs_gut_rel_err_int"]) > 0.15
        and _check_wind_dict(fp3["bv_wind_r0_int"], 0, True)
        and fp4["sub_planckian_crunch"] is True
        and ph_gh["photon_ghost_free_below_threshold"] is True
    )


def _check_p38c(c: Any, a: Any, b: Any) -> bool:
    exp_top = (
        "matrix_rows", "n_architectures_tested", "n_viable", "n_tension", "n_killed", "n_unresolved",
        "viable_names", "tension_names", "killed_names", "unresolved_names",
        "hub_seam23_audit_passed", "dynamic_handoff_summary",
    )
    if not _has_exact_keys(c, exp_top) or not _check_all_leaves_typed_finite(c):
        return False
    ref = _run_p38c(a, b)
    if not _match_ref_tree(c, ref):
        return False
    row_keys = ("architecture", "G1_PosMpl2", "G2_BV_SampledKeyhole", "G3_Axial_EFT", "G4_AlphaEM_Match",
                "G5_Hierarchy_Lam_gt_Mpl", "zero_gate_fails", "status", "scope_note")
    for row in c["matrix_rows"]:
        if not _has_exact_keys(row, row_keys) or type(row["zero_gate_fails"]) is not bool:
            return False
        if row["status"] not in P38C_ALLOWED_STATUSES:
            return False
        for gk in ("G1_PosMpl2", "G2_BV_SampledKeyhole", "G3_Axial_EFT", "G4_AlphaEM_Match", "G5_Hierarchy_Lam_gt_Mpl"):
            if row[gk] not in P38C_ALLOWED_CELLS:
                return False
    return bool(c["hub_seam23_audit_passed"] is True and c["n_unresolved"] == 0)


def validate_results(payload: Any, verify_digest: bool = True) -> Tuple[bool, int, int]:
    exp_top = (
        "probe_version", "script_sha256", "elapsed_seconds", "warnings_count",
        "all_modules_executed_ok", "n_passed", "n_total", "run_valid", "modules",
    )
    if not _has_exact_keys(payload, exp_top) or not _check_all_leaves_typed_finite(payload):
        return False, 0, 3
    if payload["probe_version"] != PROBE_VERSION:
        return False, 0, 3
    sha = payload["script_sha256"]
    if type(sha) is not str or len(sha) != 64 or not all(ch in HEX_CHARS for ch in sha):
        return False, 0, 3
    if verify_digest and sha != compute_script_sha256():
        return False, 0, 3
    if not (
        _is_finite_real(payload["elapsed_seconds"]) and float(payload["elapsed_seconds"]) >= 0.0
        and _is_int(payload["warnings_count"]) and payload["warnings_count"] == 0
        and payload["all_modules_executed_ok"] is True
        and _is_int(payload["n_total"]) and payload["n_total"] == 3
    ):
        return False, 0, 3
    mods = payload["modules"]
    if not _has_exact_keys(mods, ("P38A", "P38B", "P38C")):
        return False, 0, 3
    ok_a = _check_p38a(mods["P38A"])
    ok_b = _check_p38b(mods["P38B"], mods["P38A"]) if ok_a else False
    ok_c = _check_p38c(mods["P38C"], mods["P38A"], mods["P38B"]) if (ok_a and ok_b) else False
    n_pass = int(ok_a) + int(ok_b) + int(ok_c)
    valid = bool(n_pass == 3 and _is_int(payload["n_passed"]) and payload["n_passed"] == 3 and payload["run_valid"] is True)
    return valid, n_pass, 3


def format_stdout(payload: Dict[str, Any]) -> str:
    a = payload["modules"]["P38A"]
    b = payload["modules"]["P38B"]
    c = payload["modules"]["P38C"]
    gm = a["geo3_mirror_and_quad_conv"]
    cp = a["p37_sampled_keyhole_diagnostics"]
    qm = a["qed_only_multiflavor_r0"]
    cph = a["composite_photon_uv_softening"]
    f5 = a["full_5d_sm_fixed_g4_killwall"]
    sb = f5["sensitivity_branches"]
    hy = a["hybrid_sm_fixed_g4"]
    sf = b["small_nchi_3gen_kk_shortfall"]
    bj = b["bjorken_finite_gv_mustfail"]
    lg = b["near_critical_light_grain_mustfail"]
    fps = b["large_nchi_self_consistent_fixed_points"]
    fp1 = fps["qed_only_Q1"]
    fp2 = fps["u1y_singlet_Y1_full_5d_sm"]
    fp3 = fps["su5_vl_universal_int_full_5d_sm"]
    fp4 = fps["split_rep_all3_sm_exact_integer"]

    lines = [
        "=" * 78,
        f"PROBE 38 ({payload['probe_version']}) — CENTRAL-HUB SEAMS 2 & 3: SM MATTER, QED/U1Y & BV POLES",
        f"SCRIPT_SHA256 : {payload['script_sha256']}",
        f"ELAPSED_SEC   : {payload['elapsed_seconds']:.3f}",
        f"WARNINGS      : {payload['warnings_count']}",
        f"MODULES_PASS  : {payload['n_passed']}/{payload['n_total']}",
        f"RUN_VALID     : {payload['run_valid']}",
        "=" * 78,
        "",
        "[P38A] Seam 3: Sampled Cut-Unit-Disk Keyhole BV Diagnostics (|z|<=1) & SM Sensitivity",
        f"  Geo-3 Mirror (320ph+121f): c_ph={gm['c_ph_slab']:.6f}, c_f1={gm['c_f1_slab']:.6f} (err={gm['p26_mirror_max_rel_err']:.2e}); quad_conv={gm['bv_quad_conv']['max_quad_conv_abs_diff']:.2e} (slit={gm['bv_quad_conv']['near_cut_slit_32_vs_64_max_abs_diff']:.2e})",
        f"  P37 Sampled Keyhole H(z)=Gamma/z (r_in={cp['keyhole_core_r_in']:.1e} < 4*m0^2={cp['lightest_dirac_4m0_sq']:.2e}, eps_y={cp['slit_half_width_eps_y']:.1e}, incl. outer corner):",
        f"    Baseline r0=0 MUST-FAIL : N9={cp['baseline_n9_r0_mustfail']['winding_number']:.4f}, N12={cp['baseline_n12_r0_mustfail']['winding_number']:.4f}; Stelle H={cp['bare_stelle_H_uncut_mustfail']['winding_number']:.4f} / Gamma={cp['bare_stelle_Gamma_uncut_mustfail']['winding_number']:.4f}",
        f"    P37 Joint 3B (r0=0.40)  : N9={cp['joint_3b_n9_r0p40_pass']['winding_number']:.2e} (core_dev={cp['joint_3b_n9_r0p40_pass']['core_max_rel_dev']:.2e}), N12={cp['joint_3b_n12_r0p40_pass']['winding_number']:.2e}; m1/m2 diff={gm['contour_refine_check']['p37_j3b_n9_winding_diff_m1_m2']:.1e}",
        f"  QED-Only Multi-Flavor (r0=0): Nf_min={qm['nf_min_bv1_n9']:.4f} (N9) / {qm['nf_min_bv1_n12']:.4f} (N12); 22.5f C_eff={qm['sm_22p5f_C_eff']:.2f}, Lam/Mpl={qm['sm_22p5f_Lam_over_Mpl_red']:.3f}, Nz=({qm['sm_22p5f_n9_wind']['winding_number']:.1e}, {qm['sm_22p5f_n12_wind']['winding_number']:.1e})",
        f"  Composite Photon Softening (Nf=1, r0=0): kappa_max={cph['kappa_max_n9_nf1']:.4f} (N9) / {cph['kappa_max_n12_nf1']:.4f} (N12); kap={cph['test_kappa']:.2f} C_eff={cph['test_kappa_C_eff_shifted']:.2f}, Nz={cph['test_kappa_n9_wind']['winding_number']:.1e}",
        f"  FULL 5D SM KILL-WALL (baseline 1-tower, 4D H, grain-only axial, g4=pi^2/2): C_eff={f5['C_eff_confH']:.2f}(conf)/{f5['C_eff_minH']:.2f}(min)<0; -24*BV(1)={f5['req_pi_AL_for_3b_n9_minH']:.4f}/{f5['req_pi_AL_for_3b_n12_minH']:.4f} >> Pi_AL(N9={gm['pi_AL_1_n9']:.4f}, N12={gm['pi_AL_1_n12']:.4f}); 4D-SM+gr9 BV(1)={f5['pure_4d_sm_plus_gr9_bv1_minH']:.4e}",
        f"    Sensitivities: 5D-H proxy C_eff={sb['higgs_5d_proxy_C_eff']:.2f}<0 (thr>{sb['higgs_5d_flip_threshold_per_comp']:.2f}/comp); Chiral-2xKK C_eff={sb['chiral_doubled_kk_C_eff_minH']:+.2f} (grain-only 3B empty: {sb['chiral_doubled_kk_n12_r0_min_bv']:.2f}>{sb['chiral_doubled_kk_n12_r0_max_grain_only']:.2f}); 1-tower+f-KK axial window {sb['one_tower_ferm_axial_M0sq_over_Lam2_min_n12']:.4f}<M0^2/Lam^2<{sb['one_tower_ferm_axial_M0sq_over_Lam2_max_n12_gI3']:.4f}; m0->0 shift={sb['light_zero_mode_c_f1_rel_shift']:+.2e}/{sb['light_zero_mode_g_f1_rel_shift']:+.2e}",
        f"  HYBRID SM (1x5Dph+11x4Dg+22.5x5Df+4minH): C_eff={hy['C_eff_minH']:.2f}, Lam/Mpl_ind={hy['Lam_over_Mpl_ind_minH']:.3f}; N9 KILLED ({hy['n9_r0_min_bv']:.4f}>{hy['n9_r0_max_joint']:.4f}); N12 exact-thr corridor {hy['n12_r0_min_bv']:.4f}<r0<{hy['n12_r0_max_joint']:.4f}/(1+gI^-2) (|gI|>{hy['n12_gamma_I_min_joint']:.4f}; test r0={hy['n12_test_r0']:.2f},|gI|={hy['n12_test_gamma_I']:.1f}: KL1={hy['n12_test_KL1']:+.4f}, KT_thr={hy['n12_test_KT_thr']:+.4f}, Nz={hy['n12_test_wind']['winding_number']:.1e}, Lam/Mpl_tot={hy['n12_test_Lam_over_Mpl_total']:.3f})",
        "",
        "[P38B] Seam 2: Induced-QED / U(1)_Y Gap, Exact-Threshold Bjorken, Gap Floor & Large-N_chi",
        f"  P29 RG Replay (1.874e19 GeV): QED={b['p29_rg_replay']['qed_2loop_at_lam_ref']:.4f}, SM=(a1={b['p29_rg_replay']['sm_1_over_a1_gut_at_lam_ref']:.3f}, a2={b['p29_rg_replay']['sm_1_over_a2_at_lam_ref']:.3f}, a3={b['p29_rg_replay']['sm_1_over_a3_at_lam_ref']:.3f}, aEM={b['p29_rg_replay']['sm_1_over_aEM_at_lam_ref']:.4f})",
        f"  Small-N_chi + ALL 3 SM Gen 5D KK: gr9={sf['grain_n9_Q1']:.4f} + 3genKK={sf['kk_3gen_sm_sumQ2_8']:.4f} = {sf['total_n9_plus_3gen_kk']:.4f} ({sf['shortfall_factor_qed']:.2f}x short QED, {sf['shortfall_factor_sm_ew']:.2f}x short EW; Q_rms={sf['q_rms_required_qed_n9']:.3f}/{sf['q_rms_required_ew_n9']:.3f})",
        f"  Exact-Threshold Nonlocal Bjorken g_V=1 MUST-FAIL: D_V^-1(-4v*^2)={bj['nonlocal_DV_inv_at_threshold']:.6f}>0 (0 poles < 2m_chi={bj['pair_threshold_gev']:.2e} GeV; local est={bj['local_deriv_m_gev_gv1']:.2e} GeV > 2m_chi; Ryutov needs 1/g_V<={bj['nonlocal_inv_gv_ryutov_ceiling']:.2e})",
        f"  Near-Critical Light-Grain MUST-FAIL: fixed-g4 floor v*>={lg['fixed_g4_min_integer_vstar_n9']:.6f} (cont N_chi-8={lg['fixed_g4_cont_nchi_minus_8']:.2e}, impossible); consistent N9 tuned-g4 QED match needs dg4/g4={lg['n9_tuned_g4_fine_tuning_frac']:.2e} (m_chi={lg['n9_tuned_g4_m_chi_gev']:.1f} GeV)",
        f"  Self-Consistent Large-N_chi Pure-Induced Fixed Points (r0=0, Z_bare=0, MSbar-equiv mu_MS={fps['msbar_equiv_mu_over_lam']:.4f} Lam_g):",
        f"    QED-Only (Q=1, int={fp1['n_chi_int']}, resid={fp1['inv_alpha_resid_at_int_cutoff']:+.3f})    : N_chi={fp1['n_chi_cont_5d_ph']:.2f}, Lam/Mpl(5D/4D-loc)={fp1['Lam_over_Mpl_red_5d_ph']:.3f}/{fp1['Lam_over_Mpl_red_4d_local_proxy']:.3f}, 1/a={fp1['inv_alpha_qed_target_lam']:.2f} (act@muMS={fp1['inv_alpha_active_at_mu_ms']:+.2f}>0, LP={fp1['mu_msbar_landau_pole_over_lam']:.3f}Lam), Nz=({fp1['bv_wind_r0_5d_ph']['winding_number']:.1e}/{fp1['bv_wind_r0_4d_local_proxy']['winding_number']:.1e})",
        f"    U(1)_Y (1,1,Y=1, int={fp2['n_chi_int']}, resid={fp2['inv_alpha_Y_resid_at_int_cutoff']:+.3f}): N_chi={fp2['n_chi_cont_5d_gauge']:.2f}, Lam/Mpl(5D/4D-loc)={fp2['Lam_over_Mpl_red_5d_gauge']:.3f}/{fp2['Lam_over_Mpl_red_4d_local_proxy']:.3f}, 1/aY={fp2['inv_alpha_Y_target_lam']:.2f} (act@muMS={fp2['inv_alpha_Y_active_at_mu_ms']:+.2f}>0, LP={fp2['mu_msbar_landau_pole_over_lam']:.3f}Lam), Nz=({fp2['bv_wind_r0_5d_gauge']['winding_number']:.1e}/{fp2['bv_wind_r0_4d_local_proxy']['winding_number']:.1e})",
        f"    Tested All-3-Gauge Crunch: VL-SU(5) int N_gen={fp3['n_gen_int']} (N_chi={fp3['n_chi_int']}) -> Lam/Mpl={fp3['Lam_over_Mpl_red_int']:.3f}<1 & {100*fp3['max_abs_gut_rel_err_int']:.1f}% split; Split-Rep ({fp4['n_Y_singlets']},{fp4['n_2_doublets']},{fp4['n_3_triplets']}) N_chi={fp4['n_chi_total_int']} -> Lam/Mpl={fp4['Lam_over_Mpl_red_5d_gauge']:.3f}<1 (resids={[round(x, 3) for x in fp4['int_resids_a1_a2_a3']]})",
        f"  Induced-Photon Ghost & Local-Proxy Check: min Pi_VT sp={b['induced_photon_ghost_check']['min_Pi_VT_spacelike_0_to_4']:.4e}, subthr={b['induced_photon_ghost_check']['min_Pi_VT_subthreshold_timelike']:.4e}, Pi(1)/Pi(0)={b['induced_photon_ghost_check']['Pi_VT_1_over_Pi_VT_0']:.4f}, clean={b['induced_photon_ghost_check']['photon_ghost_free_below_threshold']}",
        "",
        "[P38C] Joint Seam 2 + Seam 3 Central-Hub Matrix (8 Architectures x 5 Gates)",
        "  Architecture                              | G1_Mpl | G2_BV | G3_Ax | G4_aEM | G5_Hier | Status",
        "  ------------------------------------------+--------+-------+-------+--------+---------+-----------------------",
    ]
    abbr = {"PASS": "PASS", "CONDITIONAL_PASS": "COND", "FAIL": "FAIL", "INAPPLICABLE": "N/A", "UNTESTED_PREEMPTED": "PREEMPT"}
    for row in c["matrix_rows"]:
        lines.append(
            f"  {row['architecture']:<41s} | {abbr[row['G1_PosMpl2']]:^6s} | {abbr[row['G2_BV_SampledKeyhole']]:^5s} | "
            f"{abbr[row['G3_Axial_EFT']]:^5s} | {abbr[row['G4_AlphaEM_Match']]:^6s} | "
            f"{abbr[row['G5_Hierarchy_Lam_gt_Mpl']]:^7s} | {row['status']}"
        )
    lines.extend([
        "",
        f"  VIABLE: {c['n_viable']} | TENSION: {c['n_tension']} | KILLED: {c['n_killed']} | UNRESOLVED: {c['n_unresolved']} | AUDIT_PASSED: {c['hub_seam23_audit_passed']}",
        "=" * 78,
    ])
    return "\n".join(lines) + "\n"


def main() -> int:
    t0 = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        p38a_raw = _run_p38a()
        cache = p38a_raw.pop("_cache")
        p38b = _run_p38b(cache)
        p38c = _run_p38c(p38a_raw, p38b)
        elapsed = time.perf_counter() - t0
        payload: Dict[str, Any] = {
            "probe_version": PROBE_VERSION,
            "script_sha256": compute_script_sha256(),
            "elapsed_seconds": float(elapsed),
            "warnings_count": int(len(caught)),
            "all_modules_executed_ok": True,
            "n_passed": 3,
            "n_total": 3,
            "run_valid": True,
            "modules": {"P38A": p38a_raw, "P38B": p38b, "P38C": p38c},
        }
        valid, n_pass, n_tot = validate_results(payload, verify_digest=True)
        payload["warnings_count"] = int(len(caught))
        payload["n_passed"] = int(n_pass)
        payload["n_total"] = int(n_tot)
        payload["run_valid"] = bool(valid and len(caught) == 0)

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    JSON_OUT.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    out_txt = format_stdout(payload)
    STDOUT_OUT.write_text(out_txt, encoding="utf-8")
    print(out_txt, end="")
    return 0 if payload["run_valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
